"""Workflow navigation state shared by Workbench and non-Qt clients."""

from __future__ import annotations

import unicodedata
from collections.abc import Iterable, Mapping
from dataclasses import dataclass
from enum import Enum
from typing import Any

from ..session import CFDXSession, SimulationState
from .postprocessing import build_post_processing_registry


class WorkflowStatus(str, Enum):
    COMPLETE = "complete"
    WARNING = "warning"
    ERROR = "error"
    NOT_CONFIGURED = "not_configured"
    # A capability that the registry declares but for which no export path
    # exists yet. It is not "not_configured" (the quantity is real and owned by
    # a known kernel) and not "complete" (nothing can actually be produced
    # from the production dataset through the results contract). Surfacing it
    # separately keeps the Workbench from showing a green check for a path
    # that has not been built.
    CONDITIONAL = "conditional"


# Workflow steps feed the ApplicationState snapshot, so they follow its
# clean-text contract (no Cc/Cf/Cs/Zl/Zp, 4096-char labels) instead of
# producing steps the snapshot layer then rejects. Messages carry
# diagnostic text, whose producer (setup_model) bounds them at 16384
# chars and allows newlines, so messages keep that wider contract.
_MAX_TEXT_CHARS = 4096
_MAX_MESSAGE_CHARS = 16384
_MAX_ENTRIES = 4096
_UNCLEAN_CATEGORIES = frozenset({"Cc", "Cf", "Cs", "Zl", "Zp"})


def _exact_text(value: Any) -> str | None:
    """Exact ``str`` copy read through the C slot.

    A subclass may carry hostile ``strip``/``split``/``__eq__`` hooks;
    normalizing once at the boundary means later checks, lookups and
    stored fields only see an exact ``str`` (legitimate subclasses keep
    their text), mirroring setup_model.
    """
    if not isinstance(value, str):
        return None
    return str.__str__(value)


def _require_text(
    value: Any,
    what: str,
    *,
    allow_empty: bool = False,
    max_chars: int = _MAX_TEXT_CHARS,
    allow_newlines: bool = False,
) -> str:
    exact = _exact_text(value)
    if exact is None or (not allow_empty and not exact.strip()):
        raise ValueError(
            f"{what} must be a {'string' if allow_empty else 'non-empty string'}"
        )
    if len(exact) > max_chars:
        raise ValueError(f"{what} is too long")
    for char in exact:
        if allow_newlines and char in "\n\r\t":
            continue
        if unicodedata.category(char) in _UNCLEAN_CATEGORIES:
            raise ValueError(f"{what} must be clean text")
    return exact


def _bounded_items(value: Any, what: str) -> tuple[Any, ...]:
    if value is None or isinstance(value, (str, bytes, Mapping)):
        raise TypeError(f"{what} must be an iterable")
    # Bounded materialisation: an unbounded/hostile iterable must not be
    # consumed whole before the snapshot cap applies, and a hostile
    # iterator must fail as TypeError, not a raw error.
    items: list[Any] = []
    try:
        for item in value:
            items.append(item)
            if len(items) > _MAX_ENTRIES:
                break
    except Exception as exc:
        raise TypeError(f"{what} must be an iterable") from exc
    if len(items) > _MAX_ENTRIES:
        raise ValueError(f"{what} has too many entries")
    return tuple(items)


@dataclass(frozen=True)
class WorkflowStepState:
    id: str
    label: str
    kind: str
    status: WorkflowStatus
    parent: str | None = None
    message: str | None = None

    def __post_init__(self) -> None:
        # Store the exact-str copies so a hostile subclass never reaches
        # a frontend (or the snapshot revalidation) verbatim.
        object.__setattr__(self, "id", _require_text(self.id, "workflow step id"))
        object.__setattr__(
            self, "label", _require_text(self.label, "workflow step label")
        )
        object.__setattr__(self, "kind", _require_text(self.kind, "workflow step kind"))
        if not isinstance(self.status, WorkflowStatus):
            raise TypeError("workflow step status must be a WorkflowStatus")
        if self.parent is not None:
            object.__setattr__(
                self, "parent", _require_text(self.parent, "workflow step parent")
            )
        if self.message is not None:
            object.__setattr__(
                self,
                "message",
                _require_text(
                    self.message,
                    "workflow step message",
                    allow_empty=True,
                    max_chars=_MAX_MESSAGE_CHARS,
                    allow_newlines=True,
                ),
            )


_WORKFLOW_GROUPS = {
    "setup": (
        "geometry",
        "mesh",
        "physics",
        "materials",
        "boundaries",
        "numerics",
        "solver",
    ),
    "run": ("check", "initialize", "run", "monitor", "checkpoint"),
    "results": ("fields", "contours", "vectors", "slices", "probes", "reports"),
}
_GROUP_IDS = {
    "setup": "workflow.setup",
    "run": "workflow.run",
    "results": "workflow.results",
}
# Group labels and node labels are kept separate because the "run" key is
# shared by both the RUN group and the Run node, and they need different
# casing. A single dict would silently drop one of the two.
_GROUP_LABELS = {
    "setup": "SETUP",
    "run": "RUN",
    "results": "RESULTS",
}
_NODE_LABELS = {
    "geometry": "Geometry",
    "mesh": "Mesh",
    "physics": "Physics",
    "materials": "Materials",
    "boundaries": "Boundaries",
    "numerics": "Numerics",
    "solver": "Solver",
    "check": "Check",
    "initialize": "Initialize",
    "run": "Run",
    "monitor": "Monitor",
    "checkpoint": "Checkpoint",
    "fields": "Fields",
    "contours": "Contours",
    "vectors": "Vectors",
    "slices": "Slices",
    "probes": "Probes",
    "reports": "Reports",
}
_NODE_IDS = frozenset(_NODE_LABELS)
_GROUP_ID_SET = frozenset(_GROUP_IDS.values())
# Diagnostic severity ranking: a node keeps its most severe diagnostic, so a
# later warning can never mask an earlier error on the same node.
_SEVERITY_RANK = {"info": 0, "warning": 1, "error": 2, "critical": 2}


def diagnostic_node_id(path: str) -> str | None:
    """Map shared validation paths to stable workflow nodes."""
    if not isinstance(path, str):
        raise TypeError("diagnostic path must be a string")
    exact = _require_text(path, "diagnostic path", allow_empty=True)
    root = exact.split(".", 1)[0] if exact else ""
    if root in _NODE_IDS:
        return root
    return {
        "name": "geometry",
        "execution": "solver",
    }.get(root)


def _post_processing_availability() -> dict[str, WorkflowStatus]:
    """Map the post-processing registry's availability to workflow status.

    The registry is capability declaration, not executable evidence: a
    spec's ``availability`` says whether the quantity can actually be produced
    from a real production dataset. The Workbench renders that as a workflow
    node, so the mapping is the single place a frontend learns what is
    genuinely available versus what is only declared.

    The registry's stable_ids are mapped to the Workbench's result-group node
    ids (``fields``, ``probes``). A node is "conditional" when at least one of
    the capabilities it groups is conditional, because the node cannot be
    reported complete until every capability it represents is actually
    producible from the production dataset through the results contract.
    """
    registry = build_post_processing_registry()
    node_for_spec: dict[str, str] = {
        "field:p": "fields",
        "field:U": "fields",
        "derived:u_magnitude": "fields",
        "mesh_quality:skewness": "fields",
        "mesh_quality:non_orthogonality": "fields",
        "probe:p": "probes",
        "probe:u_x": "probes",
    }
    per_node: dict[str, set[WorkflowStatus]] = {}
    for spec in registry.all():
        node = node_for_spec.get(spec.stable_id)
        if node is None:
            continue
        status = {
            "available": WorkflowStatus.COMPLETE,
            "conditional": WorkflowStatus.CONDITIONAL,
            "unavailable": WorkflowStatus.NOT_CONFIGURED,
        }[spec.availability]
        per_node.setdefault(node, set()).add(status)
    mapping: dict[str, WorkflowStatus] = {}
    for node, statuses in per_node.items():
        if WorkflowStatus.NOT_CONFIGURED in statuses:
            mapping[node] = WorkflowStatus.NOT_CONFIGURED
        elif WorkflowStatus.CONDITIONAL in statuses:
            mapping[node] = WorkflowStatus.CONDITIONAL
        else:
            mapping[node] = WorkflowStatus.COMPLETE
    return mapping


def _diagnostic_field(diagnostic: Any, name: str) -> Any:
    # A hostile Mapping.get or property must fail as TypeError, not leak
    # a raw error into every frontend refresh.
    try:
        if isinstance(diagnostic, Mapping):
            return diagnostic.get(name)
        return getattr(diagnostic, name, None)
    except Exception as exc:
        raise TypeError("diagnostic fields must be readable") from exc


def _collect_diagnostics(
    diagnostics: Iterable[object],
) -> dict[str, tuple[WorkflowStatus, str]]:
    by_node: dict[str, tuple[int, WorkflowStatus, str]] = {}
    for diagnostic in _bounded_items(diagnostics, "diagnostics"):
        raw_node = _diagnostic_field(diagnostic, "node_id")
        if raw_node is None or _exact_text(raw_node) == "":
            path = _diagnostic_field(diagnostic, "path")
            node_id = diagnostic_node_id("" if path is None else path)
            if node_id is None:
                # A diagnostic whose path names no workflow node stays in
                # ApplicationState.diagnostics; it simply has no node here.
                continue
        else:
            node_id = _require_text(raw_node, "diagnostic node_id")
            if node_id not in _NODE_IDS and node_id not in _GROUP_ID_SET:
                raise ValueError(f"unknown diagnostic node_id: {node_id!r}")
        severity = _diagnostic_field(diagnostic, "severity")
        if severity is None:
            severity = "warning"
        exact_severity = _exact_text(severity)
        if (
            exact_severity is None
            or exact_severity.strip().lower() not in _SEVERITY_RANK
        ):
            raise ValueError(f"unknown diagnostic severity: {severity!r}")
        rank = _SEVERITY_RANK[exact_severity.strip().lower()]
        if rank == 0:
            # Info is not a problem: it must not paint the node warning.
            continue
        message = _diagnostic_field(diagnostic, "message")
        if message is None:
            message = ""
        message = _require_text(
            message,
            "diagnostic message",
            allow_empty=True,
            max_chars=_MAX_MESSAGE_CHARS,
            allow_newlines=True,
        )
        status = WorkflowStatus.ERROR if rank == 2 else WorkflowStatus.WARNING
        previous = by_node.get(node_id)
        if previous is None or rank > previous[0]:
            by_node[node_id] = (rank, status, message)
    return {node: (status, message) for node, (_, status, message) in by_node.items()}


def _configured_mapping(case: Any, name: str) -> bool:
    try:
        value = getattr(case, name, None)
    except Exception as exc:
        raise TypeError(f"case.{name} must be readable") from exc
    if not isinstance(value, dict):
        raise TypeError(f"case.{name} must be a mapping")
    # Read the length through the C slot: a dict subclass overriding
    # __bool__/__len__ must not crash or lie about being configured.
    return dict.__len__(value) > 0


def _configured_text(value: Any, what: str) -> bool:
    if value is None:
        return False
    exact = _exact_text(value)
    if exact is None:
        raise TypeError(f"{what} must be a string or None")
    return bool(exact.strip())


def _run_status(state: SimulationState) -> WorkflowStatus:
    if state is SimulationState.FAILED:
        return WorkflowStatus.ERROR
    if state in {
        SimulationState.RUNNING,
        SimulationState.PAUSED,
        SimulationState.STOPPED,
        SimulationState.CONVERGED,
    }:
        return WorkflowStatus.COMPLETE
    # CREATED / VALIDATING / READY: the solver has not run yet, so the Run
    # node must not render complete.
    return WorkflowStatus.NOT_CONFIGURED


def build_workflow_state(
    session: CFDXSession,
    *,
    diagnostics: Iterable[object] = (),
) -> tuple[WorkflowStepState, ...]:
    if not isinstance(session, CFDXSession):
        raise TypeError("session must be a CFDXSession")
    if not isinstance(session.state, SimulationState):
        raise TypeError("session state must be a SimulationState")
    diagnostic_by_node = _collect_diagnostics(diagnostics)

    try:
        case = session.case
        execution = case.execution
        mesh = execution.mesh
        solver = execution.solver
    except Exception as exc:
        raise TypeError("session case must be readable") from exc
    configured = {
        "geometry": False,
        "mesh": _configured_text(mesh, "case.execution.mesh"),
        "physics": _configured_mapping(case, "physics"),
        "materials": _configured_mapping(case, "materials"),
        "boundaries": _configured_mapping(case, "boundaries"),
        "numerics": _configured_mapping(case, "numerics"),
        "solver": _configured_text(solver, "case.execution.solver"),
    }
    availability = _post_processing_availability()
    steps: list[WorkflowStepState] = []
    for group, node_ids in _WORKFLOW_GROUPS.items():
        group_id = _GROUP_IDS[group]
        steps.append(
            WorkflowStepState(
                group_id, _GROUP_LABELS[group], group, WorkflowStatus.NOT_CONFIGURED
            )
        )
        for node_id in node_ids:
            if node_id in {"check", "initialize", "monitor", "checkpoint"}:
                status = WorkflowStatus.NOT_CONFIGURED
            elif node_id == "run":
                status = _run_status(session.state)
            elif node_id in availability:
                status = availability[node_id]
            else:
                status = (
                    WorkflowStatus.COMPLETE
                    if configured.get(node_id, False)
                    else WorkflowStatus.NOT_CONFIGURED
                )
            message = None
            if node_id in diagnostic_by_node:
                status, message = diagnostic_by_node[node_id]
            steps.append(
                WorkflowStepState(
                    node_id, _NODE_LABELS[node_id], node_id, status, group_id, message
                )
            )
        children = steps[-len(node_ids) :]
        if any(child.status is WorkflowStatus.ERROR for child in children):
            group_status = WorkflowStatus.ERROR
        elif any(child.status is WorkflowStatus.WARNING for child in children):
            group_status = WorkflowStatus.WARNING
        elif any(child.status is WorkflowStatus.CONDITIONAL for child in children):
            # A conditional capability is real but not yet producible from the
            # production dataset through the results contract, so the group
            # cannot be reported complete even if every declared node is.
            group_status = WorkflowStatus.CONDITIONAL
        elif children and all(
            child.status is WorkflowStatus.COMPLETE for child in children
        ):
            group_status = WorkflowStatus.COMPLETE
        else:
            group_status = WorkflowStatus.NOT_CONFIGURED
        group_message = None
        if group_id in diagnostic_by_node:
            diag_status, group_message = diagnostic_by_node[group_id]
            # A diagnostic aimed at the group itself is honoured unless a
            # child already reports something at least as severe.
            rank = {WorkflowStatus.WARNING: 1, WorkflowStatus.ERROR: 2}
            if rank.get(diag_status, 0) >= rank.get(group_status, 0):
                group_status = diag_status
            else:
                group_message = None
        steps[-len(node_ids) - 1] = WorkflowStepState(
            group_id, _GROUP_LABELS[group], group, group_status, None, group_message
        )
    return tuple(steps)


def workflow_children(
    state: Iterable[WorkflowStepState], parent: str | None
) -> tuple[WorkflowStepState, ...]:
    exact_parent = None if parent is None else _require_text(parent, "workflow parent")
    steps = _bounded_items(state, "state")
    children: list[WorkflowStepState] = []
    for step in steps:
        if not isinstance(step, WorkflowStepState):
            raise TypeError("state must contain only WorkflowStepState")
        try:
            raw_parent = step.parent
        except Exception as exc:
            raise TypeError("workflow step parent must be readable") from exc
        # Revalidate through the exact-text contract: a tampered step
        # (object.__setattr__ after construction) must not smuggle a
        # hostile parent into the comparison.
        step_parent = (
            None
            if raw_parent is None
            else _require_text(raw_parent, "workflow step parent")
        )
        if step_parent == exact_parent:
            children.append(step)
    return tuple(children)
