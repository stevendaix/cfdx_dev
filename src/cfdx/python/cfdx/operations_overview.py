"""Scientific operations overview for Workbench (headless / read-only).

The dashboard intentionally separates a configured case, a successful setup
check, the solver convergence certificate and independent physical validation.
It never promotes console messages or a successful process exit to evidence.
"""

from __future__ import annotations

import unicodedata
from dataclasses import dataclass
from math import isfinite
from typing import TYPE_CHECKING

_LEVELS = frozenset(("information", "action", "warning", "error"))
_WORKSPACES = frozenset(("setup", "mesh", "run"))
_CHECK_STATES = frozenset(("not_checked", "stale", "errors", "warnings", "passed"))
_EVIDENCE_STATES = frozenset(("converged", "not_converged", "missing_or_unverified"))
_MAX_FINDINGS = 32
_MAX_DIAGNOSTICS = 100_000
_MISSING = object()


def _exact_text(value: object, max_length: int | None = None) -> str | None:
    """Exact ``str`` via the C encoder, or None for non-text/hostile input.

    A hostile ``str`` subclass could override ``__iter__``/``__hash__``/
    ``strip`` and escape validation as a raw ``RuntimeError`` (or validate
    one value and store/display another); normalising through
    ``str.encode`` first means every later check and the stored value use
    the same exact text. Mirrors convergence_evidence/cell_convergence.
    """
    if not isinstance(value, str):
        return None
    # Bound before encoding: an unbounded rejected value must not be
    # copied through the encoder just to be refused for its length.
    if max_length is not None and str.__len__(value) > max_length:
        return None
    try:
        return str.encode(value, "utf-8").decode("utf-8")
    except UnicodeEncodeError:
        return None


def _is_clean(text: str, *, multiline: bool = False) -> bool:
    # Control/format/bidi/separator characters would spoof the displayed
    # project, finding or evidence text. Free-text details keep the
    # native writer's \n\r\t escapes; names and keys allow no Cc at all.
    return not any(
        (
            unicodedata.category(char) in {"Cc", "Cf", "Cs"}
            and not (multiline and char in "\n\r\t")
        )
        or char in "\u2028\u2029"
        for char in text
    )


def _validated_text(
    value: object,
    name: str,
    *,
    max_length: int = 4096,
    multiline: bool = False,
) -> str:
    text = _exact_text(value, max_length)
    if (
        text is None
        or not text.strip()
        or len(text) > max_length
        or not _is_clean(text, multiline=multiline)
    ):
        raise ValueError(f"{name} must be clean non-empty text")
    return text


def _choice(value: object, allowed: frozenset[str], name: str) -> str:
    # Exact text first: an unhashable or hostile-hash value must be a
    # labelled ValueError, never a raw TypeError/RuntimeError.
    text = _exact_text(value, max(len(item) for item in allowed))
    if text is None or text not in allowed:
        # Never repr() the rejected value: a hostile __repr__ would
        # escape as a raw error and a huge value would be echoed whole.
        raise ValueError(f"unsupported {name}")
    return text


def _bounded_int(value: object, name: str) -> int:
    if isinstance(value, bool) or not isinstance(value, int):
        raise ValueError(f"{name} must be a non-negative integer")  # noqa: TRY004
    # Exact int via the C slot: a hostile int subclass could otherwise
    # raise from comparisons or be stored and break JSON export/panel
    # formatting with an unbounded digit count.
    exact = int.__int__(value)
    if exact < 0 or exact > 2**64 - 1:
        raise ValueError(f"{name} must be a non-negative integer")
    return exact


def _physical_time(value: object) -> float:
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        raise ValueError("physical time must be finite and non-negative")  # noqa: TRY004
    try:
        # C slots, converted exactly once: a hostile subclass cannot
        # validate as one value and be stored as another (e.g. inf).
        number = (
            float.__float__(value)
            if isinstance(value, float)
            else float(int.__int__(value))
        )
    except OverflowError as exc:
        raise ValueError("physical time must be finite and non-negative") from exc
    if not isfinite(number) or number < 0:
        raise ValueError("physical time must be finite and non-negative")
    return number + 0.0  # normalise -0.0


def _exact_tuple(value: object, max_length: int) -> tuple | None:
    """Bounded exact tuple snapshot via the C slots, or None."""
    if not isinstance(value, tuple):
        return None
    length = tuple.__len__(value)
    if length > max_length:
        return None
    return tuple(tuple.__getitem__(value, index) for index in range(length))


def _digest(value: object) -> str | None:
    text = _exact_text(value, 64)
    if (
        text is None
        or len(text) != 64
        or any(char not in "0123456789abcdef" for char in text)
    ):
        return None
    return text


def _safe_getattr(obj: object, name: str) -> object:
    """Attribute read that cannot escape as a raw hostile exception."""
    try:
        return getattr(obj, name, _MISSING)
    except Exception:  # noqa: BLE001 - a hostile property is invalid input
        return _MISSING


def _display_text(value: object, *, max_length: int) -> str | None:
    """Sanitised free text for a finding detail, or None if unusable."""
    if not isinstance(value, str):
        return None
    # Slice before validating so an unbounded message is never scanned
    # or encoded whole just to display its first characters.
    text = _exact_text(str.__getitem__(value, slice(max_length)))
    if text is None or not _is_clean(text, multiline=True):
        return None
    return text if text.strip() else None


if TYPE_CHECKING:
    from .application.run_center import RunCenterState
    from .application.state import ApplicationState


@dataclass(frozen=True, slots=True)
class OverviewFinding:
    key: str
    title: str
    detail: str
    level: str  # information, action, warning, error
    workspace: str  # one of the Workbench's stable workspace keys

    def __post_init__(self) -> None:
        # Store the exact validated values, never the caller's objects.
        object.__setattr__(
            self, "key", _validated_text(self.key, "finding key", max_length=256)
        )
        object.__setattr__(
            self,
            "title",
            _validated_text(
                self.title, "finding title", max_length=512, multiline=True
            ),
        )
        object.__setattr__(
            self,
            "detail",
            _validated_text(self.detail, "finding detail", multiline=True),
        )
        object.__setattr__(self, "level", _choice(self.level, _LEVELS, "finding level"))
        object.__setattr__(
            self, "workspace", _choice(self.workspace, _WORKSPACES, "finding workspace")
        )

    def to_dict(self) -> dict[str, str]:
        return {
            "key": self.key,
            "title": self.title,
            "detail": self.detail,
            "level": self.level,
            "workspace": self.workspace,
        }


@dataclass(frozen=True, slots=True)
class OperationsOverview:
    project: str
    project_path: str | None
    unsaved_changes: bool
    execution_state: str
    iteration: int
    physical_time: float
    configured_sections: int
    section_count: int
    check_state: str
    check_scope: str
    solver_evidence: str
    solver_evidence_sha256: tuple[str, str] | None
    mesh_catalog_loaded: bool
    results_frames: int
    findings: tuple[OverviewFinding, ...]

    def __post_init__(self) -> None:
        object.__setattr__(
            self, "project", _validated_text(self.project, "project", multiline=True)
        )
        if self.project_path is not None:
            object.__setattr__(
                self,
                "project_path",
                # A project name may carry newlines (case_io); a path
                # may not (ProjectState rejects Cc in paths).
                _validated_text(self.project_path, "project_path"),
            )
        if not isinstance(self.unsaved_changes, bool) or not isinstance(
            self.mesh_catalog_loaded, bool
        ):
            raise ValueError("overview flags must be booleans")  # noqa: TRY004
        object.__setattr__(
            self,
            "execution_state",
            _validated_text(self.execution_state, "execution_state", max_length=256),
        )
        object.__setattr__(self, "iteration", _bounded_int(self.iteration, "iteration"))
        object.__setattr__(self, "physical_time", _physical_time(self.physical_time))
        configured = _bounded_int(self.configured_sections, "configured_sections")
        sections = _bounded_int(self.section_count, "section_count")
        if configured > sections:
            raise ValueError("section counts are inconsistent")
        object.__setattr__(self, "configured_sections", configured)
        object.__setattr__(self, "section_count", sections)
        object.__setattr__(
            self, "check_state", _choice(self.check_state, _CHECK_STATES, "check state")
        )
        object.__setattr__(
            self,
            "check_scope",
            _choice(
                self.check_scope, frozenset(("case_only", "case+mesh")), "check scope"
            ),
        )
        object.__setattr__(
            self,
            "solver_evidence",
            _choice(self.solver_evidence, _EVIDENCE_STATES, "solver evidence"),
        )
        signatures = self.solver_evidence_sha256
        if self.solver_evidence == "missing_or_unverified":
            if signatures is not None:
                raise ValueError("unverified evidence must not carry signatures")
        else:
            # A converged/not-converged claim without the two real
            # SHA-256 digests of its evidence files is not evidence.
            pair = _exact_tuple(signatures, 2)
            digests = (
                (_digest(pair[0]), _digest(pair[1]))
                if pair is not None and len(pair) == 2
                else (None, None)
            )
            if digests[0] is None or digests[1] is None:
                raise ValueError(
                    "solver evidence signatures must be two SHA-256 digests"
                )
            object.__setattr__(self, "solver_evidence_sha256", digests)
        object.__setattr__(
            self, "results_frames", _bounded_int(self.results_frames, "results_frames")
        )
        findings = _exact_tuple(self.findings, _MAX_FINDINGS)
        if findings is None or any(
            type(finding) is not OverviewFinding for finding in findings
        ):
            raise ValueError("findings must be OverviewFinding values")
        # Snapshot each finding: storing the caller's objects would let
        # a later mutation (or an already-mutated finding) poison the
        # validated overview and its exported dict.
        try:
            findings = tuple(
                OverviewFinding(
                    finding.key,
                    finding.title,
                    finding.detail,
                    finding.level,
                    finding.workspace,
                )
                for finding in findings
            )
        except ValueError as exc:
            raise ValueError("findings must be OverviewFinding values") from exc
        if len({finding.key for finding in findings}) != len(findings):
            raise ValueError("finding keys must be unique")
        object.__setattr__(self, "findings", findings)

    def to_dict(self) -> dict[str, object]:
        return {
            "format": "CFDX-WORKBENCH-OVERVIEW",
            "schema_version": 1,
            "project": self.project,
            "project_path": self.project_path,
            "unsaved_changes": self.unsaved_changes,
            "execution_state": self.execution_state,
            "iteration": self.iteration,
            "physical_time": self.physical_time,
            "configuration": {
                "sections_recorded": self.configured_sections,
                "sections_considered": self.section_count,
                "not_a_readiness_certificate": True,
            },
            "setup_check": {"state": self.check_state, "scope": self.check_scope},
            "solver_evidence": {
                "state": self.solver_evidence,
                "sha256": list(self.solver_evidence_sha256)
                if self.solver_evidence_sha256
                else None,
                "independent_physical_qualification": False,
            },
            "mesh_catalog_loaded": self.mesh_catalog_loaded,
            "results_frames": self.results_frames,
            "findings": [row.to_dict() for row in self.findings],
        }


class _RunWithoutEvidenceError:
    """View of a run whose malformed evidence was already reported."""

    def __init__(self, run: object) -> None:
        self._run = run
        self.convergence_evidence = None
        self.convergence_evidence_error = None
        self.convergence_verdict = None


def _status_text(step: object) -> str:
    status = _safe_getattr(step, "status")
    value = _safe_getattr(status, "value") if status is not _MISSING else _MISSING
    text = _exact_text(value if value is not _MISSING else status, 256)
    return text if text is not None else ""


def build_operations_overview(
    state: ApplicationState,
    *,
    run: RunCenterState | None = None,
    mesh_catalog_loaded: bool = False,
) -> OperationsOverview:
    """Compute an honest presentation snapshot, without touching Qt or files.

    Workflow COMPLETE means *recorded configuration or declared availability*,
    NOT scientific qualification. Only a run-scoped ConvergenceEvidence may
    yield a `converged` solver-evidence state; that still cannot certify V&V.
    """
    if not isinstance(mesh_catalog_loaded, bool):
        raise ValueError("mesh_catalog_loaded must be a boolean")  # noqa: TRY004
    findings: list[OverviewFinding] = []
    tracked = ("physics", "materials", "boundaries", "numerics", "solver")
    workflow: dict[str, object] = {}
    raw_workflow = _safe_getattr(state, "workflow")
    steps = (
        _exact_tuple(raw_workflow, _MAX_DIAGNOSTICS)
        if isinstance(raw_workflow, tuple)
        else None
    )
    if steps is None:
        raise ValueError("workflow must be a bounded tuple of steps")
    for step in steps:
        parent = _safe_getattr(step, "parent")
        if parent is None or parent is _MISSING:
            continue
        step_id = _exact_text(_safe_getattr(step, "id"), 256)
        if step_id in tracked:
            if step_id in workflow:
                # A duplicated tracked step could hide an error step
                # behind a later complete one; producers emit unique ids.
                raise ValueError("workflow steps must have unique tracked ids")
            workflow[step_id] = step
    configured = sum(
        1
        for name in tracked
        if name in workflow and _status_text(workflow[name]) == "complete"
    )
    destinations = {
        "physics": "setup",
        "materials": "setup",
        "boundaries": "setup",
        "numerics": "setup",
        "solver": "setup",
        "mesh": "mesh",
        "geometry": "mesh",
        "execution": "run",
    }
    # Resolve every state attribute exactly once through the safe
    # reader: a hostile property must be a labelled ValueError (or a
    # fail-closed flag), never a raw error escaping the panel refresh,
    # and a flip-flopping attribute must not validate as one value and
    # display as another.
    project = _safe_getattr(state, "project")
    project_name = _safe_getattr(project, "name")
    project_path = _safe_getattr(project, "path")
    project_dirty = _safe_getattr(project, "dirty")
    if (
        project is _MISSING
        or project_name is _MISSING
        or project_path is _MISSING
        or project_dirty is _MISSING
    ):
        raise ValueError("project state must be readable")
    if project_path is None:
        findings.append(
            OverviewFinding(
                "unsaved",
                "Project not saved",
                "Save the setup before a native case-based run.",
                "action",
                "setup",
            )
        )
    if project_dirty is True:
        findings.append(
            OverviewFinding(
                "dirty",
                "Unsaved configuration changes",
                "The live case has changes not yet persisted to the project file.",
                "warning",
                "setup",
            )
        )
    if _safe_getattr(state, "requires_restart") is True:
        findings.append(
            OverviewFinding(
                "restart",
                "Restart required",
                "A change to the numerical setup requires restarting the solver.",
                "warning",
                "run",
            )
        )
    for name in tracked:
        step = workflow.get(name)
        if step is None:
            continue
        status = _status_text(step)
        if status in ("error", "warning", "not_configured", "conditional"):
            # Workflow messages describe known configuration / adapter limits.
            severity = {
                "error": "error",
                "warning": "warning",
                "not_configured": "action",
                "conditional": "information",
            }[status]
            # Labels/messages are only checked encodable upstream: a
            # control/format character or an oversized message must fall
            # back, never crash the panel or spoof the finding.
            label = _display_text(_safe_getattr(step, "label"), max_length=256)
            message = _display_text(_safe_getattr(step, "message"), max_length=4096)
            findings.append(
                OverviewFinding(
                    f"workflow.{name}",
                    f"{label or name}: {status.replace('_', ' ')}",
                    message
                    or "Review this section; a recorded value is not a physics check.",
                    severity,
                    destinations[name],
                )
            )
    if not mesh_catalog_loaded:
        findings.append(
            OverviewFinding(
                "mesh.not_inspected",
                "Mesh catalog not loaded",
                "Open the case mesh to inspect patches and cell counts. A missing preview does not prove the mesh is invalid.",
                "information",
                "mesh",
            )
        )
    raw_diagnostics = _safe_getattr(state, "diagnostics")
    diagnostics = (
        _exact_tuple(raw_diagnostics, _MAX_DIAGNOSTICS)
        if isinstance(raw_diagnostics, tuple)
        else None
    )
    if diagnostics is None:
        raise ValueError("diagnostics must be a bounded tuple")
    errors = 0
    warnings = 0
    for diagnostic in diagnostics:
        severity = _exact_text(_safe_getattr(diagnostic, "severity"), 256)
        if severity is None:
            continue
        lowered = severity.lower()
        if lowered in ("error", "critical"):
            errors += 1
        elif lowered == "warning":
            warnings += 1
    if _safe_getattr(state, "validation_current") is not True:
        check_state = (
            "stale"
            if _safe_getattr(state, "validation_performed") is True
            else "not_checked"
        )
        findings.append(
            OverviewFinding(
                "checks",
                "Setup checks not current",
                "Run Check against the current configuration. An empty diagnostics list is not proof of validation.",
                "action",
                "setup",
            )
        )
    elif errors:
        check_state = "errors"
        findings.insert(
            0,
            OverviewFinding(
                "checks",
                f"{errors} setup error(s)",
                "Correct all reported setup errors before starting a production simulation.",
                "error",
                "setup",
            ),
        )
    elif warnings:
        check_state = "warnings"
        findings.append(
            OverviewFinding(
                "checks",
                f"{warnings} setup warning(s)",
                "Review the setup check warnings; they have not been suppressed.",
                "warning",
                "setup",
            )
        )
    else:
        check_state = "passed"
    check_scope = (
        "case+mesh"
        if _safe_getattr(state, "validation_with_mesh") is True
        else "case_only"
    )

    execution = _safe_getattr(state, "execution")
    iteration = _safe_getattr(execution, "iteration")
    physical_time = _safe_getattr(execution, "time")
    evidence = None if run is None else _safe_getattr(run, "convergence_evidence")
    signatures = None
    overall = (
        _safe_getattr(evidence, "overall_converged") if evidence is not None else None
    )
    reason = _safe_getattr(evidence, "reason") if evidence is not None else None
    execution_digest = (
        _digest(_safe_getattr(evidence, "execution_sha256"))
        if evidence is not None
        else None
    )
    convergence_digest = (
        _digest(_safe_getattr(evidence, "convergence_sha256"))
        if evidence is not None
        else None
    )
    reason_text = _exact_text(reason, 4096) if evidence is not None else None
    if evidence is not None and not (
        isinstance(overall, bool)
        and reason_text is not None
        and len(reason_text) <= 4096
        and _is_clean(reason_text, multiline=True)
        and execution_digest is not None
        and convergence_digest is not None
    ):
        findings.append(
            OverviewFinding(
                "solver.evidence",
                "Unverified solver evidence",
                "The recorded solver evidence is malformed; no convergence is certified.",
                "warning",
                "run",
            )
        )
        evidence = None
        # Suppress the duplicate generic finding below.
        run = _RunWithoutEvidenceError(run)
    if evidence is not None:
        verdict_value = _safe_getattr(run, "convergence_verdict")
        # Exact bool or None only: 1 == True and a hostile __eq__ must
        # not certify (or crash) the displayed verdict.
        if (
            verdict_value is not None
            and verdict_value is not _MISSING
            and not (isinstance(verdict_value, bool) and verdict_value is overall)
        ):
            findings.append(
                OverviewFinding(
                    "solver.contradiction",
                    "Inconsistent solver verdict",
                    "The displayed run verdict disagrees with the native evidence; no convergence is certified.",
                    "error",
                    "run",
                )
            )
            evidence = None
    if evidence is not None:
        # ExecutionController owns run-scoped freshness checks. This viewer
        # only accepts its already parsed and verified evidence object.
        signatures = (execution_digest, convergence_digest)
        verdict = "converged" if overall else "not_converged"
        if not overall:
            findings.append(
                OverviewFinding(
                    "solver.not_converged",
                    "Solver did not converge",
                    # ConvergenceEvidence allows an empty reason; the
                    # finding detail must still be non-empty clean text.
                    _display_text(reason_text, max_length=500)
                    or "The recorded solver evidence does not certify convergence.",
                    "warning",
                    "run",
                )
            )
    else:
        verdict = "missing_or_unverified"
        evidence_error = (
            _safe_getattr(run, "convergence_evidence_error")
            if run is not None
            else None
        )
        if evidence_error is not None:
            findings.append(
                OverviewFinding(
                    "solver.evidence",
                    "Unverified solver evidence",
                    # Never str() an untrusted error object: a hostile
                    # __str__, control characters or a blank message
                    # must not crash or spoof the panel.
                    _display_text(evidence_error, max_length=500)
                    or "The recorded solver evidence is malformed; no convergence is certified.",
                    "warning",
                    "run",
                )
            )
        elif _bounded_int(iteration, "iteration") > 0:
            findings.append(
                OverviewFinding(
                    "solver.evidence",
                    "No verified solver certificate",
                    "Iteration progress or a clean process exit is not proof of convergence.",
                    "information",
                    "run",
                )
            )

    # Keep a stable, bounded list: warnings/errors first, action items next.
    rank = {"error": 0, "warning": 1, "action": 2, "information": 3}
    findings.sort(key=lambda item: (rank[item.level], item.key))
    raw_frames = _safe_getattr(_safe_getattr(state, "results"), "frames")
    # Every producer stores an exact tuple (list accepted upstream);
    # a set/bytearray/range must not be counted as result frames, and
    # an exact container's length cannot lie or raise.
    if type(raw_frames) not in (tuple, list):
        raise ValueError("results frames must be a tuple or list")
    frames = len(raw_frames)
    simulation = _safe_getattr(state, "simulation_state")
    simulation_value = _safe_getattr(simulation, "value")
    execution_state = _exact_text(
        simulation_value if simulation_value is not _MISSING else simulation, 256
    )
    if execution_state is None:
        raise ValueError("execution_state must be clean non-empty text")
    return OperationsOverview(
        project=project_name,
        project_path=project_path,
        unsaved_changes=project_dirty,
        execution_state=execution_state,
        iteration=iteration,
        physical_time=_physical_time(physical_time),
        configured_sections=configured,
        section_count=len(tracked),
        check_state=check_state,
        check_scope=check_scope,
        solver_evidence=verdict,
        solver_evidence_sha256=signatures,
        mesh_catalog_loaded=mesh_catalog_loaded,
        results_frames=frames,
        findings=tuple(findings[:_MAX_FINDINGS]),
    )
