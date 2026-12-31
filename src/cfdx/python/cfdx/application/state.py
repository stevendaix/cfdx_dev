"""Read-only application snapshots for GUI, TUI, and CLI clients."""

from __future__ import annotations

import os
import unicodedata
from collections.abc import Iterable, Mapping
from dataclasses import dataclass
from math import isfinite
from pathlib import Path
from typing import TYPE_CHECKING, Any

from ..session import CaseNode, CFDXSession, SimulationState
from .results import ResultFrameState, ResultsState
from .workflow import WorkflowStatus, WorkflowStepState, build_workflow_state

if TYPE_CHECKING:
    from ..execution import ExecutionController

# Snapshot text is displayed by every frontend, so it follows the
# neighbouring clean-text contracts (exact str, no Cc/Cf/Cs/Zl/Zp) with
# the same 4096-char display/path cap and 4096-entry collection cap.
# Counts (revisions, iteration, monitor samples) use the native UInt64
# bound instead: a long run legitimately archives more than 4096
# monitor samples, but an unbounded count poisons int->str formatting.
_MAX_TEXT_CHARS = 4096
# Workflow messages carry diagnostic text, whose producer contract
# (setup_model) already bounds messages at 16384 chars.
_MAX_MESSAGE_CHARS = 16384
_MAX_ENTRIES = 4096
_MAX_COUNT = 2**64 - 1
_UNCLEAN_CATEGORIES = frozenset({"Cc", "Cf", "Cs", "Zl", "Zp"})


def _require_text(
    value: Any,
    what: str,
    *,
    allow_empty: bool = False,
    max_chars: int = _MAX_TEXT_CHARS,
    allow_newlines: bool = False,
) -> str:
    # Exact str only: a hostile subclass overriding strip/hash crashed
    # validation (or was stored and crashed downstream), and
    # bidi/format or line/paragraph separators were displayed verbatim
    # unlike every neighbouring label.
    if type(value) is not str or (not allow_empty and not value.strip()):
        raise ValueError(
            f"{what} must be a {'string' if allow_empty else 'non-empty string'}"
        )
    if len(value) > max_chars:
        raise ValueError(f"{what} is too long")
    if any(
        unicodedata.category(char) in _UNCLEAN_CATEGORIES
        and not (allow_newlines and char in "\n\r\t")
        for char in value
    ):
        raise ValueError(f"{what} must be clean text")
    return value


def _require_optional_text(
    value: Any,
    what: str,
    *,
    max_chars: int = _MAX_TEXT_CHARS,
    allow_newlines: bool = False,
) -> str | None:
    if value is None:
        return None
    return _require_text(
        value,
        what,
        allow_empty=True,
        max_chars=max_chars,
        allow_newlines=allow_newlines,
    )


def _require_bool(value: Any, what: str) -> bool:
    if type(value) is not bool:
        raise TypeError(f"{what} must be a bool")
    return value


def _require_count(value: Any, what: str) -> int:
    # Exact int only: a hostile subclass overriding __lt__ crashed
    # validation with a raw RuntimeError, and an unbounded count
    # (10**5000) crashed int->str formatting downstream.
    if type(value) is not int or value < 0 or value > _MAX_COUNT:
        raise ValueError(f"{what} must be a non-negative integer")
    return value


def _require_time(value: Any) -> float:
    if type(value) not in (int, float):
        raise TypeError("execution time must be a number")
    try:
        number = float(value)
    except OverflowError:
        raise ValueError("execution time must be finite") from None
    if not isfinite(number):
        raise ValueError("execution time must be finite")
    # Normalize -0.0 so snapshots never carry a signed zero.
    return 0.0 if number == 0 else number


def _require_tuple(value: Any, what: str) -> tuple:
    # Exact tuple/list only: a hostile subclass crashed iteration with
    # a raw RuntimeError, and an unbounded collection flooded every
    # frontend rendering the snapshot.
    if type(value) not in (tuple, list):
        raise TypeError(f"{what} must be a tuple")
    if len(value) > _MAX_ENTRIES:
        raise ValueError(f"{what} has too many entries")
    return tuple(value)


@dataclass(frozen=True)
class ProjectState:
    name: str
    path: str | None
    dirty: bool

    def __post_init__(self) -> None:
        # case_io loads case names with allow_newlines=True, so a loaded
        # name may legitimately contain newlines; format/bidi characters
        # stay rejected.
        _require_text(self.name, "project name", allow_empty=True, allow_newlines=True)
        if self.path is not None:
            _require_text(self.path, "project path")
        _require_bool(self.dirty, "project dirty")


@dataclass(frozen=True)
class SelectionState:
    stable_id: str | None = None
    kind: str | None = None
    label: str | None = None

    def __post_init__(self) -> None:
        _require_optional_text(self.stable_id, "selection stable_id")
        _require_optional_text(self.kind, "selection kind")
        _require_optional_text(self.label, "selection label")


@dataclass(frozen=True)
class ExecutionState:
    iteration: int
    time: float
    latest_metrics: Any | None
    monitor_sample_count: int
    error: Any | None

    def __post_init__(self) -> None:
        _require_count(self.iteration, "execution iteration")
        object.__setattr__(self, "time", _require_time(self.time))
        _require_count(self.monitor_sample_count, "monitor sample count")


def _validate_project(value: Any) -> ProjectState:
    # Exact type plus re-validation: a subclass can override a field
    # with a hostile property, and object.__setattr__ can tamper with
    # a frozen snapshot after construction; either previously entered
    # ApplicationState verbatim and poisoned every frontend refresh.
    if type(value) is not ProjectState:
        raise TypeError("project must be a ProjectState")
    value.__post_init__()
    return value


def _validate_selection(value: Any) -> SelectionState:
    if type(value) is not SelectionState:
        raise TypeError("selection must be a SelectionState")
    value.__post_init__()
    return value


def _validate_execution(value: Any) -> ExecutionState:
    if type(value) is not ExecutionState:
        raise TypeError("execution must be an ExecutionState")
    value.__post_init__()
    return value


def _validate_results(value: Any) -> ResultsState:
    if type(value) is not ResultsState:
        raise TypeError("results must be a ResultsState")
    if type(value.frames) in (tuple, list):
        for frame in value.frames:
            if type(frame) is not ResultFrameState:
                raise TypeError("results frames must be ResultFrameState entries")
            frame.__post_init__()
    value.__post_init__()
    return value


def _validate_case_node(value: Any) -> CaseNode:
    if type(value) is not CaseNode:
        raise TypeError("case_tree must contain only CaseNode")
    _require_text(value.id, "case node id")
    _require_text(value.label, "case node label")
    _require_text(value.kind, "case node kind")
    if value.parent is not None:
        _require_text(value.parent, "case node parent")
    value.__post_init__()
    return value


def _validate_workflow_step(value: Any) -> WorkflowStepState:
    if type(value) is not WorkflowStepState:
        raise TypeError("workflow must contain only WorkflowStepState")
    _require_text(value.id, "workflow step id")
    _require_text(value.label, "workflow step label")
    _require_text(value.kind, "workflow step kind")
    if type(value.status) is not WorkflowStatus:
        raise TypeError("workflow step status must be a WorkflowStatus")
    if value.parent is not None:
        _require_text(value.parent, "workflow step parent")
    # Diagnostic messages may span lines (the setup_model producer
    # allows newlines); bidi/format controls stay rejected.
    _require_optional_text(
        value.message,
        "workflow step message",
        max_chars=_MAX_MESSAGE_CHARS,
        allow_newlines=True,
    )
    value.__post_init__()
    return value


@dataclass(frozen=True)
class ApplicationState:
    """Immutable rendering snapshot; CFDXSession remains the source of truth."""

    project: ProjectState
    simulation_state: SimulationState
    case_revision: int
    mesh_revision: int
    physics_revision: int
    numerics_revision: int
    requires_restart: bool
    execution: ExecutionState
    selection: SelectionState
    capabilities: tuple[str, ...]
    diagnostics: tuple[Any, ...]
    case_tree: tuple[CaseNode, ...]
    workflow: tuple[WorkflowStepState, ...]
    results: ResultsState
    # A successful setup-validator invocation, not a physical qualification.
    # Retains the difference between no errors and no validation performed.
    validation_performed: bool = False
    validation_current: bool = False
    validation_with_mesh: bool = False

    def __post_init__(self) -> None:
        _validate_project(self.project)
        if type(self.simulation_state) is not SimulationState:
            raise TypeError("simulation_state must be a SimulationState")
        for name in (
            "case_revision",
            "mesh_revision",
            "physics_revision",
            "numerics_revision",
        ):
            _require_count(getattr(self, name), name)
        _require_bool(self.requires_restart, "requires_restart")
        _validate_execution(self.execution)
        _validate_selection(self.selection)
        capabilities = _require_tuple(self.capabilities, "capabilities")
        for capability in capabilities:
            _require_text(capability, "capability")
        # Same normalisation as the builder, so direct construction
        # cannot produce a snapshot with duplicate/unsorted capabilities.
        object.__setattr__(self, "capabilities", tuple(sorted(set(capabilities))))
        object.__setattr__(
            self, "diagnostics", _require_tuple(self.diagnostics, "diagnostics")
        )
        case_tree = tuple(
            _validate_case_node(node)
            for node in _require_tuple(self.case_tree, "case_tree")
        )
        if len({node.id for node in case_tree}) != len(case_tree):
            raise ValueError("case_tree node ids must be unique")
        object.__setattr__(self, "case_tree", case_tree)
        workflow = tuple(
            _validate_workflow_step(step)
            for step in _require_tuple(self.workflow, "workflow")
        )
        if len({step.id for step in workflow}) != len(workflow):
            raise ValueError("workflow step ids must be unique")
        object.__setattr__(self, "workflow", workflow)
        _validate_results(self.results)
        for name in (
            "validation_performed",
            "validation_current",
            "validation_with_mesh",
        ):
            _require_bool(getattr(self, name), name)
        if (self.validation_current or self.validation_with_mesh) and not (
            self.validation_performed
        ):
            raise ValueError(
                "validation cannot be current or mesh-backed if none was performed"
            )

    @property
    def dirty(self) -> bool:
        """Compatibility shorthand for the project persistence state."""
        return self.project.dirty


def _iterable_items(value: Any, what: str) -> tuple:
    if value is None or isinstance(value, (str, bytes, Mapping)):
        raise TypeError(f"{what} must be an iterable, not {type(value).__name__}")
    # Bounded collection: an unbounded/hostile iterable must not be
    # materialised whole before the snapshot cap applies, and a
    # hostile iterator must fail as a TypeError, not a raw error.
    items: list[Any] = []
    try:
        iterator = iter(value)
        for item in iterator:
            items.append(item)
            if len(items) > _MAX_ENTRIES:
                break
    except Exception as exc:
        raise TypeError(f"{what} must be an iterable") from exc
    if len(items) > _MAX_ENTRIES:
        raise ValueError(f"{what} has too many entries")
    return tuple(items)


def build_application_state(
    session: CFDXSession,
    *,
    project_path: str | Path | None = None,
    dirty: bool = False,
    selection: SelectionState | None = None,
    controller: ExecutionController | None = None,
    capabilities: Iterable[str] = (),
    diagnostics: Iterable[Any] = (),
    results: ResultsState | None = None,
    validation_performed: bool = False,
    validation_current: bool = False,
    validation_with_mesh: bool = False,
) -> ApplicationState:
    """Build a snapshot without copying or mutating CFD domain state."""
    if not isinstance(session, CFDXSession):
        raise TypeError("session must be a CFDXSession")
    _require_bool(dirty, "dirty")
    if selection is not None:
        _validate_selection(selection)
    if results is not None:
        _validate_results(results)

    path: str | None = None
    if project_path is not None:
        if isinstance(project_path, (str, os.PathLike)):
            try:
                raw = os.fspath(project_path)
            except Exception as exc:
                raise TypeError("project_path must be a string, path, or None") from exc
        else:
            raise TypeError("project_path must be a string, path, or None")
        if type(raw) is not str:
            raise TypeError("project_path must resolve to a string path")
        path = _require_text(
            str(Path(_require_text(raw, "project_path"))), "project_path"
        )

    capability_items = _iterable_items(capabilities, "capabilities")
    for capability in capability_items:
        _require_text(capability, "capability")
    diagnostics_tuple = _iterable_items(diagnostics, "diagnostics")

    monitor_count = 0
    latest_metrics = None
    execution_error = None
    if controller is not None:
        try:
            latest_metrics = getattr(controller, "latest_metrics", None)
            execution_error = getattr(controller, "error", None)
            monitor_series = getattr(controller, "monitor_series", None)
            samples = (
                getattr(monitor_series, "samples", None)
                if monitor_series is not None
                else None
            )
        except Exception as exc:
            raise TypeError("controller state must be readable") from exc
        if monitor_series is not None:
            # Exact list/tuple only: a hostile subclass lied about its
            # length (negative/huge) and poisoned the sample count.
            if type(samples) not in (list, tuple):
                raise TypeError("controller monitor samples must be a list or tuple")
            monitor_count = len(samples)

    return ApplicationState(
        project=ProjectState(
            name=session.case.name,
            path=path,
            dirty=dirty,
        ),
        simulation_state=session.state,
        case_revision=session.case_revision,
        mesh_revision=session.mesh_revision,
        physics_revision=session.physics_revision,
        numerics_revision=session.numerics_revision,
        requires_restart=session.requires_restart,
        execution=ExecutionState(
            iteration=session.iteration,
            time=session.time,
            latest_metrics=latest_metrics,
            monitor_sample_count=monitor_count,
            error=execution_error,
        ),
        selection=selection if selection is not None else SelectionState(),
        capabilities=capability_items,
        diagnostics=diagnostics_tuple,
        case_tree=_iterable_items(session.case_tree(), "case_tree"),
        workflow=build_workflow_state(session, diagnostics=diagnostics_tuple),
        results=results if results is not None else ResultsState(),
        validation_performed=validation_performed,
        validation_current=validation_current,
        validation_with_mesh=validation_with_mesh,
    )
