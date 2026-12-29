"""Read-only application snapshots for GUI, TUI, and CLI clients."""

from __future__ import annotations

import os
from collections.abc import Iterable, Mapping
from dataclasses import dataclass
from math import isfinite
from pathlib import Path
from typing import TYPE_CHECKING, Any

from ..session import CaseNode, CFDXSession, SimulationState
from .results import ResultsState
from .workflow import WorkflowStepState, build_workflow_state

if TYPE_CHECKING:
    from ..execution import ExecutionController


def _require_text(value: Any, what: str, *, allow_empty: bool = False) -> str:
    if not isinstance(value, str) or (not allow_empty and not value.strip()):
        raise ValueError(
            f"{what} must be a {'string' if allow_empty else 'non-empty string'}"
        )
    try:
        value.encode("utf-8")
    except UnicodeEncodeError as exc:
        raise ValueError(f"{what} must be encodable as UTF-8") from exc
    return value


def _require_optional_text(value: Any, what: str) -> str | None:
    if value is None:
        return None
    return _require_text(value, what, allow_empty=True)


def _require_bool(value: Any, what: str) -> bool:
    if not isinstance(value, bool):
        raise TypeError(f"{what} must be a bool")
    return value


def _require_count(value: Any, what: str) -> int:
    if isinstance(value, bool) or not isinstance(value, int) or value < 0:
        raise ValueError(f"{what} must be a non-negative integer")
    return value


def _require_tuple(value: Any, what: str, item_type: type | None = None) -> tuple:
    if isinstance(value, (str, bytes, Mapping)) or not isinstance(value, (tuple, list)):
        raise TypeError(f"{what} must be a tuple")
    items = tuple(value)
    if item_type is not None and not all(isinstance(item, item_type) for item in items):
        raise TypeError(f"{what} must contain only {item_type.__name__}")
    return items


@dataclass(frozen=True)
class ProjectState:
    name: str
    path: str | None
    dirty: bool

    def __post_init__(self) -> None:
        _require_text(self.name, "project name", allow_empty=True)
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
        if isinstance(self.time, bool) or not isinstance(self.time, (int, float)):
            raise TypeError("execution time must be a number")
        if not isfinite(self.time):
            raise ValueError("execution time must be finite")
        object.__setattr__(self, "time", float(self.time))
        _require_count(self.monitor_sample_count, "monitor sample count")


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
    case_tree: tuple[Any, ...]
    workflow: tuple[WorkflowStepState, ...]
    results: ResultsState
    # A successful setup-validator invocation, not a physical qualification.
    # Retains the difference between no errors and no validation performed.
    validation_performed: bool = False
    validation_current: bool = False
    validation_with_mesh: bool = False

    def __post_init__(self) -> None:
        if not isinstance(self.project, ProjectState):
            raise TypeError("project must be a ProjectState")
        if not isinstance(self.simulation_state, SimulationState):
            raise TypeError("simulation_state must be a SimulationState")
        for name in (
            "case_revision",
            "mesh_revision",
            "physics_revision",
            "numerics_revision",
        ):
            _require_count(getattr(self, name), name)
        _require_bool(self.requires_restart, "requires_restart")
        if not isinstance(self.execution, ExecutionState):
            raise TypeError("execution must be an ExecutionState")
        if not isinstance(self.selection, SelectionState):
            raise TypeError("selection must be a SelectionState")
        capabilities = _require_tuple(self.capabilities, "capabilities", str)
        for capability in capabilities:
            _require_text(capability, "capability")
        object.__setattr__(self, "capabilities", capabilities)
        object.__setattr__(
            self, "diagnostics", _require_tuple(self.diagnostics, "diagnostics")
        )
        object.__setattr__(
            self, "case_tree", _require_tuple(self.case_tree, "case_tree", CaseNode)
        )
        object.__setattr__(
            self,
            "workflow",
            _require_tuple(self.workflow, "workflow", WorkflowStepState),
        )
        if not isinstance(self.results, ResultsState):
            raise TypeError("results must be a ResultsState")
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
    try:
        return tuple(value)
    except TypeError as exc:
        raise TypeError(f"{what} must be an iterable") from exc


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
    if selection is not None and not isinstance(selection, SelectionState):
        raise TypeError("selection must be a SelectionState or None")
    if results is not None and not isinstance(results, ResultsState):
        raise TypeError("results must be a ResultsState or None")

    path: str | None = None
    if project_path is not None:
        if isinstance(project_path, (str, os.PathLike)):
            raw = os.fspath(project_path)
        else:
            raise TypeError("project_path must be a string, path, or None")
        if not isinstance(raw, str):
            raise TypeError("project_path must resolve to a string path")
        path = str(Path(_require_text(raw, "project_path")))

    capability_items = _iterable_items(capabilities, "capabilities")
    for capability in capability_items:
        _require_text(capability, "capability")
    diagnostics_tuple = _iterable_items(diagnostics, "diagnostics")

    monitor_count = 0
    latest_metrics = None
    execution_error = None
    if controller is not None:
        latest_metrics = getattr(controller, "latest_metrics", None)
        execution_error = getattr(controller, "error", None)
        monitor_series = getattr(controller, "monitor_series", None)
        if monitor_series is not None:
            samples = getattr(monitor_series, "samples", None)
            if not isinstance(samples, (list, tuple)):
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
        capabilities=tuple(sorted(set(capability_items))),
        diagnostics=diagnostics_tuple,
        case_tree=_iterable_items(session.case_tree(), "case_tree"),
        workflow=build_workflow_state(session, diagnostics=diagnostics_tuple),
        results=results if results is not None else ResultsState(),
        validation_performed=validation_performed,
        validation_current=validation_current,
        validation_with_mesh=validation_with_mesh,
    )
