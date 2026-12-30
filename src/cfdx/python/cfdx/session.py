"""Headless application session shared by future CLI/TUI/GUI frontends.

The session owns orchestration state and the in-memory numerical restart state
used by the application layer. Numerical kernels remain in C++.
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field
from enum import Enum
from typing import Any

from .case import Case, validated_mpi_ranks
from .dat_io import DatField


class SimulationState(str, Enum):
    CREATED = "CREATED"
    VALIDATING = "VALIDATING"
    READY = "READY"
    RUNNING = "RUNNING"
    PAUSED = "PAUSED"
    STOPPED = "STOPPED"
    CONVERGED = "CONVERGED"
    FAILED = "FAILED"


class ChangeImpact(str, Enum):
    HOT = "HOT"
    RESTART = "RESTART"
    REBUILD = "REBUILD"


def _valid_text(value: object, *, allow_spaces: bool = False) -> bool:
    if not isinstance(value, str) or not value or value != value.strip():
        return False
    if any(
        (character.isspace() and not (allow_spaces and character == " "))
        or ord(character) < 0x20
        or 0x7F <= ord(character) <= 0x9F
        for character in value
    ):
        return False
    try:
        value.encode("utf-8")
    except UnicodeEncodeError:
        return False
    return True


@dataclass(frozen=True)
class CaseNode:
    """Stable logical node in the application case tree."""

    id: str
    label: str
    kind: str
    parent: str | None = None

    def __post_init__(self) -> None:
        if not _valid_text(self.id):
            raise ValueError("case node id must be a non-empty token")
        if not _valid_text(self.label, allow_spaces=True):
            raise ValueError("case node label must be non-empty text")
        if not _valid_text(self.kind):
            raise ValueError("case node kind must be a non-empty token")
        if self.parent is not None and not _valid_text(self.parent):
            raise ValueError("case node parent must be a non-empty token or None")


def _non_negative_int(value: Any, name: str) -> int:
    if isinstance(value, bool):
        raise ValueError(f"{name} must be a non-negative integer")  # noqa: TRY004
    try:
        number = value.__index__()
    except Exception:  # noqa: BLE001 - a hostile __index__ is invalid input
        raise ValueError(f"{name} must be a non-negative integer") from None
    if not isinstance(number, int) or isinstance(number, bool) or number < 0:
        raise ValueError(f"{name} must be a non-negative integer")
    return number


def _non_negative_finite(value: Any, name: str) -> float:
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        raise ValueError(f"{name} must be a non-negative finite number")  # noqa: TRY004
    try:
        number = float(value)
    except Exception:  # noqa: BLE001 - a hostile __float__ is invalid input
        raise ValueError(f"{name} must be a non-negative finite number") from None
    if not math.isfinite(number) or number < 0:
        raise ValueError(f"{name} must be a non-negative finite number")
    return number


@dataclass(frozen=True)
class Checkpoint:
    case_revision: int
    mesh_revision: int
    physics_revision: int
    numerics_revision: int
    iteration: int
    time: float

    def __post_init__(self) -> None:
        for name in (
            "case_revision",
            "mesh_revision",
            "physics_revision",
            "numerics_revision",
            "iteration",
        ):
            object.__setattr__(self, name, _non_negative_int(getattr(self, name), name))
        object.__setattr__(self, "time", _non_negative_finite(self.time, "time"))


@dataclass
class CFDXSession:
    """Single source of truth for headless/TUI/GUI application state."""

    case: Case = field(default_factory=Case)
    state: SimulationState = SimulationState.CREATED
    case_revision: int = 0
    mesh_revision: int = 0
    physics_revision: int = 0
    numerics_revision: int = 0
    iteration: int = 0
    time: float = 0.0
    fields: dict[str, DatField] = field(default_factory=dict)
    field_cell_ids: tuple[int, ...] | None = None
    _requires_restart: bool = False

    def __post_init__(self) -> None:
        if not isinstance(self.case, Case):
            raise ValueError("case must be a Case")  # noqa: TRY004
        if not isinstance(self.state, SimulationState):
            raise ValueError("state must be a SimulationState")  # noqa: TRY004
        for name in (
            "case_revision",
            "mesh_revision",
            "physics_revision",
            "numerics_revision",
            "iteration",
        ):
            setattr(self, name, _non_negative_int(getattr(self, name), name))
        self.time = _non_negative_finite(self.time, "time")
        if not isinstance(self.fields, dict):
            raise ValueError("fields must be a dict of DatField")  # noqa: TRY004
        fields: dict[str, DatField] = {}
        for name, field_value in self.fields.items():
            if not _valid_text(name) or not isinstance(field_value, DatField):
                raise ValueError("fields must be a dict of DatField")
            if field_value.name != name:
                raise ValueError("field name must match its dictionary key")
            fields[name] = field_value
        self.fields = fields
        if self.field_cell_ids is not None:
            if not isinstance(self.field_cell_ids, (tuple, list)):
                raise ValueError("field_cell_ids must be a tuple of cell ids")
            cell_ids = tuple(
                _non_negative_int(cell_id, "field_cell_id")
                for cell_id in self.field_cell_ids
            )
            if len(set(cell_ids)) != len(cell_ids):
                raise ValueError("field_cell_ids must be unique")
            self.field_cell_ids = cell_ids
        if not isinstance(self._requires_restart, bool):
            raise ValueError("_requires_restart must be a bool")  # noqa: TRY004

    def _require_state(self) -> SimulationState:
        if not isinstance(self.state, SimulationState):
            raise ValueError("state must be a SimulationState")  # noqa: TRY004
        return self.state

    def validate(self) -> None:
        if self._require_state() in {
            SimulationState.RUNNING,
            SimulationState.VALIDATING,
        }:
            raise RuntimeError("cannot validate while the session is active")
        self.state = SimulationState.VALIDATING
        try:
            if not isinstance(self.case, Case):
                raise ValueError("case must be a Case")  # noqa: TRY004
            # Same exact-int contract as every launch path. A mutated
            # execution object may raise anything from mpi_ranks access;
            # fail closed instead of leaving the session stuck VALIDATING.
            validated_mpi_ranks(self.case.execution)
        except Exception:  # noqa: BLE001 - invalid configuration, see above
            self.state = SimulationState.FAILED
            raise ValueError("mpi_ranks must be a positive integer") from None
        self.state = SimulationState.READY

    def run(self) -> None:
        if self._require_state() is SimulationState.CREATED:
            self.validate()
        if self.state not in {
            SimulationState.READY,
            SimulationState.PAUSED,
            SimulationState.STOPPED,
        }:
            raise RuntimeError(f"cannot run from state {self.state.value}")
        self.state = SimulationState.RUNNING

    def pause(self) -> None:
        if self._require_state() is SimulationState.RUNNING:
            self.state = SimulationState.PAUSED

    def stop(self) -> None:
        if self._require_state() in {SimulationState.RUNNING, SimulationState.PAUSED}:
            self.state = SimulationState.STOPPED

    def converge(self) -> None:
        if self._require_state() is not SimulationState.RUNNING:
            raise RuntimeError("convergence requires a running session")
        self.state = SimulationState.CONVERGED

    def edit(
        self, key: str, value: Any, impact: ChangeImpact = ChangeImpact.HOT
    ) -> ChangeImpact:
        if self._require_state() in {
            SimulationState.RUNNING,
            SimulationState.VALIDATING,
        }:
            raise RuntimeError("case edits are not allowed while the session is active")
        if not _valid_text(key):
            raise ValueError("key must be a non-empty string")
        if not isinstance(impact, ChangeImpact):
            raise ValueError("impact must be a ChangeImpact")  # noqa: TRY004
        if not isinstance(self.case, Case) or not isinstance(self.case.numerics, dict):
            raise ValueError("case numerics must be a dict")  # noqa: TRY004
        revision = _non_negative_int(self.case_revision, "case_revision")
        self.case.numerics[key] = value
        self.case_revision = revision + 1
        if impact is not ChangeImpact.HOT:
            self._requires_restart = True
        return impact

    @property
    def requires_restart(self) -> bool:
        return self._requires_restart

    def mark_restart_required(self) -> None:
        """Record a non-hot configuration change made through the app layer."""
        if self._require_state() in {
            SimulationState.RUNNING,
            SimulationState.VALIDATING,
        }:
            raise RuntimeError("case edits are not allowed while the session is active")
        self._requires_restart = True

    def acknowledge_restart(self) -> None:
        if self._require_state() in {
            SimulationState.RUNNING,
            SimulationState.VALIDATING,
        }:
            raise RuntimeError("case edits are not allowed while the session is active")
        revision = _non_negative_int(self.numerics_revision, "numerics_revision")
        self._requires_restart = False
        self.numerics_revision = revision + 1

    def advance(self, iterations: int = 1, dt: float = 0.0) -> None:
        if self._require_state() is not SimulationState.RUNNING:
            raise RuntimeError("advance requires a running session")
        count = _non_negative_int(iterations, "iterations")
        step = _non_negative_finite(dt, "dt")
        current_iteration = _non_negative_int(self.iteration, "iteration")
        current_time = _non_negative_finite(self.time, "time")
        try:
            elapsed = step * count if count and step else 0.0
        except OverflowError:
            raise ValueError("time must be a non-negative finite number") from None
        new_time = current_time + elapsed
        if not math.isfinite(new_time):
            raise ValueError("time must be a non-negative finite number")
        self.iteration = current_iteration + count
        self.time = new_time

    def checkpoint(self) -> Checkpoint:
        return Checkpoint(
            case_revision=_non_negative_int(self.case_revision, "case_revision"),
            mesh_revision=_non_negative_int(self.mesh_revision, "mesh_revision"),
            physics_revision=_non_negative_int(
                self.physics_revision, "physics_revision"
            ),
            numerics_revision=_non_negative_int(
                self.numerics_revision, "numerics_revision"
            ),
            iteration=_non_negative_int(self.iteration, "iteration"),
            time=_non_negative_finite(self.time, "time"),
        )

    def case_tree(self) -> tuple[CaseNode, ...]:
        return (
            CaseNode("geometry", "Geometry", "geometry"),
            CaseNode("mesh", "Mesh", "mesh"),
            CaseNode("physics", "Physics", "physics"),
            CaseNode("materials", "Materials", "materials"),
            CaseNode("boundaries", "Boundaries", "boundaries"),
            CaseNode("numerics", "Numerics", "numerics"),
            CaseNode("solver", "Solver", "solver"),
            CaseNode("run", "Run", "run"),
            CaseNode("monitors", "Monitors", "monitors"),
            CaseNode("results", "Results", "results"),
            CaseNode("reports", "Reports", "reports"),
        )
