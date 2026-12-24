"""Headless application session shared by future CLI/TUI/GUI frontends.

The session owns orchestration state and the in-memory numerical restart state
used by the application layer. Numerical kernels remain in C++.
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field
from enum import Enum
from typing import Any

from .case import Case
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


@dataclass(frozen=True)
class CaseNode:
    """Stable logical node in the application case tree."""

    id: str
    label: str
    kind: str
    parent: str | None = None


def _non_negative_int(value: Any, name: str) -> int:
    if isinstance(value, bool):
        raise ValueError(f"{name} must be a non-negative integer")  # noqa: TRY004
    try:
        number = value.__index__()
    except AttributeError:
        raise ValueError(f"{name} must be a non-negative integer")
    if not isinstance(number, int) or isinstance(number, bool) or number < 0:
        raise ValueError(f"{name} must be a non-negative integer")
    return number


def _non_negative_finite(value: Any, name: str) -> float:
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        raise ValueError(f"{name} must be a non-negative finite number")  # noqa: TRY004
    try:
        number = float(value)
    except OverflowError:
        raise ValueError(f"{name} must be a non-negative finite number")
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
        if not isinstance(self._requires_restart, bool):
            raise ValueError("_requires_restart must be a bool")  # noqa: TRY004

    def validate(self) -> None:
        if self.state in {SimulationState.RUNNING, SimulationState.VALIDATING}:
            raise RuntimeError("cannot validate while the session is active")
        self.state = SimulationState.VALIDATING
        try:
            ranks = _non_negative_int(self.case.execution.mpi_ranks, "mpi_ranks")
        except ValueError:
            ranks = 0
        if ranks < 1:
            self.state = SimulationState.FAILED
            raise ValueError("mpi_ranks must be a positive integer")
        self.state = SimulationState.READY

    def run(self) -> None:
        if self.state is SimulationState.CREATED:
            self.validate()
        if self.state not in {
            SimulationState.READY,
            SimulationState.PAUSED,
            SimulationState.STOPPED,
        }:
            raise RuntimeError(f"cannot run from state {self.state.value}")
        self.state = SimulationState.RUNNING

    def pause(self) -> None:
        if self.state is SimulationState.RUNNING:
            self.state = SimulationState.PAUSED

    def stop(self) -> None:
        if self.state in {SimulationState.RUNNING, SimulationState.PAUSED}:
            self.state = SimulationState.STOPPED

    def converge(self) -> None:
        if self.state is not SimulationState.RUNNING:
            raise RuntimeError("convergence requires a running session")
        self.state = SimulationState.CONVERGED

    def edit(
        self, key: str, value: Any, impact: ChangeImpact = ChangeImpact.HOT
    ) -> ChangeImpact:
        if self.state in {SimulationState.RUNNING, SimulationState.VALIDATING}:
            raise RuntimeError("case edits are not allowed while the session is active")
        if not isinstance(key, str) or not key.strip():
            raise ValueError("key must be a non-empty string")
        if not isinstance(impact, ChangeImpact):
            raise ValueError("impact must be a ChangeImpact")  # noqa: TRY004
        self.case.numerics[key] = value
        self.case_revision += 1
        if impact is not ChangeImpact.HOT:
            self._requires_restart = True
        return impact

    @property
    def requires_restart(self) -> bool:
        return self._requires_restart

    def mark_restart_required(self) -> None:
        """Record a non-hot configuration change made through the app layer."""
        if self.state in {SimulationState.RUNNING, SimulationState.VALIDATING}:
            raise RuntimeError("case edits are not allowed while the session is active")
        self._requires_restart = True

    def acknowledge_restart(self) -> None:
        if self.state in {SimulationState.RUNNING, SimulationState.VALIDATING}:
            raise RuntimeError("case edits are not allowed while the session is active")
        self._requires_restart = False
        self.numerics_revision = (
            _non_negative_int(self.numerics_revision, "numerics_revision") + 1
        )

    def advance(self, iterations: int = 1, dt: float = 0.0) -> None:
        if self.state is not SimulationState.RUNNING:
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
