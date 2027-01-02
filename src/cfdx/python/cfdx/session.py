"""Headless application session shared by future CLI/TUI/GUI frontends.

The session owns orchestration state and the in-memory numerical restart state
used by the application layer. Numerical kernels remain in C++.
"""

from __future__ import annotations

import math
import unicodedata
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


# Text here is displayed (case tree) or routed into case state (edit
# keys, field names), so it follows the neighbouring clean-text
# contracts (application commands/state): exact str only -- a hostile
# subclass overriding strip crashed validation with a raw RuntimeError
# -- no bidi/format or line/paragraph separators, bounded length.
_MAX_TEXT_CHARS = 1024
_MAX_FIELDS = 4096
# Revisions/iteration use the int64 bound checkpoint serialization
# already enforces, cell ids the DAT UInt64 bound; an unbounded count
# (10**5000) poisons int->str formatting in every consumer.
_MAX_COUNT = 2**63 - 1
_MAX_CELL_ID = 2**64 - 1
_UNCLEAN_CATEGORIES = frozenset({"Cc", "Cf", "Cs", "Zl", "Zp"})


def _valid_text(value: object, *, allow_spaces: bool = False) -> bool:
    if type(value) is not str or not value or len(value) > _MAX_TEXT_CHARS:
        return False
    if value != value.strip():
        return False
    return not any(
        (character.isspace() and not (allow_spaces and character == " "))
        or unicodedata.category(character) in _UNCLEAN_CATEGORIES
        for character in value
    )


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


def _non_negative_int(value: Any, name: str, max_value: int = _MAX_COUNT) -> int:
    if isinstance(value, bool):
        raise ValueError(f"{name} must be a non-negative integer")  # noqa: TRY004
    try:
        number = value.__index__()
    except Exception:  # noqa: BLE001 - a hostile __index__ is invalid input
        raise ValueError(f"{name} must be a non-negative integer") from None
    if not isinstance(number, int) or isinstance(number, bool):
        raise ValueError(f"{name} must be a non-negative integer")  # noqa: TRY004
    # Normalize through the C slot: __index__ may return an int subclass
    # whose comparisons raise later, in consumers.
    number = int.__int__(number)
    if number < 0:
        raise ValueError(f"{name} must be a non-negative integer")
    if number > max_value:
        raise ValueError(f"{name} must fit in int64")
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
    # Normalize -0.0 so checkpoints/snapshots never carry a signed zero.
    return 0.0 if number == 0 else number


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
        if type(self.case) is not Case:
            raise ValueError("case must be a Case")
        if type(self.state) is not SimulationState:
            raise ValueError("state must be a SimulationState")
        for name in (
            "case_revision",
            "mesh_revision",
            "physics_revision",
            "numerics_revision",
            "iteration",
        ):
            setattr(self, name, _non_negative_int(getattr(self, name), name))
        self.time = _non_negative_finite(self.time, "time")
        # Exact dict/DatField only: hostile subclasses raised raw
        # RuntimeError from items()/name access during validation.
        if type(self.fields) is not dict or len(self.fields) > _MAX_FIELDS:
            raise ValueError("fields must be a dict of DatField")
        fields: dict[str, DatField] = {}
        cell_count: int | None = None
        for name, field_value in self.fields.items():
            if not _valid_text(name) or type(field_value) is not DatField:
                raise ValueError("fields must be a dict of DatField")
            field_name = getattr(field_value, "name", None)
            if type(field_name) is not str or field_name != name:
                raise ValueError("field name must match its dictionary key")
            # Rebuild, like DatRestart: a field mutated after its own
            # construction (dimension, values list) entered the session
            # as poison, and the stored alias let later caller mutation
            # poison it too. DatField stores values as an exact list.
            raw_values = getattr(field_value, "values", None)
            if type(raw_values) is not list:
                raise ValueError("fields must be a dict of DatField")
            rebuilt = DatField(
                name, getattr(field_value, "dimension", None), list(raw_values)
            )
            # Fields share one cell ordering (field_cell_ids): counts
            # disagreeing with each other silently misalign consumers.
            field_cells = len(rebuilt.values) // rebuilt.dimension
            if cell_count is None:
                cell_count = field_cells
            elif field_cells != cell_count:
                raise ValueError("fields must share the same cell count")
            fields[name] = rebuilt
        self.fields = fields
        if self.field_cell_ids is not None:
            if type(self.field_cell_ids) not in (tuple, list):
                raise ValueError("field_cell_ids must be a tuple of cell ids")
            cell_ids = tuple(
                _non_negative_int(cell_id, "field_cell_id", _MAX_CELL_ID)
                for cell_id in self.field_cell_ids
            )
            if len(set(cell_ids)) != len(cell_ids):
                raise ValueError("field_cell_ids must be unique")
            if cell_ids and cell_count is None:
                raise ValueError("field_cell_ids require fields")
            if cell_count is not None and len(cell_ids) != cell_count:
                raise ValueError("field_cell_ids must match the field cell count")
            self.field_cell_ids = cell_ids
        if not isinstance(self._requires_restart, bool):
            raise ValueError("_requires_restart must be a bool")  # noqa: TRY004

    def _require_state(self) -> SimulationState:
        if type(self.state) is not SimulationState:
            raise ValueError("state must be a SimulationState")
        return self.state

    def validate(self) -> None:
        if self._require_state() in {
            SimulationState.RUNNING,
            SimulationState.VALIDATING,
        }:
            raise RuntimeError("cannot validate while the session is active")
        self.state = SimulationState.VALIDATING
        try:
            if type(self.case) is not Case:
                raise ValueError("case must be a Case")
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
        # Exact Case/dict only, checked before any mutation: a hostile
        # numerics mapping mutated the case and then raised raw, leaving
        # the edit applied with the revision unincremented.
        if type(self.case) is not Case or type(self.case.numerics) is not dict:
            raise ValueError("case numerics must be a dict")
        revision = _non_negative_int(self.case_revision, "case_revision")
        if revision >= _MAX_COUNT:
            raise ValueError("case_revision must leave room for the increment")
        self.case.numerics[key] = value
        self.case_revision = revision + 1
        if impact is not ChangeImpact.HOT:
            self._requires_restart = True
        return impact

    @property
    def requires_restart(self) -> bool:
        if type(self._requires_restart) is not bool:
            raise ValueError("_requires_restart must be a bool")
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
        if revision >= _MAX_COUNT:
            raise ValueError("numerics_revision must leave room for the increment")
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
        if current_iteration + count > _MAX_COUNT:
            raise ValueError("iteration must be a non-negative integer")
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
