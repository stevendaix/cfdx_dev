"""Headless post-processing capability registry shared by GUI, TUI and CLI.

The registry is metadata only: existing numerical/post-processing implementations remain
authoritative. GUI and other frontends enumerate this registry instead of maintaining
their own lists of derived fields, mesh-quality metrics or probe quantities.

The registry entries are *capability declarations*. A spec's ``availability`` is
"available" only when the quantity can actually be produced from a real production
dataset; "conditional" means it is computable but only from a richer artifact (a DAT
checkpoint) than the readable VTU result series. The registry never computes a value:
:func:`execute_derived` is the executable counterpart for derived fields, and it is
intentionally kept separate so the registry stays a pure metadata contract that
frontends can enumerate without importing the computation layer.

Mesh-quality metrics are declared with ``computation_owner =
"cfdx::core::compute_face_quality"``: the C++ geometry kernel owns them, and the
Python application layer must not re-derive skewness or non-orthogonality. The
registry is the only place a frontend learns that ownership, so it is also the
place that pins it.
"""

from __future__ import annotations

import math
import unicodedata
from collections.abc import Iterable
from dataclasses import dataclass, field
from typing import Protocol

from ..derived import derived_vector_magnitude

# Bounds mirror the results contracts frontends render this registry
# alongside: displayed names/ids get the same 1024-char cap and clean-text
# rules, and collections the same 4096 cap.
_MAX_TEXT_CHARS = 1024
_MAX_INPUTS = 4096
_MAX_SPECS = 4096


class FieldDataset(Protocol):
    """Minimal read interface for the dataset a derived field is computed over."""

    def get(self, name: str) -> object | None: ...

    def names(self) -> tuple[str, ...]: ...


def _vector_field(dataset: object, name: str) -> tuple[tuple[float, ...], ...]:
    """Read a vector field as a tuple of per-cell component tuples.

    The production solver stores ``U`` as one cell field with three components
    per cell (``Field<double, Location::CELL>(n, "U", "m/s", 3)`` in
    ``apps/production_solver/main.cpp``), so a magnitude over the velocity must
    consume the vector array component-wise rather than three separately named
    scalars.
    """
    getter = getattr(dataset, "get", None)
    if not callable(getter):
        raise TypeError("dataset must expose a .get(name) accessor")
    raw = getter(name)
    if raw is None:
        raise KeyError(name)
    # Exact list/tuple and exact numbers: hostile subclasses crashed
    # iteration/conversion with a raw RuntimeError.
    if type(raw) not in (list, tuple) or not raw:
        raise TypeError(f"field {name!r} is not a vector field")
    cells: list[tuple[float, ...]] = []
    for cell in raw:
        if type(cell) not in (list, tuple):
            raise TypeError(f"field {name!r} is not a vector field")
        components: list[float] = []
        for value in cell:
            # No coercion: a string cell ("345") or numeric strings must not
            # silently become components, and bool is not a velocity.
            if type(value) not in (int, float):
                raise ValueError(f"field {name!r} must contain finite numbers")
            try:
                number = float(value)
            except OverflowError as exc:
                raise ValueError(f"field {name!r} must contain finite numbers") from exc
            if not math.isfinite(number):
                raise ValueError(f"field {name!r} must contain finite numbers")
            components.append(number)
        cells.append(tuple(components))
    return tuple(cells)


@dataclass(frozen=True)
class _DerivedExecutor:
    stable_id: str
    source_field: str
    func: object


_DERIVED_EXECUTABLE: dict[str, _DerivedExecutor] = {
    "derived:u_magnitude": _DerivedExecutor(
        "derived:u_magnitude", "U", derived_vector_magnitude
    ),
}


def execute_derived(stable_id: str, dataset: FieldDataset) -> tuple[float, ...]:
    """Compute a declared derived field from a real dataset array.

    Only stable_ids declared in :data:`_DERIVED_EXECUTABLE` are accepted; every
    other id raises ``KeyError`` so a frontend cannot silently compute an
    unregistered quantity. The function performs no numerical tolerance checks:
    it is a pure arithmetic helper, and validation is the caller's responsibility.
    """
    if type(stable_id) is not str:
        raise ValueError("derived stable_id must be a string")
    spec = _DERIVED_EXECUTABLE.get(stable_id)
    if spec is None:
        # No echo: an unknown id can be arbitrarily long.
        raise KeyError("no executable derived field for the given stable_id")
    return spec.func(_vector_field(dataset, spec.source_field))


_ALLOWED_CATEGORIES = frozenset(
    {
        "native_field",
        "derived_field",
        "mesh_quality",
        "probe",
        "integration",
        "engineering",
        "report",
    }
)
_ALLOWED_AVAILABILITY = frozenset({"available", "conditional", "unavailable"})
_ALLOWED_STATUS = frozenset(
    {"planned", "implemented", "verified", "validated", "qualified"}
)


def _require_text(value: object, label: str, *, token: bool = False) -> str:
    # Exact str: a hostile subclass overriding strip/hash crashed
    # validation and the registry lookups with a raw RuntimeError.
    if type(value) is not str:
        raise ValueError(f"post-processing {label} must be a string")
    if not value.strip():
        raise ValueError(f"post-processing {label} must not be empty")
    if len(value) > _MAX_TEXT_CHARS:
        raise ValueError(f"post-processing {label} is too long")
    if token and value != value.strip():
        raise ValueError(f"post-processing {label} must not have surrounding space")
    if any(
        unicodedata.category(char).startswith("C")
        or unicodedata.category(char) in {"Zl", "Zp"}
        or (token and char.isspace())
        for char in value
    ):
        raise ValueError(f"post-processing {label} must not contain control characters")
    return value


def _require_choice(value: object, label: str, allowed: frozenset[str]) -> str:
    # Exact str before the set lookup, and no echo of the rejected value
    # (arbitrarily long, or a hostile __repr__) in the message.
    if type(value) is not str or value not in allowed:
        raise ValueError(f"unsupported post-processing {label}")
    return value


@dataclass(frozen=True)
class PostProcessingSpec:
    """Stable metadata contract for one post-processing quantity/capability."""

    stable_id: str
    name: str
    category: str
    units: str | None
    inputs: tuple[str, ...]
    availability: str
    computation_owner: str
    validation_status: str

    def __post_init__(self) -> None:
        _require_text(self.stable_id, "stable_id", token=True)
        _require_text(self.name, "name")
        _require_choice(self.category, "category", _ALLOWED_CATEGORIES)
        if self.units is not None:
            _require_text(self.units, "units", token=True)
        if type(self.inputs) not in (list, tuple) or len(self.inputs) > _MAX_INPUTS:
            raise ValueError(
                "post-processing inputs must be a list or tuple of strings"
            )
        inputs = tuple(_require_text(item, "input", token=True) for item in self.inputs)
        if len(set(inputs)) != len(inputs):
            raise ValueError("post-processing inputs must be unique")
        object.__setattr__(self, "inputs", inputs)
        _require_choice(self.availability, "availability", _ALLOWED_AVAILABILITY)
        _require_choice(self.validation_status, "validation status", _ALLOWED_STATUS)
        _require_text(self.computation_owner, "computation_owner", token=True)

    def to_dict(self) -> dict[str, object]:
        return {
            "stable_id": self.stable_id,
            "name": self.name,
            "category": self.category,
            "units": self.units,
            "inputs": list(self.inputs),
            "availability": self.availability,
            "computation_owner": self.computation_owner,
            "validation_status": self.validation_status,
        }


@dataclass
class PostProcessingRegistry:
    """Authoritative registry of post-processing capabilities."""

    _specs: dict[str, PostProcessingSpec] = field(default_factory=dict)

    def __post_init__(self) -> None:
        if type(self._specs) is not dict or len(self._specs) > _MAX_SPECS:
            raise ValueError("post-processing registry specs must be a dict")
        specs: dict[str, PostProcessingSpec] = {}
        for stable_id, spec in self._specs.items():
            if (
                type(stable_id) is not str
                or not isinstance(spec, PostProcessingSpec)
                or stable_id != spec.stable_id
            ):
                raise ValueError(
                    "post-processing registry keys must match spec stable_ids"
                )
            specs[stable_id] = spec
        # Copy so later mutation of the caller's dict cannot rewrite the
        # registry behind its back.
        self._specs = specs

    def register(self, spec: PostProcessingSpec) -> None:
        if not isinstance(spec, PostProcessingSpec):
            raise ValueError("post-processing spec must be a PostProcessingSpec")  # noqa: TRY004
        if spec.stable_id in self._specs:
            raise ValueError(
                f"post-processing stable_id already registered: {spec.stable_id!r}"
            )
        if len(self._specs) >= _MAX_SPECS:
            raise ValueError("post-processing registry is full")
        self._specs[spec.stable_id] = spec

    def get(self, stable_id: str) -> PostProcessingSpec:
        if type(stable_id) is not str:
            raise ValueError("post-processing stable_id must be a string")
        try:
            return self._specs[stable_id]
        except KeyError as exc:
            raise KeyError("unknown post-processing capability") from exc

    def all(self) -> tuple[PostProcessingSpec, ...]:
        return tuple(self._specs[key] for key in sorted(self._specs))

    def by_category(self, category: str) -> tuple[PostProcessingSpec, ...]:
        _require_choice(category, "category", _ALLOWED_CATEGORIES)
        return tuple(spec for spec in self.all() if spec.category == category)

    def available(self) -> tuple[PostProcessingSpec, ...]:
        return tuple(spec for spec in self.all() if spec.availability == "available")

    def extend(self, specs: Iterable[PostProcessingSpec]) -> None:
        if isinstance(specs, (str, bytes)):
            raise ValueError("post-processing specs must be an iterable of specs")  # noqa: TRY004
        # Bounded collection: an unbounded/hostile iterable must not be
        # materialised whole before the registry cap applies.
        collected: list[PostProcessingSpec] = []
        try:
            for spec in specs:
                collected.append(spec)
                if len(self._specs) + len(collected) > _MAX_SPECS:
                    raise ValueError("post-processing registry is full")
        except ValueError:
            raise
        except Exception as exc:
            raise ValueError(
                "post-processing specs must be an iterable of specs"
            ) from exc
        batch = tuple(collected)
        # Validate the whole batch before registering any of it, so a bad
        # or duplicate entry cannot leave a half-extended registry.
        seen: set[str] = set()
        for spec in batch:
            if not isinstance(spec, PostProcessingSpec):
                raise ValueError("post-processing spec must be a PostProcessingSpec")  # noqa: TRY004
            if spec.stable_id in self._specs or spec.stable_id in seen:
                raise ValueError(
                    f"post-processing stable_id already registered: {spec.stable_id!r}"
                )
            seen.add(spec.stable_id)
        for spec in batch:
            self._specs[spec.stable_id] = spec


def build_post_processing_registry() -> PostProcessingRegistry:
    """Build the registry from already implemented CFDX post-processing owners."""

    registry = PostProcessingRegistry()

    registry.extend(
        (
            PostProcessingSpec(
                stable_id="field:p",
                name="Pressure",
                category="native_field",
                units="Pa",
                inputs=(),
                availability="available",
                computation_owner="cfdx::core::field",
                validation_status="verified",
            ),
            PostProcessingSpec(
                stable_id="field:U",
                name="Velocity",
                category="native_field",
                units="m/s",
                inputs=(),
                # The production solver's per-iteration VTU frames carry pressure
                # only (see ``apps/production_solver/main.cpp``: the
                # ``iteration_output_callback`` writes ``{{"p", pressure}}``).
                # Velocity is available through a loaded DAT checkpoint, not
                # through the readable result series, so the GUI must not
                # advertise it as a selectable VTU field.
                availability="conditional",
                computation_owner="cfdx::core::field",
                validation_status="verified",
            ),
            PostProcessingSpec(
                stable_id="derived:u_magnitude",
                name="Velocity magnitude",
                category="derived_field",
                units="m/s",
                inputs=("U",),
                availability="conditional",
                computation_owner="cfdx.python.application.postprocessing.execute_derived",
                validation_status="verified",
            ),
            PostProcessingSpec(
                stable_id="mesh_quality:skewness",
                name="Face skewness",
                category="mesh_quality",
                units=None,
                inputs=("face_centre", "owner_centre", "neighbour_centre", "Sf"),
                # The C++ kernel cfdx::core::compute_face_quality owns this
                # computation and the Python layer must not re-derive it. It is
                # "conditional" rather than "available" because there is not
                # yet an export path that exposes the kernel's per-face values
                # through the results contract; the registry is capability
                # declaration, not executable evidence, and must not imply a
                # path that does not exist.
                availability="conditional",
                computation_owner="cfdx::core::compute_face_quality",
                validation_status="verified",
            ),
            PostProcessingSpec(
                stable_id="mesh_quality:non_orthogonality",
                name="Face non-orthogonality",
                category="mesh_quality",
                units="rad",
                inputs=("face_centre", "owner_centre", "neighbour_centre", "Sf"),
                availability="conditional",
                computation_owner="cfdx::core::compute_face_quality",
                validation_status="verified",
            ),
            PostProcessingSpec(
                stable_id="probe:p",
                name="Point pressure probe",
                category="probe",
                units="Pa",
                inputs=("point", "p"),
                availability="available",
                computation_owner="cfdx.python.probe.ProbeField.PRESSURE",
                validation_status="validated",
            ),
            PostProcessingSpec(
                stable_id="probe:u_x",
                name="Point velocity X probe",
                category="probe",
                units="m/s",
                inputs=("point", "u_x"),
                availability="available",
                computation_owner="cfdx.python.probe.ProbeField.U_X",
                validation_status="verified",
            ),
            PostProcessingSpec(
                stable_id="probe:u_y",
                name="Point velocity Y probe",
                category="probe",
                units="m/s",
                inputs=("point", "u_y"),
                availability="available",
                computation_owner="cfdx.python.probe.ProbeField.U_Y",
                validation_status="verified",
            ),
            PostProcessingSpec(
                stable_id="probe:u_z",
                name="Point velocity Z probe",
                category="probe",
                units="m/s",
                inputs=("point", "u_z"),
                availability="available",
                computation_owner="cfdx.python.probe.ProbeField.U_Z",
                validation_status="verified",
            ),
            PostProcessingSpec(
                stable_id="probe:u_mag",
                name="Point velocity magnitude probe",
                category="probe",
                units="m/s",
                inputs=("point", "u_mag"),
                availability="available",
                computation_owner="cfdx.python.probe.ProbeField.U_MAGNITUDE",
                validation_status="verified",
            ),
        )
    )
    return registry
