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
    if not isinstance(raw, (list, tuple)) or not raw:
        raise TypeError(f"field {name!r} is not a vector field")
    cells: list[tuple[float, ...]] = []
    for cell in raw:
        if not isinstance(cell, (list, tuple)):
            raise TypeError(f"field {name!r} is not a vector field")
        components: list[float] = []
        for value in cell:
            # No coercion: a string cell ("345") or numeric strings must not
            # silently become components, and bool is not a velocity.
            if isinstance(value, bool) or not isinstance(value, (int, float)):
                raise ValueError(f"field {name!r} must contain finite numbers")  # noqa: TRY004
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
    if not isinstance(stable_id, str):
        raise ValueError("derived stable_id must be a string")  # noqa: TRY004
    spec = _DERIVED_EXECUTABLE.get(stable_id)
    if spec is None:
        raise KeyError(f"no executable derived field for: {stable_id!r}")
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
    if not isinstance(value, str):
        raise ValueError(f"post-processing {label} must be a string")  # noqa: TRY004
    if not value.strip():
        raise ValueError(f"post-processing {label} must not be empty")
    if token and value != value.strip():
        raise ValueError(f"post-processing {label} must not have surrounding space")
    if any(
        unicodedata.category(char).startswith("C") or (token and char.isspace())
        for char in value
    ):
        raise ValueError(f"post-processing {label} must not contain control characters")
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
        if (
            not isinstance(self.category, str)
            or self.category not in _ALLOWED_CATEGORIES
        ):
            raise ValueError(f"unsupported post-processing category: {self.category!r}")
        if self.units is not None:
            _require_text(self.units, "units", token=True)
        if not isinstance(self.inputs, (list, tuple)):
            raise ValueError(  # noqa: TRY004
                "post-processing inputs must be a list or tuple of strings"
            )
        inputs = tuple(_require_text(item, "input", token=True) for item in self.inputs)
        if len(set(inputs)) != len(inputs):
            raise ValueError("post-processing inputs must be unique")
        object.__setattr__(self, "inputs", inputs)
        if (
            not isinstance(self.availability, str)
            or self.availability not in _ALLOWED_AVAILABILITY
        ):
            raise ValueError(
                f"unsupported post-processing availability: {self.availability!r}"
            )
        if (
            not isinstance(self.validation_status, str)
            or self.validation_status not in _ALLOWED_STATUS
        ):
            raise ValueError(
                f"unsupported post-processing validation status: {self.validation_status!r}"
            )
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
        if not isinstance(self._specs, dict):
            raise ValueError("post-processing registry specs must be a dict")  # noqa: TRY004
        specs: dict[str, PostProcessingSpec] = {}
        for stable_id, spec in self._specs.items():
            if not isinstance(spec, PostProcessingSpec) or stable_id != spec.stable_id:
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
        self._specs[spec.stable_id] = spec

    def get(self, stable_id: str) -> PostProcessingSpec:
        if not isinstance(stable_id, str):
            raise ValueError("post-processing stable_id must be a string")  # noqa: TRY004
        try:
            return self._specs[stable_id]
        except KeyError as exc:
            raise KeyError(
                f"unknown post-processing capability: {stable_id!r}"
            ) from exc

    def all(self) -> tuple[PostProcessingSpec, ...]:
        return tuple(self._specs[key] for key in sorted(self._specs))

    def by_category(self, category: str) -> tuple[PostProcessingSpec, ...]:
        if not isinstance(category, str) or category not in _ALLOWED_CATEGORIES:
            raise ValueError(f"unsupported post-processing category: {category!r}")
        return tuple(spec for spec in self.all() if spec.category == category)

    def available(self) -> tuple[PostProcessingSpec, ...]:
        return tuple(spec for spec in self.all() if spec.availability == "available")

    def extend(self, specs: Iterable[PostProcessingSpec]) -> None:
        if isinstance(specs, (str, bytes)):
            raise ValueError("post-processing specs must be an iterable of specs")  # noqa: TRY004
        try:
            batch = tuple(specs)
        except TypeError as exc:
            raise ValueError(
                "post-processing specs must be an iterable of specs"
            ) from exc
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
