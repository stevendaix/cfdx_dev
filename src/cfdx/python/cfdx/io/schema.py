"""Typed case setup/configuration schema for CFDX I/O converters.

This module defines the CFDX intermediate representation (IR) that all solver
adapters translate external formats into. The schema is versioned and uses
Pydantic for strong typing and validation.

Corresponds to the C++ headers:
  src/cfdx_io/case_schema.h
"""

from __future__ import annotations

import math
import operator
import re
import unicodedata
from enum import Enum
from numbers import Real
from typing import Annotated, Any, Literal

from pydantic import (
    BaseModel,
    BeforeValidator,
    ConfigDict,
    Field,
    ValidationInfo,
    field_validator,
    model_validator,
)


def _exact_float(value: Any) -> float:
    """JSON number exactly: reject bool/str lookalikes (True, "1.2").

    Pydantic's lax float coercion would silently turn ``True`` into a
    density of 1.0 and a quoted number into a physical quantity, hiding a
    malformed source artifact instead of failing closed.
    """
    if isinstance(value, (bool, str, bytes)):
        raise ValueError("value must be a number")  # noqa: TRY004
    if isinstance(value, Real):
        candidate: Real = value
    else:
        try:
            candidate = operator.index(value)
        except Exception:  # noqa: BLE001 - hostile hook, fail closed
            raise ValueError("value must be a number") from None
    try:
        return float(candidate)
    except OverflowError:
        raise ValueError("value must be a finite number") from None
    except Exception:  # noqa: BLE001 - hostile hook, fail closed
        # A hostile __float__ must fail closed, not leak its own error.
        raise ValueError("value must be a number") from None


def _exact_int(value: Any) -> int:
    """JSON integer exactly: reject bool/str/float lookalikes."""
    if isinstance(value, (bool, str, bytes, float)):
        raise ValueError("value must be an integer")  # noqa: TRY004
    try:
        return int(operator.index(value))
    except Exception:  # noqa: BLE001 - hostile hook, fail closed
        # A hostile __index__ must fail closed, not leak its own error.
        raise ValueError("value must be an integer") from None


_MAX_TEXT_CHARS = 4096
_MAX_ITEMS = 100_000
# Dict fields whose values are free-form source text (adapters store whole
# source dictionaries as JSON in source_metadata): only UTF-8 is enforced
# on the values, while keys stay identifier-like.
_FREE_TEXT_VALUE_FIELDS = frozenset(
    {"extra_properties", "raw_params", "source_metadata"}
)


def _check_text(value: str, *, free: bool = False, whitespace_ok: bool = False) -> None:
    """Reject text that cannot be encoded as UTF-8 (lone surrogates).

    Such a value would otherwise survive construction and only crash (or
    be silently mangled) when the setup is serialised into the HDF5
    ``case_setup_json`` attribute. Identifier-like text additionally
    rejects control/format characters (log and display forging through
    patch or model names) and is length-bounded like the neighbouring
    setup schema.
    """
    try:
        value.encode("utf-8")
    except UnicodeEncodeError:
        raise ValueError("text must be encodable as UTF-8") from None
    if free:
        return
    if len(value) > _MAX_TEXT_CHARS:
        raise ValueError("text is too long")
    if any(
        unicodedata.category(char) in ("Cc", "Cf", "Zl", "Zp")
        and not (whitespace_ok and char in " \t\n\r")
        for char in value
    ):
        raise ValueError("text must not contain control or format characters")


def _check_utf8(
    value: Any, *, free_values: bool = False, whitespace_ok: bool = False
) -> Any:
    if isinstance(value, str):
        _check_text(value, whitespace_ok=whitespace_ok)
    elif isinstance(value, dict):
        for key, item in value.items():
            _check_utf8(key)
            if isinstance(item, str):
                _check_text(item, free=free_values)
            else:
                _check_utf8(item, free_values=free_values)
    elif isinstance(value, (list, tuple)):
        for item in value:
            _check_utf8(item, free_values=free_values)
    return value


class _StrictModel(BaseModel):
    """Fail-closed IR model: unknown keys and unvalidated mutation reject.

    ``extra="forbid"`` keeps a misspelled field in a persisted setup from
    being silently dropped on reload; ``validate_assignment`` keeps the
    many adapter mutations (``setup.time_step = ...``) under the same
    contract as construction instead of bypassing it.
    """

    model_config = ConfigDict(extra="forbid", validate_assignment=True)

    @field_validator("*", mode="after")
    @classmethod
    def _text_is_utf8(cls, value: Any, info: ValidationInfo) -> Any:
        return _check_utf8(
            value,
            free_values=info.field_name in _FREE_TEXT_VALUE_FIELDS,
            # gravity_vector is whitespace-separated numbers, as native.
            whitespace_ok=info.field_name == "gravity_vector",
        )


# A NaN/inf float serialises to JSON null, silently losing the value and
# breaking the round-trip (the stored setup then fails to reload). Every
# physical quantity in the schema must be finite; zero/empty already
# encodes "unspecified" where that is meaningful.
FiniteFloat = Annotated[
    float, BeforeValidator(_exact_float), Field(allow_inf_nan=False)
]
# Quantities that cannot be negative (zero = unspecified where meaningful).
NonNegativeFloat = Annotated[FiniteFloat, Field(ge=0.0)]
PositiveFloat = Annotated[FiniteFloat, Field(gt=0.0)]
# Bounded by the native wire types (size_t counts, int iteration caps):
# an unbounded Python int would overflow the native JSON cast instead of
# failing at construction.
NonNegativeInt = Annotated[int, BeforeValidator(_exact_int), Field(ge=0, le=2**63 - 1)]
NativeInt = Annotated[NonNegativeInt, Field(le=2**31 - 1)]
StrictBool = Annotated[bool, Field(strict=True)]


def _check_vector3(value: list[FiniteFloat]) -> list[FiniteFloat]:
    if len(value) not in (0, 3):
        raise ValueError(
            f"vector must be empty (unspecified) or have 3 components, got {len(value)}"
        )
    return value


_DECIMAL_RE = re.compile(r"[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?")

CFDX_SCHEMA_VERSION: int = 1


class BCType(str, Enum):
    WALL = "wall"
    INLET = "inlet"
    OUTLET = "outlet"
    PRESSURE_OUTLET = "pressure_outlet"
    SYMMETRY = "symmetry"
    PERIODIC = "periodic"
    INTERFACE = "interface"
    EMPTY = "empty"
    INTERNAL = "internal"
    UNKNOWN = "unknown"


class BCValueType(str, Enum):
    FIXED = "fixed"
    ZERO_GRADIENT = "zero_gradient"
    MIXED = "mixed"
    OUTLET_PRESSURE = "outlet_pressure"
    WALL_NO_SLIP = "wall_no_slip"
    WALL_SLIP = "wall_slip"
    WALL_THERMAL = "wall_thermal"
    UNKNOWN = "unknown"


class SSTScalarBoundaryType(str, Enum):
    """Wire-compatible k/omega boundary types understood by the C++ runtime."""

    FIXED_VALUE = "fixed_value"
    ZERO_GRADIENT = "zero_gradient"
    WALL_K_ZERO = "wall_k_zero"
    WALL_KQ_R = "wall_kq_r"
    WALL_OMEGA_SST = "wall_omega_sst"
    UNKNOWN = "unknown"


class SSTScalarBoundarySpec(_StrictModel):
    field: Literal["k", "omega"]
    type: SSTScalarBoundaryType
    # k and omega are non-negative by construction.
    value: NonNegativeFloat = 0.0


class Severity(str, Enum):
    SUPPORTED = "supported"
    APPROXIMATED = "approximated"
    UNSUPPORTED_NONBLOCK = "unsupported_nonblocking"
    UNSUPPORTED_BLOCK = "unsupported_blocking"
    UNAVAILABLE = "unavailable"


class SourceInfo(_StrictModel):
    solver: str = ""
    version: str = ""
    case_path: str = ""
    case_name: str = ""
    format: str = ""


class MaterialSpec(_StrictModel):
    name: str = "air"
    # Match the native typed schema: zero/empty means unspecified. The selected
    # physics must validate its required properties instead of inventing air.
    density: NonNegativeFloat = 0.0
    dynamic_viscosity: NonNegativeFloat = 0.0
    thermal_conductivity: NonNegativeFloat = 0.0
    specific_heat: NonNegativeFloat = 0.0
    molecular_weight: NonNegativeFloat = 0.0
    eos_model: str = ""
    turbulence_model: str = "laminar"
    extra_properties: dict[str, str] = Field(
        default_factory=dict, max_length=_MAX_ITEMS
    )


class BoundarySpec(_StrictModel):
    patch_name: str = ""
    type: BCType = BCType.UNKNOWN
    value_type: BCValueType = BCValueType.UNKNOWN
    velocity_magnitude: NonNegativeFloat = 0.0
    velocity_vector: list[FiniteFloat] = Field(default_factory=list, max_length=3)
    # Temperatures are kelvin (zero = unspecified); pressure may be a
    # signed gauge value, so it stays a plain finite float.
    temperature: NonNegativeFloat = 0.0
    pressure: FiniteFloat = 0.0
    turbulence_intensity: NonNegativeFloat = 0.0
    turbulence_length_scale: NonNegativeFloat = 0.0
    sst_scalar_conditions: list[SSTScalarBoundarySpec] = Field(
        default_factory=list, max_length=_MAX_ITEMS
    )
    roughness_height: NonNegativeFloat = 0.0
    wall_temperature: NonNegativeFloat = 0.0
    back_pressure: FiniteFloat = 0.0
    source_zone_name: str = ""
    source_type_name: str = ""
    raw_params: dict[str, str] = Field(default_factory=dict, max_length=_MAX_ITEMS)

    @field_validator("velocity_vector")
    @classmethod
    def _velocity_vector_is_vector3(cls, value: list[float]) -> list[float]:
        return _check_vector3(value)

    @model_validator(mode="after")
    def _sst_fields_are_unique(self) -> BoundarySpec:
        fields = [spec.field for spec in self.sst_scalar_conditions]
        if len(set(fields)) != len(fields):
            raise ValueError("duplicate SST scalar boundary condition field")
        return self

    @property
    def has_raw_unmapped(self) -> bool:
        return bool(self.raw_params)


class InitialCondition(_StrictModel):
    velocity: FiniteFloat = 0.0
    pressure: FiniteFloat = 0.0
    temperature: NonNegativeFloat = 288.15
    velocity_vector: list[FiniteFloat] = Field(default_factory=list, max_length=3)
    scalar_fields: dict[str, FiniteFloat] = Field(
        default_factory=dict, max_length=_MAX_ITEMS
    )

    @field_validator("velocity_vector")
    @classmethod
    def _velocity_vector_is_vector3(cls, value: list[float]) -> list[float]:
        return _check_vector3(value)

    @field_validator("scalar_fields")
    @classmethod
    def _scalar_field_names_are_present(
        cls, value: dict[str, float]
    ) -> dict[str, float]:
        if any(not name.strip() or name != name.strip() for name in value):
            raise ValueError("scalar field names must be non-empty and unpadded")
        return value


class NumericalSelection(_StrictModel):
    """One explicit CFDX numerical registry selection."""

    family: str
    configuration_key: str

    @model_validator(mode="after")
    def _names_are_canonical(self) -> NumericalSelection:
        for label, name in (
            ("family", self.family),
            ("configuration_key", self.configuration_key),
        ):
            if not name.strip() or name != name.strip():
                raise ValueError(f"numerical selection {label} must be non-empty")
        return self


class NumericalSelectionConfig(_StrictModel):
    """Canonical case-level numerical selection block."""

    entries: list[NumericalSelection] = Field(
        default_factory=list, max_length=_MAX_ITEMS
    )
    required_families: list[str] = Field(default_factory=list, max_length=_MAX_ITEMS)

    @model_validator(mode="after")
    def _selection_is_coherent(self) -> NumericalSelectionConfig:
        families = [entry.family for entry in self.entries]
        if len(set(families)) != len(families):
            raise ValueError("duplicate numerical selection family")
        if any(
            not name.strip() or name != name.strip() for name in self.required_families
        ):
            raise ValueError("required numerical families must be non-empty")
        if len(set(self.required_families)) != len(self.required_families):
            raise ValueError("duplicate required numerical family")
        missing = [name for name in self.required_families if name not in families]
        if missing:
            raise ValueError(
                f"required numerical families without a selection: {missing}"
            )
        return self


class NumericalScheme(_StrictModel):
    momentum_scheme: str = "first_order"
    pressure_scheme: str = "standard"
    momentum_interpolation: str = "linear"
    transient_scheme: str = "steady"
    gradient_operator: str = "green_gauss_cell"
    # The native solver requires a positive relaxation factor (values
    # above one are clamped by the coupled path, so they stay legal).
    under_relaxation_momentum: PositiveFloat = 0.7
    under_relaxation_pressure: PositiveFloat = 0.3
    coupled_solver: str = "SIMPLE"
    coupled_schur: str = ""
    preconditioner: str = ""
    linear_solver: str = ""
    residual_target: str = "1e-5"
    max_iterations: NativeInt = 500
    raw_settings: dict[str, str] = Field(default_factory=dict, max_length=_MAX_ITEMS)
    # Source numerics settings an adapter could not map onto a canonical N1
    # registry key, as "<family>: <source value>". Reported as a blocking
    # conversion gap by validate_numerical_selection so an unmappable source
    # scheme can never be silently replaced by a default.
    unmapped_settings: list[str] = Field(default_factory=list, max_length=_MAX_ITEMS)
    # Canonical N1 registry selections. Adapters populate this explicitly.
    selection: NumericalSelectionConfig = Field(
        default_factory=NumericalSelectionConfig
    )

    @field_validator("residual_target")
    @classmethod
    def _residual_target_is_positive(cls, value: str) -> str:
        # Strict decimal spelling: float() also accepts Python literal
        # underscores and padding ("1_0", " 1e-5") that the native
        # parser rejects whole.
        if not _DECIMAL_RE.fullmatch(value):
            raise ValueError("residual_target must be a positive number")
        target = float(value)
        if not math.isfinite(target) or target <= 0.0:
            raise ValueError("residual_target must be a positive number")
        return value


class MeshMetadata(_StrictModel):
    n_vertices: NonNegativeInt = 0
    n_faces: NonNegativeInt = 0
    n_cells: NonNegativeInt = 0
    n_boundary_faces: NonNegativeInt = 0
    n_internal_faces: NonNegativeInt = 0
    n_patches: NonNegativeInt = 0
    dimension: Literal[2, 3] = 3
    has_polyhedral: StrictBool = False
    has_nonplanar_faces: StrictBool = False
    mesh_type: str = "unstructured"
    cell_types: list[str] = Field(default_factory=list, max_length=_MAX_ITEMS)

    @model_validator(mode="after")
    def _counts_are_consistent(self) -> MeshMetadata:
        # Zero means "not reported" for the split counts; only a declared
        # total can be contradicted.
        if self.n_faces and (
            self.n_boundary_faces + self.n_internal_faces > self.n_faces
        ):
            raise ValueError("boundary + internal faces exceed total faces")
        if self.n_boundary_faces and self.n_patches > self.n_boundary_faces:
            raise ValueError("more boundary patches than boundary faces")
        return self


class CaseSetup(_StrictModel):
    # Only the current wire version is understood; a future/foreign
    # version must fail closed instead of being read as v1.
    schema_version: Annotated[Literal[1], BeforeValidator(_exact_int)] = (
        CFDX_SCHEMA_VERSION  # type: ignore[assignment]
    )
    source: SourceInfo = Field(default_factory=SourceInfo)
    mesh_info: MeshMetadata = Field(default_factory=MeshMetadata)

    # Physics
    physics_model: str = "incompressible_laminar"
    turbulence_model: str = "laminar"
    energy_model: str = "isothermal"
    multiphase_model: str = "none"
    radiation_model: str = "none"
    transient: StrictBool = False
    time_step: NonNegativeFloat = 0.0
    end_time: NonNegativeFloat = 0.0
    max_time_steps: NativeInt = 0

    # Materials
    materials: list[MaterialSpec] = Field(default_factory=list, max_length=_MAX_ITEMS)

    # Boundary conditions
    boundary_conditions: list[BoundarySpec] = Field(
        default_factory=list, max_length=_MAX_ITEMS
    )

    # Initial conditions
    initial_condition: InitialCondition = Field(default_factory=InitialCondition)

    # Numerical schemes
    numerics: NumericalScheme = Field(default_factory=NumericalScheme)

    # Reference values
    ref_length: NonNegativeFloat = 1.0
    ref_density: NonNegativeFloat = 1.0
    ref_velocity: NonNegativeFloat = 1.0
    ref_temperature: NonNegativeFloat = 293.15
    ref_pressure: NonNegativeFloat = 101325.0

    # Other
    gravity_vector: str = ""
    # Uniform body force per unit mass (acceleration, m/s^2). Empty = not
    # declared: the solver keeps its own default instead of silently
    # substituting zero.
    body_force: list[FiniteFloat] = Field(default_factory=list, max_length=3)
    units: str = "SI"
    solver_mode: str = "steady"
    source_metadata: dict[str, str] = Field(default_factory=dict, max_length=_MAX_ITEMS)

    @field_validator("body_force")
    @classmethod
    def _body_force_is_vector3(cls, value: list[float]) -> list[float]:
        return _check_vector3(value)

    @field_validator("gravity_vector")
    @classmethod
    def _gravity_vector_is_vector3(cls, value: str) -> str:
        # Empty = undeclared; a declared vector is exactly three finite
        # components, matching the native buoyancy parser. A zero vector
        # stays legal: adapters emit it for "no gravity in the source".
        if not value:
            return value
        parts = value.split()
        if len(parts) != 3:
            raise ValueError("gravity_vector must have exactly 3 components")
        for part in parts:
            # Strict decimal spelling, as for residual_target: "1_0"
            # would parse as 1 then fail whole in the native parser.
            if not _DECIMAL_RE.fullmatch(part) or not math.isfinite(float(part)):
                raise ValueError("gravity_vector components must be finite numbers")
        return value

    @model_validator(mode="after")
    def _names_are_unique(self) -> CaseSetup:
        # find_boundary/find_material return the first match, so a
        # duplicate name would silently shadow the later definition.
        patches = [bc.patch_name for bc in self.boundary_conditions if bc.patch_name]
        if len(set(patches)) != len(patches):
            raise ValueError("duplicate boundary patch_name")
        materials = [material.name for material in self.materials]
        if len(set(materials)) != len(materials):
            raise ValueError("duplicate material name")
        return self

    def find_boundary(self, name: str) -> BoundarySpec | None:
        for bc in self.boundary_conditions:
            if bc.patch_name == name:
                return bc
        return None

    def find_material(self, name: str) -> MaterialSpec | None:
        for m in self.materials:
            if m.name == name:
                return m
        return None
