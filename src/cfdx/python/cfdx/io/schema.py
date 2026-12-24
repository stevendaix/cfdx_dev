"""Typed case setup/configuration schema for CFDX I/O converters.

This module defines the CFDX intermediate representation (IR) that all solver
adapters translate external formats into. The schema is versioned and uses
Pydantic for strong typing and validation.

Corresponds to the C++ headers:
  src/cfdx_io/case_schema.h
"""

from __future__ import annotations

from enum import Enum
from typing import Annotated, Literal

from pydantic import BaseModel, Field, field_validator

# A NaN/inf float serialises to JSON null, silently losing the value and
# breaking the round-trip (the stored setup then fails to reload). Every
# physical quantity in the schema must be finite; zero/empty already
# encodes "unspecified" where that is meaningful.
FiniteFloat = Annotated[float, Field(allow_inf_nan=False)]
NonNegativeInt = Annotated[int, Field(ge=0)]


def _check_vector3(value: list[FiniteFloat]) -> list[FiniteFloat]:
    if len(value) not in (0, 3):
        raise ValueError(
            f"vector must be empty (unspecified) or have 3 components, got {len(value)}"
        )
    return value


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


class SSTScalarBoundarySpec(BaseModel):
    field: str
    type: SSTScalarBoundaryType
    value: FiniteFloat = 0.0


class Severity(str, Enum):
    SUPPORTED = "supported"
    APPROXIMATED = "approximated"
    UNSUPPORTED_NONBLOCK = "unsupported_nonblocking"
    UNSUPPORTED_BLOCK = "unsupported_blocking"
    UNAVAILABLE = "unavailable"


class SourceInfo(BaseModel):
    solver: str = ""
    version: str = ""
    case_path: str = ""
    case_name: str = ""
    format: str = ""


class MaterialSpec(BaseModel):
    name: str = "air"
    # Match the native typed schema: zero/empty means unspecified. The selected
    # physics must validate its required properties instead of inventing air.
    density: FiniteFloat = 0.0
    dynamic_viscosity: FiniteFloat = 0.0
    thermal_conductivity: FiniteFloat = 0.0
    specific_heat: FiniteFloat = 0.0
    molecular_weight: FiniteFloat = 0.0
    eos_model: str = ""
    turbulence_model: str = "laminar"
    extra_properties: dict[str, str] = Field(default_factory=dict)


class BoundarySpec(BaseModel):
    patch_name: str = ""
    type: BCType = BCType.UNKNOWN
    value_type: BCValueType = BCValueType.UNKNOWN
    velocity_magnitude: FiniteFloat = 0.0
    velocity_vector: list[FiniteFloat] = Field(default_factory=list)
    temperature: FiniteFloat = 0.0
    pressure: FiniteFloat = 0.0
    turbulence_intensity: FiniteFloat = 0.0
    turbulence_length_scale: FiniteFloat = 0.0
    sst_scalar_conditions: list[SSTScalarBoundarySpec] = Field(default_factory=list)
    roughness_height: FiniteFloat = 0.0
    wall_temperature: FiniteFloat = 0.0
    back_pressure: FiniteFloat = 0.0
    source_zone_name: str = ""
    source_type_name: str = ""
    raw_params: dict[str, str] = Field(default_factory=dict)

    @field_validator("velocity_vector")
    @classmethod
    def _velocity_vector_is_vector3(cls, value: list[float]) -> list[float]:
        return _check_vector3(value)

    @property
    def has_raw_unmapped(self) -> bool:
        return bool(self.raw_params)


class InitialCondition(BaseModel):
    velocity: FiniteFloat = 0.0
    pressure: FiniteFloat = 0.0
    temperature: FiniteFloat = 288.15
    velocity_vector: list[FiniteFloat] = Field(default_factory=list)
    scalar_fields: dict[str, FiniteFloat] = Field(default_factory=dict)

    @field_validator("velocity_vector")
    @classmethod
    def _velocity_vector_is_vector3(cls, value: list[float]) -> list[float]:
        return _check_vector3(value)


class NumericalSelection(BaseModel):
    """One explicit CFDX numerical registry selection."""

    family: str
    configuration_key: str


class NumericalSelectionConfig(BaseModel):
    """Canonical case-level numerical selection block."""

    entries: list[NumericalSelection] = Field(default_factory=list)
    required_families: list[str] = Field(default_factory=list)


class NumericalScheme(BaseModel):
    momentum_scheme: str = "first_order"
    pressure_scheme: str = "standard"
    momentum_interpolation: str = "linear"
    transient_scheme: str = "steady"
    gradient_operator: str = "green_gauss_cell"
    under_relaxation_momentum: FiniteFloat = 0.7
    under_relaxation_pressure: FiniteFloat = 0.3
    coupled_solver: str = "SIMPLE"
    coupled_schur: str = ""
    preconditioner: str = ""
    linear_solver: str = ""
    residual_target: str = "1e-5"
    max_iterations: NonNegativeInt = 500
    raw_settings: dict[str, str] = Field(default_factory=dict)
    # Source numerics settings an adapter could not map onto a canonical N1
    # registry key, as "<family>: <source value>". Reported as a blocking
    # conversion gap by validate_numerical_selection so an unmappable source
    # scheme can never be silently replaced by a default.
    unmapped_settings: list[str] = Field(default_factory=list)
    # Canonical N1 registry selections. Adapters populate this explicitly.
    selection: NumericalSelectionConfig = Field(
        default_factory=NumericalSelectionConfig
    )


class MeshMetadata(BaseModel):
    n_vertices: NonNegativeInt = 0
    n_faces: NonNegativeInt = 0
    n_cells: NonNegativeInt = 0
    n_boundary_faces: NonNegativeInt = 0
    n_internal_faces: NonNegativeInt = 0
    n_patches: NonNegativeInt = 0
    dimension: Literal[2, 3] = 3
    has_polyhedral: bool = False
    has_nonplanar_faces: bool = False
    mesh_type: str = "unstructured"
    cell_types: list[str] = Field(default_factory=list)


class CaseSetup(BaseModel):
    schema_version: int = Field(default=CFDX_SCHEMA_VERSION)
    source: SourceInfo = Field(default_factory=SourceInfo)
    mesh_info: MeshMetadata = Field(default_factory=MeshMetadata)

    # Physics
    physics_model: str = "incompressible_laminar"
    turbulence_model: str = "laminar"
    energy_model: str = "isothermal"
    multiphase_model: str = "none"
    radiation_model: str = "none"
    transient: bool = False
    time_step: FiniteFloat = 0.0
    end_time: FiniteFloat = 0.0
    max_time_steps: NonNegativeInt = 0

    # Materials
    materials: list[MaterialSpec] = Field(default_factory=list)

    # Boundary conditions
    boundary_conditions: list[BoundarySpec] = Field(default_factory=list)

    # Initial conditions
    initial_condition: InitialCondition = Field(default_factory=InitialCondition)

    # Numerical schemes
    numerics: NumericalScheme = Field(default_factory=NumericalScheme)

    # Reference values
    ref_length: FiniteFloat = 1.0
    ref_density: FiniteFloat = 1.0
    ref_velocity: FiniteFloat = 1.0
    ref_temperature: FiniteFloat = 293.15
    ref_pressure: FiniteFloat = 101325.0

    # Other
    gravity_vector: str = ""
    # Uniform body force per unit mass (acceleration, m/s^2). Empty = not
    # declared: the solver keeps its own default instead of silently
    # substituting zero.
    body_force: list[FiniteFloat] = Field(default_factory=list)
    units: str = "SI"
    solver_mode: str = "steady"
    source_metadata: dict[str, str] = Field(default_factory=dict)

    @field_validator("body_force")
    @classmethod
    def _body_force_is_vector3(cls, value: list[float]) -> list[float]:
        return _check_vector3(value)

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
