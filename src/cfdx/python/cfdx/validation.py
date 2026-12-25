"""Headless case validation shared by CLI, TUI and GUI."""

from __future__ import annotations

from dataclasses import dataclass
from math import isfinite
from typing import Any, Protocol

from .boundary_setup import validate_boundary_definition
from .case import Case
from .initialization import InitializationMode, InitializationSpec
from .materials import MaterialSpec
from .physics_setup import PHYSICS_SPECS
from .setup_model import SetupDiagnostic


class MeshInfo(Protocol):
    @property
    def n_cells(self) -> int: ...

    @property
    def patches(self) -> tuple[str, ...]: ...


@dataclass(frozen=True)
class ValidationReport:
    diagnostics: tuple[SetupDiagnostic, ...]

    @property
    def errors(self) -> tuple[SetupDiagnostic, ...]:
        return tuple(d for d in self.diagnostics if d.severity == "error")

    @property
    def warnings(self) -> tuple[SetupDiagnostic, ...]:
        return tuple(d for d in self.diagnostics if d.severity == "warning")

    @property
    def ok(self) -> bool:
        return not self.errors


def _enabled_models(physics: dict[str, Any]) -> set[str]:
    return {
        key
        for key, value in physics.items()
        if isinstance(value, dict) and value.get("enabled", True) is True
    }


def _finite_number(value: object) -> float | None:
    """Return ``value`` as a finite float, or None when it is not one."""
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        return None
    try:
        number = float(value)
    except OverflowError:
        return None
    return number if isfinite(number) else None


def _section(
    diagnostics: list[SetupDiagnostic],
    case: Case,
    attribute: str,
    code: str,
) -> dict[str, Any]:
    value = getattr(case, attribute, None)
    if isinstance(value, dict):
        return value
    diagnostics.append(
        SetupDiagnostic(
            "error", code, f"{attribute} definition must be a mapping", attribute
        )
    )
    return {}


def validate_case(case: Case, mesh: MeshInfo | None = None) -> ValidationReport:
    diagnostics: list[SetupDiagnostic] = []

    name = getattr(case, "name", None)
    if not isinstance(name, str) or not name.strip():
        diagnostics.append(
            SetupDiagnostic("error", "CASE_NAME", "case name is empty", "name")
        )

    execution = getattr(case, "execution", None)
    ranks = getattr(execution, "mpi_ranks", None)
    if isinstance(ranks, bool) or not isinstance(ranks, int) or ranks < 1:
        diagnostics.append(
            SetupDiagnostic(
                "error",
                "MPI_RANKS",
                "mpi_ranks must be a positive integer",
                "execution.mpi_ranks",
            )
        )

    numerics = _section(diagnostics, case, "numerics", "NUMERICS_SCHEMA")
    cfl = numerics.get("cfl")
    if cfl is not None:
        cfl_value = _finite_number(cfl)
        if cfl_value is None or cfl_value <= 0:
            diagnostics.append(
                SetupDiagnostic(
                    "error",
                    "CFL",
                    "CFL must be a finite positive number",
                    "numerics.cfl",
                )
            )

    solver = getattr(execution, "solver", None)
    if solver is None or (isinstance(solver, str) and not solver.strip()):
        diagnostics.append(
            SetupDiagnostic(
                "warning",
                "SOLVER_UNSET",
                "no solver executable is configured",
                "execution.solver",
            )
        )
    elif not isinstance(solver, str):
        diagnostics.append(
            SetupDiagnostic(
                "error",
                "SOLVER_INVALID",
                "solver executable must be a string",
                "execution.solver",
            )
        )

    if mesh is not None:
        n_cells = getattr(mesh, "n_cells", None)
        if isinstance(n_cells, bool) or not isinstance(n_cells, int) or n_cells <= 0:
            diagnostics.append(
                SetupDiagnostic(
                    "error",
                    "EMPTY_MESH",
                    "mesh cell count must be a positive integer",
                    "mesh",
                )
            )

    physics = _section(diagnostics, case, "physics", "PHYSICS_SCHEMA")
    enabled = _enabled_models(physics)
    if not enabled:
        diagnostics.append(
            SetupDiagnostic(
                "error",
                "PHYSICS_UNSET",
                "no enabled physics model is configured",
                "physics",
            )
        )

    known_models = {spec.key: spec for spec in PHYSICS_SPECS}
    for model, value in physics.items():
        if model == "initialization":
            continue
        if model not in known_models:
            diagnostics.append(
                SetupDiagnostic(
                    "error",
                    "PHYSICS_UNSUPPORTED",
                    f"unsupported physics model {model!r}",
                    f"physics.{model}",
                )
            )
            continue
        if not isinstance(value, dict):
            diagnostics.append(
                SetupDiagnostic(
                    "error",
                    "PHYSICS_SCHEMA",
                    "physics definition must be a mapping",
                    f"physics.{model}",
                )
            )
            continue
        enabled_flag = value.get("enabled", True)
        if not isinstance(enabled_flag, bool):
            diagnostics.append(
                SetupDiagnostic(
                    "error",
                    "PHYSICS_SCHEMA",
                    "enabled must be a boolean",
                    f"physics.{model}.enabled",
                )
            )
            continue
        if not enabled_flag:
            continue
        spec = known_models[model]
        missing = [
            dependency for dependency in spec.requires if dependency not in enabled
        ]
        for dependency in missing:
            diagnostics.append(
                SetupDiagnostic(
                    "error",
                    "PHYSICS_DEPENDENCY",
                    f"{model} requires enabled physics model {dependency}",
                    f"physics.{model}",
                )
            )
        supported_fields = {field.name: field for field in spec.fields}
        for parameter_name, parameter in value.items():
            if parameter_name == "enabled":
                continue
            field = supported_fields.get(parameter_name)
            if field is None:
                diagnostics.append(
                    SetupDiagnostic(
                        "error",
                        "PHYSICS_PARAMETER",
                        f"unsupported parameter {parameter_name!r} for {model}",
                        f"physics.{model}.{parameter_name}",
                    )
                )
                continue
            try:
                from .setup_model import Parameter

                Parameter(parameter_name, parameter, field.kind, field.unit).validate()
            except (OverflowError, TypeError, ValueError) as exc:
                diagnostics.append(
                    SetupDiagnostic(
                        "error",
                        "PHYSICS_VALUE",
                        str(exc),
                        f"physics.{model}.{parameter_name}",
                    )
                )

    materials = _section(diagnostics, case, "materials", "MATERIAL_SCHEMA")
    for material_name, raw_material in materials.items():
        if not isinstance(raw_material, dict):
            diagnostics.append(
                SetupDiagnostic(
                    "error",
                    "MATERIAL_SCHEMA",
                    "material definition must be a mapping",
                    f"materials.{material_name}",
                )
            )
            continue
        properties: dict[str, float] = {}
        invalid_property = None
        for property_name in ("density", "dynamic_viscosity", "cp", "conductivity"):
            property_value = _finite_number(raw_material.get(property_name, 0.0))
            if property_value is None:
                invalid_property = property_name
                break
            properties[property_name] = property_value
        if invalid_property is not None:
            diagnostics.append(
                SetupDiagnostic(
                    "error",
                    "MATERIAL_VALUE",
                    f"{invalid_property} must be a finite number",
                    f"materials.{material_name}.{invalid_property}",
                )
            )
            continue
        try:
            MaterialSpec(
                material_name,
                properties["density"],
                properties["dynamic_viscosity"],
                properties["cp"],
                properties["conductivity"],
            ).validate()
        except (OverflowError, TypeError, ValueError) as exc:
            diagnostics.append(
                SetupDiagnostic(
                    "error", "MATERIAL_VALUE", str(exc), f"materials.{material_name}"
                )
            )

    if enabled & {"incompressible", "energy", "turbulence"} and not materials:
        diagnostics.append(
            SetupDiagnostic(
                "error",
                "MATERIAL_UNSET",
                "enabled physics requires at least one material",
                "materials",
            )
        )

    initialization = physics.get("initialization")
    if initialization is not None:
        if not isinstance(initialization, dict):
            diagnostics.append(
                SetupDiagnostic(
                    "error",
                    "INITIALIZATION_SCHEMA",
                    "initialization definition must be a mapping",
                    "physics.initialization",
                )
            )
        else:
            try:
                InitializationSpec(
                    InitializationMode(initialization["mode"]),
                    initialization.get("field"),
                    initialization.get("value"),
                ).validate()
            except (KeyError, OverflowError, TypeError, ValueError) as exc:
                diagnostics.append(
                    SetupDiagnostic(
                        "error", "INITIALIZATION", str(exc), "physics.initialization"
                    )
                )

    boundaries = _section(diagnostics, case, "boundaries", "BOUNDARY_TYPE")
    allowed = {"inlet", "outlet", "wall", "symmetry", "periodic", "interface", "empty"}
    for boundary_name, boundary in boundaries.items():
        if not isinstance(boundary_name, str) or not boundary_name.strip():
            diagnostics.append(
                SetupDiagnostic(
                    "error", "BOUNDARY_NAME", "boundary name is empty", "boundaries"
                )
            )
        if not isinstance(boundary, dict):
            diagnostics.append(
                SetupDiagnostic(
                    "error",
                    "BOUNDARY_TYPE",
                    "boundary definition must be a mapping",
                    f"boundaries.{boundary_name}",
                )
            )
            continue
        boundary_type = boundary.get("type")
        if not isinstance(boundary_type, str) or boundary_type not in allowed:
            diagnostics.append(
                SetupDiagnostic(
                    "error",
                    "BOUNDARY_KIND",
                    f"unsupported boundary type {boundary_type!r}",
                    f"boundaries.{boundary_name}.type",
                )
            )

    for boundary_name, boundary in boundaries.items():
        fields = boundary.get("fields", ()) if isinstance(boundary, dict) else ()
        known_fields = (
            tuple(fields)
            if isinstance(fields, (list, tuple))
            and all(isinstance(field, str) for field in fields)
            else ()
        )
        try:
            validate_boundary_definition(boundary, known_fields=known_fields)
        except (AttributeError, KeyError, OverflowError, TypeError, ValueError) as exc:
            diagnostics.append(
                SetupDiagnostic(
                    "error", "BOUNDARY_SCHEMA", str(exc), f"boundaries.{boundary_name}"
                )
            )

    if mesh is not None:
        patches = getattr(mesh, "patches", None)
        mesh_patches: set[str] = set()
        patches_valid = isinstance(patches, (tuple, list, set, frozenset))
        if patches_valid:
            for patch in patches:
                patch_name = (
                    patch if isinstance(patch, str) else getattr(patch, "name", None)
                )
                if not isinstance(patch_name, str):
                    patches_valid = False
                    break
                mesh_patches.add(patch_name)
        if not patches_valid:
            diagnostics.append(
                SetupDiagnostic(
                    "error",
                    "MESH_SCHEMA",
                    "mesh patches must be a sequence of patch names",
                    "mesh.patches",
                )
            )
        else:
            for boundary_name in boundaries:
                if boundary_name not in mesh_patches:
                    diagnostics.append(
                        SetupDiagnostic(
                            "error",
                            "ORPHAN_BOUNDARY",
                            f"boundary {boundary_name!r} is not present in the loaded mesh",
                            f"boundaries.{boundary_name}",
                        )
                    )

    return ValidationReport(tuple(diagnostics))
