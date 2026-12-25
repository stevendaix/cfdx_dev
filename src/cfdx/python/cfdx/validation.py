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
from .probe import ProbeCatalog
from .setup_model import SetupDiagnostic

# The native solver CLI parses the iteration count as a C++ int (see
# native_solver_preflight); a larger value cannot reach the runtime.
_MAX_ITERATIONS = 2_147_483_647
_MATERIAL_PROPERTIES = ("density", "dynamic_viscosity", "cp", "conductivity")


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


def _is_clean_text(value: object) -> bool:
    """Non-blank text free of control characters and lone surrogates.

    Names are written to case/HDF5 artifacts and solver argv, where a
    control character or an unencodable surrogate corrupts or crashes
    the serialization instead of failing validation here.
    """
    if not isinstance(value, str) or not value.strip():
        return False
    if any(ord(char) < 0x20 or ord(char) == 0x7F for char in value):
        return False
    try:
        value.encode("utf-8")
    except UnicodeEncodeError:
        return False
    return True


def _is_optional_text(value: object) -> bool:
    """None, or non-blank text usable as a path/argv token (no NUL)."""
    if value is None:
        return True
    if not isinstance(value, str) or not value.strip() or "\x00" in value:
        return False
    try:
        value.encode("utf-8")
    except UnicodeEncodeError:
        return False
    return True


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
    if not _is_clean_text(name):
        diagnostics.append(
            SetupDiagnostic(
                "error",
                "CASE_NAME",
                "case name must be non-blank text without control characters",
                "name",
            )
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

    # Execution fields are persisted verbatim and reach solver argv:
    # a wrong type (deterministic="false", output_dir=123, ...) must
    # fail here instead of being silently truthy or crashing at Run.
    if not _is_clean_text(getattr(execution, "policy", None)):
        diagnostics.append(
            SetupDiagnostic(
                "error",
                "EXECUTION_POLICY",
                "execution policy must be non-blank text",
                "execution.policy",
            )
        )
    if not isinstance(getattr(execution, "deterministic", None), bool):
        diagnostics.append(
            SetupDiagnostic(
                "error",
                "EXECUTION_DETERMINISTIC",
                "deterministic must be a boolean",
                "execution.deterministic",
            )
        )
    for attribute, code in (
        ("mesh", "EXECUTION_MESH"),
        ("output_dir", "EXECUTION_OUTPUT_DIR"),
        ("restart_option", "EXECUTION_RESTART_OPTION"),
    ):
        if not _is_optional_text(getattr(execution, attribute, None)):
            diagnostics.append(
                SetupDiagnostic(
                    "error",
                    code,
                    f"execution.{attribute} must be non-blank text or None",
                    f"execution.{attribute}",
                )
            )

    numerics = _section(diagnostics, case, "numerics", "NUMERICS_SCHEMA")
    # A present-but-None CFL is not "unset": consumers do
    # float(numerics.get("cfl", 1.0)) and crash on None.
    if "cfl" in numerics:
        cfl_value = _finite_number(numerics["cfl"])
        if cfl_value is None or cfl_value <= 0:
            diagnostics.append(
                SetupDiagnostic(
                    "error",
                    "CFL",
                    "CFL must be a finite positive number",
                    "numerics.cfl",
                )
            )
    if "max_iterations" in numerics:
        max_iterations = numerics["max_iterations"]
        iterations: int | None = None
        if not isinstance(max_iterations, bool):
            try:
                iterations = max_iterations.__index__()
            except Exception:  # noqa: BLE001 - a hostile __index__ is invalid input
                iterations = None
        # Exact int only: True/3.5 from a hostile __index__ previously
        # validated clean, "3" crashed validate_case with a TypeError.
        if type(iterations) is not int or not 0 < iterations <= _MAX_ITERATIONS:
            diagnostics.append(
                SetupDiagnostic(
                    "error",
                    "MAX_ITERATIONS",
                    "max_iterations must be a strictly positive integer",
                    "numerics.max_iterations",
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
    elif not _is_optional_text(solver):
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
        # An unknown key (e.g. a "viscosity" typo) was silently ignored,
        # so the declared property never reached the solver.
        for key in raw_material:
            if key not in _MATERIAL_PROPERTIES:
                diagnostics.append(
                    SetupDiagnostic(
                        "error",
                        "MATERIAL_SCHEMA",
                        f"unsupported material property {key!r}",
                        f"materials.{material_name}.{key}",
                    )
                )
        properties: dict[str, float] = {}
        invalid_property = None
        for property_name in _MATERIAL_PROPERTIES:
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
            unknown = [
                key for key in initialization if key not in {"mode", "field", "value"}
            ]
            if unknown:
                diagnostics.append(
                    SetupDiagnostic(
                        "error",
                        "INITIALIZATION_SCHEMA",
                        f"unsupported initialization field {unknown[0]!r}",
                        "physics.initialization",
                    )
                )
            if "mode" not in initialization:
                diagnostics.append(
                    SetupDiagnostic(
                        "error",
                        "INITIALIZATION",
                        "initialization mode is required",
                        "physics.initialization",
                    )
                )
            else:
                try:
                    mode = InitializationMode(initialization["mode"])
                    # A value declared for field mode is ignored by every
                    # consumer; reject it instead of dropping it silently
                    # (a NaN there previously validated clean).
                    if (
                        mode is InitializationMode.FIELD
                        and initialization.get("value") is not None
                    ):
                        raise ValueError(
                            "field initialization must not declare a value"
                        )
                    InitializationSpec(
                        mode,
                        initialization.get("field"),
                        initialization.get("value"),
                    ).validate()
                except (OverflowError, TypeError, ValueError) as exc:
                    diagnostics.append(
                        SetupDiagnostic(
                            "error",
                            "INITIALIZATION",
                            str(exc),
                            "physics.initialization",
                        )
                    )

    boundaries = _section(diagnostics, case, "boundaries", "BOUNDARY_TYPE")
    allowed = {"inlet", "outlet", "wall", "symmetry", "periodic", "interface", "empty"}
    for boundary_name, boundary in boundaries.items():
        if not _is_clean_text(boundary_name):
            diagnostics.append(
                SetupDiagnostic(
                    "error",
                    "BOUNDARY_NAME",
                    "boundary name must be non-blank text without control characters",
                    "boundaries",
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
                # Blank/control names and duplicates make the boundary
                # to patch matching ambiguous; a set silently hid both.
                if not _is_clean_text(patch_name) or patch_name in mesh_patches:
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

    # Probes reach solver argv through ProbeCatalog at Run time; a
    # duplicate name, a non-Probe entry or a mutated non-finite
    # coordinate must fail validation here, not only at launch.
    try:
        ProbeCatalog(getattr(case, "probes", None))
    except (TypeError, ValueError) as exc:
        diagnostics.append(SetupDiagnostic("error", "PROBE_SCHEMA", str(exc), "probes"))

    return ValidationReport(tuple(diagnostics))
