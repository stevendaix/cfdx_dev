"""Headless case validation shared by CLI, TUI and GUI."""

from __future__ import annotations

import unicodedata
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
# Same text bound as setup_model: names and paths are persisted to
# case/HDF5 artifacts and solver argv, where an unbounded value only
# fails (or corrupts framing) downstream instead of here.
_MAX_TEXT = 4096
_MAX_MESSAGE = 4096
# A report is rendered by CLI/TUI/GUI; cap it so a case mutated to
# tens of thousands of invalid entries cannot flood every consumer.
_MAX_DIAGNOSTICS = 4096
_MATERIAL_PROPERTIES = ("density", "dynamic_viscosity", "cp", "conductivity")


class MeshInfo(Protocol):
    @property
    def n_cells(self) -> int: ...

    @property
    def patches(self) -> tuple[str, ...]: ...


@dataclass(frozen=True)
class ValidationReport:
    diagnostics: tuple[SetupDiagnostic, ...]

    def __post_init__(self) -> None:
        # Direct construction must not defer a raw AttributeError to
        # .ok/.errors: only a tuple of real diagnostics is a report,
        # and each entry is re-normalized in case it was mutated after
        # construction (object.__setattr__ bypasses the frozen guard).
        if not isinstance(self.diagnostics, tuple):
            raise TypeError("diagnostics must be a tuple of SetupDiagnostic")
        entries = tuple(
            tuple.__getitem__(self.diagnostics, index)
            for index in range(tuple.__len__(self.diagnostics))
        )
        for entry in entries:
            if not isinstance(entry, SetupDiagnostic):
                raise TypeError("diagnostics must be a tuple of SetupDiagnostic")
            try:
                SetupDiagnostic.__post_init__(entry)
            except ValueError as exc:
                raise ValueError(
                    "diagnostics must be a tuple of SetupDiagnostic"
                ) from exc
        object.__setattr__(self, "diagnostics", entries)

    @property
    def errors(self) -> tuple[SetupDiagnostic, ...]:
        return tuple(d for d in self.diagnostics if d.severity == "error")

    @property
    def warnings(self) -> tuple[SetupDiagnostic, ...]:
        return tuple(d for d in self.diagnostics if d.severity == "warning")

    @property
    def ok(self) -> bool:
        return not self.errors


def _exact_text(value: object) -> str | None:
    """Exact ``str`` copy of a string, read through the C slot.

    A subclass may carry hostile ``strip``/``__iter__``/``encode``/
    ``__contains__`` hooks; validation judges the stored text, so
    legitimate subclasses keep their content and hostile hooks never
    run (same boundary rule as setup_model).
    """
    if not isinstance(value, str):
        return None
    return str.__str__(value)


def _is_clean_text(value: object) -> bool:
    """Non-blank text free of control/format characters and surrogates.

    Names are written to case/HDF5 artifacts and solver argv, where a
    control character, a bidi/format character (Cf, e.g. U+202E) or an
    unencodable surrogate corrupts or crashes the serialization
    instead of failing validation here.
    """
    exact = _exact_text(value)
    if exact is None or len(exact) > _MAX_TEXT or not exact.strip():
        return False
    return not any(
        unicodedata.category(char) in {"Cc", "Cf", "Cs"} or char in {"\u2028", "\u2029"}
        for char in exact
    )


def _is_optional_text(value: object) -> bool:
    """None, or clean non-blank text usable as a path/argv token."""
    return value is None or _is_clean_text(value)


def _finite_number(value: object) -> float | None:
    """Return ``value`` as a finite float, or None when it is not one."""
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        return None
    try:
        # C slots: a hostile subclass __float__ must not leak a raw
        # RuntimeError; a legitimate subclass (numpy float64 included)
        # keeps its exact stored value.
        number = (
            float.__float__(value) if isinstance(value, float) else int.__float__(value)
        )
    except (OverflowError, ValueError):
        return None
    return number if isfinite(number) else None


def _exact_int(value: object) -> int | None:
    """Exact ``int`` copy of an integer, read through the C slot."""
    if isinstance(value, bool) or not isinstance(value, int):
        return None
    return int.__int__(value)


def _safe_attr(value: object, attribute: str) -> object:
    """Attribute read that fails closed on a hostile property.

    A case/execution/mesh mutated to an object whose attribute access
    raises must produce diagnostics, not leak the raw exception out of
    validate_case (same boundary rule as the mapping snapshots).
    """
    try:
        return getattr(value, attribute, None)
    except Exception:  # noqa: BLE001 - hostile property
        return None


def _bounded_message(exc: Exception) -> str:
    """Diagnostic message from a sub-validator, bounded and non-blank.

    Sub-validators echo the rejected value (probe name, boundary
    field, ...); interpolating a huge one verbatim overflowed the
    SetupDiagnostic message limit and crashed validate_case instead
    of reporting the error.
    """
    try:
        message = str(exc)
    except Exception:  # noqa: BLE001 - hostile __str__
        message = ""
    if not message.strip():
        return "invalid definition"
    if len(message) > _MAX_MESSAGE:
        return message[: _MAX_MESSAGE - 3] + "..."
    return message


def _snapshot_mapping(value: object) -> tuple[dict[str, Any], list[Any]] | None:
    """Exact dict copy of a dict, read through the C slots.

    A dict subclass with lying get/items/contains overrides is read on
    its stored contents and string keys are normalized to exact
    ``str`` so later lookups and f-strings never run subclass hooks.
    Non-text keys are dropped, their values returned separately:
    keeping such a key would let its hostile ``__eq__`` run on every
    later lookup/comparison, so the caller reports them as a schema
    error instead (the key itself is never stored or compared). Any
    other failure (hostile key hash/eq) is a clean rejection.
    """
    if not isinstance(value, dict):
        return None
    try:
        snapshot: dict[str, Any] = {}
        bad_values: list[Any] = []
        for key in dict.__iter__(value):
            exact_key = _exact_text(key)
            if exact_key is None:
                bad_values.append(dict.__getitem__(value, key))
                continue
            snapshot[exact_key] = dict.__getitem__(value, key)
        return snapshot, bad_values
    except Exception:  # noqa: BLE001 - hostile key hash/eq
        return None


def _snapshot_sequence(value: object) -> list | None:
    """Exact list copy of a list/tuple/set/frozenset via the C slots."""
    if isinstance(value, list):
        return [list.__getitem__(value, i) for i in range(list.__len__(value))]
    if isinstance(value, tuple):
        return [tuple.__getitem__(value, i) for i in range(tuple.__len__(value))]
    if isinstance(value, (set, frozenset)):
        try:
            iterator = (
                set.__iter__(value)
                if isinstance(value, set)
                else frozenset.__iter__(value)
            )
            return list(iterator)
        except Exception:  # noqa: BLE001 - hostile element hash/eq
            return None
    return None


def _safe_label(value: object) -> str:
    """Bounded label for a diagnostic message/path.

    Interpolating a raw key could run a hostile ``__format__``/``repr``
    or overflow the diagnostic path limit with a huge name; only exact
    text (truncated) or the type name is ever emitted.
    """
    exact = _exact_text(value)
    if exact is None:
        return f"<{type(value).__name__}>"
    return exact if len(exact) <= 128 else exact[:125] + "..."


def _enabled_models(physics: dict[str, Any]) -> set[str]:
    enabled: set[str] = set()
    for key, value in physics.items():
        result = _snapshot_mapping(value)
        snapshot = result[0] if result is not None else None
        if snapshot is not None and snapshot.get("enabled", True) is True:
            exact_key = _exact_text(key)
            if exact_key is not None:
                enabled.add(exact_key)
    return enabled


def _section(
    diagnostics: list[SetupDiagnostic],
    case: Case,
    attribute: str,
    code: str,
) -> dict[str, Any]:
    result = _snapshot_mapping(_safe_attr(case, attribute))
    if result is not None:
        value, bad_keys = result
        if bad_keys:
            diagnostics.append(
                SetupDiagnostic(
                    "error",
                    code,
                    f"{attribute} definition keys must be text",
                    attribute,
                )
            )
        return value
    diagnostics.append(
        SetupDiagnostic(
            "error", code, f"{attribute} definition must be a mapping", attribute
        )
    )
    return {}


def validate_case(case: Case, mesh: MeshInfo | None = None) -> ValidationReport:
    diagnostics: list[SetupDiagnostic] = []

    name = _safe_attr(case, "name")
    if not _is_clean_text(name):
        diagnostics.append(
            SetupDiagnostic(
                "error",
                "CASE_NAME",
                "case name must be non-blank text without control characters",
                "name",
            )
        )

    execution = _safe_attr(case, "execution")
    ranks = _exact_int(_safe_attr(execution, "mpi_ranks"))
    if ranks is None or ranks < 1:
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
    if not _is_clean_text(_safe_attr(execution, "policy")):
        diagnostics.append(
            SetupDiagnostic(
                "error",
                "EXECUTION_POLICY",
                "execution policy must be non-blank text",
                "execution.policy",
            )
        )
    if not isinstance(_safe_attr(execution, "deterministic"), bool):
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
        if not _is_optional_text(_safe_attr(execution, attribute)):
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

    solver = _safe_attr(execution, "solver")
    solver_text = _exact_text(solver)
    if solver is None or (solver_text is not None and not solver_text.strip()):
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
        n_cells = _exact_int(_safe_attr(mesh, "n_cells"))
        if n_cells is None or n_cells <= 0:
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
                    f"unsupported physics model {_safe_label(model)!r}",
                    f"physics.{_safe_label(model)}",
                )
            )
            continue
        result = _snapshot_mapping(value)
        if result is None:
            diagnostics.append(
                SetupDiagnostic(
                    "error",
                    "PHYSICS_SCHEMA",
                    "physics definition must be a mapping",
                    f"physics.{_safe_label(model)}",
                )
            )
            continue
        value, bad_keys = result
        if bad_keys:
            diagnostics.append(
                SetupDiagnostic(
                    "error",
                    "PHYSICS_SCHEMA",
                    "physics definition keys must be text",
                    f"physics.{_safe_label(model)}",
                )
            )
        enabled_flag = value.get("enabled", True)
        if not isinstance(enabled_flag, bool):
            diagnostics.append(
                SetupDiagnostic(
                    "error",
                    "PHYSICS_SCHEMA",
                    "enabled must be a boolean",
                    f"physics.{_safe_label(model)}.enabled",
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
                    f"{_safe_label(model)} requires enabled physics model {dependency}",
                    f"physics.{_safe_label(model)}",
                )
            )
        supported_fields = {field.name: field for field in spec.fields}
        for parameter_name, parameter in value.items():
            if parameter_name == "enabled":
                continue
            field = (
                supported_fields.get(parameter_name)
                if type(parameter_name) is str
                else None
            )
            if field is None:
                diagnostics.append(
                    SetupDiagnostic(
                        "error",
                        "PHYSICS_PARAMETER",
                        f"unsupported parameter {_safe_label(parameter_name)!r} for {_safe_label(model)}",
                        f"physics.{_safe_label(model)}.{_safe_label(parameter_name)}",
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
                        _bounded_message(exc),
                        f"physics.{_safe_label(model)}.{_safe_label(parameter_name)}",
                    )
                )

    materials = _section(diagnostics, case, "materials", "MATERIAL_SCHEMA")
    for material_name, raw_material in materials.items():
        result = _snapshot_mapping(raw_material)
        raw_material = result[0] if result is not None else None
        if result is not None and result[1]:
            diagnostics.append(
                SetupDiagnostic(
                    "error",
                    "MATERIAL_SCHEMA",
                    "material definition keys must be text",
                    f"materials.{_safe_label(material_name)}",
                )
            )
        if raw_material is None:
            diagnostics.append(
                SetupDiagnostic(
                    "error",
                    "MATERIAL_SCHEMA",
                    "material definition must be a mapping",
                    f"materials.{_safe_label(material_name)}",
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
                        f"unsupported material property {_safe_label(key)!r}",
                        f"materials.{_safe_label(material_name)}.{_safe_label(key)}",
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
                    f"materials.{_safe_label(material_name)}.{invalid_property}",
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
                    "error",
                    "MATERIAL_VALUE",
                    _bounded_message(exc),
                    f"materials.{_safe_label(material_name)}",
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
        result = _snapshot_mapping(initialization)
        initialization = result[0] if result is not None else None
        if result is not None and result[1]:
            diagnostics.append(
                SetupDiagnostic(
                    "error",
                    "INITIALIZATION_SCHEMA",
                    "initialization definition keys must be text",
                    "physics.initialization",
                )
            )
        if initialization is None:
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
                        f"unsupported initialization field {_safe_label(unknown[0])!r}",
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
                    mode = InitializationMode(_exact_text(initialization["mode"]))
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
                            _bounded_message(exc),
                            "physics.initialization",
                        )
                    )

    # Boundaries keep their non-text-name entries (name None) so the
    # definition is still checked and reported as BOUNDARY_NAME/KIND/
    # SCHEMA, without ever comparing the hostile key itself.
    raw_boundaries = _snapshot_mapping(_safe_attr(case, "boundaries"))
    if raw_boundaries is None:
        diagnostics.append(
            SetupDiagnostic(
                "error",
                "BOUNDARY_TYPE",
                "boundaries definition must be a mapping",
                "boundaries",
            )
        )
        boundary_entries: list[tuple[str | None, Any]] = []
    else:
        clean_boundaries, bad_boundary_values = raw_boundaries
        boundary_entries = list(clean_boundaries.items()) + [
            (None, value) for value in bad_boundary_values
        ]
    boundary_results = [
        _snapshot_mapping(boundary) for _name, boundary in boundary_entries
    ]
    boundaries = [
        (name, result[0] if result is not None else None)
        for (name, _boundary), result in zip(
            boundary_entries, boundary_results, strict=True
        )
    ]
    allowed = {"inlet", "outlet", "wall", "symmetry", "periodic", "interface", "empty"}
    for (boundary_name, boundary), result in zip(
        boundaries, boundary_results, strict=True
    ):
        if not _is_clean_text(boundary_name):
            diagnostics.append(
                SetupDiagnostic(
                    "error",
                    "BOUNDARY_NAME",
                    "boundary name must be non-blank text without control characters",
                    "boundaries",
                )
            )
        if boundary is None:
            diagnostics.append(
                SetupDiagnostic(
                    "error",
                    "BOUNDARY_TYPE",
                    "boundary definition must be a mapping",
                    f"boundaries.{_safe_label(boundary_name)}",
                )
            )
            continue
        if result is not None and result[1]:
            diagnostics.append(
                SetupDiagnostic(
                    "error",
                    "BOUNDARY_SCHEMA",
                    "boundary definition keys must be text",
                    f"boundaries.{_safe_label(boundary_name)}",
                )
            )
        boundary_type = _exact_text(boundary.get("type"))
        if boundary_type is None or boundary_type not in allowed:
            diagnostics.append(
                SetupDiagnostic(
                    "error",
                    "BOUNDARY_KIND",
                    f"unsupported boundary type {_safe_label(boundary_type)!r}",
                    f"boundaries.{_safe_label(boundary_name)}.type",
                )
            )

    for boundary_name, boundary in boundaries:
        fields = boundary.get("fields", ()) if boundary is not None else ()
        field_snapshot = _snapshot_sequence(fields)
        exact_fields = (
            [_exact_text(field) for field in field_snapshot]
            if field_snapshot is not None
            else []
        )
        known_fields = (
            tuple(exact_fields)
            if field_snapshot is not None
            and all(field is not None for field in exact_fields)
            else ()
        )
        try:
            validate_boundary_definition(boundary, known_fields=known_fields)
        except (AttributeError, KeyError, OverflowError, TypeError, ValueError) as exc:
            diagnostics.append(
                SetupDiagnostic(
                    "error",
                    "BOUNDARY_SCHEMA",
                    _bounded_message(exc),
                    f"boundaries.{_safe_label(boundary_name)}",
                )
            )

    if mesh is not None:
        patches = _snapshot_sequence(_safe_attr(mesh, "patches"))
        mesh_patches: set[str] = set()
        patches_valid = patches is not None
        if patches_valid:
            for patch in patches:
                patch_name = _exact_text(
                    patch if isinstance(patch, str) else _safe_attr(patch, "name")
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
            for boundary_name, _boundary in boundaries:
                if boundary_name is not None and boundary_name not in mesh_patches:
                    diagnostics.append(
                        SetupDiagnostic(
                            "error",
                            "ORPHAN_BOUNDARY",
                            f"boundary {_safe_label(boundary_name)!r} is not present in the loaded mesh",
                            f"boundaries.{_safe_label(boundary_name)}",
                        )
                    )

    # Probes reach solver argv through ProbeCatalog at Run time; a
    # duplicate name, a non-Probe entry or a mutated non-finite
    # coordinate must fail validation here, not only at launch.
    try:
        ProbeCatalog(_safe_attr(case, "probes"))
    except (TypeError, ValueError) as exc:
        diagnostics.append(
            SetupDiagnostic("error", "PROBE_SCHEMA", _bounded_message(exc), "probes")
        )

    if len(diagnostics) > _MAX_DIAGNOSTICS:
        diagnostics = diagnostics[: _MAX_DIAGNOSTICS - 1] + [
            SetupDiagnostic(
                "error",
                "DIAGNOSTICS_TRUNCATED",
                "further diagnostics were truncated",
                "",
            )
        ]
    return ValidationReport(tuple(diagnostics))
