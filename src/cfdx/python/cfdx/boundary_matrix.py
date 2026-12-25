"""Field-aware patch matrix for the Workbench editor (no Qt dependencies).

The existing single-field Python editor contract is not yet a certified mapping
onto the C++ CaseSetup HDF5 attribute. Multi-field configurations are blocked.
Additional field conditions can be staged losslessly but must be visibly marked
as blocked; no silent projection to Fluent/OpenFOAM-specific BC semantics.
"""

from __future__ import annotations

from collections.abc import Mapping
from dataclasses import dataclass
from math import isfinite

from .boundary_editor import boundary_runtime_support, condition_for_field
from .boundary_setup import BOUNDARY_FIELD_SPECS, FIELD_SPECS

FIELD_UNITS = {
    "velocity": "m/s",
    "pressure": "Pa",
    "temperature": "K",
    "k": "m^2/s^2",
    "epsilon": "m^2/s^3",
    "omega": "1/s",
}
_GEOMETRIC = {"symmetry", "periodic", "interface", "empty"}
_LEGACY = frozenset(
    ("velocity_type", "velocity_value", "scalar_type", "value", "gradient")
)
_SCALAR_MODES = frozenset(("FIXED_VALUE", "ZERO_GRADIENT", "FIXED_GRADIENT"))
_VELOCITY_MODES = frozenset(("FIXED_VALUE", "ZERO_GRADIENT"))


def _clean_name(value: object) -> bool:
    return (
        isinstance(value, str)
        and bool(value.strip())
        and all(ord(char) >= 0x20 and ord(char) != 0x7F for char in value)
        and not any(0xD800 <= ord(char) <= 0xDFFF for char in value)
    )


def _finite(value: object) -> float | None:
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        return None
    try:
        number = float(value)
    except OverflowError:
        return None
    return number if isfinite(number) else None


def _valid_fields(fields: object) -> bool:
    return (
        isinstance(fields, list)
        and all(isinstance(name, str) and name in FIELD_SPECS for name in fields)
        and len(fields) == len(set(fields))
    )


def _allowed_modes(field: str) -> frozenset[str]:
    if field == "velocity":
        return _VELOCITY_MODES
    extra = (
        {"WALL_K_ZERO"}
        if field == "k"
        else {"WALL_OMEGA_SST"}
        if field == "omega"
        else set()
    )
    return _SCALAR_MODES | extra


@dataclass(frozen=True, slots=True)
class PatchFieldRow:
    patch: str
    patch_type: str
    field: str
    mode: str
    value: str
    units: str
    native_supported: bool
    runtime_note: str


def field_rows(patch: str, boundary: Mapping[str, object]) -> tuple[PatchFieldRow, ...]:
    """Return one row per explicitly configured field, never inferred values."""
    if not _clean_name(patch):
        raise ValueError("patch name must be provided")
    if not isinstance(boundary, Mapping):
        raise ValueError("boundary definition must be a mapping")  # noqa: TRY004
    kind = boundary.get("type")
    if not isinstance(kind, str) or kind not in BOUNDARY_FIELD_SPECS:
        raise ValueError("invalid patch type")
    fields = boundary.get("fields", [])
    if not _valid_fields(fields):
        raise ValueError("invalid or duplicate boundary field names")
    if kind in _GEOMETRIC and fields:
        raise ValueError(f"{kind} must not declare field conditions")
    allowed, reason = boundary_runtime_support(boundary)
    rows = []
    for field in fields:
        data = condition_for_field(boundary, field)
        mode = data.get("velocity_type" if field == "velocity" else "scalar_type")
        if not isinstance(mode, str) or mode not in _allowed_modes(field):
            raise ValueError(f"unsupported {field} boundary condition type: {mode!r}")
        if field == "velocity":
            vec = data.get("velocity_value")
            if not isinstance(vec, (list, tuple)) or len(vec) != 3:
                raise ValueError("velocity boundary must contain XYZ")
            components = [_finite(component) for component in vec]
            if any(component is None for component in components):
                raise ValueError("non-finite velocity component")
            value = (
                "(" + ", ".join(f"{component:.7g}" for component in components) + ")"
            )
        elif mode == "FIXED_GRADIENT":
            v = _finite(data.get("gradient"))
            if v is None:
                raise ValueError("invalid boundary gradient")
            value = f"grad {v:.7g}"
        elif mode == "ZERO_GRADIENT":
            value = "∂/∂n = 0"
        else:
            v = _finite(data.get("value"))
            if v is None:
                raise ValueError("invalid boundary value")
            value = f"{v:.7g}"
        rows.append(
            PatchFieldRow(
                patch, kind, field, mode, value, FIELD_UNITS[field], allowed, reason
            )
        )
    return tuple(rows)


def remove_field_condition(
    boundary: Mapping[str, object],
    field: str,
) -> dict[str, object]:
    """Delete one explicit field, collapse to the certified legacy wire shape.

    No mutation occurs before the new definition has been validated.
    Other patch metadata and remaining field values are preserved.
    """
    if not isinstance(boundary, Mapping):
        raise ValueError("boundary definition must be a mapping")  # noqa: TRY004
    fields = boundary.get("fields", [])
    if not _valid_fields(fields) or field not in fields:
        raise ValueError("field is not configured on this patch")
    remaining = [name for name in fields if name != field]
    values = {name: condition_for_field(boundary, name) for name in remaining}
    if any(not values[name] for name in remaining):
        raise ValueError("cannot remove a field when another condition is incomplete")
    result = {
        key: value
        for key, value in boundary.items()
        if key not in _LEGACY | {"field_conditions", "fields"}
    }
    if remaining:
        result["fields"] = remaining
    if len(remaining) == 1:
        result.update(values[remaining[0]])
    elif len(remaining) > 1:
        result["field_conditions"] = values
    return result


def boundary_matrix(boundaries: Mapping[str, object]) -> tuple[PatchFieldRow, ...]:
    if not isinstance(boundaries, Mapping) or any(
        not _clean_name(name) for name in boundaries
    ):
        raise ValueError("patch names must be non-empty strings")
    result = []
    for name in sorted(boundaries):
        data = boundaries[name]
        if not isinstance(data, Mapping):
            raise ValueError(f"invalid patch definition: {name}")  # noqa: TRY004
        result.extend(field_rows(name, data))
    return tuple(result)


def setup_advice(
    boundaries: Mapping[str, object], mesh_patch_names=()
) -> tuple[str, ...]:
    """Non-blocking engineering guidance, never substituted for a solver gate."""
    messages = []
    if isinstance(mesh_patch_names, (str, bytes, Mapping)) or mesh_patch_names is None:
        raise ValueError("mesh patch names must be non-empty strings")
    try:
        mesh_names = list(mesh_patch_names)
    except TypeError as exc:
        raise ValueError("mesh patch names must be non-empty strings") from exc
    if any(not _clean_name(name) for name in mesh_names):
        raise ValueError("mesh patch names must be non-empty strings")
    known = set(mesh_names)
    if not isinstance(boundaries, Mapping) or any(
        not _clean_name(name) for name in boundaries
    ):
        raise ValueError("patch names must be non-empty strings")
    if known:
        unknown = set(boundaries) - known
        missing = known - set(boundaries)
        if unknown:
            messages.append(
                "Configured patches absent from mesh: " + ", ".join(sorted(unknown))
            )
        if missing:
            messages.append(
                "Mesh patches without explicit editor settings: "
                + ", ".join(sorted(missing))
            )
    pressure_refs = []
    for name, boundary in boundaries.items():
        if not isinstance(boundary, Mapping):
            messages.append(f"{name}: invalid boundary object")
            continue
        kind = boundary.get("type")
        if not isinstance(kind, str) or kind not in BOUNDARY_FIELD_SPECS:
            messages.append(f"{name}: invalid patch type")
            continue
        if kind in _GEOMETRIC:
            continue
        fields = boundary.get("fields", [])
        if not _valid_fields(fields):
            messages.append(f"{name}: invalid boundary field list")
            fields = []
        elif not fields:
            messages.append(f"{name}: no explicit field condition")
        if "pressure" in fields:
            cond = condition_for_field(boundary, "pressure")
            if (
                cond.get("scalar_type") == "FIXED_VALUE"
                and _finite(cond.get("value")) is not None
            ):
                pressure_refs.append(name)
        ok, reason = boundary_runtime_support(boundary)
        if not ok:
            messages.append(f"{name}: native run blocked — {reason}")
    if boundaries and not pressure_refs:
        messages.append(
            "No explicit fixed pressure reference is recorded; verify the solver's pressure gauge strategy"
        )
    return tuple(messages)
