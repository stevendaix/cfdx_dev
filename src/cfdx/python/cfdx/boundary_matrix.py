"""Field-aware patch matrix for the Workbench editor (no Qt dependencies).

The existing single-field Python editor contract is not yet a certified mapping
onto the C++ CaseSetup HDF5 attribute. Multi-field configurations are blocked.
Additional field conditions can be staged losslessly but must be visibly marked
as blocked; no silent projection to Fluent/OpenFOAM-specific BC semantics.
"""

from __future__ import annotations

import unicodedata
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


_MAX_PATCH_NAME_CHARS = 256


def _clean_name(value: object) -> bool:
    # Exact str only: a subclass may carry a hostile __hash__ into the
    # sorted/set lookups below, and padded/format-char names would not
    # match the mesh patch they claim to configure.
    return (
        type(value) is str
        and bool(value.strip())
        and value == value.strip()
        and len(value) <= _MAX_PATCH_NAME_CHARS
        and not any(unicodedata.category(char) in {"Cc", "Cf", "Cs"} for char in value)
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
        and all(type(name) is str and name in FIELD_SPECS for name in fields)
        and len(fields) == len(set(fields))
    )


def _condition_keys(field: str) -> set[str]:
    if field == "velocity":
        return {"velocity_type", "velocity_value"}
    return {"scalar_type", "value", "gradient"}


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

    def __post_init__(self) -> None:
        if (
            not _clean_name(self.patch)
            or type(self.patch_type) is not str
            or self.patch_type not in BOUNDARY_FIELD_SPECS
            or type(self.field) is not str
            or self.field not in FIELD_SPECS
            or type(self.mode) is not str
            or self.mode not in _allowed_modes(self.field)
            or type(self.value) is not str
            or not self.value
            or self.units != FIELD_UNITS[self.field]
            or type(self.native_supported) is not bool
            or type(self.runtime_note) is not str
            or not self.runtime_note
        ):
            raise ValueError("invalid patch field row")


def field_rows(patch: str, boundary: Mapping[str, object]) -> tuple[PatchFieldRow, ...]:
    """Return one row per explicitly configured field, never inferred values."""
    if not _clean_name(patch):
        raise ValueError("patch name must be provided")
    if not isinstance(boundary, Mapping):
        raise ValueError("boundary definition must be a mapping")  # noqa: TRY004
    kind = boundary.get("type")
    if type(kind) is not str or kind not in BOUNDARY_FIELD_SPECS:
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
        if type(mode) is not str or mode not in _allowed_modes(field):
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
    kind = boundary.get("type")
    if type(kind) is not str or kind not in BOUNDARY_FIELD_SPECS:
        raise ValueError("invalid patch type")
    fields = boundary.get("fields", [])
    if not _valid_fields(fields) or type(field) is not str or field not in fields:
        raise ValueError("field is not configured on this patch")
    # Condition-bearing data that is neither the removed field nor a
    # remaining declared field must not vanish in the collapse. The
    # matrix only displays declared fields, so an orphan staged entry
    # or stray legacy keys are invisible to whoever confirms removing
    # one field; dropping them would also launder a boundary that
    # validate/runtime reject into an apparently valid one. Legacy
    # keys are only the removed field's own condition in the canonical
    # single-field shape with no staged entry duplicating it.
    staged = boundary.get("field_conditions", {})
    if not isinstance(staged, Mapping):
        raise ValueError("staged field conditions must be a mapping")  # noqa: TRY004
    for name in staged:
        if type(name) is not str or name not in fields:
            raise ValueError(f"staged condition for undeclared field: {name!r}")
    legacy = {key for key in _LEGACY if key in boundary}
    if legacy and not (
        len(fields) == 1 and not staged and legacy <= _condition_keys(fields[0])
    ):
        raise ValueError(
            "legacy boundary condition keys are inconsistent with the declared fields"
        )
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
    # The collapsed/staged definition must itself be displayable: an
    # incomplete or garbage remaining condition (or stray keys smuggled
    # into the legacy wire shape) must not be certified by the removal.
    for name in remaining:
        if not set(values[name]) <= _condition_keys(name):
            raise ValueError(f"invalid {name} boundary condition keys")
    if remaining:
        field_rows("patch", result)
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
        if type(kind) is not str or kind not in BOUNDARY_FIELD_SPECS:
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
