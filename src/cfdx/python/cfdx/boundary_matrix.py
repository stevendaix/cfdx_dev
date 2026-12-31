"""Field-aware patch matrix for the Workbench editor (no Qt dependencies).

The existing single-field Python editor contract is not yet a certified mapping
onto the C++ CaseSetup HDF5 attribute. Multi-field configurations are blocked.
Additional field conditions can be staged losslessly but must be visibly marked
as blocked; no silent projection to Fluent/OpenFOAM-specific BC semantics.
"""

from __future__ import annotations

import copy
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
_MAX_ROW_VALUE_CHARS = 128
_MAX_RUNTIME_NOTE_CHARS = 512
_MAX_MESH_PATCH_NAMES = 100_000
_MAX_BOUNDARY_PATCHES = 100_000
_MAX_ADVICE_MESSAGES = 100
_MAX_ADVICE_NAMES = 20
_MAX_METADATA_DEPTH = 100


def _is_clean_text(value: object, max_chars: int) -> bool:
    return (
        type(value) is str
        and bool(value)
        and len(value) <= max_chars
        and not any(
            unicodedata.category(char) in {"Cc", "Cf", "Cs"}
            or char in {"\u2028", "\u2029"}
            for char in value
        )
    )


def _clean_name(value: object) -> bool:
    # Exact str only: a subclass may carry a hostile __hash__ into the
    # sorted/set lookups below, and padded/format-char names would not
    # match the mesh patch they claim to configure.
    return (
        _is_clean_text(value, _MAX_PATCH_NAME_CHARS)
        and bool(value.strip())  # type: ignore[union-attr]
        and value == value.strip()  # type: ignore[union-attr]
    )


def _finite(value: object) -> float | None:
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        return None
    try:
        # C slots: a hostile subclass __float__ must not leak a raw
        # RuntimeError/TypeError, and a legitimate subclass (numpy
        # float64 included) keeps its exact stored value.
        number = (
            float.__float__(value) if isinstance(value, float) else int.__float__(value)
        )
    except (OverflowError, ValueError):
        return None
    return number if isfinite(number) else None


def _snapshot_sequence(value: object) -> list[object] | None:
    """Exact list copy of a list/tuple, bypassing hostile subclass hooks."""
    if isinstance(value, list):
        return [list.__getitem__(value, i) for i in range(list.__len__(value))]
    if isinstance(value, tuple):
        return [tuple.__getitem__(value, i) for i in range(tuple.__len__(value))]
    return None


def _field_list(fields: object) -> list[str] | None:
    if not isinstance(fields, list):
        return None
    if list.__len__(fields) > len(FIELD_SPECS):
        # More entries than known fields can only be duplicates or
        # garbage; reject before copying a potentially huge list.
        return None
    snapshot = _snapshot_sequence(fields)
    if snapshot is None or not all(
        type(name) is str and name in FIELD_SPECS for name in snapshot
    ):
        return None
    if len(snapshot) != len(set(snapshot)):
        return None
    return snapshot  # type: ignore[return-value]


def _snapshot_mapping(
    value: object, max_items: int | None = None
) -> dict[object, object] | None:
    """Exact dict copy of a mapping, or None if it cannot be read safely.

    Dict subclasses are read through the C slots so hostile
    __iter__/__getitem__ overrides never run; other mappings are read
    once and any failure (including a hostile key hash) is a clean
    rejection instead of a raw exception. A mapping yielding the same
    key twice is rejected rather than letting the second value
    silently win, and ``max_items`` is enforced while copying so an
    oversized or endless mapping is stopped at the bound.
    """
    if isinstance(value, dict):
        items = ((key, dict.__getitem__(value, key)) for key in dict.__iter__(value))
    elif isinstance(value, Mapping):
        items = ((key, value[key]) for key in value)
    else:
        return None
    result: dict[object, object] = {}
    try:
        for key, item in items:
            if max_items is not None and len(result) >= max_items:
                return None
            if key in result:
                return None
            result[key] = item
    except Exception:  # noqa: BLE001 - hostile key hash/eq or mapping hooks
        return None
    return result


def _snapshot_condition(value: object) -> object:
    snapshot = _snapshot_mapping(value)
    if snapshot is None:
        return value
    vector = snapshot.get("velocity_value")
    copied = _snapshot_sequence(vector)
    if copied is not None:
        snapshot["velocity_value"] = copied
    return snapshot


def _snapshot_boundary(boundary: object) -> dict[object, object] | None:
    """Snapshot a boundary so downstream helpers only see exact containers."""
    snapshot = _snapshot_mapping(boundary)
    if snapshot is None:
        return None
    vector = snapshot.get("velocity_value")
    copied = _snapshot_sequence(vector)
    if copied is not None:
        snapshot["velocity_value"] = copied
    declared = snapshot.get("fields")
    if isinstance(declared, list):
        snapshot["fields"] = _snapshot_sequence(declared)
    staged = snapshot.get("field_conditions")
    staged_snapshot = _snapshot_mapping(staged)
    if staged_snapshot is not None:
        snapshot["field_conditions"] = {
            name: _snapshot_condition(entry) for name, entry in staged_snapshot.items()
        }
    return snapshot


def _deepcopy_metadata(
    value: object,
    memo: dict[int, object] | None = None,
    depth: int = 0,
) -> object:
    """Deep copy preserved metadata without container subclass hooks.

    The removal result must share no nested structure with the stored
    boundary, so editing the result cannot rewrite the original
    through aliasing. Cycles are preserved; nesting past the depth
    bound is a clean rejection instead of a raw RecursionError.
    """
    if depth > _MAX_METADATA_DEPTH:
        raise ValueError("boundary metadata is nested too deeply")
    if memo is None:
        memo = {}
    if isinstance(value, dict):
        if id(value) in memo:
            return memo[id(value)]
        snapshot = _snapshot_mapping(value)
        if snapshot is None:
            raise ValueError("boundary metadata must be a readable mapping")
        result: dict[object, object] = {}
        memo[id(value)] = result
        for key, item in snapshot.items():
            result[key] = _deepcopy_metadata(item, memo, depth + 1)
        return result
    if isinstance(value, (list, tuple)):
        if id(value) in memo:
            return memo[id(value)]
        items = _snapshot_sequence(value)
        assert items is not None
        if isinstance(value, list):
            result_list: list[object] = []
            memo[id(value)] = result_list
            result_list.extend(
                _deepcopy_metadata(item, memo, depth + 1) for item in items
            )
            return result_list
        result_tuple = tuple(
            _deepcopy_metadata(item, memo, depth + 1) for item in items
        )
        memo[id(value)] = result_tuple
        return result_tuple
    if isinstance(value, (set, frozenset)):
        try:
            items = list(
                set.__iter__(value)
                if isinstance(value, set)
                else frozenset.__iter__(value)
            )
        except Exception:  # noqa: BLE001 - hostile element hash/eq
            raise ValueError("boundary metadata set is unreadable") from None
        copied = [_deepcopy_metadata(item, memo, depth + 1) for item in items]
        return set(copied) if isinstance(value, set) else frozenset(copied)
    try:
        return copy.deepcopy(value, memo)  # type: ignore[arg-type]
    except Exception as exc:
        raise ValueError("boundary metadata cannot be copied safely") from exc


def _bounded_names(names: list[str]) -> str:
    """Display at most a few patch names, with an explicit remainder."""
    shown = ", ".join(names[:_MAX_ADVICE_NAMES])
    if len(names) > _MAX_ADVICE_NAMES:
        shown += f", … and {len(names) - _MAX_ADVICE_NAMES} more"
    return shown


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
            or not _is_clean_text(self.value, _MAX_ROW_VALUE_CHARS)
            or type(self.units) is not str
            or self.units != FIELD_UNITS[self.field]
            or type(self.native_supported) is not bool
            or not _is_clean_text(self.runtime_note, _MAX_RUNTIME_NOTE_CHARS)
        ):
            raise ValueError("invalid patch field row")


def field_rows(patch: str, boundary: Mapping[str, object]) -> tuple[PatchFieldRow, ...]:
    """Return one row per explicitly configured field, never inferred values."""
    if not _clean_name(patch):
        raise ValueError("patch name must be provided")
    snapshot = _snapshot_boundary(boundary)
    if snapshot is None:
        raise ValueError("boundary definition must be a mapping")
    boundary = snapshot  # type: ignore[assignment]
    kind = boundary.get("type")
    if type(kind) is not str or kind not in BOUNDARY_FIELD_SPECS:
        raise ValueError("invalid patch type")
    fields = _field_list(boundary.get("fields", []))
    if fields is None:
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
            vec = _snapshot_sequence(data.get("velocity_value"))
            if vec is None or len(vec) != 3:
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
    snapshot = _snapshot_boundary(boundary)
    if snapshot is None:
        raise ValueError("boundary definition must be a mapping")
    boundary = snapshot  # type: ignore[assignment]
    kind = boundary.get("type")
    if type(kind) is not str or kind not in BOUNDARY_FIELD_SPECS:
        raise ValueError("invalid patch type")
    fields = _field_list(boundary.get("fields", []))
    if fields is None or type(field) is not str or field not in fields:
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
    # Preserved metadata is deep-copied: the result must not alias
    # nested structures of the stored boundary it was derived from.
    memo: dict[int, object] = {}
    result = {
        key: _deepcopy_metadata(value, memo)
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
        if any(type(key) is not str for key in values[name]) or not set(
            values[name]
        ) <= _condition_keys(name):
            raise ValueError(f"invalid {name} boundary condition keys")
    if remaining:
        field_rows("patch", result)
    return result


def boundary_matrix(boundaries: Mapping[str, object]) -> tuple[PatchFieldRow, ...]:
    snapshot = _snapshot_mapping(boundaries, max_items=_MAX_BOUNDARY_PATCHES)
    if snapshot is None or any(not _clean_name(name) for name in snapshot):
        raise ValueError("patch names must be non-empty strings")
    result = []
    for name in sorted(snapshot):
        data = snapshot[name]
        if not isinstance(data, Mapping):
            raise ValueError(f"invalid patch definition: {name}")  # noqa: TRY004
        result.extend(field_rows(name, data))  # type: ignore[arg-type]
    return tuple(result)


def setup_advice(
    boundaries: Mapping[str, object], mesh_patch_names=()
) -> tuple[str, ...]:
    """Non-blocking engineering guidance, never substituted for a solver gate."""
    messages = []
    if isinstance(mesh_patch_names, (str, bytes, Mapping)) or mesh_patch_names is None:
        raise ValueError("mesh patch names must be non-empty strings")
    if isinstance(mesh_patch_names, (list, tuple)):
        # The cap applies to sequences too, checked through the C
        # slots before copying, not only to generic iterables below.
        length = (
            list.__len__(mesh_patch_names)
            if isinstance(mesh_patch_names, list)
            else tuple.__len__(mesh_patch_names)
        )
        if length > _MAX_MESH_PATCH_NAMES:
            raise ValueError("mesh patch names must be non-empty strings")
    mesh_names = _snapshot_sequence(mesh_patch_names)
    if mesh_names is None:
        try:
            mesh_names = []
            for name in mesh_patch_names:
                mesh_names.append(name)
                if len(mesh_names) > _MAX_MESH_PATCH_NAMES:
                    raise ValueError("mesh patch names must be non-empty strings")
        except ValueError:
            raise
        except Exception as exc:
            raise ValueError("mesh patch names must be non-empty strings") from exc
    if any(not _clean_name(name) for name in mesh_names):
        raise ValueError("mesh patch names must be non-empty strings")
    known = set(mesh_names)
    if len(known) != len(mesh_names):
        raise ValueError("mesh patch names must be non-empty strings")
    boundaries_snapshot = _snapshot_mapping(boundaries, max_items=_MAX_BOUNDARY_PATCHES)
    if boundaries_snapshot is None or any(
        not _clean_name(name) for name in boundaries_snapshot
    ):
        raise ValueError("patch names must be non-empty strings")
    boundaries = boundaries_snapshot  # type: ignore[assignment]
    if known:
        unknown = set(boundaries) - known
        missing = known - set(boundaries)
        if unknown:
            messages.append(
                "Configured patches absent from mesh: "
                + _bounded_names(sorted(unknown))
            )
        if missing:
            messages.append(
                "Mesh patches without explicit editor settings: "
                + _bounded_names(sorted(missing))
            )
    pressure_refs = []
    for name, raw_boundary in boundaries.items():
        boundary = _snapshot_boundary(raw_boundary)
        if boundary is None:
            messages.append(f"{name}: invalid boundary object")
            continue
        kind = boundary.get("type")
        if type(kind) is not str or kind not in BOUNDARY_FIELD_SPECS:
            messages.append(f"{name}: invalid patch type")
            continue
        if kind in _GEOMETRIC:
            continue
        fields = _field_list(boundary.get("fields", []))
        if fields is None:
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
    if len(messages) > _MAX_ADVICE_MESSAGES:
        # The panel joins every message into one label; keep the
        # first warnings and state the remainder explicitly instead
        # of building an unbounded string.
        remainder = len(messages) - _MAX_ADVICE_MESSAGES
        messages = messages[:_MAX_ADVICE_MESSAGES] + [
            f"… and {remainder} more boundary warnings"
        ]
    if boundaries and not pressure_refs:
        messages.append(
            "No explicit fixed pressure reference is recorded; verify the solver's pressure gauge strategy"
        )
    return tuple(messages)
