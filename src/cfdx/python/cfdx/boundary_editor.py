"""Lossless, solver-aware boundary editor actions (no Qt dependency).

The current CFDX case contract has a legacy *single-field* encoding. Editing
another field must not silently erase the first one. Multiple independent
field conditions may be staged and saved in the case, but native execution is
blocked by validate_case until a multi-field solver mapping is certified.
"""

from __future__ import annotations

import copy
from collections.abc import Mapping
from dataclasses import dataclass
from math import isfinite

from .boundary_setup import (
    BOUNDARY_FIELD_SPECS,
    FIELD_SPECS,
    SCALAR_TYPES,
    VELOCITY_TYPES,
)

_LEGACY_KEYS = frozenset(
    (
        "scalar_type",
        "value",
        "gradient",
        "velocity_type",
        "velocity_value",
    )
)
_NO_FIELDS = frozenset(("symmetry", "periodic", "interface", "empty"))


def _exact_text(value: object) -> str | None:
    """The value itself if it is exact ``str``, else None.

    Str subclasses are rejected, matching boundary_setup/matrix: a
    subclass may carry hostile ``__hash__``/``__eq__`` into lookups.
    """
    return value if type(value) is str else None


def _snapshot_mapping(value: object) -> dict[object, object] | None:
    """Exact dict copy of a mapping, or None if unreadable safely.

    Dict subclasses are read through the C slots; other mappings are
    read once and any failure is a clean rejection. String keys are
    normalized to exact ``str`` so later lookups run no hooks.
    """
    if isinstance(value, dict):
        try:
            snapshot: dict[object, object] = {}
            for key in dict.__iter__(value):
                exact = _exact_text(key)
                snapshot[exact if exact is not None else key] = dict.__getitem__(
                    value, key
                )
            return snapshot
        except Exception:  # noqa: BLE001 - hostile key hash/eq
            return None
    if not isinstance(value, Mapping):
        return None
    try:
        snapshot = {}
        for key in value:
            exact = _exact_text(key)
            snapshot[exact if exact is not None else key] = value[key]
        return snapshot
    except Exception:  # noqa: BLE001 - hostile mapping hooks
        return None


def _snapshot_sequence(value: object) -> list[object] | None:
    """Exact list copy of a list/tuple, bypassing subclass hooks."""
    if isinstance(value, list):
        return [list.__getitem__(value, i) for i in range(list.__len__(value))]
    if isinstance(value, tuple):
        return [tuple.__getitem__(value, i) for i in range(tuple.__len__(value))]
    return None


def _deepcopy_exact(value: object, memo: dict[int, object] | None = None) -> object:
    """Deep copy without running container subclass hooks (cycles kept)."""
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
            result[key] = _deepcopy_exact(item, memo)
        return result
    if isinstance(value, (list, tuple)):
        if id(value) in memo:
            return memo[id(value)]
        items = _snapshot_sequence(value)
        assert items is not None
        if isinstance(value, list):
            result_list: list[object] = []
            memo[id(value)] = result_list
            result_list.extend(_deepcopy_exact(item, memo) for item in items)
            return result_list
        result_tuple = tuple(_deepcopy_exact(item, memo) for item in items)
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
        copied = [_deepcopy_exact(item, memo) for item in items]
        return set(copied) if isinstance(value, set) else frozenset(copied)
    exact = _exact_text(value)
    if exact is not None:
        return exact
    try:
        return copy.deepcopy(value, memo)  # type: ignore[arg-type]
    except Exception as exc:
        raise ValueError("boundary metadata cannot be copied safely") from exc


@dataclass(frozen=True, slots=True)
class BoundaryPreset:
    name: str
    patch_type: str
    field: str | None
    condition: str | None
    explanation: str


BOUNDARY_PRESETS = (
    BoundaryPreset(
        "Velocity inlet",
        "inlet",
        "velocity",
        "FIXED_VALUE",
        "Prescribe the velocity components; confirm magnitude and flow direction.",
    ),
    BoundaryPreset(
        "Pressure outlet",
        "outlet",
        "pressure",
        "FIXED_VALUE",
        "Prescribe an outlet pressure; verify the pressure reference and possible backflow.",
    ),
    BoundaryPreset(
        "No-slip wall",
        "wall",
        "velocity",
        "FIXED_VALUE",
        "Set wall velocity to zero for a stationary no-slip wall.",
    ),
    BoundaryPreset(
        "Moving wall",
        "wall",
        "velocity",
        "FIXED_VALUE",
        "Set a physically justified, nonzero wall velocity.",
    ),
    BoundaryPreset(
        "Symmetry",
        "symmetry",
        None,
        None,
        "Geometric symmetry; do not invent scalar or velocity values.",
    ),
)


def _number(value: object, name: str) -> float:
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        raise ValueError(f"{name} must be a finite real number")  # noqa: TRY004
    try:
        number = (
            float.__float__(value) if isinstance(value, float) else int.__float__(value)
        )
    except (OverflowError, ValueError) as exc:
        raise ValueError(f"{name} must be a finite real number") from exc
    if not isfinite(number):
        raise ValueError(f"{name} must be a finite real number")
    return number


def _mode(field: str, mode: str) -> str:
    exact_field = _exact_text(field)
    if exact_field is None or exact_field not in FIELD_SPECS:
        raise ValueError(f"unsupported field: {field!r}")
    field = exact_field
    allowed = (
        VELOCITY_TYPES
        if field == "velocity"
        else SCALAR_TYPES
        + (
            ("WALL_K_ZERO",)
            if field == "k"
            else ("WALL_OMEGA_SST",)
            if field == "omega"
            else ()
        )
    )
    exact_mode = _exact_text(mode)
    if exact_mode is None or exact_mode not in allowed:
        raise ValueError(f"unsupported {field} condition: {mode!r}")
    return exact_mode


def _copy_condition(condition: Mapping[str, object]) -> dict[str, object]:
    # Deep-copy so mutating the returned condition cannot rewrite the
    # stored boundary through aliasing.
    copied = _deepcopy_exact(dict(condition))
    assert isinstance(copied, dict)
    return copied  # type: ignore[return-value]


def condition_for_field(
    boundary: Mapping[str, object], field: str
) -> dict[str, object]:
    """Return stored condition for exactly one selected field, if present.

    The ``fields`` list is the declaration authority: a staged condition
    for a field that is not declared there is not a configured condition
    (validate/runtime still reject the orphan), and a malformed staged
    entry must not resurrect the legacy keys it replaced. A legacy
    velocity condition without a field list is unambiguous and readable;
    a legacy scalar condition without one cannot be attributed to a
    specific scalar field, so it is not guessed.
    """
    snapshot = _snapshot_mapping(boundary)
    if snapshot is None:
        raise ValueError("boundary definition must be a mapping")
    boundary = snapshot  # type: ignore[assignment]
    exact_field = _exact_text(field)
    if exact_field is None or exact_field not in FIELD_SPECS:
        raise ValueError(f"unsupported field: {field!r}")
    field = exact_field
    recorded = boundary.get("fields")
    recorded_items = _snapshot_sequence(recorded)
    declared = (
        [name for name in (_exact_text(item) for item in recorded_items) if name]
        if recorded_items is not None
        and all(isinstance(item, str) for item in recorded_items)
        else []
    )
    if "field_conditions" in boundary:
        staged = _snapshot_mapping(boundary["field_conditions"])
        if staged is None:
            return {}
        if field in staged:
            entry = _snapshot_mapping(staged[field])
            if field not in declared or entry is None:
                return {}
            return _copy_condition(entry)  # type: ignore[arg-type]
    if declared == [field]:
        return _copy_condition(
            {key: boundary[key] for key in _LEGACY_KEYS if key in boundary}
        )
    if (
        field == "velocity"
        and (recorded is None or recorded_items == [])
        and any(key in boundary for key in ("velocity_type", "velocity_value"))
    ):
        return _copy_condition(
            {
                key: boundary[key]
                for key in ("velocity_type", "velocity_value")
                if key in boundary
            }
        )
    return {}


def _canonical_condition(
    field: str,
    mode: str,
    *,
    value: object = 0.0,
    gradient: object = 0.0,
    velocity: object = (0.0, 0.0, 0.0),
) -> dict[str, object]:
    mode = _mode(field, mode)
    field = _exact_text(field) or field
    if field == "velocity":
        items = _snapshot_sequence(velocity)
        if items is None or len(items) != 3:
            raise ValueError("velocity must be an XYZ vector")
        vector = [_number(v, "velocity component") for v in items]
        return {"velocity_type": mode, "velocity_value": vector}
    return {
        "scalar_type": mode,
        "value": _number(value, "boundary value"),
        "gradient": _number(gradient, "boundary gradient"),
    }


def apply_boundary_condition(
    existing: Mapping[str, object] | None,
    *,
    patch_type: str,
    field: str | None = None,
    mode: str | None = None,
    value: object = 0.0,
    gradient: object = 0.0,
    velocity: object = (0.0, 0.0, 0.0),
    allow_type_change: bool = False,
) -> dict[str, object]:
    """Build a new case boundary without mutating the previous one.

    For a single field the legacy schema is maintained byte-for-byte in shape.
    A second field is staged losslessly; validate_case reports the unimplemented
    native multi-field mapping as a blocking error.
    """
    exact_patch = _exact_text(patch_type)
    if exact_patch is None or exact_patch not in BOUNDARY_FIELD_SPECS:
        raise ValueError(f"unsupported patch type: {patch_type!r}")
    patch_type = exact_patch
    if not isinstance(allow_type_change, bool):
        raise ValueError("allow_type_change must be a boolean")  # noqa: TRY004
    snapshot = {} if existing is None else _snapshot_mapping(existing)
    if snapshot is None:
        raise ValueError("existing boundary definition must be a mapping")
    # Deep copy: the result must never alias nested metadata or staged
    # conditions of the previous boundary.
    previous = _deepcopy_exact(snapshot)
    assert isinstance(previous, dict)
    old_type = _exact_text(previous.get("type"))
    if old_type is not None and old_type != patch_type and not allow_type_change:
        raise ValueError("changing the patch kind requires explicit confirmation")
    if old_type is not None and old_type != patch_type:
        for key in (*_LEGACY_KEYS, "fields", "field_conditions"):
            previous.pop(key, None)
    result = dict(previous)
    result["type"] = patch_type
    if patch_type in _NO_FIELDS:
        for key in (*_LEGACY_KEYS, "fields", "field_conditions"):
            result.pop(key, None)
        return result
    if field is None or mode is None:
        raise ValueError("a field and condition are required for this patch type")
    condition = _canonical_condition(
        field, mode, value=value, gradient=gradient, velocity=velocity
    )
    field = _exact_text(field) or field
    raw_old_fields = previous.get("fields", [])
    old_field_items = _snapshot_sequence(raw_old_fields)
    if (
        not isinstance(raw_old_fields, list)
        or old_field_items is None
        or any(not isinstance(item, str) for item in old_field_items)
    ):
        raise ValueError("existing boundary fields are invalid")
    old_fields = [_exact_text(item) for item in old_field_items]
    if any(name not in FIELD_SPECS for name in old_fields):
        raise ValueError("existing boundary fields are invalid")
    if len(old_fields) != len(set(old_fields)):
        raise ValueError("duplicate boundary fields")
    staged_existing = _snapshot_mapping(previous.get("field_conditions", {}))
    if staged_existing is None:
        raise ValueError("existing field conditions must be a mapping")
    if staged_existing and len(old_fields) <= 1:
        # Staged conditions without a multi-field list would be silently
        # dropped by the legacy single-field shape below.
        raise ValueError("existing staged field conditions are inconsistent")
    if not old_fields and any(key in previous for key in _LEGACY_KEYS):
        # A stored condition with no field list cannot be staged losslessly;
        # overwriting it would silently erase the previous condition.
        raise ValueError("existing boundary condition has no field list")
    updated_fields = list(old_fields)
    if field not in updated_fields:
        updated_fields.append(field)
    if len(updated_fields) == 1:
        result.pop("field_conditions", None)
        result["fields"] = [field]
        for key in _LEGACY_KEYS:
            result.pop(key, None)
        result.update(condition)
        return result
    staged = staged_existing
    conditions = {}
    for raw_name, entry in staged.items():
        name = _exact_text(raw_name)
        if name is None or name not in old_fields:
            raise ValueError(f"staged condition for undeclared field: {raw_name!r}")
        entry_snapshot = _snapshot_mapping(entry)
        if entry_snapshot is None:
            raise ValueError(f"staged condition for {name} must be a mapping")
        # Re-canonicalize stored conditions so invalid modes/values are
        # not preserved into the new boundary; defaults mirror
        # validate_boundary_definition for absent keys.
        if name == "velocity":
            conditions[name] = _canonical_condition(
                name,
                entry_snapshot.get("velocity_type", "ZERO_GRADIENT"),  # type: ignore[arg-type]
                velocity=entry_snapshot.get("velocity_value", (0.0, 0.0, 0.0)),
            )
        else:
            conditions[name] = _canonical_condition(
                name,
                entry_snapshot.get("scalar_type", "ZERO_GRADIENT"),  # type: ignore[arg-type]
                value=entry_snapshot.get("value", 0.0),
                gradient=entry_snapshot.get("gradient", 0.0),
            )
    for name in old_fields:
        if name not in conditions:
            legacy = condition_for_field(previous, name)
            if not legacy:
                raise ValueError(f"missing previous condition for {name}")
            if name == "velocity":
                conditions[name] = _canonical_condition(
                    name,
                    legacy.get("velocity_type", "ZERO_GRADIENT"),  # type: ignore[arg-type]
                    velocity=legacy.get("velocity_value", (0.0, 0.0, 0.0)),
                )
            else:
                conditions[name] = _canonical_condition(
                    name,
                    legacy.get("scalar_type", "ZERO_GRADIENT"),  # type: ignore[arg-type]
                    value=legacy.get("value", 0.0),
                    gradient=legacy.get("gradient", 0.0),
                )
    conditions[field] = condition
    for key in _LEGACY_KEYS:
        result.pop(key, None)
    result["fields"] = updated_fields
    result["field_conditions"] = conditions
    return result


def boundary_runtime_support(boundary: Mapping[str, object]) -> tuple[bool, str]:
    """Fail closed on staged multi-field conditions without a native mapping."""
    snapshot = _snapshot_mapping(boundary)
    if snapshot is None:
        return False, "invalid boundary definition"
    boundary = snapshot  # type: ignore[assignment]
    raw_fields = boundary.get("fields", [])
    field_items = _snapshot_sequence(raw_fields)
    fields = (
        [_exact_text(name) for name in field_items] if field_items is not None else []
    )
    if (
        not isinstance(raw_fields, list)
        or field_items is None
        or any(name is None or name not in FIELD_SPECS for name in fields)
        or len(fields) != len(set(fields))
    ):
        return False, "invalid field list"
    staged = _snapshot_mapping(boundary.get("field_conditions", {}))
    if staged is None or any(
        _exact_text(name) is None or _exact_text(name) not in fields for name in staged
    ):
        return False, "invalid staged field conditions"
    kind = _exact_text(boundary.get("type"))
    if kind is None or kind not in BOUNDARY_FIELD_SPECS:
        return False, "invalid boundary type"
    if kind in _NO_FIELDS and (
        fields or staged or any(key in boundary for key in _LEGACY_KEYS)
    ):
        return False, f"{kind} must not declare field conditions"
    if len(fields) > 1 or staged:
        return (
            False,
            "multi-field boundaries require explicit native CaseSetup export before CLI execution",
        )
    return (
        True,
        "single-field editor contract (native HDF5 CaseSetup bridge not certified)",
    )
