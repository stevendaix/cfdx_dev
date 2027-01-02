"""Patch-aware boundary field contracts mirroring supported C++ solver inputs."""

from __future__ import annotations

import unicodedata
from dataclasses import dataclass
from math import isfinite

from .setup_model import ChangeImpact, ParameterType

_MAX_NAME_CHARS = 256
_MAX_TEXT_CHARS = 4096


def _is_clean_text(value: object, max_chars: int) -> bool:
    # Exact str only: a subclass may carry a hostile __hash__/__eq__ into
    # the spec-dict, duplicate and mode lookups below.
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


def _finite_number(value: object) -> float | None:
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        return None
    try:
        # C slots: a hostile subclass __float__ must not leak a raw
        # RuntimeError, and a legitimate subclass (numpy float64
        # included) keeps its exact stored value.
        number = (
            float.__float__(value) if isinstance(value, float) else int.__float__(value)
        )
    except (OverflowError, ValueError):
        return None
    return number if isfinite(number) else None


def _is_finite_number(value: object) -> bool:
    return _finite_number(value) is not None


def _snapshot_mapping(value: object) -> dict | None:
    """Exact dict copy of a dict, read through the C slots.

    A dict subclass with lying get/items/iter overrides is read on its
    stored contents; any failure (hostile key hash/eq) is a clean
    rejection instead of a raw exception.
    """
    if not isinstance(value, dict):
        return None
    try:
        return {key: dict.__getitem__(value, key) for key in dict.__iter__(value)}
    except Exception:  # noqa: BLE001 - hostile key hash/eq
        return None


def _snapshot_sequence(value: object) -> list | None:
    """Exact list copy of a list/tuple, bypassing hostile subclass hooks."""
    if isinstance(value, list):
        return [list.__getitem__(value, i) for i in range(list.__len__(value))]
    if isinstance(value, tuple):
        return [tuple.__getitem__(value, i) for i in range(tuple.__len__(value))]
    return None


def _snapshot_boundary(boundary: object) -> dict | None:
    """Snapshot a boundary so downstream helpers only see exact containers."""
    snapshot = _snapshot_mapping(boundary)
    if snapshot is None:
        return None
    vector = _snapshot_sequence(snapshot.get("velocity_value"))
    if vector is not None:
        snapshot["velocity_value"] = vector
    declared = _snapshot_sequence(snapshot.get("fields"))
    if declared is not None:
        snapshot["fields"] = declared
    staged = _snapshot_mapping(snapshot.get("field_conditions"))
    if staged is not None:
        conditions = {}
        for name, entry in staged.items():
            entry_snapshot = _snapshot_mapping(entry)
            if entry_snapshot is not None:
                entry_vector = _snapshot_sequence(entry_snapshot.get("velocity_value"))
                if entry_vector is not None:
                    entry_snapshot["velocity_value"] = entry_vector
                conditions[name] = entry_snapshot
            else:
                conditions[name] = entry
        snapshot["field_conditions"] = conditions
    return snapshot


@dataclass(frozen=True)
class BoundaryFieldSpec:
    name: str
    kind: ParameterType
    unit: str | None = None
    default: object = None
    impact: ChangeImpact = ChangeImpact.REQUIRES_RESTART

    def __post_init__(self) -> None:
        if not _is_clean_text(self.name, _MAX_NAME_CHARS) or any(
            char.isspace() for char in self.name
        ):
            raise ValueError("boundary field name must be clean text without spaces")
        if not isinstance(self.kind, ParameterType):
            raise ValueError(f"{self.name}: kind must be a ParameterType")  # noqa: TRY004
        if self.unit is not None and not _is_clean_text(self.unit, _MAX_NAME_CHARS):
            raise ValueError(f"{self.name}: unit must be clean text")
        if not isinstance(self.impact, ChangeImpact):
            raise ValueError(f"{self.name}: impact must be a ChangeImpact")  # noqa: TRY004
        if self.default is not None and not _default_matches_kind(
            self.default, self.kind
        ):
            raise ValueError(f"{self.name}: default does not match {self.kind.value}")


def _default_matches_kind(default: object, kind: ParameterType) -> bool:
    if kind is ParameterType.BOOL:
        return isinstance(default, bool)
    if kind is ParameterType.INTEGER:
        return (
            isinstance(default, int)
            and not isinstance(default, bool)
            and abs(default) <= 2**63 - 1
        )
    if kind is ParameterType.REAL:
        return _is_finite_number(default)
    # STRING and CHOICE
    return _is_clean_text(default, _MAX_TEXT_CHARS)


@dataclass(frozen=True)
class BoundaryTypeSpec:
    key: str
    fields: tuple[BoundaryFieldSpec, ...]

    def __post_init__(self) -> None:
        if not _is_clean_text(self.key, _MAX_NAME_CHARS) or any(
            char.isspace() for char in self.key
        ):
            raise ValueError("boundary type key must be clean text without spaces")
        if type(self.fields) is not tuple or any(
            not isinstance(field, BoundaryFieldSpec) for field in self.fields
        ):
            raise ValueError(f"{self.key}: fields must be a tuple of BoundaryFieldSpec")
        names = [field.name for field in self.fields]
        if len(set(names)) != len(names):
            raise ValueError(f"{self.key}: duplicate boundary field names")


SCALAR_TYPES = ("FIXED_VALUE", "ZERO_GRADIENT", "FIXED_GRADIENT")
VELOCITY_TYPES = ("FIXED_VALUE", "ZERO_GRADIENT")
# Legacy single-field wire keys; mirrors boundary_editor._LEGACY_KEYS.
_LEGACY_KEYS = ("scalar_type", "value", "gradient", "velocity_type", "velocity_value")
_GEOMETRIC_TYPES = frozenset(("symmetry", "periodic", "interface", "empty"))

VECTOR_FIELDS = (
    BoundaryFieldSpec("type", ParameterType.CHOICE, None, "ZERO_GRADIENT"),
    BoundaryFieldSpec("value_x", ParameterType.REAL, "m/s", 0.0),
    BoundaryFieldSpec("value_y", ParameterType.REAL, "m/s", 0.0),
    BoundaryFieldSpec("value_z", ParameterType.REAL, "m/s", 0.0),
)
SCALAR_FIELDS = (
    BoundaryFieldSpec("type", ParameterType.CHOICE, None, "ZERO_GRADIENT"),
    BoundaryFieldSpec("value", ParameterType.REAL, None, 0.0),
    BoundaryFieldSpec("gradient", ParameterType.REAL, None, 0.0),
)

BOUNDARY_FIELD_SPECS = {
    "inlet": VECTOR_FIELDS,
    "outlet": VECTOR_FIELDS,
    "wall": VECTOR_FIELDS,
    "symmetry": (
        BoundaryFieldSpec("type", ParameterType.CHOICE, None, "ZERO_GRADIENT"),
    ),
    "periodic": (),
    "interface": (),
    "empty": (),
}

FIELD_SPECS = {
    "velocity": VECTOR_FIELDS,
    "pressure": SCALAR_FIELDS,
    "temperature": SCALAR_FIELDS,
    "k": SCALAR_FIELDS,
    "epsilon": SCALAR_FIELDS,
    "omega": SCALAR_FIELDS,
}


def fields_for_boundary_type(boundary_type: str):
    if type(boundary_type) is not str or boundary_type not in BOUNDARY_FIELD_SPECS:
        raise KeyError(f"unsupported boundary type: {boundary_type!r}")
    return BOUNDARY_FIELD_SPECS[boundary_type]


def fields_for_field(field: str):
    if type(field) is not str or field not in FIELD_SPECS:
        raise KeyError(f"unsupported boundary field: {field!r}")
    return FIELD_SPECS[field]


def validate_boundary_definition(
    boundary: dict, *, known_fields: tuple[str, ...] = ()
) -> None:
    """Validate the supported single-field wire shape and staged field data."""
    snapshot = _snapshot_boundary(boundary)
    if snapshot is None:
        raise ValueError("boundary definition must be a mapping")
    boundary = snapshot
    kind = boundary.get("type")
    if type(kind) is not str:
        raise ValueError(f"unsupported boundary type: {kind!r}")
    fields_for_boundary_type(kind)
    fields = _snapshot_sequence(boundary.get("fields", ()))
    if fields is None or any(type(field) is not str for field in fields):
        raise ValueError("boundary fields must be a list of names")
    # Normalize to a list so a tuple field list, explicitly accepted
    # above, also satisfies the runtime-support list check.
    boundary["fields"] = fields
    if len(set(fields)) != len(fields):
        raise ValueError("duplicate boundary fields")
    known = _snapshot_sequence(known_fields)
    if known is None or any(type(field) is not str for field in known):
        raise ValueError("known boundary fields must be a list of names")
    if kind in _GEOMETRIC_TYPES and (
        fields
        or any(key in boundary for key in _LEGACY_KEYS)
        or any(key in boundary for key in ("value_x", "value_y", "value_z"))
    ):
        raise ValueError(f"{kind} must not declare scalar/velocity field values")
    declared = tuple(dict.fromkeys((*fields, *known)))
    for field in declared:
        fields_for_field(field)
    from .boundary_editor import boundary_runtime_support, condition_for_field

    for field in declared:
        if field not in fields:
            continue
        condition = condition_for_field(boundary, field)
        mode_key = "velocity_type" if field == "velocity" else "scalar_type"
        mode = condition.get(mode_key, "ZERO_GRADIENT")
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
        if type(mode) is not str or mode not in allowed:
            raise ValueError(f"unsupported {field} boundary type: {mode!r}")
        if field == "velocity":
            vector = _snapshot_sequence(
                condition.get("velocity_value", (0.0, 0.0, 0.0))
            )
            if vector is None or len(vector) != 3:
                raise ValueError("velocity_value must contain three components")
            for item in vector:
                if not _is_finite_number(item):
                    raise ValueError("velocity_value must contain finite numbers")
        else:
            for key in ("value", "gradient"):
                if not _is_finite_number(condition.get(key, 0.0)):
                    raise ValueError(f"{field}.{key} must be a finite number")
    # Legacy condition data that is present but not declared in fields
    # (historical shape, or a stale second condition) is still sent
    # natively, so its contents are validated instead of ignored. The
    # field-specific mode restriction above applies when it is declared.
    if "scalar_type" in boundary and (
        type(boundary["scalar_type"]) is not str
        or boundary["scalar_type"]
        not in (
            *SCALAR_TYPES,
            "WALL_K_ZERO",
            "WALL_OMEGA_SST",
        )
    ):
        raise ValueError(
            f"unsupported scalar boundary type: {boundary['scalar_type']!r}"
        )
    for key in ("value", "gradient"):
        if key in boundary and not _is_finite_number(boundary[key]):
            raise ValueError(f"boundary {key} must be a finite number")
    if "velocity_type" in boundary and (
        type(boundary["velocity_type"]) is not str
        or boundary["velocity_type"] not in VELOCITY_TYPES
    ):
        raise ValueError("unsupported velocity boundary type")
    if "velocity_value" in boundary:
        vector = _snapshot_sequence(boundary["velocity_value"])
        if vector is None or len(vector) != 3:
            raise ValueError("velocity_value must contain three components")
        for item in vector:
            if not _is_finite_number(item):
                raise ValueError("velocity_value must contain finite numbers")
    # value_x/value_y/value_z are the per-component names exposed by the
    # setup schema for velocity_value. When present in a stored boundary
    # they must be finite and agree with the canonical vector; a stale
    # component must not silently shadow (or contradict) velocity_value.
    for index, key in enumerate(("value_x", "value_y", "value_z")):
        if key not in boundary:
            continue
        component = _finite_number(boundary[key])
        if component is None:
            raise ValueError(f"boundary {key} must be a finite number")
        if "velocity_value" in boundary:
            canonical = _finite_number(boundary["velocity_value"][index])
            if canonical is None or component != canonical:
                raise ValueError(f"boundary {key} disagrees with velocity_value")
    runtime_ok, explanation = boundary_runtime_support(boundary)
    if not runtime_ok:
        raise ValueError(explanation)


def boundary_defaults(boundary_type: str) -> dict[str, object]:
    return {f.name: f.default for f in fields_for_boundary_type(boundary_type)}


def scalar_fields_for_boundary_type(boundary_type: str):
    """Compatibility accessor for boundary field specifications."""
    return fields_for_boundary_type(boundary_type)
