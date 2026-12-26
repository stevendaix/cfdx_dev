"""Patch-aware boundary field contracts mirroring supported C++ solver inputs."""

from __future__ import annotations

from dataclasses import dataclass
from math import isfinite

from .setup_model import ChangeImpact, ParameterType


@dataclass(frozen=True)
class BoundaryFieldSpec:
    name: str
    kind: ParameterType
    unit: str | None = None
    default: object = None
    impact: ChangeImpact = ChangeImpact.REQUIRES_RESTART


@dataclass(frozen=True)
class BoundaryTypeSpec:
    key: str
    fields: tuple[BoundaryFieldSpec, ...]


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
    if not isinstance(boundary_type, str) or boundary_type not in BOUNDARY_FIELD_SPECS:
        raise KeyError(f"unsupported boundary type: {boundary_type}")
    return BOUNDARY_FIELD_SPECS[boundary_type]


def fields_for_field(field: str):
    if not isinstance(field, str) or field not in FIELD_SPECS:
        raise KeyError(f"unsupported boundary field: {field}")
    return FIELD_SPECS[field]


def _is_finite_number(value: object) -> bool:
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        return False
    try:
        return isfinite(value)
    except OverflowError:
        return False


def validate_boundary_definition(
    boundary: dict, *, known_fields: tuple[str, ...] = ()
) -> None:
    """Validate the supported single-field wire shape and staged field data."""
    if not isinstance(boundary, dict):
        raise ValueError("boundary definition must be a mapping")  # noqa: TRY004
    kind = boundary.get("type")
    fields_for_boundary_type(kind)
    fields = boundary.get("fields", ())
    if not isinstance(fields, (list, tuple)) or any(
        not isinstance(field, str) for field in fields
    ):
        raise ValueError("boundary fields must be a list of names")
    if len(set(fields)) != len(fields):
        raise ValueError("duplicate boundary fields")
    if not isinstance(known_fields, (list, tuple)) or any(
        not isinstance(field, str) for field in known_fields
    ):
        raise ValueError("known boundary fields must be a list of names")
    if kind in _GEOMETRIC_TYPES and (
        fields
        or any(key in boundary for key in _LEGACY_KEYS)
        or any(key in boundary for key in ("value_x", "value_y", "value_z"))
    ):
        raise ValueError(f"{kind} must not declare scalar/velocity field values")
    declared = tuple(dict.fromkeys((*fields, *known_fields)))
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
        if mode not in allowed:
            raise ValueError(f"unsupported {field} boundary type: {mode!r}")
        if field == "velocity":
            vector = condition.get("velocity_value", (0.0, 0.0, 0.0))
            if not isinstance(vector, (list, tuple)) or len(vector) != 3:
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
    if "scalar_type" in boundary and boundary["scalar_type"] not in (
        *SCALAR_TYPES,
        "WALL_K_ZERO",
        "WALL_OMEGA_SST",
    ):
        raise ValueError(
            f"unsupported scalar boundary type: {boundary['scalar_type']!r}"
        )
    for key in ("value", "gradient"):
        if key in boundary and not _is_finite_number(boundary[key]):
            raise ValueError(f"boundary {key} must be a finite number")
    if "velocity_type" in boundary and boundary["velocity_type"] not in VELOCITY_TYPES:
        raise ValueError("unsupported velocity boundary type")
    if "velocity_value" in boundary:
        vector = boundary["velocity_value"]
        if not isinstance(vector, (list, tuple)) or len(vector) != 3:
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
        if not _is_finite_number(boundary[key]):
            raise ValueError(f"boundary {key} must be a finite number")
        if (
            "velocity_value" in boundary
            and boundary[key] != boundary["velocity_value"][index]
        ):
            raise ValueError(f"boundary {key} disagrees with velocity_value")
    runtime_ok, explanation = boundary_runtime_support(boundary)
    if not runtime_ok:
        raise ValueError(explanation)


def boundary_defaults(boundary_type: str) -> dict[str, object]:
    return {f.name: f.default for f in fields_for_boundary_type(boundary_type)}


def scalar_fields_for_boundary_type(boundary_type: str):
    """Compatibility accessor for boundary field specifications."""
    return fields_for_boundary_type(boundary_type)
