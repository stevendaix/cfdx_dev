import pytest
from cfdx.boundary_setup import (
    BoundaryFieldSpec,
    BoundaryTypeSpec,
    fields_for_boundary_type,
    fields_for_field,
    validate_boundary_definition,
)
from cfdx.setup_model import ParameterType


def test_velocity_boundary_has_typed_components():
    fields = {f.name: f for f in fields_for_field("velocity")}
    assert fields["value_x"].unit == "m/s"


def test_unknown_boundary_type_is_rejected():
    with pytest.raises(KeyError):
        validate_boundary_definition({"type": "not-supported"})


def test_velocity_boundary_rejects_unknown_mode():
    with pytest.raises(ValueError):
        validate_boundary_definition(
            {"type": "inlet", "velocity_type": "ROBIN"}, known_fields=("velocity",)
        )


def test_malformed_boundary_inputs_are_rejected_cleanly():
    for boundary, known in (
        ({"type": ["inlet"]}, ()),
        ({"type": "inlet"}, "velocity"),
        ({"type": "inlet"}, (123,)),
        (
            {
                "type": "inlet",
                "fields": ["velocity"],
                "velocity_value": [10**400, 0, 0],
            },
            (),
        ),
        ({"type": "inlet", "fields": ["pressure"], "value": 10**400}, ()),
    ):
        with pytest.raises((KeyError, ValueError)):
            validate_boundary_definition(boundary, known_fields=known)


@pytest.mark.parametrize(
    "boundary",
    [
        # Geometric patches must not carry stored field conditions, even
        # without a fields list (apply_boundary_condition clears them).
        {"type": "symmetry", "scalar_type": "FIXED_VALUE", "value": 5.0},
        {
            "type": "periodic",
            "velocity_type": "FIXED_VALUE",
            "velocity_value": [1, 0, 0],
        },
        {"type": "empty", "value": 1.0},
        # Legacy condition data present but not declared in fields must
        # still be validated; it is what execution would send natively.
        {"type": "wall", "scalar_type": "GARBAGE", "value": float("nan")},
        {"type": "wall", "value": float("inf")},
        {"type": "inlet", "velocity_type": "ROBIN"},
        {"type": "inlet", "velocity_value": [0.0, float("nan"), 0.0]},
        {"type": "inlet", "velocity_value": [1.0, 2.0]},
        # A stale second condition next to the declared field is not
        # silently ignored when its contents are invalid.
        {
            "type": "wall",
            "fields": ["pressure"],
            "scalar_type": "FIXED_VALUE",
            "value": 1.0,
            "gradient": 0.0,
            "velocity_type": "ROBIN",
            "velocity_value": [float("nan"), 0.0, 0.0],
        },
        {
            "type": "wall",
            "fields": ["velocity"],
            "velocity_type": "FIXED_VALUE",
            "velocity_value": [0.0, 0.0, 0.0],
            "scalar_type": "GARBAGE",
            "value": float("nan"),
        },
    ],
)
def test_undeclared_or_geometric_legacy_conditions_are_rejected(boundary):
    with pytest.raises(ValueError):
        validate_boundary_definition(boundary)


@pytest.mark.parametrize(
    "boundary",
    [
        # Stale per-component keys must not shadow velocity_value.
        {
            "type": "inlet",
            "fields": ["velocity"],
            "velocity_type": "FIXED_VALUE",
            "velocity_value": [10.0, 0.0, 0.0],
            "value_x": float("nan"),
        },
        {
            "type": "inlet",
            "fields": ["velocity"],
            "velocity_type": "FIXED_VALUE",
            "velocity_value": [10.0, 0.0, 0.0],
            "value_x": 999.0,
        },
        {"type": "symmetry", "value_x": 1.0},
        {"type": "inlet", "value_y": "hot"},
    ],
)
def test_stale_velocity_components_are_rejected(boundary):
    with pytest.raises(ValueError):
        validate_boundary_definition(boundary)


def test_consistent_velocity_components_stay_accepted():
    validate_boundary_definition(
        {
            "type": "inlet",
            "fields": ["velocity"],
            "velocity_type": "FIXED_VALUE",
            "velocity_value": [10.0, -2.0, 0.5],
            "value_x": 10.0,
            "value_y": -2.0,
            "value_z": 0.5,
        }
    )


def test_legacy_value_without_field_list_stays_accepted():
    # Historical single-value shape: contents are validated, presence
    # alone is not an error on a field-bearing patch type.
    validate_boundary_definition({"type": "inlet", "value": 1.0})
    validate_boundary_definition({"type": "symmetry"})


def test_tuple_field_list_is_accepted_like_a_list():
    # validate_boundary_definition explicitly accepts a tuple field list;
    # it must not then fail the runtime-support list check.
    validate_boundary_definition(
        {
            "type": "inlet",
            "fields": ("velocity",),
            "velocity_type": "FIXED_VALUE",
            "velocity_value": (1.0, 0.0, 0.0),
        }
    )


def test_hostile_boundary_inputs_fail_closed_without_leaking():
    class EvilEq:
        def __eq__(self, other):
            raise RuntimeError("eq boom")

        __hash__ = object.__hash__

    class EvilStr(str):
        def __hash__(self):
            raise RuntimeError("hash boom")

    class LyingDict(dict):
        def get(self, key, default=None):
            raise RuntimeError("get boom")

    class LyingList(list):
        def __iter__(self):
            raise RuntimeError("iter boom")

    # A mode whose __eq__ raises must be a clean ValueError, not a raw
    # RuntimeError escaping the validation/execution error handling.
    with pytest.raises(ValueError):
        validate_boundary_definition(
            {
                "type": "wall",
                "fields": ["pressure"],
                "scalar_type": EvilEq(),
                "value": 1.0,
            }
        )
    with pytest.raises(ValueError):
        validate_boundary_definition({"type": "wall", "scalar_type": EvilEq()})
    with pytest.raises(ValueError):
        validate_boundary_definition({"type": "inlet", "velocity_type": EvilEq()})
    # Exact text only: a str subclass may carry a hostile __hash__ into
    # the spec-dict and duplicate-field lookups.
    with pytest.raises(KeyError):
        fields_for_boundary_type(EvilStr("inlet"))
    with pytest.raises(KeyError):
        fields_for_field(EvilStr("velocity"))
    with pytest.raises(ValueError):
        validate_boundary_definition({"type": EvilStr("inlet")})
    with pytest.raises(ValueError):
        validate_boundary_definition({"type": "inlet", "fields": [EvilStr("velocity")]})
    with pytest.raises(ValueError):
        validate_boundary_definition(
            {"type": "inlet"}, known_fields=(EvilStr("velocity"),)
        )
    # Container subclasses are read through their stored contents, so a
    # lying get/iter cannot hide or invent boundary data.
    validate_boundary_definition(LyingDict(type="inlet"))
    with pytest.raises(ValueError):
        validate_boundary_definition(
            LyingDict(type="symmetry", scalar_type="FIXED_VALUE", value=5.0)
        )
    validate_boundary_definition(
        {
            "type": "inlet",
            "fields": LyingList(["velocity"]),
            "velocity_type": "FIXED_VALUE",
            "velocity_value": LyingList([1.0, 0.0, 0.0]),
        }
    )
    with pytest.raises(KeyError):
        validate_boundary_definition({"type": "inlet", "fields": LyingList(["bogus"])})
    # A staged condition stored in a dict subclass is validated on its
    # stored contents.
    with pytest.raises(ValueError):
        validate_boundary_definition(
            {
                "type": "wall",
                "fields": ["pressure"],
                "field_conditions": {
                    "pressure": LyingDict(scalar_type="FIXED_VALUE", value=float("nan"))
                },
            }
        )


def test_boundary_specs_validate_their_contract():
    spec = BoundaryFieldSpec("value", ParameterType.REAL, "Pa", 0.0)
    assert BoundaryTypeSpec("outlet", (spec,)).fields == (spec,)
    for build in (
        lambda: BoundaryFieldSpec(123, ParameterType.REAL),
        lambda: BoundaryFieldSpec("", ParameterType.REAL),
        lambda: BoundaryFieldSpec("has space", ParameterType.REAL),
        lambda: BoundaryFieldSpec("value", "real"),
        lambda: BoundaryFieldSpec("value", ParameterType.REAL, unit=object()),
        lambda: BoundaryFieldSpec("value", ParameterType.REAL, default=float("nan")),
        lambda: BoundaryFieldSpec("value", ParameterType.REAL, default="hot"),
        lambda: BoundaryFieldSpec("type", ParameterType.CHOICE, default=123),
        lambda: BoundaryFieldSpec(
            "value", ParameterType.REAL, impact="RequiresRestart"
        ),
        lambda: BoundaryTypeSpec(123, (spec,)),
        lambda: BoundaryTypeSpec("outlet", "not-a-tuple"),
        lambda: BoundaryTypeSpec("outlet", (spec, spec)),
        lambda: BoundaryTypeSpec("outlet", ("not-a-spec",)),
    ):
        with pytest.raises(ValueError):
            build()
