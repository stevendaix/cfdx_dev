import pytest
from cfdx.boundary_setup import fields_for_field, validate_boundary_definition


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


def test_legacy_value_without_field_list_stays_accepted():
    # Historical single-value shape: contents are validated, presence
    # alone is not an error on a field-bearing patch type.
    validate_boundary_definition({"type": "inlet", "value": 1.0})
    validate_boundary_definition({"type": "symmetry"})
