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
