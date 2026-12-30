"""Modern Fluent-style boundary workflow; no solver capability is invented."""

import pytest
from cfdx.boundary_editor import (
    BOUNDARY_PRESETS,
    apply_boundary_condition,
    boundary_runtime_support,
    condition_for_field,
)
from cfdx.boundary_setup import validate_boundary_definition
from cfdx.case import Case
from cfdx.validation import validate_case


def test_single_field_remains_legacy_wire_shape():
    result = apply_boundary_condition(
        {},
        patch_type="inlet",
        field="pressure",
        mode="FIXED_VALUE",
        value=101325.0,
    )
    assert result == {
        "type": "inlet",
        "fields": ["pressure"],
        "scalar_type": "FIXED_VALUE",
        "value": 101325.0,
        "gradient": 0.0,
    }
    validate_boundary_definition(result)
    assert boundary_runtime_support(result)[0]


def test_switching_fields_stages_without_losing_the_old_scalar_condition():
    previous = apply_boundary_condition(
        {"type": "inlet", "vendor_extension": {"key": 7}},
        patch_type="inlet",
        field="pressure",
        mode="FIXED_VALUE",
        value=101325.0,
    )
    original = dict(previous)
    new = apply_boundary_condition(
        previous,
        patch_type="inlet",
        field="velocity",
        mode="FIXED_VALUE",
        velocity=(4.0, -1.0, 0.0),
    )
    assert previous == original
    assert new["vendor_extension"] == {"key": 7}
    assert new["fields"] == ["pressure", "velocity"]
    assert condition_for_field(new, "pressure")["value"] == 101325.0
    assert condition_for_field(new, "velocity")["velocity_value"] == [4.0, -1.0, 0.0]
    assert "value" not in new and "velocity_value" not in new
    assert not boundary_runtime_support(new)[0]
    case = Case(name="test")
    case.set_boundary("inlet", **new)
    errors = validate_case(case).errors
    assert any(
        d.code == "BOUNDARY_SCHEMA" and "multi-field" in d.message for d in errors
    )


def test_set_boundary_mapping_form_preserves_unpackable_metadata():
    # A definition carrying "name" metadata or a non-text key cannot be
    # committed as set_boundary(name, **definition); the positional
    # mapping form stores it losslessly, kwargs still override, and the
    # stored dict is a copy. The plain kwargs form is unchanged.
    case = Case(name="test")
    definition = {"type": "inlet", "name": "vendor-name", 7: "meta", "value": 1.0}
    assert case.set_boundary("inlet", definition, value=2.0) is case
    assert case.boundaries["inlet"] == {
        "type": "inlet",
        "name": "vendor-name",
        7: "meta",
        "value": 2.0,
    }
    definition["value"] = 99.0
    assert case.boundaries["inlet"]["value"] == 2.0
    case.set_boundary("outlet", type="outlet", value=0.0)
    assert case.boundaries["outlet"] == {"type": "outlet", "value": 0.0}
    with pytest.raises(TypeError, match="at most one"):
        case.set_boundary("inlet", {}, {})
    with pytest.raises(TypeError, match="must be a mapping"):
        case.set_boundary("inlet", [("type", "inlet")])  # type: ignore[arg-type]
    assert case.boundaries["inlet"]["value"] == 2.0


def test_editing_staged_field_updates_only_that_field():
    old = apply_boundary_condition(
        {}, patch_type="outlet", field="pressure", mode="FIXED_VALUE", value=0.0
    )
    staged = apply_boundary_condition(
        old,
        patch_type="outlet",
        field="temperature",
        mode="FIXED_VALUE",
        value=300.0,
    )
    updated = apply_boundary_condition(
        staged,
        patch_type="outlet",
        field="temperature",
        mode="FIXED_VALUE",
        value=310.0,
    )
    assert condition_for_field(updated, "pressure")["value"] == 0.0
    assert condition_for_field(updated, "temperature")["value"] == 310.0
    assert condition_for_field(staged, "temperature")["value"] == 300.0


def test_type_change_requires_acknowledgement_and_clears_stale_conditions():
    original = apply_boundary_condition(
        {"vendor_extension": {"keep": True}},
        patch_type="wall",
        field="velocity",
        mode="FIXED_VALUE",
        velocity=(0, 0, 0),
    )
    with pytest.raises(ValueError, match="explicit confirmation"):
        apply_boundary_condition(original, patch_type="symmetry")
    updated = apply_boundary_condition(
        original, patch_type="symmetry", allow_type_change=True
    )
    assert updated == {"type": "symmetry", "vendor_extension": {"keep": True}}
    validate_boundary_definition(updated)


@pytest.mark.parametrize(
    "bad", [float("nan"), float("inf"), -float("inf"), True, "4.0"]
)
def test_invalid_values_rejected_without_mutating_previous(bad):
    previous = {
        "type": "inlet",
        "fields": ["pressure"],
        "scalar_type": "FIXED_VALUE",
        "value": 1.0,
        "gradient": 0.0,
    }
    with pytest.raises(ValueError, match="finite"):
        apply_boundary_condition(
            previous,
            patch_type="inlet",
            field="pressure",
            mode="FIXED_VALUE",
            value=bad,
        )
    assert previous["value"] == 1.0


def test_invalid_velocity_shape_and_mode_rejected():
    with pytest.raises(ValueError, match="XYZ"):
        apply_boundary_condition(
            {},
            patch_type="inlet",
            field="velocity",
            mode="FIXED_VALUE",
            velocity=[1, 2],
        )
    with pytest.raises(ValueError, match="unsupported"):
        apply_boundary_condition({}, patch_type="inlet", field="velocity", mode="ROBIN")


def test_presets_never_claim_solver_commit():
    names = {p.name for p in BOUNDARY_PRESETS}
    assert {"Velocity inlet", "Pressure outlet", "No-slip wall", "Symmetry"} <= names
    assert all(p.patch_type and p.explanation for p in BOUNDARY_PRESETS)


def test_malformed_existing_boundary_is_not_silently_dropped():
    with pytest.raises(ValueError):
        apply_boundary_condition(
            None,
            patch_type="inlet",
            field="pressure",
            mode="FIXED_VALUE",
            value=10**400,
        )
    with pytest.raises(ValueError):
        condition_for_field({}, ["pressure"])  # type: ignore[arg-type]
    with pytest.raises(ValueError):
        apply_boundary_condition(None, patch_type=["inlet"])  # type: ignore[arg-type]
    # A stored legacy condition without a field list must not be erased.
    with pytest.raises(ValueError):
        apply_boundary_condition(
            {"type": "wall", "scalar_type": "FIXED_VALUE", "value": 9, "gradient": 0},
            patch_type="wall",
            field="velocity",
            mode="FIXED_VALUE",
        )
    # Staged junk for an undeclared field must not vanish on edit.
    with pytest.raises(ValueError):
        apply_boundary_condition(
            {
                "type": "wall",
                "fields": ["velocity", "pressure"],
                "field_conditions": {
                    "velocity": {
                        "velocity_type": "FIXED_VALUE",
                        "velocity_value": [0, 0, 0],
                    },
                    "pressure": {
                        "scalar_type": "FIXED_VALUE",
                        "value": 1,
                        "gradient": 0,
                    },
                    "k": "junk",
                },
            },
            patch_type="wall",
            field="pressure",
            mode="FIXED_VALUE",
            value=2,
        )
    assert not boundary_runtime_support({"fields": ["pressure", "pressure"]})[0]
    assert not boundary_runtime_support({"fields": [123]})[0]
    assert not boundary_runtime_support({"fields": ["bogus"]})[0]


def test_runtime_support_fails_closed_on_kind_and_geometric_conditions():
    assert not boundary_runtime_support({"type": "bogus", "fields": ["pressure"]})[0]
    assert not boundary_runtime_support({"fields": ["pressure"]})[0]
    assert not boundary_runtime_support(
        {"type": "symmetry", "fields": ["pressure"], "scalar_type": "FIXED_VALUE"}
    )[0]
    assert not boundary_runtime_support(
        {"type": "symmetry", "scalar_type": "FIXED_VALUE", "value": 5.0}
    )[0]
    assert boundary_runtime_support({"type": "symmetry"})[0]
    assert boundary_runtime_support(
        {
            "type": "wall",
            "fields": ["velocity"],
            "velocity_type": "FIXED_VALUE",
            "velocity_value": [0.0, 0.0, 0.0],
        }
    )[0]


def test_condition_for_field_declaration_is_authoritative():
    # A staged condition for an undeclared field is not a configured
    # condition, even though validate/runtime still reject the orphan.
    orphan = {
        "type": "wall",
        "fields": ["velocity"],
        "velocity_type": "FIXED_VALUE",
        "velocity_value": [0.0, 0.0, 0.0],
        "field_conditions": {
            "pressure": {"scalar_type": "FIXED_VALUE", "value": 999.0, "gradient": 0.0}
        },
    }
    assert condition_for_field(orphan, "pressure") == {}
    with pytest.raises(ValueError):
        validate_boundary_definition(orphan)
    # A malformed staged entry/container must not resurrect legacy keys.
    for staged in ({"pressure": "junk"}, "junk"):
        malformed = {
            "type": "inlet",
            "fields": ["pressure"],
            "scalar_type": "FIXED_VALUE",
            "value": 5.0,
            "gradient": 0.0,
            "field_conditions": staged,
        }
        assert condition_for_field(malformed, "pressure") == {}
    # Legacy velocity without a field list is unambiguous; a legacy
    # scalar without one cannot be attributed to a specific field.
    legacy_velocity = {
        "type": "inlet",
        "velocity_type": "FIXED_VALUE",
        "velocity_value": [10.0, 0.0, 0.0],
    }
    assert condition_for_field(legacy_velocity, "velocity")["velocity_value"] == [
        10.0,
        0.0,
        0.0,
    ]
    legacy_scalar = {
        "type": "inlet",
        "scalar_type": "FIXED_VALUE",
        "value": 101325.0,
        "gradient": 0.0,
    }
    assert condition_for_field(legacy_scalar, "pressure") == {}
    assert condition_for_field(legacy_scalar, "temperature") == {}
    # Mutating a returned vector must not rewrite the stored boundary.
    staged = apply_boundary_condition(
        apply_boundary_condition(
            {}, patch_type="inlet", field="pressure", mode="FIXED_VALUE", value=1.0
        ),
        patch_type="inlet",
        field="velocity",
        mode="FIXED_VALUE",
        velocity=(1.0, 0.0, 0.0),
    )
    condition_for_field(staged, "velocity")["velocity_value"][0] = 99.0
    assert condition_for_field(staged, "velocity")["velocity_value"] == [1.0, 0.0, 0.0]


def test_hostile_containers_and_aliasing_do_not_corrupt_boundary():
    import math

    class LyingList(list):
        def __len__(self):
            return 3

        def __iter__(self):
            yield 1.0
            yield 2.0

    class BadFloat(float):
        def __float__(self):
            raise RuntimeError("boom")

    class BadStr(str):
        def __hash__(self):
            raise RuntimeError("hash")

    class BadMap(dict):
        def get(self, *args):
            raise RuntimeError("get")

    # Stored contents count, not lying hooks: a real 4-vector is rejected
    # instead of silently producing a 2-component velocity_value.
    with pytest.raises(ValueError, match="XYZ"):
        apply_boundary_condition(
            {},
            patch_type="inlet",
            field="velocity",
            mode="FIXED_VALUE",
            velocity=LyingList([1, 2, 3, 4]),
        )
    with pytest.raises(ValueError):
        apply_boundary_condition(
            {}, patch_type=BadStr("inlet"), field="pressure", mode="FIXED_VALUE"
        )
    result = apply_boundary_condition(
        {},
        patch_type="inlet",
        field="pressure",
        mode="FIXED_VALUE",
        value=BadFloat(2.5),
    )
    assert result["value"] == 2.5
    assert (
        condition_for_field(
            BadMap(
                fields=["pressure"], scalar_type="FIXED_VALUE", value=1.0, gradient=0.0
            ),
            "pressure",
        )["value"]
        == 1.0
    )
    # Editing must not alias nested metadata or staged conditions.
    previous = {
        "type": "inlet",
        "fields": ["pressure", "velocity"],
        "field_conditions": {
            "pressure": {"scalar_type": "FIXED_VALUE", "value": 1.0, "gradient": 0.0},
            "velocity": {"velocity_type": "FIXED_VALUE", "velocity_value": [1, 2, 3]},
        },
        "vendor": {"x": [1]},
    }
    new = apply_boundary_condition(
        previous, patch_type="inlet", field="pressure", mode="FIXED_VALUE", value=2.0
    )
    new["vendor"]["x"].append(99)
    new["field_conditions"]["velocity"]["velocity_value"].append(99)
    assert previous["vendor"] == {"x": [1]}
    assert previous["field_conditions"]["velocity"]["velocity_value"] == [1, 2, 3]
    # Unknown/invalid staged fields are not preserved into a new boundary.
    with pytest.raises(ValueError):
        apply_boundary_condition(
            {
                "type": "inlet",
                "fields": ["pressure", "bogus"],
                "field_conditions": {
                    "pressure": {"scalar_type": "NOPE", "value": math.nan},
                    "bogus": {"x": 1},
                },
            },
            patch_type="inlet",
            field="temperature",
            mode="FIXED_VALUE",
            value=300.0,
        )
    assert boundary_runtime_support(
        BadMap(
            type="wall",
            fields=["velocity"],
            velocity_type="FIXED_VALUE",
            velocity_value=[0.0, 0.0, 0.0],
        )
    )[0]
