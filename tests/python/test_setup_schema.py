from cfdx.case import Case
from cfdx.setup_model import ChangeImpact, ParameterType
from cfdx.setup_schema import build_setup_schema, setup_fields_for_selection


def test_setup_schema_exposes_representative_domains_from_one_contract() -> None:
    case = Case()
    case.enable("incompressible")
    case.enable("energy")
    case.set_numerics(cfl=0.8)
    case.set_boundary("inlet", type="inlet")
    schema = build_setup_schema(case)
    assert [domain.key for domain in schema.domains] == [
        "physics",
        "boundaries",
        "numerics",
        "solver",
    ]
    assert schema.field("numerics.cfl").kind is ParameterType.REAL
    assert schema.field("numerics.cfl").value(case) == 0.8
    assert schema.field("execution.solver").impact is ChangeImpact.REQUIRES_RESTART
    assert schema.domain("physics").fields


def test_setup_schema_reuses_existing_boundary_and_physics_capabilities() -> None:
    case = Case()
    case.enable("incompressible")
    case.set_boundary("inlet", type="inlet")
    schema = build_setup_schema(case)
    physics_keys = {field.key for field in schema.domain("physics").fields}
    boundary_keys = {field.key for field in schema.domain("boundaries").fields}
    assert "physics.incompressible.density" in physics_keys
    assert "boundaries.inlet.value_x" in boundary_keys
    assert "boundaries.inlet.value_y" in boundary_keys


def test_setup_fields_for_selection_is_headless_and_value_based() -> None:
    case = Case()
    case.set_numerics(cfl=1.2)
    fields = setup_fields_for_selection(case, "numerics")
    assert [field.key for field in fields] == ["numerics.cfl"]
    assert fields[0].value(case) == 1.2


def test_setup_schema_physics_defaults_are_per_field():
    case = Case()
    case.physics = {"turbulence": {"enabled": True}}
    schema = build_setup_schema(case)
    values = {field.key: field.value(case) for field in schema.domain("physics").fields}
    assert values["physics.turbulence.model"] == "LAMINAR"
    assert values["physics.turbulence.density"] == 1.0
    assert values["physics.turbulence.omega_min"] == 1e-12
    model = schema.field("physics.turbulence.model")
    assert model.choices == ("LAMINAR",)


def test_setup_schema_rejects_malformed_case_sections():
    import pytest

    # A non-bool enabled flag is rejected, not read through truthiness.
    case = Case()
    case.physics = {"incompressible": {"enabled": "false"}}
    with pytest.raises(ValueError, match="enabled must be bool"):
        build_setup_schema(case)
    # A non-text boundary name is rejected.
    case = Case()
    case.boundaries = {17: {"type": "inlet"}}
    with pytest.raises(ValueError, match="boundary name"):
        build_setup_schema(case)
    # A non-mapping section is rejected.
    case = Case()
    case.numerics = "bad"
    with pytest.raises(ValueError, match="numerics must be a mapping"):
        build_setup_schema(case)


def test_setup_schema_skips_unaddressable_boundaries():
    case = Case()
    case.boundaries = {
        "a.b": {"type": "inlet"},
        "inlet": {"type": "unknown_type"},
        "wall": {"type": "wall", "value_x": 1.0},
    }
    schema = build_setup_schema(case)
    boundary_keys = {field.key for field in schema.domain("boundaries").fields}
    assert boundary_keys == {
        "boundaries.wall.value_x",
        "boundaries.wall.value_y",
        "boundaries.wall.value_z",
    }
    assert schema.field("numerics.cfl").value(case) == 1.0
    wall = schema.field("boundaries.wall.value_x")
    case.boundaries = {}
    assert wall.value(case) is None


def test_setup_schema_reads_canonical_velocity_components() -> None:
    # value_x/value_y/value_z are virtual component names: the canonical
    # producer stores velocity_value, and the schema must read it instead
    # of reporting the components as unset.
    case = Case()
    case.set_boundary(
        "inlet",
        type="inlet",
        fields=["velocity"],
        velocity_type="FIXED_VALUE",
        velocity_value=[10.0, -2.0, 0.5],
    )
    schema = build_setup_schema(case)
    assert schema.field("boundaries.inlet.value_x").value(case) == 10.0
    assert schema.field("boundaries.inlet.value_y").value(case) == -2.0
    assert schema.field("boundaries.inlet.value_z").value(case) == 0.5
    # A single declared scalar field exposes value/gradient, not velocity
    # components.
    case.set_boundary(
        "outlet",
        type="outlet",
        fields=["pressure"],
        scalar_type="FIXED_VALUE",
        value=101325.0,
        gradient=0.0,
    )
    schema = build_setup_schema(case)
    assert schema.field("boundaries.outlet.value").value(case) == 101325.0
    assert "boundaries.outlet.value_x" not in {
        field.key for field in schema.domain("boundaries").fields
    }


def test_setup_schema_rejects_malformed_metadata():
    import pytest
    from cfdx.setup_schema import SetupDomain, SetupField, SetupSchema

    with pytest.raises(ValueError):
        SetupField(17, "Label", ParameterType.REAL, lambda c: 1.0)
    with pytest.raises(ValueError):
        SetupField("k", "Label", ParameterType.REAL, 42)
    with pytest.raises(ValueError):
        SetupField("k", "Label", "real", lambda c: 1.0)
    with pytest.raises(ValueError):
        SetupField("k", "Label", ParameterType.REAL, lambda c: 1.0, editable="false")
    field = SetupField("k", "Label", ParameterType.REAL, lambda c: 1.0)
    with pytest.raises(ValueError):
        SetupDomain("d", "Domain", (field, field))
    with pytest.raises(ValueError):
        SetupSchema((SetupDomain("d", "A", ()), SetupDomain("d", "B", ())))
    with pytest.raises(ValueError):
        build_setup_schema(None)
    with pytest.raises(TypeError):
        setup_fields_for_selection(Case(), 17)


def test_setup_schema_long_boundary_name_is_unaddressable_not_broken():
    # A boundary name too long for the field-key contract (Parameter names
    # cap at 256 chars) must be skipped like dotted names, not exposed as
    # fields whose value() always raises, nor abort the whole schema.
    import pytest
    from cfdx.setup_schema import SetupField

    for length in (240, 300, 1024):
        case = Case()
        case.boundaries = {
            "a" * length: {"type": "wall", "velocity_value": [1.0, 2.0, 3.0]},
            "inlet": {"type": "inlet", "velocity_value": [4.0, 0.0, 0.0]},
        }
        schema = build_setup_schema(case)
        boundary_keys = {field.key for field in schema.domain("boundaries").fields}
        assert boundary_keys == {
            "boundaries.inlet.value_x",
            "boundaries.inlet.value_y",
            "boundaries.inlet.value_z",
        }
        assert schema.field("boundaries.inlet.value_x").value(case) == 4.0
    # The longest addressable name still works end to end.
    case = Case()
    name = "a" * 236
    case.boundaries = {name: {"type": "wall", "velocity_value": [1.0, 2.0, 3.0]}}
    schema = build_setup_schema(case)
    assert schema.field(f"boundaries.{name}.value_x").value(case) == 1.0
    # A directly built field key beyond the Parameter name limit is
    # rejected at construction instead of failing on every value() call.
    with pytest.raises(ValueError, match="setup field key"):
        SetupField("k" * 257, "Label", ParameterType.REAL, lambda c: 1.0)


def test_setup_schema_solver_reader_fails_closed_on_non_text():
    import pytest

    case = Case()
    assert build_setup_schema(case).field("execution.solver").value(case) == ""
    case.execution.solver = "/opt/cfdx/solver"
    assert (
        build_setup_schema(case).field("execution.solver").value(case)
        == "/opt/cfdx/solver"
    )
    # Falsy non-text must not masquerade as "no solver configured".
    for bad in (False, 0, [], {}):
        case.execution.solver = bad
        with pytest.raises(ValueError, match="expected string"):
            build_setup_schema(case).field("execution.solver").value(case)
