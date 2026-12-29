from cfdx.setup_model import ChangeImpact, Parameter, ParameterType, typed_parameter


def test_parameter_carries_change_impact():
    p = typed_parameter("mesh", 2, impact=ChangeImpact.REQUIRES_REBUILD)
    assert p.impact is ChangeImpact.REQUIRES_REBUILD


def test_parameter_rejects_nonfinite_real():
    import math

    import pytest

    with pytest.raises(ValueError):
        Parameter("x", math.inf, ParameterType.REAL).validate()


from cfdx.setup_model import SetupDiagnostic


def test_setup_diagnostic_supports_shared_application_contract():
    diagnostic = SetupDiagnostic(
        "warning",
        "CFL_HIGH",
        "CFL is high",
        "numerics.cfl",
        domain="execution",
        source="solver",
        affected_object="case-1",
        remediation="Reduce CFL before starting the run.",
    )
    assert diagnostic.domain == "execution"
    assert diagnostic.source == "solver"
    assert diagnostic.affected_object == "case-1"
    assert diagnostic.remediation is not None


def test_setup_diagnostic_rejects_invalid_severity():
    import pytest

    with pytest.raises(ValueError, match="severity"):
        SetupDiagnostic("fatal", "X", "bad")


def test_setup_diagnostic_serializes_shared_fields():
    diagnostic = SetupDiagnostic(
        "error", "X", "bad", "case.x", domain="results", source="solver"
    )
    assert diagnostic.to_dict()["domain"] == "results"
    assert diagnostic.to_dict()["source"] == "solver"


def test_parameter_rejects_malformed_metadata_and_values():
    import pytest
    from cfdx.setup_model import MeshSelection

    with pytest.raises(ValueError):
        Parameter(17, 1.0, ParameterType.REAL)
    with pytest.raises(ValueError):
        Parameter("x", "hi", "real")
    with pytest.raises(ValueError):
        Parameter("x", 10**400, ParameterType.REAL).validate()
    with pytest.raises(ValueError):
        Parameter("x", 10**400, ParameterType.INTEGER).validate()
    with pytest.raises(ValueError):
        Parameter("x", "a", ParameterType.CHOICE, choices="abc")
    with pytest.raises(ValueError):
        Parameter("x", 1, ParameterType.INTEGER, validator=42)
    with pytest.raises(ValueError):
        Parameter("x", 1, ParameterType.INTEGER, validator=lambda v: 42).validate()
    with pytest.raises(ValueError):
        Parameter("x", "\ud800", ParameterType.STRING).validate()
    # Choices are an immutable tuple contract; a list is rejected.
    parameter = typed_parameter("model", "a", choices=("a", "b"))
    assert parameter.choices == ("a", "b")
    with pytest.raises(ValueError):
        typed_parameter("model", "a", choices=["a", "b"])
    with pytest.raises(ValueError):
        MeshSelection(["body"], 0)
    with pytest.raises(ValueError):
        MeshSelection("body", True)
    with pytest.raises(ValueError):
        MeshSelection("body", 1.5)
    with pytest.raises(ValueError):
        MeshSelection("body", 2**64)
    with pytest.raises(ValueError):
        MeshSelection("body", 0, stable_id=17)


def test_setup_diagnostic_rejects_non_json_safe_fields():
    import pytest

    with pytest.raises(ValueError):
        SetupDiagnostic(["error"], "X", "bad")
    with pytest.raises(ValueError):
        SetupDiagnostic("error", 17, "bad")
    with pytest.raises(ValueError):
        SetupDiagnostic("error", "X", "\ud800")
    with pytest.raises(ValueError):
        SetupDiagnostic("error", "X", "bad", path=17)
    with pytest.raises(ValueError):
        SetupDiagnostic("error", "X", "bad", affected_object=17)


def test_hostile_subclass_inputs_are_normalized_or_rejected():
    import pytest
    from cfdx.setup_model import MeshSelection

    class HostileStr(str):
        def strip(self, *args, **kwargs):
            raise RuntimeError("strip")

        def __eq__(self, other):
            raise RuntimeError("eq")

        def __hash__(self):
            raise RuntimeError("hash")

        def __iter__(self):
            raise RuntimeError("iter")

    class HostileFloat(float):
        def __float__(self):
            raise RuntimeError("float")

    class HostileInt(int):
        def __abs__(self):
            raise RuntimeError("abs")

    class HostileTuple(tuple):
        def __iter__(self):
            raise RuntimeError("iter")

        def __len__(self):
            raise RuntimeError("len")

    parameter = Parameter(
        HostileStr("x"),
        HostileFloat(1.5),
        ParameterType.REAL,
        unit=HostileStr("m"),
        choices=HostileTuple((HostileFloat(1.5),)),
    )
    parameter.validate()
    assert type(parameter.name) is str
    assert type(parameter.value) is float
    assert type(parameter.unit) is str
    assert type(parameter.choices) is tuple
    assert type(parameter.choices[0]) is float

    integer = typed_parameter("n", HostileInt(3))
    assert type(integer.value) is int and integer.value == 3
    text = typed_parameter("model", HostileStr("a"), choices=(HostileStr("a"),))
    assert type(text.value) is str and type(text.choices[0]) is str

    selection = MeshSelection(HostileStr("body"), 0, name=HostileStr("wall"))
    assert type(selection.kind) is str and type(selection.name) is str

    diagnostic = SetupDiagnostic(
        HostileStr("error"), HostileStr("X"), HostileStr("bad")
    )
    assert type(diagnostic.severity) is str
    assert type(diagnostic.to_dict()["message"]) is str

    with pytest.raises(ValueError, match="validator returned"):
        Parameter(
            "x",
            1,
            ParameterType.INTEGER,
            validator=lambda value: HostileStr("bad\u2028message"),
        ).validate()
    with pytest.raises(ValueError):
        SetupDiagnostic("error", "X", "bad\u2028message")
