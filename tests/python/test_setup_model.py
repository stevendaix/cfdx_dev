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
