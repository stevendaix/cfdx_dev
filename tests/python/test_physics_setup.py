import json
from pathlib import Path

from cfdx.physics_setup import (
    TURBULENCE_CATALOG,
    TURBULENCE_MODEL_GAPS,
    TURBULENCE_MODELS,
    TurbulenceSelectionContext,
    TurbulenceStatus,
    default_parameters,
    physics_spec,
    recommend_turbulence_models,
    turbulence_model,
    turbulence_model_from_case,
    turbulence_model_requirements,
    validate_turbulence_selection,
)
from cfdx.setup_model import ParameterType


def test_turbulence_catalog_exposes_all_current_model_states():
    keys = {model.key for model in TURBULENCE_CATALOG}
    assert {
        "LAMINAR",
        "KEPSILON",
        "RNG_KEPSILON",
        "REALIZABLE_KEPSILON",
        "KOMEGA",
        "SST",
        "SPALART_ALLMARAS",
        "SMAGORINSKY",
        "WALE",
        "DYNAMIC_KEQN",
        "DES",
        "DDES",
        "IDDES",
    } <= keys
    assert turbulence_model("SST").status is TurbulenceStatus.COMPONENT_READY
    assert turbulence_model("KEPSILON").status is TurbulenceStatus.COMPONENT_READY
    assert (
        turbulence_model("SPALART_ALLMARAS").status is TurbulenceStatus.COMPONENT_READY
    )
    assert {
        model.key
        for model in TURBULENCE_CATALOG
        if model.status is TurbulenceStatus.SOLVER_READY
    } == {"LAMINAR"}
    assert turbulence_model("LAMINAR").status is TurbulenceStatus.SOLVER_READY
    assert turbulence_model("DES").status is TurbulenceStatus.KERNEL_ONLY
    assert turbulence_model("DYNAMIC_KEQN").status is TurbulenceStatus.PLANNED


def test_turbulence_dropdown_contains_only_solver_ready_models():
    params = {
        parameter.name: parameter
        for parameter in default_parameters(physics_spec("turbulence"))
    }
    assert params["model"].kind is ParameterType.CHOICE
    assert params["model"].choices == TURBULENCE_MODELS
    assert params["model"].value == "LAMINAR"
    assert params["model"].choices == ("LAMINAR",)
    assert "SST" not in params["model"].choices
    assert "SMAGORINSKY" not in params["model"].choices
    assert "DES" not in params["model"].choices


def test_turbulence_recommendations_are_explicit_and_non_mutating():
    context = TurbulenceSelectionContext(
        application="external",
        dimensions=3,
        steady=True,
        wall_bounded=True,
        strong_separation=True,
        transition_expected=True,
    )
    recommendations = recommend_turbulence_models(context)
    assert recommendations[0].model == "SST"
    assert any(
        "transition" in warning.lower() for warning in recommendations[0].warnings
    )
    assert any(
        "component_ready" in warning.lower() for warning in recommendations[0].warnings
    )
    assert any("separation" in reason.lower() for reason in recommendations[0].reasons)


def test_turbulence_selection_rejects_invalid_context():
    try:
        recommend_turbulence_models(TurbulenceSelectionContext(dimensions=4))
    except ValueError:
        pass
    else:
        raise AssertionError("invalid dimensionality must be rejected")


def test_legacy_turbulence_settings_normalize_to_structured_schema():
    normalized = turbulence_model_from_case({"model": "SST"})
    assert normalized["family"] == "RANS"
    assert normalized["model"] == "SST"
    assert normalized["wall_treatment"] == "resolved"
    assert normalized["transition"] == {"model": "none"}
    assert validate_turbulence_selection({"model": "LAMINAR"})["model"] == "LAMINAR"
    try:
        validate_turbulence_selection({"model": "SST"})
    except ValueError as exc:
        assert "component_ready" in str(exc)
        assert "No fallback to laminar" in str(exc)
    else:
        raise AssertionError("component-ready SST must not be selectable in production")


def test_legacy_turbulence_settings_default_to_laminar():
    normalized = turbulence_model_from_case({})
    assert normalized["model"] == "LAMINAR"
    assert normalized["family"] == "LAMINAR"
    assert validate_turbulence_selection({})["model"] == "LAMINAR"


def test_non_solver_ready_turbulence_models_are_rejected_for_production_cases():
    # Guard precedence matters here. Every KERNEL_ONLY closure is LES or
    # HYBRID, so the default steady solver type trips the transient guard
    # first and the user is told the actionable reason. Production readiness
    # is the only remaining objection once a transient driver is selected.
    try:
        validate_turbulence_selection({"model": "DES"})
    except ValueError as exc:
        assert "transient 3-D" in str(exc)
        assert "kernel_only" not in str(exc)
    else:
        raise AssertionError(
            "kernel-only turbulence model must not be production-selectable"
        )

    try:
        validate_turbulence_selection({"model": "DES", "solver_type": "transient"})
    except ValueError as exc:
        assert "kernel_only" in str(exc)
    else:
        raise AssertionError(
            "kernel-only turbulence model must not be production-selectable"
        )


def test_all_component_ready_rans_models_fail_closed_in_production():
    rans_models = (
        "KEPSILON",
        "RNG_KEPSILON",
        "REALIZABLE_KEPSILON",
        "KOMEGA",
        "SST",
        "SPALART_ALLMARAS",
    )
    for model in rans_models:
        try:
            validate_turbulence_selection({"model": model})
        except ValueError as exc:
            assert "component_ready" in str(exc)
            assert "No fallback to laminar" in str(exc)
        else:
            raise AssertionError(
                f"{model} must fail closed until production coupling exists"
            )


def test_steady_scale_resolving_models_are_rejected_explicitly():
    for model in ("SMAGORINSKY", "WALE", "DES", "DDES", "IDDES"):
        try:
            validate_turbulence_selection({"model": model, "solver_type": "steady"})
        except ValueError as exc:
            assert "transient 3-D" in str(exc)
        else:
            raise AssertionError(f"{model} must reject steady selection")


def test_transient_hybrid_guard_is_independent_of_gui_filtering():
    try:
        validate_turbulence_selection({"model": "DDES", "solver_type": "steady"})
    except ValueError:
        pass
    else:
        raise AssertionError("manual steady DDES case must be rejected")

    # The same guard must not reject the intended transient configuration
    # merely because the model remains KERNEL_ONLY.
    try:
        validate_turbulence_selection({"model": "DDES", "solver_type": "transient"})
    except ValueError as exc:
        assert "kernel_only" in str(exc)
    else:
        raise AssertionError("DDES must still be blocked by production readiness")


def test_every_turbulence_model_has_explicit_requirements_and_gaps():
    for model in TURBULENCE_CATALOG:
        required, missing = turbulence_model_requirements(model.key)
        assert model.key in TURBULENCE_MODEL_GAPS
        assert isinstance(required, tuple)
        assert isinstance(missing, tuple)
        assert all(item.strip() for item in required)
        assert all(item.strip() for item in missing)


def test_python_selectability_matches_canonical_qualification_matrix():
    matrix_path = (
        Path(__file__).resolve().parents[2]
        / "docs"
        / "validation"
        / "TURBULENCE_QUALIFICATION_MATRIX.json"
    )
    matrix = json.loads(matrix_path.read_text(encoding="utf-8"))
    matrix_models = {model["key"]: model for model in matrix["models"]}
    catalog_models = {model.key: model for model in TURBULENCE_CATALOG}

    assert catalog_models.keys() == matrix_models.keys()
    expected_selectable = tuple(
        model["key"] for model in matrix["models"] if model["status"] == "SOLVER_READY"
    )
    assert TURBULENCE_MODELS == expected_selectable
    assert {
        key
        for key, model in catalog_models.items()
        if model.status is TurbulenceStatus.SOLVER_READY
    } == set(expected_selectable)


def test_default_turbulence_parameters_validate_and_choices_stay_on_model():
    import pytest

    params = default_parameters(physics_spec("turbulence"))
    for parameter in params:
        parameter.validate()
        if parameter.name != "model":
            assert parameter.choices == ()
    assert turbulence_model(" sst ").key == "SST"
    with pytest.raises(KeyError):
        turbulence_model_requirements(123)  # type: ignore[arg-type]
    for context in (
        TurbulenceSelectionContext(dimensions=2.0),  # type: ignore[arg-type]
        TurbulenceSelectionContext(target_y_plus=float("nan")),
        TurbulenceSelectionContext(target_y_plus="10"),  # type: ignore[arg-type]
    ):
        with pytest.raises(ValueError):
            recommend_turbulence_models(context)
    for values in (
        {"model": "LAMINAR", "corrections": [["a", 1]]},
        {"model": "LAMINAR", "corrections": 123},
        {"model": "LAMINAR", "wall_treatment": ["resolved"]},
        {"model": "LAMINAR", "transition": "none"},
    ):
        with pytest.raises(ValueError):
            validate_turbulence_selection(values)  # type: ignore[arg-type]
    assert turbulence_model_from_case({"model": " laminar "})["model"] == "LAMINAR"


def test_physics_specs_validate_on_construction():
    import pytest
    from cfdx.physics_setup import FieldSpec, PhysicsSpec, TurbulenceModelSpec

    assert FieldSpec("density", ParameterType.REAL, "kg/m^3", 1.0).name == "density"
    for build in (
        lambda: FieldSpec(123, ParameterType.REAL),  # type: ignore[arg-type]
        lambda: FieldSpec("has space", ParameterType.REAL),
        lambda: FieldSpec("density", "real"),  # type: ignore[arg-type]
        lambda: FieldSpec("density", ParameterType.REAL, unit=object()),  # type: ignore[arg-type]
        lambda: FieldSpec("density", ParameterType.REAL, default=float("nan")),
        lambda: FieldSpec("density", ParameterType.REAL, default="hot"),
        lambda: FieldSpec("model", ParameterType.CHOICE, default=123),
        lambda: PhysicsSpec(123, "Label"),  # type: ignore[arg-type]
        lambda: PhysicsSpec("key", None),  # type: ignore[arg-type]
        lambda: PhysicsSpec("key", "Label", fields="fields"),  # type: ignore[arg-type]
        lambda: PhysicsSpec(
            "key",
            "Label",
            fields=(
                FieldSpec("density", ParameterType.REAL),
                FieldSpec("density", ParameterType.REAL),
            ),
        ),
        lambda: PhysicsSpec("key", "Label", requires="incompressible"),  # type: ignore[arg-type]
        lambda: TurbulenceModelSpec(  # type: ignore[arg-type]
            1, 2, "x", "y", "z", "a", "b", "c", "d", 3
        ),
    ):
        with pytest.raises(ValueError):
            build()


def test_hostile_inputs_fail_closed_instead_of_leaking():
    import pytest
    from cfdx.physics_setup import physics_spec as _physics_spec

    class EvilStr(str):
        def strip(self, *args):  # type: ignore[override]
            raise RuntimeError("strip boom")

        def __hash__(self):  # type: ignore[override]
            raise RuntimeError("hash boom")

        def __eq__(self, other):  # type: ignore[override]
            raise RuntimeError("eq boom")

    class LyingDict(dict):
        def get(self, key, default=None):  # type: ignore[override]
            return "DES" if key == "model" else default

    class EvilBool:
        def __bool__(self):
            raise RuntimeError("bool boom")

    class EvilStrObj:
        def __str__(self):
            raise RuntimeError("str boom")

    # A lying dict subclass is read on its stored contents, not invented ones.
    assert turbulence_model_from_case(LyingDict(model="LAMINAR"))["model"] == "LAMINAR"
    with pytest.raises(KeyError):
        turbulence_model(EvilStr("SST"))  # type: ignore[arg-type]
    with pytest.raises(KeyError):
        _physics_spec(EvilStr("turbulence"))  # type: ignore[arg-type]
    with pytest.raises(KeyError):
        turbulence_model("x" * 100_000)
    with pytest.raises(ValueError):
        validate_turbulence_selection(
            {"model": "LAMINAR", "wall_treatment": EvilStr("resolved")}  # type: ignore[dict-item]
        )
    with pytest.raises(ValueError):
        validate_turbulence_selection(
            {"model": "LAMINAR", "solver_type": EvilStrObj()}  # type: ignore[dict-item]
        )
    with pytest.raises(ValueError):
        validate_turbulence_selection({"model": "LAMINAR", "solver_type": 123})  # type: ignore[dict-item]
    with pytest.raises(ValueError):
        recommend_turbulence_models(
            TurbulenceSelectionContext(strong_separation=EvilBool())  # type: ignore[arg-type]
        )
    with pytest.raises(ValueError):
        recommend_turbulence_models(None)  # type: ignore[arg-type]
    with pytest.raises(ValueError):
        recommend_turbulence_models(
            TurbulenceSelectionContext(application=EvilStr("external"))  # type: ignore[arg-type]
        )
