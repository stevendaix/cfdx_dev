import pytest
from cfdx.initialization import (
    InitializationMode,
    InitializationSpec,
    supported_initialization_modes,
)


def test_supported_initialization_modes_are_explicit():
    assert supported_initialization_modes() == (
        InitializationMode.UNIFORM,
        InitializationMode.FIELD,
    )


def test_uniform_initialization_requires_field_and_value():
    InitializationSpec(InitializationMode.UNIFORM, "U", 0.0).validate()
    with pytest.raises(ValueError):
        InitializationSpec(InitializationMode.UNIFORM, "U").validate()


def test_field_initialization_requires_source():
    InitializationSpec(InitializationMode.FIELD, "restart/U").validate()
    with pytest.raises(ValueError):
        InitializationSpec(InitializationMode.FIELD).validate()


def test_initialization_requires_restart():
    from cfdx.setup_model import ChangeImpact

    assert (
        InitializationSpec(InitializationMode.UNIFORM, "U", 1.0).change_impact
        is ChangeImpact.REQUIRES_RESTART
    )


def test_uniform_initialization_rejects_nonfinite_value():
    for bad in (float("nan"), float("inf"), True, "1"):
        with pytest.raises(ValueError):
            InitializationSpec(InitializationMode.UNIFORM, "p", bad).validate()  # type: ignore[arg-type]


def test_initialization_rejects_malformed_mode_field_and_value():
    for spec in (
        InitializationSpec("uniform", None, None),  # type: ignore[arg-type]
        InitializationSpec(InitializationMode.UNIFORM, 123, 1.0),  # type: ignore[arg-type]
        InitializationSpec(InitializationMode.FIELD, 123),  # type: ignore[arg-type]
        InitializationSpec(InitializationMode.UNIFORM, "p", 10**400),  # type: ignore[arg-type]
    ):
        with pytest.raises(ValueError):
            spec.validate()


def test_initialization_rejects_padded_or_control_field() -> None:
    for spec in (
        InitializationSpec(InitializationMode.UNIFORM, " U ", 0.0),
        InitializationSpec(InitializationMode.FIELD, " restart/U "),
        InitializationSpec(InitializationMode.FIELD, "restart/U\n"),
    ):
        with pytest.raises(ValueError):
            spec.validate()


def test_field_initialization_rejects_ignored_value() -> None:
    for bad in (5.0, float("nan"), "x"):
        with pytest.raises(ValueError, match="does not take a value"):
            InitializationSpec(  # type: ignore[arg-type]
                InitializationMode.FIELD, "restart/U", bad
            ).validate()
