"""Strict IR schema contract: malformed setups fail closed, never silently."""

import sys
from pathlib import Path

import pytest
from pydantic import ValidationError

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src" / "cfdx" / "python"))

from cfdx.io.numerical_selection import validate_numerical_selection
from cfdx.io.schema import (
    BoundarySpec,
    CaseSetup,
    MaterialSpec,
    MeshMetadata,
    NumericalScheme,
    NumericalSelectionConfig,
)


def test_unknown_fields_are_not_silently_dropped():
    with pytest.raises(ValidationError):
        CaseSetup.model_validate({"time_steps": 5})
    with pytest.raises(ValidationError):
        CaseSetup.model_validate({"numerics": {"max_iteration": 9}})


def test_only_current_schema_version_is_accepted():
    assert CaseSetup(schema_version=1).schema_version == 1
    for bad in (0, 2, -1, True, 1.0, "1"):
        with pytest.raises(ValidationError):
            CaseSetup(schema_version=bad)


def test_numeric_lookalikes_are_rejected():
    for bad in (True, "1.2", float("inf")):
        with pytest.raises(ValidationError):
            MaterialSpec(density=bad)
    for bad in (True, "10", 1.9):
        with pytest.raises(ValidationError):
            NumericalScheme(max_iterations=bad)
    with pytest.raises(ValidationError):
        CaseSetup(transient="yes")


def test_negative_physical_quantities_are_rejected():
    with pytest.raises(ValidationError):
        MaterialSpec(density=-1.0)
    with pytest.raises(ValidationError):
        BoundarySpec(velocity_magnitude=-3.0)
    with pytest.raises(ValidationError):
        CaseSetup(time_step=-1.0)
    with pytest.raises(ValidationError):
        NumericalScheme(under_relaxation_momentum=0.0)
    # Signed gauge pressure and zero-as-unspecified stay legal.
    assert BoundarySpec(pressure=-10.0).pressure == -10.0
    assert MaterialSpec(density=0.0).density == 0.0


def test_adapter_mutation_is_validated():
    setup = CaseSetup()
    setup.time_step = 0.5
    with pytest.raises(ValidationError):
        setup.time_step = float("inf")
    with pytest.raises(ValidationError):
        setup.numerics.max_iterations = -5


def test_duplicate_names_do_not_shadow():
    with pytest.raises(ValidationError):
        CaseSetup(
            boundary_conditions=[
                {"patch_name": "inlet"},
                {"patch_name": "inlet"},
            ]
        )
    with pytest.raises(ValidationError):
        CaseSetup(materials=[{"name": "air"}, {"name": "air"}])
    with pytest.raises(ValidationError):
        BoundarySpec(
            sst_scalar_conditions=[
                {"field": "k", "type": "fixed_value", "value": 1.0},
                {"field": "k", "type": "zero_gradient"},
            ]
        )
    with pytest.raises(ValidationError):
        BoundarySpec(
            sst_scalar_conditions=[
                {"field": "banana", "type": "fixed_value", "value": 1.0}
            ]
        )


def test_selection_config_must_be_coherent():
    with pytest.raises(ValidationError):
        NumericalSelectionConfig(
            entries=[
                {"family": "gradient", "configuration_key": "a"},
                {"family": "gradient", "configuration_key": "b"},
            ]
        )
    with pytest.raises(ValidationError):
        NumericalSelectionConfig(required_families=["gradient"])


def test_text_must_be_utf8_encodable():
    with pytest.raises(ValidationError):
        CaseSetup(physics_model="x\udcff")
    with pytest.raises(ValidationError):
        CaseSetup(source_metadata={"k\udcff": "v"})


def test_gravity_and_residual_target_are_parsed():
    assert CaseSetup(gravity_vector="0 0 -9.81").gravity_vector
    assert CaseSetup(gravity_vector="0 0 0").gravity_vector
    with pytest.raises(ValidationError):
        CaseSetup(gravity_vector="banana")
    with pytest.raises(ValidationError):
        NumericalScheme(residual_target="-1")


def test_mesh_counts_cannot_contradict_declared_total():
    with pytest.raises(ValidationError):
        MeshMetadata(n_faces=10, n_boundary_faces=99)
    # Unreported split counts (zero) stay legal.
    assert MeshMetadata(n_faces=10).n_faces == 10


def test_missing_canonical_settings_are_blocking_gaps():
    scheme = NumericalScheme(
        gradient_operator="",
        momentum_scheme="",
        momentum_interpolation="",
        coupled_solver="",
    )
    assert validate_numerical_selection(scheme) == [
        "missing numerical setting for gradient",
        "missing numerical setting for convection",
        "missing numerical setting for interpolation",
        "missing numerical setting for pressure_velocity",
    ]


def test_recorded_unmapped_convection_is_not_double_reported():
    scheme = NumericalScheme(
        momentum_scheme="",
        unmapped_settings=["convection: 'JST'", "", "convection: 'JST'"],
    )
    assert validate_numerical_selection(scheme) == [
        "unmapped numerical setting for convection: 'JST'"
    ]


def test_hostile_numeric_hooks_and_unbounded_text_fail_closed():
    class HostileFloat(float):
        def __float__(self):
            raise RuntimeError("boom")

    class HostileIndex:
        def __index__(self):
            raise RuntimeError("boom")

    with pytest.raises(ValidationError):
        MaterialSpec(density=HostileFloat(1.2))
    with pytest.raises(ValidationError):
        NumericalScheme(max_iterations=HostileIndex())
    # Native int/size_t fields cannot hold these; the JSON cast would
    # overflow instead of failing at construction.
    with pytest.raises(ValidationError):
        NumericalScheme(max_iterations=2**31)
    with pytest.raises(ValidationError):
        MeshMetadata(n_cells=2**63)
    # Identifier text: no format/control characters, bounded length.
    with pytest.raises(ValidationError):
        BoundarySpec(patch_name="in\u202elet\nx")
    with pytest.raises(ValidationError):
        CaseSetup(physics_model="x" * 5000)
    with pytest.raises(ValidationError):
        CaseSetup(initial_condition={"scalar_fields": {"k\u202e": 1.0}})
    # Collections are bounded like the neighbouring setup schema.
    with pytest.raises(ValidationError):
        MeshMetadata(cell_types=["tet"] * 100_001)
    with pytest.raises(ValidationError):
        CaseSetup(source_metadata={f"k{i}": "v" for i in range(100_001)})
    # Python float() spellings the native parser rejects whole.
    with pytest.raises(ValidationError):
        NumericalScheme(residual_target="1_0")
    with pytest.raises(ValidationError):
        NumericalScheme(residual_target=" 1e-5")
    with pytest.raises(ValidationError):
        CaseSetup(gravity_vector="1_0 0 0")
    with pytest.raises(ValidationError):
        CaseSetup(gravity_vector="   ")
    assert CaseSetup(gravity_vector="0\t0 -9.81").gravity_vector
    # Free-form metadata values stay free: adapters store whole source
    # dictionaries as JSON text there.
    setup = CaseSetup(source_metadata={"raw": "line1\nline2 \u202e" + "x" * 5000})
    assert setup.source_metadata["raw"].startswith("line1")
