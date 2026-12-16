"""Unit tests for native reference field parsing and fail-closed comparison."""

import numpy as np
import pytest

from scripts.compare_th03_native_fields import (
    field_error,
    paired_velocity_profiles,
    read_foam_field,
)


def test_native_field_uniform_and_nonuniform(tmp_path):
    field = tmp_path / "U"
    field.write_text("internalField uniform (1 2 3);")
    np.testing.assert_array_equal(read_foam_field(field, 2, 3), [[1, 2, 3], [1, 2, 3]])
    field.write_text("internalField nonuniform List<vector> 2 ((1 2 3)(4 5 6));")
    np.testing.assert_array_equal(read_foam_field(field, 2, 3), [[1, 2, 3], [4, 5, 6]])
    with pytest.raises(ValueError):
        read_foam_field(field, 3, 3)


def test_native_field_error_uses_independent_reference():
    reference = np.array([3.0, 4.0])
    candidate = np.array([6.0, 4.0])
    assert field_error(candidate, reference) == {
        "relative_l2": 0.6,
        "max_absolute": 3.0,
    }
    assert field_error(candidate, np.zeros(2))["relative_l2"] is None
    with pytest.raises(ValueError):
        field_error(np.array([np.nan, 4.0]), reference)


def test_paired_profiles_on_skewed_mesh_exclude_extrapolation():
    xy = np.array([[0.5 + i + 0.12 * j, 0.5 + j] for i in range(4) for j in range(3)])
    reference = np.column_stack(
        (2 * xy[:, 0] + xy[:, 1], xy[:, 1] - xy[:, 0], np.zeros(len(xy)))
    )
    candidate = reference + [0.25, 0.0, 0.0]
    result = paired_velocity_profiles(
        xy,
        reference,
        candidate,
        step_height=1.0,
        u_ref=1.0,
        stations=(2.0,),
        y_over_h=np.array([0.0, 0.75, 1.5, 2.25, 3.0]),
    )
    profile = result["profiles"]["x_over_h_2"]
    assert profile["common_interior_samples"] == 3
    assert profile["excluded_y_over_h"] == [0.0, 3.0]
    assert profile["component_errors"]["ux"]["max_absolute"] == pytest.approx(0.25)
    for row in profile["samples"]:
        y = row["y_over_h"]
        np.testing.assert_allclose(row["openfoam_u_over_uref"], [4 + y, y - 2, 0])
        np.testing.assert_allclose(row["cfdx_u_over_uref"], [4.25 + y, y - 2, 0])
    assert not result["physical_qualification"]
    with pytest.raises(ValueError, match="Insufficient common interior samples"):
        paired_velocity_profiles(
            xy, reference, candidate, step_height=1.0, stations=(40.0,)
        )


@pytest.mark.parametrize(
    ("declaration", "count", "components"),
    [
        ("uniform (1 2 3) garbage", 2, 3),
        ("uniform (1 2 3e)", 2, 3),
        ("uniform (1) (2 3)", 2, 3),
        ("nonuniform List<scalar> 2 ((1 2 3)(4 5 6))", 2, 3),
        ("nonuniform List<vector> 2 ((1 2)(3 4 5 6))", 2, 3),
        ("nonuniform List<vector> 2 ((1 2 3)(4 5 6) garbage)", 2, 3),
        ("nonuniform List<scalar> 2 ((1) (2))", 2, 1),
    ],
)
def test_native_field_rejects_partially_parsed_or_wrong_shape_input(
    tmp_path, declaration, count, components
):
    field = tmp_path / "field"
    field.write_text(f"internalField {declaration};")
    with pytest.raises(ValueError):
        read_foam_field(field, count, components)


def test_native_field_preserves_typed_scientific_notation(tmp_path):
    field = tmp_path / "field"
    field.write_text("internalField uniform\t-0.0;")
    values = read_foam_field(field, 3, 1)
    assert np.signbit(values).all()
    field.write_text(
        "internalField nonuniform List<vector>\n2\n((+1e0 -2. .3)(4E-1 5 6));"
    )
    np.testing.assert_array_equal(
        read_foam_field(field, 2, 3), [[1, -2, 0.3], [0.4, 5, 6]]
    )
