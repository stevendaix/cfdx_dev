"""Unit tests for native reference field parsing and fail-closed comparison."""

import numpy as np
import pytest

from scripts.compare_th03_native_fields import field_error, read_foam_field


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
