from __future__ import annotations

import h5py
import numpy as np
import pytest
from cfdx.progressive_fields import field_catalog, stream_field_statistics


def _case(tmp_path, values, units=None):
    path = tmp_path / "case.h5"
    with h5py.File(path, "w") as h5:
        dataset = h5.create_dataset("/fields/scalar/p", data=np.asarray(values))
        if units is not None:
            dataset.attrs["units"] = units
    return path


def test_mean_at_extreme_scale_does_not_overflow(tmp_path):
    stats = stream_field_statistics(_case(tmp_path, [1e308, 1e308]), "/fields/scalar/p")
    assert stats.mean == 1e308
    stats = stream_field_statistics(
        _case(tmp_path, [-1e308, 1e308]), "/fields/scalar/p"
    )
    assert stats.mean == 0.0
    stats = stream_field_statistics(
        _case(tmp_path, [1e-308, 1e-308]), "/fields/scalar/p"
    )
    assert stats.mean == 1e-308


@pytest.mark.parametrize(
    "kwargs",
    [
        {"max_block_bytes": 1024.5},
        {"max_block_bytes": True},
        {"preview_count": 1.5},
        {"preview_count": True},
    ],
)
def test_budgets_must_be_exact_integers(tmp_path, kwargs):
    with pytest.raises(ValueError, match="must be an integer"):
        stream_field_statistics(_case(tmp_path, [1.0]), "/fields/scalar/p", **kwargs)


def test_numpy_integer_budget_accepted(tmp_path):
    stats = stream_field_statistics(
        _case(tmp_path, [1.0, 3.0]),
        "/fields/scalar/p",
        max_block_bytes=np.int64(1024),
        preview_count=np.int64(2),
    )
    assert stats.mean == 2.0


def test_field_name_must_be_a_string(tmp_path):
    with pytest.raises(ValueError, match="absolute /fields/"):
        stream_field_statistics(_case(tmp_path, [1.0]), 123)


@pytest.mark.parametrize("max_fields", [1.5, True, -1])
def test_catalog_budget_validated(tmp_path, max_fields):
    with pytest.raises(ValueError):
        field_catalog(_case(tmp_path, [1.0]), max_fields=max_fields)


def test_non_utf8_units_rejected_cleanly(tmp_path):
    with pytest.raises(ValueError, match="invalid field units"):
        stream_field_statistics(
            _case(tmp_path, [1.0], units=b"\xff"), "/fields/scalar/p"
        )


@pytest.mark.parametrize(
    "name",
    [
        "/fields/scalar/p\0x",
        "/fields/scalar/\udcff",
        "/fields//scalar/p",
        "/fields/scalar/./p",
        "/fields/scalar/p/",
        "/fields/scalar/../scalar/p",
    ],
)
def test_field_name_must_be_canonical(tmp_path, name):
    with pytest.raises(ValueError, match="absolute /fields/"):
        stream_field_statistics(_case(tmp_path, [1.0]), name)


def test_file_path_is_typed_and_nul_free(tmp_path):
    path = _case(tmp_path, [1.0])
    with pytest.raises(TypeError, match="path"):
        stream_field_statistics(123, "/fields/scalar/p")
    with pytest.raises(TypeError, match="path"):
        field_catalog(str(path).encode())
    with pytest.raises(ValueError, match="NUL"):
        stream_field_statistics(str(path) + "\0junk", "/fields/scalar/p")
    with pytest.raises(ValueError, match="NUL"):
        field_catalog(str(path) + "\0junk")


@pytest.mark.parametrize("units", ["Pa\x1b[31m", "Pa\ninjected", b"Pa\x01"])
def test_units_reject_control_characters(tmp_path, units):
    with pytest.raises(ValueError, match="invalid field units"):
        stream_field_statistics(_case(tmp_path, [1.0], units=units), "/fields/scalar/p")


def test_mean_under_extreme_cancellation_stays_exact(tmp_path):
    stats = stream_field_statistics(
        _case(tmp_path, [1e308, -1e308, 1e-10]), "/fields/scalar/p"
    )
    assert stats.mean == pytest.approx(1e-10 / 3, rel=1e-12)
    stats = stream_field_statistics(
        _case(tmp_path, [1e308, -1e308, 1e-300]), "/fields/scalar/p"
    )
    assert stats.mean == pytest.approx(1e-300 / 3, rel=1e-12)
