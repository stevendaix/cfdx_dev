"""TH-01 length and pressure A/B preserve the same physical problem."""

import importlib.util
import json
from pathlib import Path

import h5py
import numpy as np
import pytest

RUNNER = Path(__file__).resolve().parents[2] / "scripts/run_th01_sst_channel.py"
SPEC = importlib.util.spec_from_file_location("run_th01_sst_channel", RUNNER)
runner = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(runner)


@pytest.mark.parametrize("length", [4, 16])
def test_length_keeps_spacing_and_physics(tmp_path, length):
    baseline, extended = tmp_path / "short.h5", tmp_path / "long.h5"
    runner.write_case(baseline, 192)
    runner.write_case(extended, 192, length=length)
    with h5py.File(baseline) as first, h5py.File(extended) as second:
        x = np.unique(second["points"][:, 0])
        assert x[-1] - x[0] == length
        np.testing.assert_array_equal(np.diff(x), 0.5)
        for axis in (1, 2):
            np.testing.assert_array_equal(
                np.unique(first["points"][:, axis]),
                np.unique(second["points"][:, axis]),
            )
        assert len(second["cell_offsets"]) - 1 == 384 * length
        assert json.loads(first.attrs["case_setup_json"]) == json.loads(
            second.attrs["case_setup_json"]
        )


def test_split_changes_only_pressure_representation(tmp_path):
    full, split = tmp_path / "full.h5", tmp_path / "split.h5"
    runner.write_case(full, 192, length=16, pressure_mode="v18-v19")
    runner.write_case(split, 192, length=16, pressure_mode="high-low")
    with h5py.File(full) as first, h5py.File(split) as second:
        first_setup = json.loads(first.attrs["case_setup_json"])
        second_setup = json.loads(second.attrs["case_setup_json"])
        assert (
            second_setup["numerics"]["raw_settings"].pop("pressure_high_low_production")
            == "true"
        )
        assert first_setup == second_setup
        assert set(first.keys()) == set(second.keys())
        for key in first:
            np.testing.assert_array_equal(first[key][:], second[key][:])


def test_invalid_split_simplec_rejected_before_case_write(tmp_path):
    output = tmp_path / "not-written.h5"
    with pytest.raises(ValueError, match="require SIMPLE"):
        runner.write_case(output, 192, "simplec", length=16, pressure_mode="high-low")
    assert not output.exists()
