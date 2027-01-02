"""Round-trip the actual native scalar fixed-length H5T_C_S1 attribute representation."""

import importlib
import json

import h5py
import numpy as np
import pytest


def fixed_attr(handle, name, text):
    # case_write_attr_str: H5S_SCALAR, H5T_C_S1 copy, size strlen+1.
    raw = text.encode("utf-8")
    if name in handle.attrs:
        del handle.attrs[name]
    dtype = h5py.h5t.C_S1.copy()
    dtype.set_size(len(raw) + 1)
    aid = h5py.h5a.create(
        handle.id, name.encode(), dtype, h5py.h5s.create(h5py.h5s.SCALAR)
    )
    aid.write(np.array(raw, dtype=f"S{len(raw) + 1}"))
    aid.close()


@pytest.mark.parametrize("version", [86, 87, 88, 89])
@pytest.mark.parametrize("mode", ["native", "generator", "integer"])
def test_preparation_preserves_other_attrs_and_handles_native_string(
    tmp_path, version, mode
):
    mod = importlib.import_module(f"test_prepare_bfs20540_v{version}_case_validation")
    source = mod._write_case(tmp_path / "source.h5")
    with h5py.File(source, "r+") as h:
        # Compact producer form makes appended setting larger than old fixed field.
        setup = json.dumps(mod._setup(), separators=(",", ":"))
        if mode == "native":
            for key, text in {
                "n_cells": "20540",
                "topology_hash": "topo",
                "mesh_hash": "mesh",
                "geometry_hash": "geom",
                "boundary_patches": "patches",
                "case_setup_json": setup,
            }.items():
                fixed_attr(h, key, text)
            assert isinstance(h.attrs["case_setup_json"], bytes)
        elif mode == "generator":
            del h.attrs["n_cells"]
            h.attrs["n_cells"] = "20540"
        before_fingerprint = mod.mod._fingerprint(h5py, h)
        before_setup = json.loads(h.attrs["case_setup_json"])
    original = source.read_bytes()
    target = tmp_path / "prepared.h5"
    mod.mod.prepare(source, target)
    assert source.read_bytes() == original
    with h5py.File(target) as h:
        assert mod.mod._fingerprint(h5py, h) == before_fingerprint
        after = json.loads(h.attrs["case_setup_json"])
        diff = {
            k: v
            for k, v in after["numerics"]["raw_settings"].items()
            if before_setup["numerics"]["raw_settings"].get(k) != v
        }
        assert len(diff) == 1 and next(iter(diff.values())) == "enabled"
        before_setup["numerics"]["raw_settings"].update(diff)
        assert before_setup == after


@pytest.mark.parametrize(
    "module_name",
    [
        "test_audit_bfs_pressure_regions_v90_validation",
        "test_plot_bfs_v88_increment_validation",
    ],
)
def test_native_case_read_equivalent_to_python_generator(tmp_path, module_name):
    mod = importlib.import_module(module_name)
    source = mod.write_case(tmp_path / "source.h5")
    expected = mod.mod._read_case(source.read_bytes())
    with h5py.File(source, "r+") as h:
        fixed_attr(
            h, "case_setup_json", json.dumps(mod.nominal_setup(), separators=(",", ":"))
        )
        assert isinstance(h.attrs["case_setup_json"], bytes)
    candidate = mod.mod._read_case(source.read_bytes())
    if isinstance(expected, dict):
        assert candidate["physical"] == expected["physical"]
        assert np.array_equal(candidate["centres"], expected["centres"])
    else:
        assert candidate[:3] == expected[:3]
        assert np.array_equal(candidate[3], expected[3])


@pytest.mark.parametrize("version", [86, 87, 88, 89])
@pytest.mark.parametrize(
    "bad", [b"020540", b"+20540", b"20540 ", b"20540.0", b"\xff", b"20541"]
)
def test_noncanonical_native_counts_remain_rejected(tmp_path, version, bad):
    mod = importlib.import_module(f"test_prepare_bfs20540_v{version}_case_validation")
    source = mod._write_case(tmp_path / "source.h5")
    with h5py.File(source, "r+") as h:
        del h.attrs["n_cells"]
        h.attrs.create("n_cells", bad, dtype=f"S{len(bad) + 1}")
    output = tmp_path / "prepared.h5"
    with pytest.raises(ValueError):
        mod.mod.prepare(source, output)
    assert not output.exists()


@pytest.mark.parametrize(
    "module_name",
    [
        "prepare_bfs20540_v86_case",
        "prepare_bfs20540_v87_case",
        "prepare_bfs20540_v88_case",
        "prepare_bfs20540_v89_case",
        "audit_bfs_pressure_regions_v90",
        "plot_bfs_v88_increment",
    ],
)
@pytest.mark.parametrize(
    "bad", [b'{"x":1,"x":2}', b'{"x":NaN}', b'{"x":"\xff"}', b'{"x":1}\x00']
)
def test_native_json_decode_retains_validation(module_name, bad):
    mod = importlib.import_module(f"scripts.{module_name}")
    with pytest.raises(ValueError):
        mod._strict_json(bad)
