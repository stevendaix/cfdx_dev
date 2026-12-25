"""Fail-closed validation for cell_field_map and progressive_fields."""

from __future__ import annotations

import json
import os
import struct
from dataclasses import asdict

import h5py
import numpy as np
import pytest
from cfdx.cell_field_map import CellFieldMap, CellMapError
from cfdx.progressive_fields import field_catalog, stream_field_statistics


def _map(path, mesh=b"/mesh.h5"):
    rows = ((1e-3, 0.25, 3, 1), (np.nan, np.nan, 0, 0))
    data = b"CFDXMAP1" + struct.pack("<QQId", len(rows), 6, len(mesh), 1e-6)
    data += mesh + b"FRME" + struct.pack("<QB", 4, 1)
    for row in rows:
        data += struct.pack("<ddHB", *row)
    data += b"DONE" + b"CFND" + struct.pack("<Q", 4)
    path.write_bytes(data)
    return path


def _case(path, values=(1.0, 2.0), units=None):
    with h5py.File(path, "w") as h5:
        dataset = h5.create_dataset("/fields/scalar/p", data=np.asarray(values))
        if units is not None:
            dataset.attrs["units"] = units
    return path


@pytest.mark.parametrize(
    "mesh",
    [b"/me\x00sh.h5", b"/mesh.h5\nFAKE", b"/mesh\x7f.h5", "/mesh\x85.h5".encode()],
)
def test_mesh_provenance_rejects_controls(tmp_path, mesh):
    with pytest.raises(CellMapError, match="provenance"):
        CellFieldMap(_map(tmp_path / "map.bin", mesh=mesh))


def test_frames_are_immutable(tmp_path):
    with CellFieldMap(_map(tmp_path / "map.bin")) as cell_map:
        assert isinstance(cell_map.frames, tuple)
        assert cell_map.frames[0].iteration == 4
        with pytest.raises(AttributeError):
            cell_map.frames.append(cell_map.frames[0])


class _BytesPath:
    def __init__(self, value):
        self.value = value

    def __fspath__(self):
        return self.value


@pytest.mark.parametrize("path", ["", "/tmp/a\x00b.bin"])
def test_cell_map_path_empty_or_nul_rejected(path):
    with pytest.raises(CellMapError, match="path"):
        CellFieldMap(path)


def test_cell_map_pathlike_returning_bytes_rejected(tmp_path):
    target = _map(tmp_path / "map.bin")
    with pytest.raises(TypeError, match="path"):
        CellFieldMap(_BytesPath(os.fsencode(target)))


@pytest.mark.parametrize(
    "kwargs",
    [
        {"preview_count": np.bool_(True)},
        {"max_block_bytes": np.bool_(True)},
    ],
)
def test_numpy_bool_budgets_rejected(tmp_path, kwargs):
    with pytest.raises(ValueError, match="must be an integer"):
        stream_field_statistics(_case(tmp_path / "c.h5"), "/fields/scalar/p", **kwargs)
    with pytest.raises(ValueError, match="must be an integer"):
        field_catalog(_case(tmp_path / "c.h5"), max_fields=np.bool_(True))


class _Index:
    def __init__(self, value):
        self.value = value

    def __index__(self):
        return self.value


@pytest.mark.parametrize("value", ["4", 4.0])
def test_index_returning_non_int_rejected(tmp_path, value):
    case = _case(tmp_path / "c.h5")
    with pytest.raises(ValueError, match="must be an integer"):
        field_catalog(case, max_fields=_Index(value))
    with pytest.raises(ValueError, match="must be an integer"):
        stream_field_statistics(case, "/fields/scalar/p", preview_count=_Index(value))


@pytest.mark.parametrize("path", [123, None, b"/tmp/c.h5"])
def test_field_path_type_rejected(tmp_path, path):
    with pytest.raises(TypeError, match="path"):
        field_catalog(path)
    with pytest.raises(TypeError, match="path"):
        stream_field_statistics(path, "/fields/scalar/p")


@pytest.mark.parametrize("path", ["", "/tmp/a\x00b.h5"])
def test_field_path_empty_or_nul_rejected(path):
    with pytest.raises(ValueError, match="path"):
        field_catalog(path)
    with pytest.raises(ValueError, match="path"):
        stream_field_statistics(path, "/fields/scalar/p")


@pytest.mark.parametrize(
    "name",
    [
        "/fields//scalar/p",
        "/fields/scalar/p/",
        "/fields/./scalar/p",
        "/fields/../fields/scalar/p",
        "/fields/scalar/\x00p",
        "/fields/scalar/\udcff",
        "/fields/scalar/p\x7f",
    ],
)
def test_field_name_must_be_canonical(tmp_path, name):
    with pytest.raises(ValueError, match="absolute /fields/"):
        stream_field_statistics(_case(tmp_path / "c.h5"), name)


def test_intermediate_soft_and_external_links_rejected(tmp_path):
    other = tmp_path / "other.h5"
    with h5py.File(other, "w") as h5:
        h5.create_dataset("/scalar/p", data=np.array([9.0]))
    soft = tmp_path / "soft.h5"
    with h5py.File(soft, "w") as h5:
        h5.create_dataset("/real/scalar/p", data=np.array([5.0]))
        h5["/fields"] = h5py.SoftLink("/real")
    external = tmp_path / "external.h5"
    with h5py.File(external, "w") as h5:
        h5.create_group("/fields")
        h5["/fields/scalar"] = h5py.ExternalLink(str(other), "/scalar")
    for case in (soft, external):
        with pytest.raises(ValueError, match="hard-linked"):
            stream_field_statistics(case, "/fields/scalar/p")
        with pytest.raises(ValueError, match="hard-linked"):
            field_catalog(case)


def test_preview_non_finite_is_none_and_json_safe(tmp_path):
    case = _case(tmp_path / "c.h5", values=(1.0, np.nan, np.inf, -np.inf, 5.0))
    stats = stream_field_statistics(case, "/fields/scalar/p")
    assert stats.preview == (1.0, None, None, None, 5.0)
    json.dumps(asdict(stats), allow_nan=False)


@pytest.mark.parametrize("units", ["Pa\n", "Pa\x7f", "m/s\x85"])
def test_units_reject_controls(tmp_path, units):
    case = _case(tmp_path / "c.h5", units=units)
    with pytest.raises(ValueError, match="invalid field units"):
        stream_field_statistics(case, "/fields/scalar/p")
