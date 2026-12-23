"""Malformed mesh dicts must not become corrupt CFDX HDF5 topology.

A negative node used to wrap to uint64 max, an out-of-range or fractional
node was stored/truncated silently, a short connectivity crashed with a
bare IndexError, a named patch lost its type (every patch became a wall),
and a patch name containing ':'/';' produced boundary_patches metadata
the C++ reader rejects.
"""

from __future__ import annotations

import numpy as np
import pytest
from cfdx.io.hdf5_writer import _boundary_patch_metadata, _meshio_to_cfdx

_POINTS = np.array([[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]])


def _tetra(conn):
    return {"points": _POINTS, "cells": {"tetra": np.asarray(conn)}}


def test_valid_tetra_still_converts():
    csr = _meshio_to_cfdx(_tetra([[0, 1, 2, 3]]))
    assert csr["n_cells"] == 1
    assert csr["n_faces"] == 4


@pytest.mark.parametrize(
    "mesh",
    [
        _tetra([[0, 1, 2, -1]]),
        _tetra([[0, 1, 2, 99]]),
        _tetra([[0, 1, 2]]),
        _tetra([[0.0, 1.0, 2.0, 3.5]]),
        _tetra([[0, 0, 2, 3]]),
        {"points": _POINTS[:, :2], "cells": {"triangle": np.array([[0, 1, 2]])}},
        {"points": np.array([0.0, 1.0, 2.0, 3.0]), "cells": {"triangle": [[0, 1, 2]]}},
        {
            "points": np.array(
                [[0.0, 0.0, np.nan], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]]
            ),
            "cells": {"tetra": np.array([[0, 1, 2, 3]])},
        },
    ],
)
def test_malformed_mesh_rejected_cleanly(mesh):
    with pytest.raises(ValueError):
        _meshio_to_cfdx(mesh)


def test_named_patch_type_survives_meshio_conversion():
    mesh = _tetra([[0, 1, 2, 3]])
    mesh["boundary_patch_assignment"] = [
        {"name": "inlet", "type": "inlet", "faces": [[0, 1, 2]]}
    ]
    csr = _meshio_to_cfdx(mesh)
    metadata, _, _ = _boundary_patch_metadata(csr)
    # inlet is patch type code 1, not the wall default 0.
    assert ";inlet:3:1:1" in metadata


def test_path_field_data_source_written_as_string(tmp_path):
    # The Fluent adapter used to assign a Path here; h5py then crashed
    # with "Object dtype dtype('O') has no native HDF5 equivalent".
    from pathlib import Path

    import h5py
    from cfdx.io.hdf5_writer import write_case_cfdx_h5
    from cfdx.io.interfaces import ConversionResult
    from cfdx.io.schema import SourceInfo

    result = ConversionResult(source=SourceInfo(solver="Fluent"))
    result.field_data_source = Path("/tmp/mixing_elbow.dat.h5")
    out = tmp_path / "case.cfdx.h5"
    write_case_cfdx_h5(result, out)
    with h5py.File(out) as f:
        assert f.attrs["field_data_source"] == "/tmp/mixing_elbow.dat.h5"


@pytest.mark.parametrize("name", ["inlet:west", "inlet;west", ""])
def test_patch_name_with_separator_rejected(name):
    mesh = {
        "neighbour": np.array([-1, -1]),
        "boundary_patch_assignment": [
            {"name": name, "type": "inlet", "face_ids": [0, 1]}
        ],
    }
    with pytest.raises(ValueError, match="boundary patch name"):
        _boundary_patch_metadata(mesh)
