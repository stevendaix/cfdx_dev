"""convert_cli HDF5 summary attributes must describe the actual mesh."""

from __future__ import annotations

import h5py
import numpy as np
from cfdx.cli.convert_cli import write_cfdx_h5
from cfdx.io.interfaces import ConversionResult
from cfdx.io.schema import SourceInfo


def test_cell_count_counts_cells_not_cell_types(tmp_path):
    result = ConversionResult(source=SourceInfo(solver="SU2"))
    result.mesh = {
        "points": np.zeros((5, 3)),
        "cells": {
            "tetra": np.zeros((3, 4), dtype=int),
            "hexahedron": np.zeros((2, 8), dtype=int),
        },
    }
    out = tmp_path / "out.h5"
    write_cfdx_h5(result, out)
    with h5py.File(out) as f:
        topology = f["mesh/topology"]
        assert topology.attrs["cell_count"] == 5
        assert topology.attrs["point_count"] == 5
