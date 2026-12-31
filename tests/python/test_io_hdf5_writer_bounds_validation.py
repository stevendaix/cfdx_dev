"""The HDF5 writer is the last boundary before the case file: mutated or
hostile ConversionResult state must not emit text/collections the capped
consumers (mesh_model, converter re-read, io interfaces) reject, crash with
raw hook errors, or truncate an existing case file on a failed write."""

from __future__ import annotations

import os

import h5py
import numpy as np
import pytest
from cfdx.io.hdf5_writer import _meshio_to_cfdx, write_case_cfdx_h5
from cfdx.io.interfaces import ConversionResult
from cfdx.io.schema import SourceInfo

_POINTS = np.array([[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]])


def _result() -> ConversionResult:
    return ConversionResult(source=SourceInfo(solver="SU2"))


def _mutate(obj, name, value):
    object.__setattr__(obj, name, value)
    return obj


def test_long_or_hostile_source_text_rejected(tmp_path):
    result = _result()
    _mutate(result.source, "solver", "x" * 4097)
    with pytest.raises(ValueError, match="source.solver"):
        write_case_cfdx_h5(result, tmp_path / "case.h5")

    class EvilStr(str):
        def __contains__(self, item):
            raise RuntimeError("contains boom")

        def __eq__(self, other):
            raise RuntimeError("eq boom")

    result = _result()
    _mutate(result.source, "solver", EvilStr("SU2"))
    # Snapshotted through the exact str slot: written as plain text.
    write_case_cfdx_h5(result, tmp_path / "case.h5")
    with h5py.File(tmp_path / "case.h5") as f:
        assert f.attrs["source_solver"] == "SU2"
        assert type(f.attrs["source_solver"]) is str


@pytest.mark.parametrize("name", ["x" * 4097, "in let", "in\u202elet", "in\u200blet"])
def test_patch_name_consumer_contract(name):
    mesh = {
        "points": _POINTS,
        "cells": {"tetra": np.array([[0, 1, 2, 3]])},
        "boundary_patch_assignment": [
            {"name": name, "type": "inlet", "faces": [[0, 1, 2]]}
        ],
    }
    with pytest.raises(ValueError, match="boundary patch name"):
        _meshio_to_cfdx(mesh)


def test_ambiguous_edge_assignment_rejected():
    # Edge [0, 1] is a subset of two tetra faces; picking the first
    # silently assigns the patch to an arbitrary face.
    mesh = {
        "points": _POINTS,
        "cells": {"tetra": np.array([[0, 1, 2, 3]])},
        "boundary_patch_assignment": [
            {"name": "inlet", "type": "inlet", "faces": [[0, 1]]}
        ],
    }
    with pytest.raises(ValueError, match="ambiguous|does not match"):
        _meshio_to_cfdx(mesh)


def test_field_and_available_bounds(tmp_path):
    result = _mutate(
        _result(),
        "scalar_fields",
        [(f"f{i}", np.array([1.0])) for i in range(100_001)],
    )
    with pytest.raises(ValueError, match="scalar fields"):
        write_case_cfdx_h5(result, tmp_path / "case.h5")

    result = _mutate(_result(), "scalar_fields", [("x" * 4097, np.array([1.0]))])
    with pytest.raises(ValueError, match="field name"):
        write_case_cfdx_h5(result, tmp_path / "case.h5")

    result = _mutate(_result(), "available_fields", {"scalar": ["x" * 4096] * 5000})
    with pytest.raises(ValueError, match="available_fields"):
        write_case_cfdx_h5(result, tmp_path / "case.h5")
    assert not (tmp_path / "case.h5").exists()


def test_hostile_containers_and_broadcast_rejected(tmp_path):
    class EvilDict(dict):
        def get(self, *args, **kwargs):
            raise RuntimeError("get boom")

    result = _mutate(_result(), "mesh", EvilDict(points=_POINTS))
    with pytest.raises(ValueError, match="mesh"):
        write_case_cfdx_h5(result, tmp_path / "case.h5")

    cyclic: list = []
    cyclic.append(cyclic)
    result = _mutate(_result(), "scalar_fields", [("p", cyclic)])
    with pytest.raises(ValueError, match="scalar field"):
        write_case_cfdx_h5(result, tmp_path / "case.h5")

    broadcast = np.broadcast_to(np.array([0.0, 0.0, 0.0]), (40_000_000, 3))
    mesh = {"points": broadcast, "cells": {"tetra": np.array([[0, 1, 2, 3]])}}
    with pytest.raises(ValueError, match="mesh points"):
        _meshio_to_cfdx(mesh)


def test_output_path_contract(tmp_path):
    class EvilPath(os.PathLike):
        def __fspath__(self):
            raise RuntimeError("fspath boom")

    with pytest.raises((TypeError, ValueError), match="output_path"):
        write_case_cfdx_h5(_result(), EvilPath())
    with pytest.raises(ValueError, match="output_path"):
        write_case_cfdx_h5(_result(), str(tmp_path / "\ud800.h5"))
    with pytest.raises(ValueError, match="output_path"):
        write_case_cfdx_h5(_result(), tmp_path / ("x" * 300 + ".h5"))
    with pytest.raises(ValueError, match="output_path"):
        write_case_cfdx_h5(_result(), tmp_path)
    fifo = tmp_path / "fifo.h5"
    os.mkfifo(fifo)
    with pytest.raises(ValueError, match="output_path"):
        write_case_cfdx_h5(_result(), fifo)
    with pytest.raises(ValueError, match="output_path"):
        write_case_cfdx_h5(_result(), tmp_path / "missing" / "case.h5")


def test_failed_write_preserves_existing_file(tmp_path, monkeypatch):
    out = tmp_path / "case.h5"
    out.write_bytes(b"OLD-CONTENT")

    def boom(*args, **kwargs):
        raise OSError("disk full")

    monkeypatch.setattr(h5py.Group, "create_dataset", boom)
    result = _mutate(_result(), "scalar_fields", [("p", np.array([1.0]))])
    with pytest.raises(OSError, match="disk full"):
        write_case_cfdx_h5(result, out)
    assert out.read_bytes() == b"OLD-CONTENT"
    assert [p.name for p in tmp_path.iterdir()] == ["case.h5"]


def test_symlink_target_written_atomically(tmp_path):
    target = tmp_path / "real.h5"
    target.write_bytes(b"OLD")
    link = tmp_path / "link.h5"
    link.symlink_to(target)
    write_case_cfdx_h5(_result(), link)
    assert link.is_symlink()
    with h5py.File(target) as f:
        assert f.attrs["source_solver"] == "SU2"
