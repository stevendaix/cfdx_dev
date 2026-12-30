"""Scale-invariant conservative remap: anisotropic cells and finite reports."""

from __future__ import annotations

import json
import math

import h5py
import numpy as np
import pytest
from cfdx.conservative_remap import (
    ConservativeRemapReport,
    conservative_box_remap,
    main,
)
from cfdx.simulation_compare import IncompatibleSimulations


def _make_case(path, intervals, values):
    points, vertices, fo, cell_faces, co = [], [], [0], [], [0]
    for lo, hi in intervals:
        orig = len(points)
        points.extend(
            [
                [lo, 0, 0],
                [hi, 0, 0],
                [hi, 1, 0],
                [lo, 1, 0],
                [lo, 0, 1],
                [hi, 0, 1],
                [hi, 1, 1],
                [lo, 1, 1],
            ]
        )
        for face in (
            (0, 3, 2, 1),
            (4, 5, 6, 7),
            (0, 1, 5, 4),
            (3, 7, 6, 2),
            (0, 4, 7, 3),
            (1, 2, 6, 5),
        ):
            cell_faces.append(len(fo) - 1)
            vertices.extend(orig + i for i in face)
            fo.append(len(vertices))
        co.append(len(cell_faces))
    with h5py.File(path, "w") as h5:
        for key, val in {
            "points": points,
            "face_vertices": vertices,
            "face_offsets": fo,
            "cell_faces": cell_faces,
            "cell_offsets": co,
        }.items():
            h5.create_dataset(
                key, data=np.asarray(val, dtype="f8" if key == "points" else "i8")
            )
        h5.attrs["physical_time"] = 1.0
        field = h5.create_dataset(
            "fields/scalar/T", data=np.asarray(values, dtype=float)
        )
        field.attrs["units"] = "K"
    return path


def test_thin_plate_and_anisotropic_huge_cells_are_accepted(tmp_path):
    source = _make_case(tmp_path / "thin_a.h5", [(0, 1e-13), (1e-13, 2e-13)], [1, 3])
    target = _make_case(tmp_path / "thin_b.h5", [(0, 2e-13)], [2])
    mapped, report = conservative_box_remap(source, target, "/fields/scalar/T")
    np.testing.assert_allclose(mapped, [2.0])
    assert report.relative_conservation_error < 1e-12

    source = _make_case(tmp_path / "huge_a.h5", [(0, 1e200)], [1])
    target = _make_case(tmp_path / "huge_b.h5", [(0, 1e200)], [1])
    _, report = conservative_box_remap(source, target, "/fields/scalar/T")
    assert report.source_integral == pytest.approx(1e200)


def test_huge_values_give_finite_scaled_norms_and_json(tmp_path, capsys):
    source = _make_case(tmp_path / "a.h5", [(0, 0.5), (0.5, 1)], [1e308, 1e308])
    target = _make_case(tmp_path / "b.h5", [(0, 0.5), (0.5, 1)], [0, 0])
    _, report = conservative_box_remap(source, target, "/fields/scalar/T")
    assert report.l2_difference == pytest.approx(math.sqrt(2) * 1e308)
    assert report.linf_difference == pytest.approx(1e308)
    assert main([str(source), str(target), "/fields/scalar/T"]) == 0
    assert json.loads(capsys.readouterr().out)["l2_difference"] == pytest.approx(
        math.sqrt(2) * 1e308
    )


def test_unrepresentable_integral_is_refused_cleanly(tmp_path):
    source = _make_case(tmp_path / "a.h5", [(0, 2)], [1.7e308])
    target = _make_case(tmp_path / "b.h5", [(0, 2)], [0])
    with pytest.raises(IncompatibleSimulations, match="not representable"):
        conservative_box_remap(source, target, "/fields/scalar/T")


def test_invalid_inputs_are_refused_cleanly(tmp_path):
    target = _make_case(tmp_path / "b.h5", [(0, 1)], [0])
    with pytest.raises(IncompatibleSimulations, match="string path"):
        conservative_box_remap(123, target, "/fields/scalar/T")
    with pytest.raises(IncompatibleSimulations, match="UTF-8"):
        conservative_box_remap(target, target, "/fields/scalar/\ud800")
    with pytest.raises(IncompatibleSimulations, match="/fields/"):
        conservative_box_remap(target, target, None)


def test_report_rejects_nonfinite_or_mistyped_values():
    base = {
        "field": "/fields/scalar/T",
        "units": "K",
        "source_cells": 1,
        "target_cells": 1,
        "method": "exact",
        "physical_time": 1.0,
        "source_integral": 1.0,
        "target_integral": 1.0,
        "mapped_integral": 1.0,
        "relative_conservation_error": 0.0,
        "l2_difference": 0.0,
        "linf_difference": 0.0,
    }
    assert ConservativeRemapReport(**base).to_dict()["units"] == "K"
    for edit in (
        {"l2_difference": math.inf},
        {"source_integral": math.nan},
        {"source_cells": True},
        {"relative_conservation_error": -1.0},
        {"certificate": "yes"},
        {"units": ""},
    ):
        with pytest.raises(ValueError, match="remap report"):
            ConservativeRemapReport(**{**base, **edit})


def test_hostile_boundary_inputs_fail_closed(tmp_path):
    import os

    source = _make_case(tmp_path / "a.h5", [(0, 1)], [1])
    target = _make_case(tmp_path / "b.h5", [(0, 1)], [1])

    class HostileFspath(os.PathLike):
        def __fspath__(self):
            raise RuntimeError("boom")

    class FlipFlop(os.PathLike):
        def __init__(self):
            self.calls = 0

        def __fspath__(self):
            self.calls += 1
            return str(source) if self.calls == 1 else b"bytes"

    class HostileStr(str):
        def encode(self, *args, **kwargs):
            raise RuntimeError("boom")

        def startswith(self, *args, **kwargs):
            raise RuntimeError("boom")

        def strip(self, *args, **kwargs):
            raise RuntimeError("boom")

    with pytest.raises(IncompatibleSimulations, match="string path"):
        conservative_box_remap(HostileFspath(), target, "/fields/scalar/T")
    # Resolved exactly once: the validated value is the one opened.
    mapped, _ = conservative_box_remap(FlipFlop(), target, "/fields/scalar/T")
    assert mapped.tolist() == [1.0]
    mapped, _ = conservative_box_remap(source, target, HostileStr("/fields/scalar/T"))
    assert mapped.tolist() == [1.0]
    for bad in ("x\x00y", "  ", "a\x01b", "a\u202eb"):
        with pytest.raises(IncompatibleSimulations, match="clean string path"):
            conservative_box_remap(bad, target, "/fields/scalar/T")
    with pytest.raises(IncompatibleSimulations, match="/fields/"):
        conservative_box_remap(source, target, "/fields/scalar/T/")

    base = {
        "field": "/fields/scalar/T",
        "units": "K",
        "source_cells": 1,
        "target_cells": 1,
        "method": "exact",
        "physical_time": 1.0,
        "source_integral": 1.0,
        "target_integral": 1.0,
        "mapped_integral": 1.0,
        "relative_conservation_error": 0.0,
        "l2_difference": 0.0,
        "linf_difference": 0.0,
    }
    report = ConservativeRemapReport(**{**base, "units": HostileStr("K")})
    assert type(report.units) is str

    class HostileFloat:
        def __float__(self):
            raise RuntimeError("boom")

    with pytest.raises(ValueError, match="remap report"):
        ConservativeRemapReport(**{**base, "source_integral": HostileFloat()})
    with pytest.raises(ValueError, match="remap report"):
        ConservativeRemapReport(**{**base, "source_cells": 10**30})
