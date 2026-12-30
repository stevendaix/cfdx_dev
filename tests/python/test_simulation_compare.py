"""Fail-closed contracts for simulation comparison (audit 2026-12-24)."""

import json

import numpy as np
import pytest
from cfdx.simulation_compare import (
    IncompatibleSimulations,
    compare_run_reports,
    compare_scalar_fields,
)

h5py = pytest.importorskip("h5py")


def _h5(path, values, *, units="Pa", time=2.0):
    with h5py.File(path, "w") as handle:
        for name, value in {
            "points": [[0, 0, 0], [1, 0, 0]],
            "face_vertices": [0, 1],
            "face_offsets": [0, 2],
            "owner": [0],
            "neighbour": [-1],
            "cell_faces": [0, 0, 0],
            "cell_offsets": [0, 1, 2, 3],
        }.items():
            handle.create_dataset(name, data=value)
        dataset = handle.create_dataset(
            "fields/scalar/p", data=np.asarray(values, dtype=float)
        )
        dataset.attrs["units"] = units
        handle.attrs["physical_time"] = time
    return path


def test_huge_fields_keep_finite_relative_difference(tmp_path):
    # Unscaled dot products overflowed to inf/inf = nan here.
    left = _h5(tmp_path / "a.h5", [1e308] * 3)
    right = _h5(tmp_path / "b.h5", [9e307] * 3)
    report = compare_scalar_fields(left, right, "/fields/scalar/p")
    assert report.relative_l2_difference == pytest.approx(0.1)
    assert report.rms_difference == pytest.approx(1e307)
    assert report.l2_difference == pytest.approx(3**0.5 * 1e307)


def test_unrepresentable_norm_is_rejected_not_reported_as_inf(tmp_path):
    left = _h5(tmp_path / "a.h5", [-8e307] * 3)
    right = _h5(tmp_path / "b.h5", [8e307] * 3)
    with pytest.raises(IncompatibleSimulations, match="norm overflows"):
        compare_scalar_fields(left, right, "/fields/scalar/p")


@pytest.mark.parametrize("budget", [1024.5, "1024", True, None])
def test_block_budget_must_be_an_exact_integer(tmp_path, budget):
    left = _h5(tmp_path / "a.h5", [1.0, 2.0, 3.0])
    right = _h5(tmp_path / "b.h5", [1.0, 2.0, 3.0])
    with pytest.raises(ValueError, match="block budget"):
        compare_scalar_fields(left, right, "/fields/scalar/p", block_bytes=budget)


@pytest.mark.parametrize("units", ["", " Pa", "Pa\n", " \n"])
def test_units_must_be_clean_text(tmp_path, units):
    left = _h5(tmp_path / "a.h5", [1.0, 2.0, 3.0], units=units)
    right = _h5(tmp_path / "b.h5", [1.0, 2.0, 3.0], units=units)
    with pytest.raises(IncompatibleSimulations, match="units"):
        compare_scalar_fields(left, right, "/fields/scalar/p")


def _run(root, *, iterations=10, history=None, duration=5.0, wall=None, schema=1):
    root.mkdir(parents=True, exist_ok=True)
    (root / "execution.json").write_text(
        json.dumps(
            {
                "format": "CFDX-EXECUTION",
                "schema_version": schema,
                "converged": True,
                "iterations": iterations,
                "elapsed_wall_seconds": duration,
            }
        )
    )
    (root / "convergence.json").write_text(
        json.dumps(
            {
                "format": "CFDX-CONVERGENCE",
                "schema_version": 1,
                "converged": True,
                "iterations": iterations,
                "history": history
                if history is not None
                else [{"iteration": iterations, "residual": 1.0}],
            }
        )
    )
    if wall is not None:
        (root / "wall_forces.json").write_text(json.dumps(wall))
    return root


_WALL = {
    "format": "CFDX-WALL-FORCES",
    "schema_version": 1,
    "method": "quadratic_wls_3d",
    "normal_convention": "body_to_fluid",
    "pressure_reference_pa": 0,
    "moment_center_m": [0, 0, 0],
    "force_definition": "fluid_on_body",
    "wall_patches": ["wall"],
    "pressure_force_n": [0, 0, 0],
    "viscous_force_n": [0, 0, 0],
    "total_force_n": [0, 0, 0],
    "total_moment_nm": [0, 0, 0],
}


@pytest.mark.parametrize(
    "kwargs",
    [
        {"iterations": "10"},
        {"iterations": True},
        {"schema": True},
        {"duration": 10**400},
        {"history": [{"iteration": 999, "residual": 1.0}]},
        {"history": [{"iteration": 1, "residual": 1.0}]},
        {
            "history": [
                {"iteration": 10, "residual": 2.0},
                {"iteration": 10, "residual": 1.0},
            ]
        },
    ],
)
def test_run_reports_reject_inconsistent_telemetry(tmp_path, kwargs):
    left = _run(tmp_path / "a", **kwargs)
    right = _run(tmp_path / "b")
    with pytest.raises(IncompatibleSimulations):
        compare_run_reports(left, right)


def test_wall_forces_require_reference_and_finite_delta(tmp_path):
    missing = {k: v for k, v in _WALL.items() if k != "pressure_reference_pa"}
    left = _run(tmp_path / "a", wall=missing)
    right = _run(tmp_path / "b", wall=missing)
    with pytest.raises(IncompatibleSimulations, match="reference"):
        compare_run_reports(left, right)

    huge_left = dict(_WALL, total_force_n=[-1e308, 0, 0])
    huge_right = dict(_WALL, total_force_n=[1e308, 0, 0])
    left = _run(tmp_path / "c", wall=huge_left)
    right = _run(tmp_path / "d", wall=huge_right)
    with pytest.raises(IncompatibleSimulations, match="overflows"):
        compare_run_reports(left, right)


def test_wall_forces_present_on_one_side_only_is_not_dropped(tmp_path):
    left = _run(tmp_path / "a", wall=_WALL)
    right = _run(tmp_path / "b")
    with pytest.raises(IncompatibleSimulations, match="only one run"):
        compare_run_reports(left, right)


def test_deeply_nested_report_is_rejected_cleanly(tmp_path):
    left = tmp_path / "a"
    left.mkdir()
    (left / "execution.json").write_text("[" * 20000 + "]" * 20000)
    (left / "convergence.json").write_text("{}")
    right = _run(tmp_path / "b")
    with pytest.raises(IncompatibleSimulations, match="invalid native report"):
        compare_run_reports(left, right)


def test_hostile_inputs_are_refused_not_raw_errors(tmp_path):
    # Audit 2026-12-26: hostile __fspath__/__index__/str/float subclasses
    # escaped as raw RuntimeError, and bidi/format text was accepted in
    # units/paths. Mirrors the remap entry points.
    import os

    from cfdx.simulation_compare import ComparisonReport

    class HostilePath(os.PathLike):
        def __fspath__(self):
            raise RuntimeError("boom")

    class HostileIndex:
        def __index__(self):
            raise RuntimeError("boom")

    left = _h5(tmp_path / "a.h5", [1.0, 2.0, 3.0])
    right = _h5(tmp_path / "b.h5", [1.0, 2.0, 3.0])
    with pytest.raises(ValueError, match="text path"):
        compare_scalar_fields(HostilePath(), right, "/fields/scalar/p")
    with pytest.raises(ValueError, match="text path"):
        compare_scalar_fields("/tmp/a\u202e.h5", right, "/fields/scalar/p")
    with pytest.raises(ValueError, match="block budget"):
        compare_scalar_fields(
            left, right, "/fields/scalar/p", block_bytes=HostileIndex()
        )

    bidi_left = _h5(tmp_path / "c.h5", [1.0, 2.0, 3.0], units="Pa\u202e")
    bidi_right = _h5(tmp_path / "d.h5", [1.0, 2.0, 3.0], units="Pa\u202e")
    with pytest.raises(IncompatibleSimulations, match="units"):
        compare_scalar_fields(bidi_left, bidi_right, "/fields/scalar/p")

    # Legitimate subclasses are normalised to exact types, not rejected.
    class Label(str):
        pass

    report = compare_scalar_fields(left, right, Label("/fields/scalar/p"))
    assert type(report.field) is str
    assert type(report.units) is str

    with pytest.raises(ValueError, match="comparison report"):
        ComparisonReport(
            field="/fields/scalar/p\u202e",
            units="Pa",
            cells=3,
            mesh_sha256="ab",
            time=None,
            l2_difference=0.0,
            rms_difference=0.0,
            linf_difference=0.0,
            relative_l2_difference=None,
            compared_points=3,
            nonfinite=0,
        )
    with pytest.raises(ValueError, match="comparison report"):
        ComparisonReport(
            field="/fields/scalar/p",
            units="Pa",
            cells=-1,
            mesh_sha256="ab",
            time=float("nan"),
            l2_difference=-1.0,
            rms_difference=float("inf"),
            linf_difference=0.0,
            relative_l2_difference=None,
            compared_points=3,
            nonfinite=0,
            certificate="yes",
        )
