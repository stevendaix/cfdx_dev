"""The generated BFS geometry and SST field BCs must survive Python -> HDF5."""

from __future__ import annotations

import json
import sys
from pathlib import Path

import h5py
import pytest

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from scripts import generate_th03_bfs_case as bfs
from scripts import generate_th03_openfoam_blockmesh as native_bfs
from scripts import run_cfdx_coupled_campaign as coupled_campaign
from scripts import run_thermohydraulic_cases as campaign


def test_bfs_mesh_has_complete_sst_scalar_boundary_contract(tmp_path: Path) -> None:
    path = tmp_path / "bfs.cfdx.h5"
    result = bfs.write_case(path, n_up=4, n_down=12, ny=10, step_cells=2)
    assert result["cells"] == (4 + 12) * 10 - 4 * 2
    assert result["physical_qualification"] == "NOT_QUALIFIED"
    with h5py.File(path) as h5:
        assert int(h5.attrs["n_cells"]) == result["cells"]
        setup = json.loads(h5.attrs["case_setup_json"])
        patches = {p["patch_name"]: p for p in setup["boundary_conditions"]}
        for name, patch in patches.items():
            scalars = {s["field"]: s["type"] for s in patch["sst_scalar_conditions"]}
            assert set(scalars) == {"k", "omega"}, name
            if name == "inlet":
                assert scalars == {"k": "fixed_value", "omega": "fixed_value"}
            elif name in ("outlet", "front", "back"):
                assert scalars == {"k": "zero_gradient", "omega": "zero_gradient"}
            else:
                assert scalars == {"k": "wall_k_zero", "omega": "wall_omega_sst"}


def test_benchmark_input_does_not_silently_accept_debug_bfs(tmp_path: Path) -> None:
    path = tmp_path / "bfs.cfdx.h5"
    result = bfs.write_case(path)
    with pytest.raises(
        campaign.CampaignError, match="benchmark_case/scenario provenance"
    ):
        campaign.validate_native_case_physics(
            path, "TH-03", "Re_h_37500", "RANS_SST", result["cells"]
        )
    # Falsifying labels in JSON cannot establish physical validation either;
    # only the preflight input-contract is tested here, never a PASS.


def test_mesh_generation_rejects_nonmatching_step_height() -> None:
    with pytest.raises(ValueError, match="step resolution"):
        bfs.make_mesh(n_up=4, n_down=12, ny=10, step_cells=5)


def test_bfs_generators_reject_nonfinite_or_nonpositive_step_height() -> None:
    for height in (float("nan"), float("inf"), float("-inf"), 0.0, -0.0127):
        with pytest.raises(ValueError, match="invalid step resolution"):
            bfs.make_mesh(4, 12, 10, 2, height=height)
        with pytest.raises(ValueError, match="step height must be finite and positive"):
            bfs.make_setup(height, reynolds=36000.0, velocity=1.0)


def test_synthetic_bfs_inlet_profile_matches_two_wall_channel(tmp_path: Path) -> None:
    import numpy as np

    height = 0.0127
    velocity = 12.0
    path = tmp_path / "inlet.csv"
    bfs.make_bl_profile_csv(path, height, velocity)
    values = np.loadtxt(path, delimiter=",", skiprows=1)
    y, u = values[:, 0], values[:, 1]
    assert y[0] == pytest.approx(height)
    assert y[-1] == pytest.approx(8.0 * height)
    assert u[0] == pytest.approx(0.0, abs=1e-12)
    assert u[-1] == pytest.approx(0.0, abs=1e-12)
    assert u[len(u) // 2] == pytest.approx(velocity)
    assert np.all(np.diff(u[: len(u) // 2 + 1]) >= 0.0)
    assert np.all(np.diff(u[len(u) // 2 :]) <= 0.0)
    assert np.all(np.isfinite(values))
    assert np.allclose(u, u[::-1], rtol=0.0, atol=1e-10)
    with pytest.raises(ValueError, match="profile height"):
        bfs.make_bl_profile_csv(path, float("inf"), velocity)


def test_tanh_wall_mesh_refines_both_sides_of_step_without_shifting_step() -> None:
    import numpy as np

    uniform = bfs.make_mesh(4, 16, 40, 16, 0.0127)
    refined = bfs.make_mesh(4, 16, 40, 16, 0.0127, wall_stretch=3.6)
    y0 = np.unique(uniform["points"][:, 1])
    y1 = np.unique(refined["points"][:, 1])
    assert len(y0) == len(y1) == 41
    assert any(abs(y - 0.0127) < 1e-12 for y in y1)
    assert y1[1] < y0[1] / 4
    assert y1[17] - y1[16] < (y0[17] - y0[16]) / 4
    assert np.min(np.diff(y1)) > 0
    assert refined["n_cells"] == uniform["n_cells"]


def test_wall_mesh_rejects_inadmissible_grading() -> None:
    import pytest

    with pytest.raises(ValueError, match="wall stretching"):
        bfs.make_mesh(4, 16, 10, 2, wall_stretch=4)
    with pytest.raises(ValueError, match="invalid"):
        bfs.make_mesh(4, 16, 40, 16, wall_stretch=100)


def test_sst_v41_two_cycle_rescue_is_explicit_bfs_variant(tmp_path: Path) -> None:
    baseline = tmp_path / "baseline.cfdx.h5"
    rescued = tmp_path / "rescued.cfdx.h5"
    bfs.write_case(baseline, n_up=4, n_down=12, ny=10, step_cells=2)
    bfs.write_case(rescued, n_up=4, n_down=12, ny=10, step_cells=2)

    coupled_campaign.apply_bfs_variant_settings(baseline, "simple")
    coupled_campaign.apply_bfs_variant_settings(rescued, "simple_v41_two_cycle")

    with h5py.File(baseline) as h5:
        baseline_setup = json.loads(h5.attrs["case_setup_json"])
        assert (
            "sst_two_cycle_rescue_v41_experimental"
            not in baseline_setup["numerics"]["raw_settings"]
        )
    with h5py.File(rescued) as h5:
        setup = json.loads(h5.attrs["case_setup_json"])
        assert (
            setup["numerics"]["raw_settings"]["sst_two_cycle_rescue_v41_experimental"]
            == "true"
        )
    with h5py.File(baseline) as base_h5, h5py.File(rescued) as rescued_h5:
        assert base_h5.attrs["topology_hash"] == rescued_h5.attrs["topology_hash"]
        assert base_h5.attrs["geometry_hash"] == rescued_h5.attrs["geometry_hash"]


def test_native_uniform_fields_use_source_not_surrogate(tmp_path: Path) -> None:
    fields = tmp_path / "0.orig"
    fields.mkdir()
    for field, initial, inlet in (
        ("U", "uniform (1e-8 0 0)", "uniform (44.2 0 0)"),
        ("k", "uniform 0.00109", "$internalField"),
        ("omega", "uniform 181728", "$internalField"),
    ):
        (fields / field).write_text(
            f"internalField {initial};\n"
            f"boundaryField {{ inlet {{ type fixedValue; value {inlet}; }} }}\n"
        )
    source = native_bfs.read_native_initial_fields(tmp_path)
    assert source["initial_velocity"] == 1e-8
    assert source["initial_omega"] == source["inlet_omega"] == 181728
    assert set(source["sha256"]) == {"U", "k", "omega"}
    setup = native_bfs.make_case_setup(
        100,
        0.25,
        0.1,
        initial_velocity=source["initial_velocity"],
        inlet_omega=source["inlet_omega"],
        initial_omega=source["initial_omega"],
    )
    assert setup.initial_condition.velocity_vector == [1e-8, 0.0, 0.0]
    assert setup.initial_condition.scalar_fields["omega"] == 181728
    (fields / "omega").write_text(
        "internalField uniform 181728;\n"
        "boundaryField { inlet { type zeroGradient; } }\n"
    )
    with pytest.raises(ValueError, match="fixedValue inlet"):
        native_bfs.read_native_initial_fields(tmp_path)
