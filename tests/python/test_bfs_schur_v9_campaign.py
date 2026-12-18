"""BFS six-Schur software gate, selection and physically unqualified status."""

from __future__ import annotations

import importlib.util
import json
import sys
from pathlib import Path
from types import SimpleNamespace

import h5py
import pytest

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts"))
sys.path.insert(0, str(ROOT / "src/cfdx/python"))
from generate_th03_bfs_case import write_case
from qualify_bfs_schur_evidence import strict_load, validate_bfs_evidence

spec = importlib.util.spec_from_file_location(
    "bfs_v9_campaign", ROOT / "scripts/run_cfdx_coupled_campaign.py"
)
assert spec and spec.loader
campaign = importlib.util.module_from_spec(spec)
spec.loader.exec_module(campaign)


def _args(tmp_path):
    return SimpleNamespace(
        build=tmp_path / "build",
        meshes=tmp_path / "meshes",
        out=tmp_path / "out",
        only="bfs",
        models=[],
        n9_models=[],
        levels=[],
        iterations=10,
        bfs_variants=list(campaign.BFS_VARIANTS),
        wall_timeout=None,
    )


def test_six_schur_plus_block_preconditioners_have_real_bfs_commands(tmp_path):
    variants = list(campaign.BFS_VARIANTS)
    args = _args(tmp_path)
    commands = list(campaign.build_commands(args))
    assert len(commands) == len(variants) + 1  # quick smoke remains separate
    assert {t for t, _, _ in commands if t in {"bfs_" + v for v in variants}} == {
        "bfs_" + v for v in variants
    }
    fingerprints = set()
    selections = set()
    for tag, cmd, _ in commands:
        if not tag.removeprefix("bfs_") in campaign.BFS_VARIANTS:
            continue
        assert cmd[1] == "--mesh"
        assert cmd[-6:] == [
            "--experimental-sst",
            "--benchmark-export",
            "--momentum-budget-csv",
            "momentum_budget.csv",
            "--momentum-budget-every",
            "5",
        ]
        assert cmd[cmd.index("--iterations") + 1] == "10"
        with h5py.File(cmd[2]) as h5:
            fingerprints.add((h5.attrs["topology_hash"], h5.attrs["geometry_hash"]))
            setup = json.loads(h5.attrs["case_setup_json"])
            assert setup["numerics"]["max_iterations"] == 10  # not clipped to 250
            assert (
                setup["numerics"]["raw_settings"]["v8_global_nonlinear_residual"]
                == "true"
            )
            entries = setup["numerics"]["selection"]["entries"]
            # A variant is numerically distinct when either its selection
            # entries or its controlled under-relaxation A/B differs. The
            # damped SIMPLE variant shares the segregated selection with
            # SIMPLE and differs only through numerics.under_relaxation_*.
            selections.add(
                (
                    tuple((e["family"], e["configuration_key"]) for e in entries),
                    setup["numerics"].get("under_relaxation_momentum"),
                    setup["numerics"].get("under_relaxation_pressure"),
                    tuple(sorted(setup["numerics"].get("raw_settings", {}).items())),
                )
            )
    assert len(fingerprints) == 1  # identical geometry, not just same cell count
    assert len(selections) == len(variants)
    assert {x[1] for item in selections for x in item[0] if x[0] == "schur"} == {
        f"schur.{name}" for name in campaign.SCHUR_MODELS
    }


@pytest.mark.parametrize(
    "algorithm,schur,pc",
    [
        ("coupled", "pcd", "braess_sarazin"),
        ("simple", "pcd", None),
        ("coupled", "not_schur", "mgr"),
        ("coupled", "pcd", "native_amg"),
        ("coupled", None, "auto"),
    ],
)
def test_incompatible_selections_rejected_before_h5_write(
    tmp_path, algorithm, schur, pc
):
    path = tmp_path / "must_not_exist.h5"
    with pytest.raises(ValueError):
        write_case(path, algorithm=algorithm, schur=schur, preconditioner=pc)
    assert not path.exists()


def _evidence(schur="pcd", pc="pcd"):
    v8 = {
        "evaluated": True,
        "algorithm": "coupled",
        "schur": schur,
        "momentum_global_relative": 1e-12,
        "momentum_max_active_component_relative": 1e-12,
        "momentum_component_relative": [1e-12, 1e-12, 0.0],
        "continuity": 1e-12,
        "k": 1e-12,
        "omega": 1e-12,
        "eddy_viscosity_closure": 1e-12,
        "merit": 1e-12,
        "sst": True,
        "sst_transport_committed": True,
        "bounded": True,
        "all_finite": True,
        "converged": True,
    }
    summary = {"format": "CFDX-EXECUTION", "process_exit_code": 0, "converged": True}
    history = {
        "format": "CFDX-CONVERGENCE",
        "converged": True,
        "iterations": 1,
        "linear_plan": {
            "schur_resolved": True,
            "requested_schur": schur,
            "resolved_schur": schur,
            "coupled": {"resolved": True, "krylov": "fgmres", "preconditioner": pc},
        },
        "history": [
            {
                "iteration": 1,
                "high_order_fraction": 1.0,
                "full_order_eligible": True,
                "mass_normalized_imbalance": 1e-12,
                "global_nonlinear_v8": v8,
            }
        ],
    }
    return summary, history


def _write(tmp_path, pair):
    summary, history = pair
    (tmp_path / "execution.json").write_text(json.dumps(summary))
    (tmp_path / "convergence.json").write_text(json.dumps(history))


def _gate(tmp_path):
    return validate_bfs_evidence(
        tmp_path, 0, algorithm="coupled", schur="pcd", preconditioner="pcd"
    )


def test_strict_realized_plan_and_v8_gate_never_promote_physics(tmp_path):
    _write(tmp_path, _evidence())
    got = _gate(tmp_path)
    assert got["execution_proven"] and got["nonlinear_v8_proven"]
    assert got["physical_validation"] != "PASS"
    assert got["measured_reattachment_x_over_h"] is None
    assert got["actual_schur"] == "pcd"
    assert got["actual_preconditioner"] == "pcd"


@pytest.mark.parametrize(
    "mutate",
    [
        lambda s, h: h.pop("linear_plan"),
        lambda s, h: h["linear_plan"]["coupled"].update(preconditioner="mgr"),
        lambda s, h: h["linear_plan"].update(resolved_schur="lsc"),
        lambda s, h: h["history"][-1].pop("global_nonlinear_v8"),
        lambda s, h: h["history"][-1]["global_nonlinear_v8"].update(k=None),
        lambda s, h: h["history"][-1]["global_nonlinear_v8"].update(
            sst_transport_committed=False
        ),
        lambda s, h: h["history"][-1]["global_nonlinear_v8"].update(merit=float("nan")),
        lambda s, h: h["history"][-1].update(high_order_fraction=0.6),
        lambda s, h: s.update(converged=False),
    ],
)
def test_no_missing_mismatched_or_nonfinite_evidence_can_pass(tmp_path, mutate):
    pair = _evidence()
    mutate(*pair)
    _write(tmp_path, pair)
    assert not _gate(tmp_path)["nonlinear_v8_proven"]


def test_duplicate_json_keys_are_not_tolerated(tmp_path):
    path = tmp_path / "duplicates.json"
    path.write_text('{"converged": true, "converged": true}')
    with pytest.raises(ValueError, match="duplicate"):
        strict_load(path)


def test_execution_status_not_proven_from_just_exit_zero(tmp_path):
    assert not _gate(tmp_path)["nonlinear_v8_proven"]


def test_imported_reference_candidate_keeps_boundary_and_field_datasets(tmp_path):
    from generate_th03_bfs_case import reconfigure_bfs_reference_case

    source = tmp_path / "reference.h5"
    write_case(
        source,
        n_up=5,
        n_down=20,
        ny=12,
        step_cells=3,
        algorithm="simple",
        iterations=12,
    )
    output = tmp_path / "variant.h5"
    result = reconfigure_bfs_reference_case(
        source,
        output,
        algorithm="coupled",
        schur="lsc",
        preconditioner="coupled_block_schur",
        iterations=23,
    )
    assert result["physical_qualification"] == "NOT_QUALIFIED"
    assert result["input_kind"] == "EXTERNAL_BFS_REFERENCE_CANDIDATE"
    with h5py.File(source) as before, h5py.File(output) as after:
        for key in before:
            assert (before[key][()] == after[key][()]).all()
        assert before.attrs["geometry_hash"] == after.attrs["geometry_hash"]
        assert before.attrs["topology_hash"] == after.attrs["topology_hash"]
        a = json.loads(before.attrs["case_setup_json"])
        b = json.loads(after.attrs["case_setup_json"])
        assert a["boundary_conditions"] == b["boundary_conditions"]
        assert a["initial_condition"] == b["initial_condition"]
        assert a["materials"] == b["materials"]
        entries = b["numerics"]["selection"]["entries"]
        assert any(e["configuration_key"] == "schur.lsc" for e in entries)
        assert any(
            e["configuration_key"] == "preconditioner.coupled_block_schur"
            for e in entries
        )
        assert b["numerics"]["max_iterations"] == 23


def test_case_sha_input_and_numerical_selection_are_checked(tmp_path):
    from hashlib import sha256

    case_path = tmp_path / "bfs.h5"
    write_case(case_path, algorithm="coupled", schur="pcd", preconditioner="pcd")
    _write(tmp_path, _evidence())
    digest = sha256(case_path.read_bytes()).hexdigest()
    kw = {
        "algorithm": "coupled",
        "schur": "pcd",
        "preconditioner": "pcd",
        "case_path": case_path,
        "case_sha256": digest,
    }
    result = validate_bfs_evidence(tmp_path, 0, **kw)
    assert result["nonlinear_v8_proven"]
    assert "case_sha256_mesh_and_numerics_verified" in result["checks"]
    assert not validate_bfs_evidence(tmp_path, 0, **{**kw, "case_sha256": "fake"})[
        "nonlinear_v8_proven"
    ]
    assert not validate_bfs_evidence(tmp_path, 0, **{**kw, "preconditioner": "mgr"})[
        "nonlinear_v8_proven"
    ]


def test_upwind_cannot_pass_second_order_gate_even_with_v8_certificate(tmp_path):
    from hashlib import sha256

    case_path = tmp_path / "upwind.h5"
    write_case(case_path, algorithm="coupled", schur="pcd", preconditioner="pcd")
    with h5py.File(case_path, "r+") as h5:
        setup = json.loads(h5.attrs["case_setup_json"])
        for entry in setup["numerics"]["selection"]["entries"]:
            if entry["family"] == "convection":
                entry["configuration_key"] = "numerics.convection.upwind"
        h5.attrs["case_setup_json"] = json.dumps(setup)
    _write(tmp_path, _evidence())
    gate = validate_bfs_evidence(
        tmp_path,
        0,
        algorithm="coupled",
        schur="pcd",
        preconditioner="pcd",
        case_path=case_path,
        case_sha256=sha256(case_path.read_bytes()).hexdigest(),
    )
    assert not gate["nonlinear_v8_proven"]
    assert "case_second_order_convection_not_selected" in gate["defects"]


def test_invalid_segregated_resolved_plan_is_fail_closed(tmp_path):
    summary, history = _evidence()
    v8 = history["history"][0]["global_nonlinear_v8"]
    v8["algorithm"] = "simple"
    v8["schur"] = None
    history["linear_plan"] = {"coupled": None}
    _write(tmp_path, (summary, history))
    result = validate_bfs_evidence(
        tmp_path, 0, algorithm="simple", schur=None, preconditioner=None
    )
    assert result["nonlinear_v8_proven"]
    history["linear_plan"]["coupled"] = {"resolved": True}
    _write(tmp_path, (summary, history))
    result = validate_bfs_evidence(
        tmp_path, 0, algorithm="simple", schur=None, preconditioner=None
    )
    assert not result["nonlinear_v8_proven"]


def test_missing_execution_keeps_native_case_contract_defects(tmp_path):
    from hashlib import sha256

    case = tmp_path / "first_order.cfdx.h5"
    write_case(case, algorithm="simple")
    with h5py.File(case, "r+") as data:
        setup = json.loads(data.attrs["case_setup_json"])
        numerics = setup["numerics"]
        for item in numerics["selection"]["entries"]:
            if item["family"] == "convection":
                item["configuration_key"] = "numerics.convection.upwind"
        del numerics["raw_settings"]["v7_post_sst_momentum_gate"]
        del numerics["raw_settings"]["v8_global_nonlinear_residual"]
        del data.attrs["case_setup_json"]
        data.attrs["case_setup_json"] = json.dumps(setup)

    report = validate_bfs_evidence(
        tmp_path,
        137,
        algorithm="simple",
        schur=None,
        preconditioner=None,
        case_path=case,
        case_sha256=sha256(case.read_bytes()).hexdigest(),
    )
    assert not report["execution_proven"]
    assert not report["nonlinear_v8_proven"]
    assert {
        "case_second_order_convection_not_selected",
        "case_v8_certificate_not_requested",
        "case_post_sst_momentum_gate_not_requested",
    } <= set(report["defects"])
    assert any(item.startswith("evidence_file_invalid:") for item in report["defects"])


def test_bfs_ctest_cannot_succeed_with_empty_registry(tmp_path):
    import shutil
    import subprocess

    if not shutil.which("ctest"):
        pytest.skip("CTest unavailable")
    args = _args(tmp_path)
    args.bfs_variants = ["simple"]
    args.build.mkdir(parents=True)
    tag, cmd, env = list(campaign.build_commands(args))[-1]
    assert tag == "bfs_test_bfs_quick"
    registry = args.build / "CTestTestfile.cmake"
    for name in ("", "test_bfs_quick_other", "test_bfs_quick"):
        registry.write_text(f'add_test({name} "cmake" "-E" "true")\n' if name else "")
        result = subprocess.run(
            cmd, check=False, env=env, capture_output=True, text=True
        )
        assert (result.returncode == 0) == (name == "test_bfs_quick"), result.stdout


def test_bfs_local_leak_cannot_hide_behind_global_balance(tmp_path):
    from qualify_bfs_schur_evidence import audit_bfs_mass

    root = tmp_path / "benchmark_observables"
    root.mkdir()
    path = root / "mass_conservation.json"
    faces = root / "face_fluxes.csv"
    report = {
        "format": "CFDX-THERMOHYDRAULIC-CONSERVATION",
        "schema_version": 1,
        "cells": 3,
        "faces": 5,
        "boundary_faces": 3,
        "global_mass_imbalance_relative": 0.0,
        "maximum_cell_mass_imbalance_relative": 0.0,
    }
    path.write_text(json.dumps(report))
    assert not audit_bfs_mass(tmp_path)["passed"]
    prefix = "face_id,owner,neighbour,mass_flux_kg_s\n0,0,-1,-100\n1,0,1,99\n2,1,-1,99\n3,2,-1,1\n"
    faces.write_text(prefix + "4,0,2,1\n")
    assert audit_bfs_mass(tmp_path)["passed"]
    faces.write_text(prefix + "4,0,2,0.5\n")
    assert "disagree" in audit_bfs_mass(tmp_path)["error"]
    report["maximum_cell_mass_imbalance_relative"] = 1 / 3
    path.write_text(json.dumps(report))
    gate = audit_bfs_mass(tmp_path)
    assert not gate["passed"]
    assert gate["global_relative"] == 0
    assert gate["worst_relative"]["cell"] == 2
    assert gate["worst_absolute"]["cell"] == 0
    for bad in ("", "4,0,2,nan", "3,0,2,1", "4,0,3,1", "4,0,0,1"):
        faces.write_text(prefix + bad)
        assert "error" in audit_bfs_mass(tmp_path)


def test_pressure_ablation_is_opt_in_and_changes_only_the_face_step(tmp_path):
    args = _args(tmp_path)
    args.bfs_variants = ["simple", "simple_v18_jacobian", "simple_v19_full_flux"]
    assert set(args.bfs_variants[1:]).isdisjoint(campaign.DEFAULT_BFS_VARIANTS)
    cases = []
    for _, cmd, _ in campaign.build_commands(args):
        if "--mesh" in cmd:
            with h5py.File(cmd[2]) as h5:
                cases.append(json.loads(h5.attrs["case_setup_json"]))
    base, jacobian, full = cases
    assert full["numerics"]["raw_settings"].pop("v19_full_pressure_flux_step") == "true"
    assert full == jacobian
    assert (
        jacobian["numerics"]["raw_settings"].pop("v18_sparse_flux_pressure_jacobian")
        == "true"
    )
    assert jacobian == base


def test_native_v19_conserves_before_sst_converges(tmp_path):
    """The short witness is a conservation regression, never a TH03 pass."""
    import os

    solver = os.environ.get("CFDX_PRODUCTION_SOLVER")
    if not solver:
        pytest.skip("set CFDX_PRODUCTION_SOLVER to run the native BFS witness")
    binary = Path(solver).resolve()
    assert binary.is_file()
    args = _args(tmp_path)
    args.build = binary.parent
    args.iterations = 3
    args.bfs_variants = ["simple_v19_full_flux"]
    args.out.mkdir()
    tag, cmd, env = next(campaign.build_commands(args))
    cmd[0] = str(binary)
    record = campaign.execute(tag, cmd, env, args.out, wall_timeout=120)
    assert record["pressure_flux_runtime_trace"]["verified"], record
    assert record["bfs_mass_gate"]["passed"], record
    run = Path(cmd[cmd.index("--output-dir") + 1])
    history = strict_load(run / "convergence.json")["history"]
    assert len(history) == args.iterations
    # A three-step diagnostic does not establish joint convergence.
    if not history[-1]["global_nonlinear_v8"]["converged"]:
        assert not record["bfs_v8_gate"]["nonlinear_v8_proven"]
        assert record["execution"] != "EXIT_ZERO"


@pytest.mark.parametrize("limit,expected", [(1, 1), (8, 8), (100, 10)])
def test_provisional_bootstrap_respects_transport_limit(tmp_path, limit, expected):
    import os
    import re
    import subprocess

    solver = os.environ.get("CFDX_PRODUCTION_SOLVER")
    if not solver:
        pytest.skip("set CFDX_PRODUCTION_SOLVER for native SST budget checks")
    case = tmp_path / "budget.cfdx.h5"
    write_case(case, iterations=1)
    with h5py.File(case, "r+") as data:
        setup = json.loads(data.attrs["case_setup_json"])
        setup["numerics"]["raw_settings"].update(
            sst_transport_max_iterations=str(limit),
            sst_frozen_blending_sweeps="1",
            sst_outer_provisional="enabled",
        )
        data.attrs["case_setup_json"] = json.dumps(setup)
    run = subprocess.run(
        [
            solver,
            "--mesh",
            str(case),
            "--experimental-sst",
            "--iterations",
            "1",
            "--output-dir",
            str(tmp_path / "run"),
        ],
        env={**os.environ, "CFDX_BFS_STAGE_TRACE": "1"},
        capture_output=True,
        text=True,
        timeout=90,
        check=False,
    )
    assert run.returncode == 1, run.stderr[-1200:]
    matches = re.findall(r"phase=SST_TRANSPORT_END .*?iterations=(\d+)", run.stderr)
    assert matches == [str(expected)]
    assert f"phase=SST_TRANSPORT_BEGIN budget={expected} " in run.stderr
    assert "stage=bootstrap requested=10 frozen_sweeps=1" in run.stderr
    assert strict_load(tmp_path / "run" / "execution.json")["converged"] is False


@pytest.mark.parametrize("restart", ["0", "1025", "24.1", " 40", "-1"])
def test_coupled_restart_rejects_invalid_input(tmp_path, restart):
    import os
    import subprocess

    solver = os.environ.get("CFDX_PRODUCTION_SOLVER")
    if not solver:
        pytest.skip("set CFDX_PRODUCTION_SOLVER for native restart checks")
    case = tmp_path / "restart.cfdx.h5"
    write_case(
        case, iterations=1, algorithm="coupled", schur="pcd", preconditioner="auto"
    )
    with h5py.File(case, "r+") as data:
        setup = json.loads(data.attrs["case_setup_json"])
        setup["numerics"]["raw_settings"]["coupled_gmres_restart"] = restart
        data.attrs["case_setup_json"] = json.dumps(setup)
    run = subprocess.run(
        [
            solver,
            "--mesh",
            str(case),
            "--experimental-sst",
            "--iterations",
            "1",
            "--output-dir",
            str(tmp_path / "run"),
        ],
        capture_output=True,
        text=True,
        timeout=60,
        check=False,
    )
    assert run.returncode != 0
    assert "coupled_gmres_restart must be an integer" in run.stderr


def test_pcd_restart_variants_modify_only_explicit_auxiliary_options(tmp_path):
    args = _args(tmp_path)
    variants = campaign.PCD_RESTART_EXPERIMENTS
    assert set(variants).isdisjoint(campaign.DEFAULT_BFS_VARIANTS)
    args.bfs_variants = ["pcd_auto", "pcd_pcd", "pcd_amg", *variants]
    cases = {}
    for tag, cmd, _ in campaign.build_commands(args):
        if "--mesh" in cmd:
            with h5py.File(cmd[2]) as data:
                cases[tag.removeprefix("bfs_")] = json.loads(
                    data.attrs["case_setup_json"]
                )
    for name, changes in variants.items():
        raw = cases[name]["numerics"]["raw_settings"]
        for key, value in changes.items():
            assert raw.pop(key) == value
        base = campaign.COUPLED_OUTER_BASES.get(name, "pcd_auto")
        if base == "pcd_commutator_inflow_384":
            base = "pcd_auto"
        assert cases[name] == cases[base]


def test_coupled_outer_experiments_are_opt_in_and_controlled(tmp_path):
    args = _args(tmp_path)
    variants = campaign.COUPLED_OUTER_EXPERIMENTS
    assert set(variants).isdisjoint(campaign.DEFAULT_BFS_VARIANTS)
    args.bfs_variants = list(
        dict.fromkeys([*campaign.COUPLED_OUTER_BASES.values(), *variants])
    )
    cases = {}
    for tag, cmd, _ in campaign.build_commands(args):
        if "--mesh" in cmd:
            with h5py.File(cmd[2]) as data:
                cases[tag.removeprefix("bfs_")] = json.loads(
                    data.attrs["case_setup_json"]
                )
    for name, changes in variants.items():
        raw = cases[name]["numerics"]["raw_settings"]
        for key, value in changes.items():
            assert raw.pop(key) == value
        base = campaign.COUPLED_OUTER_BASES[name]
        # Explicit PCD preconditioners add the same auxiliary changes as auto.
        for key, value in campaign.PCD_RESTART_EXPERIMENTS.get(base, {}).items():
            assert raw[key] == value
        for key, value in campaign.PCD_RESTART_EXPERIMENTS.get(name, {}).items():
            if key not in changes and key not in campaign.PCD_RESTART_EXPERIMENTS.get(
                base, {}
            ):
                assert raw.pop(key) == value
        assert cases[name] == cases[base]


def test_coupled_outer_trace_rejects_missing_or_wrong_settings():
    settings = campaign.COUPLED_OUTER_EXPERIMENTS["pcd_commutator_beta05"]
    sweep = "BFS_PHASE_V10 iteration=1 phase=SST_TRANSPORT_BEGIN budget=10 target=1e-08 stage=bootstrap requested=10 frozen_sweeps=1\n"
    step = (
        "COUPLED_CARRIER_STEP_V43 iteration=1 retry=0 beta=0.5 "
        "linear_candidate_certified=1 updated_linear_solution_certified=0 "
        "flux_rederived_from_trial_state=1 physical_qualified=0\n"
    )
    audit = campaign.audit_outer_experiment_trace
    assert audit(step + sweep, settings)["verified"]
    assert not audit(sweep, settings)["verified"]
    assert not audit(step, settings)["verified"]
    assert not audit(step.replace("beta=0.5", "beta=0.25") + sweep, settings)[
        "verified"
    ]
    assert not audit(step + sweep + sweep.replace("sweeps=1", "sweeps=200"), settings)[
        "verified"
    ]
    assert not audit(step + sweep + sweep.replace(" frozen_sweeps=1", ""), settings)[
        "verified"
    ]
    control = campaign.COUPLED_OUTER_EXPERIMENTS["block_local_frozen1"]
    assert audit(sweep, control)["verified"]
    assert not audit(step + sweep, control)["verified"]


def test_simplec_full_pressure_changes_only_its_declared_settings(tmp_path):
    args = _args(tmp_path)
    args.bfs_variants = ["simplec", "simplec_full_pressure"]
    assert args.bfs_variants[1] not in campaign.DEFAULT_BFS_VARIANTS
    cases = {}
    for tag, cmd, _ in campaign.build_commands(args):
        if "--mesh" in cmd:
            with h5py.File(cmd[2]) as data:
                cases[tag.removeprefix("bfs_")] = json.loads(
                    data.attrs["case_setup_json"]
                )
    candidate = cases["simplec_full_pressure"]["numerics"]
    control = cases["simplec"]["numerics"]
    for key, value in campaign.SEGREGATED_RELAXATION_EXPERIMENTS[
        "simplec_full_pressure"
    ].items():
        assert candidate[key] == value
        candidate[key] = control[key]
    assert candidate["raw_settings"].pop("sst_frozen_blending_sweeps") == "1"
    assert cases["simplec_full_pressure"] == cases["simplec"]


def test_hilo_sst_cli_checkpoint_and_restart(tmp_path):
    import os
    import subprocess

    solver = os.environ.get("CFDX_PRODUCTION_SOLVER")
    if not solver:
        pytest.skip("set CFDX_PRODUCTION_SOLVER for native DAT6 restart checks")
    case = tmp_path / "hilo.cfdx.h5"
    write_case(case, iterations=10)
    with h5py.File(case, "r+") as data:
        setup = json.loads(data.attrs["case_setup_json"])
        setup["numerics"]["raw_settings"].update(
            v18_sparse_flux_pressure_jacobian="true",
            v19_full_pressure_flux_step="true",
            pressure_high_low_production="true",
            sst_bootstrap_iterations="1",
            sst_transport_loose_iterations="1",
            sst_frozen_blending_sweeps="1",
        )
        data.attrs["case_setup_json"] = json.dumps(setup)

    def run(name, iterations, restart=None):
        output = tmp_path / name
        command = [
            solver,
            "--mesh",
            str(case),
            "--experimental-sst",
            "--iterations",
            str(iterations),
            "--output-dir",
            str(output),
        ]
        if restart:
            command.extend(["--restart", str(restart)])
        result = subprocess.run(
            command, capture_output=True, text=True, timeout=90, check=False
        )
        assert result.returncode == 1, result.stderr[-2500:]
        checkpoint = output / "restart.dat"
        contents = checkpoint.read_text().splitlines()
        assert contents[0] == "CFDX-DAT 6"
        assert contents[5].startswith("topology ")
        assert "field p_low 1" in contents
        assert "field mdot 1" in contents
        assert "field k 1" in contents and "field omega 1" in contents
        return checkpoint, contents

    first, _ = run("first", 1)
    _, uninterrupted = run("full", 2)
    _, resumed = run("resumed", 1, restart=first)
    # The per-run iteration counter is intentionally relative. Compare all
    # serialized physical fields, including the low half and exact face flux.
    assert uninterrupted[:2] == resumed[:2]
    assert uninterrupted[3:] == resumed[3:]


def test_hilo_cli_rejected_first_state_does_not_publish_legacy_dat(tmp_path):
    import os
    import subprocess

    solver = os.environ.get("CFDX_PRODUCTION_SOLVER")
    if not solver:
        pytest.skip("set CFDX_PRODUCTION_SOLVER for native DAT6 failure checks")
    case = tmp_path / "reject.cfdx.h5"
    write_case(case, iterations=1)
    with h5py.File(case, "r+") as data:
        setup = json.loads(data.attrs["case_setup_json"])
        setup["numerics"]["raw_settings"].update(
            v18_sparse_flux_pressure_jacobian="true",
            v19_full_pressure_flux_step="true",
            pressure_high_low_production="true",
            # Deliberately unreachable tolerance to exercise rejected state.
            pressure_linear_tolerance="1e-300",
            pressure_linear_max_iterations="1",
        )
        data.attrs["case_setup_json"] = json.dumps(setup)
    output = tmp_path / "run"
    process = subprocess.run(
        [
            solver,
            "--mesh",
            str(case),
            "--experimental-sst",
            "--iterations",
            "1",
            "--output-dir",
            str(output),
        ],
        capture_output=True,
        text=True,
        timeout=90,
        check=False,
    )
    assert process.returncode != 0
    assert not (output / "restart.dat").exists()
    assert not strict_load(output / "execution.json")["artifacts"]["restart_dat"]


@pytest.mark.parametrize("backend", ["umfpack", "native_multifrontal"])
def test_pcd_direct_kp_capture_preserves_nested_certificate(tmp_path, backend):
    """Both optional direct Kp paths preserve the independent RHS certificate."""
    import os
    import re
    import struct
    import subprocess

    solver = os.environ.get("CFDX_PRODUCTION_SOLVER")
    if not solver:
        pytest.skip("set CFDX_PRODUCTION_SOLVER for native PCD replay checks")
    iterations = 2 if backend == "native_multifrontal" else 1
    case = tmp_path / "direct.cfdx.h5"
    write_case(
        case,
        iterations=iterations,
        algorithm="coupled",
        schur="pcd",
        preconditioner="auto",
    )
    with h5py.File(case, "r+") as data:
        setup = json.loads(data.attrs["case_setup_json"])
        setup["numerics"]["raw_settings"].update(
            campaign.PCD_RESTART_EXPERIMENTS["pcd_commutator_inflow_384"]
        )
        setup["numerics"]["raw_settings"].update(
            campaign.COUPLED_OUTER_EXPERIMENTS["pcd_commutator_beta05"]
        )
        setup["numerics"]["raw_settings"][f"pcd_kp_direct_{backend}_experimental"] = (
            "true"
        )
        data.attrs["case_setup_json"] = json.dumps(setup)
    command = [
        solver,
        "--mesh",
        str(case),
        "--experimental-sst",
        "--iterations",
        str(iterations),
        "--output-dir",
        str(tmp_path / "run"),
    ]
    env = {
        **os.environ,
        "CFDX_BFS_PCD_INNER_TRACE": "1",
        "CFDX_BFS_STAGE_TRACE": "1",
        "CFDX_COUPLED_LINEAR_TOL": "1e-13",
        "CFDX_PCD_KP_CAPTURE_PREFIX": str(tmp_path / "kp"),
    }
    run = subprocess.run(
        command, env=env, capture_output=True, text=True, timeout=90, check=False
    )
    if backend == "umfpack" and "direct Kp requires CFDX_WITH_UMFPACK" in run.stderr:
        assert run.returncode != 0
        assert not list(tmp_path.glob("kp_rhs*.cfp"))
        return
    assert run.returncode == 1, run.stderr[-2500:]
    matches = [
        dict(re.findall(r"(\w+)=([^\s]+)", line))
        for line in run.stderr.splitlines()
        if line.startswith("COUPLED_NESTED_PCD_KP ")
    ]
    assert len(matches) >= 3, run.stderr[-2500:]
    assert all(
        m["direct_umfpack"] == ("1" if backend == "umfpack" else "0")
        and m.get("direct_native_multifrontal", "0")
        == ("1" if backend == "native_multifrontal" else "0")
        and m["status"] == "0"
        and m["accepted"] == "1"
        and float(m["effective_tolerance"]) == 1e-10
        and float(m["independent_true_relative_rhs"]) <= 1e-10
        for m in matches
    )
    if backend == "native_multifrontal":
        assert all(
            m["native_kp_refusal"] == "none"
            and float(m["native_kp_forward_bound"]) <= 1e-8
            and float(m["native_kp_residual_upper"]) <= 1e-10
            and m["native_kp_symbolic_builds"] == "1"
            and int(m["native_kp_front_payload_peak_bytes"]) > 0
            and float(m["native_kp_certificate_us"]) > 0
            for m in matches
        )
        outer_begin = "BFS_PHASE_V10 iteration=2 phase=COUPLED_LINEAR_BEGIN"
        assert outer_begin in run.stderr, run.stderr[-2500:]
        outer_log = run.stderr.split(outer_begin, 1)[1]
        assert any(
            "native_kp_reused_symbolic=1" in line
            for line in outer_log.splitlines()
            if line.startswith("COUPLED_NESTED_PCD_KP ")
        ), outer_log[-2500:]
    captures = sorted(tmp_path.glob("kp_rhs*.cfp"))
    assert [p.name for p in captures] == [f"kp_rhs{i}.cfp" for i in range(1, 4)]
    for path in captures:
        payload = path.read_bytes()
        assert payload[:8] == b"CFDXFP01"
        rows, nnz = struct.unpack_from("<QQ", payload, 8)
        offset = 24 + 4 * (rows + 1 + nnz) + 8 * nnz
        rhs = struct.unpack_from(f"<{rows}d", payload, offset)
        # Unlike V38, these are actual nonzero operands of Kp^{-1}.
        assert any(value != 0.0 for value in rhs)
    assert not strict_load(tmp_path / "run" / "execution.json")["converged"]


@pytest.mark.parametrize("backend", ["umfpack", "native_multifrontal"])
def test_pcd_direct_kp_rejects_legacy_action(tmp_path, backend):
    import os
    import subprocess

    solver = os.environ.get("CFDX_PRODUCTION_SOLVER")
    if not solver:
        pytest.skip("set CFDX_PRODUCTION_SOLVER for native PCD validation")
    case = tmp_path / "legacy.cfdx.h5"
    write_case(
        case, iterations=1, algorithm="coupled", schur="pcd", preconditioner="auto"
    )
    with h5py.File(case, "r+") as data:
        setup = json.loads(data.attrs["case_setup_json"])
        setup["numerics"]["raw_settings"][f"pcd_kp_direct_{backend}_experimental"] = (
            "true"
        )
        data.attrs["case_setup_json"] = json.dumps(setup)
    result = subprocess.run(
        [
            solver,
            "--mesh",
            str(case),
            "--experimental-sst",
            "--output-dir",
            str(tmp_path / "run"),
        ],
        capture_output=True,
        text=True,
        timeout=30,
        check=False,
    )
    assert result.returncode != 0
    assert "direct Kp requires COUPLED/PCD with a commutator action" in result.stderr
