"""Fail-closed validation for the BFS first-blocker diagnostic (v10).

Forged or coerced evidence must be refused, never reinterpreted: phase
markers are the six exact producer records anchored at line start, failure
messages are the exact producer cores (bare, after the production-solver
error prefix, or as a nonlinear-retry reason), numbers are canonical and
bounded, and a campaign record cannot claim proof with a truthy non-bool.
"""

from __future__ import annotations

import json
import os
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts"))
from diagnose_bfs_failure_v10 import classify_log, diagnose_campaign, main

COUPLED_FAILURE = (
    "solve_steady_incompressible: coupled momentum-continuity solve did not "
    "converge (status=2, iterations=52, residual=1.248193e-02, "
    "relative=1.055851e-02)"
)
PRESSURE_FAILURE = (
    "solve_steady_incompressible: pressure-correction solve did not converge "
    "(status=1, iterations=100, residual=1.0000000000000000e-13, "
    "relative=4.0000000000000000e-11)"
)
SST_FAILURE = (
    "solve_steady_incompressible: SST update rejected: coupled SST "
    "production iterate rejected and fully rolled back: SST transport did "
    "not satisfy convergence and finite-state gates (iterations=100, "
    "converged=0, k_residual=0.001, omega_residual=2, k_floor_events=0, "
    "omega_floor_events=3, nonfinite_bound_events=0)"
)
SST_GATE = "solve_steady_incompressible: SST residual/boundedness gate failed"
POST_SST = "post-SST physical momentum residual growth: retry full U/p/SST step"
INCOMPRESSIBLE = (
    "INCOMPRESSIBLE_ITER iter=3 momentum_residual_rhs_relative=0.5 "
    "momentum_residual_reference_relative=0.25 momentum_residual_raw=10 "
    "momentum_rhs_scale=20 momentum_residual_reference=40 "
    "momentum_active_component_residual_max=0.5 "
    "momentum_rhs_scale_components=(1,2,3) "
    "momentum_rhs_relative_components=(0.1,0.2,0.3) "
    "continuity_normalized=1e-06 velocity_change_inf=0.01 "
    "pressure_change_inf=0.02 alpha_u=0.7 alpha_p=0.3 "
    "pressure_linear_iterations=12 pressure_relative_residual=1e-08 "
    "momentum_linear_iterations=0 flux_velocity_mismatch_linf=1e-09 "
    "worst_momentum_cell=42 worst_momentum_patch=lowerWall "
    "high_order_fraction=0.5 full_order_eligible=1"
)


def failed(content: str) -> dict:
    return classify_log(content, execution="FAILED", exit_code=2)


# --- nominal producer evidence stays nominal -------------------------------


@pytest.mark.parametrize(
    "line,phase",
    [
        (
            "BFS_PHASE_V10 iteration=1 phase=COUPLED_LINEAR_BEGIN",
            "COUPLED_LINEAR_BEGIN",
        ),
        (
            (
                "BFS_PHASE_V10 iteration=1 phase=COUPLED_LINEAR_END status=0 "
                "iterations=10 true_relative=1e-08 actual_krylov=fgmres "
                "actual_preconditioner=coupled_block_schur resolved_schur=block_local"
            ),
            "COUPLED_LINEAR_END",
        ),
        (
            "BFS_PHASE_V10 iteration=2 corrector=0 phase=PRESSURE_LINEAR_BEGIN",
            "PRESSURE_LINEAR_BEGIN",
        ),
        (
            (
                "BFS_PHASE_V10 iteration=2 corrector=1 phase=PRESSURE_LINEAR_END "
                "status=1 iterations=100 true_relative=0.01"
            ),
            "PRESSURE_LINEAR_END",
        ),
        (
            (
                "BFS_PHASE_V10 iteration=3 phase=SST_TRANSPORT_BEGIN budget=100 "
                "target=1e-06"
            ),
            "SST_TRANSPORT_BEGIN",
        ),
        (
            (
                "BFS_PHASE_V10 iteration=3 phase=SST_TRANSPORT_END committed=1 "
                "converged=1 iterations=40 k_residual=1e-07 omega_residual=2e-07 "
                "k_floor_events=0 omega_floor_events=0"
            ),
            "SST_TRANSPORT_END",
        ),
    ],
)
def test_nominal_phase_forms(line, phase):
    record = classify_log(line + "\n", execution="TIMEOUT_INCOMPLETE", exit_code=None)
    assert record["last_observed_phase"] == phase
    assert record["phase_marker_count"] == 1
    assert record["proof_status"] == "NOT_QUALIFIED"


@pytest.mark.parametrize(
    "core,blocker",
    [
        (COUPLED_FAILURE, "KRYLOV_SCHUR"),
        (PRESSURE_FAILURE, "PRESSURE"),
        (SST_FAILURE, "SST"),
        (SST_GATE, "GLOBAL_U_P_K_OMEGA"),
        (POST_SST, "GLOBAL_U_P_K_OMEGA"),
    ],
)
@pytest.mark.parametrize(
    "wrap",
    [
        "{core}",
        "CFDX production solver error: {core}",
        "CFDX nonlinear iteration 4 rejected; retry=1 reason={core}",
        (
            "CFDX nonlinear iteration 4 rejected; retry=1 alpha_u=0.35 "
            "alpha_p=0.15 reason={core}"
        ),
    ],
)
def test_nominal_failure_cores(core, blocker, wrap):
    record = failed(wrap.format(core=core) + "\n")
    assert record["first_blocker"] == blocker
    assert record["first_failure_message"] in core


def test_first_event_wins_over_documentary_text():
    log = (
        "note: the global nonlinear monitor is documented here\n"
        + SST_GATE
        + "\n"
        + COUPLED_FAILURE
        + "\n"
    )
    assert failed(log)["first_blocker"] == "GLOBAL_U_P_K_OMEGA"


def test_incompressible_iter_anchored():
    assert failed(INCOMPRESSIBLE + "\n")["first_blocker"] == (
        "POST_MOMENTUM_NOT_CERTIFIED"
    )


def test_exit_zero_without_failure():
    record = classify_log("", execution="EXIT_ZERO", exit_code=0)
    assert record["first_blocker"] == ("NO_FAILURE_REPORTED_REQUIRES_INDEPENDENT_GATE")


# --- forged / coerced log evidence is refused ------------------------------


@pytest.mark.parametrize(
    "line",
    [
        "echo BFS_PHASE_V10 iteration=1 phase=COUPLED_LINEAR_BEGIN",
        "BFS_PHASE_V10 iteration=01 phase=COUPLED_LINEAR_BEGIN",
        "BFS_PHASE_V10 iteration=+1 phase=COUPLED_LINEAR_BEGIN",
        "BFS_PHASE_V10 iteration=99999999999 phase=COUPLED_LINEAR_BEGIN",
        "BFS_PHASE_V10 iteration=0 phase=COUPLED_LINEAR_BEGIN",
        "BFS_PHASE_V10 iteration=1 phase=WHATEVER_BEGIN",
        "BFS_PHASE_V10 iteration=1 phase=COUPLED_LINEAR_BEGIN junk=1",
        "BFS_PHASE_V10 iteration=1 iteration=2 phase=COUPLED_LINEAR_BEGIN",
        "BFS_PHASE_V10 iteration=1 phase=PRESSURE_LINEAR_BEGIN",
        "BFS_PHASE_V10 iteration=1 corrector=0 phase=COUPLED_LINEAR_BEGIN",
        "BFS_PHASE_V10 iteration=1 phase=SST_TRANSPORT_BEGIN budget=0 target=1e-06",
        "BFS_PHASE_V10 iteration=1 phase=SST_TRANSPORT_BEGIN budget=100 target=-1",
        (
            "BFS_PHASE_V10 iteration=1 phase=SST_TRANSPORT_END committed=2 "
            "converged=1 iterations=1 k_residual=0 omega_residual=0 "
            "k_floor_events=0 omega_floor_events=0"
        ),
        (
            "BFS_PHASE_V10 iteration=1 phase=COUPLED_LINEAR_END status=4 "
            "iterations=1 true_relative=0.1 actual_krylov=fgmres "
            "actual_preconditioner=pcd resolved_schur=pcd"
        ),
        (
            "BFS_PHASE_V10 iteration=1 phase=COUPLED_LINEAR_END status=1 "
            "iterations=1 true_relative=0.1 actual_krylov=magic "
            "actual_preconditioner=pcd resolved_schur=pcd"
        ),
        (
            "BFS_PHASE_V10 iteration=1 phase=COUPLED_LINEAR_END status=1 "
            "iterations=1 true_relative=0.1 actual_krylov=fgmres "
            "actual_preconditioner=magic resolved_schur=pcd"
        ),
        (
            "BFS_PHASE_V10 iteration=1 phase=COUPLED_LINEAR_END status=1 "
            "iterations=1 true_relative=0.1 actual_krylov=fgmres "
            "actual_preconditioner=pcd resolved_schur=magic"
        ),
        (
            "BFS_PHASE_V10 iteration=1 phase=COUPLED_LINEAR_END status=1 "
            "iterations=1 true_relative=01 actual_krylov=fgmres "
            "actual_preconditioner=pcd resolved_schur=pcd"
        ),
    ],
)
def test_forged_phase_records_refused(line):
    with pytest.raises(ValueError):
        classify_log(line + "\n", execution="TIMEOUT_INCOMPLETE", exit_code=None)


@pytest.mark.parametrize(
    "line",
    [
        "echo " + COUPLED_FAILURE,
        COUPLED_FAILURE.replace("status=2", "status=0"),
        COUPLED_FAILURE.replace("status=2", "status=4"),
        COUPLED_FAILURE.replace("iterations=52", "iterations=052"),
        COUPLED_FAILURE.replace("residual=1.248193e-02", "residual=-1.248193e-02"),
        COUPLED_FAILURE.replace("residual=1.248193e-02", "residual=1.248193e+999"),
        COUPLED_FAILURE.replace("residual=1.248193e-02", "residual=1.248193e-999"),
        COUPLED_FAILURE.replace("residual=1.248193e-02", "residual=0.01248193"),
        PRESSURE_FAILURE.replace("residual=1.0000000000000000e-13", "residual=1e-13"),
        SST_FAILURE.replace("converged=0", "converged=2"),
        "solve_steady_incompressible: SST update rejected: ",
        "solve_steady_incompressible: SST update rejected: whatever",
        SST_GATE + " extra",
        POST_SST + " now",
        "prefix " + POST_SST,
        "CFDX nonlinear iteration 4 rejected; retry=01 reason=" + COUPLED_FAILURE,
    ],
)
def test_forged_failure_records_refused(line):
    with pytest.raises(ValueError):
        failed(line + "\n")


@pytest.mark.parametrize(
    "line",
    [
        "echo " + INCOMPRESSIBLE,
        INCOMPRESSIBLE.replace("iter=3", "iter=03"),
        INCOMPRESSIBLE.replace(" full_order_eligible=1", ""),
        INCOMPRESSIBLE + " junk=1",
        INCOMPRESSIBLE.replace("alpha_u=0.7", "alpha_u=nanx"),
    ],
)
def test_forged_incompressible_records_refused(line):
    with pytest.raises(ValueError):
        failed(line + "\n")


@pytest.mark.parametrize(
    "execution,exit_code",
    [
        ("FAILED", True),
        ("FAILED", "2"),
        ("FAILED", 2.0),
        ("FAILED", 0),
        ("FAILED", None),
        ("EXIT_ZERO", 2),
        ("EXIT_ZERO", None),
        ("TIMEOUT_INCOMPLETE", 0),
        ("NOT_RUN", 0),
        ("WHATEVER", None),
        (None, None),
        ("failed", 2),
    ],
)
def test_execution_and_exit_code_validated(execution, exit_code):
    with pytest.raises((TypeError, ValueError)):
        classify_log("", execution=execution, exit_code=exit_code)


def test_content_must_be_text():
    with pytest.raises((TypeError, ValueError)):
        classify_log(b"bytes", execution="FAILED", exit_code=2)  # type: ignore[arg-type]


# --- campaign records -------------------------------------------------------


def campaign_record(tmp_path: Path, **overrides) -> tuple[Path, Path]:
    log = tmp_path / "bfs_pcd.log"
    log.write_text(COUPLED_FAILURE + "\n", encoding="utf-8")
    case = {
        "case": "bfs_pcd",
        "log": str(log),
        "execution": "FAILED",
        "exit_code": 2,
        "wall_seconds": 12.5,
        "mesh_sha256": "a" * 64,
        "binary_sha256": "b" * 64,
        "bfs_v8_gate": {"nonlinear_v8_proven": False},
    }
    case.update(overrides)
    path = tmp_path / "campaign.json"
    path.write_text(
        json.dumps({"schema": "cfdx-full-coupled-matrix/v1", "cases": [case]}),
        encoding="utf-8",
    )
    return path, log


def test_campaign_nominal(tmp_path):
    path, _ = campaign_record(tmp_path)
    record = diagnose_campaign(path)
    (case,) = record["cases"]
    assert case["case"] == "bfs_pcd"
    assert case["nonlinear_v8_proven"] is False
    assert case["independent_observation"]["first_blocker"] == "KRYLOV_SCHUR"
    assert len(case["log_sha256"]) == 64


def test_campaign_missing_log_is_not_qualified(tmp_path):
    path, log = campaign_record(tmp_path)
    log.unlink()
    (case,) = diagnose_campaign(path)["cases"]
    assert case["independent_observation"]["first_blocker"] == "LOG_MISSING"
    assert case["log_sha256"] is None


def test_campaign_skips_non_bfs_cases(tmp_path):
    path, _ = campaign_record(tmp_path)
    data = json.loads(path.read_text(encoding="utf-8"))
    data["cases"].append({"case": "naca_pcd"})
    path.write_text(json.dumps(data), encoding="utf-8")
    assert len(diagnose_campaign(path)["cases"]) == 1


@pytest.mark.parametrize(
    "overrides",
    [
        {"case": "bfs_"},
        {"case": "bfs_PCD"},
        {"case": 7},
        {"execution": "WHATEVER"},
        {"execution": "EXIT_ZERO"},
        {"exit_code": True},
        {"exit_code": "2"},
        {"wall_seconds": -1},
        {"wall_seconds": "12"},
        {"wall_seconds": True},
        {"mesh_sha256": "A" * 64},
        {"mesh_sha256": "abc"},
        {"binary_sha256": 7},
        {"bfs_v8_gate": {"nonlinear_v8_proven": "false"}},
        {"bfs_v8_gate": {"nonlinear_v8_proven": 1}},
        {"bfs_v8_gate": {}},
        {"bfs_v8_gate": True},
        {"log": 7},
        {"log": ""},
    ],
)
def test_campaign_forged_case_refused(tmp_path, overrides):
    path, _ = campaign_record(tmp_path, **overrides)
    with pytest.raises((TypeError, ValueError)):
        diagnose_campaign(path)


@pytest.mark.parametrize(
    "text",
    [
        '{"cases": [], "cases": []}',
        '{"cases": {}}',
        '{"cases": [7]}',
        "{}",
        "[]",
        "not json",
        '{"cases": [{"case": "bfs_pcd", "wall_seconds": NaN}]}',
    ],
)
def test_campaign_forged_document_refused(tmp_path, text):
    path = tmp_path / "campaign.json"
    path.write_text(text, encoding="utf-8")
    with pytest.raises((TypeError, ValueError)):
        diagnose_campaign(path)


def test_campaign_duplicate_case_refused(tmp_path):
    path, _ = campaign_record(tmp_path)
    data = json.loads(path.read_text(encoding="utf-8"))
    data["cases"].append(dict(data["cases"][0]))
    path.write_text(json.dumps(data), encoding="utf-8")
    with pytest.raises(ValueError):
        diagnose_campaign(path)


def test_campaign_log_symlink_and_fifo_refused(tmp_path):
    path, log = campaign_record(tmp_path)
    target = tmp_path / "elsewhere.log"
    target.write_text(COUPLED_FAILURE + "\n", encoding="utf-8")
    log.unlink()
    log.symlink_to(target)
    with pytest.raises(ValueError):
        diagnose_campaign(path)
    log.unlink()
    os.mkfifo(log)
    with pytest.raises(ValueError):
        diagnose_campaign(path)


# --- main(): clean errors, non-destructive output ---------------------------


def test_main_nominal_and_proven_gate(tmp_path, capsys):
    path, _ = campaign_record(
        tmp_path,
        execution="EXIT_ZERO",
        exit_code=0,
        bfs_v8_gate={"nonlinear_v8_proven": True},
    )
    output = tmp_path / "nested" / "diagnostic.json"
    assert main(["--campaign", str(path), "--output", str(output)]) == 0
    assert json.loads(output.read_text(encoding="utf-8"))["cases"]
    assert "bfs_pcd" in capsys.readouterr().out


def test_main_unproven_returns_two_but_writes(tmp_path):
    path, _ = campaign_record(tmp_path)
    output = tmp_path / "diagnostic.json"
    assert main(["--campaign", str(path), "--output", str(output)]) == 2
    assert output.is_file()


def test_main_forged_input_creates_no_output(tmp_path, capsys):
    path, _ = campaign_record(tmp_path, bfs_v8_gate={"nonlinear_v8_proven": "true"})
    output = tmp_path / "diagnostic.json"
    assert main(["--campaign", str(path), "--output", str(output)]) == 2
    assert not output.exists()
    assert "Traceback" not in capsys.readouterr().err


def test_main_missing_arguments_is_clean(capsys):
    assert main([]) == 2
    assert "Traceback" not in capsys.readouterr().err


@pytest.mark.parametrize("protected", ["campaign", "log", "script"])
def test_main_output_never_overwrites_inputs(tmp_path, protected):
    path, log = campaign_record(tmp_path)
    output = {
        "campaign": path,
        "log": log,
        "script": ROOT / "scripts" / "diagnose_bfs_failure_v10.py",
    }[protected]
    before = output.read_bytes()
    assert main(["--campaign", str(path), "--output", str(output)]) == 2
    assert output.read_bytes() == before


def test_main_output_symlink_refused(tmp_path):
    path, _ = campaign_record(tmp_path)
    target = tmp_path / "target.json"
    target.write_text("keep", encoding="utf-8")
    output = tmp_path / "diagnostic.json"
    output.symlink_to(target)
    assert main(["--campaign", str(path), "--output", str(output)]) == 2
    assert target.read_text(encoding="utf-8") == "keep"
