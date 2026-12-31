"""Fail-closed validation for the TH-03 three-grid pressure campaign.

The campaign writes solver evidence (case, log, campaign.json); invalid
controls, pre-existing artifacts or malformed solver output must never
truncate existing files, follow symlinks, emit non-strict JSON or crash
with a traceback.
"""

import json
import os
import sys
import time
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts"))

import run_th03_pressure_campaign_v5 as campaign_module
from run_th03_pressure_campaign_v5 import campaign, main

GOOD_LOG = (
    "echo 'INCOMPRESSIBLE_ITER iter=1 pressure_linear_iterations=42 "
    "pressure_relative_residual=1e-12'\n"
    "echo 'solve_steady_incompressible: pressure-correction solve did not "
    "converge (status=1, iterations=108, residual=1e-12, relative=2e-11)'\n"
    "exit 2"
)


def _solver(tmp_path: Path, body: str = GOOD_LOG, name: str = "fake.sh") -> Path:
    path = tmp_path / name
    path.write_text("#!/bin/sh\n" + body + "\n")
    path.chmod(0o755)
    return path


def test_nominal_campaign_summary_and_files_preserved(tmp_path: Path):
    solver = _solver(tmp_path)
    output = tmp_path / "result"
    summary = campaign(solver, output, 5.0, 1e-11, ("smoke",))
    assert summary["benchmark"] == "TH-03"
    assert summary["pressure_target"] == 1e-11
    assert summary["spatial_convergence"] == "NOT_AVAILABLE"
    assert summary["cf_cp_reattachment"] == "NOT_QUALIFIED"
    (result,) = summary["results"]
    assert result["grid"] == "smoke"
    assert result["cells"] == 712
    assert result["timeout"] is False
    assert result["return_code"] == 2
    assert result["inlet_eddy_viscosity_ratio"] == 0.009
    assert result["experimental_input_comparability"] == "NOT_COMPARABLE"
    assert result["last_pressure_failure"] == {
        "iterations": 108,
        "absolute_residual": 1e-12,
        "relative_residual": 2e-11,
    }
    assert result["last_accepted_pressure_iteration"] == {
        "outer_iteration": 1,
        "linear_iterations": 42,
        "relative_residual": 1e-12,
    }
    assert result["physical_qualification"] == "NOT_QUALIFIED"
    assert result["log"] == "smoke.log"
    on_disk = json.loads((output / "campaign.json").read_text())
    assert on_disk == summary
    assert "iterations=108" in (output / "smoke.log").read_text()
    assert (output / "th03_smoke.cfdx.h5").is_file()
    assert (output / "out_smoke").is_dir()


def test_list_grids_str_paths_and_solver_symlink_accepted(tmp_path: Path):
    solver = _solver(tmp_path)
    link = tmp_path / "solver_link"
    link.symlink_to(solver)
    summary = campaign(str(link), str(tmp_path / "result"), 5, 1e-11, ["smoke"])
    assert summary["results"][0]["return_code"] == 2


def test_bare_solver_name_resolved_via_path(tmp_path: Path, monkeypatch):
    _solver(tmp_path)
    monkeypatch.setenv("PATH", str(tmp_path))
    summary = campaign("fake.sh", tmp_path / "result", 5.0, 1e-11, ("smoke",))
    assert summary["results"][0]["return_code"] == 2


@pytest.mark.parametrize(
    "timeout", [True, float("nan"), float("inf"), 0.0, -1.0, 86400.1, "5", None]
)
def test_invalid_timeout_rejected_before_any_output(tmp_path: Path, timeout):
    solver = _solver(tmp_path)
    output = tmp_path / "result"
    with pytest.raises(ValueError, match="timeout"):
        campaign(solver, output, timeout, 1e-11, ("smoke",))
    assert not output.exists()


@pytest.mark.parametrize(
    "tolerance", [True, float("nan"), float("inf"), 0.0, -1e-11, 1.1, "1e-11", None]
)
def test_invalid_tolerance_rejected_before_any_output(tmp_path: Path, tolerance):
    solver = _solver(tmp_path)
    output = tmp_path / "result"
    with pytest.raises(ValueError, match="tolerance"):
        campaign(solver, output, 5.0, tolerance, ("smoke",))
    assert not output.exists()


class _GridStr(str):
    pass


@pytest.mark.parametrize(
    "grids",
    [
        (),
        ("smoke", "smoke"),
        ("SMOKE",),
        ("smoke", "bogus"),
        (_GridStr("smoke"),),
        "smoke",
        None,
        (1,),
    ],
)
def test_invalid_grids_rejected_before_any_output(tmp_path: Path, grids):
    solver = _solver(tmp_path)
    output = tmp_path / "result"
    with pytest.raises(ValueError, match="grid"):
        campaign(solver, output, 5.0, 1e-11, grids)
    assert not output.exists()


@pytest.mark.parametrize("kind", ["missing", "directory", "not_executable", "fifo"])
def test_invalid_solver_rejected_before_any_output(tmp_path: Path, kind: str):
    if kind == "missing":
        solver = tmp_path / "nope"
    elif kind == "directory":
        solver = tmp_path
    elif kind == "not_executable":
        solver = tmp_path / "plain.sh"
        solver.write_text("#!/bin/sh\nexit 0\n")
        solver.chmod(0o644)
    else:
        solver = tmp_path / "fifo"
        os.mkfifo(solver)
    output = tmp_path / "result"
    with pytest.raises(ValueError, match="solver"):
        campaign(solver, output, 5.0, 1e-11, ("smoke",))
    assert not output.exists()


@pytest.mark.parametrize("kind", ["file", "fifo", "symlink_dir", "dangling_symlink"])
def test_invalid_output_rejected(tmp_path: Path, kind: str):
    solver = _solver(tmp_path)
    output = tmp_path / "result"
    if kind == "file":
        output.write_text("evidence")
    elif kind == "fifo":
        os.mkfifo(output)
    elif kind == "symlink_dir":
        target = tmp_path / "elsewhere"
        target.mkdir()
        output.symlink_to(target, target_is_directory=True)
    else:
        output.symlink_to(tmp_path / "nowhere")
    with pytest.raises(ValueError, match="output"):
        campaign(solver, output, 5.0, 1e-11, ("smoke",))
    if kind == "file":
        assert output.read_text() == "evidence"
    if kind == "symlink_dir":
        assert list((tmp_path / "elsewhere").iterdir()) == []


@pytest.mark.parametrize(
    "artifact", ["campaign.json", "smoke.log", "th03_smoke.cfdx.h5", "out_smoke"]
)
def test_preexisting_artifact_refused_and_preserved(tmp_path: Path, artifact: str):
    solver = _solver(tmp_path)
    output = tmp_path / "result"
    output.mkdir()
    victim = tmp_path / "victim.txt"
    victim.write_text("VICTIM")
    planted = output / artifact
    if artifact == "out_smoke":
        planted.symlink_to(tmp_path, target_is_directory=True)
    elif artifact == "campaign.json":
        os.link(victim, planted)
    else:
        planted.symlink_to(victim)
    with pytest.raises(ValueError, match="already exists"):
        campaign(solver, output, 5.0, 1e-11, ("smoke",))
    assert victim.read_text() == "VICTIM"
    # Nothing else was created: the refusal happens before any write.
    assert [p.name for p in output.iterdir()] == [artifact]


def test_second_grid_artifact_blocks_before_first_grid_writes(tmp_path: Path):
    solver = _solver(tmp_path)
    output = tmp_path / "result"
    output.mkdir()
    (output / "coarse.log").write_text("previous evidence")
    with pytest.raises(ValueError, match="already exists"):
        campaign(solver, output, 5.0, 1e-11, ("smoke", "coarse"))
    assert [p.name for p in output.iterdir()] == ["coarse.log"]
    assert (output / "coarse.log").read_text() == "previous evidence"


def test_existing_output_dir_with_unrelated_file_accepted(tmp_path: Path):
    solver = _solver(tmp_path)
    output = tmp_path / "result"
    output.mkdir()
    (output / "notes.txt").write_text("keep me")
    summary = campaign(solver, output, 5.0, 1e-11, ("smoke",))
    assert summary["results"][0]["return_code"] == 2
    assert (output / "notes.txt").read_text() == "keep me"


@pytest.mark.parametrize(
    "line",
    [
        "pressure-correction solve did not converge iterations=1, residual=1e999, relative=2e-11",
        "pressure-correction solve did not converge iterations=1, residual=1.2.3, relative=2e-11",
        "pressure-correction solve did not converge iterations=1, residual=+, relative=2e-11",
        "pressure-correction solve did not converge iterations=1, residual=nan, relative=2e-11",
        "pressure-correction solve did not converge iterations=1, residual=-1e-12, relative=2e-11",
        "pressure-correction solve did not converge iterations=1, residual=1e-12, relative=inf",
        "pressure-correction solve did not converge iterations="
        + "9" * 5000
        + ", residual=1e-12, relative=2e-11",
        "INCOMPRESSIBLE_ITER iter=1 pressure_linear_iterations=42 pressure_relative_residual=1e999",
        "INCOMPRESSIBLE_ITER iter=1 pressure_linear_iterations=42 pressure_relative_residual=-1e-12",
        "INCOMPRESSIBLE_ITER iter=99999999999 pressure_linear_iterations=42 pressure_relative_residual=1e-12",
    ],
)
def test_malformed_solver_numbers_fail_closed(tmp_path: Path, line: str):
    solver = _solver(tmp_path, f"echo '{line}'")
    output = tmp_path / "result"
    with pytest.raises(ValueError, match="solver log"):
        campaign(solver, output, 5.0, 1e-11, ("smoke",))
    # The raw log is preserved as evidence, but no summary is emitted.
    assert line[:40] in (output / "smoke.log").read_text()
    assert not (output / "campaign.json").exists()


def test_invalid_utf8_solver_output_does_not_crash(tmp_path: Path):
    solver = _solver(tmp_path, "printf '\\377\\376 bad bytes\\n'\nexit 3")
    output = tmp_path / "result"
    summary = campaign(solver, output, 5.0, 1e-11, ("smoke",))
    assert summary["results"][0]["return_code"] == 3
    assert "bad bytes" in (output / "smoke.log").read_text()


def test_oversized_solver_log_is_capped_and_refused(tmp_path: Path, monkeypatch):
    monkeypatch.setattr(campaign_module, "MAX_LOG_BYTES", 4096)
    solver = _solver(
        tmp_path,
        "i=0; while [ $i -lt 2000 ]; do echo "
        "'0123456789012345678901234567890123456789'; i=$((i+1)); done",
    )
    output = tmp_path / "result"
    with pytest.raises(ValueError, match="log"):
        campaign(solver, output, 30.0, 1e-11, ("smoke",))
    assert (output / "smoke.log").stat().st_size <= 4096
    assert not (output / "campaign.json").exists()


def test_timeout_kills_whole_solver_process_group(tmp_path: Path):
    marker = tmp_path / "grandchild_ran"
    solver = _solver(
        tmp_path,
        f"(sleep 0.6; touch {marker}) &\necho partial\nsleep 5",
    )
    output = tmp_path / "result"
    summary = campaign(solver, output, 0.2, 1e-11, ("smoke",))
    result = summary["results"][0]
    assert result["timeout"] is True
    assert result["return_code"] is None
    assert "partial" in (output / "smoke.log").read_text()
    time.sleep(0.9)
    assert not marker.exists()


def test_malformed_input_contract_refused_before_solver(tmp_path: Path, monkeypatch):
    marker = tmp_path / "solver_ran"
    solver = _solver(tmp_path, f"touch {marker}")
    monkeypatch.setattr(
        campaign_module, "audit_input_contract", lambda case: {"mesh_status": "OK"}
    )
    with pytest.raises(ValueError, match="input contract"):
        campaign(solver, tmp_path / "result", 5.0, 1e-11, ("smoke",))
    assert not marker.exists()


def test_failed_geometry_refused_before_solver(tmp_path: Path, monkeypatch):
    marker = tmp_path / "solver_ran"
    solver = _solver(tmp_path, f"touch {marker}")
    contract = {
        "mesh_status": "FAIL_GEOMETRY",
        "checks": {"six_block_domain_bounding_box": False},
        "physics": {"inlet_nut_over_nu": 0.009},
        "experimental_comparability": "NOT_COMPARABLE",
    }
    monkeypatch.setattr(campaign_module, "audit_input_contract", lambda case: contract)
    with pytest.raises(ValueError, match="geometry"):
        campaign(solver, tmp_path / "result", 5.0, 1e-11, ("smoke",))
    assert not marker.exists()


def test_main_nominal_returns_two_and_prints_summary(tmp_path: Path, capsys):
    solver = _solver(tmp_path)
    output = tmp_path / "result"
    code = main(
        [
            "--solver",
            str(solver),
            "--output",
            str(output),
            "--timeout",
            "5",
            "--pressure-tolerance",
            "1e-11",
            "--grids",
            "smoke",
        ]
    )
    assert code == 2  # never physically qualified, as before
    printed = json.loads(capsys.readouterr().out)
    assert printed["results"][0]["return_code"] == 2
    assert printed["cf_cp_reattachment"] == "NOT_QUALIFIED"


@pytest.mark.parametrize(
    "extra",
    [
        ["--pressure-tolerance", "nan"],
        ["--pressure-tolerance", "inf"],
        ["--pressure-tolerance", "1_0"],
        ["--pressure-tolerance", "2"],
        ["--timeout", "1_0"],
        ["--timeout", "nan"],
        ["--timeout", "-5"],
        ["--timeout", "86401"],
        ["--grids", "smoke", "smoke"],
    ],
)
def test_main_invalid_controls_exit_two_without_traceback(
    tmp_path: Path, capsys, extra
):
    solver = _solver(tmp_path)
    output = tmp_path / "result"
    argv = ["--solver", str(solver), "--output", str(output)]
    if "--grids" not in extra:
        argv += ["--grids", "smoke"]
    code = main(argv + extra)
    assert code == 2
    captured = capsys.readouterr()
    assert "Traceback" not in captured.err
    assert not output.exists()


def test_main_missing_solver_exit_two_without_traceback(tmp_path: Path, capsys):
    output = tmp_path / "result"
    code = main(
        [
            "--solver",
            str(tmp_path / "nope"),
            "--output",
            str(output),
            "--grids",
            "smoke",
        ]
    )
    assert code == 2
    assert "Traceback" not in capsys.readouterr().err
    assert not output.exists()
