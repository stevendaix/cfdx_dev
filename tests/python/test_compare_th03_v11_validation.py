"""Fail-closed validation for the TH-03 v11 dimensionless-SST A/B.

The comparison writes solver evidence (cases, logs, results.json);
invalid controls, pre-existing artifacts or malformed solver output
must never truncate existing files, follow symlinks, emit non-strict
JSON or crash with a traceback.
"""

import json
import os
import sys
import time
from pathlib import Path

import h5py
import pytest

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts"))

import compare_th03_v11 as compare_module

run = compare_module.run
main = getattr(compare_module, "main", None)

GOOD_LOG = (
    "echo 'pressure-correction solve did not converge "
    "(status=1, iterations=108, residual=1e-12, relative=2e-11)'\n"
    "echo 'SST update rejected: iterations=100, "
    "k_residual=1.5e-9, omega_residual=2.5e-9'\n"
    'echo "diag=$CFDX_SST_DIAGNOSTICS"\n'
    "exit 3"
)


def _solver(tmp_path: Path, body: str = GOOD_LOG, name: str = "fake.sh") -> Path:
    path = tmp_path / name
    path.write_text("#!/bin/sh\n" + body + "\n")
    path.chmod(0o755)
    return path


def test_nominal_variants_keys_and_settings_preserved(tmp_path: Path):
    solver = _solver(tmp_path)
    output = tmp_path / "result"
    results = run(solver, output, 5, 2, 100)
    assert [r["variant"] for r in results] == [
        "legacy_diagnostic",
        "relative_diagnostic",
        "relative_strict_pressure",
    ]
    assert [r["pressure_target"] for r in results] == [1e-9, 1e-9, 1e-11]
    assert [r["dimensionless_sst"] for r in results] == [False, True, True]
    for result in results:
        assert result["sst_inner_budget"] == 100
        assert result["return_code"] == 3
        assert result["timeout"] is False
        assert result["last_pressure_relative_failure"] == 2e-11
        assert result["last_sst_failure"] == {
            "inner_iterations": 100,
            "k_raw_residual": 1.5e-9,
            "omega_raw_residual": 2.5e-9,
        }
        assert result["physical_validation"] == "NOT_QUALIFIED"
        assert result["cf_cp_xr"] is None
        label = result["variant"]
        assert "diag=1" in (output / f"{label}.log").read_text()
        assert (output / f"out_{label}").is_dir()
        with h5py.File(output / f"{label}.cfdx.h5", "r") as handle:
            setup = json.loads(handle.attrs["case_setup_json"])
        settings = setup["numerics"]["raw_settings"]
        assert settings["sst_transport_max_iterations"] == "100"
        assert settings["sst_picard_damping"] == "0.2"
        assert settings["pressure_face_interpolation"] == "projected"
        expected_mode = "true" if result["dimensionless_sst"] else "false"
        assert settings["sst_scale_aware_convergence"] == expected_mode
    on_disk = json.loads(
        (output / "results.json").read_text(),
        parse_constant=lambda token: (_ for _ in ()).throw(ValueError(token)),
    )
    assert on_disk == results


@pytest.mark.parametrize(
    "timeout", [True, 0, -1, 86400.1, float("nan"), float("inf"), "5", None, 10**18]
)
def test_invalid_timeout_rejected_before_any_output(tmp_path: Path, timeout):
    output = tmp_path / "result"
    with pytest.raises(ValueError, match="timeout"):
        run(_solver(tmp_path), output, timeout, 2, 100)
    assert not output.exists()


@pytest.mark.parametrize("iterations", [True, 0, -3, 100_001, 2.0, "2", None, 10**12])
def test_invalid_iterations_rejected_before_any_output(tmp_path: Path, iterations):
    output = tmp_path / "result"
    with pytest.raises(ValueError, match="iterations"):
        run(_solver(tmp_path), output, 5, iterations, 100)
    assert not output.exists()


@pytest.mark.parametrize("inner", [True, 0, 9, -1, 2001, 100.0, "100", None, 10**12])
def test_invalid_inner_budget_rejected_before_any_output(tmp_path: Path, inner):
    output = tmp_path / "result"
    with pytest.raises(ValueError, match="inner"):
        run(_solver(tmp_path), output, 5, 2, inner)
    assert not output.exists()


@pytest.mark.parametrize("kind", ["missing", "directory", "nonexec", "fifo"])
def test_invalid_solver_rejected_before_any_output(tmp_path: Path, kind: str):
    if kind == "missing":
        solver = tmp_path / "nope"
    elif kind == "directory":
        solver = tmp_path
    elif kind == "nonexec":
        solver = tmp_path / "fake.sh"
        solver.write_text("#!/bin/sh\necho hi\n")
        solver.chmod(0o644)
    else:
        solver = tmp_path / "fake.fifo"
        os.mkfifo(solver)
    output = tmp_path / "result"
    with pytest.raises(ValueError, match="solver"):
        run(solver, output, 5, 2, 100)
    assert not output.exists()


def test_output_symlink_and_file_refused(tmp_path: Path):
    solver = _solver(tmp_path)
    target = tmp_path / "elsewhere"
    target.mkdir()
    link = tmp_path / "out_link"
    link.symlink_to(target, target_is_directory=True)
    with pytest.raises(ValueError, match="output"):
        run(solver, link, 5, 2, 100)
    assert list(target.iterdir()) == []
    plain = tmp_path / "plain"
    plain.write_text("x")
    with pytest.raises(ValueError, match="output"):
        run(solver, plain, 5, 2, 100)


@pytest.mark.parametrize(
    "artifact",
    [
        "legacy_diagnostic.cfdx.h5",
        "legacy_diagnostic.log",
        "relative_diagnostic.log",
        "out_relative_diagnostic",
        "results.json",
    ],
)
def test_preexisting_artifact_refused_before_any_write(tmp_path: Path, artifact: str):
    solver = _solver(tmp_path)
    output = tmp_path / "result"
    output.mkdir()
    victim = tmp_path / "victim.txt"
    victim.write_text("PRECIOUS\n")
    planted = output / artifact
    if artifact.startswith("out_"):
        planted.symlink_to(tmp_path, target_is_directory=True)
    else:
        planted.symlink_to(victim)
    with pytest.raises(ValueError, match="already exists"):
        run(solver, output, 5, 2, 100)
    assert victim.read_text() == "PRECIOUS\n"
    assert [p.name for p in output.iterdir()] == [artifact]


def test_rerun_and_hardlinked_results_refused(tmp_path: Path):
    solver = _solver(tmp_path, "echo ok")
    output = tmp_path / "result"
    run(solver, output, 5, 2, 100)
    before = (output / "results.json").read_bytes()
    with pytest.raises(ValueError, match="already exists"):
        run(solver, output, 5, 2, 100)
    assert (output / "results.json").read_bytes() == before

    output2 = tmp_path / "result2"
    output2.mkdir()
    victim = tmp_path / "victim.txt"
    victim.write_text("PRECIOUS\n")
    os.link(victim, output2 / "results.json")
    with pytest.raises(ValueError, match="already exists"):
        run(solver, output2, 5, 2, 100)
    assert victim.read_text() == "PRECIOUS\n"


BAD_LOGS = [
    "echo 'pressure-correction solve did not converge x relative=1e999)'",
    "echo 'pressure-correction solve did not converge x relative=-1.5)'",
    "echo 'pressure-correction solve did not converge x relative=1e)'",
    "echo 'pressure-correction solve did not converge x relative=abc)'",
    "echo 'pressure-correction solve did not converge x relative=nan)'",
    "echo 'SST update rejected: iterations=5, k_residual=-2.0, omega_residual=3.0'",
    "echo 'SST update rejected: iterations=5, k_residual=1e999, omega_residual=3.0'",
    "echo 'SST update rejected: iterations=abc, k_residual=1.0, omega_residual=3.0'",
    (
        "echo 'SST update rejected: iterations=99999999999, "
        "k_residual=1.0, omega_residual=3.0'"
    ),
    "echo 'SST update rejected: iterations=" + "9" * 5000 + ", "
    "k_residual=1.0, omega_residual=3.0'",
]


@pytest.mark.parametrize("body", BAD_LOGS)
def test_malformed_solver_record_refused_log_kept(tmp_path: Path, body: str):
    solver = _solver(tmp_path, body)
    output = tmp_path / "result"
    with pytest.raises(ValueError, match="solver log"):
        run(solver, output, 5, 2, 100)
    assert (output / "legacy_diagnostic.log").is_file()
    assert not (output / "results.json").exists()


def test_non_utf8_solver_output_decoded_lossily(tmp_path: Path):
    solver = _solver(tmp_path, "printf 'bad \\377 bytes\\n'")
    results = run(solver, tmp_path / "result", 5, 2, 100)
    assert results[0]["return_code"] == 0
    assert "bad" in (tmp_path / "result" / "legacy_diagnostic.log").read_text()


def test_capped_solver_log_refused(tmp_path: Path, monkeypatch):
    monkeypatch.setattr(compare_module, "MAX_LOG_BYTES", 1024)
    solver = _solver(tmp_path, "head -c 100000 /dev/zero | tr '\\0' x")
    output = tmp_path / "result"
    with pytest.raises(ValueError, match="exceeds"):
        run(solver, output, 5, 2, 100)
    assert (output / "legacy_diagnostic.log").stat().st_size <= 1024
    assert not (output / "results.json").exists()


def test_timeout_kills_whole_process_group(tmp_path: Path):
    marker = tmp_path / "orphan_marker"
    body = f"(sleep 2; echo orphan > {marker}) & sleep 30"
    solver = _solver(tmp_path, body)
    results = run(solver, tmp_path / "result", 1, 2, 100)
    assert all(r["timeout"] is True and r["return_code"] is None for r in results)
    time.sleep(3)
    assert not marker.exists()


@pytest.mark.parametrize(
    "setup",
    [
        "not json",
        '{"numerics": {"raw_settings": {"a": 1}}}',
        '{"numerics": {}}',
        '{"numerics": {"raw_settings": {}}, "numerics": {"raw_settings": {}}}',
        '{"numerics": {"raw_settings": {"a": NaN}}}',
        "[]",
    ],
)
def test_tampered_case_setup_refused(tmp_path: Path, monkeypatch, setup: str):
    def fake_write_case(path, mesh, **kwargs):
        with h5py.File(path, "w") as handle:
            handle.attrs["case_setup_json"] = setup

    monkeypatch.setattr(compare_module, "write_case", fake_write_case)
    monkeypatch.setattr(compare_module, "make_structured_mesh", lambda resolution: {})
    with pytest.raises(ValueError, match="case setup"):
        run(_solver(tmp_path, "echo ok"), tmp_path / "result", 5, 2, 100)


def test_cli_nominal_and_clean_errors(tmp_path: Path, capsys):
    assert main is not None, "CLI must expose main(argv) -> int"
    solver = _solver(tmp_path, "echo ok")
    output = tmp_path / "result"
    code = main(["--solver", str(solver), "--output", str(output), "--timeout", "5"])
    assert code == 0
    printed = json.loads(capsys.readouterr().out)
    assert printed[0]["physical_validation"] == "NOT_QUALIFIED"

    for extra in (
        ["--timeout", "1_0"],
        ["--iterations", "1_0"],
        ["--sst-inner-budget", "1_00"],
        ["--timeout", "-5"],
        ["--timeout", "999999999999999999999"],
        ["--iterations", "0"],
        ["--sst-inner-budget", "9"],
    ):
        code = main(
            [
                "--solver",
                str(solver),
                "--output",
                str(tmp_path / "other"),
                *extra,
            ]
        )
        captured = capsys.readouterr()
        assert code == 2
        assert "Traceback" not in captured.err
        assert not (tmp_path / "other").exists()

    code = main(
        ["--solver", str(tmp_path / "missing"), "--output", str(tmp_path / "x")]
    )
    assert code == 2
    assert "Traceback" not in capsys.readouterr().err
    assert not (tmp_path / "x").exists()
