"""Fail-closed validation regressions for the live BFS pressure hilo audit.

Producer shapes (``steady_incompressible_solver.h``, opt-in diagnostic at
``iter=1 corrector=0`` only): at most one Rhie-Chow bridge row, then one
faces row, then one CSR row, each with a fixed field order and
``scientific<<setprecision(16)`` doubles; or a ``SETUP_REJECTED`` /
``DIAGNOSTIC_REJECTED`` row.  Forged, duplicated, reordered or laxly spelled
rows must raise ``ValueError`` (or a clean CLI exit 2), never be silently
coerced, followed through a symlink/FIFO, or allowed to overwrite the log.
Probes that can hang on the unfixed code run in a bounded subprocess.
"""

from __future__ import annotations

import importlib.util
import json
import os
import subprocess
import sys
from pathlib import Path

import pytest

SCRIPT = (
    Path(__file__).resolve().parents[2] / "scripts/qualify_bfs_pressure_hilo_live.py"
)
spec = importlib.util.spec_from_file_location("qualify_bfs_pressure_hilo_live", SCRIPT)
assert spec and spec.loader
module = importlib.util.module_from_spec(spec)
spec.loader.exec_module(module)


def sci(value: float) -> str:
    return f"{value:.16e}"


def bridge_line(**overrides: str) -> str:
    fields = [
        ("iter", "1"),
        ("corrector", "0"),
        ("rhs_base_flux_relative", sci(1e-13)),
        ("implicit_linearized_continuity_relative", sci(1e-13)),
        ("implicit_operator_relative", sci(1e-13)),
        ("full_rc_compensated_continuity_relative", sci(2e-11)),
        ("full_rc_fp64_continuity_relative", sci(9e-10)),
        ("deferred_divergence_relative", sci(0.72)),
        ("deferred_face_l2_over_rhs", sci(1.1)),
        ("worst_deferred_face", "12"),
        ("worst_deferred_cell", "5"),
        ("worst_full_divergence_cell", "6"),
        ("worst_full_divergence_x", sci(-0.03)),
        ("worst_full_divergence_y", sci(0.011)),
        ("worst_full_divergence_z", sci(0.004)),
        ("full_rc_face_rounding_l2_over_rhs", sci(2e-10)),
        ("rhs_base_contract_pass", "1"),
        ("full_rc_qualified", "0"),
        ("pressure_state_unchanged", "1"),
    ]
    return "PRESSURE_HILO_RHIE_CHOW_BRIDGE " + " ".join(
        f"{key}={overrides.get(key, value)}" for key, value in fields
    )


def faces_line(**overrides: str) -> str:
    fields = [
        ("iter", "1"),
        ("corrector", "0"),
        ("active_faces", "40"),
        ("before_relative", sci(2e-10)),
        ("after_relative", sci(1e-13)),
        ("original_csr_after_relative", sci(2e-10)),
        ("accepted_refinements", "1"),
        ("implicit_face_converged", "1"),
        ("original_csr_converged", "0"),
        ("full_rhie_chow_qualified", "0"),
        ("original_status_unchanged", "1"),
    ]
    return "PRESSURE_HILO_FACES_LIVE " + " ".join(
        f"{key}={overrides.get(key, value)}" for key, value in fields
    )


def live_line(**overrides: str) -> str:
    fields = [
        ("iter", "1"),
        ("corrector", "0"),
        ("n", "100"),
        ("original_double_relative", sci(4e-10)),
        ("initial_split_relative", sci(4e-10)),
        ("final_split_relative", sci(1e-18)),
        ("final_fp64_relative", sci(2e-10)),
        ("accepted_refinements", "2"),
        ("algebraic_converged", "1"),
        ("physical_fv_qualified", "0"),
        ("original_status_unchanged", "1"),
    ]
    return "PRESSURE_HILO_LIVE " + " ".join(
        f"{key}={overrides.get(key, value)}" for key, value in fields
    )


def good_log() -> str:
    return f"{bridge_line()}\n{faces_line()}\n{live_line()}\n"


def test_producer_exact_log_is_accepted_as_diagnostic_only():
    report = module.parse_log("solver noise\n" + good_log())
    assert report["status"] == "DIAGNOSTIC_ONLY_NOT_QUALIFIED"
    assert report["n_observations"] == 1
    assert report["n_rhie_chow_bridge_diagnostics"] == 1
    bridge = report["comparisons"][0]["rhie_chow_bridge"]
    assert bridge["available"] and bridge["rhs_base_contract_pass"]
    assert bridge["worst_deferred_face"] == 12
    assert not report["complete_flux_gate"]


def test_unsupported_bridge_producer_shape_is_accepted():
    unsupported = (
        "PRESSURE_HILO_RHIE_CHOW_BRIDGE iter=1 corrector=0 "
        "status=UNSUPPORTED_ALGORITHM_OR_SKEW "
        "full_rc_qualified=0 pressure_state_unchanged=1"
    )
    log = f"{unsupported}\n{faces_line()}\n{live_line()}"
    report = module.parse_log(log)
    bridge = report["comparisons"][0]["rhie_chow_bridge"]
    assert bridge == {"available": False, "status": "UNSUPPORTED_ALGORITHM_OR_SKEW"}


@pytest.mark.parametrize(
    "mutate",
    [
        # Duplicate keys must not let a later spelling override an earlier
        # forged/nonfinite/qualifying one (or vice versa).
        lambda log: log.replace(
            "after_relative=" + sci(1e-13),
            "after_relative=nan after_relative=" + sci(1e-13),
        ),
        lambda log: log.replace(
            "physical_fv_qualified=0",
            "physical_fv_qualified=1 physical_fv_qualified=0",
        ),
        lambda log: log[:-1] + " extra_field=1\n",
        lambda log: log.replace(" n=100", ""),
        lambda log: log.replace(" initial_split_relative=" + sci(4e-10), ""),
        lambda log: log.replace(" active_faces=40", ""),
        lambda log: log.replace(" rhs_base_contract_pass=1", ""),
        lambda log: log.replace(" deferred_divergence_relative=" + sci(0.72), ""),
        lambda log: log.replace("iter=1 corrector=0 n=100", "corrector=0 iter=1 n=100"),
        lambda log: log.replace(
            "PRESSURE_HILO_LIVE iter", "PRESSURE_HILO_LIVE junk iter"
        ),
        lambda log: log.replace(
            "PRESSURE_HILO_FACES_LIVE iter", "PRESSURE_HILO_FACES_LIVE  iter"
        ),
        lambda log: log.replace(
            "PRESSURE_HILO_FACES_LIVE iter", "PRESSURE_HILO_FACES_LIVE\titer"
        ),
        # Non-canonical number spellings the C++ producer never emits.
        lambda log: log.replace(sci(1e-13), "1e-13", 1),
        lambda log: log.replace(sci(2e-10), "+2.0000000000000000e-10", 1),
        lambda log: log.replace("n=100", "n=1_00"),
        lambda log: log.replace("iter=1", "iter=01", 1),
        lambda log: log.replace("iter=1", "iter=١", 1),
        lambda log: log.replace(
            "worst_deferred_face=12", "worst_deferred_face=" + "9" * 40
        ),
        # Producer emits this diagnostic only at iter=1, corrector=0.
        lambda log: log.replace("iter=1", "iter=2"),
        lambda log: log.replace("corrector=0", "corrector=1"),
        # Booleans/counters outside the producer's range.
        lambda log: log.replace("rhs_base_contract_pass=1", "rhs_base_contract_pass=2"),
        lambda log: log.replace("algebraic_converged=1", "algebraic_converged=2"),
        lambda log: log.replace("accepted_refinements=2", "accepted_refinements=3"),
        lambda log: log.replace("n=100", "n=0"),
        # Spatial cell indices must exist in the n-cell operator.
        lambda log: log.replace("worst_deferred_cell=5", "worst_deferred_cell=100"),
        lambda log: log.replace(
            "worst_full_divergence_cell=6", "worst_full_divergence_cell=101"
        ),
        # Negative / nonfinite residuals in canonical spelling.
        lambda log: log.replace(sci(2e-11), sci(-2e-11)),
    ],
)
def test_forged_or_lax_rows_are_rejected(mutate):
    with pytest.raises(ValueError):
        module.parse_log(mutate(good_log()))


@pytest.mark.parametrize(
    "log",
    [
        # Duplicated observations: the producer emits at most one of each.
        good_log() + faces_line() + "\n" + live_line() + "\n",
        good_log() + bridge_line() + "\n",
        # Producer order is bridge, faces, live.
        f"{live_line()}\n{faces_line()}\n",
        f"{faces_line()}\n{live_line()}\n{bridge_line()}\n",
        # A forged status on a supported bridge row.
        good_log().replace(
            "PRESSURE_HILO_RHIE_CHOW_BRIDGE iter",
            "PRESSURE_HILO_RHIE_CHOW_BRIDGE status=DIAGNOSTIC_ONLY iter",
        ),
        # Unsupported bridge carrying residual fields it never emits.
        "PRESSURE_HILO_RHIE_CHOW_BRIDGE iter=1 corrector=0 "
        "status=UNSUPPORTED_ALGORITHM_OR_SKEW "
        "rhs_base_flux_relative=" + sci(1e-13) + " "
        f"full_rc_qualified=0 pressure_state_unchanged=1\n{faces_line()}\n"
        + live_line(),
        # Bare / unknown hilo markers are not silently ignored.
        good_log() + "PRESSURE_HILO_LIVE\n",
        good_log() + "PRESSURE_HILO_FUTURE iter=1 corrector=0\n",
    ],
)
def test_duplicated_reordered_or_unknown_rows_are_rejected(log):
    with pytest.raises(ValueError):
        module.parse_log(log)


@pytest.mark.parametrize(
    "log",
    [
        "PRESSURE_HILO_LIVE status=SETUP_REJECTED physical_fv_qualified=0\n",
        good_log() + "PRESSURE_HILO_LIVE status=DIAGNOSTIC_REJECTED "
        "detail=some failure here physical_fv_qualified=0\n",
    ],
)
def test_producer_rejection_rows_fail_closed_with_their_status(log):
    with pytest.raises(ValueError, match="REJECTED"):
        module.parse_log(log)


@pytest.mark.parametrize(
    "threshold", [True, "1e-11", None, float("nan"), float("inf"), 0, -1e-11]
)
def test_threshold_must_be_a_real_finite_positive_number(threshold):
    with pytest.raises((TypeError, ValueError)):
        module.parse_log(good_log(), threshold)


@pytest.mark.parametrize("log", [None, b"PRESSURE_HILO_LIVE", 42])
def test_log_must_be_text(log):
    with pytest.raises(TypeError):
        module.parse_log(log)


def run_cli(args: list[str], timeout: int = 20) -> subprocess.CompletedProcess:
    return subprocess.run(
        [sys.executable, str(SCRIPT), *args],
        capture_output=True,
        text=True,
        timeout=timeout,
        check=False,
    )


def write_log(tmp_path: Path, text: str | None = None) -> Path:
    log = tmp_path / "solver.log"
    log.write_text(good_log() if text is None else text, encoding="utf-8")
    return log


def test_cli_success_is_diagnostic_exit_2_with_report(tmp_path):
    log = write_log(tmp_path)
    output = tmp_path / "report.json"
    result = run_cli(["--log", str(log), "--output", str(output)])
    assert result.returncode == 2
    assert "Traceback" not in result.stderr
    report = json.loads(output.read_text(encoding="utf-8"))
    assert report["status"] == "DIAGNOSTIC_ONLY_NOT_QUALIFIED"


def test_cli_missing_log_writes_incomplete_report(tmp_path):
    output = tmp_path / "report.json"
    result = run_cli(["--log", str(tmp_path / "absent.log"), "--output", str(output)])
    assert result.returncode == 2
    assert "Traceback" not in result.stderr
    assert json.loads(output.read_text(encoding="utf-8"))["status"] == "INCOMPLETE"


@pytest.mark.parametrize(
    "extra",
    [
        ["--lo", "{log}", "--output", "{output}"],
        ["--log", "{log}", "--log", "{log}", "--output", "{output}"],
        ["--log", "{log}", "--output", "{output}", "--threshold", "nan"],
        ["--log", "{log}", "--output", "{output}", "--threshold", "1_0"],
        ["--log", "{log}", "--output", "{output}", "--threshold", "-1"],
    ],
)
def test_cli_rejects_abbreviation_duplicate_and_bad_threshold(tmp_path, extra):
    log = write_log(tmp_path)
    output = tmp_path / "report.json"
    args = [token.format(log=log, output=output) for token in extra]
    result = run_cli(args)
    assert result.returncode == 2
    assert "Traceback" not in result.stderr
    assert not output.exists()


def test_cli_rejects_symlink_and_fifo_log(tmp_path):
    log = write_log(tmp_path)
    link = tmp_path / "link.log"
    link.symlink_to(log)
    output = tmp_path / "report.json"
    result = run_cli(["--log", str(link), "--output", str(output)])
    assert result.returncode == 2
    assert json.loads(output.read_text(encoding="utf-8"))["status"] == "INCOMPLETE"

    fifo = tmp_path / "fifo.log"
    os.mkfifo(fifo)
    result = run_cli(["--log", str(fifo), "--output", str(output)], timeout=10)
    assert result.returncode == 2
    assert json.loads(output.read_text(encoding="utf-8"))["status"] == "INCOMPLETE"


def test_cli_rejects_oversized_and_non_utf8_log(tmp_path):
    log = tmp_path / "big.log"
    with log.open("wb") as handle:
        handle.truncate(64 * 1024 * 1024 + 1)
    output = tmp_path / "report.json"
    result = run_cli(["--log", str(log), "--output", str(output)])
    assert result.returncode == 2
    assert json.loads(output.read_text(encoding="utf-8"))["status"] == "INCOMPLETE"

    log.write_bytes(good_log().encode() + b"\xff\xfe\n")
    result = run_cli(["--log", str(log), "--output", str(output)])
    assert result.returncode == 2
    assert json.loads(output.read_text(encoding="utf-8"))["status"] == "INCOMPLETE"


def test_cli_output_must_not_alias_or_follow_symlink(tmp_path):
    log = write_log(tmp_path)
    before = log.read_text(encoding="utf-8")
    result = run_cli(["--log", str(log), "--output", str(log)])
    assert result.returncode == 2
    assert "Traceback" not in result.stderr
    assert log.read_text(encoding="utf-8") == before

    victim = tmp_path / "victim.json"
    victim.write_text("keep\n", encoding="utf-8")
    link = tmp_path / "report.json"
    link.symlink_to(victim)
    result = run_cli(["--log", str(log), "--output", str(link)])
    assert result.returncode == 2
    assert "Traceback" not in result.stderr
    assert victim.read_text(encoding="utf-8") == "keep\n"


def test_cli_output_directory_is_a_clean_error(tmp_path):
    log = write_log(tmp_path)
    result = run_cli(["--log", str(log), "--output", str(tmp_path)])
    assert result.returncode == 2
    assert "Traceback" not in result.stderr
