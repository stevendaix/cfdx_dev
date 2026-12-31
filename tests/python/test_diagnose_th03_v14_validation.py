"""V14 diagnostic validation: malformed evidence must fail closed.

The C++ producers emit canonical ``key=value`` records (scientific doubles,
non-negative residual norms, positive integer iterations, ``qualified=0``,
``physical_qualification=NOT_QUALIFIED``). Anything else is not producer
evidence and must not be silently skipped, coerced, or re-emitted. Legacy
partial rows keep reporting absent fields as ``None`` (the V15 diagnostic
feeds V14 rows that predate some fields), and a producer ``inf`` residual
stays ``None`` rather than making a failed run unanalysable.
"""

import json
import os
import signal
from decimal import Decimal
from pathlib import Path

import pytest

import scripts.diagnose_th03_v14 as v14
from scripts.diagnose_th03_v14 import analyse, main

PRESSURE = (
    "INCOMPRESSIBLE_ITER iter=1 "
    "momentum_rhs_scale_components=(1.000000000e+00,2.000000000e+00,"
    "3.000000000e+00) continuity_normalized=1.000000000e-01 "
    "pressure_relative_residual=3.800000000e-11\n"
)
TRANSPORT = (
    "SST_TRANSPORT_DIAGNOSTIC iteration=30 "
    "k_returned_nonlinear_raw=1.200000000e-02 "
    "omega_returned_nonlinear_raw=1.500000000e+01 "
    "k_local_relative=2.200000000e-01 omega_local_relative=1.100000000e-01 "
    "k_local_worst_cell=3 omega_local_worst_cell=8 floor_k=0 floor_omega=0 "
    "finite_events=0 k_linear_status=converged omega_linear_status=diverged "
    "k_linear_relative_before_relaxation=1.000000000e-12 "
    "k_linear_relative_after_relaxation=1.000000000e-01 "
    "omega_linear_relative_before_relaxation=2.000000000e-12 "
    "omega_linear_relative_after_relaxation=2.000000000e-01\n"
)
PROVISIONAL = (
    "SST_PROVISIONAL_OUTER iteration=1 inner_iterations=30 "
    "k_candidate_residual=1.000000000e-09 "
    "omega_candidate_residual=2.000000000e-09 qualified=0\n"
)
CERTIFIED = (
    "SST_CERTIFIED_INNER iteration=30 k_nonlinear_raw=1.000000000e-10 "
    "omega_nonlinear_raw=2.000000000e-10 k_local_relative=1.000000000e-09 "
    "omega_local_relative=2.000000000e-09 k_linear_status=converged "
    "omega_linear_status=converged physical_qualification=NOT_QUALIFIED\n"
)
RETRY = (
    "CFDX nonlinear iteration 2 rejected; retry=1 alpha_u=0.5 alpha_p=0.3 "
    "reason=solve_steady_incompressible: pressure-correction solve did not "
    "converge (status=1, iterations=100, residual=1.0000000000e-03, "
    "relative=1.0000000000e-02)\n"
)
NOMINAL = PRESSURE + TRANSPORT + PROVISIONAL + CERTIFIED + "Converged NO Iterations 1\n"


def _log(tmp_path: Path, text: str = NOMINAL) -> Path:
    path = tmp_path / "run.log"
    path.write_text(text, encoding="utf-8")
    return path


def test_nominal_producer_log_is_unchanged(tmp_path: Path):
    log = _log(tmp_path)
    result = analyse(log)
    assert result == {
        "status": "DIAGNOSTIC_ONLY_NOT_QUALIFIED",
        "log": str(log),
        "solver_terminal_message": "Converged NO Iterations 1",
        "pressure": {
            "iterations_reaching_carrier": 1,
            "direct_pressure_gate_failure": False,
            "last_pressure_relative_residual": 3.8e-11,
            "last_continuity_normalized": 0.1,
        },
        "sst": {
            "certified_inner_steps": 1,
            "last_certified_inner": {
                "iteration": "30",
                "k_nonlinear_raw": "1.000000000e-10",
                "omega_nonlinear_raw": "2.000000000e-10",
                "k_local_relative": "1.000000000e-09",
                "omega_local_relative": "2.000000000e-09",
                "k_linear_status": "converged",
                "omega_linear_status": "converged",
                "physical_qualification": "NOT_QUALIFIED",
            },
            "picard_samples": 1,
            "provisional_outer_steps": 1,
            "all_provisional_steps_unqualified": True,
            "rejected_outer_attempts": 0,
            "last_nonlinear_sample": {
                "iteration": 30.0,
                "k_returned_nonlinear_raw": 0.012,
                "omega_returned_nonlinear_raw": 15.0,
                "k_local_relative": 0.22,
                "omega_local_relative": 0.11,
                "k_local_worst_cell": 3.0,
                "omega_local_worst_cell": 8.0,
                "floor_k": 0.0,
                "floor_omega": 0.0,
                "finite_events": 0.0,
            },
            "last_linear_contract": {
                "k_linear_status": "converged",
                "omega_linear_status": "diverged",
                "k_linear_relative_before_relaxation": 1e-12,
                "k_linear_relative_after_relaxation": 0.1,
                "omega_linear_relative_before_relaxation": 2e-12,
                "omega_linear_relative_after_relaxation": 0.2,
            },
        },
    }
    json.dumps(result, allow_nan=False)


def test_legacy_partial_rows_keep_absent_fields_none(tmp_path: Path):
    # V15 feeds V14 transport rows without floor/linear fields and pressure
    # rows without continuity; absent stays None, never invented.
    text = (
        "INCOMPRESSIBLE_ITER iter=1 pressure_relative_residual=1e-11\n"
        "SST_TRANSPORT_DIAGNOSTIC iteration=30 k_local_relative=2.2e-01 "
        "omega_local_relative=1.1e-01\n"
    )
    result = analyse(_log(tmp_path, text))
    assert result["pressure"]["last_continuity_normalized"] is None
    sample = result["sst"]["last_nonlinear_sample"]
    assert sample["floor_k"] is None
    assert sample["k_returned_nonlinear_raw"] is None
    assert result["sst"]["last_linear_contract"]["k_linear_status"] is None


def test_certified_inner_alone_is_evidence(tmp_path: Path):
    result = analyse(_log(tmp_path, CERTIFIED))
    assert result["sst"]["certified_inner_steps"] == 1


def test_producer_inf_residual_stays_none(tmp_path: Path):
    text = PRESSURE.replace("3.800000000e-11", "inf")
    result = analyse(_log(tmp_path, text))
    assert result["pressure"]["last_pressure_relative_residual"] is None


def test_tab_separated_and_crlf_records_are_parsed(tmp_path: Path):
    text = NOMINAL.replace("\n", "\r\n").replace(
        "INCOMPRESSIBLE_ITER iter=1", "INCOMPRESSIBLE_ITER\titer=1"
    )
    result = analyse(_log(tmp_path, text))
    assert result["pressure"]["iterations_reaching_carrier"] == 1
    assert result["solver_terminal_message"] == "Converged NO Iterations 1"


def test_similar_marker_prefix_is_not_evidence(tmp_path: Path):
    with pytest.raises(ValueError, match="no CFDX TH-03"):
        analyse(_log(tmp_path, "INCOMPRESSIBLE_ITERX iter=1\n"))


@pytest.mark.parametrize(
    "text",
    [
        # Duplicate key: last-wins would silently replace the residual.
        PRESSURE.replace(
            "pressure_relative_residual=3.800000000e-11",
            "pressure_relative_residual=3.800000000e-11 pressure_relative_residual=0",
        ),
        # Token that is not key=value.
        PRESSURE.replace("iter=1", "iter=1 stray"),
        # Empty value.
        PRESSURE.replace("iter=1", "iter="),
        # Oversized value re-emitted raw through last_certified_inner.
        CERTIFIED.replace("iteration=30", "iteration=" + "3" * 300),
        # Control character inside a value.
        TRANSPORT.replace("k_linear_status=converged", "k_linear_status=conv\x01erged"),
        # Corrupt earlier row, not only the reported last one.
        PRESSURE.replace("3.800000000e-11", "-1") + PRESSURE,
    ],
)
def test_malformed_records_are_refused(tmp_path: Path, text: str):
    with pytest.raises(ValueError):
        analyse(_log(tmp_path, text))


def test_invalid_utf8_inside_record_is_refused(tmp_path: Path):
    path = tmp_path / "run.log"
    path.write_bytes(b"INCOMPRESSIBLE_ITER iter=1 pressure_relative_residual=\xff\n")
    with pytest.raises(ValueError):
        analyse(path)


@pytest.mark.parametrize(
    "value",
    ["1_0", "١e-11", "+3.8e-11", "03.8e-11", "1e999", "1e-999", "-1", "nanx", "0x1"],
)
def test_coerced_or_absurd_pressure_residuals_are_refused(tmp_path: Path, value: str):
    text = PRESSURE.replace("3.800000000e-11", value)
    with pytest.raises(ValueError):
        analyse(_log(tmp_path, text))


@pytest.mark.parametrize(
    "old,new",
    [
        ("iteration=30", "iteration=0"),
        ("iteration=30", "iteration=1.5"),
        ("iteration=30", "iteration=-3"),
        ("iteration=30", "iteration=99999999"),
        ("k_local_worst_cell=3", "k_local_worst_cell=-1"),
        ("k_local_worst_cell=3", "k_local_worst_cell=2.5"),
        ("floor_k=0", "floor_k=-1"),
        ("finite_events=0", "finite_events=1_0"),
        ("k_local_relative=2.200000000e-01", "k_local_relative=-0.22"),
        ("k_linear_status=converged", "k_linear_status=whatever"),
        (
            "k_linear_relative_after_relaxation=1.000000000e-01",
            "k_linear_relative_after_relaxation=-0.1",
        ),
    ],
)
def test_absurd_transport_fields_are_refused(tmp_path: Path, old: str, new: str):
    with pytest.raises(ValueError):
        analyse(_log(tmp_path, TRANSPORT.replace(old, new)))


@pytest.mark.parametrize(
    "text",
    [
        PROVISIONAL.replace("qualified=0", "qualified=1"),
        PROVISIONAL.replace("qualified=0", "qualified=yes"),
        PROVISIONAL.replace("1.000000000e-09", "-1", 1),
        PROVISIONAL.replace("iteration=1", "iteration=0"),
        CERTIFIED.replace("NOT_QUALIFIED", "QUALIFIED"),
        CERTIFIED.replace("iteration=30", "iteration=0"),
        CERTIFIED.replace("k_nonlinear_raw=1.000000000e-10", "k_nonlinear_raw=-1"),
        CERTIFIED.replace("k_linear_status=converged", "k_linear_status=whatever"),
    ],
)
def test_false_qualification_claims_are_refused(tmp_path: Path, text: str):
    with pytest.raises(ValueError):
        analyse(_log(tmp_path, PRESSURE + text))


def test_missing_qualified_is_not_unqualified_evidence(tmp_path: Path):
    text = PROVISIONAL.replace(" qualified=0", "")
    result = analyse(_log(tmp_path, PRESSURE + text))
    assert result["sst"]["all_provisional_steps_unqualified"] is False


def test_retry_count_needs_canonical_rejected_line(tmp_path: Path):
    noise = "note: CFDX nonlinear iteration 9 was discussed\n"
    result = analyse(_log(tmp_path, PRESSURE + noise))
    assert result["sst"]["rejected_outer_attempts"] == 0
    result = analyse(_log(tmp_path, PRESSURE + RETRY))
    assert result["sst"]["rejected_outer_attempts"] == 1
    assert result["pressure"]["direct_pressure_gate_failure"] is True


def test_malformed_retry_line_is_refused(tmp_path: Path):
    with pytest.raises(ValueError):
        analyse(_log(tmp_path, PRESSURE + "CFDX nonlinear iteration x rejected\n"))


def test_pressure_failure_needs_canonical_producer_message(tmp_path: Path):
    noise = "docs say pressure-correction solve did not converge sometimes\n"
    with pytest.raises(ValueError, match="no CFDX TH-03"):
        analyse(_log(tmp_path, noise))
    terminal = (
        "CFDX production solver error: solve_steady_incompressible: "
        "pressure-correction solve did not converge (status=1, "
        "iterations=100, residual=1.0000000000e-03, "
        "relative=1.0000000000e-02)\n"
    )
    result = analyse(_log(tmp_path, terminal))
    assert result["pressure"]["direct_pressure_gate_failure"] is True
    assert result["solver_terminal_message"] == terminal.strip()


@pytest.mark.parametrize(
    "line",
    [
        "Converged MAYBE Iterations 1",
        "Converged YES Iterations -1",
        "Converged YES",
        "CFDX production solver error: " + "x" * 20000,
        "CFDX production solver error: bad\x01message",
    ],
)
def test_malformed_terminal_lines_are_refused(tmp_path: Path, line: str):
    with pytest.raises(ValueError):
        analyse(_log(tmp_path, PRESSURE + line + "\n"))


def test_argument_types_are_checked(tmp_path: Path):
    log = _log(tmp_path)
    assert analyse(str(log))["log"] == str(log)
    with pytest.raises(TypeError):
        analyse(123)  # type: ignore[arg-type]
    with pytest.raises((TypeError, ValueError)):
        analyse(b"run.log")  # type: ignore[arg-type]
    with pytest.raises(ValueError):
        analyse("")
    with pytest.raises(TypeError):
        analyse(log, pressure_prefix=123)  # type: ignore[arg-type]


@pytest.mark.parametrize(
    "target", [True, "1e-11", 0, -1e-11, float("nan"), float("inf"), Decimal("1e-11")]
)
def test_pressure_target_is_checked(tmp_path: Path, target: object):
    with pytest.raises(ValueError):
        analyse(_log(tmp_path), pressure_target=target)  # type: ignore[arg-type]


def test_missing_and_directory_logs_are_clean_errors(tmp_path: Path):
    with pytest.raises(ValueError):
        analyse(tmp_path / "missing.log")
    with pytest.raises(ValueError):
        analyse(tmp_path)


def test_fifo_log_is_refused_without_blocking(tmp_path: Path):
    fifo = tmp_path / "run.fifo"
    os.mkfifo(fifo)

    def _timeout(signum, frame):
        raise TimeoutError("analyse blocked on FIFO")

    previous = signal.signal(signal.SIGALRM, _timeout)
    signal.setitimer(signal.ITIMER_REAL, 5.0)
    try:
        with pytest.raises(ValueError):
            analyse(fifo)
    finally:
        signal.setitimer(signal.ITIMER_REAL, 0)
        signal.signal(signal.SIGALRM, previous)


def test_log_size_cap_is_enforced(tmp_path: Path, monkeypatch: pytest.MonkeyPatch):
    monkeypatch.setattr(v14, "_MAX_LOG_BYTES", 16, raising=False)
    with pytest.raises(ValueError):
        analyse(_log(tmp_path))


def test_cli_nominal_and_exclusive_output(tmp_path: Path, capsys):
    log = _log(tmp_path)
    output = tmp_path / "report.json"
    assert main(["--log", str(log), "--output", str(output)]) == 0
    printed = capsys.readouterr().out
    assert output.read_text(encoding="utf-8") == printed
    assert json.loads(printed)["status"] == "DIAGNOSTIC_ONLY_NOT_QUALIFIED"
    # Existing output is evidence: never overwritten.
    assert main(["--log", str(log), "--output", str(output)]) == 2
    assert output.read_text(encoding="utf-8") == printed


def test_cli_refuses_output_over_log_and_symlink(tmp_path: Path):
    log = _log(tmp_path)
    before = log.read_text(encoding="utf-8")
    assert main(["--log", str(log), "--output", str(log)]) == 2
    assert log.read_text(encoding="utf-8") == before
    target = tmp_path / "target.json"
    target.write_text("keep\n", encoding="utf-8")
    link = tmp_path / "link.json"
    link.symlink_to(target)
    assert main(["--log", str(log), "--output", str(link)]) == 2
    assert target.read_text(encoding="utf-8") == "keep\n"


def test_cli_missing_output_parent_is_not_created(tmp_path: Path):
    log = _log(tmp_path)
    output = tmp_path / "missing" / "report.json"
    assert main(["--log", str(log), "--output", str(output)]) == 2
    assert not (tmp_path / "missing").exists()


@pytest.mark.parametrize("tolerance", ["1_0", "nan", "inf", "-1", "0", "١e-11"])
def test_cli_tolerance_must_be_canonical(tmp_path: Path, tolerance: str):
    log = _log(tmp_path)
    assert main(["--log", str(log), "--pressure-tolerance", tolerance]) == 2


def test_cli_errors_are_clean_exit_2(tmp_path: Path, capsys):
    assert main(["--log", str(tmp_path / "missing.log")]) == 2
    captured = capsys.readouterr()
    assert "Traceback" not in captured.err
    assert captured.err.startswith("error:")
