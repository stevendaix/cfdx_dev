"""V15 diagnostic validation: malformed evidence must fail closed.

The C++ producers emit canonical ``key=value`` records (scientific doubles,
0/1 booleans, positive integer iterations, ``qualified=0``). Anything else is
not producer evidence and must not be silently skipped, coerced, or reported
as a precision/line-search conclusion.
"""

import json
import os
import signal
from decimal import Decimal
from pathlib import Path

import pytest

import scripts.diagnose_th03_v15 as v15
from scripts.diagnose_th03_v15 import analyse, main

BASE = (
    "INCOMPRESSIBLE_ITER iter=1 pressure_relative_residual=1.000000000e-11 "
    "continuity_normalized=1.000000000e-01\n"
)
PRECISION = (
    "SST_TRANSPORT_DIAGNOSTIC iteration=800 "
    "k_local_relative=1.570000000e-08 omega_local_relative=1.000000000e-09 "
    "k_local_compensated=1.569000000e-08 "
    "omega_local_compensated=1.000000000e-09 "
    "k_local_roundoff_gap=1.000000000e-11 "
    "omega_local_roundoff_gap=1.000000000e-12 compensated_gate=0 "
    "k_local_worst_cell=210 omega_local_worst_cell=222\n"
)
WALL = (
    "SST_WALL_DISCRETE_AUDIT iteration=1 faces=12 "
    "d_min=1.000000000e-04 d_max=2.000000000e-03 "
    "yplus_viscous_proxy_faces=0 "
    "yplus_viscous_proxy_min=-1.000000000e+00 "
    "yplus_viscous_proxy_max=-1.000000000e+00 qualified=0\n"
)
LINE_ACCEPTED = (
    "SST_NONLINEAR_LINESEARCH iteration=1 alpha=5.000000000e-01 "
    "old_merit=1.000000000e-01 new_merit=8.000000000e-02 accepted=1 "
    "qualified=0\n"
)
LINE_REJECTED = (
    "SST_NONLINEAR_LINESEARCH iteration=2 alpha=0.000000000e+00 "
    "old_merit=8.000000000e-02 new_merit=8.000000000e-02 accepted=0 "
    "qualified=0\n"
)
NOMINAL = BASE + PRECISION + WALL + LINE_ACCEPTED + LINE_REJECTED


def _log(tmp_path: Path, text: str = NOMINAL) -> Path:
    path = tmp_path / "run.log"
    path.write_text(text, encoding="utf-8")
    return path


def test_nominal_producer_log_is_unchanged(tmp_path: Path):
    log = _log(tmp_path)
    result = analyse(log)
    assert result["status"] == "DIAGNOSTIC_ONLY_NOT_QUALIFIED"
    assert result["log"] == str(log)
    assert result["v15"] == {
        "status": "DIAGNOSTIC_ONLY_NOT_QUALIFIED",
        "precision_samples": 1,
        "last_precision_sample": {
            "iteration": 800.0,
            "k_local_relative": 1.57e-8,
            "omega_local_relative": 1e-9,
            "k_local_compensated": 1.569e-8,
            "omega_local_compensated": 1e-9,
            "k_local_roundoff_gap": 1e-11,
            "omega_local_roundoff_gap": 1e-12,
            "compensated_gate": 0.0,
            "roundoff_alone_cannot_explain_k_gate": True,
        },
        "wall_audit_samples": 1,
        # Raw wall record, including the producer's -1 y+ sentinel.
        "last_wall_audit": {
            "iteration": "1",
            "faces": "12",
            "d_min": "1.000000000e-04",
            "d_max": "2.000000000e-03",
            "yplus_viscous_proxy_faces": "0",
            "yplus_viscous_proxy_min": "-1.000000000e+00",
            "yplus_viscous_proxy_max": "-1.000000000e+00",
            "qualified": "0",
        },
        "line_search_samples": 2,
        "line_search_accepted_samples": 1,
        "line_search_rejected_samples": 1,
        "line_search_contract_failures": [],
        "sst_tolerance_unchanged": 1e-8,
        "physical_qualification": "NOT_QUALIFIED",
    }
    json.dumps(result, allow_nan=False)


def test_legacy_transport_row_without_v15_fields_is_skipped(tmp_path: Path):
    legacy = (
        "SST_TRANSPORT_DIAGNOSTIC iteration=30 k_local_relative=2.2e-01 "
        "omega_local_relative=1.1e-01\n"
    )
    result = analyse(_log(tmp_path, BASE + legacy))
    assert result["v15"]["precision_samples"] == 0
    assert result["v15"]["last_precision_sample"] is None


def test_crlf_and_tab_separated_records_are_parsed(tmp_path: Path):
    text = NOMINAL.replace("\n", "\r\n").replace(
        "SST_NONLINEAR_LINESEARCH iteration=1",
        "SST_NONLINEAR_LINESEARCH\titeration=1",
    )
    result = analyse(_log(tmp_path, text))
    assert result["v15"]["line_search_accepted_samples"] == 1
    assert result["v15"]["precision_samples"] == 1


def test_similar_marker_prefix_is_not_evidence(tmp_path: Path):
    text = BASE + PRECISION.replace(
        "SST_TRANSPORT_DIAGNOSTIC", "SST_TRANSPORT_DIAGNOSTIC_EXTRA"
    )
    result = analyse(_log(tmp_path, text))
    assert result["v15"]["precision_samples"] == 0


@pytest.mark.parametrize(
    "mutated",
    [
        # Negative residuals/gaps: producer values are absolute maxima/gaps.
        PRECISION.replace(
            "k_local_relative=1.570000000e-08", "k_local_relative=-1.57e-8"
        ),
        PRECISION.replace(
            "omega_local_compensated=1.000000000e-09", "omega_local_compensated=-1e-9"
        ),
        PRECISION.replace(
            "k_local_roundoff_gap=1.000000000e-11", "k_local_roundoff_gap=-1"
        ),
        # compensated_gate is a producer boolean.
        PRECISION.replace("compensated_gate=0", "compensated_gate=2"),
        PRECISION.replace("compensated_gate=0", "compensated_gate=0.5"),
        PRECISION.replace("compensated_gate=0", "compensated_gate=00"),
        # Iteration is a positive producer integer.
        PRECISION.replace("iteration=800", "iteration=0"),
        PRECISION.replace("iteration=800", "iteration=-3"),
        PRECISION.replace("iteration=800", "iteration=800.5"),
        PRECISION.replace("iteration=800", "iteration=800.0"),
        PRECISION.replace("iteration=800", "iteration=1e3"),
        PRECISION.replace("iteration=800", "iteration=10000001"),
        # Duplicate keys must not be last-wins.
        PRECISION.replace(
            "k_local_relative=1.570000000e-08",
            "k_local_relative=1e-12 k_local_relative=1.57e-8",
        ),
        # Non-canonical numeric tokens float() would coerce.
        PRECISION.replace(
            "k_local_relative=1.570000000e-08", "k_local_relative=1_57e-8"
        ),
        PRECISION.replace(
            "k_local_relative=1.570000000e-08", "k_local_relative=+.157e-7"
        ),
        PRECISION.replace(
            "k_local_relative=1.570000000e-08", "k_local_relative=.157e-7"
        ),
        PRECISION.replace(
            "k_local_relative=1.570000000e-08", "k_local_relative=01.57e-8"
        ),
        PRECISION.replace("iteration=800", "iteration=٨٠٠"),
        # Non-finite / overflowing / underflowing values are not evidence.
        PRECISION.replace("k_local_relative=1.570000000e-08", "k_local_relative=inf"),
        PRECISION.replace(
            "k_local_roundoff_gap=1.000000000e-11", "k_local_roundoff_gap=nan"
        ),
        PRECISION.replace("k_local_relative=1.570000000e-08", "k_local_relative=1e999"),
        PRECISION.replace(
            "k_local_roundoff_gap=1.000000000e-11", "k_local_roundoff_gap=1e-999"
        ),
        # Partial V15 precision data: producer emits the fields together.
        PRECISION.replace(" compensated_gate=0", ""),
        PRECISION.replace(" k_local_compensated=1.569000000e-08", ""),
        # Structural malformation.
        PRECISION.replace("compensated_gate=0", "compensated_gate="),
        PRECISION.replace("compensated_gate=0", "compensated_gate"),
        PRECISION.replace("compensated_gate=0", "compensated_gate=0\x1b[31m"),
        PRECISION.replace("compensated_gate=0", "compensated_gate=" + "0" * 300),
    ],
)
def test_malformed_precision_record_is_refused(tmp_path: Path, mutated: str):
    with pytest.raises(ValueError):
        analyse(_log(tmp_path, BASE + mutated))


def test_marker_without_fields_is_refused(tmp_path: Path):
    with pytest.raises(ValueError):
        analyse(_log(tmp_path, BASE + "SST_WALL_DISCRETE_AUDIT\n"))


def test_too_many_fields_is_refused(tmp_path: Path):
    extra = " ".join(f"extra_{index}=0" for index in range(200))
    with pytest.raises(ValueError):
        analyse(_log(tmp_path, BASE + WALL.strip() + " " + extra + "\n"))


@pytest.mark.parametrize(
    "line",
    [
        # Merits are maxima of absolute residuals: never negative.
        LINE_ACCEPTED.replace(
            "old_merit=1.000000000e-01", "old_merit=-1.0e-01"
        ).replace("new_merit=8.000000000e-02", "new_merit=-2.0e-01"),
        LINE_REJECTED.replace(
            "old_merit=8.000000000e-02", "old_merit=-8.0e-02"
        ).replace("new_merit=8.000000000e-02", "new_merit=-8.0e-02"),
        # A qualified=1 claim is inconsistent producer evidence.
        LINE_ACCEPTED.replace("qualified=0", "qualified=1"),
        # Iteration is required and a positive integer.
        LINE_ACCEPTED.replace("iteration=1 ", ""),
        LINE_ACCEPTED.replace("iteration=1", "iteration=1.5"),
        LINE_ACCEPTED.replace("iteration=1", "iteration=-1"),
        LINE_ACCEPTED.replace("iteration=1", "iteration=0"),
        # Non-canonical tokens must not be coerced by float().
        LINE_ACCEPTED.replace("alpha=5.000000000e-01", "alpha=0.5_0"),
        LINE_ACCEPTED.replace("alpha=5.000000000e-01", "alpha=+0.5"),
        LINE_ACCEPTED.replace("new_merit=8.000000000e-02", "new_merit=1e-999"),
    ],
)
def test_invalid_line_search_sample_is_a_contract_failure(tmp_path: Path, line: str):
    result = analyse(_log(tmp_path, BASE + line))
    assert result["v15"]["line_search_samples"] == 1
    assert result["v15"]["line_search_accepted_samples"] == 0
    assert result["v15"]["line_search_rejected_samples"] == 0
    assert len(result["v15"]["line_search_contract_failures"]) == 1


@pytest.mark.parametrize(
    ("line", "failure"),
    [
        (
            LINE_ACCEPTED.replace("alpha=5.000000000e-01", "alpha=0"),
            "accepted-without-strict-reduction",
        ),
        (
            LINE_ACCEPTED.replace("new_merit=8.000000000e-02", "new_merit=1.0e-01"),
            "accepted-without-strict-reduction",
        ),
        (
            LINE_REJECTED.replace("alpha=0.000000000e+00", "alpha=0.5"),
            "rejected-but-state-changed",
        ),
        (LINE_ACCEPTED.replace("accepted=1", "accepted=2"), "missing-or-nonfinite"),
        (
            LINE_ACCEPTED.replace("alpha=5.000000000e-01", "alpha=nan"),
            "missing-or-nonfinite",
        ),
    ],
)
def test_line_search_semantic_failures_are_preserved(
    tmp_path: Path, line: str, failure: str
):
    result = analyse(_log(tmp_path, BASE + line))
    assert result["v15"]["line_search_contract_failures"] == [failure]


def test_duplicate_line_search_key_is_refused(tmp_path: Path):
    line = LINE_ACCEPTED.replace("alpha=5.000000000e-01", "alpha=2 alpha=0.5")
    with pytest.raises(ValueError):
        analyse(_log(tmp_path, BASE + line))


@pytest.mark.parametrize(
    "wall",
    [
        WALL.replace("qualified=0", "qualified=1"),
        WALL.replace("faces=12", "faces=12 faces=999"),
        WALL.replace("faces=12", "faces=" + "9" * 300),
        WALL.replace("qualified=0", "qualified"),
    ],
)
def test_malformed_wall_audit_is_refused(tmp_path: Path, wall: str):
    with pytest.raises(ValueError):
        analyse(_log(tmp_path, BASE + wall))


@pytest.mark.parametrize(
    "tolerance",
    [
        True,
        "1e-8",
        Decimal("1e-8"),
        float("nan"),
        float("inf"),
        0.0,
        -1e-8,
        10**400,
        None,
    ],
)
def test_invalid_sst_tolerance_is_refused(tmp_path: Path, tolerance):
    with pytest.raises(ValueError):
        analyse(_log(tmp_path), sst_tolerance=tolerance)


def test_integer_sst_tolerance_is_reported_as_float(tmp_path: Path):
    result = analyse(_log(tmp_path), sst_tolerance=1)
    assert result["v15"]["sst_tolerance_unchanged"] == 1.0
    assert isinstance(result["v15"]["sst_tolerance_unchanged"], float)


@pytest.mark.parametrize("target", [True, "1e-11", float("nan"), 0.0, -1.0])
def test_invalid_pressure_target_is_refused(tmp_path: Path, target):
    with pytest.raises(ValueError):
        analyse(_log(tmp_path), pressure_target=target)


@pytest.mark.parametrize("prefix", [3, b"prefix", "", "bad\x00prefix"])
def test_invalid_pressure_prefix_is_refused(tmp_path: Path, prefix):
    with pytest.raises((TypeError, ValueError)):
        analyse(_log(tmp_path), pressure_prefix=prefix)


def test_log_path_types(tmp_path: Path):
    log = _log(tmp_path)
    assert analyse(str(log))["v15"]["precision_samples"] == 1
    for bad in (os.fsencode(log), 3, None, ""):
        with pytest.raises((TypeError, ValueError)):
            analyse(bad)


def test_missing_and_directory_log_are_clean_errors(tmp_path: Path):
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


def test_log_is_read_once_as_a_consistent_snapshot(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
):
    log = _log(tmp_path)
    original = v15.analyse_v14
    seen = {}

    def mutating(path, *args):
        seen["path"] = Path(path)
        result = original(path, *args)
        # The log changes after V14 read it; V15 must still describe the
        # same bytes V14 saw, not a second read of the mutated file.
        log.write_text(
            NOMINAL.replace("1.570000000e-08", "9.900000000e-08"),
            encoding="utf-8",
        )
        return result

    monkeypatch.setattr(v15, "analyse_v14", mutating)
    result = analyse(log)
    assert result["log"] == str(log)
    assert result["v15"]["last_precision_sample"]["k_local_relative"] == 1.57e-8
    assert result["sst"]["last_nonlinear_sample"]["k_local_relative"] == 1.57e-8
    assert seen["path"] != log
    assert not seen["path"].exists()  # snapshot cleaned up


def test_snapshot_is_cleaned_up_when_v14_refuses(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
):
    log = _log(tmp_path, "no evidence here\n")
    original = v15.analyse_v14
    seen = {}

    def recording(path, *args):
        seen["path"] = Path(path)
        return original(path, *args)

    monkeypatch.setattr(v15, "analyse_v14", recording)
    with pytest.raises(ValueError, match="no CFDX TH-03"):
        analyse(log)
    assert not seen["path"].exists()


def test_nonfinite_v14_result_is_refused(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
):
    monkeypatch.setattr(
        v15,
        "analyse_v14",
        lambda path, *args: {"status": "X", "value": float("inf")},
    )
    with pytest.raises(ValueError):
        analyse(_log(tmp_path))


def test_file_and_row_caps_are_enforced(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
):
    log = _log(tmp_path)
    monkeypatch.setattr(v15, "_MAX_LOG_BYTES", 16)
    with pytest.raises(ValueError):
        analyse(log)
    monkeypatch.setattr(v15, "_MAX_LOG_BYTES", 2 * 1024**3)
    monkeypatch.setattr(v15, "_MAX_ROWS", 1)
    with pytest.raises(ValueError):
        analyse(log)


def test_analyse_does_not_modify_the_log(tmp_path: Path):
    log = _log(tmp_path)
    before = log.read_bytes()
    analyse(log)
    assert log.read_bytes() == before


def test_main_nominal_writes_exclusive_output(
    tmp_path: Path, capsys: pytest.CaptureFixture
):
    log = _log(tmp_path)
    output = tmp_path / "report.json"
    assert main(["--log", str(log), "--output", str(output)]) == 0
    printed = capsys.readouterr().out
    assert json.loads(printed)["v15"]["physical_qualification"] == "NOT_QUALIFIED"
    assert output.read_text(encoding="utf-8") == printed


def test_main_refuses_to_overwrite_input_or_existing_output(
    tmp_path: Path, capsys: pytest.CaptureFixture
):
    log = _log(tmp_path)
    before = log.read_bytes()
    assert main(["--log", str(log), "--output", str(log)]) == 2
    assert log.read_bytes() == before

    victim = tmp_path / "victim.json"
    victim.write_text("evidence", encoding="utf-8")
    link = tmp_path / "link.json"
    link.symlink_to(victim)
    assert main(["--log", str(log), "--output", str(link)]) == 2
    assert victim.read_text(encoding="utf-8") == "evidence"

    assert main(["--log", str(log), "--output", str(victim)]) == 2
    assert victim.read_text(encoding="utf-8") == "evidence"
    assert "Traceback" not in capsys.readouterr().err


def test_main_errors_are_clean_exit_2(tmp_path: Path, capsys: pytest.CaptureFixture):
    log = _log(tmp_path)
    assert main(["--log", str(tmp_path / "missing.log")]) == 2
    assert main(["--log", str(log), "--sst-tolerance", "1_0"]) == 2
    assert main(["--log", str(log), "--sst-tolerance", "nan"]) == 2
    assert main(["--log", str(log), "--sst-tolerance", "0"]) == 2
    missing_parent = tmp_path / "no" / "report.json"
    assert main(["--log", str(log), "--output", str(missing_parent)]) == 2
    assert not missing_parent.parent.exists()
    captured = capsys.readouterr()
    assert "Traceback" not in captured.err
    assert captured.out == ""


def test_main_missing_required_argument_exits_2():
    with pytest.raises(SystemExit) as excinfo:
        main([])
    assert excinfo.value.code == 2
