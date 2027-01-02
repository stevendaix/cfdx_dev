import json
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts"))
from qualify_bfs_global_contraction_v14 import QualificationError, certify, main

SCRIPT = ROOT / "scripts" / "qualify_bfs_global_contraction_v14.py"


def record(i, merit, *, committed=None, contractions=None, converged=0):
    committed = i if committed is None else committed
    contractions = i - 1 if contractions is None else contractions
    return (
        f"GLOBAL_CONTRACTION_COMMITTED_V14 iteration={i} committed={committed} "
        f"contractions={contractions} merit={merit} converged={converged} qualified=0"
    )


def log(*records):
    return "\n".join(records) + "\n"


GOOD = log(record(1, "0.8"), record(2, "0.6"), record(3, "0.4", converged=1))


def test_good_log_still_certifies():
    result = certify(GOOD)
    assert result["strict_contraction_proved"] is True
    assert result["physical_converged"] is True
    assert result["committed"] == 3


@pytest.mark.parametrize(
    "bad",
    [
        # duplicate field: last value silently wins today
        log(
            record(1, "0.8"),
            record(2, "9.9") + " merit=0.6",
            record(3, "0.4"),
        ),
        # extra forged qualification / garbage tokens
        log(record(1, "0.8"), record(2, "0.6") + " qualified_bfs=1", record(3, "0.4")),
        log(record(1, "0.8"), record(2, "0.6") + " garbage", record(3, "0.4")),
        # reordered fields are not the producer form
        log(
            record(1, "0.8"),
            "GLOBAL_CONTRACTION_COMMITTED_V14 committed=2 iteration=2 "
            "contractions=1 merit=0.6 converged=0 qualified=0",
            record(3, "0.4"),
        ),
        # non-canonical numbers
        log(record(1, "0.8"), record(2, "+0.6"), record(3, "0.4")),
        log(record(1, "0.8"), record(2, "00.6"), record(3, "0.4")),
        log(record(1, "0.8"), record(2, ".6"), record(3, "0.4")),
        log(record(1, "0.8"), record(2, "6_0e-2"), record(3, "0.4")),
        log(record(1, "0.8"), record(2, "0.6"), record(3, "1e-999")),
        log(record(1, "0.8"), record(2, "-0"), record(3, "0")),
        log(
            "GLOBAL_CONTRACTION_COMMITTED_V14 iteration=01 committed=1 "
            "contractions=0 merit=0.8 converged=0 qualified=0",
            record(2, "0.6"),
            record(3, "0.4"),
        ),
        log(record(1, "0.8"), record(2, "0.6", converged="00"), record(3, "0.4")),
        # zero merits prove no strict contraction
        log(record(1, "0"), record(2, "0"), record(3, "0", converged=1)),
        # unanchored marker must not be silently skipped
        GOOD + " " + record(4, "9.9", committed=4, contractions=3) + "\n",
        # NUL byte in log
        GOOD + "\x00\n",
    ],
)
def test_forged_or_malformed_records_rejected(bad):
    with pytest.raises(QualificationError):
        certify(bad)


@pytest.mark.parametrize(
    "kwargs",
    [
        {"minimum_commits": True},
        {"minimum_commits": 3.0},
        {"minimum_commits": "3"},
        {"minimum_commits": 10**9},
        {"max_ratio": True},
        {"max_ratio": "0.5"},
        {"max_ratio": float("nan")},
    ],
)
def test_invalid_controls_raise_qualification_error(kwargs):
    with pytest.raises(QualificationError):
        certify(GOOD, **kwargs)


@pytest.mark.parametrize("bad_log", [None, b"bytes", 42])
def test_non_text_log_raises_qualification_error(bad_log):
    with pytest.raises(QualificationError):
        certify(bad_log)


def run_cli(*args, timeout=10):
    return subprocess.run(
        [sys.executable, str(SCRIPT), *args],
        capture_output=True,
        text=True,
        timeout=timeout,
        check=False,
    )


def test_cli_success_and_failure_json(tmp_path):
    log_path = tmp_path / "run.log"
    out = tmp_path / "out.json"
    log_path.write_text(GOOD, encoding="utf-8")
    proc = run_cli("--log", str(log_path), "--output", str(out))
    assert proc.returncode == 0, proc.stderr
    assert json.loads(out.read_text())["strict_contraction_proved"] is True

    log_path.write_text("nothing\n", encoding="utf-8")
    proc = run_cli("--log", str(log_path), "--output", str(out))
    assert proc.returncode == 3
    assert json.loads(out.read_text())["strict_contraction_proved"] is False


def test_cli_refuses_symlink_log_and_output(tmp_path):
    log_path = tmp_path / "run.log"
    log_path.write_text(GOOD, encoding="utf-8")
    link = tmp_path / "link.log"
    link.symlink_to(log_path)
    out = tmp_path / "out.json"
    proc = run_cli("--log", str(link), "--output", str(out))
    assert proc.returncode == 3
    assert json.loads(out.read_text())["strict_contraction_proved"] is False

    target = tmp_path / "target.json"
    target.write_text("sentinel", encoding="utf-8")
    out_link = tmp_path / "out_link.json"
    out_link.symlink_to(target)
    proc = run_cli("--log", str(log_path), "--output", str(out_link))
    assert proc.returncode == 2
    assert target.read_text() == "sentinel"
    assert "Traceback" not in proc.stderr


def test_cli_refuses_output_overwriting_log(tmp_path):
    log_path = tmp_path / "run.log"
    log_path.write_text(GOOD, encoding="utf-8")
    proc = run_cli("--log", str(log_path), "--output", str(log_path))
    assert proc.returncode == 2
    assert log_path.read_text() == GOOD


def test_cli_fifo_log_does_not_hang(tmp_path):
    fifo = tmp_path / "run.fifo"
    fifo.mkfifo() if hasattr(fifo, "mkfifo") else None
    if not fifo.exists():
        import os

        os.mkfifo(fifo)
    out = tmp_path / "out.json"
    proc = run_cli("--log", str(fifo), "--output", str(out), timeout=10)
    assert proc.returncode == 3
    assert json.loads(out.read_text())["strict_contraction_proved"] is False


def test_cli_strict_options(tmp_path):
    log_path = tmp_path / "run.log"
    log_path.write_text(GOOD, encoding="utf-8")
    out = tmp_path / "out.json"
    # abbreviation must not be accepted
    proc = run_cli("--lo", str(log_path), "--output", str(out))
    assert proc.returncode == 2
    assert "Traceback" not in proc.stderr
    # duplicate option must not silently win
    proc = run_cli("--log", str(log_path), "--log", str(log_path), "--output", str(out))
    assert proc.returncode == 2
    # non-canonical / out-of-range min-commits
    for value in ("03", "+3", "2", "999999999"):
        proc = run_cli(
            "--log", str(log_path), "--output", str(out), "--min-commits", value
        )
        assert proc.returncode == 2, value
        assert "Traceback" not in proc.stderr


def test_main_rejects_bad_argv_types():
    assert main("not-a-list") == 2
    assert main([42]) == 2
