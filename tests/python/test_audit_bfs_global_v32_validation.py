"""Fail-closed validation for scripts/audit_bfs_global_v32.py."""

import importlib.util
import json
import os
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[2]
SCRIPT = ROOT / "scripts/audit_bfs_global_v32.py"
spec = importlib.util.spec_from_file_location("audit_bfs_global_v32", SCRIPT)
x = importlib.util.module_from_spec(spec)
spec.loader.exec_module(x)


def commit(i, merit, conv=0, **over):
    row = {
        "iteration": str(i),
        "U": repr(merit),
        "p_continuity": repr(min(0.01, merit)),
        "k": repr(min(0.01, merit)),
        "omega": repr(min(0.01, merit)),
        "nut_closure": "0",
        "merit": repr(merit),
        "converged": str(conv),
        "qualified": "0",
    }
    row.update(over)
    return (
        "GLOBAL_NONLINEAR_COMMITTED_V13 "
        + " ".join(f"{k}={v}" for k, v in row.items())
        + "\n"
    )


VALID = commit(1, 0.2) + commit(2, 0.1) + commit(3, 1e-10, 1)


def test_valid_qualifies_and_merit_may_exceed_printed_components():
    # Producer merit also maxes the unprinted global_relative component.
    log = commit(1, 0.3, U="0.2") + commit(2, 0.2, U="0.1") + commit(3, 1e-10, 1)
    assert x.audit(log)["qualified"]
    assert x.audit(VALID)["qualified"]


@pytest.mark.parametrize(
    "bad",
    [
        VALID.replace("U=0.2", "U=0.9 U=0.2", 1),  # duplicate last-wins
        VALID.replace("qualified=0", "qualified=1", 1),
        VALID.replace(" qualified=0", "", 1),
        VALID.replace("U=0.2", "U=0.2 extra=1", 1),
        VALID.replace("U=0.2", "junk U=0.2", 1),
        VALID.replace("iteration=1", "iteration=01", 1),
        VALID.replace("iteration=1", "iteration=+1", 1),
        VALID.replace("U=0.2", "U=2_0e-1", 1),
        VALID.replace("U=0.2", "U=+0.2", 1),
        VALID.replace("U=0.2", "U=-0.0", 1),
        VALID.replace("U=0.2", "U=1e-999", 1),  # underflow credited as 0
        VALID.replace("converged=0", "converged=00", 1),
        " " + VALID,
        VALID.replace(
            "GLOBAL_NONLINEAR_COMMITTED_V13 ", "GLOBAL_NONLINEAR_COMMITTED_V13  ", 1
        ),
        # merit hides a component / converged merit above tolerance
        commit(1, 0.1, U="0.2"),
        commit(1, 0.2)
        + commit(2, 0.1)
        + commit(3, 5e-8, 1, U="1e-10", p_continuity="1e-10", k="1e-10", omega="1e-10"),
        # converged flag does not exempt monotonic contraction
        commit(1, 5e-9) + commit(2, 9e-9, 1),
        commit(1, 5e-9) + commit(2, 5e-9, 1),
    ],
)
def test_malformed_or_spoofed_evidence_rejected(bad):
    with pytest.raises(ValueError):
        x.audit(bad)


def test_counts_are_exact_tokens():
    log = (
        "SST_JFNK_V22 iteration=10 v25_accepted=1 accepted=0\n"
        "SST_JFNK_V22 iteration=20 v25_accepted=0 accepted=1\n"
        "CFDX nonlinear iteration 1 rejected; retry=1 alpha_u=0.7 alpha_p=0.3 reason=x\n"
    )
    r = x.audit(log)
    assert r["sst_internal_accepts"] == 1
    assert r["outer_rejections"] == 1
    with pytest.raises(ValueError):
        x.audit("SST_JFNK_V22 iteration=10 accepted=10\n")
    with pytest.raises(ValueError):
        x.audit("CFDX nonlinear iteration 01 rejected; retry=1\n")


@pytest.mark.parametrize(
    "kwargs",
    [
        {"min_commits": True},
        {"min_commits": 0},
        {"min_commits": "3"},
        {"tolerance": "1e-8"},
        {"tolerance": float("nan")},
        {"tolerance": True},
    ],
)
def test_invalid_parameters(kwargs):
    with pytest.raises(ValueError):
        x.audit(VALID, **kwargs)
    with pytest.raises(ValueError):
        x.audit(None)


def run_cli(tmp_path, log_text=VALID, extra=()):
    log = tmp_path / "log.txt"
    log.write_text(log_text, encoding="utf-8")
    return log, subprocess.run(
        [sys.executable, str(SCRIPT), str(log), *extra],
        check=False,
        capture_output=True,
        text=True,
        timeout=30,
    )


def test_cli_valid_and_invalid(tmp_path):
    _, ok = run_cli(tmp_path)
    assert ok.returncode == 0 and json.loads(ok.stdout)["qualified"]
    _, bad = run_cli(tmp_path, "GLOBAL_NONLINEAR_COMMITTED_V13 iteration=1\n")
    assert bad.returncode == 3
    assert json.loads(bad.stdout)["status"] == "FAIL_INVALID_EVIDENCE"
    assert "Traceback" not in bad.stderr


def test_cli_rejects_abbrev_duplicates_and_output_overwrite(tmp_path):
    log, _ = run_cli(tmp_path)
    for extra in (
        ["--out", str(tmp_path / "o.json")],
        ["--tolerance", "1e-8", "--tolerance", "1e-8"],
        ["--minimum-commits", "03"],
        ["--output", str(log)],
    ):
        proc = subprocess.run(
            [sys.executable, str(SCRIPT), str(log), *extra],
            check=False,
            capture_output=True,
            text=True,
            timeout=30,
        )
        assert proc.returncode == 2, extra
        assert "Traceback" not in proc.stderr
    assert log.read_text(encoding="utf-8") == VALID


@pytest.mark.skipif(not hasattr(os, "mkfifo"), reason="no FIFO")
def test_cli_fifo_does_not_block(tmp_path):
    fifo = tmp_path / "log.fifo"
    os.mkfifo(fifo)
    proc = subprocess.run(
        [sys.executable, str(SCRIPT), str(fifo)],
        check=False,
        capture_output=True,
        text=True,
        timeout=10,
    )
    assert proc.returncode == 3
    assert json.loads(proc.stdout)["status"] == "FAIL_INVALID_EVIDENCE"
