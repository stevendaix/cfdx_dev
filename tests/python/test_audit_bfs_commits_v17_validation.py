"""Fail-closed validation regressions for the V17 accepted-state audit."""

import json
import os
import subprocess
import sys
from pathlib import Path

import pytest

from scripts.audit_bfs_commits_v17 import audit, main

ROOT = Path(__file__).resolve().parents[2]
SCRIPT = ROOT / "scripts" / "audit_bfs_commits_v17.py"


def _v13(i=1, merit="0.6", converged=0):
    return (
        f"GLOBAL_NONLINEAR_COMMITTED_V13 iteration={i} U={merit} "
        "p_continuity=0.001 k=0.00001 omega=0.00001 nut_closure=0 "
        f"merit={merit} converged={converged} qualified=0"
    )


def _v14(i, merit, converged=0):
    return (
        f"GLOBAL_CONTRACTION_COMMITTED_V14 iteration={i} committed={i} "
        f"contractions={i - 1} merit={merit} converged={converged} qualified=0"
    )


def _paired(converged_last=0):
    lines = []
    for i, merit in enumerate(("1", "0.8", "0.6"), 1):
        converged = converged_last if i == 3 else 0
        lines += [_v13(i, merit, converged), _v14(i, merit, converged)]
    return "\n".join(lines)


@pytest.mark.parametrize(
    "line",
    [
        _v13() + " qualified=1",
        _v13().replace("qualified=0", "qualified=1 qualified=0"),
        _v13().replace("iteration=1", "iteration=2 iteration=1"),
        _v13() + " garbage",
        _v13() + " extra=1",
        _v13()
        .replace("U=0.6 p_continuity", "p_continuity=0.001 U=0.6 x")
        .replace("p_continuity=0.001 k=", "k="),
        _v13().replace("U=0.6", "U=+0.6"),
        _v13().replace("U=0.6", "U=00.6"),
        _v13().replace("U=0.6", "U=.6"),
        _v13().replace("U=0.6", "U=6_0e-2"),
        _v13().replace("U=0.6", "U=-0"),
        _v13().replace("U=0.6", "U=1e-999"),
        _v13().replace("iteration=1", "iteration=01"),
        _v13().replace("iteration=1", "iteration=10000001"),
        _v13().replace("converged=0", "converged=00"),
        _v13().replace("qualified=0", "qualified=00"),
        _v13().replace("merit=0.6", "merit=0.1"),  # merit hides U=0.6
        " " + _v13(),
        "\t" + _v13(),
        _v13() + "\x00",
    ],
)
def test_non_producer_v13_records_refused(line):
    with pytest.raises(ValueError):
        audit(line)


@pytest.mark.parametrize("bad", [None, 123, b"text"])
def test_non_text_log_refused_cleanly(bad):
    with pytest.raises(ValueError):
        audit(bad)


def test_v14_without_matching_v13_states_not_credited():
    record = audit(
        "\n".join(
            _v14(i, m, 1 if i == 3 else 0) for i, m in enumerate(("1", "0.8", "0.6"), 1)
        )
    )
    assert not record["strict_same_operator_contraction"]
    assert not record["fully_converged"]
    assert record["first_blocker"] == "NO_COMMITTED_U_P_K_OMEGA_STATE"


def test_mismatched_v13_v14_ledgers_not_credited():
    lines = [_v13(i, m) for i, m in enumerate(("3", "2", "1"), 10)]
    lines += [
        _v14(i, m, 1 if i == 3 else 0) for i, m in enumerate(("1", "0.8", "0.6"), 1)
    ]
    record = audit("\n".join(lines))
    assert not record["strict_same_operator_contraction"]
    assert not record["fully_converged"]


def test_paired_ledgers_still_credited():
    record = audit(_paired(converged_last=1))
    assert record["strict_same_operator_contraction"]
    assert record["fully_converged"]
    assert record["first_blocker"] == "NASA_WALL_MESH_QUALIFICATION_MISSING"


def _run_cli(*args):
    return subprocess.run(
        [sys.executable, str(SCRIPT), *args],
        capture_output=True,
        text=True,
        timeout=10,
        check=False,
    )


def test_cli_paired_success_and_no_overwrite_of_log(tmp_path):
    log = tmp_path / "run.log"
    log.write_text(_paired(converged_last=1) + "\n", encoding="utf-8")
    output = tmp_path / "out.json"
    assert main(["--log", str(log), "--output", str(output)]) == 0
    assert json.loads(output.read_text())["fully_converged"]
    before = log.read_text()
    assert main(["--log", str(log), "--output", str(log)]) == 2
    assert log.read_text() == before


def test_cli_refuses_symlink_log_and_output(tmp_path):
    target = tmp_path / "real.log"
    target.write_text(_paired(converged_last=1), encoding="utf-8")
    link = tmp_path / "link.log"
    link.symlink_to(target)
    output = tmp_path / "out.json"
    assert main(["--log", str(link), "--output", str(output)]) == 3
    assert json.loads(output.read_text())["status"] == "INVALID_EVIDENCE"
    out_link = tmp_path / "out-link.json"
    victim = tmp_path / "victim.json"
    victim.write_text("keep", encoding="utf-8")
    out_link.symlink_to(victim)
    assert main(["--log", str(target), "--output", str(out_link)]) == 2
    assert victim.read_text() == "keep"


@pytest.mark.skipif(not hasattr(os, "mkfifo"), reason="no FIFO support")
def test_cli_fifo_log_does_not_block(tmp_path):
    fifo = tmp_path / "run.fifo"
    os.mkfifo(fifo)
    result = _run_cli("--log", str(fifo), "--output", str(tmp_path / "out.json"))
    assert result.returncode == 3
    assert "Traceback" not in result.stderr


def test_cli_strict_arguments_and_clean_errors(tmp_path):
    log = tmp_path / "run.log"
    log.write_text(_v13(), encoding="utf-8")
    output = tmp_path / "out.json"
    for args in (
        ("--lo", str(log), "--output", str(output)),
        ("--log", str(log), "--log", str(log), "--output", str(output)),
        ("--log", str(log), "--output", str(output), "--bogus", "1"),
    ):
        result = _run_cli(*args)
        assert result.returncode == 2, args
        assert "Traceback" not in result.stderr
    blocker = tmp_path / "blocker"
    blocker.write_text("x", encoding="utf-8")
    result = _run_cli("--log", str(log), "--output", str(blocker / "out.json"))
    assert result.returncode == 2
    assert "Traceback" not in result.stderr
