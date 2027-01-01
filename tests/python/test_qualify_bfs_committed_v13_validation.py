"""Fail-closed validation for qualify_bfs_committed_v13.

Producer forms (steady_incompressible_solver.h):
  GLOBAL_NONLINEAR_V8 iteration=<iter> schur=<model> method=<0..5> U=<> ...
      merit=<> accepted=<0|1> v83_progress_only=<0|1> qualified=0
  GLOBAL_NONLINEAR_COMMITTED_V13 iteration=<iter> U=<> ... merit=<>
      converged=<0|1> qualified=0
  CFDX nonlinear iteration <iter> rejected; retry=<n>=1.. alpha_u=<>
      alpha_p=<> reason=<free text>
accepted (V8) and converged (COMMITTED) are the same global.converged.
"""

import json
import os
import subprocess
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts"))
import qualify_bfs_committed_v13 as mod
from qualify_bfs_committed_v13 import main, parse

SCRIPT = (
    Path(__file__).resolve().parents[2] / "scripts" / "qualify_bfs_committed_v13.py"
)

TRIAL = (
    "GLOBAL_NONLINEAR_V8 iteration=1 schur=pcd method=5 U=0.5 "
    "p_continuity=0.002 k=0.0001 omega=0.001 nut_closure=0 merit=0.5 "
    "accepted=0 v83_progress_only=0 qualified=0"
)
COMMIT = (
    "GLOBAL_NONLINEAR_COMMITTED_V13 iteration=1 U=0.5 p_continuity=0.002 "
    "k=0.0001 omega=0.001 nut_closure=0 merit=0.5 converged=0 qualified=0"
)
REJECT = (
    "CFDX nonlinear iteration 1 rejected; retry=1 alpha_u=0.35 "
    "alpha_p=0.15 reason=global merit grew"
)
GOOD = TRIAL + "\n" + COMMIT + "\n"


def trial(iteration=1, accepted=0, u="0.5"):
    return (
        TRIAL.replace("iteration=1", f"iteration={iteration}")
        .replace("accepted=0", f"accepted={accepted}")
        .replace("U=0.5", f"U={u}")
        .replace("merit=0.5", f"merit={u}")
    )


def commit(iteration=1, converged=0, u="0.5"):
    return (
        COMMIT.replace("iteration=1", f"iteration={iteration}")
        .replace("converged=0", f"converged={converged}")
        .replace("U=0.5", f"U={u}")
        .replace("merit=0.5", f"merit={u}")
    )


def test_nominal_unchanged():
    v = parse(REJECT + "\n" + GOOD)
    assert v["schema"] == "cfdx-bfs-committed-v13"
    assert v["trial_count"] == 1
    assert v["committed_count"] == 1
    assert v["rejected_retry_markers"] == 1
    assert v["uncommitted_trial_count"] == 0
    assert v["all_committed_converged"] is False
    assert v["physical_qualification"] is False
    assert v["committed_states"][0]["iteration"] == 1
    assert v["committed_states"][0]["converged"] is False
    assert v["committed_states"][0]["physical_qualified"] is False
    assert v["committed_states"][0]["fields"]["U"] == 0.5


def test_nominal_converged_and_scientific_forms():
    log = trial(accepted=1, u="5e-1") + "\n" + commit(converged=1, u="0.500000") + "\n"
    v = parse(log)
    assert v["all_committed_converged"] is True


@pytest.mark.parametrize(
    "log",
    [
        # extra / missing / reordered fields, bare tokens
        TRIAL + " extra=1\n" + COMMIT,
        TRIAL + " junk\n" + COMMIT,
        TRIAL.replace("schur=pcd ", "") + "\n" + COMMIT,
        TRIAL.replace("method=5 ", "") + "\n" + COMMIT,
        TRIAL.replace("accepted=0 ", "") + "\n" + COMMIT,
        TRIAL.replace("v83_progress_only=0 ", "") + "\n" + COMMIT,
        TRIAL.replace("U=0.5 p_continuity=0.002", "p_continuity=0.002 U=0.5")
        + "\n"
        + COMMIT,
        TRIAL + "\n" + COMMIT + " extra=1",
        TRIAL
        + "\n"
        + COMMIT.replace("converged=0 qualified=0", "qualified=0 converged=0"),
        # producer value domains
        TRIAL.replace("schur=pcd", "schur=junk") + "\n" + COMMIT,
        TRIAL.replace("method=5", "method=6") + "\n" + COMMIT,
        TRIAL.replace("method=5", "method=-1") + "\n" + COMMIT,
        TRIAL.replace("method=5", "method=05") + "\n" + COMMIT,
        TRIAL.replace("accepted=0", "accepted=2") + "\n" + COMMIT,
        TRIAL.replace("accepted=0", "accepted=true") + "\n" + COMMIT,
        TRIAL.replace("v83_progress_only=0", "v83_progress_only=2") + "\n" + COMMIT,
        TRIAL.replace("qualified=0", "qualified=1") + "\n" + COMMIT,
        TRIAL + "\n" + COMMIT.replace("converged=0", "converged=2"),
        TRIAL + "\n" + COMMIT.replace("qualified=0", "qualified=1"),
        # iteration coercions
        TRIAL.replace("iteration=1", "iteration=01") + "\n" + COMMIT,
        TRIAL.replace("iteration=1", "iteration=+1") + "\n" + COMMIT,
        TRIAL.replace("iteration=1", "iteration=1_0")
        + "\n"
        + COMMIT.replace("iteration=1", "iteration=10"),
        TRIAL.replace("iteration=1", "iteration=10000001")
        + "\n"
        + COMMIT.replace("iteration=1", "iteration=10000001"),
        # float coercions / non-producer forms
        TRIAL.replace("U=0.5", "U=+0.5") + "\n" + COMMIT,
        TRIAL.replace("U=0.5", "U=.5") + "\n" + COMMIT,
        TRIAL.replace("U=0.5", "U=5.") + "\n" + COMMIT.replace("U=0.5", "U=5"),
        TRIAL.replace("U=0.5", "U=0_5") + "\n" + COMMIT,
        TRIAL.replace("k=0.0001", "k=1e-999") + "\n" + COMMIT,
        TRIAL.replace("U=0.5", "U=nan") + "\n" + COMMIT,
        TRIAL.replace("U=0.5", "U=inf") + "\n" + COMMIT,
        TRIAL.replace("U=0.5", "U=-0.5") + "\n" + COMMIT,
        # spacing / anchoring
        TRIAL.replace("GLOBAL_NONLINEAR_V8 ", "GLOBAL_NONLINEAR_V8  ") + "\n" + COMMIT,
        TRIAL.replace("iteration=1 schur", "iteration=1\tschur") + "\n" + COMMIT,
        TRIAL + " \n" + COMMIT,
        " " + TRIAL + "\n" + COMMIT,
        "\t" + TRIAL + "\n" + COMMIT,
        "GLOBAL_NONLINEAR_V8",
        "GLOBAL_NONLINEAR_V8\t" + TRIAL.split(" ", 1)[1] + "\n" + COMMIT,
        TRIAL + "\n GLOBAL_NONLINEAR_COMMITTED_V13 " + COMMIT.split(" ", 1)[1],
        TRIAL + "\nGLOBAL_NONLINEAR_COMMITTED_V13",
    ],
)
def test_malformed_records_rejected(log):
    with pytest.raises(ValueError):
        parse(log)


@pytest.mark.parametrize(
    "log",
    [
        # accepted (trial) contradicts converged (commit): same producer flag
        trial(accepted=1) + "\n" + commit(converged=0),
        trial(accepted=0) + "\n" + commit(converged=1),
        # trial replayed at/below an already committed iteration
        GOOD + trial() + "\n",
        trial(2) + "\n" + commit(2) + "\n" + trial(1) + "\n",
        # trial iterations go backwards
        trial(2) + "\n" + trial(1) + "\n",
        # commit without trial / differing fields (already fail-closed)
        COMMIT,
        trial() + "\n" + commit(u="0.7"),
    ],
)
def test_incoherent_sequences_rejected(log):
    with pytest.raises(ValueError):
        parse(log)


@pytest.mark.parametrize(
    "line",
    [
        "CFDX nonlinear iteration junk rejected; retry=1 alpha_u=0.35 alpha_p=0.15 reason=x",
        "CFDX nonlinear iteration 01 rejected; retry=1 alpha_u=0.35 alpha_p=0.15 reason=x",
        "CFDX nonlinear iteration 0 rejected; retry=1 alpha_u=0.35 alpha_p=0.15 reason=x",
        "CFDX nonlinear iteration 1 rejected; retry=0 alpha_u=0.35 alpha_p=0.15 reason=x",
        "CFDX nonlinear iteration 1 rejected; retry=01 alpha_u=0.35 alpha_p=0.15 reason=x",
        "CFDX nonlinear iteration 1 rejected; retry=1 alpha_u=junk alpha_p=0.15 reason=x",
        "CFDX nonlinear iteration 1 rejected; retry=1 alpha_u=0 alpha_p=0.15 reason=x",
        "CFDX nonlinear iteration 1 rejected; retry=1 alpha_u=-0.35 alpha_p=0.15 reason=x",
        "CFDX nonlinear iteration 1 rejected; retry=1 alpha_u=+0.35 alpha_p=0.15 reason=x",
        "CFDX nonlinear iteration 1 rejected; retry=1 alpha_u=0.35 reason=x",
        "CFDX nonlinear iteration 1 rejected; retry=1 alpha_u=0.35 alpha_p=0.15",
        "CFDX nonlinear iteration 1 rejected; retry=1 alpha_u=0.35 alpha_p=0.15 reason=",
        "CFDX nonlinear iteration 1 rejected; retry=1 alpha_u=0.35 alpha_p=0.15 reason= x",
        "CFDX nonlinear iteration 1 not rejected; retry=1 alpha_u=0.35 alpha_p=0.15 reason=x",
        "CFDX nonlinear iteration 1 rejected retry=1 alpha_u=0.35 alpha_p=0.15 reason=x",
        " CFDX nonlinear iteration 1 rejected; retry=1 alpha_u=0.35 alpha_p=0.15 reason=x",
        "CFDX nonlinear iteration 1 rejected; retry=1 alpha_u=0.35 alpha_p=0.15 reason=x ",
    ],
)
def test_lax_rejection_markers_rejected(line):
    with pytest.raises(ValueError):
        parse(line + "\n" + GOOD)


def test_rejection_sequence_coherence():
    # retry counter strictly increases within one iteration
    with pytest.raises(ValueError):
        parse(REJECT + "\n" + REJECT + "\n" + GOOD)
    # no rejection at/below an already committed iteration
    with pytest.raises(ValueError):
        parse(GOOD + REJECT + "\n")
    # retry may skip (multisecant fallback increments without this marker)
    # and resets on the next iteration
    later = REJECT.replace("iteration 1", "iteration 2")
    v = parse(
        REJECT.replace("retry=1", "retry=2")
        + "\n"
        + GOOD
        + later
        + "\n"
        + trial(2)
        + "\n"
        + commit(2)
        + "\n"
    )
    assert v["rejected_retry_markers"] == 2
    assert v["committed_count"] == 2


@pytest.mark.parametrize("log", [None, 42, b"GLOBAL_NONLINEAR_V8", ["x"]])
def test_parse_rejects_non_string(log):
    with pytest.raises(ValueError):
        parse(log)


def test_parse_bounds(monkeypatch):
    with pytest.raises(ValueError):
        parse(GOOD + "\x00")
    with pytest.raises(ValueError):
        parse("x" * (mod.MAX_LINE_CHARS + 1))
    monkeypatch.setattr(mod, "MAX_LOG_BYTES", 16)
    with pytest.raises(ValueError):
        parse(GOOD)
    monkeypatch.setattr(mod, "MAX_LOG_BYTES", 512 * 1024 * 1024)
    monkeypatch.setattr(mod, "MAX_RECORDS", 1)
    with pytest.raises(ValueError):
        parse(GOOD)


def _write(tmp_path, text=GOOD, name="run.log"):
    path = tmp_path / name
    path.write_text(text)
    return path


def test_main_nominal_and_require_committed(tmp_path, capsys):
    log = _write(tmp_path)
    out = tmp_path / "nested" / "committed.json"
    assert main(["--log", str(log), "--output", str(out)]) == 0
    payload = json.loads(out.read_text())
    assert payload["committed_count"] == 1
    assert "committed= 1" in capsys.readouterr().out
    empty = _write(tmp_path, "no markers\n", "empty.log")
    assert main(["--log", str(empty), "--output", str(out), "--require-committed"]) == 3
    assert json.loads(out.read_text())["committed_count"] == 0
    bad = _write(tmp_path, COMMIT + "\n", "bad.log")
    before = out.read_text()
    assert main(["--log", str(bad), "--output", str(out)]) == 2
    assert out.read_text() == before  # failed parse never clobbers evidence


def test_cli_rejected(tmp_path):
    log = str(_write(tmp_path))
    out = str(tmp_path / "out.json")
    for argv in [
        ["--lo", log, "--output", out],
        ["--log", log, "--out", out],
        ["--log", log, "--output", out, "--require"],
        ["--log", log, "--log", log, "--output", out],
        [f"--log={log}", f"--log={log}", "--output", out],
        ["--log", log, "--output", out, "--require-committed", "--require-committed"],
        ["--log", log, "--output", out, "--unknown"],
        ["--log", log],
        [],
        [42],
        ["--log", None, "--output", out],
    ]:
        assert main(argv) == 2, argv
    assert main("not-a-list") == 2
    assert not Path(out).exists()


def test_main_rejects_non_utf8_and_symlinked_log(tmp_path):
    log = tmp_path / "run.log"
    log.write_bytes(GOOD.encode() + b"\xff\xfe\n")
    out = tmp_path / "out.json"
    assert main(["--log", str(log), "--output", str(out)]) == 2
    assert not out.exists()
    real = _write(tmp_path, GOOD, "real.log")
    link = tmp_path / "link.log"
    link.symlink_to(real)
    assert main(["--log", str(link), "--output", str(out)]) == 2
    assert not out.exists()


def test_output_never_clobbers_log_or_symlink_target(tmp_path):
    log = _write(tmp_path)
    assert main(["--log", str(log), "--output", str(log)]) == 2
    assert log.read_text() == GOOD
    victim = tmp_path / "victim.txt"
    victim.write_text("keep\n")
    link = tmp_path / "out.json"
    link.symlink_to(victim)
    assert main(["--log", str(log), "--output", str(link)]) == 2
    assert victim.read_text() == "keep\n"
    # hard link to the log is the same file too
    hard = tmp_path / "hard.json"
    os.link(log, hard)
    assert main(["--log", str(log), "--output", str(hard)]) == 2
    assert log.read_text() == GOOD


def test_output_parent_symlink_rejected(tmp_path):
    log = _write(tmp_path)
    real_dir = tmp_path / "real"
    real_dir.mkdir()
    link_dir = tmp_path / "linkdir"
    link_dir.symlink_to(real_dir, target_is_directory=True)
    assert main(["--log", str(log), "--output", str(link_dir / "out.json")]) == 2
    assert not (real_dir / "out.json").exists()


def _run_cli(args):
    return subprocess.run(
        [sys.executable, str(SCRIPT), *args],
        capture_output=True,
        text=True,
        timeout=10,
        check=False,
    )


@pytest.mark.skipif(not hasattr(os, "mkfifo"), reason="no FIFO support")
def test_fifo_log_and_output_do_not_block(tmp_path):
    fifo = tmp_path / "run.fifo"
    os.mkfifo(fifo)
    result = _run_cli(["--log", str(fifo), "--output", str(tmp_path / "out.json")])
    assert result.returncode == 2
    log = _write(tmp_path)
    out_fifo = tmp_path / "out.fifo"
    os.mkfifo(out_fifo)
    result = _run_cli(["--log", str(log), "--output", str(out_fifo)])
    assert result.returncode == 2


def test_oversized_log_rejected(tmp_path, monkeypatch):
    log = _write(tmp_path)
    monkeypatch.setattr(mod, "MAX_LOG_BYTES", 16)
    out = tmp_path / "out.json"
    assert main(["--log", str(log), "--output", str(out)]) == 2
    assert not out.exists()
