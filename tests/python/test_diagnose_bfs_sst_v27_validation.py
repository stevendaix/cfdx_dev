"""Fail-closed validation for the V27 first-attempt diagnostic."""

from __future__ import annotations

import json
import os
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts"))

import diagnose_bfs_sst_v27 as v27
from diagnose_bfs_sst_v27 import first_attempt, main


def trace(**overrides: str) -> str:
    fields = {
        "iteration": "10",
        "v26_active": "1",
        "v27_active": "1",
        "v27_bases": "4",
        "v27_evaluations": "30",
        "v27_valid": "16",
        "v27_accepted": "1",
        "v27_linf": "0.4",
        "v27_l2": "0.3",
        "v27_radius": "0.5",
        "v27_ratio": "0.3",
        "v27_slope": "-0.2",
        "v27_choice": "projected_l2_cauchy",
        "v26_l2_before": "0.6",
        "old_merit": "0.9",
        "new_merit": "0.4",
        "selected": "sst_subspace_trust_v27",
        "accepted": "1",
        "qualified": "0",
    }
    fields.update(overrides)
    body = " ".join(f"{key}={value}" for key, value in fields.items() if value)
    return f"SST_JFNK_V22 {body}\n"


def rejected(**overrides: str) -> str:
    """Producer sentinels for a search that accepted nothing."""
    base = {
        "v27_accepted": "0",
        "v27_linf": "inf",
        "v27_l2": "inf",
        "v27_radius": "0",
        "v27_ratio": "0",
        "v27_slope": "0",
        "v27_choice": "none",
        "selected": "picard",
    }
    base.update(overrides)
    return trace(**base)


def test_nominal_and_producer_variants_accepted():
    result = first_attempt(trace())
    assert result["v27_accepted"] and result["v27_selected"]
    assert result["v27_bases"] == 4 and result["v27_evaluations"] == 30
    # Two bases is legitimate: spatial/Picard may both be inadmissible,
    # leaving only the two active-coordinate bases.
    assert first_attempt(trace(v27_bases="2"))["v27_bases"] == 2
    # Later experimental branches the producer can select.
    for branch in (
        "sst_adaptive_trust_v28",
        "sst_pseudo_transient_v29",
        "sst_coupled_ptc_v30",
    ):
        assert not first_attempt(trace(selected=branch))["v27_selected"]
    # Unaccepted search with producer sentinels, other branch selected.
    assert not first_attempt(rejected())["v27_accepted"]
    # No selection: merit unchanged.
    none = rejected(selected="none", accepted="0", new_merit="0.9")
    assert first_attempt(none)["physical_linf_after"] == 0.9
    # Rows before iteration 10 and a canonical rejection afterwards.
    log = (
        "SST_JFNK_V22 iteration=9 qualified=0\n"
        + trace()
        + "CFDX nonlinear iteration 1 rejected; retry=1 alpha_u=0.5 reason=x\n"
        + "SST_JFNK_V22 iteration=10 qualified=1\n"
    )
    assert first_attempt(log)["v27_selected"]


@pytest.mark.parametrize(
    "log",
    [
        trace(iteration="100"),  # substring match used to accept this
        trace(iteration="010"),
        trace(iteration="0"),
        trace(iteration=""),
        trace(qualified="1"),
        trace(qualified=""),
        trace(v27_active="2"),
        trace(v26_active=""),
        trace(v27_accepted="2", selected="picard"),
        trace(v27_accepted="01", selected="picard"),
        trace(v27_accepted="", selected="picard"),
        trace(accepted="0"),  # contradicts selected branch
        trace(accepted="2"),
        trace(selected="none", accepted="0"),  # merit changed, none selected
        trace(selected="unknown_branch"),
        trace(selected=""),
        trace(
            old_merit="-0.9",
            new_merit="-1.4",
            selected="picard",
            v27_accepted="0",
            v27_linf="inf",
            v27_l2="inf",
            v27_radius="0",
            v27_ratio="0",
            v27_slope="0",
            v27_choice="none",
        ),
        trace(old_merit="0"),
        trace(new_merit="-0.1"),
        trace(old_merit="0_9"),
        trace(old_merit="+0.9"),
        trace(old_merit="1e999"),
        trace(old_merit="1e-999"),
        trace(v26_l2_before="0"),
        trace(v26_l2_before="-0.6"),
        trace(v27_bases="1"),
        trace(v27_bases="5"),
        trace(v27_bases="4.0"),
        trace(v27_evaluations="30.9"),
        trace(v27_evaluations="3_0"),
        trace(v27_evaluations="-1"),
        trace(v27_evaluations="1e308"),
        trace(v27_evaluations=""),
        trace(v27_valid="99"),  # more valid trials than evaluations
        trace(v27_valid="-1"),
        trace(v27_valid=""),
        trace(v27_valid="0"),  # accepted but no valid trial
        trace(v27_radius="0"),
        trace(v27_radius="1.6"),
        trace(v27_ratio="0.001"),
        trace(v27_slope="0"),
        trace(v27_linf="-0.4"),
        trace(v27_l2="-0.3"),
        trace(v27_choice="none"),
        trace(v27_choice="bogus"),
        rejected(v27_linf="0.4"),  # finite proposal, not accepted
        rejected(v27_l2="0.3"),
        rejected(v27_radius="0.5"),
        rejected(v27_ratio="0.3"),
        rejected(v27_slope="-0.2"),
        rejected(v27_choice="projected_l2_cauchy"),
        rejected(selected="sst_subspace_trust_v27"),
        "SST_JFNK_V22 iteration=9 qualified=1\n" + trace(),
        trace() + trace(),  # duplicate iteration-10 record
        trace() + "SST_JFNK_V22 iteration=9 qualified=0\n",
        "note=x " + trace(),  # embedded marker is not a record
        "CFDX nonlinear iteration 1 rejected retry=1\n" + trace(),
        trace().replace("qualified=0", "qualified=1 qualified=0"),
        "",
        "no records here\n",
    ],
)
def test_forged_or_corrupt_evidence_rejected(log):
    with pytest.raises(ValueError):
        first_attempt(log)


def test_non_text_log_rejected():
    with pytest.raises(ValueError):
        first_attempt(b"bytes")  # type: ignore[arg-type]


def test_cli_round_trip_and_clean_errors(tmp_path, capsys):
    log = tmp_path / "v27.log"
    log.write_text(trace(), encoding="utf-8")
    assert main([str(log)]) == 0
    payload = json.loads(capsys.readouterr().out)
    assert payload["v27_selected"] is True
    assert main([str(tmp_path / "missing.log")]) == 2
    bad = tmp_path / "bad.log"
    bad.write_bytes(b"\xff\xfe")
    assert main([str(bad)]) == 2
    assert main([]) == 2
    capsys.readouterr()


def test_cli_fifo_does_not_block(tmp_path):
    fifo = tmp_path / "log.fifo"
    os.mkfifo(fifo)
    proc = subprocess.run(
        [sys.executable, str(ROOT / "scripts" / "diagnose_bfs_sst_v27.py"), str(fifo)],
        capture_output=True,
        text=True,
        timeout=20,
        check=False,
    )
    assert proc.returncode == 2
    assert "Traceback" not in proc.stderr


def test_log_size_cap(monkeypatch, tmp_path, capsys):
    monkeypatch.setattr(v27, "_MAX_LOG_BYTES", 16)
    log = tmp_path / "big.log"
    log.write_text(trace(), encoding="utf-8")
    assert main([str(log)]) == 2
    capsys.readouterr()
