"""Fail-closed validation for the V28 first-attempt diagnostic."""

from __future__ import annotations

import json
import os
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts"))

import diagnose_bfs_sst_v28 as v28
from diagnose_bfs_sst_v28 import first_attempt, main


def trace(**overrides: str) -> str:
    fields = {
        "iteration": "10",
        "v26_active": "1",
        "v27_active": "1",
        "v28_active": "1",
        "v28_rescue_probe": "0",
        "v28_accepted": "1",
        "v28_candidates": "3",
        "v28_evaluations": "10",
        "v28_linf": "0.7",
        "v28_l2": "0.4",
        "v28_rho": "0.8",
        "v28_jacobi_weight": "0.5",
        "v28_step": "0.5",
        "v28_radius_before": "0.5",
        "v28_radius_after": "0.5",
        "v28_committed": "0",
        "v28_commit_log_step": "0",
        "v28_commit_rho": "0",
        "v28_commit_source": "none",
        "v27_accepted": "1",
        "v27_ratio": "0.8",
        "v26_l2_before": "0.6",
        "old_merit": "0.9",
        "new_merit": "0.6",
        "alpha": "1",
        "selected": "jfnk",
        "accepted": "1",
        "qualified": "0",
    }
    fields.update(overrides)
    body = " ".join(f"{key}={value}" for key, value in fields.items() if value)
    return f"SST_JFNK_V22 {body}\n"


def rejected(**overrides: str) -> str:
    """Producer sentinels for a blend search that accepted nothing."""
    base = {
        "v28_accepted": "0",
        "v28_candidates": "0",
        "v28_linf": "inf",
        "v28_l2": "inf",
        "v28_rho": "0",
        "v28_jacobi_weight": "0",
        "v28_step": "0",
    }
    base.update(overrides)
    return trace(**base)


def committed_v28(**overrides: str) -> str:
    base = {
        "selected": "sst_adaptive_trust_v28",
        "v28_committed": "1",
        "v28_commit_source": "v28",
        "v28_commit_log_step": "0.5",
        "v28_commit_rho": "0.8",
        "v28_radius_after": "1.0",
    }
    base.update(overrides)
    return trace(**base)


def test_nominal_and_producer_variants_accepted():
    result = first_attempt(trace())
    assert result["v28_accepted"] and not result["v28_committed"]
    assert result["v28_evaluations"] == 10 and result["v28_candidates"] == 3
    assert not result["sst_converged"] and not result["bfs_converged"]
    assert not result["nasa_validated"]
    # Later experimental branches the producer can select.
    for branch in ("sst_pseudo_transient_v29", "sst_coupled_ptc_v30"):
        assert first_attempt(trace(selected=branch))["selected"] == branch
    # Committed V28 step saturating the radius expands it (rho >= 0.75).
    assert first_attempt(committed_v28())["v28_committed"]
    # Committed V27 step with its log step recorded expands it too.
    v27_commit = trace(
        selected="sst_subspace_trust_v27",
        v28_committed="1",
        v28_commit_source="v27",
        v28_commit_log_step="0.5",
        v28_commit_rho="0.8",
        v28_radius_after="1.0",
    )
    assert first_attempt(v27_commit)["v28_committed"]
    # Low rho contracts the radius on commit.
    low = committed_v28(v28_rho="0.1", v28_commit_rho="0.1", v28_radius_after="0.25")
    assert first_attempt(low)["radius_after"] == 0.25
    # Unaccepted blend with producer sentinels; V27 may still commit.
    assert not first_attempt(rejected())["v28_accepted"]
    v27_only = rejected(
        selected="sst_subspace_trust_v27",
        v28_committed="1",
        v28_commit_source="v27",
        v28_commit_log_step="0.5",
        v28_commit_rho="0.8",
        v28_radius_after="1.0",
    )
    assert first_attempt(v27_only)["v28_committed"]
    # Total rejection shrinks the radius, accepted blend or not.
    none = trace(
        selected="none",
        accepted="0",
        alpha="0",
        new_merit="0.9",
        v28_radius_after="0.25",
    )
    assert first_attempt(none)["selected"] == "none"
    none_inactive = rejected(
        selected="none",
        accepted="0",
        alpha="0",
        new_merit="0.9",
        v28_radius_after="0.25",
    )
    assert first_attempt(none_inactive)["selected"] == "none"
    # Rows before iteration 10 and a canonical rejection afterwards.
    log = (
        "SST_JFNK_V22 iteration=9 qualified=0\n"
        + trace()
        + "CFDX nonlinear iteration 1 rejected; retry=1 alpha_u=0.5 reason=x\n"
        + "SST_JFNK_V22 iteration=10 qualified=1\n"
    )
    assert first_attempt(log)["selected"] == "jfnk"


@pytest.mark.parametrize(
    "log",
    [
        trace(iteration="100"),  # substring match used to accept this
        trace(iteration="010"),
        trace(iteration="0"),
        trace(iteration=""),
        trace(qualified="1"),
        trace(qualified=""),
        trace(v28_active="2"),
        trace(v27_active="0"),
        trace(v26_active="0"),
        trace(v28_accepted="2"),
        trace(v28_accepted=""),
        trace(v28_committed="yes"),
        trace(v27_accepted="2"),
        trace(accepted="0"),  # contradicts selected branch
        trace(accepted="2"),
        trace(selected="none", accepted="0", alpha="0"),  # merit changed
        trace(selected="none", accepted="0", alpha="0", new_merit="0.9"),
        # ^ total rejection must shrink the radius (still 0.5 here)
        trace(selected="unknown_branch"),
        trace(selected=""),
        trace(alpha="99"),
        trace(alpha="0"),  # selection with no step
        trace(alpha="0.3"),  # not a producer line-search alpha
        trace(old_merit="-0.9", new_merit="-1.4"),
        trace(old_merit="0"),
        trace(new_merit="-0.1"),
        trace(old_merit="0_9"),
        trace(old_merit="+0.9"),
        trace(old_merit="1e999"),
        trace(old_merit="1e-999"),
        trace(v26_l2_before="0"),
        trace(v26_l2_before="-0.6"),
        trace(v28_evaluations="10.9"),
        trace(v28_evaluations="11"),  # producer evaluates at most 10 trials
        trace(v28_evaluations="1e308"),
        trace(v28_candidates="7"),  # at most 6 admissible blend trials
        trace(v28_candidates="0"),  # accepted but no admissible candidate
        trace(v28_candidates="3.9"),
        trace(v28_radius_before="0.01"),
        trace(v28_radius_after="1.6"),
        trace(v28_radius_after="0.25"),  # uncommitted selection, radius moved
        trace(v27_accepted="0"),  # blend requires an accepted V27 candidate
        trace(v28_jacobi_weight="0.3"),  # producer blends are 25/50/75
        trace(v28_jacobi_weight="0"),
        trace(v28_jacobi_weight="1"),
        trace(v28_step="0"),
        trace(v28_step="0.500000004"),  # beyond radius*(1+1e-9)
        trace(v28_rho="0.001"),
        trace(v28_rho="-0.8"),
        trace(v28_linf="-0.7"),
        trace(v28_linf="0.8999999999"),  # inside the 1e-9*step gate margin
        trace(v28_l2="0.5999999999"),
        trace(v28_commit_source="bogus"),
        trace(v28_commit_source="v28"),  # source without commit
        trace(v28_commit_rho="0.8"),  # commit evidence without commit
        rejected(v28_linf="0.7"),  # finite proposal, not accepted
        rejected(v28_l2="0.4"),
        rejected(v28_rho="0.8"),
        rejected(v28_jacobi_weight="0.5"),
        rejected(v28_step="0.5"),
        rejected(v28_candidates="1"),
        rejected(selected="sst_adaptive_trust_v28"),
        committed_v28(v28_radius_after="0.7"),  # not a policy outcome
        committed_v28(v28_step="0.3", v28_commit_log_step="0.3"),
        # ^ rho >= 0.75 but step does not saturate: no expansion
        committed_v28(v28_rho="0.1", v28_commit_rho="0.1"),  # must contract
        committed_v28(v28_rho="0.5", v28_commit_rho="0.5"),  # must keep radius
        committed_v28(v28_commit_rho="0.7"),  # contradicts v28_rho
        committed_v28(v28_commit_log_step="0.4"),  # contradicts v28_step
        committed_v28(alpha="0.5"),  # commit requires the full step
        trace(
            selected="sst_subspace_trust_v27",
            v28_committed="1",
            v28_commit_source="v28",
        ),  # source contradicts selection
        trace(
            selected="sst_subspace_trust_v27",
            v28_committed="1",
            v28_commit_source="v27",
            v27_ratio="0.001",
        ),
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
    log = tmp_path / "v28.log"
    log.write_text(trace(), encoding="utf-8")
    assert main([str(log)]) == 0
    payload = json.loads(capsys.readouterr().out)
    assert payload["v28_accepted"] is True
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
        [sys.executable, str(ROOT / "scripts" / "diagnose_bfs_sst_v28.py"), str(fifo)],
        capture_output=True,
        text=True,
        timeout=20,
        check=False,
    )
    assert proc.returncode == 2
    assert "Traceback" not in proc.stderr


def test_log_size_cap(monkeypatch, tmp_path, capsys):
    monkeypatch.setattr(v28, "_MAX_LOG_BYTES", 16)
    log = tmp_path / "big.log"
    log.write_text(trace(), encoding="utf-8")
    assert main([str(log)]) == 2
    capsys.readouterr()
