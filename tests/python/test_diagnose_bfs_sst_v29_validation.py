import os
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts"))
from diagnose_bfs_sst_v29 import first_attempt, main


def row(**over):
    fields = {
        "iteration": "10",
        "v29_active": "1",
        "v29_probe": "1",
        "v29_cfl_before": "0.5",
        "v29_cfl_after": "0.5",
        "v29_shifted": "1355",
        "v29_wall_skip": "69",
        "v29_linf": "0.895",
        "v29_l2": "0.17",
        "v29_available": "1",
        "v29_reason": "dual_descending",
        "v26_l2_before": "0.178",
        "alpha": "1",
        "old_merit": "0.926",
        "new_merit": "0.890",
        "selected": "jfnk",
        "accepted": "1",
        "qualified": "0",
    }
    fields.update(over)
    return "SST_JFNK_V22 " + " ".join(f"{k}={v}" for k, v in fields.items())


def stall(**over):
    fields = {
        "iteration": "27",
        "identical_steps": "3",
        "k_local_relative": "0.82",
        "omega_local_relative": "0.5",
        "target": "1e-8",
        "accepted": "0",
        "qualified": "0",
    }
    fields.update(over)
    return "SST_FP64_PRECISION_STALL_V14 " + " ".join(
        f"{k}={v}" for k, v in fields.items()
    )


def trace(*lines):
    return "\n".join(lines or (row(), stall())) + "\n"


def inactive_row(**over):
    base = {
        "v29_active": "0",
        "v29_probe": "0",
        "v29_shifted": "0",
        "v29_wall_skip": "0",
        "v29_linf": "inf",
        "v29_l2": "inf",
        "v29_available": "0",
        "v29_reason": "disabled",
    }
    base.update(over)
    return row(**base)


def unavailable_row(**over):
    base = {
        "v29_linf": "inf",
        "v29_l2": "inf",
        "v29_available": "0",
        "v29_reason": "V29",
    }
    base.update(over)
    return row(**base)


def test_nominal_and_v30_selection_accepted():
    r = first_attempt(trace(), expected_active=True)
    assert r["v29_eligible"] and r["shifted_transport_rows"] == 1355
    r = first_attempt(
        trace(row(selected="sst_coupled_ptc_v30"), stall()), expected_active=True
    )
    assert r["method_selected"] == "sst_coupled_ptc_v30"
    r = first_attempt(trace(inactive_row(), stall()), expected_active=False)
    assert not r["v29_active"] and r["candidate_linf"] is None


def test_selected_v29_cfl_policy():
    # gain (0.926-0.890)/0.926 < 0.1 -> CFL x1.25
    ok = row(selected="sst_pseudo_transient_v29", v29_cfl_after="0.625")
    assert first_attempt(trace(ok, stall()), expected_active=True)["v29_selected"]
    for bad_after in ("0.5", "1", "0.25"):
        bad = row(selected="sst_pseudo_transient_v29", v29_cfl_after=bad_after)
        with pytest.raises(ValueError):
            first_attempt(trace(bad, stall()), expected_active=True)
    # gain > 0.1 -> CFL x2, capped at 16
    ok = row(
        selected="sst_pseudo_transient_v29",
        new_merit="0.8",
        v29_cfl_before="10",
        v29_cfl_after="16",
    )
    assert first_attempt(trace(ok, stall()), expected_active=True)["v29_selected"]


@pytest.mark.parametrize(
    "bad",
    [
        row(v29_probe="0"),  # active at iteration 10 always probes
        row(v29_probe="2"),
        row(v29_available="yes"),
        row(alpha="0"),
        row(alpha="0.3"),
        row(new_merit="0.9259999999"),  # inside 1-1e-9*alpha gate
        row(new_merit="0.9"),  # worse than available candidate trial 0.895
        row(v29_linf="-0.1"),
        row(v29_l2="-0.1"),
        row(v26_l2_before="-0.178"),
        row(v29_shifted="1355.9"),
        row(v29_wall_skip="69.5"),
        row(v29_shifted="0"),
        row(old_merit="0_926"),
        row(old_merit="+0.926"),
        row(new_merit="1e-999"),
        row(v29_cfl_before="0.001"),
        row(v29_cfl_after="32"),
        row(accepted="0"),
        row(selected="none"),
        row(v29_reason="disabled"),
    ],
)
def test_rejects_forged_iteration_10(bad):
    with pytest.raises(ValueError):
        first_attempt(trace(bad, stall()), expected_active=True)


@pytest.mark.parametrize(
    "bad",
    [
        inactive_row(v29_shifted="1355"),
        inactive_row(v29_linf="0.895", v29_l2="0.17"),
        inactive_row(v29_reason="dual_descending"),
        inactive_row(v29_cfl_after="1"),
        inactive_row(v29_probe="1"),
    ],
)
def test_rejects_forged_inactive(bad):
    with pytest.raises(ValueError):
        first_attempt(trace(bad, stall()), expected_active=False)


def test_unavailable_proposal_states():
    assert not first_attempt(trace(unavailable_row(), stall()), expected_active=True)[
        "v29_eligible"
    ]
    # measured but dual-failing candidate is producer-coherent
    measured = unavailable_row(v29_linf="0.94", v29_l2="0.17")
    assert not first_attempt(trace(measured, stall()), expected_active=True)[
        "v29_eligible"
    ]
    for bad in (
        unavailable_row(v29_reason="disabled"),
        unavailable_row(v29_reason="dual_descending"),
        unavailable_row(v29_linf="0.895", v29_l2="0.17"),  # would be available
        unavailable_row(v29_linf="0.94"),  # l2 still inf sentinel
        unavailable_row(v29_shifted="0", v29_wall_skip="69"),
    ):
        with pytest.raises(ValueError):
            first_attempt(trace(bad, stall()), expected_active=True)


def test_duplicate_and_earlier_rows_not_ignored():
    dup = row() + " qualified=1"
    with pytest.raises(ValueError):
        first_attempt(trace(dup, stall()), expected_active=True)
    earlier = row(iteration="9", qualified="1")
    with pytest.raises(ValueError):
        first_attempt(trace(earlier, row(), stall()), expected_active=True)
    second_tenth = row(selected="picard")
    with pytest.raises(ValueError):
        first_attempt(trace(row(), second_tenth, stall()), expected_active=True)
    with pytest.raises(ValueError):
        first_attempt(trace(row(iteration="11"), row(), stall()), expected_active=True)


@pytest.mark.parametrize(
    "bad_stall",
    [
        stall(iteration="9"),
        stall(iteration="27.9"),
        stall(identical_steps="2"),
        stall(identical_steps="3.0"),
        stall(k_local_relative="-0.82"),
        stall(target="0"),
        stall(qualified="1"),
        stall(accepted="1"),
    ],
)
def test_rejects_forged_stall(bad_stall):
    with pytest.raises(ValueError):
        first_attempt(trace(row(), bad_stall), expected_active=True)


def test_rejection_before_stall_ends_first_attempt():
    log = trace(
        row(),
        "CFDX nonlinear iteration 3 rejected; retry=1",
        stall(),
    )
    with pytest.raises(ValueError):
        first_attempt(log, expected_active=True)


def test_cli_bounded_and_clean_errors(tmp_path):
    log = tmp_path / "log.txt"
    log.write_text(trace())
    out = tmp_path / "out.json"
    assert main([str(log), "--v29", "on", "--out", str(out)]) == 0
    assert '"v29_eligible": true' in out.read_text()
    assert main([str(tmp_path / "absent"), "--v29", "on"]) == 2
    if hasattr(os, "mkfifo"):
        fifo = tmp_path / "fifo"
        os.mkfifo(fifo)
        assert main([str(fifo), "--v29", "on"]) == 2
    bad = tmp_path / "bad.txt"
    bad.write_bytes(b"\xff\xfe")
    assert main([str(bad), "--v29", "on"]) == 2
