import os
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts"))
import compare_bfs_sst_v28 as mod
from compare_bfs_sst_v28 import compare, trajectory

MARKER = "CFDX nonlinear iteration 1 rejected; retry=1 alpha_u=0.5 reason=gate\n"


def row(
    iteration=1,
    active="0",
    rescue="0",
    committed="0",
    source="none",
    alpha="1",
    old="0.9",
    new="0.6",
    selected="jfnk",
    accepted="1",
    qualified="0",
):
    return (
        f"SST_JFNK_V22 iteration={iteration} v28_active={active} "
        f"v28_rescue_probe={rescue} v28_committed={committed} "
        f"v28_commit_source={source} alpha={alpha} old_merit={old} "
        f"new_merit={new} selected={selected} accepted={accepted} "
        f"qualified={qualified}\n"
    )


def log(active="0", **kw):
    return (
        row(1, active=active, **kw)
        + row(10, active=active, old="0.6", new="0.5")
        + row(20, active=active, old="0.5", new="0.4")
        + MARKER
    )


def test_nominal_compare_and_v29_v30_selection():
    result = compare(log("0"), log("1"))
    assert result["extra_linf_contraction_after_stall"] == 0.0
    assert not result["converged"] and not result["qualified"]
    assert trajectory(log("0", selected="sst_pseudo_transient_v29"), False)
    assert trajectory(log("0", selected="sst_coupled_ptc_v30"), False)


@pytest.mark.parametrize(
    "bad",
    [
        # Marker must be the canonical anchored iteration-1 record.
        log().replace(MARKER, "noise CFDX nonlinear iteration 1 rejected\n"),
        log().replace(MARKER, MARKER.replace("iteration 1", "iteration 7")),
        log().replace(MARKER, MARKER.replace("retry=1", "retry=x")),
        log().replace(MARKER, "CFDX nonlinear iteration 1 rejected\n"),
        # Embedded (unanchored) trace records are not producer records.
        log().replace("SST_JFNK_V22 iteration=1", "x SST_JFNK_V22 iteration=1"),
        # Forged qualification / flags must not be reinterpreted.
        log(qualified="1"),
        log(active="2"),
        log(committed="2"),
        log(rescue="2"),
        log(accepted="0"),
        # Coerced numbers are not canonical producer numbers.
        log().replace("iteration=1 ", "iteration=01 ", 1),
        log().replace("iteration=10", "iteration=1_0"),
        log(old="+0.9"),
        log(old="0_9"),
        log(new="1e-999"),  # underflows to a forged zero merit
        log(old="0", new="0", selected="none", alpha="0", accepted="0"),
        # Merit gate: descent must clear 1 - 1e-9 * alpha, none is exact.
        log().replace("new_merit=0.6", "new_merit=0.8999999999", 1),
        log(selected="none", alpha="0", accepted="0").replace(
            "new_merit=0.6", "new_merit=0.600000001", 1
        ),
        log(alpha="0.3"),
        log(alpha="0"),
        # Commit coherence: source matches selection, alpha=1, v28 active.
        log(
            active="1",
            selected="sst_subspace_trust_v27",
            committed="1",
            source="v28",
        ),
        log(source="v28"),
        log(
            active="1",
            selected="sst_adaptive_trust_v28",
            committed="1",
            source="v28",
            alpha="0.5",
        ),
        log(selected="sst_subspace_trust_v27", committed="1", source="v27"),
        log(selected="sst_adaptive_trust_v28"),
        # Rescue probe requires v28 active, off-cadence iteration, prior stall.
        log(rescue="1"),
        row(1) + row(2, active="1", rescue="1") + MARKER,
        row(1, active="1")
        + row(11, active="1", rescue="1", old="0.6", new="0.5")
        + MARKER,
        # A logged accepted off-cadence row is not a producer emission.
        row(1) + row(2, old="0.6", new="0.5") + MARKER,
        # Duplicate keys must not hide an earlier claim.
        log().replace("qualified=0", "qualified=1 qualified=0", 1),
    ],
)
def test_trajectory_refuses_forged_evidence(bad):
    with pytest.raises(ValueError):
        trajectory(bad, "v28_active=1" in bad.splitlines()[0])


def test_rescue_after_stall_and_commit_accepted():
    text = (
        row(1, active="1")
        + row(10, active="1", old="0.6", new="0.5")
        + row(
            20,
            active="1",
            old="0.5",
            new="0.5",
            selected="none",
            alpha="0",
            accepted="0",
        )
        + row(
            21,
            active="1",
            rescue="1",
            committed="1",
            source="v28",
            old="0.5",
            new="0.3",
            selected="sst_adaptive_trust_v28",
        )
        + MARKER
    )
    result = trajectory(text, True)
    assert result["trace"][-1]["v28_rescue_probe"]
    assert result["trace"][-1]["v28_committed"]


def test_compare_refuses_pre_rescue_mismatch_and_bad_types():
    with pytest.raises(ValueError):
        compare(log("0"), log("1").replace("new_merit=0.5", "new_merit=0.45", 1))
    with pytest.raises(ValueError):
        trajectory(b"bytes", False)  # type: ignore[arg-type]
    with pytest.raises(ValueError):
        trajectory(log(), 1)  # type: ignore[arg-type]


def test_cli_bounded_and_non_destructive(tmp_path, capsys):
    off = tmp_path / "off.log"
    on = tmp_path / "on.log"
    off.write_text(log("0"))
    on.write_text(log("1"))
    assert mod.main([str(off), str(on)]) == 0
    assert '"qualified": false' in capsys.readouterr().out
    # Output must not overwrite an input log.
    assert mod.main([str(off), str(on), "-o", str(off)]) == 2
    assert off.read_text() == log("0")
    # Missing / invalid UTF-8 inputs fail cleanly, no traceback.
    assert mod.main([str(tmp_path / "absent"), str(on)]) == 2
    bad = tmp_path / "bad.log"
    bad.write_bytes(b"\xff\xfe")
    assert mod.main([str(bad), str(on)]) == 2
    assert "Traceback" not in capsys.readouterr().err
    if hasattr(os, "mkfifo"):
        fifo = tmp_path / "fifo.log"
        os.mkfifo(fifo)
        assert mod.main([str(fifo), str(on)]) == 2
