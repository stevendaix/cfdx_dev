"""Fail-closed validation for the V23 first-attempt diagnostic.

Producer contract (sst_solver.h): one SST_JFNK_V22 record at iteration
10 with 0/1 flags, canonical numbers, ``inf`` linear-residual sentinels
for unprobed/unavailable candidates and a trailing ``qualified=0``;
transport/gates records at iteration 10 (the diagnostic max-iteration
budget) with ``qualified_bfs=0``. A proposed candidate passed the
producer's 0.25 true-linear-residual gate. Only a canonical anchored
rejection record ends the first attempt.
"""

import os
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts"))
from diagnose_bfs_sst_v23 import compare, first_retry_samples, main


def log(block=True, selected="jfnk", suffix=None):
    if suffix is None:
        suffix = (
            "CFDX nonlinear iteration 1 rejected; retry=1 alpha_u=1 "
            "alpha_p=1 reason=rollback\n"
            "SST_JFNK_V22 iteration=10 selected=jfnk_block qualified=1"
        )
    return "\n".join(
        [
            (
                "SST_JFNK_V22 iteration=10 proposed=1 linear_true_relative=0.24 "
                f"block_probe={int(block)} block_proposed={int(block)} "
                f"block_linear_true_relative={0.22 if block else 'inf'} "
                f"coupled_blocks={712 if block else 0} "
                f"selected={selected} accepted=1 qualified=0"
            ),
            (
                "SST_TRANSPORT_DIAGNOSTIC iteration=10 "
                "k_returned_nonlinear_raw=1e-6 omega_returned_nonlinear_raw=1.7 "
                "k_local_relative=0.8899 omega_local_relative=0.2"
            ),
            (
                "SST_ACCEPTANCE_GATES iteration=10 inner_converged=0 "
                "line_accepted=1 finite=1 outer_update_ok=0 "
                "returned_equations_ok=0 tolerance=1e-8 qualified_bfs=0"
            ),
            suffix,
        ]
    )


def test_nominal_compare_and_retry_ignored():
    report = compare(log(False), log(True))
    assert report["schema"] == "CFDX-BFS-SST-V23"
    assert report["baseline"]["block_linear_true_relative"] is None
    assert report["v23"]["coupled_blocks"] == 712
    assert report["physical_convergence_certified"] is False
    assert report["nasa_certified"] is False


def test_inf_jacobi_sentinel_reported_null():
    text = (
        log()
        .replace(
            "proposed=1 linear_true_relative=0.24",
            "proposed=0 linear_true_relative=inf",
        )
        .replace("selected=jfnk accepted=1", "selected=picard accepted=1")
    )
    assert first_retry_samples(text)["jacobi_linear_true_relative"] is None


@pytest.mark.parametrize(
    "selected",
    [
        "picard",
        "jfnk_block",
        "jfnk_spatial",
        "jfnk_spatial_log_v25",
        "jfnk_smooth_v26",
        "sst_subspace_trust_v27",
        "sst_adaptive_trust_v28",
        "sst_pseudo_transient_v29",
        "sst_coupled_ptc_v30",
    ],
)
def test_current_producer_selections_accepted(selected):
    assert first_retry_samples(log(selected=selected))["selected"] == selected


@pytest.mark.parametrize(
    "mutate",
    [
        # duplicate keys / junk / unanchored record
        lambda t: t.replace("qualified=0", "qualified=1 qualified=0", 1),
        lambda t: t.replace("selected=jfnk", "selected=jfnk junk"),
        lambda t: t.replace("SST_JFNK_V22 iteration=10", "x SST_JFNK_V22 iteration=10"),
        lambda t: t.replace("k_local_relative=0.8899", "k_local_relative=0.1 junk"),
        # unknown / forged selection
        lambda t: t.replace("selected=jfnk", "selected=forged"),
        lambda t: t.replace("selected=jfnk", "selected=jfnkx"),
        # qualification sentinels missing or asserted
        lambda t: t.replace(" accepted=1 qualified=0", " accepted=1"),
        lambda t: t.replace("qualified_bfs=0", "qualified_bfs=1"),
        lambda t: t.replace(" tolerance=1e-8 qualified_bfs=0", " tolerance=1e-8"),
        # second iteration-10 record of any kind (first-wins must not hide it)
        lambda t: log(suffix=t.splitlines()[0] + "\n" + t.splitlines()[-1]),
        lambda t: t.replace(
            "SST_ACCEPTANCE_GATES",
            "SST_TRANSPORT_DIAGNOSTIC iteration=10 k_returned_nonlinear_raw=0 "
            "omega_returned_nonlinear_raw=0 k_local_relative=0 "
            "omega_local_relative=0\nSST_ACCEPTANCE_GATES",
        ),
        lambda t: t.replace(
            "CFDX nonlinear",
            "SST_ACCEPTANCE_GATES iteration=10 outer_update_ok=1 "
            "returned_equations_ok=1 tolerance=1e-8 qualified_bfs=0\nCFDX nonlinear",
        ),
        # rejection boundary: substring / malformed record
        lambda t: log(
            suffix="note CFDX nonlinear iteration 1 rejected\n" + t.splitlines()[0]
        ),
        lambda t: log(suffix="CFDX nonlinear iteration 1 rejected retry=1"),
        # flags reinterpreted or contradictory
        lambda t: t.replace("block_probe=1", "block_probe=2"),
        lambda t: t.replace("block_probe=1", "block_probe=01"),
        lambda t: t.replace("block_proposed=1", "block_proposed=1.0"),
        lambda t: t.replace("outer_update_ok=0", "outer_update_ok=yes"),
        lambda t: t.replace("returned_equations_ok=0", "returned_equations_ok=true"),
        lambda t: t.replace("accepted=1", "accepted=0"),
        lambda t: t.replace("line_accepted=1", "line_accepted=0"),
        # coerced / non-canonical numbers
        lambda t: t.replace("linear_true_relative=0.24", "linear_true_relative=0_24"),
        lambda t: t.replace("linear_true_relative=0.24", "linear_true_relative=+0.24"),
        lambda t: t.replace("linear_true_relative=0.24", "linear_true_relative=.24"),
        lambda t: t.replace("linear_true_relative=0.24", "linear_true_relative=00.24"),
        lambda t: t.replace("k_local_relative=0.8899", "k_local_relative=1e-999"),
        lambda t: t.replace("k_local_relative=0.8899", "k_local_relative=1e999"),
        lambda t: t.replace("k_local_relative=0.8899", "k_local_relative=nan"),
        lambda t: t.replace("omega_local_relative=0.2", "omega_local_relative=inf"),
        lambda t: t.replace("tolerance=1e-8", "tolerance=0"),
        lambda t: t.replace("tolerance=1e-8", "tolerance=-1e-8"),
        lambda t: t.replace("tolerance=1e-8", "tolerance=1_0e-8"),
        lambda t: t.replace("coupled_blocks=712", "coupled_blocks=-1"),
        lambda t: t.replace("coupled_blocks=712", "coupled_blocks=0712"),
        lambda t: t.replace("coupled_blocks=712", "coupled_blocks=712.0"),
        lambda t: t.replace("iteration=10 proposed", "iteration=010 proposed"),
        # negative residuals
        lambda t: t.replace("linear_true_relative=0.24", "linear_true_relative=-0.1"),
        lambda t: t.replace(
            "block_linear_true_relative=0.22", "block_linear_true_relative=-0.22"
        ),
        lambda t: t.replace(
            "k_returned_nonlinear_raw=1e-6", "k_returned_nonlinear_raw=-1e-6"
        ),
        # proposed above the 0.25 gate / selected unproposed / inf proposed
        lambda t: t.replace("linear_true_relative=0.24", "linear_true_relative=0.26"),
        lambda t: t.replace(
            "block_linear_true_relative=0.22", "block_linear_true_relative=0.9"
        ),
        lambda t: t.replace(
            "proposed=1 linear_true_relative=0.24",
            "proposed=0 linear_true_relative=inf",
        ),
        lambda t: t.replace(
            "block_proposed=1 block_linear_true_relative=0.22",
            "block_proposed=1 block_linear_true_relative=inf",
        ),
        lambda t: t.replace("selected=jfnk", "selected=jfnk_block").replace(
            "block_proposed=1", "block_proposed=0"
        ),
        # probe coherence: unprobed block cannot propose or carry a residual
        lambda t: log(False).replace("block_proposed=0", "block_proposed=1"),
        lambda t: log(False).replace(
            "block_linear_true_relative=inf", "block_linear_true_relative=0.22"
        ),
        # missing required fields
        lambda t: t.replace(" coupled_blocks=712", ""),
        lambda t: t.replace(" block_probe=1", ""),
        lambda t: t.replace(" selected=jfnk", ""),
        lambda t: t.replace(" tolerance=1e-8", ""),
    ],
)
def test_forged_or_corrupt_evidence_refused(mutate):
    with pytest.raises(ValueError):
        first_retry_samples(mutate(log()))


def test_cli_refuses_destructive_output_and_bad_input(tmp_path, capsys):
    baseline = tmp_path / "v22.txt"
    candidate = tmp_path / "v23.txt"
    baseline.write_text(log(False), encoding="utf-8")
    candidate.write_text(log(True), encoding="utf-8")
    assert (
        main(
            [
                "--baseline",
                str(baseline),
                "--candidate",
                str(candidate),
                "--output",
                str(candidate),
            ]
        )
        == 2
    )
    assert candidate.read_text(encoding="utf-8") == log(True)
    out = tmp_path / "out.json"
    assert (
        main(
            [
                "--baseline",
                str(baseline),
                "--candidate",
                str(candidate),
                "--output",
                str(out),
            ]
        )
        == 0
    )
    assert '"schema": "CFDX-BFS-SST-V23"' in out.read_text(encoding="utf-8")
    link = tmp_path / "link.json"
    os.symlink(candidate, link)
    assert (
        main(
            [
                "--baseline",
                str(baseline),
                "--candidate",
                str(candidate),
                "--output",
                str(link),
            ]
        )
        == 2
    )
    bad = tmp_path / "bad.txt"
    bad.write_bytes(b"\xff\xfe")
    assert main(["--baseline", str(bad), "--candidate", str(candidate)]) == 2
    assert (
        main(
            ["--baseline", str(tmp_path / "missing.txt"), "--candidate", str(candidate)]
        )
        == 2
    )
    fifo = tmp_path / "fifo"
    os.mkfifo(fifo)
    assert main(["--baseline", str(fifo), "--candidate", str(candidate)]) == 2
    capsys.readouterr()
