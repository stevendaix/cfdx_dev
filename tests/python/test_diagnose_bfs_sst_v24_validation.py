"""Fail-closed validation for the V24 first-attempt diagnostic.

Producer contract (sst_solver.h): one SST_JFNK_V22 record at iteration
10 with 0/1 flags, canonical numbers, ``inf`` linear-residual sentinels
for unprobed/unavailable candidates, a trailing ``qualified=0`` and a
selection among the current producer branches (picard .. V30, none);
transport/gates records at iteration 10 (the diagnostic max-iteration
budget) with ``qualified_bfs=0``; optional SST_JACOBIAN_AUDIT_V24 rows
for cells 357/363/426 only, ``qualified=0``, possibly
``status=unavailable``. A proposed candidate passed the producer's
0.25 true-linear-residual gate; the committed selection descends
strictly (merit < old*(1-1e-9*alpha), alpha a producer line-search
step, ``none`` keeps merit and alpha=0). Only a canonical anchored
rejection record ends the first attempt.
"""

import os
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts"))
from diagnose_bfs_sst_v24 import compare, first_attempt, main


def log(spatial=True, selected="jfnk", suffix=None):
    if suffix is None:
        suffix = (
            "CFDX nonlinear iteration 1 rejected; retry=1 alpha_u=1 "
            "alpha_p=1 reason=rollback\n"
            "SST_JFNK_V22 iteration=10 selected=jfnk_spatial qualified=1"
        )
    return "\n".join(
        [
            (
                "SST_JFNK_V22 iteration=10 proposed=1 linear_true_relative=0.24 "
                "block_probe=1 block_proposed=0 block_linear_true_relative=0.74 "
                f"spatial_probe={int(spatial)} spatial_proposed=0 "
                f"spatial_linear_true_relative={0.16 if spatial else 'inf'} "
                f"spatial_offcell={5256 if spatial else 0} "
                "alpha=1 old_merit=1 new_merit=0.8899 "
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
            (
                "SST_JACOBIAN_AUDIT_V24 iteration=10 cell=357 "
                "max_relative_difference=0.1154 qualified=0"
            ),
            suffix,
        ]
    )


def test_nominal_compare_and_retry_ignored():
    report = compare(log(False), log(True))
    assert report["v24"]["selected"] == "jfnk"
    assert report["v23"]["spatial_linear_true_relative"] is None
    assert report["v24_spatial_linear_better_than_v23_block"]
    assert report["sst_full_convergence_certified"] is False


@pytest.mark.parametrize(
    "selected",
    [
        "picard",
        "jfnk_block",
        "jfnk_spatial_log_v25",
        "jfnk_smooth_v26",
        "sst_subspace_trust_v27",
        "sst_adaptive_trust_v28",
        "sst_pseudo_transient_v29",
        "sst_coupled_ptc_v30",
    ],
)
def test_current_producer_selections_accepted(selected):
    text = log()
    if selected == "jfnk_block":
        text = text.replace(
            "block_proposed=0 block_linear_true_relative=0.74",
            "block_proposed=1 block_linear_true_relative=0.2",
        )
    assert (
        first_attempt(
            log(selected=selected)
            if selected != "jfnk_block"
            else text.replace("selected=jfnk", f"selected={selected}")
        )["selected"]
        == selected
    )


def test_none_selection_and_inf_sentinels():
    text = (
        log()
        .replace(
            "alpha=1 old_merit=1 new_merit=0.8899", "alpha=0 old_merit=1 new_merit=1"
        )
        .replace("selected=jfnk accepted=1", "selected=none accepted=0")
        .replace("line_accepted=1", "line_accepted=0")
        .replace(
            "proposed=1 linear_true_relative=0.24",
            "proposed=0 linear_true_relative=inf",
        )
    )
    result = first_attempt(text)
    assert result["selected"] == "none"
    assert result["jacobi_linear_true_relative"] is None


def test_unavailable_jacobian_audit_row_not_reported():
    text = log().replace(
        "SST_JACOBIAN_AUDIT_V24 iteration=10 cell=357 "
        "max_relative_difference=0.1154 qualified=0",
        "SST_JACOBIAN_AUDIT_V24 iteration=10 cell=357 "
        "status=unavailable reason=singular block qualified=0",
    )
    assert first_attempt(text)["jacobian_errors_at_iteration_10"] == {}


@pytest.mark.parametrize(
    "mutate",
    [
        # duplicate keys / junk / unanchored or substring selection
        lambda t: t.replace("qualified=0", "qualified=1 qualified=0", 1),
        lambda t: t.replace("selected=jfnk", "selected=jfnk junk"),
        lambda t: t.replace("SST_JFNK_V22 iteration=10", "x SST_JFNK_V22 iteration=10"),
        lambda t: t.replace("selected=jfnk", "selected=jfnk_spatialx"),
        lambda t: t.replace("selected=jfnk", "selected=forged"),
        # qualification sentinels missing or asserted
        lambda t: t.replace(" accepted=1 qualified=0", " accepted=1"),
        lambda t: t.replace("qualified_bfs=0", "qualified_bfs=1"),
        lambda t: t.replace(" tolerance=1e-8 qualified_bfs=0", " tolerance=1e-8"),
        lambda t: t.replace(
            "max_relative_difference=0.1154 qualified=0",
            "max_relative_difference=0.1154",
        ),
        lambda t: t.replace(
            "max_relative_difference=0.1154 qualified=0",
            "max_relative_difference=0.1154 qualified=1",
        ),
        # second iteration-10 record / duplicate audit cell / forged cell
        lambda t: log(suffix=t.splitlines()[0] + "\n" + t.splitlines()[-1]),
        lambda t: t.replace(
            "SST_ACCEPTANCE_GATES",
            "SST_TRANSPORT_DIAGNOSTIC iteration=10 k_returned_nonlinear_raw=0 "
            "omega_returned_nonlinear_raw=0 k_local_relative=0 "
            "omega_local_relative=0\nSST_ACCEPTANCE_GATES",
        ),
        lambda t: t.replace(
            "CFDX nonlinear",
            "SST_JACOBIAN_AUDIT_V24 iteration=10 cell=357 "
            "max_relative_difference=0.5 qualified=0\nCFDX nonlinear",
        ),
        lambda t: t.replace("cell=357", "cell=999"),
        lambda t: t.replace("cell=357", "cell=0357"),
        # rejection boundary: substring / malformed record
        lambda t: log(
            suffix="note CFDX nonlinear iteration 1 rejected\n" + t.splitlines()[0]
        ),
        lambda t: log(suffix="CFDX nonlinear iteration 1 rejected retry=1"),
        # flags reinterpreted or contradictory
        lambda t: t.replace("spatial_probe=1", "spatial_probe=2"),
        lambda t: t.replace("spatial_probe=1", "spatial_probe=01"),
        lambda t: t.replace("proposed=1", "proposed=1.0"),
        lambda t: t.replace("outer_update_ok=0", "outer_update_ok=yes"),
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
        lambda t: t.replace("spatial_offcell=5256", "spatial_offcell=-1"),
        lambda t: t.replace("spatial_offcell=5256", "spatial_offcell=05256"),
        lambda t: t.replace("iteration=10 proposed", "iteration=010 proposed"),
        # negative residuals / errors / merits
        lambda t: t.replace("linear_true_relative=0.24", "linear_true_relative=-0.1"),
        lambda t: t.replace(
            "spatial_linear_true_relative=0.16", "spatial_linear_true_relative=-0.16"
        ),
        lambda t: t.replace(
            "max_relative_difference=0.1154", "max_relative_difference=-0.1"
        ),
        lambda t: t.replace("old_merit=1", "old_merit=-1"),
        lambda t: t.replace("new_merit=0.8899", "new_merit=-0.1"),
        # producer merit gate / alpha coherence
        lambda t: t.replace("new_merit=0.8899", "new_merit=1"),
        lambda t: t.replace("new_merit=0.8899", "new_merit=0.9999999995"),
        lambda t: t.replace("alpha=1", "alpha=0"),
        lambda t: t.replace("alpha=1", "alpha=2"),
        lambda t: t.replace("alpha=1", "alpha=0.3"),
        lambda t: t.replace("selected=jfnk accepted=1", "selected=none accepted=0"),
        # proposed candidate above the 0.25 gate / selected unproposed
        lambda t: t.replace("linear_true_relative=0.24", "linear_true_relative=0.26"),
        lambda t: t.replace("selected=jfnk", "selected=jfnk_spatial"),
        lambda t: t.replace(
            "block_proposed=0 block_linear_true_relative=0.74",
            "block_proposed=1 block_linear_true_relative=inf",
        ),
        # probe coherence: unprobed spatial cannot propose or have offcell
        lambda t: log(False).replace("spatial_proposed=0", "spatial_proposed=1"),
        lambda t: log(False).replace("spatial_offcell=0", "spatial_offcell=12"),
        lambda t: log(False).replace(
            "spatial_linear_true_relative=inf", "spatial_linear_true_relative=0.16"
        ),
    ],
)
def test_forged_or_corrupt_evidence_refused(mutate):
    with pytest.raises(ValueError):
        first_attempt(mutate(log()))


def test_cli_refuses_destructive_output_and_bad_input(tmp_path, capsys):
    baseline = tmp_path / "v23.txt"
    candidate = tmp_path / "v24.txt"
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
    assert '"schema": "CFDX-BFS-SST-V24-UNQUALIFIED"' in out.read_text(encoding="utf-8")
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
