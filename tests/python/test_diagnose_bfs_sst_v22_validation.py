"""Fail-closed validation for the V22 JFNK/Picard diagnostic.

Producer contract (sst_solver.h): ``SST_JFNK_V22`` rows carry canonical
numbers, 0/1 ``proposed``/``accepted`` flags, ``selected`` in the known
solver-branch set (absent only in pre-``selected`` traces), an ``inf``
``linear_true_relative`` sentinel when no Newton direction was produced
(a finite value above the 0.25 GMRES gate when it was rejected) and a
trailing ``qualified=0``; ``SST_TRANSPORT_DIAGNOSTIC`` rows carry the six
non-negative returned-state defects; ``SST_ACCEPTANCE_GATES`` rows carry
0/1 gates, a positive ``tolerance`` and ``qualified_bfs=0``. A proposed
candidate passed the producer's 0.25 true-linear-residual gate, and
``accepted`` agrees with ``selected`` (``none`` iff rejected).
"""

import json
import os
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts"))
import diagnose_bfs_sst_v22 as diag
from diagnose_bfs_sst_v22 import main, parse_run


def log():
    lines = [
        (
            "SST_TRANSPORT_DIAGNOSTIC iteration=1 "
            "k_returned_nonlinear_raw=0.01 omega_returned_nonlinear_raw=1.0 "
            "k_returned_row_scaled=2.0 omega_returned_row_scaled=3.0 "
            "k_local_relative=0.2 omega_local_relative=0.4"
        ),
        (
            "SST_JFNK_V22 iteration=1 proposed=0 linear_true_relative=inf "
            "accepted=1 selected=picard qualified=0"
        ),
        (
            "SST_ACCEPTANCE_GATES iteration=1 inner_converged=0 "
            "line_accepted=1 finite=1 outer_update_ok=0 "
            "returned_equations_ok=0 tolerance=1e-8 qualified_bfs=0"
        ),
        "Converged NO Iterations 1",
    ]
    return "\n".join(lines)


def test_nominal_report_unchanged():
    report = parse_run(log())
    assert report["schema"] == "CFDX-BFS-SST-V22"
    assert report["qualified_physics"] is False
    assert report["outer_converged_as_reported"] is False
    run = report["runs"][0]
    assert run["samples"][0]["omega_returned_nonlinear_raw"] == 1.0
    assert run["accepted_steps_in_jfnk_mode"] == 1
    assert run["picard_steps_selected"] == 1
    assert run["newton_steps_selected"] == 0
    assert run["accepted_steps_unknown_family"] == 0
    assert run["rejected_steps_in_jfnk_mode"] == 0
    assert run["all_reported_gates_closed"] is False
    json.dumps(report, allow_nan=False)


def test_producer_extras_and_reason_tail_accepted():
    text = log().replace(
        "accepted=1 selected=picard qualified=0",
        "evaluations=0 preconditioner=row_jacobi alpha=0.125 "
        "old_merit=2.8902052503e+01 new_merit=5.8448837064e+00 "
        "selected=picard accepted=1 "
        "reason=near active positivity floor; Newton direction skipped "
        "qualified=0",
    )
    assert parse_run(text)["runs"][0]["picard_steps_selected"] == 1


@pytest.mark.parametrize(
    "selected",
    [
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
def test_current_producer_selections_counted_unknown_family(selected):
    text = log().replace("selected=picard", f"selected={selected}")
    run = parse_run(text)["runs"][0]
    assert run["accepted_steps_unknown_family"] == 1
    assert run["picard_steps_selected"] == 0


def test_historical_trace_without_selected_and_rejected_linear_residual():
    # Pre-selected trace; proposed=0 with a finite residual above the
    # 0.25 gate is the producer's rejected-GMRES record (audit 57).
    text = log().replace(
        "proposed=0 linear_true_relative=inf accepted=1 selected=picard",
        "proposed=0 linear_true_relative=0.2653795 accepted=1",
    )
    run = parse_run(text)["runs"][0]
    assert run["accepted_steps_unknown_family"] == 1


def test_proposed_at_gate_and_canonical_converged_yes():
    text = (
        log()
        .replace(
            "proposed=0 linear_true_relative=inf accepted=1 selected=picard",
            "proposed=1 linear_true_relative=0.25 accepted=1 selected=jfnk",
        )
        .replace("Converged NO Iterations 1", "Converged YES Iterations 3")
    )
    report = parse_run(text)
    assert report["outer_converged_as_reported"] is True
    assert report["runs"][0]["newton_steps_selected"] == 1


def test_exact_duplicate_transport_row_deduped():
    later = log().splitlines()[0].replace("iteration=1", "iteration=10")
    report = parse_run(log() + "\n" + later + "\n" + later)
    assert len(report["runs"]) == 1
    assert len(report["runs"][0]["samples"]) == 2


@pytest.mark.parametrize(
    "mutate",
    [
        # duplicate keys: last value must not hide the first claim
        lambda t: t.replace(
            "k_returned_nonlinear_raw=0.01",
            "k_returned_nonlinear_raw=9 k_returned_nonlinear_raw=0.01",
        ),
        lambda t: t.replace("accepted=1", "accepted=0 accepted=1"),
        lambda t: t.replace("qualified=0", "qualified=1 qualified=0"),
        lambda t: t.replace("outer_update_ok=0", "outer_update_ok=0 outer_update_ok=1"),
        # junk tokens / unanchored or glued records
        lambda t: t.replace(
            "omega_local_relative=0.4", "omega_local_relative=0.4 junk"
        ),
        lambda t: t.replace("selected=picard", "selected=picard junk"),
        lambda t: t.replace(
            "SST_TRANSPORT_DIAGNOSTIC iteration=1",
            "x SST_TRANSPORT_DIAGNOSTIC iteration=1",
        ),
        lambda t: t.replace("SST_JFNK_V22 iteration=1", "x SST_JFNK_V22 iteration=1"),
        lambda t: t.replace(
            "SST_ACCEPTANCE_GATES iteration=1", "x SST_ACCEPTANCE_GATES iteration=1"
        ),
        lambda t: t.replace("SST_JFNK_V22 iteration=1", "SST_JFNK_V22X iteration=1"),
        # forged / malformed convergence claim
        lambda t: t.replace(
            "Converged NO Iterations 1", "note Converged YES Iterations 1"
        ),
        lambda t: t.replace("Converged NO Iterations 1", "Converged YES"),
        lambda t: t.replace("Converged NO Iterations 1", "Converged YES Iterations 01"),
        lambda t: t.replace("Converged NO Iterations 1", "Converged YES Iterations -1"),
        # coerced / non-canonical numbers and iterations
        lambda t: t.replace("k_local_relative=0.2", "k_local_relative=0_2"),
        lambda t: t.replace("k_local_relative=0.2", "k_local_relative=+0.2"),
        lambda t: t.replace("k_local_relative=0.2", "k_local_relative=.2"),
        lambda t: t.replace("k_local_relative=0.2", "k_local_relative=00.2"),
        lambda t: t.replace("k_local_relative=0.2", "k_local_relative=1e-999"),
        lambda t: t.replace("k_local_relative=0.2", "k_local_relative=1e999"),
        lambda t: t.replace("k_local_relative=0.2", "k_local_relative=nan"),
        lambda t: t.replace("omega_local_relative=0.4", "omega_local_relative=inf"),
        lambda t: t.replace("k_local_relative=0.2", "k_local_relative=-0.2"),
        lambda t: t.replace(
            "SST_TRANSPORT_DIAGNOSTIC iteration=1",
            "SST_TRANSPORT_DIAGNOSTIC iteration=01",
        ),
        lambda t: t.replace(
            "SST_TRANSPORT_DIAGNOSTIC iteration=1",
            "SST_TRANSPORT_DIAGNOSTIC iteration=0",
        ),
        lambda t: t.replace("SST_JFNK_V22 iteration=1", "SST_JFNK_V22 iteration=1_0"),
        lambda t: t.replace(
            "SST_JFNK_V22 iteration=1", "SST_JFNK_V22 iteration=99999999"
        ),
        lambda t: t.replace(
            "SST_ACCEPTANCE_GATES iteration=1", "SST_ACCEPTANCE_GATES iteration=1.0"
        ),
        # flags reinterpreted
        lambda t: t.replace("accepted=1", "accepted=2"),
        lambda t: t.replace("accepted=1", "accepted=01"),
        lambda t: t.replace("accepted=1", "accepted=1.0"),
        lambda t: t.replace("accepted=1", "accepted=yes"),
        lambda t: t.replace("proposed=0", "proposed=true"),
        lambda t: t.replace("outer_update_ok=0", "outer_update_ok=2"),
        lambda t: t.replace("finite=1", "finite=yes"),
        lambda t: t.replace("returned_equations_ok=0", "returned_equations_ok=01"),
        lambda t: t.replace("inner_converged=0", "inner_converged=2"),
        lambda t: t.replace("line_accepted=1", "line_accepted=yes"),
        # unknown / forged / incoherent selection
        lambda t: t.replace("selected=picard", "selected=forged"),
        lambda t: t.replace("selected=picard", "selected=jfnkx"),
        lambda t: t.replace("selected=picard", "selected=none"),
        lambda t: t.replace("accepted=1 selected=picard", "accepted=0 selected=picard"),
        lambda t: t.replace("selected=picard", "selected=jfnk"),
        lambda t: t.replace(
            "proposed=0 linear_true_relative=inf",
            "proposed=1 linear_true_relative=0.26",
        ),
        lambda t: t.replace("proposed=0", "proposed=1"),
        lambda t: t.replace("linear_true_relative=inf", "linear_true_relative=-0.1"),
        lambda t: t.replace("linear_true_relative=inf", "linear_true_relative=0_24"),
        # qualification sentinels missing or asserted
        lambda t: t.replace(" selected=picard qualified=0", " selected=picard"),
        lambda t: t.replace("qualified=0", "qualified=1"),
        lambda t: t.replace(" tolerance=1e-8 qualified_bfs=0", " tolerance=1e-8"),
        lambda t: t.replace("qualified_bfs=0", "qualified_bfs=1"),
        lambda t: t.replace(
            "omega_local_relative=0.4", "omega_local_relative=0.4 qualified=1"
        ),
        # missing required fields / invalid tolerance
        lambda t: t.replace(" omega_local_relative=0.4", ""),
        lambda t: t.replace(" accepted=1", ""),
        lambda t: t.replace(" proposed=0", ""),
        lambda t: t.replace(" finite=1", ""),
        lambda t: t.replace(" tolerance=1e-8", ""),
        lambda t: t.replace("tolerance=1e-8", "tolerance=0"),
        lambda t: t.replace("tolerance=1e-8", "tolerance=-1e-8"),
        lambda t: t.replace("tolerance=1e-8", "tolerance=1_0e-8"),
        # conflicting duplicate transport sample in the same run
        lambda t: (
            t + "\nSST_TRANSPORT_DIAGNOSTIC iteration=10 "
            "k_returned_nonlinear_raw=0.01 omega_returned_nonlinear_raw=1.0 "
            "k_returned_row_scaled=2.0 omega_returned_row_scaled=3.0 "
            "k_local_relative=0.2 omega_local_relative=0.4"
            "\nSST_TRANSPORT_DIAGNOSTIC iteration=10 "
            "k_returned_nonlinear_raw=0.01 omega_returned_nonlinear_raw=9 "
            "k_returned_row_scaled=2.0 omega_returned_row_scaled=3.0 "
            "k_local_relative=0.2 omega_local_relative=0.4"
        ),
    ],
)
def test_forged_or_corrupt_evidence_refused(mutate):
    with pytest.raises(ValueError):
        parse_run(mutate(log()))


@pytest.mark.parametrize("bad", [None, b"SST_JFNK_V22 iteration=1", 42])
def test_non_text_log_refused(bad):
    with pytest.raises(ValueError):
        parse_run(bad)


def test_cli_refuses_destructive_output_and_bad_input(tmp_path, capsys):
    source = tmp_path / "v22.txt"
    source.write_text(log(), encoding="utf-8")
    assert main(["--log", str(source), "--output", str(source)]) == 2
    assert source.read_text(encoding="utf-8") == log()
    assert main(["--log", str(source), "--output", diag.__file__]) == 2
    out = tmp_path / "out.json"
    assert main(["--log", str(source), "--output", str(out)]) == 0
    assert '"schema": "CFDX-BFS-SST-V22"' in out.read_text(encoding="utf-8")
    link = tmp_path / "link.json"
    os.symlink(source, link)
    assert main(["--log", str(source), "--output", str(link)]) == 2
    assert source.read_text(encoding="utf-8") == log()
    bad = tmp_path / "bad.txt"
    bad.write_bytes(b"\xff\xfe")
    assert main(["--log", str(bad)]) == 2
    assert main(["--log", str(tmp_path / "missing.txt")]) == 2
    fifo = tmp_path / "fifo"
    os.mkfifo(fifo)
    assert main(["--log", str(fifo)]) == 2
    capsys.readouterr()
