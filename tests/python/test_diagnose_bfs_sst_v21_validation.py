"""Fail-closed validation for the V21 owner-synchronization diagnostic.

Producer contract (sst_solver.h, audit 56): ``SST_OWNER_SYNC_V21`` rows
carry canonical numbers, a 0/1 ``line_accepted`` flag and a trailing
``qualified=0``; the final sync report is only populated for an accepted
step, so a rejected row reports ``owners=0`` with zero trial/final gaps,
and an accepted row with owners passed the producer's
``final_relative <= 64 * epsilon`` wall-target check (it throws
otherwise). ``SST_WALL_OWNER_CONSTRAINT_V18`` rows end in ``qualified=0``
and report a zero mismatch when no owner exists.
``SST_TRANSPORT_DIAGNOSTIC`` rows carry the six non-negative
returned-state defects and worst cells among producer extras, with no
qualification sentinel. The inherited V20 rows are validated too:
``SST_ASSEMBLY_V20`` signed budgets with a 0/1 ``constrained`` flag and
``qualified=0``, ``GLOBAL_NONLINEAR_COMMITTED_V13`` non-negative merits
with a 0/1 ``converged`` flag and ``qualified=0``.
"""

import json
import os
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts"))
import diagnose_bfs_sst_v21 as diag
from diagnose_bfs_sst_v21 import analyze, main


def log():
    lines = [
        (
            "SST_OWNER_SYNC_V21 iteration=100 owners=69 "
            "initial_gap=3.964000173842e+02 trial_gap=0.000000000000e+00 "
            "final_gap=0.000000000000e+00 final_relative=0.000000000000e+00 "
            "worst_cell=357 line_accepted=1 qualified=0"
        ),
        (
            "SST_WALL_OWNER_CONSTRAINT_V18 iteration=100 owners=69 "
            "max_absolute_mismatch=0.000000000000e+00 worst_cell=0 qualified=0"
        ),
        (
            "SST_TRANSPORT_DIAGNOSTIC iteration=100 "
            "picard_damping=1.000000000e+00 dk_inf=1.000000000e-03 "
            "k_returned_nonlinear_raw=8.735979683e-03 "
            "omega_returned_nonlinear_raw=2.441970936e+01 "
            "k_returned_row_scaled=5.489894930e-01 "
            "omega_returned_row_scaled=1.451800745e+03 "
            "k_local_relative=5.000000000e-02 "
            "omega_local_relative=9.700000000e-03 "
            "k_local_worst_cell=357 omega_local_worst_cell=363 "
            "k_inner_converged=1 k_linear_status=converged finite_events=0"
        ),
        (
            "SST_ASSEMBLY_V20 iteration=100 field=omega cell=363 "
            "convection=-5.500659747829e-01 diffusion=-7.986664537065e+01 "
            "production=-2.082781357151e+02 destruction=3.131145644257e+02 "
            "cross=-7.704471761874e-05 balance=2.441964039343e+01 "
            "closure_error=2.486899575160e-14 "
            "source_identity=0.000000000000e+00 constrained=0 qualified=0"
        ),
        (
            "GLOBAL_NONLINEAR_COMMITTED_V13 iteration=1 "
            "U=5.251832153953e-01 p_continuity=1.771416233814e-03 "
            "k=1.805716607269e-13 omega=1.994937388111e-13 "
            "nut_closure=0.000000000000e+00 merit=5.251832153953e-01 "
            "converged=0 qualified=0"
        ),
    ]
    return "\n".join(lines)


def test_nominal_report_unchanged():
    report = analyze(log())
    assert report["schema"] == "CFDX-BFS-SST-V21"
    assert report["owner_projection_stable"] is True
    assert report["owner_sync"][0]["owners"] == 69
    assert report["owner_sync"][0]["initial_gap"] == 396.4000173842
    assert report["owner_residual"][0]["max_absolute_mismatch"] == 0.0
    assert report["transport"][0]["omega_returned_row_scaled"] == 1451.800745
    assert report["row_budgets"][0]["balance"] == 24.41964039343
    assert report["committed_states"][0]["converged"] == 0
    assert report["three_state_contraction_proved"] is False
    assert report["driver_seegmiller_qualified"] is False
    json.dumps(report, allow_nan=False)


def test_rejected_and_ownerless_producer_rows_accepted_not_stable():
    # Rejected step: final sync report stays default (owners/gaps zero),
    # only the raw initial gap and worst cell are reported.
    rejected = (
        log()
        .splitlines()[0]
        .replace("owners=69", "owners=0")
        .replace("line_accepted=1", "line_accepted=0")
    )
    assert analyze(rejected)["owner_projection_stable"] is False
    # Accepted with no owner constraints: every gap is exactly zero.
    ownerless = (
        "SST_OWNER_SYNC_V21 iteration=1 owners=0 initial_gap=0 trial_gap=0 "
        "final_gap=0 final_relative=0 worst_cell=0 line_accepted=1 qualified=0"
    )
    assert analyze(ownerless)["owner_projection_stable"] is False
    boundary = (
        "SST_WALL_OWNER_CONSTRAINT_V18 iteration=1 owners=0 "
        "max_absolute_mismatch=0 worst_cell=0 qualified=0"
    )
    assert analyze(boundary)["owner_residual"][0]["owners"] == 0


def test_empty_log_unqualified_not_stable():
    report = analyze("")
    assert report["owner_projection_stable"] is False
    assert report["owner_sync"] == []


@pytest.mark.parametrize(
    "mutate",
    [
        # duplicate keys: last value must not hide the first claim
        lambda t: t.replace("line_accepted=1", "line_accepted=0 line_accepted=1"),
        lambda t: t.replace(
            "final_relative=0.000000000000e+00",
            "final_relative=1 final_relative=0.000000000000e+00",
        ),
        lambda t: t.replace("qualified=0", "qualified=1 qualified=0", 1),
        lambda t: t.replace("owners=69", "owners=1 owners=69", 1),
        lambda t: t.replace(
            "k_local_relative=5.000000000e-02",
            "k_local_relative=9 k_local_relative=5.000000000e-02",
        ),
        lambda t: t.replace("converged=0", "converged=1 converged=0"),
        lambda t: t.replace("balance=2.441964039343e+01", "balance=0 balance=2"),
        # junk tokens / unanchored or glued records
        lambda t: t.replace("line_accepted=1 qualified=0", "line_accepted=1 junk"),
        lambda t: t.replace(
            "SST_OWNER_SYNC_V21 iteration=100", "x SST_OWNER_SYNC_V21 iteration=100"
        ),
        lambda t: t.replace(
            "SST_WALL_OWNER_CONSTRAINT_V18 iteration=100",
            "x SST_WALL_OWNER_CONSTRAINT_V18 iteration=100",
        ),
        lambda t: t.replace(
            "SST_TRANSPORT_DIAGNOSTIC iteration=100",
            "x SST_TRANSPORT_DIAGNOSTIC iteration=100",
        ),
        lambda t: t.replace(
            "SST_ASSEMBLY_V20 iteration=100", "x SST_ASSEMBLY_V20 iteration=100"
        ),
        lambda t: t.replace(
            "GLOBAL_NONLINEAR_COMMITTED_V13 iteration=1",
            "x GLOBAL_NONLINEAR_COMMITTED_V13 iteration=1",
        ),
        lambda t: t.replace("SST_OWNER_SYNC_V21 iteration", "SST_OWNER_SYNC_V21X iter"),
        # coerced / non-canonical numbers, underflow hiding a real gap
        lambda t: t.replace(
            "final_relative=0.000000000000e+00", "final_relative=1e-999"
        ),
        lambda t: t.replace("initial_gap=3.964000173842e+02", "initial_gap=+396.4"),
        lambda t: t.replace("initial_gap=3.964000173842e+02", "initial_gap=0396.4"),
        lambda t: t.replace("trial_gap=0.000000000000e+00", "trial_gap=0_0"),
        lambda t: t.replace("final_gap=0.000000000000e+00", "final_gap=.0"),
        lambda t: t.replace("final_gap=0.000000000000e+00", "final_gap=nan"),
        lambda t: t.replace("final_gap=0.000000000000e+00", "final_gap=inf"),
        lambda t: t.replace("final_gap=0.000000000000e+00", "final_gap=-1e-20"),
        lambda t: t.replace("final_gap=0.000000000000e+00", "final_gap=1e999"),
        lambda t: t.replace(
            "max_absolute_mismatch=0.000000000000e+00",
            "max_absolute_mismatch=-0.1",
        ),
        lambda t: t.replace(
            "k_local_relative=5.000000000e-02", "k_local_relative=-0.05"
        ),
        lambda t: t.replace("merit=5.251832153953e-01", "merit=-0.5"),
        lambda t: t.replace("U=5.251832153953e-01", "U=-0.5"),
        lambda t: t.replace("balance=2.441964039343e+01", "balance=2_4.4"),
        # iterations / counts / cells coerced or out of bounds
        lambda t: t.replace("iteration=100 owners", "iteration=0100 owners", 1),
        lambda t: t.replace("iteration=100 owners", "iteration=0 owners", 1),
        lambda t: t.replace("iteration=100 owners", "iteration=1_00 owners", 1),
        lambda t: t.replace(
            "SST_TRANSPORT_DIAGNOSTIC iteration=100",
            "SST_TRANSPORT_DIAGNOSTIC iteration=0",
        ),
        lambda t: t.replace(
            "SST_WALL_OWNER_CONSTRAINT_V18 iteration=100",
            "SST_WALL_OWNER_CONSTRAINT_V18 iteration=99999999",
        ),
        lambda t: t.replace("worst_cell=357", "worst_cell=0357"),
        lambda t: t.replace("worst_cell=357", "worst_cell=-1"),
        lambda t: t.replace("owners=69", "owners=69.0", 1),
        lambda t: t.replace("k_local_worst_cell=357", "k_local_worst_cell=+357"),
        lambda t: t.replace("cell=363", "cell=99999999999999999999"),
        # flags reinterpreted
        lambda t: t.replace("line_accepted=1", "line_accepted=2"),
        lambda t: t.replace("line_accepted=1", "line_accepted=01"),
        lambda t: t.replace("line_accepted=1", "line_accepted=1.0"),
        lambda t: t.replace("line_accepted=1", "line_accepted=yes"),
        lambda t: t.replace("constrained=0", "constrained=2"),
        lambda t: t.replace("converged=0", "converged=01"),
        lambda t: t.replace("field=omega", "field=forged"),
        # qualification sentinels missing or asserted
        lambda t: t.replace(" line_accepted=1 qualified=0", " line_accepted=1"),
        lambda t: t.replace("qualified=0", "qualified=1", 1),
        lambda t: t.replace(" worst_cell=0 qualified=0", " worst_cell=0"),
        lambda t: t.replace("constrained=0 qualified=0", "constrained=0"),
        lambda t: t.replace("converged=0 qualified=0", "converged=0"),
        lambda t: t.replace("finite_events=0", "finite_events=0 qualified=1"),
        lambda t: t.replace("finite_events=0", "finite_events=0 qualified_bfs=1"),
        # missing required fields
        lambda t: t.replace(" trial_gap=0.000000000000e+00", ""),
        lambda t: t.replace(" max_absolute_mismatch=0.000000000000e+00", ""),
        lambda t: t.replace(" omega_local_worst_cell=363", ""),
        lambda t: t.replace(" closure_error=2.486899575160e-14", ""),
        lambda t: t.replace(" nut_closure=0.000000000000e+00", ""),
        # producer coherence: rejected/ownerless rows carry zero final sync
        lambda t: t.replace("line_accepted=1", "line_accepted=0"),
        lambda t: t.replace("owners=69", "owners=0", 1),
        lambda t: t.replace(
            "final_relative=0.000000000000e+00", "final_relative=1.000000000000e-08"
        ),
        # zero final gap cannot carry a non-zero relative gap
        lambda t: t.replace(
            "final_relative=0.000000000000e+00", "final_relative=1.000000000000e-15"
        ),
        lambda t: t.replace(
            "SST_WALL_OWNER_CONSTRAINT_V18 iteration=100 owners=69",
            "SST_WALL_OWNER_CONSTRAINT_V18 iteration=100 owners=0",
        ).replace(
            "max_absolute_mismatch=0.000000000000e+00",
            "max_absolute_mismatch=1.000000000000e-08",
        ),
    ],
)
def test_forged_or_corrupt_evidence_refused(mutate):
    with pytest.raises(ValueError):
        analyze(mutate(log()))


@pytest.mark.parametrize("bad", [None, b"SST_OWNER_SYNC_V21 iteration=1", 42])
def test_non_text_log_refused(bad):
    with pytest.raises(ValueError):
        analyze(bad)


def test_cli_refuses_destructive_output_and_bad_input(tmp_path, capsys):
    source = tmp_path / "v21.txt"
    source.write_text(log(), encoding="utf-8")
    assert main(["--log", str(source), "--output", str(source)]) == 2
    assert source.read_text(encoding="utf-8") == log()
    assert main(["--log", str(source), "--output", diag.__file__]) == 2
    out = tmp_path / "nested" / "out.json"
    assert main(["--log", str(source), "--output", str(out)]) == 0
    assert '"schema": "CFDX-BFS-SST-V21"' in out.read_text(encoding="utf-8")
    link = tmp_path / "link.json"
    os.symlink(source, link)
    assert main(["--log", str(source), "--output", str(link)]) == 2
    assert source.read_text(encoding="utf-8") == log()
    bad = tmp_path / "bad.txt"
    bad.write_bytes(b"\xff\xfe")
    assert main(["--log", str(bad), "--output", str(tmp_path / "o.json")]) == 2
    assert (
        main(
            [
                "--log",
                str(tmp_path / "missing.txt"),
                "--output",
                str(tmp_path / "o.json"),
            ]
        )
        == 2
    )
    fifo = tmp_path / "fifo"
    os.mkfifo(fifo)
    assert main(["--log", str(fifo), "--output", str(tmp_path / "o.json")]) == 2
    capsys.readouterr()
