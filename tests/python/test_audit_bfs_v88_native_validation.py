"""Fail-closed validation regressions for scripts/audit_bfs_v88_native.py.

Fixtures use the exact producer forms of steady_incompressible_solver.h:
BFS_LOCAL_STEP_TRIAL_V88 (always emitted on opt-in V88, which requires
V87+V86+V85), BFS_PHASE_V10 SST_TRANSPORT_BEGIN (only under
CFDX_BFS_STAGE_TRACE), GLOBAL_PROGRESS_COMMITTED_V85 (only under the
iteration trace) and the nonlinear rollback record.
"""

import importlib.util
import json
import os
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[2]
P = ROOT / "scripts" / "audit_bfs_v88_native.py"
spec = importlib.util.spec_from_file_location("audit_bfs_v88_native", P)
module = importlib.util.module_from_spec(spec)
spec.loader.exec_module(module)


def trial(
    iteration=1,
    retry=0,
    ratio="1.900000000000e+00",
    limit="5.000000000000e-01",
    continue_sst=0,
    reason="local_velocity_increment_envelope",
    worst_cell=7406,
    span="1.210000000000e+01",
    alpha_u="1.250000000000e-01",
    alpha_p="5.000000000000e-02",
):
    return (
        f"BFS_LOCAL_STEP_TRIAL_V88 iteration={iteration} retry={retry} "
        f"continue_sst={continue_sst} max_delta_u_over_inlet={ratio} "
        f"delta_u_limit={limit} worst_cell={worst_cell} "
        f"delta_pressure_span_over_qin={span} alpha_u={alpha_u} "
        f"alpha_p={alpha_p} reason={reason} qualified=0 committed=0\n"
    )


def accepted(iteration=1, retry=0, ratio="4.900000000000e-01"):
    return trial(
        iteration=iteration,
        retry=retry,
        ratio=ratio,
        continue_sst=1,
        reason="delta_velocity_preflight_only_not_certified",
    )


def commit(iteration=1, converged=0):
    return (
        f"GLOBAL_PROGRESS_COMMITTED_V85 iteration={iteration} "
        f"committed={iteration} k_debt=0 omega_debt=0 "
        "merit=1.000000000000e-01 U=1.000000000000e-02 "
        "U_global=2.000000000000e-02 k=3.000000000000e-03 "
        "omega=4.000000000000e-03 p_continuity=5.000000000000e-04 "
        f"converged={converged} qualified=0\n"
    )


def rollback(
    iteration=1,
    retry=1,
    reason="V88 local momentum increment: local_velocity_increment_envelope",
):
    return (
        f"CFDX nonlinear iteration {iteration} rejected; retry={retry} "
        f"alpha_u=6.250000000000e-02 alpha_p=2.500000000000e-02 reason={reason}\n"
    )


def sst_begin(iteration=1):
    return (
        f"BFS_PHASE_V10 iteration={iteration} phase=SST_TRANSPORT_BEGIN "
        "budget=200 target=1.000000000000e-06\n"
    )


NOMINAL = trial() + rollback() + accepted(retry=1) + sst_begin() + commit()


def test_nominal_producer_log_accepted():
    rep = module.audit(NOMINAL)
    assert rep["trial_count"] == 2
    assert rep["pre_sst_rejected"] == 1
    assert rep["accepted_outer_indices"] == [1]
    assert rep["retries_in_log"] == 1
    assert rep["finally_converged"] is False


@pytest.mark.parametrize(
    "log",
    [
        # No stage trace and no iteration trace: accepted trial resolved
        # by the next iteration's trial.
        accepted() + accepted(iteration=2),
        # Accepted trial, post-SST failure rollback, retry accepted.
        accepted()
        + rollback(
            reason="V86 BFS physical field trust-region rejected: velocity_envelope"
        )
        + accepted(retry=1)
        + commit(),
        # First V88 trial after earlier pre-V88 (V87) failures: retry > 0.
        trial(retry=2) + rollback(retry=3) + accepted(retry=3) + commit(),
        # Huge legitimate rejection ratio.
        trial(ratio="1.000000000000e+30") + rollback() + accepted(retry=1) + commit(),
        # Ratio exactly at the limit continues; a hair above (printed
        # rounding) may legitimately be rejected.
        accepted(ratio="5.000000000000e-01") + commit(),
        trial(ratio="5.000000000003e-01") + rollback() + accepted(retry=1) + commit(),
        # Final converged commit.
        accepted() + commit(converged=1),
        # Log ends on an unfinished accepted trial (timeout) or on a
        # rejected trial whose retries were exhausted (no rollback line).
        accepted(),
        trial(),
        # Plain (non-scientific) producer-compatible numerals.
        accepted(ratio="0.49").replace("5.000000000000e-01", "0.5") + commit(),
    ],
)
def test_legitimate_variants_accepted(log):
    module.audit(log)


@pytest.mark.parametrize(
    "log",
    [
        "",
        "unrelated log line\n",
        commit(),  # commit without any V88 trial
        # Duplicate key last-wins must not hide a false certificate.
        trial().replace("qualified=0", "qualified=1 qualified=0"),
        trial().replace("committed=0", "committed=1 committed=0"),
        # Extra / reordered / missing fields.
        trial().replace("qualified=0", "extra=1 qualified=0"),
        trial().replace("iteration=1 retry=0", "retry=0 iteration=1"),
        trial().replace("worst_cell=7406 ", ""),
        # Non-producer numerals and out-of-range values.
        trial(iteration="01"),
        trial(iteration=0),
        trial(retry=-1),
        trial(worst_cell=-1),
        trial(ratio="1_9"),
        trial(ratio="+1.9"),
        trial(ratio="-1.900000000000e+00"),
        trial(ratio="nan"),
        trial(ratio="inf"),
        trial(
            limit="0.000000000000e+00",
            continue_sst=1,
            reason="delta_velocity_preflight_only_not_certified",
        ),
        trial(
            limit="2.500000000000e+00",
            ratio="1.900000000000e+00",
            continue_sst=1,
            reason="delta_velocity_preflight_only_not_certified",
        ),
        trial(alpha_u="0.000000000000e+00"),
        trial(alpha_p="-5.000000000000e-02"),
        trial(span="-1.000000000000e+00"),
        # Verdict / reason incoherence beyond printed rounding.
        trial(
            ratio="5.100000000000e-01",
            continue_sst=1,
            reason="delta_velocity_preflight_only_not_certified",
        ),
        trial(ratio="4.900000000000e-01"),  # rejected below limit
        accepted().replace(
            "delta_velocity_preflight_only_not_certified", "anything_else"
        ),
        # Marker buried in another line.
        "prefix " + trial(),
        # Rejected trial entering SST, or resolved by anything but its
        # exact rollback.
        trial() + sst_begin(),
        trial() + rollback(reason="some other failure"),
        trial() + rollback(retry=2),
        trial() + accepted(retry=1),
        trial() + commit(),
        # Accepted trial: duplicate/forged SST begin, wrong iteration.
        accepted() + sst_begin() + sst_begin(),
        accepted() + sst_begin(iteration=2),
        accepted() + "BFS_PHASE_V10 iteration=1 phase=SST_TRANSPORT_BEGIN\n",
        accepted() + "noise " + sst_begin() + commit(),
        # Commit coherence: forged forms, gaps, wrong pending trial,
        # false certificate even when converged=1.
        accepted() + commit().replace("qualified=0", "qualified=1"),
        accepted() + commit(converged=1).replace("qualified=0", "qualified=1"),
        accepted() + commit().replace("merit=1.000000000000e-01", "merit=nan"),
        accepted() + commit().replace("committed=1", "committed=2"),
        accepted()
        + "GLOBAL_PROGRESS_COMMITTED_V85 iteration=1 converged=0 qualified=0\n",
        accepted(iteration=2),
        accepted() + accepted(iteration=3),
        accepted() + commit() + accepted(),  # trial for committed iteration
        accepted() + commit(converged=1) + accepted(iteration=2),
        # Same-iteration retry must strictly increase.
        trial() + rollback() + trial(retry=0),
        # Forged rollback records.
        accepted() + "CFDX nonlinear iteration 1 rejected; retry=1\n",
        accepted() + rollback(iteration=2, reason="later failure"),
        # CRLF / NUL / non-string input.
        NOMINAL.replace("\n", "\r\n"),
        NOMINAL + "\x00",
    ],
)
def test_forged_or_incoherent_logs_rejected(log):
    with pytest.raises(ValueError):
        module.audit(log)


def test_non_string_input_rejected():
    with pytest.raises(ValueError):
        module.audit(b"bytes")


def run_cli(args, timeout=20):
    return subprocess.run(
        [sys.executable, str(P), *args],
        check=False,
        capture_output=True,
        text=True,
        timeout=timeout,
    )


def test_cli_nominal_and_strictness(tmp_path):
    log = tmp_path / "run.log"
    log.write_text(NOMINAL)
    out = tmp_path / "audit.json"
    proc = run_cli([str(log), "--output", str(out)])
    assert proc.returncode == 0, proc.stderr
    assert json.loads(out.read_text())["trial_count"] == 2
    # Abbreviated / duplicated options and missing output: code 2, no traceback.
    for args in (
        [str(log), "--out", str(out)],
        [str(log), "--output", str(out), "--output", str(out)],
        [str(log)],
        [str(tmp_path / "missing.log"), "--output", str(out)],
    ):
        proc = run_cli(args)
        assert proc.returncode == 2, args
        assert "Traceback" not in proc.stderr


def test_cli_refuses_symlink_fifo_and_alias(tmp_path):
    log = tmp_path / "run.log"
    log.write_text(NOMINAL)
    out = tmp_path / "audit.json"
    link = tmp_path / "link.log"
    link.symlink_to(log)
    assert run_cli([str(link), "--output", str(out)]).returncode == 2
    fifo = tmp_path / "fifo.log"
    os.mkfifo(fifo)
    assert run_cli([str(fifo), "--output", str(out)], timeout=10).returncode == 2
    out_link = tmp_path / "out-link.json"
    victim = tmp_path / "victim.txt"
    victim.write_text("keep me")
    out_link.symlink_to(victim)
    assert run_cli([str(log), "--output", str(out_link)]).returncode == 2
    assert victim.read_text() == "keep me"
    # Output aliasing the input (same path or hardlink) is refused and
    # the log is left untouched.
    assert run_cli([str(log), "--output", str(log)]).returncode == 2
    hard = tmp_path / "hard.log"
    os.link(log, hard)
    assert run_cli([str(log), "--output", str(hard)]).returncode == 2
    assert log.read_text() == NOMINAL


def test_main_entrypoint_returns_int(tmp_path, capsys):
    log = tmp_path / "run.log"
    log.write_text(NOMINAL)
    out = tmp_path / "audit.json"
    assert module.main([str(log), "--output", str(out)]) == 0
    assert module.main([str(log), "--output", str(log)]) == 2
