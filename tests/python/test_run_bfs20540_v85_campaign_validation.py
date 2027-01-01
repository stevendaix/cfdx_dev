"""Fail-closed validation for scripts/run_bfs20540_v85_campaign.py."""

import csv
import hashlib
import importlib.util
import json
import os
import sys
import tempfile
import time
import unittest
from pathlib import Path
from unittest import mock

ROOT = Path(__file__).resolve().parents[2]
SCRIPT = ROOT / "scripts" / "run_bfs20540_v85_campaign.py"
VTU = '<?xml version="1.0"?>\n<VTKFile type="UnstructuredGrid"></VTKFile>\n'


def load_module():
    spec = importlib.util.spec_from_file_location("run_bfs20540_v85_campaign", SCRIPT)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def residuals(it):
    return (
        f"U={0.9 / it} U_global={0.8 / it} p_continuity={0.01 / it} "
        f"k={0.5 / it} omega={0.4 / it} merit={0.9 / it}"
    )


def trial(
    it,
    accepted=1,
    reason=None,
    baseline=None,
    nonmonotone=0,
    k_debt=0,
    omega_debt=0,
    res=None,
):
    if reason is None:
        reason = "provisional_baseline" if it == 1 else "bounded_progress"
    if baseline is None:
        baseline = 1 if reason == "provisional_baseline" else 0
    return (
        f"GLOBAL_PROGRESS_TRIAL_V85 iteration={it} accepted={accepted} "
        f"baseline={baseline} nonmonotone={nonmonotone} reason={reason} "
        f"{res or residuals(it)} k_debt={k_debt} omega_debt={omega_debt} "
        "qualified=0"
    )


def commit(it, converged=0, committed=None, k_debt=0, omega_debt=0, res=None):
    # Producer order: merit U U_global k omega p_continuity.
    if res is None:
        res = (
            f"merit={0.9 / it} U={0.9 / it} U_global={0.8 / it} "
            f"k={0.5 / it} omega={0.4 / it} p_continuity={0.01 / it}"
        )
    return (
        f"GLOBAL_PROGRESS_COMMITTED_V85 iteration={it} "
        f"committed={it if committed is None else committed} "
        f"k_debt={k_debt} omega_debt={omega_debt} {res} "
        f"converged={converged} qualified=0"
    )


def field(it, **over):
    values = {
        "cells": 20540,
        "reverse_ux_cells": 10,
        "ux_min": -1.5,
        "ux_min_cell": 3,
        "speed_max": 55,
        "speed_max_cell": 4,
        "ux_max": 50,
        "pressure_min_pa": -10000,
        "pressure_max_pa": -100,
        "pressure_span_pa": 9900,
        "converged": "0_or_pending",
    }
    values.update(over)
    body = " ".join(f"{key}={value}" for key, value in values.items())
    return f"BFS_FIELD_COMMITTED_V85 iteration={it} {body}"


def campaign_lines(count, converged_last=False):
    lines = []
    for it in range(1, count + 1):
        last = it == count
        if converged_last and last and it > 1:
            lines.append(trial(it, reason="v8_final_residual_verified"))
        else:
            lines.append(trial(it))
        lines.append(commit(it, converged=1 if converged_last and last else 0))
        lines.append(field(it))
    return lines


def snapshot_vtus(count, limit):
    return [it for it in range(1, count + 1) if it <= 10 or it % 10 == 0 or it == limit]


class CampaignValidationTest(unittest.TestCase):
    def setUp(self):
        self.module = load_module()
        self.tmp = tempfile.TemporaryDirectory()
        self.root = Path(self.tmp.name)
        self.case = self.root / "case.h5"
        self.case.write_bytes(b"case-bytes")
        self.counter = 0

    def tearDown(self):
        self.tmp.cleanup()

    @property
    def error(self):
        # Before the fix there is no clean error type; any refusal counts,
        # so the red run measures acceptance, not just the missing type.
        return getattr(self.module, "CampaignError", Exception)

    def make_solver(self, lines=(), vtus=(), code=1, extra=""):
        self.counter += 1
        solver = self.root / f"solver{self.counter}"
        body = f"""#!{sys.executable}
import os, subprocess, sys, time
from pathlib import Path
args = sys.argv[1:]
out = Path(args[args.index("--output-dir") + 1])
mesh = Path(args[args.index("--mesh") + 1])
for line in {list(lines)!r}:
    sys.stderr.write(line + chr(10)); sys.stderr.flush()
for it in {list(vtus)!r}:
    (out / f"result_{{it}}.vtu").write_text({VTU!r})
{extra}
sys.exit({code})
"""
        solver.write_text(body)
        solver.chmod(0o755)
        return solver

    def fresh_out(self):
        self.counter += 1
        return self.root / f"out{self.counter}"

    def run_campaign(
        self,
        lines=None,
        vtus=None,
        code=1,
        limit=2,
        max_seconds=10,
        extra="",
        out=None,
        solver=None,
        case=None,
    ):
        if lines is None:
            lines = campaign_lines(limit)
        if vtus is None:
            vtus = snapshot_vtus(limit, limit)
        if solver is None:
            solver = self.make_solver(lines, vtus, code, extra)
        return self.module.run(
            solver,
            case or self.case,
            out or self.fresh_out(),
            max_seconds,
            limit,
        )

    def refused(self, **kwargs):
        with self.assertRaises(self.error):
            self.run_campaign(**kwargs)

    # --- nominal / outcome distinction -------------------------------------
    def test_nominal_limit_reached_keeps_historical_keys(self):
        out = self.fresh_out()
        report = self.run_campaign(out=out)
        self.assertEqual(report["schema"], "CFDX_V85_BFS20540_NATIVE_CAMPAIGN_1")
        self.assertEqual(report["status"], "not_finally_qualified")
        self.assertEqual(report["outer_states_accepted"], 2)
        self.assertEqual(report["last_accepted_iteration"], 2)
        self.assertEqual(report["native_process_code"], 1)
        self.assertEqual(report["campaign_outcome"], "limit_reached_not_converged")
        self.assertTrue(report["native_completed"])
        self.assertEqual(report["rejected_proposals"], 0)
        self.assertEqual(
            [f["name"] for f in report["native_vtu_files"]],
            ["result_1.vtu", "result_2.vtu"],
        )
        self.assertEqual(
            report["input_case_sha256"],
            hashlib.sha256(b"case-bytes").hexdigest(),
        )
        self.assertRegex(report["input_binary_sha256"], r"^[0-9a-f]{64}$")
        on_disk = json.loads((out / "campaign_report.json").read_text())
        self.assertEqual(on_disk["campaign_outcome"], report["campaign_outcome"])
        with (out / "accepted_100_monitor.csv").open(newline="") as handle:
            rows = list(csv.DictReader(handle))
        self.assertEqual([row["iteration"] for row in rows], ["1", "2"])
        self.assertEqual(rows[0]["reverse_ux_cells"], "10")

    def test_converged_early_is_distinct(self):
        report = self.run_campaign(
            lines=campaign_lines(2, converged_last=True),
            vtus=[1, 2],
            code=0,
            limit=100,
        )
        self.assertEqual(report["campaign_outcome"], "converged")
        self.assertTrue(report["native_completed"])

    def test_rejected_then_accepted_and_reaccepted_trial(self):
        lines = [
            trial(1),
            commit(1),
            field(1),
            trial(2, accepted=0, reason="momentum_guard"),
            trial(2),
            trial(2),
            commit(2),
            field(2),
        ]
        report = self.run_campaign(lines=lines, vtus=[1, 2])
        self.assertEqual(report["rejected_proposals"], 1)

    def test_partial_native_error_reported_not_credited_as_complete(self):
        report = self.run_campaign(
            lines=campaign_lines(2),
            vtus=[1, 2],
            code=2,
            limit=5,
        )
        self.assertEqual(report["campaign_outcome"], "incomplete_native_error")
        self.assertFalse(report["native_completed"])
        self.assertEqual(report["outer_states_accepted"], 2)

    def test_zero_states_and_early_exit_are_incomplete(self):
        report = self.run_campaign(lines=[], vtus=[], code=2, limit=5)
        self.assertEqual(report["campaign_outcome"], "incomplete_native_error")
        self.assertEqual(report["outer_states_accepted"], 0)
        report = self.run_campaign(
            lines=campaign_lines(2),
            vtus=[1, 2],
            code=1,
            limit=5,
        )
        self.assertEqual(report["campaign_outcome"], "incomplete_early_exit")
        report = self.run_campaign(
            lines=campaign_lines(2),
            vtus=[1, 2],
            code=0,
            limit=5,
        )
        self.assertEqual(report["campaign_outcome"], "incomplete_early_exit")

    def test_timeout_reports_partial_and_kills_process_group(self):
        out = self.fresh_out()
        extra = (
            "child = subprocess.Popen([sys.executable, '-c', "
            "'import time; time.sleep(30)'])\n"
            "(out / 'child.pid').write_text(str(child.pid))\n"
            "time.sleep(30)\n"
        )
        start = time.monotonic()
        report = self.run_campaign(
            lines=campaign_lines(1),
            vtus=[1],
            code=1,
            limit=5,
            max_seconds=1,
            extra=extra,
            out=out,
        )
        self.assertLess(time.monotonic() - start, 15)
        self.assertTrue(report["timed_out"])
        self.assertEqual(report["campaign_outcome"], "incomplete_timeout")
        pid = int((out / "child.pid").read_text())
        try:
            deadline = time.monotonic() + 5
            while time.monotonic() < deadline:
                try:
                    os.kill(pid, 0)
                except ProcessLookupError:
                    break
                time.sleep(0.1)
            else:
                self.fail("timeout left a solver child alive")
        finally:
            try:
                os.kill(pid, 9)
            except ProcessLookupError:
                pass

    # --- bounds / inputs / output ------------------------------------------
    def test_bounds_are_strict_integers(self):
        for bad in (True, 0, -1, 1.5, "10", 86401):
            with self.subTest(max_seconds=bad):
                out = self.fresh_out()
                with self.assertRaises(self.error):
                    self.run_campaign(max_seconds=bad, out=out)
                self.assertFalse(out.exists())
        for bad in (True, 0, 101, 2.0, "2"):
            with self.subTest(limit=bad):
                out = self.fresh_out()
                with self.assertRaises(self.error):
                    self.run_campaign(
                        lines=campaign_lines(2), vtus=[1, 2], limit=bad, out=out
                    )
                self.assertFalse(out.exists())

    def test_inputs_must_be_regular_and_binary_executable(self):
        solver = self.make_solver(campaign_lines(2), [1, 2])
        link = self.root / "solver-link"
        link.symlink_to(solver)
        self.refused(solver=link)
        case_link = self.root / "case-link.h5"
        case_link.symlink_to(self.case)
        self.refused(case=case_link)
        not_exec = self.root / "not-exec"
        not_exec.write_text("x")
        not_exec.chmod(0o644)
        self.refused(solver=not_exec)
        fifo = self.root / "case.fifo"
        os.mkfifo(fifo)
        self.refused(case=fifo)

    def test_output_must_be_fresh_and_never_followed(self):
        out = self.fresh_out()
        out.mkdir()
        (out / "result_1.vtu").write_text(VTU)
        (out / "result_2.vtu").write_text(VTU)
        victim = self.root / "victim.txt"
        victim.write_text("keep-me")
        (out / "native.stderr").symlink_to(victim)
        with self.assertRaises(self.error):
            self.run_campaign(lines=campaign_lines(2), vtus=[], out=out)
        self.assertEqual(victim.read_text(), "keep-me")
        link_out = self.root / "out-link"
        target = self.root / "out-target"
        target.mkdir()
        link_out.symlink_to(target, target_is_directory=True)
        with self.assertRaises(self.error):
            self.run_campaign(out=link_out)

    def test_environment_scrubbed_and_omp_bounded(self):
        extra = (
            "print('injected=' + os.environ.get('CFDX_INJECTED', 'absent'))\n"
            "print('omp=' + os.environ.get('OMP_NUM_THREADS', 'absent'))\n"
            "print('diag=' + os.environ.get('CFDX_SST_DIAGNOSTICS', 'absent'))\n"
        )
        out = self.fresh_out()
        with mock.patch.dict(
            os.environ, {"CFDX_INJECTED": "1", "OMP_NUM_THREADS": "999999"}
        ):
            report = self.run_campaign(extra=extra, out=out)
        stdout = (out / "native.stdout").read_text()
        self.assertIn("injected=absent", stdout)
        self.assertIn("omp=2", stdout)
        self.assertIn("diag=1", stdout)
        self.assertEqual(report["omp_num_threads"], 2)
        out = self.fresh_out()
        with mock.patch.dict(os.environ, {"OMP_NUM_THREADS": "3"}):
            report = self.run_campaign(extra=extra, out=out)
        self.assertIn("omp=3", (out / "native.stdout").read_text())
        self.assertEqual(report["omp_num_threads"], 3)

    def test_input_changed_during_run_refused(self):
        self.refused(extra="mesh.write_bytes(b'changed')\n")
        self.refused(
            extra="Path(__file__).write_text(Path(__file__).read_text() + '#x')\n"
        )

    def test_stream_caps(self):
        with mock.patch.object(self.module, "MAX_STREAM_BYTES", 1_000_000, create=True):
            self.refused(extra="sys.stdout.write('x' * 2_000_000)\n")
        with mock.patch.object(self.module, "MAX_LINE_BYTES", 100_000, create=True):
            self.refused(extra="sys.stderr.write('y' * 200_000 + chr(10))\n")

    # --- ledger strictness ---------------------------------------------------
    def test_malformed_ledger_refused(self):
        good = campaign_lines(2)
        variants = {
            "extra_field": [good[0] + " extra=1", *good[1:]],
            "missing_qualified": [good[0].replace(" qualified=0", ""), *good[1:]],
            "reordered": [
                good[0].replace("iteration=1 accepted=1", "accepted=1 iteration=1"),
                *good[1:],
            ],
            "duplicate_field": [good[0] + " accepted=1", *good[1:]],
            "junk_suffix": [good[0] + " junk", *good[1:]],
            "trailing_space": [good[0] + " ", *good[1:]],
            "indented": [" " + good[0], *good[1:]],
            "embedded": ["note " + good[0], *good[1:]],
            "iteration_01": [
                trial(1).replace("iteration=1", "iteration=01"),
                *good[1:],
            ],
            "iteration_plus": [
                trial(1).replace("iteration=1", "iteration=+1"),
                *good[1:],
            ],
            "iteration_underscore": [
                trial(1).replace("iteration=1", "iteration=1_0"),
                *good[1:],
            ],
            "negative_debt": [trial(1, k_debt=-1), *good[1:]],
            "commit_debt_6": [good[0], commit(1, k_debt=6), *good[2:]],
            "residual_nan": [
                trial(1, res=residuals(1).replace("U=0.9", "U=nan")),
                *good[1:],
            ],
            "residual_inf": [
                trial(1, res=residuals(1).replace("U=0.9", "U=inf")),
                *good[1:],
            ],
            "residual_negative": [
                trial(1, res=residuals(1).replace("U=0.9", "U=-0.9")),
                *good[1:],
            ],
            "accepted_2": [trial(1, accepted=2), *good[1:]],
            "unknown_reason": [trial(1, reason="whatever"), *good[1:]],
            "accepted_reject_reason": [trial(1, reason="momentum_guard"), *good[1:]],
            "rejected_accept_reason": [
                trial(1, accepted=0, reason="bounded_progress"),
                *good[1:],
            ],
            "baseline_iter2": [*good[:3], trial(2, baseline=1), *good[4:]],
            "nonmonotone_rejected": [
                trial(1, accepted=0, reason="momentum_guard", nonmonotone=1),
                *good,
            ],
            "excursion_no_debt": [
                *good[:3],
                trial(2, reason="bounded_provisional_sst_excursion"),
                *good[4:],
            ],
            "progress_with_debt": [
                *good[:3],
                trial(2, k_debt=1),
                commit(2, k_debt=1),
                field(2),
            ],
            "qualified_1": [good[0].replace("qualified=0", "qualified=1"), *good[1:]],
            "converged_2": [good[0], commit(1, converged=2), *good[2:]],
            "converged_not_last": [
                trial(1),
                commit(1, converged=1),
                field(1),
                *good[3:],
            ],
            "committed_mismatch": [good[0], commit(1, committed=2), *good[2:]],
            "commit_without_trial": [commit(1), field(1)],
            "field_before_commit": [trial(1), field(1), commit(1)],
            "duplicate_field_record": [*good[:3], field(1), *good[3:]],
            "missing_field": [good[0], good[1], *good[3:]],
            "iteration_gap": [
                trial(1),
                commit(1),
                field(1),
                trial(3, reason="bounded_progress"),
                commit(3),
                field(3),
            ],
            "trial_beyond_limit": [*good, trial(3)],
            "commit_residual_mismatch": [
                good[0],
                commit(
                    1,
                    res="merit=0.1 U=0.1 U_global=0.8 k=0.5 "
                    "omega=0.4 p_continuity=0.01",
                ),
                *good[2:],
            ],
            "debt_mismatch": [trial(1), commit(1, k_debt=1), field(1), *good[3:]],
            "final_reason_not_converged": [
                *good[:3],
                trial(2, reason="v8_final_residual_verified"),
                commit(2),
                field(2),
            ],
            "converged_wrong_reason": [
                *good[:3],
                trial(2),
                commit(2, converged=1),
                field(2),
            ],
            "next_trial_before_field": [
                trial(1),
                commit(1),
                trial(2),
                commit(2),
                field(1),
                field(2),
            ],
            "duplicate_commit": [trial(1), commit(1), commit(1), field(1)],
            "trailing_rejected_completed": [
                *good,
                trial(2, accepted=0, reason="momentum_guard"),
            ],
        }
        for name, lines in variants.items():
            with self.subTest(name=name):
                self.refused(lines=lines, vtus=[1, 2])

    def test_malformed_field_refused(self):
        good = campaign_lines(2)
        variants = {
            "cells": field(1, cells=100),
            "reverse_over_cells": field(1, reverse_ux_cells=20541),
            "reverse_but_ux_min_positive": field(1, ux_min=0.5),
            "no_reverse_but_ux_min_negative": field(1, reverse_ux_cells=0),
            "ux_min_over_max": field(1, ux_min=60, speed_max=70),
            "span_mismatch": field(1, pressure_span_pa=100),
            "ux_min_cell_out": field(1, ux_min_cell=20540),
            "speed_cell_out": field(1, speed_max_cell=-1),
            "speed_too_small": field(1, speed_max=10),
            "converged_token": field(1, converged="1"),
            "extra_field": field(1) + " extra=1",
            "pressure_min_over_max": field(
                1,
                pressure_min_pa=0,
                pressure_max_pa=-100,
                pressure_span_pa=-100,
            ),
        }
        for name, bad_field in variants.items():
            with self.subTest(name=name):
                self.refused(
                    lines=[good[0], good[1], bad_field, *good[3:]], vtus=[1, 2]
                )

    # --- VTU evidence ---------------------------------------------------------
    def test_vtu_set_and_form_strict(self):
        self.refused(vtus=[1])  # missing expected snapshot
        self.refused(vtus=[1, 2, 3])  # uncommitted iteration
        self.refused(extra=f"(out / 'result_02.vtu').write_text({VTU!r})\n")
        self.refused(extra=f"(out / 'result_abc.vtu').write_text({VTU!r})\n")
        self.refused(
            extra="(out / 'result_1.vtu').unlink()\n"
            "(out / 'result_1.vtu').symlink_to(mesh)\n"
        )
        self.refused(extra="(out / 'result_1.vtu').write_text('garbage')\n")
        self.refused(extra="(out / 'result_1.vtu').write_text('')\n")
        # Non-snapshot committed iteration must not carry a VTU, and a
        # snapshot VTU must not be missing, on a longer campaign.
        lines = campaign_lines(11)
        self.refused(lines=lines, vtus=[*range(1, 12)], limit=15)
        self.refused(lines=lines, vtus=[*range(1, 10)], limit=15)
        report = self.run_campaign(
            lines=lines,
            vtus=snapshot_vtus(11, 11),
            limit=11,
        )
        self.assertEqual(report["outer_states_accepted"], 11)

    def test_non_utf8_marker_line_refused(self):
        extra = (
            "sys.stderr.buffer.write(b'GLOBAL_PROGRESS_TRIAL_V85 "
            "iteration=3 \\xff\\n'); sys.stderr.buffer.flush()\n"
        )
        self.refused(extra=extra)

    # --- CLI -------------------------------------------------------------------
    def test_cli_clean_errors_and_exit_codes(self):
        solver = self.make_solver(campaign_lines(2), [1, 2])
        out = self.fresh_out()
        code = self.module.main(
            [
                "--binary",
                str(solver),
                "--case",
                str(self.case),
                "--out",
                str(out),
                "--max-outer",
                "2",
            ]
        )
        self.assertEqual(code, 0)
        with self.assertRaises(SystemExit) as caught:
            self.module.main(
                [
                    "--binary",
                    str(solver),
                    "--case",
                    str(self.case),
                    "--out",
                    str(self.fresh_out()),
                    "--max-run",
                    "5",
                ]
            )
        self.assertEqual(caught.exception.code, 2)
        code = self.module.main(
            [
                "--binary",
                str(solver),
                "--case",
                str(self.case),
                "--out",
                str(self.fresh_out()),
                "--max-runtime",
                "0",
            ]
        )
        self.assertEqual(code, 2)
        partial = self.make_solver(campaign_lines(1), [1], code=2)
        code = self.module.main(
            [
                "--binary",
                str(partial),
                "--case",
                str(self.case),
                "--out",
                str(self.fresh_out()),
                "--max-outer",
                "5",
            ]
        )
        self.assertEqual(code, 2)


if __name__ == "__main__":
    unittest.main()
