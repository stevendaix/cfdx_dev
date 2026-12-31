"""Fail-closed validation for the V87 pre-SST native audit."""

import io
import os
import subprocess
import sys
import tempfile
import unittest
from contextlib import redirect_stderr, redirect_stdout
from pathlib import Path

from scripts.audit_bfs_v87_native import audit, main

OK = (
    "BFS_EARLY_FIELD_TRIAL_V87 iteration=1 continue_sst=1 "
    "max_speed_over_inlet=1.100000000000e+00 max_speed_cell=10 "
    "reason=velocity_preflight_only_not_certified qualified=0"
)
BAD = (
    "BFS_EARLY_FIELD_TRIAL_V87 iteration=1 continue_sst=0 "
    "max_speed_over_inlet=3.356000000000e+00 max_speed_cell=7406 "
    "reason=velocity_envelope qualified=0"
)
SST = "BFS_PHASE_V10 iteration=1 phase=SST_TRANSPORT_BEGIN budget=10 target=1e-08"
ROLL = (
    "CFDX nonlinear iteration 1 rejected; retry=1 alpha_u=1.25e-01 "
    "alpha_p=5e-02 reason=V87 pre-SST screen: velocity_envelope"
)
POST = (
    "BFS_FIELD_TRUST_TRIAL_V86 iteration=1 accepted=1 "
    "reason=provisional_step_within_field_trust_region "
    "max_speed_over_inlet=1.200000000000e+00 "
    "k_max_over_inlet_squared=1.000000000000e-03 qualified=0"
)
COMMIT = (
    "GLOBAL_PROGRESS_COMMITTED_V85 iteration=1 committed=1 k_debt=1 "
    "omega_debt=2 merit=0.5 U=0.1 U_global=0.2 k=0.3 omega=0.4 "
    "p_continuity=1e-12 converged=0 qualified=0"
)
SCRIPT = Path(__file__).resolve().parents[2] / "scripts" / "audit_bfs_v87_native.py"


def log(*lines):
    return "\n".join(lines) + "\n"


class TestNominal(unittest.TestCase):
    def test_no_stage_trace_nominal(self):
        # SST_TRANSPORT_BEGIN needs CFDX_BFS_STAGE_TRACE; the V87 line is
        # always emitted, so a trace-off run must still audit cleanly.
        ok2 = OK.replace("iteration=1", "iteration=2")
        commit2 = COMMIT.replace("iteration=1 committed=1", "iteration=2 committed=2")
        r = audit(log(OK, POST, COMMIT, ok2, commit2))
        self.assertEqual(r["committed_iterations"], [1, 2])
        self.assertEqual(r["early_passes_to_sst"], 2)
        self.assertFalse(r["incomplete_last_preflight"])

    def test_post_sst_rejection_then_rollback(self):
        post_bad = (
            POST.replace("accepted=1", "accepted=0")
            .replace(
                "reason=provisional_step_within_field_trust_region",
                "reason=velocity_envelope",
            )
            .replace("1.200000000000e+00", "3.000000000000e+00")
        )
        roll = ROLL.replace(
            "reason=V87 pre-SST screen: velocity_envelope",
            "reason=V86 BFS physical field trust-region rejected: velocity_envelope",
        )
        r = audit(log(OK, SST, post_bad, roll))
        self.assertEqual(r["early_passes_to_sst"], 1)
        self.assertEqual(r["nonlinear_retries"], 1)

    def test_sst_failure_rollback_after_pass(self):
        roll = ROLL.replace(
            "reason=V87 pre-SST screen: velocity_envelope",
            "reason=solve_steady_incompressible: SST update rejected: x",
        )
        r = audit(log(OK, SST, roll))
        self.assertEqual(r["early_passes_to_sst"], 1)

    def test_huge_finite_ratio_rejection(self):
        bad = BAD.replace("3.356000000000e+00", "2.000000000000e+06")
        r = audit(log(bad, ROLL))
        self.assertEqual(r["early_rejections_with_rollback"], 1)

    def test_other_phase_records_ignored(self):
        r = audit(
            log(
                "BFS_PHASE_V10 iteration=1 phase=COUPLED_LINEAR_BEGIN",
                OK,
                SST,
                "BFS_PHASE_V10 iteration=1 phase=SST_TRANSPORT_END committed=1 "
                "converged=1 iterations=10 k_residual=1e-09 "
                "omega_residual=2e-09 k_floor_events=0 omega_floor_events=0",
                POST,
                COMMIT,
            )
        )
        self.assertEqual(r["early_passes_to_sst"], 1)


class TestMalformed(unittest.TestCase):
    def assert_bad(self, text):
        with self.assertRaises(ValueError):
            audit(text)

    def test_no_evidence(self):
        for text in ("", "noise\n", log(COMMIT), log(POST), log(SST)):
            with self.subTest(text=text[:40]):
                self.assert_bad(text)

    def test_trial_forgeries(self):
        variants = [
            OK.replace("qualified=0", "qualified=1 qualified=0"),
            OK.replace("continue_sst=1", "continue_sst=0 continue_sst=1"),
            OK + " junk=1",
            OK.replace(" max_speed_cell=10", ""),
            OK.replace("max_speed_cell=10", "max_speed_cell=-1"),
            OK.replace("iteration=1", "iteration=0"),
            OK.replace("iteration=1", "iteration=01"),
            OK.replace("iteration=1", "iteration=+1"),
            OK.replace("iteration=1", "iteration=1_0"),
            OK.replace("1.100000000000e+00", "1_1"),
            OK.replace("1.100000000000e+00", "nan"),
            OK.replace("1.100000000000e+00", "inf"),
            OK.replace("1.100000000000e+00", "-1.0"),
            OK.replace(
                "reason=velocity_preflight_only_not_certified",
                "reason=velocity_envelope",
            ),
            BAD.replace("reason=velocity_envelope", "reason=whatever"),
            "note " + OK,
            OK.replace("iteration=1 continue_sst=1", "continue_sst=1 iteration=1"),
        ]
        for variant in variants:
            with self.subTest(variant=variant[:70]):
                self.assert_bad(log(variant))

    def test_state_forgeries(self):
        variants = [
            log(BAD, SST),  # SST after rejection
            log(BAD, COMMIT),  # commit after rejection, no rollback
            log(BAD, POST),  # post-SST check after rejection
            log(OK, SST, SST),  # duplicate SST begin
            log(OK, SST.replace("iteration=1", "iteration=2")),
            log(OK, SST.replace("budget=10", "budget=0")),
            log(OK, SST.replace("target=1e-08", "target=0")),
            log(OK, SST.replace("target=1e-08", "target=nan")),
            log(BAD, ROLL.replace("iteration 1", "iteration 2")),
            log(BAD, ROLL.replace("reason=V87", "reason=other")),
            log(BAD, "CFDX nonlinear iteration 1 not rejected really"),
            log(BAD, ROLL.replace(" retry=1", "")),
            log(BAD, ROLL.replace("alpha_u=1.25e-01", "alpha_u=0")),
            log(OK, POST.replace("1.200000000000e+00", "3.0")),  # accepted, ratio>2
            log(OK, POST.replace("1.000000000000e-03", "0.5")),  # accepted, k>limit
            log(OK, POST.replace("accepted=1", "accepted=2")),
            log(OK, COMMIT.replace("committed=1", "committed=2")),
            log(
                OK, COMMIT.replace("iteration=1 committed=1", "iteration=2 committed=2")
            ),
            log(OK, COMMIT.replace(" merit=0.5", "")),
            log(OK, COMMIT.replace("merit=0.5", "merit=nan")),
            log(OK, COMMIT.replace("k_debt=1", "k_debt=-1")),
            log(OK.replace("iteration=1", "iteration=2"), OK),  # going backwards
        ]
        for variant in variants:
            with self.subTest(variant=variant[:70]):
                self.assert_bad(variant)

    def test_input_types(self):
        for value in (None, b"x", 3):
            with self.subTest(value=value):
                self.assert_bad(value)
        self.assert_bad(OK + "\r\n")


class TestCli(unittest.TestCase):
    def run_main(self, argv):
        out, err = io.StringIO(), io.StringIO()
        with redirect_stdout(out), redirect_stderr(err):
            code = main(argv)
        return code, out.getvalue(), err.getvalue()

    def test_cli_nominal_and_output(self):
        with tempfile.TemporaryDirectory() as tmp:
            src = Path(tmp) / "log.txt"
            dst = Path(tmp) / "out.json"
            src.write_text(log(BAD, ROLL, OK, SST, POST, COMMIT))
            code, out, _ = self.run_main([str(src), "--output", str(dst)])
            self.assertEqual(code, 0)
            self.assertIn('"early_trials": 2', out)
            self.assertIn('"early_trials": 2', dst.read_text())

    def test_cli_errors_are_clean_code_2(self):
        with tempfile.TemporaryDirectory() as tmp:
            src = Path(tmp) / "log.txt"
            src.write_bytes(b"\xff\xfe not utf8\n")
            for argv in ([str(src)], [str(Path(tmp) / "missing")]):
                code, _, err = self.run_main(argv)
                self.assertEqual(code, 2)
                self.assertNotIn("Traceback", err)

    def test_cli_duplicate_and_abbreviated_options(self):
        for argv in (["x", "--output", "a", "--output", "b"], ["x", "--out", "a"]):
            with self.subTest(argv=argv):
                with (
                    redirect_stderr(io.StringIO()),
                    self.assertRaises(SystemExit) as ctx,
                ):
                    main(argv)
                self.assertEqual(ctx.exception.code, 2)

    @unittest.skipUnless(hasattr(os, "mkfifo"), "needs mkfifo")
    def test_cli_fifo_and_symlink_input_refused(self):
        with tempfile.TemporaryDirectory() as tmp:
            fifo = Path(tmp) / "fifo"
            os.mkfifo(fifo)
            proc = subprocess.run(
                [sys.executable, str(SCRIPT), str(fifo)],
                check=False,
                capture_output=True,
                text=True,
                timeout=20,
            )
            self.assertEqual(proc.returncode, 2)
            src = Path(tmp) / "log.txt"
            src.write_text(log(OK, SST, POST, COMMIT))
            link = Path(tmp) / "link.txt"
            link.symlink_to(src)
            code, _, _ = self.run_main([str(link)])
            self.assertEqual(code, 2)

    def test_cli_output_symlink_and_alias_refused(self):
        with tempfile.TemporaryDirectory() as tmp:
            src = Path(tmp) / "log.txt"
            text = log(OK, SST, POST, COMMIT)
            src.write_text(text)
            victim = Path(tmp) / "victim.txt"
            victim.write_text("keep\n")
            link = Path(tmp) / "out.json"
            link.symlink_to(victim)
            code, _, _ = self.run_main([str(src), "--output", str(link)])
            self.assertEqual(code, 2)
            self.assertEqual(victim.read_text(), "keep\n")
            code, _, _ = self.run_main([str(src), "--output", str(src)])
            self.assertEqual(code, 2)
            self.assertEqual(src.read_text(), text)


if __name__ == "__main__":
    unittest.main()
