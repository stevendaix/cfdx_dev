"""Fail-closed validation for the V49 native Rhie-Chow oracle audit.

Producer shapes (steady_incompressible_solver.h, V49 block): exactly one
NATIVE_RC_ORACLE_V49 record per trial, in one of three forms -- closed=1
with the full native-flux field set, closed=0 after the 96-iteration
fixed-point budget (state_only_rhie_chow_v49.h, tolerance 1e-10), or
closed=0 with a free-text ``reason=`` from the caught exception -- always
ending ``full_six_field_oracle_qualified=0 physical_converged=0
committed=0 qualified=0``.  GLOBAL_NONLINEAR_COMMITTED_V13 carries the
V8 components and a merit that also maxes the unprinted U_global, so
merit may exceed every printed component but must never hide one.
"""

from __future__ import annotations

import json
import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts"))
from analyze_bfs_native_rc_v49 import validate

SCRIPT = (
    Path(__file__).resolve().parents[2] / "scripts" / "analyze_bfs_native_rc_v49.py"
)

CLOSED = (
    "NATIVE_RC_ORACLE_V49 iteration=1 retry=0 closed=1 "
    "fixed_point_iterations=24 fixed_point_defect=1.800000000000e-12 "
    "repeated_same_state=0 native_flux_scale_linf=7.500000000000e-03 "
    "U=1.250000000000e+00 continuity=8.000000000000e-03 "
    "k=6.300000000000e-02 omega=5.200000000000e-02 "
    "carrier_flux_gap_l1=4.800000000000e-03 "
    "carrier_flux_gap_linf=1.600000000000e-03 worst_face=3 "
    "full_six_field_oracle_qualified=0 physical_converged=0 "
    "committed=0 qualified=0\n"
)
OPEN = (
    "NATIVE_RC_ORACLE_V49 iteration=1 retry=0 closed=0 "
    "fixed_point_iterations=96 fixed_point_defect=4.000000000000e-01 "
    "repeated_same_state=1 "
    "full_six_field_oracle_qualified=0 physical_converged=0 "
    "committed=0 qualified=0\n"
)
FAILED = (
    "NATIVE_RC_ORACLE_V49 iteration=1 retry=0 closed=0 "
    "reason=V49 oracle supports steady COUPLED only "
    "full_six_field_oracle_qualified=0 physical_converged=0 "
    "committed=0 qualified=0\n"
)
COMMIT = (
    "GLOBAL_NONLINEAR_COMMITTED_V13 iteration=1 U=1.890000000000e+00 "
    "p_continuity=1.200000000000e-02 k=1.000000000000e-11 "
    "omega=1.000000000000e-13 nut_closure=0.000000000000e+00 "
    "merit=1.890000000000e+00 converged=0 qualified=0\n"
)
LOG = CLOSED + COMMIT


def run_cli(args, timeout=10):
    return subprocess.run(
        [sys.executable, str(SCRIPT), *args],
        check=False,
        capture_output=True,
        text=True,
        timeout=timeout,
    )


class ValidEvidence(unittest.TestCase):
    def test_valid_closed_schema(self):
        result = validate(LOG, COMMIT)
        self.assertEqual(
            result,
            {
                "status": "DIAGNOSTIC_ONLY_PHYSICAL_UNQUALIFIED",
                "qualified": False,
                "physical_converged": False,
                "native_oracle_evaluations": 1,
                "native_flux_fixed_point_closed": 1,
                "global_commits": 1,
                "production_commits_match_reference": True,
                "max_closed_native_k": 0.063,
                "max_closed_native_omega": 0.052,
            },
        )

    def test_valid_open_after_full_budget(self):
        result = validate(OPEN + COMMIT, min_closed=0)
        self.assertEqual(result["native_flux_fixed_point_closed"], 0)
        self.assertIsNone(result["max_closed_native_k"])

    def test_valid_exception_reason_with_spaces(self):
        result = validate(FAILED + COMMIT, min_closed=0)
        self.assertEqual(result["native_oracle_evaluations"], 1)

    def test_valid_merit_above_printed_components(self):
        # merit also maxes the unprinted U_global component.
        log = CLOSED + COMMIT.replace("merit=1.890000000000e+00", "merit=2.5")
        self.assertEqual(validate(log)["global_commits"], 1)

    def test_valid_converged_commit_and_retry_gap(self):
        # A retry may be rejected before the V49 block: retry gaps and a
        # converged=1 production commit are producer-legitimate.
        retry = CLOSED.replace("retry=0", "retry=2")
        commit = COMMIT.replace("converged=0", "converged=1")
        self.assertEqual(validate(retry + commit)["global_commits"], 1)


class ForgedOracleRecords(unittest.TestCase):
    def assert_rejected(self, log, **kwargs):
        with self.assertRaises(ValueError):
            validate(log, **kwargs)

    def test_shape_mutations(self):
        mutations = {
            "extra key": CLOSED.replace("qualified=0\n", "qualified=0 foo=1\n"),
            "reordered keys": CLOSED.replace(
                "iteration=1 retry=0", "retry=0 iteration=1"
            ),
            "missing repeated flag": CLOSED.replace("repeated_same_state=0 ", ""),
            "double space": CLOSED.replace("iteration=1", "iteration=1 "),
            "tab separator": CLOSED.replace(" retry=0", "\tretry=0"),
            "unanchored oracle": LOG + "x " + CLOSED,
            "unanchored commit": LOG + "x " + COMMIT,
            "crlf": LOG.replace("\n", "\r\n"),
            "nul": LOG + "\x00\n",
            "leading-zero iteration": CLOSED.replace("iteration=1", "iteration=01"),
            "signed iteration": CLOSED.replace("iteration=1", "iteration=+1"),
            "underscore iteration": CLOSED.replace("iteration=1", "iteration=1_0"),
            "negative-zero retry": CLOSED.replace("retry=0", "retry=-0"),
            "huge iteration": CLOSED.replace(
                "iteration=1", "iteration=99999999999999999999"
            ),
            "leading-zero worst_face": CLOSED.replace("worst_face=3", "worst_face=03"),
            "plus float": CLOSED.replace("k=6.300000000000e-02", "k=+0.063"),
            "bare-dot float": CLOSED.replace("k=6.300000000000e-02", "k=.063"),
            "underscore float": CLOSED.replace("k=6.300000000000e-02", "k=1_0"),
            "negative-zero float": CLOSED.replace(
                "k=6.300000000000e-02", "k=-0.000000000000e+00"
            ),
            "inf float": CLOSED.replace("k=6.300000000000e-02", "k=inf"),
            "qualified claim": CLOSED.replace("qualified=0", "qualified=1"),
            "closed flag 2": CLOSED.replace("closed=1", "closed=2"),
        }
        for name, mutated in mutations.items():
            with self.subTest(name=name):
                self.assert_rejected(mutated + COMMIT if mutated != LOG else mutated)

    def test_semantic_mutations(self):
        mutations = {
            "iterations over budget": CLOSED.replace(
                "fixed_point_iterations=24", "fixed_point_iterations=97"
            ),
            "open before budget exhausted": OPEN.replace(
                "fixed_point_iterations=96", "fixed_point_iterations=32"
            ),
            "open with closed defect": OPEN.replace(
                "fixed_point_defect=4.000000000000e-01",
                "fixed_point_defect=1.000000000000e-12",
            ),
            "defect above relative bound": OPEN.replace(
                "fixed_point_defect=4.000000000000e-01",
                "fixed_point_defect=2.500000000000e+00",
            ),
            "continuity above divergence bound": CLOSED.replace(
                "continuity=8.000000000000e-03", "continuity=2.500000000000e+00"
            ),
            "zero flux scale with continuity": CLOSED.replace(
                "native_flux_scale_linf=7.500000000000e-03",
                "native_flux_scale_linf=0.000000000000e+00",
            ),
            "zero gap linf with worst face": CLOSED.replace(
                "carrier_flux_gap_linf=1.600000000000e-03",
                "carrier_flux_gap_linf=0.000000000000e+00",
            ),
            "hybrid exception shape": FAILED.replace(
                "reason=", "fixed_point_iterations=3 reason="
            ),
            "empty reason": FAILED.replace(
                "reason=V49 oracle supports steady COUPLED only", "reason="
            ),
            "trailing token after failure": FAILED.replace(
                "qualified=0\n", "qualified=0 extra=1\n"
            ),
        }
        for name, mutated in mutations.items():
            with self.subTest(name=name):
                self.assert_rejected(mutated + COMMIT, min_closed=0)

    def test_commit_mutations(self):
        mutations = {
            "merit hides component": COMMIT.replace(
                "merit=1.890000000000e+00", "merit=5.000000000000e-01"
            ),
            "qualified commit": COMMIT.replace("qualified=0", "qualified=1"),
            "converged flag 2": COMMIT.replace("converged=0", "converged=2"),
            "missing merit": COMMIT.replace("merit=1.890000000000e+00 ", ""),
            "extra commit key": COMMIT.replace("qualified=0\n", "qualified=0 foo=1\n"),
            "nan commit k": COMMIT.replace("k=1.000000000000e-11", "k=nan"),
            "negative commit U": COMMIT.replace(
                "U=1.890000000000e+00", "U=-1.890000000000e+00"
            ),
            "reordered commit": COMMIT.replace(
                "iteration=1 U=", "U=1.890000000000e+00 iteration=1 x="
            ),
        }
        for name, mutated in mutations.items():
            with self.subTest(name=name):
                self.assert_rejected(CLOSED + mutated)

    def test_ordering_mutations(self):
        second = CLOSED.replace("iteration=1", "iteration=2")
        commit2 = COMMIT.replace("iteration=1", "iteration=2")
        cases = {
            "duplicate commit iteration": LOG + COMMIT,
            "commit before its trial": COMMIT + CLOSED,
            "oracle iteration decreases": second + CLOSED + commit2,
            "retry decreases": CLOSED.replace("retry=0", "retry=1") + CLOSED + COMMIT,
            "commit behind oracle": second + COMMIT,
        }
        for name, log in cases.items():
            with self.subTest(name=name):
                self.assert_rejected(log)

    def test_reference_mutations(self):
        forged_tail = COMMIT + COMMIT.replace("iteration=1", "iteration=2").replace(
            "qualified=0", "qualified=1"
        )
        with self.subTest(name="forged reference tail"), self.assertRaises(ValueError):
            validate(LOG, forged_tail)
        with self.subTest(name="reference non-text"), self.assertRaises(ValueError):
            validate(LOG, b"bytes")

    def test_argument_mutations(self):
        for name, kwargs in {
            "bool budget": {"min_closed": True},
            "float budget": {"min_closed": 1.0},
            "string budget": {"min_commits": "1"},
            "negative budget": {"min_closed": -1},
        }.items():
            with self.subTest(name=name), self.assertRaises(ValueError):
                validate(LOG, **kwargs)
        for name, bad_log in {"none log": None, "bytes log": LOG.encode()}.items():
            with self.subTest(name=name), self.assertRaises(ValueError):
                validate(bad_log)


class CliValidation(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.dir = Path(self.tmp.name)
        self.log = self.dir / "run.log"
        self.log.write_text(LOG)
        self.out = self.dir / "result.json"

    def args(self, *extra):
        return ["--log", str(self.log), "--output", str(self.out), *extra]

    def assert_clean_failure(self, proc):
        self.assertEqual(proc.returncode, 2, proc.stderr)
        self.assertNotIn("Traceback", proc.stderr)

    def test_valid_cli(self):
        proc = run_cli(self.args())
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertEqual(json.loads(self.out.read_text())["global_commits"], 1)
        self.assertEqual(json.loads(proc.stdout)["qualified"], False)

    def test_help(self):
        proc = run_cli(["--help"])
        self.assertEqual(proc.returncode, 0)
        self.assertIn("--log", proc.stdout)

    def test_output_must_not_overwrite_log(self):
        proc = run_cli(["--log", str(self.log), "--output", str(self.log)])
        self.assert_clean_failure(proc)
        self.assertEqual(self.log.read_text(), LOG)

    def test_output_must_not_overwrite_existing(self):
        self.out.write_text("keep\n")
        proc = run_cli(self.args())
        self.assert_clean_failure(proc)
        self.assertEqual(self.out.read_text(), "keep\n")

    def test_output_symlink_refused(self):
        try:
            self.out.symlink_to(self.log)
        except OSError:
            self.skipTest("symlinks unavailable")
        proc = run_cli(self.args())
        self.assert_clean_failure(proc)
        self.assertEqual(self.log.read_text(), LOG)

    def test_log_symlink_refused(self):
        link = self.dir / "link.log"
        try:
            link.symlink_to(self.log)
        except OSError:
            self.skipTest("symlinks unavailable")
        proc = run_cli(["--log", str(link), "--output", str(self.out)])
        self.assert_clean_failure(proc)
        self.assertFalse(self.out.exists())

    def test_log_fifo_refused_without_hanging(self):
        fifo = self.dir / "run.fifo"
        try:
            os.mkfifo(fifo)
        except (AttributeError, OSError):
            self.skipTest("FIFO unavailable")
        try:
            proc = run_cli(["--log", str(fifo), "--output", str(self.out)], timeout=5)
        except subprocess.TimeoutExpired:
            self.fail("CLI hung reading a FIFO log")
        self.assert_clean_failure(proc)
        self.assertFalse(self.out.exists())

    def test_missing_log_clean_failure(self):
        proc = run_cli(
            ["--log", str(self.dir / "absent.log"), "--output", str(self.out)]
        )
        self.assert_clean_failure(proc)
        self.assertFalse(self.out.exists())

    def test_invalid_log_clean_failure_no_output(self):
        self.log.write_text(COMMIT)
        proc = run_cli(self.args())
        self.assert_clean_failure(proc)
        self.assertFalse(self.out.exists())

    def test_abbreviated_and_duplicate_options_refused(self):
        for extra in (["--min-clo", "1"], ["--log", str(self.log)]):
            with self.subTest(extra=extra):
                self.assert_clean_failure(run_cli(self.args(*extra)))

    def test_bad_budgets_clean_failure(self):
        for value in ("-1", "abc", "1.5", "+1", "01"):
            with self.subTest(value=value):
                self.assert_clean_failure(run_cli(self.args("--min-closed", value)))


if __name__ == "__main__":
    unittest.main()
