"""Fail-closed validation for the V47 composite backtracking evidence audit.

Fixture is producer-coherent (steady_incompressible_solver.h): per attempt
COUPLED_COMPOSITE_TRIAL_V47, then GLOBAL_JOINT_V13 (iteration > 1),
GLOBAL_CONTRACTION_TRIAL_V14, GLOBAL_NONLINEAR_V8 and, only for the accepted
attempt, GLOBAL_NONLINEAR_COMMITTED_V13.  Joint ``failed_equation`` is empty
when accepted and one of the six equation names when rejected.  The V8/V13
merit also maxes the unprinted U_global component, so it may exceed every
printed component.  Terminal evidence is exactly one ``Converged NO
Iterations N`` line or one anchored production-error line.
"""

from __future__ import annotations

import contextlib
import io
import json
import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts"))
from analyze_bfs_composite_v47 import audit, main

SCRIPT = (
    Path(__file__).resolve().parents[2] / "scripts" / "analyze_bfs_composite_v47.py"
)


def trial(i=2, r=0, beta="1", kind="geometric"):
    return (
        f"COUPLED_COMPOSITE_TRIAL_V47 iteration={i} retry={r} beta={beta} "
        f"search_kind={kind} carrier_linear_candidate_certified=1 "
        "damped_linear_solution_certified=0 flux_rederived=1 "
        "sst_transport_pending=1 physical_qualified=0 committed=0\n"
    )


def joint(i=2, growth="0.5", accepted=1, failed=""):
    return (
        f"GLOBAL_JOINT_V13 iteration={i} growth={growth} accepted={accepted} "
        f"failed_equation={failed} qualified=0\n"
    )


def v14(i=2, baseline=0, old="0.4", new="0.1", ratio="0.25", allowed=1):
    return (
        f"GLOBAL_CONTRACTION_TRIAL_V14 iteration={i} baseline={baseline} "
        f"old={old} new={new} ratio={ratio} allowed={allowed} qualified=0\n"
    )


def v8(i=2, u="0.1", merit=None, schur="block_local", method=5, accepted=0, v83=0):
    return (
        f"GLOBAL_NONLINEAR_V8 iteration={i} schur={schur} method={method} U={u} "
        "p_continuity=0.002 k=1e-11 omega=2e-11 nut_closure=0 "
        f"merit={u if merit is None else merit} accepted={accepted} "
        f"v83_progress_only={v83} qualified=0\n"
    )


def commit(i=2, u="0.1", merit=None, converged=0, qualified=0):
    return (
        f"GLOBAL_NONLINEAR_COMMITTED_V13 iteration={i} U={u} "
        "p_continuity=0.002 k=1e-11 omega=2e-11 nut_closure=0 "
        f"merit={u if merit is None else merit} converged={converged} "
        f"qualified={qualified}\n"
    )


def first(mrit="0.4"):
    return (
        trial(1, 0, "1")
        + v14(1, baseline=1, old="0", new=mrit, ratio="0")
        + v8(1, mrit)
        + commit(1, mrit)
    )


VALID = (
    first()
    + trial(2, 0, "1")
    + joint(2)
    + v14(2)
    + v8(2)
    + commit(2)
    + "Converged NO Iterations 2\n"
)

# Three joint rejections at beta 1, 0.5, 0.25 with growths on
# 10*(x-0.375)^2+1.3: safeguarded quadratic proposal beta=0.375 at retry 3.
QUADRATIC = (
    first()
    + trial(2, 0, "1")
    + joint(2, "5.20625", 0, "U_component")
    + trial(2, 1, "0.5")
    + joint(2, "1.45625", 0, "k")
    + trial(2, 2, "0.25")
    + joint(2, "1.45625", 0, "omega")
    + trial(2, 3, "0.375", "quadratic")
    + joint(2)
    + v14(2)
    + v8(2)
    + commit(2)
    + "Converged NO Iterations 2\n"
)


class AuditValidation(unittest.TestCase):
    def assertRejected(self, text, **kwargs):
        with self.assertRaises(ValueError):
            audit(text, **kwargs)

    def test_valid_and_output_schema(self):
        report = audit(VALID, require_complete_log=True)
        self.assertEqual(report["status"], "INCOMPLETE_UNQUALIFIED")
        self.assertIs(report["physical_converged"], False)
        self.assertEqual(report["committed_outer_steps"], 2)
        self.assertEqual(report["total_trial_steps"], 2)
        self.assertEqual(report["quadratic_proposals"], 0)
        self.assertEqual(report["deepest_retry"], 0)
        self.assertEqual(report["last_committed_merit"], 0.1)
        self.assertEqual(report["trial_counts"], {"1": 1, "2": 1})

    def test_valid_quadratic_and_deep_retry(self):
        report = audit(QUADRATIC, require_deep_retry=True, require_complete_log=True)
        self.assertEqual(report["quadratic_proposals"], 1)
        self.assertEqual(report["deepest_retry"], 3)

    def test_valid_rejected_attempts_at_each_gate(self):
        # Joint rejection, then V14 rejection, then a V8 attempt rejected by a
        # later gate, then the accepted attempt: producer emits one record
        # set per attempt, not one per iteration.
        text = (
            first()
            + trial(2, 0, "1")
            + joint(2, "2", 0, "U_global")
            + trial(2, 1, "0.5")
            + joint(2)
            + v14(2, new="0.41", ratio="1.025", allowed=0)
            + trial(2, 2, "0.25")
            + joint(2)
            + v14(2, new="0.2", ratio="0.5")
            + v8(2, "0.2")
            + trial(2, 3, "0.125")
            + joint(2)
            + v14(2)
            + v8(2)
            + commit(2)
            + "Converged NO Iterations 2\n"
        )
        self.assertEqual(audit(text)["total_trial_steps"], 5)

    def test_valid_merit_above_printed_components(self):
        # merit also maxes unprinted U_global.
        text = VALID.replace("U=0.1 p_continuity", "U=0.05 p_continuity")
        self.assertEqual(audit(text)["last_committed_merit"], 0.1)

    def test_valid_baseline_reset_allows_noncontraction_without_joint(self):
        text = (
            first()
            + trial(2, 0, "1")
            + v14(2, baseline=1, old="0", new="0.9", ratio="0")
            + v8(2, "0.9")
            + commit(2, "0.9")
            + "Converged NO Iterations 2\n"
        )
        self.assertEqual(audit(text)["last_committed_merit"], 0.9)

    def test_valid_aborted_and_incomplete(self):
        aborted = VALID.replace(
            "Converged NO Iterations 2\n",
            "CFDX production solver error: retry budget exhausted\n",
        )
        self.assertEqual(audit(aborted)["status"], "ABORTED_UNQUALIFIED")
        incomplete = VALID.replace("Converged NO Iterations 2\n", "")
        self.assertEqual(audit(incomplete)["status"], "INCOMPLETE_UNQUALIFIED")
        self.assertRejected(incomplete, require_complete_log=True)
        self.assertRejected(aborted, require_complete_log=True)

    def test_valid_print_rounding(self):
        text = QUADRATIC.replace("beta=0.375", "beta=0.375001")
        self.assertEqual(audit(text)["quadratic_proposals"], 1)

    def test_record_shape_mutations(self):
        mutations = {
            "extra field": VALID.replace("committed=0\n", "committed=0 extra=1\n", 1),
            "duplicate beta last wins": VALID.replace(
                "beta=1 search_kind", "beta=9 beta=1 search_kind", 1
            ),
            "reordered": VALID.replace("iteration=1 retry=0", "retry=0 iteration=1", 1),
            "missing search_kind": VALID.replace(" search_kind=geometric", "", 1),
            "junk token": VALID.replace("beta=1 ", "beta=1 junk ", 1),
            "double space": VALID.replace("V47 iteration", "V47  iteration", 1),
            "echo prefix": "echo " + VALID,
            "trailing space": VALID.replace("committed=0\n", "committed=0 \n", 1),
            "tab separator": VALID.replace("V47 iteration", "V47\titeration", 1),
            "iteration leading zero": VALID.replace("iteration=1", "iteration=01", 1),
            "iteration plus": VALID.replace("iteration=1", "iteration=+1", 1),
            "iteration underscore": VALID.replace(
                "iteration=2 retry", "iteration=1_0 retry", 1
            ),
            "beta underscore": VALID.replace("beta=1 ", "beta=1_0 ", 1),
            "beta plus": VALID.replace("beta=1 ", "beta=+1 ", 1),
            "beta dot": VALID.replace("beta=1 ", "beta=1. ", 1),
            "beta nan": VALID.replace("beta=1 ", "beta=nan ", 1),
            "beta inf": VALID.replace("beta=1 ", "beta=inf ", 1),
            "beta underflow": VALID.replace("beta=1 ", "beta=1e-999 ", 1),
            "beta negative zero": VALID.replace("beta=1 ", "beta=-0 ", 1),
            "flag forged": VALID.replace(
                "carrier_linear_candidate_certified=1",
                "carrier_linear_candidate_certified=01",
                1,
            ),
            "kind forged": VALID.replace(
                "search_kind=geometric", "search_kind=Geometric", 1
            ),
            "crlf": VALID.replace("\n", "\r\n"),
            "nul": VALID + "\x00\n",
            "huge iteration trial": VALID.replace(
                "Converged NO", trial(999999999, 0, "1") + "Converged NO"
            ),
            "trial gap iteration": VALID.replace(
                "Converged NO", trial(4, 0, "1") + "Converged NO"
            ),
            "uncommitted next iteration then terminal": VALID.replace(
                "Converged NO Iterations 2",
                trial(3, 0, "1") + "Converged NO Iterations 2",
            ),
        }
        for name, text in mutations.items():
            with self.subTest(name=name):
                self.assertRejected(text)

    def test_joint_mutations(self):
        mutations = {
            "accepted 2": VALID.replace("accepted=1", "accepted=2"),
            "qualified 1": VALID.replace(
                "failed_equation= qualified=0", "failed_equation= qualified=1"
            ),
            "failed on accept": VALID.replace(
                "failed_equation= qualified", "failed_equation=k qualified"
            ),
            "growth above envelope accepted": VALID.replace(
                "growth=0.5", "growth=1.21"
            ),
            "growth nan": VALID.replace("growth=0.5", "growth=nan"),
            "growth negative": VALID.replace("growth=0.5", "growth=-0.5"),
            "missing failed_equation": VALID.replace(" failed_equation=", ""),
            "joint iteration 1": VALID.replace(
                v14(1, baseline=1, old="0", new="0.4", ratio="0"),
                joint(1) + v14(1, baseline=1, old="0", new="0.4", ratio="0"),
            ),
            "rejected growth in envelope": QUADRATIC.replace(
                "growth=5.20625", "growth=1.2"
            ),
            "bogus failed equation": QUADRATIC.replace(
                "failed_equation=U_component", "failed_equation=bogus"
            ),
            "empty failed on reject": QUADRATIC.replace(
                "failed_equation=U_component", "failed_equation="
            ),
            "v14 after joint rejection": QUADRATIC.replace(
                trial(2, 1, "0.5"), v14(2, allowed=0) + trial(2, 1, "0.5"), 1
            ),
        }
        for name, text in mutations.items():
            with self.subTest(name=name):
                self.assertRejected(text)

    def test_v14_v8_commit_mutations(self):
        mutations = {
            "v14 baseline bogus": VALID.replace("baseline=0", "baseline=2"),
            "v14 ratio mismatch": VALID.replace("ratio=0.25", "ratio=0.5"),
            "v14 old mismatch": VALID.replace("old=0.4", "old=0.3"),
            "v14 allowed inconsistent": VALID.replace(
                "ratio=0.25 allowed=1", "ratio=0.25 allowed=0"
            ),
            "v14 baseline nonzero old": VALID.replace(
                "baseline=1 old=0", "baseline=1 old=0.4"
            ),
            "v14 new mismatch": VALID.replace("new=0.1", "new=0.2"),
            "v8 schur bogus": VALID.replace("schur=block_local", "schur=bogus", 1),
            "v8 schur changes": VALID.replace(
                "schur=block_local", "schur=pcd", 1
            ).replace("schur=block_local", "schur=lsc", 1),
            "v8 method not coupled": VALID.replace("method=5", "method=0", 1),
            "v8 accepted forged": VALID.replace(
                "merit=0.1 accepted=0", "merit=0.1 accepted=1"
            ),
            "v8 v83 bogus": VALID.replace(
                "v83_progress_only=0", "v83_progress_only=2", 1
            ),
            "v8 component mismatch": VALID.replace(
                "GLOBAL_NONLINEAR_V8 iteration=2 schur=block_local method=5 U=0.1",
                "GLOBAL_NONLINEAR_V8 iteration=2 schur=block_local method=5 U=0.2",
            ),
            "v8 merit mismatch": VALID.replace(
                "merit=0.1 accepted", "merit=0.2 accepted"
            ),
            "commit merit hides component": VALID.replace(
                "nut_closure=0 merit=0.1 converged",
                "nut_closure=0 merit=0.05 converged",
            ),
            "commit converged": VALID.replace("converged=0", "converged=1", 1),
            "commit qualified": VALID.replace(
                "qualified=0\nConverged", "qualified=1\nConverged"
            ),
            "duplicate final v8": VALID.replace(commit(2), v8(2) + commit(2)),
            "v8 before v14": VALID.replace(v14(2) + v8(2), v8(2) + v14(2)),
            "commit before v8": VALID.replace(v8(2) + commit(2), commit(2) + v8(2)),
            "trial after commit same iteration": VALID.replace(
                "Converged NO", trial(2, 1, "0.5") + "Converged NO"
            ),
            "commit without v14": VALID.replace(v14(2), ""),
            "commit without joint": VALID.replace(joint(2), ""),
            "commit without trial": VALID.replace(trial(2, 0, "1"), ""),
        }
        for name, text in mutations.items():
            with self.subTest(name=name):
                self.assertRejected(text)

    def test_quadratic_mutations(self):
        mutations = {
            "geometric label with valid proposal": QUADRATIC.replace(
                "beta=0.375 search_kind=quadratic", "beta=0.125 search_kind=geometric"
            ),
            "quadratic beta off proposal": QUADRATIC.replace("beta=0.375", "beta=0.37"),
            "quadratic at retry 2": VALID.replace(
                trial(2, 0, "1"), trial(2, 0, "1") + trial(2, 1, "0.5")
            ).replace(
                "beta=0.5 search_kind=geometric", "beta=0.5 search_kind=quadratic"
            ),
            "only two samples": QUADRATIC.replace(
                trial(2, 2, "0.25") + joint(2, "1.45625", 0, "omega"), ""
            ),
        }
        for name, text in mutations.items():
            with self.subTest(name=name):
                self.assertRejected(text)

    def test_terminal_mutations(self):
        mutations = {
            "yes": VALID.replace("Converged NO", "Converged YES"),
            "duplicate terminal": VALID + "Converged NO Iterations 2\n",
            "record after terminal": VALID + trial(3, 0, "1"),
            "count mismatch": VALID.replace("Iterations 2", "Iterations 3"),
            "count leading zero": VALID.replace("Iterations 2", "Iterations 02"),
            "trailing junk": VALID.replace("Iterations 2\n", "Iterations 2 junk\n"),
            "error plus terminal": VALID.replace(
                "Converged NO Iterations 2\n",
                "CFDX production solver error: boom\nConverged NO Iterations 2\n",
            ),
            "unanchored error": VALID.replace(
                "Converged NO Iterations 2\n",
                "note CFDX production solver error: boom\n",
            ),
            "empty error": VALID.replace(
                "Converged NO Iterations 2\n", "CFDX production solver error: \n"
            ),
            "record after error": VALID.replace(
                "Converged NO Iterations 2\n",
                "CFDX production solver error: boom\n" + trial(3, 0, "1"),
            ),
        }
        for name, text in mutations.items():
            with self.subTest(name=name):
                self.assertRejected(text)

    def test_argument_validation(self):
        cases = [
            (VALID, {"shrink": True}),
            (VALID, {"shrink": "0.5"}),
            (VALID, {"shrink": float("nan")}),
            (VALID, {"shrink": 1.0}),
            (VALID, {"expected_first_beta": float("nan")}),
            (VALID, {"expected_first_beta": 2.0}),
            (VALID, {"expected_first_beta": "1"}),
            (VALID, {"require_deep_retry": "yes"}),
            (VALID, {"require_complete_log": 1}),
            (None, {}),
            (b"log", {}),
            ("x" * 2_000_000, {}),
        ]
        for text, kwargs in cases:
            with self.subTest(kwargs=kwargs, kind=type(text).__name__):
                self.assertRejected(text, **kwargs)

    def test_beta_floor_and_shrink(self):
        # shrink=0.01: retry 5 beta=1e-10 is below the producer 1e-8 floor.
        text = first() + "".join(trial(2, r, repr(0.01**r)) for r in range(6))
        self.assertRejected(text, shrink=0.01)
        # A coherent shrink=0.25 history is accepted.
        text = (
            first()
            + trial(2, 0, "1")
            + joint(2, "2", 0, "k")
            + trial(2, 1, "0.25")
            + joint(2)
            + v14(2)
            + v8(2)
            + commit(2)
            + "Converged NO Iterations 2\n"
        )
        self.assertEqual(audit(text, shrink=0.25)["deepest_retry"], 1)

    def test_require_deep_retry(self):
        self.assertRejected(VALID, require_deep_retry=True)


class CliValidation(unittest.TestCase):
    def run_main(self, argv):
        out, err = io.StringIO(), io.StringIO()
        with contextlib.redirect_stdout(out), contextlib.redirect_stderr(err):
            code = main(argv)
        return code, out.getvalue(), err.getvalue()

    def test_cli_valid_writes_strict_json(self):
        with tempfile.TemporaryDirectory() as tmp:
            log = Path(tmp) / "log.txt"
            output = Path(tmp) / "out.json"
            log.write_text(VALID)
            code, stdout, _ = self.run_main(
                ["--log", str(log), "--output", str(output), "--require-complete-log"]
            )
            self.assertEqual(code, 0)
            self.assertEqual(json.loads(output.read_text())["committed_outer_steps"], 2)
            self.assertEqual(json.loads(stdout)["status"], "INCOMPLETE_UNQUALIFIED")

    def test_cli_rejections_are_clean_and_write_nothing(self):
        with tempfile.TemporaryDirectory() as tmp:
            log = Path(tmp) / "log.txt"
            output = Path(tmp) / "out.json"
            log.write_text(VALID)
            cases = [
                ["--lo", str(log), "--output", str(output)],
                ["--log", str(log), "--log", str(log), "--output", str(output)],
                ["--log", str(log), "--output", str(log)],
                ["--log", str(Path(tmp) / "missing"), "--output", str(output)],
                ["--log", str(log), "--output", str(output), "--bogus"],
                "not-a-list",
                [42],
            ]
            for argv in cases:
                with self.subTest(argv=argv):
                    code, _, err = self.run_main(argv)
                    self.assertEqual(code, 2)
                    self.assertIn("V47", err)
                    self.assertFalse(output.exists())
            self.assertEqual(log.read_text(), VALID)

    def test_cli_refuses_overwrite_symlink_and_fifo(self):
        with tempfile.TemporaryDirectory() as tmp:
            log = Path(tmp) / "log.txt"
            output = Path(tmp) / "out.json"
            log.write_text(VALID)
            output.write_text("keep\n")
            code, _, _ = self.run_main(["--log", str(log), "--output", str(output)])
            self.assertEqual(code, 2)
            self.assertEqual(output.read_text(), "keep\n")

            link = Path(tmp) / "link.txt"
            link.symlink_to(log)
            out2 = Path(tmp) / "out2.json"
            code, _, _ = self.run_main(["--log", str(link), "--output", str(out2)])
            self.assertEqual(code, 2)
            self.assertFalse(out2.exists())

            fifo = Path(tmp) / "fifo"
            os.mkfifo(fifo)
            result = subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--log",
                    str(fifo),
                    "--output",
                    str(Path(tmp) / "out3.json"),
                ],
                capture_output=True,
                text=True,
                timeout=10,
                check=False,
            )
            self.assertEqual(result.returncode, 2)
            self.assertIn("V47", result.stderr)

    def test_cli_invalid_log_and_help(self):
        with tempfile.TemporaryDirectory() as tmp:
            log = Path(tmp) / "log.txt"
            output = Path(tmp) / "out.json"
            log.write_text("garbage\n")
            code, _, err = self.run_main(["--log", str(log), "--output", str(output)])
            self.assertEqual(code, 2)
            self.assertIn("V47", err)
            self.assertFalse(output.exists())
            code, stdout, _ = self.run_main(["--help"])
            self.assertEqual(code, 0)
            self.assertIn("--log", stdout)


if __name__ == "__main__":
    unittest.main()
