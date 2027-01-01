"""Fail-closed validation for the V48 Rhie-Chow homotopy evidence audit.

Fixture is producer-coherent (steady_incompressible_solver.h): per attempt
COUPLED_COMPOSITE_TRIAL_V47, then (iteration > 1, once a committed rAU
exists) COUPLED_RAU_HOMOTOPY_V48 and, for retry >= 1 (beta < 1),
COUPLED_NATIVE_FLUX_GAP_V48.  A rejected attempt is closed by the exact
``CFDX nonlinear iteration N rejected; retry=R ...`` line before the next
trial; that also covers attempts rejected before the V47 record (coupled
linear failure) or between trial and homotopy (previous-identity failure).
Only the accepted attempt is followed by GLOBAL_NONLINEAR_COMMITTED_V13.
The committed merit also maxes the unprinted U_global component, so it may
exceed every printed component, and a V14 baseline reset (operator change)
may commit a non-contracting merit: monotonicity is V14's contract, not
rechecked here.  Terminal evidence is exactly one ``Converged YES|NO
Iterations N`` line (N = committed steps) or one anchored production-error
line, never both, with no evidence record after either.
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
from analyze_bfs_homotopy_v48 import inspect, main

SCRIPT = Path(__file__).resolve().parents[2] / "scripts" / "analyze_bfs_homotopy_v48.py"


def trial(i=2, r=0, beta="1", kind="geometric"):
    return (
        f"COUPLED_COMPOSITE_TRIAL_V47 iteration={i} retry={r} beta={beta} "
        f"search_kind={kind} carrier_linear_candidate_certified=1 "
        "damped_linear_solution_certified=0 flux_rederived=1 "
        "sst_transport_pending=1 physical_qualified=0 committed=0\n"
    )


def homotopy(i=2, r=0, beta="1", l1="0", linf="0"):
    return (
        f"COUPLED_RAU_HOMOTOPY_V48 iteration={i} retry={r} beta={beta} "
        f"previous_identity_l1={l1} previous_identity_linf={linf} "
        "effective_rAU_rederived=1 exact_physical_residual_oracle=0 "
        "committed=0 qualified=0\n"
    )


def native(i=2, r=1, beta="0.5", rel="0.03", linf="0.001", worst="7"):
    return (
        f"COUPLED_NATIVE_FLUX_GAP_V48 iteration={i} retry={r} beta={beta} "
        f"relative_l1={rel} absolute_linf={linf} worst_face={worst} "
        "native_operator_qualified=0 committed=0\n"
    )


def commit(i=2, u="0.4", merit=None, converged=0, qualified=0):
    return (
        f"GLOBAL_NONLINEAR_COMMITTED_V13 iteration={i} U={u} "
        "p_continuity=0.11 k=0.01 omega=0.02 nut_closure=0 "
        f"merit={u if merit is None else merit} converged={converged} "
        f"qualified={qualified}\n"
    )


def rejected(i=2, r=1):
    return (
        f"CFDX nonlinear iteration {i} rejected; retry={r} "
        "alpha_u=0.5 alpha_p=0.5 reason=joint growth\n"
    )


VALID = (
    trial(1, 0, "1")
    + commit(1, "0.5")
    + trial(2, 0, "1")
    + homotopy(2, 0, "1")
    + rejected(2, 1)
    + trial(2, 1, "0.5")
    + homotopy(2, 1, "0.5")
    + native(2, 1, "0.5")
    + commit(2, "0.4")
    + "Converged NO Iterations 2\n"
)


class InspectValidation(unittest.TestCase):
    def assertRejected(self, text, *args):
        with self.assertRaises(ValueError):
            inspect(text, *args)

    def test_valid_and_output_schema(self):
        report = inspect(VALID, 2)
        self.assertEqual(report["status"], "INCOMPLETE_UNQUALIFIED")
        self.assertIs(report["physical_qualification"], False)
        self.assertIs(report["path_dependent_rau"], True)
        self.assertEqual(report["commits"], 2)
        self.assertEqual(
            report["last"],
            {
                "iteration": 2,
                "merit": 0.4,
                "converged_flag": "0",
                "continuity": 0.11,
            },
        )
        self.assertEqual(report["native_gap_samples"], 1)
        self.assertEqual(report["v48_coefficient_identity_trials"], 2)
        self.assertEqual(report["attempts"], 3)
        self.assertEqual(report["partial_beta_attempts"], 1)
        self.assertIs(report["default_behavior_modified"], False)

    def test_valid_producer_variants(self):
        # Merit above printed components (unprinted U_global dominates).
        text = VALID.replace("U=0.4 p_continuity", "U=0.3 p_continuity")
        self.assertEqual(inspect(text)["last"]["merit"], 0.4)
        # V14 baseline reset may commit a non-contracting merit.
        text = VALID.replace(commit(2, "0.4"), commit(2, "0.7"))
        self.assertEqual(inspect(text)["last"]["merit"], 0.7)
        # Print rounding: beta reprinted at a different stream precision.
        text = VALID.replace(
            "COUPLED_RAU_HOMOTOPY_V48 iteration=2 retry=1 beta=0.5",
            "COUPLED_RAU_HOMOTOPY_V48 iteration=2 retry=1 beta=0.500001",
        ).replace(
            "COUPLED_NATIVE_FLUX_GAP_V48 iteration=2 retry=1 beta=0.5",
            "COUPLED_NATIVE_FLUX_GAP_V48 iteration=2 retry=1 beta=0.499999",
        )
        self.assertEqual(inspect(text)["commits"], 2)
        # Scientific-notation tokens from a sticky std::scientific stream.
        text = VALID.replace("beta=0.5", "beta=5.000000000000e-01").replace(
            "merit=0.4", "merit=4.000000000000e-01"
        )
        self.assertEqual(inspect(text)["commits"], 2)
        # Identity-l1 at the producer bound, printed rounded.
        text = VALID.replace(
            "previous_identity_l1=0", "previous_identity_l1=1.00000e-10", 1
        )
        self.assertEqual(inspect(text)["commits"], 2)
        # Converged YES is reported, never promoted to qualification.
        text = VALID.replace("Converged NO", "Converged YES")
        report = inspect(text)
        self.assertEqual(report["status"], "INCOMPLETE_UNQUALIFIED")
        self.assertIs(report["physical_qualification"], False)
        # Aborted after a rejected attempt; truncated without terminal.
        text = VALID.replace(
            "Converged NO Iterations 2\n",
            "CFDX production solver error: retry budget exhausted\n",
        )
        self.assertEqual(inspect(text)["status"], "ABORTED_UNQUALIFIED")
        text = VALID.replace("Converged NO Iterations 2\n", "")
        self.assertEqual(inspect(text)["status"], "TRUNCATED_UNQUALIFIED")

    def test_valid_retry_evidence_variants(self):
        # Attempt rejected before its V47 record (coupled linear failure):
        # first trial record of iteration 2 already carries retry=1.
        text = (
            trial(1, 0, "1")
            + commit(1, "0.5")
            + rejected(2, 1)
            + trial(2, 1, "0.5")
            + homotopy(2, 1, "0.5")
            + native(2, 1, "0.5")
            + commit(2, "0.4")
            + "Converged NO Iterations 2\n"
        )
        self.assertEqual(inspect(text)["attempts"], 2)
        # Previous-identity failure: trial, rejection, no homotopy record.
        text = (
            trial(1, 0, "1")
            + commit(1, "0.5")
            + trial(2, 0, "1")
            + rejected(2, 1)
            + trial(2, 1, "0.5")
            + homotopy(2, 1, "0.5")
            + native(2, 1, "0.5")
            + commit(2, "0.4")
            + "Converged NO Iterations 2\n"
        )
        report = inspect(text)
        self.assertEqual(report["v48_coefficient_identity_trials"], 1)
        # Quadratic search kind is producer-possible only at retry 3.
        text = (
            trial(1, 0, "1")
            + commit(1, "0.5")
            + rejected(2, 1)
            + rejected(2, 2)
            + rejected(2, 3)
            + trial(2, 3, "0.375", "quadratic")
            + homotopy(2, 3, "0.375")
            + native(2, 3, "0.375")
            + commit(2, "0.4")
            + "Converged NO Iterations 2\n"
        )
        self.assertEqual(inspect(text)["partial_beta_attempts"], 1)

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
            "echo forged record": VALID + "echo " + homotopy(3, 0, "1"),
            "trailing space": VALID.replace("committed=0\n", "committed=0 \n", 1),
            "tab separator": VALID.replace("V47 iteration", "V47\titeration", 1),
            "iteration leading zero": VALID.replace("iteration=1", "iteration=01", 1),
            "iteration fractional": VALID.replace(
                "iteration=2 retry=0", "iteration=2.9 retry=0", 1
            ),
            "retry fractional": VALID.replace("retry=1 beta", "retry=1.5 beta", 1),
            "beta underscore": VALID.replace("beta=1 ", "beta=1_0 ", 1),
            "beta plus": VALID.replace("beta=1 ", "beta=+1 ", 1),
            "beta dot": VALID.replace("beta=1 ", "beta=1. ", 1),
            "beta nan": VALID.replace("beta=1 ", "beta=nan ", 1),
            "beta inf": VALID.replace("beta=1 ", "beta=inf ", 1),
            "beta underflow": VALID.replace("beta=1 ", "beta=1e-999 ", 1),
            "beta negative zero": VALID.replace("beta=1 ", "beta=-0 ", 1),
            "crlf": VALID.replace("\n", "\r\n"),
            "nul": VALID + "\x00\n",
            "trial flag forged": VALID.replace(
                "carrier_linear_candidate_certified=1",
                "carrier_linear_candidate_certified=0",
                1,
            ),
            "trial committed forged": VALID.replace(
                "physical_qualified=0 committed=0",
                "physical_qualified=0 committed=1",
                1,
            ),
            "kind forged": VALID.replace(
                "search_kind=geometric", "search_kind=Geometric", 1
            ),
            "quadratic at retry 1": VALID.replace(
                "retry=1 beta=0.5 search_kind=geometric",
                "retry=1 beta=0.5 search_kind=quadratic",
            ),
        }
        for name, text in mutations.items():
            with self.subTest(name=name):
                self.assertRejected(text)

    def test_sequence_mutations(self):
        mutations = {
            "beta above one": VALID.replace("retry=1 beta=0.5", "retry=1 beta=1.5"),
            "beta one at retry 1": VALID.replace("beta=0.5", "beta=1"),
            "beta below floor": VALID.replace("beta=0.5", "beta=1e-9"),
            "retry gap without rejection": VALID.replace(rejected(2, 1), ""),
            "retry repeats": VALID.replace("retry=1", "retry=0"),
            "retry above producer cap": VALID.replace("retry=1", "retry=13"),
            "homotopy beta mismatch": VALID.replace(
                "COUPLED_RAU_HOMOTOPY_V48 iteration=2 retry=1 beta=0.5",
                "COUPLED_RAU_HOMOTOPY_V48 iteration=2 retry=1 beta=0.25",
            ),
            "native beta mismatch": VALID.replace(
                "COUPLED_NATIVE_FLUX_GAP_V48 iteration=2 retry=1 beta=0.5",
                "COUPLED_NATIVE_FLUX_GAP_V48 iteration=2 retry=1 beta=0.25",
            ),
            "duplicate native": VALID.replace(
                native(2, 1, "0.5"), native(2, 1, "0.5") * 2
            ),
            "missing native": VALID.replace(native(2, 1, "0.5"), ""),
            "native at beta one": VALID.replace(
                homotopy(2, 0, "1"), homotopy(2, 0, "1") + native(2, 0, "1")
            ),
            "missing homotopy": VALID.replace(homotopy(2, 1, "0.5"), ""),
            "homotopy at iteration 1": VALID.replace(
                commit(1, "0.5"), homotopy(1, 0, "1") + commit(1, "0.5")
            ),
            "commit without trial": VALID.replace(trial(2, 1, "0.5"), ""),
            "commit iteration gap": VALID.replace(commit(2, "0.4"), commit(3, "0.4")),
            "first commit not iteration 1": VALID.replace(
                trial(1, 0, "1") + commit(1, "0.5"), trial(2, 0, "1") + commit(2, "0.5")
            ),
            "duplicate commit": VALID.replace(commit(2, "0.4"), commit(2, "0.4") * 2),
            "rejection wrong retry": VALID.replace(rejected(2, 1), rejected(2, 2)),
            "rejection wrong iteration": VALID.replace(rejected(2, 1), rejected(3, 1)),
            "pending attempt at terminal": VALID.replace(
                "Converged NO Iterations 2\n",
                trial(3, 0, "1") + "Converged NO Iterations 2\n",
            ),
        }
        for name, text in mutations.items():
            with self.subTest(name=name):
                self.assertRejected(text)

    def test_value_mutations(self):
        mutations = {
            "identity l1 above bound": VALID.replace(
                "previous_identity_l1=0", "previous_identity_l1=0.01", 1
            ),
            "identity l1 negative": VALID.replace(
                "previous_identity_l1=0", "previous_identity_l1=-0.01", 1
            ),
            "identity linf negative": VALID.replace(
                "previous_identity_linf=0", "previous_identity_linf=-1", 1
            ),
            "homotopy committed forged": VALID.replace(
                "exact_physical_residual_oracle=0 committed=0",
                "exact_physical_residual_oracle=0 committed=1",
                1,
            ),
            "homotopy qualified forged": VALID.replace(
                "committed=0 qualified=0", "committed=0 qualified=1", 1
            ),
            "oracle claimed": VALID.replace(
                "exact_physical_residual_oracle=0",
                "exact_physical_residual_oracle=1",
                1,
            ),
            "native qualified forged": VALID.replace(
                "native_operator_qualified=0", "native_operator_qualified=1"
            ),
            "native committed forged": VALID.replace(
                "native_operator_qualified=0 committed=0",
                "native_operator_qualified=0 committed=1",
            ),
            "native negative gap": VALID.replace("relative_l1=0.03", "relative_l1=-1"),
            "worst face negative": VALID.replace("worst_face=7", "worst_face=-1"),
            "worst face fractional": VALID.replace("worst_face=7", "worst_face=7.5"),
            "merit hides component": VALID.replace("merit=0.4", "merit=0.3"),
            "component negative": VALID.replace("k=0.01", "k=-0.01", 1),
            "commit converged bogus": VALID.replace("converged=0", "converged=yes", 1),
            "commit qualified forged": VALID.replace(
                "converged=0 qualified=0", "converged=0 qualified=1", 1
            ),
        }
        for name, text in mutations.items():
            with self.subTest(name=name):
                self.assertRejected(text)

    def test_terminal_mutations(self):
        mutations = {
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
            "unanchored converged": VALID.replace(
                "Converged NO Iterations 2\n", "note Converged NO Iterations 2\n"
            ),
        }
        for name, text in mutations.items():
            with self.subTest(name=name):
                self.assertRejected(text)

    def test_argument_validation(self):
        cases = [
            (VALID, (0,)),
            (VALID, (-1,)),
            (VALID, (True,)),
            (VALID, ("2",)),
            (VALID, (2.0,)),
            (VALID, (3,)),
            (None, ()),
            (b"log", ()),
            ("x" * 2_000_000, ()),
            ("", ()),
        ]
        for text, args in cases:
            with self.subTest(args=args, kind=type(text).__name__):
                self.assertRejected(text, *args)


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
                ["--log", str(log), "--output", str(output), "--min-commits", "2"]
            )
            self.assertEqual(code, 0)
            self.assertEqual(json.loads(output.read_text())["commits"], 2)
            self.assertEqual(json.loads(stdout)["status"], "INCOMPLETE_UNQUALIFIED")
            # --output stays optional (nominal CLI schema unchanged).
            code, stdout, _ = self.run_main(["--log", str(log)])
            self.assertEqual(code, 0)
            self.assertEqual(json.loads(stdout)["commits"], 2)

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
                ["--log", str(log), "--output", str(output), "--min-commits", "0"],
                ["--log", str(log), "--output", str(output), "--min-commits", "-1"],
                ["--log", str(log), "--output", str(output), "--min-commits", "x"],
                ["--log", str(log), "--output", str(output), "--min-commits", "01"],
                "not-a-list",
                [42],
            ]
            for argv in cases:
                with self.subTest(argv=argv):
                    code, _, err = self.run_main(argv)
                    self.assertEqual(code, 2)
                    self.assertIn("V48", err)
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

            alias = Path(tmp) / "alias.json"
            os.link(log, alias)
            code, _, _ = self.run_main(["--log", str(log), "--output", str(alias)])
            self.assertEqual(code, 2)
            self.assertEqual(log.read_text(), VALID)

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
            self.assertIn("V48", result.stderr)

    def test_cli_invalid_log_and_help(self):
        with tempfile.TemporaryDirectory() as tmp:
            log = Path(tmp) / "log.txt"
            output = Path(tmp) / "out.json"
            log.write_text("garbage\n")
            code, _, err = self.run_main(["--log", str(log), "--output", str(output)])
            self.assertEqual(code, 2)
            self.assertIn("V48", err)
            self.assertFalse(output.exists())
            log.write_bytes(b"\xff\xfe" + VALID.encode())
            code, _, err = self.run_main(["--log", str(log), "--output", str(output)])
            self.assertEqual(code, 2)
            self.assertFalse(output.exists())
            code, stdout, _ = self.run_main(["--help"])
            self.assertEqual(code, 0)
            self.assertIn("--log", stdout)


if __name__ == "__main__":
    unittest.main()
