"""Fail-closed validation for the V67 BFS block-probe auditor.

Producer contract (``steady_incompressible_solver.h`` +
``bfs_block_probe_v67.h`` + ``comparable_physical_merit_v65.h``): at
iteration 23, retries 0/4/8/10 first emit nine
``BFS_BLOCK_COUNTERFACTUAL_V67`` rows in the fixed mix order, retry 0
then emits eleven ``BFS_FULL_SIX_COUNTERFACTUAL_V67`` rows for
alpha = 2**-power (power 0..10), and every retry ends with its full
``GLOBAL_SAME_OPERATOR_TRIAL_V65`` row, all
``scientific<<setprecision(12)`` with the same beta token. Anything
else -- duplicate fields resolved last-wins, junk or unknown tokens, a
marker cited in other text, coerced numbers (``1_0``, ``01``, ``+1``,
underflow ``1e-999``), a qualification claim in any assignment form,
symlinked or aliased evidence -- must fail closed instead of being
reinterpreted. The counterfactual rows are never a qualification.
"""

import contextlib
import io
import json
import os
import signal
import tempfile
import unittest
from pathlib import Path

from scripts.audit_bfs_v67_block_probe import FRACTIONS, RETRIES, audit, main


def sci(value):
    return f"{value:.12e}"


def block_line(retry, beta, k, w, ratio=None, growth=None):
    if ratio is None:
        ratio = 0.99 if w < 0.75 else 0.998
    if growth is None:
        growth = 1.1 if k < 1.0 else 2.0
    joint = growth <= 1.2
    monotone = ratio <= 0.995
    return (
        f"BFS_BLOCK_COUNTERFACTUAL_V67 iteration=23 retry={retry:d} "
        f"beta={sci(beta)} k_fraction={sci(k)} omega_fraction={sci(w)} "
        f"merit_ratio={sci(ratio)} largest_growth={sci(growth)} worst_block=5 "
        f"joint_ok={int(joint):d} monotone_ok={int(monotone):d} "
        f"original_guards_ok={int(joint and monotone):d} "
        f"armijo_reference={sci(1.0 - 0.005 * beta)} "
        "counterfactual=1 transport_solved=0 committed=0 qualified=0"
    )


def full_line(power, ratio=None, growth=1.1):
    if ratio is None:
        ratio = 0.99 if power == 0 else 0.999
    if power == 0:
        growth = 2.0  # alpha=1 reproduces the retry-0 V65 trial
    joint = growth <= 1.2
    monotone = ratio <= 0.995
    return (
        f"BFS_FULL_SIX_COUNTERFACTUAL_V67 iteration=23 retry=0 "
        f"alpha={sci(2.0 ** (-power))} merit_ratio={sci(ratio)} "
        f"largest_growth={sci(growth)} worst_block=5 "
        f"joint_ok={int(joint):d} monotone_ok={int(monotone):d} "
        f"original_guards_ok={int(joint and monotone):d} "
        "counterfactual=1 carrier_sole_beta=0 committed=0 qualified=0"
    )


def trial_line(retry, beta, ratio=0.99, growth=2.0, iteration=23):
    joint = growth <= 1.2
    monotone = ratio <= 0.995
    accepted = joint and monotone
    return (
        f"GLOBAL_SAME_OPERATOR_TRIAL_V65 iteration={iteration:d} "
        f"retry={retry:d} beta={sci(beta)} baseline=0 "
        f"old_merit={sci(2.0)} trial_merit={sci(2.0 * ratio)} "
        f"ratio={sci(ratio)} largest_growth={sci(growth)} worst_block=5 "
        f"joint_ok={int(joint):d} monotone_ok={int(monotone):d} "
        f"accepted={int(accepted):d} "
        f"old_rc_gap={sci(1e-14)} trial_rc_gap={sci(1e-14)} "
        f"old_div_gap={sci(1e-15)} trial_div_gap={sci(1e-15)} "
        f"old_authoritative_phi_gap={sci(1e-3)} "
        f"trial_authoritative_phi_gap={sci(2e-3)} "
        "same_state_operator=1 qualified=0 committed=0"
    )


def nominal_log():
    """Producer-form fragment: iteration 23, retries 0..10, all rejected."""
    parts = []
    for retry in range(11):
        beta = 2.0 ** (-retry)
        if retry in RETRIES:
            for k, w in FRACTIONS:
                parts.append(block_line(retry, beta, k, w))
        if retry == 0:
            for power in range(11):
                parts.append(full_line(power))
        parts.append(trial_line(retry, beta))
    return "\n".join(parts) + "\n"


def mutate(text, old, new, count=1):
    assert old in text, old
    return text.replace(old, new, count)


class NominalTests(unittest.TestCase):
    def test_nominal_output(self):
        evidence = audit(nominal_log())
        self.assertEqual(evidence["counterfactual_count"], 36)
        self.assertEqual(evidence["full_six_count"], 11)
        self.assertEqual(len(evidence["historical_v65_trials"]), 11)
        self.assertEqual(evidence["would_pass_historical_gates"], 12)
        self.assertEqual(evidence["armijo_only_count"], 9)
        self.assertFalse(evidence["physical_qualification"])
        self.assertFalse(evidence["transport_solved"])
        self.assertTrue(evidence["compared_against_v65_unchanged"])

    def test_crlf_and_other_lines_tolerated(self):
        text = "solver banner\n" + nominal_log().replace("\n", "\r\n")
        self.assertEqual(audit(text)["counterfactual_count"], 36)

    def test_printing_band_at_thresholds(self):
        # A true growth just above 1.20 prints as 1.200000000000e+00
        # with joint_ok=0; a true ratio just above 0.995 prints as
        # 9.950000000000e-01 with monotone_ok=0. Both are producer rows.
        text = mutate(
            nominal_log(),
            "largest_growth=1.100000000000e+00 worst_block=5 joint_ok=1 "
            "monotone_ok=1 original_guards_ok=1",
            "largest_growth=1.200000000000e+00 worst_block=5 joint_ok=0 "
            "monotone_ok=1 original_guards_ok=0",
        )
        text = mutate(
            text,
            "merit_ratio=9.900000000000e-01 largest_growth=1.100000000000e+00",
            "merit_ratio=9.950000000000e-01 largest_growth=1.100000000000e+00",
        )
        text = mutate(
            text,
            "joint_ok=1 monotone_ok=1 original_guards_ok=1 "
            "armijo_reference=9.950000000000e-01",
            "joint_ok=1 monotone_ok=0 original_guards_ok=0 "
            "armijo_reference=9.950000000000e-01",
        )
        evidence = audit(text)
        self.assertEqual(evidence["counterfactual_count"], 36)

    def test_partial_require_all_false(self):
        lines = nominal_log().splitlines()
        # Retry-0 unit only: 9 block rows + 11 full-six rows + trial.
        evidence = audit("\n".join(lines[:21]), require_all=False)
        self.assertEqual(evidence["counterfactual_count"], 9)
        self.assertEqual(evidence["full_six_count"], 11)
        with self.assertRaises(ValueError):
            audit("\n".join(lines[:20]), require_all=False)  # no trial
        with self.assertRaises(ValueError):
            audit("\n".join(lines[:9]), require_all=False)  # truncated


class ParsingTests(unittest.TestCase):
    def reject(self, text):
        with self.assertRaises(ValueError):
            audit(text)

    def test_malformed_records(self):
        text = nominal_log()
        lines = text.splitlines()
        first = lines[0]
        cases = {
            "duplicate field last-wins": mutate(
                text, first, first + " merit_ratio=9.900000000000e-01"
            ),
            "unknown field": mutate(text, first, first + " extra=1"),
            "junk token": mutate(text, first, first + " junk"),
            "field order swapped": mutate(
                text,
                "beta=1.000000000000e+00 k_fraction=0.000000000000e+00",
                "k_fraction=0.000000000000e+00 beta=1.000000000000e+00",
            ),
            "marker cited": mutate(text, first, "note: " + first),
            "marker indented": mutate(text, first, " " + first),
            "trailing space": mutate(text, first, first + " "),
            "double space": mutate(
                text, "iteration=23 retry=0", "iteration=23  retry=0"
            ),
            "tab separator": mutate(
                text, "iteration=23 retry=0", "iteration=23\tretry=0"
            ),
            "truncated block": mutate(text, first, first.replace(" worst_block=5", "")),
            "truncated trial": mutate(
                text,
                lines[20],
                "GLOBAL_SAME_OPERATOR_TRIAL_V65 iteration=23 retry=0 "
                "beta=1.000000000000e+00 ratio=9.900000000000e-01",
            ),
            "marker suffix": mutate(text, first, first.replace("_V67 ", "_V67X ", 1)),
        }
        for name, bad in cases.items():
            with self.subTest(name=name):
                self.reject(bad)

    def test_coercions(self):
        text = nominal_log()
        cases = {
            "iteration leading zero": ("iteration=23", "iteration=023"),
            "iteration signed": ("iteration=23", "iteration=+23"),
            "iteration float": ("iteration=23", "iteration=23.0"),
            "retry leading zero": ("retry=0 beta", "retry=00 beta"),
            "retry unicode digit": ("retry=0 beta", "retry=٠ beta"),
            "beta flat": ("beta=1.000000000000e+00", "beta=1.0"),
            "beta signed": ("beta=1.000000000000e+00", "beta=+1.000000000000e+00"),
            "beta short mantissa": ("beta=1.000000000000e+00", "beta=1.0e+00"),
            "beta short exponent": ("beta=1.000000000000e+00", "beta=1.000000000000e0"),
            "beta non-normalized": (
                "beta=1.000000000000e+00",
                "beta=10.000000000000e-01",
            ),
            "beta underscore": ("beta=1.000000000000e+00", "beta=1_0"),
            "fraction flat": ("k_fraction=2.500000000000e-01", "k_fraction=0.25"),
            "ratio underflow": (
                "merit_ratio=9.900000000000e-01",
                "merit_ratio=9.900000000000e-999",
            ),
            "ratio overflow": (
                "merit_ratio=9.900000000000e-01",
                "merit_ratio=9.900000000000e+999",
            ),
            "ratio inf": ("merit_ratio=9.900000000000e-01", "merit_ratio=inf"),
            "ratio nan": ("merit_ratio=9.900000000000e-01", "merit_ratio=nan"),
            "ratio negative zero": (
                "merit_ratio=9.900000000000e-01",
                "merit_ratio=-0.000000000000e+00",
            ),
            "worst_block leading zero": ("worst_block=5", "worst_block=05"),
            "worst_block signed": ("worst_block=5", "worst_block=+5"),
            "worst_block unicode": ("worst_block=5", "worst_block=٥"),
            "flag leading zero": ("joint_ok=1", "joint_ok=01"),
            "flag word": ("joint_ok=1", "joint_ok=true"),
            "flag two": ("joint_ok=1", "joint_ok=2"),
            "alpha flat": ("alpha=5.000000000000e-01", "alpha=0.5"),
            "alpha inexact token": (
                "alpha=5.000000000000e-01",
                "alpha=5.000000000001e-01",
            ),
        }
        for name, (old, new) in cases.items():
            with self.subTest(name=name):
                self.reject(mutate(text, old, new))

    def test_claims(self):
        text = nominal_log()
        for claim in (
            "qualified=1",
            "physical_qualification: true",
            "solver_qualified=yes",
            "qualified = 1.0",
            '"qualified": true',
            "physical_qualified=01",
        ):
            with self.subTest(claim=claim):
                self.reject(text + claim + "\n")
        # A genuine unrelated commit row elsewhere is not a V67 claim.
        evidence = audit(text + "OTHER_ROW committed=1 qualified=0\n")
        self.assertEqual(evidence["counterfactual_count"], 36)

    def test_text_type_and_nul(self):
        for bad in (None, b"log", 42):
            with (
                self.subTest(bad=type(bad).__name__),
                self.assertRaises((TypeError, ValueError)),
            ):
                audit(bad)
        self.reject(nominal_log() + "\x00\n")


class RelationTests(unittest.TestCase):
    def reject(self, text):
        with self.assertRaises(ValueError):
            audit(text)

    def test_block_relations(self):
        text = nominal_log()
        cases = {
            "counterfactual cleared": ("counterfactual=1", "counterfactual=0"),
            "transport solved": ("transport_solved=0", "transport_solved=1"),
            "block committed": (
                "transport_solved=0 committed=0",
                "transport_solved=0 committed=1",
            ),
            "block qualified": ("committed=0 qualified=0", "committed=0 qualified=1"),
            "beta above one": (
                "beta=1.000000000000e+00 k_fraction",
                "beta=1.100000000000e+00 k_fraction",
            ),
            "beta zero": (
                "beta=1.000000000000e+00 k_fraction",
                "beta=0.000000000000e+00 k_fraction",
            ),
            "armijo reference wrong": (
                "armijo_reference=9.950000000000e-01",
                "armijo_reference=9.000000000000e-01",
            ),
            "joint flag beyond band": (
                "largest_growth=1.100000000000e+00 worst_block=5 joint_ok=1",
                "largest_growth=1.200000000100e+00 worst_block=5 joint_ok=1",
            ),
            "joint flag cleared beyond band": (
                (
                    "largest_growth=1.100000000000e+00 worst_block=5 joint_ok=1 "
                    "monotone_ok=1 original_guards_ok=1"
                ),
                (
                    "largest_growth=1.199999999900e+00 worst_block=5 joint_ok=0 "
                    "monotone_ok=1 original_guards_ok=0"
                ),
            ),
            "guards flag inconsistent": (
                "original_guards_ok=1 armijo_reference",
                "original_guards_ok=0 armijo_reference",
            ),
            "worst block out of range": ("worst_block=5", "worst_block=6"),
            "beta token differs from trial": (
                "retry=4 beta=6.250000000000e-02 k_fraction=0.000000000000e+00",
                "retry=4 beta=6.250000000001e-02 k_fraction=0.000000000000e+00",
            ),
        }
        for name, (old, new) in cases.items():
            with self.subTest(name=name):
                self.reject(mutate(text, old, new))

    def test_full_six_relations(self):
        text = nominal_log()
        cases = {
            "carrier sole beta": ("carrier_sole_beta=0", "carrier_sole_beta=1"),
            "full committed": (
                "carrier_sole_beta=0 committed=0",
                "carrier_sole_beta=0 committed=1",
            ),
            "alpha one ratio mismatch": (
                "alpha=1.000000000000e+00 merit_ratio=9.900000000000e-01",
                "alpha=1.000000000000e+00 merit_ratio=9.800000000000e-01",
            ),
            "alpha one growth mismatch": (
                (
                    "alpha=1.000000000000e+00 merit_ratio=9.900000000000e-01 "
                    "largest_growth=2.000000000000e+00 worst_block=5 joint_ok=0"
                ),
                (
                    "alpha=1.000000000000e+00 merit_ratio=9.900000000000e-01 "
                    "largest_growth=1.100000000000e+00 worst_block=5 joint_ok=1"
                ),
            ),
        }
        for name, (old, new) in cases.items():
            with self.subTest(name=name):
                self.reject(mutate(text, old, new))

    def test_trial_relations(self):
        text = nominal_log()
        cases = {
            "ratio contradicts merits": (
                "old_merit=2.000000000000e+00",
                "old_merit=3.000000000000e+00",
            ),
            "accepted contradicts gates": ("accepted=0", "accepted=1"),
            "joint flag flipped": (
                "worst_block=5 joint_ok=0 monotone_ok=1 accepted=0",
                "worst_block=5 joint_ok=1 monotone_ok=1 accepted=0",
            ),
            "baseline at iteration 23": ("baseline=0", "baseline=1"),
            "same operator cleared": ("same_state_operator=1", "same_state_operator=0"),
            "trial qualified": (
                "same_state_operator=1 qualified=0",
                "same_state_operator=1 qualified=1",
            ),
            "trial committed": ("qualified=0 committed=0", "qualified=0 committed=1"),
            "rc gap too large": (
                "old_rc_gap=1.000000000000e-14",
                "old_rc_gap=1.000000000000e-09",
            ),
        }
        for name, (old, new) in cases.items():
            with self.subTest(name=name):
                self.reject(mutate(text, old, new))


class SequenceTests(unittest.TestCase):
    def reject(self, text):
        with self.assertRaises(ValueError):
            audit(text)

    def test_sequence(self):
        text = nominal_log()
        lines = text.splitlines()
        swapped_mixes = lines[:]
        swapped_mixes[0], swapped_mixes[1] = swapped_mixes[1], swapped_mixes[0]
        swapped_alpha = lines[:]
        swapped_alpha[10], swapped_alpha[11] = swapped_alpha[11], swapped_alpha[10]
        trial_first = [lines[20]] + lines[:20] + lines[21:]
        missing_retry1 = lines[:21] + lines[22:]
        duplicate_trial = lines + [lines[-1]]
        missing_block = lines[1:]
        extra_trial_retry11 = lines + [trial_line(11, 2.0**-11)]
        cases = {
            "mix order shuffled": swapped_mixes,
            "alpha order shuffled": swapped_alpha,
            "trial before probes": trial_first,
            "retry skipped": missing_retry1,
            "duplicate trial": duplicate_trial,
            "missing block row": missing_block,
        }
        for name, bad in cases.items():
            with self.subTest(name=name):
                self.reject("\n".join(bad) + "\n")
        # Retries beyond 10 are genuine producer continuation.
        evidence = audit("\n".join(extra_trial_retry11) + "\n")
        self.assertEqual(len(evidence["historical_v65_trials"]), 12)


class MainTests(unittest.TestCase):
    def run_main(self, argv):
        stdout = io.StringIO()
        stderr = io.StringIO()
        with contextlib.redirect_stdout(stdout), contextlib.redirect_stderr(stderr):
            code = main(argv)
        return code, stdout.getvalue(), stderr.getvalue()

    def test_main_nominal_and_errors(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            log = root / "run.log"
            log.write_text(nominal_log(), encoding="utf-8")
            out = root / "nested" / "report.json"
            code, stdout, _ = self.run_main(["--log", str(log), "--output", str(out)])
            self.assertEqual(code, 0)
            self.assertIn("V67_COUNTERFACTUAL_AUDIT_COMPLETE 36", stdout)
            self.assertIn("physical_qualification=0", stdout)
            report = json.loads(out.read_text(encoding="utf-8"))
            self.assertEqual(report["counterfactual_count"], 36)

            # Output aliasing the evidence is refused, log untouched.
            before = log.read_bytes()
            code, _, stderr = self.run_main(["--log", str(log), "--output", str(log)])
            self.assertEqual(code, 3)
            self.assertNotIn("Traceback", stderr)
            self.assertEqual(log.read_bytes(), before)

            link = root / "link.log"
            link.symlink_to(log)
            code, _, _ = self.run_main(["--log", str(link), "--output", str(out)])
            self.assertEqual(code, 3)

            out_link = root / "out-link.json"
            out_link.symlink_to(out)
            code, _, _ = self.run_main(["--log", str(log), "--output", str(out_link)])
            self.assertEqual(code, 3)

            hard = root / "hard.json"
            os.link(log, hard)
            code, _, _ = self.run_main(["--log", str(log), "--output", str(hard)])
            self.assertEqual(code, 3)
            self.assertEqual(log.read_bytes(), before)

            code, _, stderr = self.run_main(
                ["--log", str(root / "absent.log"), "--output", str(out)]
            )
            self.assertEqual(code, 3)
            self.assertNotIn("Traceback", stderr)

            bad = root / "bad.log"
            bad.write_bytes(b"\xff\xfe not utf-8")
            code, _, stderr = self.run_main(["--log", str(bad), "--output", str(out)])
            self.assertEqual(code, 3)
            self.assertNotIn("Traceback", stderr)

            code, _, _ = self.run_main(["--log", str(root), "--output", str(out)])
            self.assertEqual(code, 3)

    def test_main_fifo_does_not_block(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            fifo = root / "run.fifo"
            os.mkfifo(fifo)

            def handler(signum, frame):
                raise TimeoutError("main blocked on FIFO")

            previous = signal.signal(signal.SIGALRM, handler)
            signal.alarm(5)
            try:
                code, _, _ = self.run_main(
                    ["--log", str(fifo), "--output", str(root / "out.json")]
                )
            finally:
                signal.alarm(0)
                signal.signal(signal.SIGALRM, previous)
            self.assertEqual(code, 3)


if __name__ == "__main__":
    unittest.main()
