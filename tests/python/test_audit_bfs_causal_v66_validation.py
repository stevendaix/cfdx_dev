"""Fail-closed validation regressions for the V66 BFS causal audit.

Producer contract (``steady_incompressible_solver.h`` +
``bfs_flux_sst_causal_v66.h``): at iterations 22 and 23 only, each V65
trial is preceded by one carrier row, three omega hotspot rows (worst
change / worst trial / worst old) and, at retry 0 or >= 8, one omega
budget row, all ``scientific<<setprecision(12)``; then the V65 trial
row itself. An accepted trial is followed by one V65 commit and one
V13 committed row; a rejected group halts the log. Anything else --
duplicate/unknown/junk fields, a cited marker, coerced numbers,
relations contradicting the producer, a qualification claim in any
assignment form, symlinked or aliased evidence -- must fail closed.
"""

import contextlib
import io
import json
import os
import signal
import tempfile
import unittest
from pathlib import Path

from scripts.audit_bfs_causal_v66 import audit, check_unmodified_v65_trace, main


def sci(value):
    return f"{value:.12e}"


def render(marker, row):
    return marker + " " + " ".join(f"{k}={v}" for k, v in row.items()) + "\n"


def carrier(iteration=23, retry=0, **over):
    row = {
        "iteration": str(iteration),
        "retry": str(retry),
        "beta": sci(1.0),
        "old_carrier_gap": sci(0.002),
        "trial_carrier_gap": sci(0.003),
        "old_carrier_div_gap": sci(0.0001),
        "trial_carrier_div_gap": sci(0.0002),
        "worst_face": "5",
        "worst_div_cell": "7",
        "old_rau_carrier_gap": sci(0.01),
        "trial_rau_carrier_gap": sci(0.3),
        "old_rau_carrier_available": "1",
        "trial_rau_carrier_cell": "3",
        "trial_rau_carrier_component": "1",
        "old_nut_carrier_gap": sci(0.02),
        "trial_nut_carrier_gap": sci(0.04),
        "trial_nut_carrier_cell": "8",
        "rau_change": sci(0.2),
        "rau_cell": "3",
        "rau_component": "1",
        "nut_change": sci(0.4),
        "nut_cell": "8",
        "omega_change_cell": "7",
        "omega_trial_cell": "7",
        "omega_old_cell": "6",
        "physical_qualified": "0",
        "committed": "0",
    }
    row.update(over)
    return render("BFS_CARRIER_COHERENCE_V66", row)


def hotspot(cell=7, iteration=23, retry=0, **over):
    row = {
        "iteration": str(iteration),
        "retry": str(retry),
        "beta": sci(1.0),
        "cell": str(cell),
        "x": sci(0.2),
        "y": sci(0.3),
        "z": sci(0.0),
        "old_raw": sci(1.0),
        "trial_raw": sci(2.0),
        "delta": sci(1.0),
        "omega_old": sci(1.0),
        "omega_trial": sci(2.0),
        "k_old": sci(0.3),
        "k_trial": sci(0.4),
        "nut_old": sci(0.1),
        "nut_trial": sci(0.2),
        "physical_qualified": "0",
        "committed": "0",
    }
    row.update(over)
    return render("BFS_OMEGA_HOTSPOT_V66", row)


def budget(iteration=23, retry=0, scale=1.0, **over):
    row = {
        "iteration": str(iteration),
        "retry": str(retry),
        "beta": sci(1.0),
        "cell": "7",
        "convection": sci(1.0 * scale),
        "diffusion": sci(1.0 * scale),
        "production": sci(-2.0 * scale),
        "destruction": sci(1.0 * scale),
        "cross": sci(0.0),
        "sum": sci(1.0 * scale),
        "residual_delta": sci(1.0 * scale),
        "closure": sci(0.0),
        "old_row": sci(1.0 * scale),
        "trial_row": sci(2.0 * scale),
        "old_wall_flux": sci(0.0),
        "trial_wall_flux": sci(0.0),
        "owner_constraint": "0",
        "oracle_gap_old": sci(0.0),
        "oracle_gap_trial": sci(0.0),
        "physical_qualified": "0",
        "committed": "0",
    }
    row.update(over)
    return render("BFS_OMEGA_BUDGET_V66", row)


def trial(iteration=23, retry=0, accepted=False, **over):
    row = {
        "iteration": str(iteration),
        "retry": str(retry),
        "beta": sci(1.0),
        "baseline": "1" if iteration == 1 else "0",
        "old_merit": sci(2.0),
        "trial_merit": sci(1.0),
        "ratio": sci(0.5),
        "largest_growth": sci(1.0 if accepted else 20.0),
        "worst_block": "5",
        "joint_ok": "1" if accepted else "0",
        "monotone_ok": "1",
        "accepted": "1" if accepted else "0",
        "old_rc_gap": sci(1e-12),
        "trial_rc_gap": sci(2e-12),
        "old_div_gap": sci(1e-12),
        "trial_div_gap": sci(2e-12),
        "old_authoritative_phi_gap": sci(0.002),
        "trial_authoritative_phi_gap": sci(0.003),
        "same_state_operator": "1",
        "qualified": "0",
        "committed": "0",
    }
    row.update(over)
    return render("GLOBAL_SAME_OPERATOR_TRIAL_V65", row)


def commit(iteration=22, **over):
    row = {
        "iteration": str(iteration),
        "merit": sci(1.0),
        "ratio": sci(0.5),
        "baseline": "1" if iteration == 1 else "0",
        "physical_converged": "0",
        "qualified": "0",
    }
    row.update(over)
    return render("GLOBAL_SAME_OPERATOR_COMMITTED_V65", row)


def physical(iteration=22, **over):
    row = {
        "iteration": str(iteration),
        "U": "0.5",
        "p_continuity": "0.25",
        "k": "0.125",
        "omega": "0.0625",
        "nut_closure": "0",
        "merit": "1",
        "converged": "0",
        "qualified": "0",
    }
    row.update(over)
    return render("GLOBAL_NONLINEAR_COMMITTED_V13", row)


def group(iteration=23, retry=0, accepted=False, with_budget=None, **parts):
    if with_budget is None:
        with_budget = retry == 0 or retry >= 8
    text = parts.get("carrier", carrier(iteration, retry))
    text += parts.get(
        "hotspots",
        hotspot(7, iteration, retry)
        + hotspot(7, iteration, retry)
        + hotspot(6, iteration, retry),
    )
    if with_budget:
        text += parts.get("budget", budget(iteration, retry))
    text += parts.get("trial", trial(iteration, retry, accepted))
    return text


def sample():
    return group()


class NominalTests(unittest.TestCase):
    def test_nominal_output(self):
        self.assertEqual(
            audit(sample()),
            {
                "schema": "CFDX-BFS-V66-CAUSAL/1",
                "cases": [
                    {
                        "iteration": 23,
                        "retry": 0,
                        "beta": 1.0,
                        "carrier_gap": 0.003,
                        "carrier_face": 5,
                        "rAU_relative_change": 0.2,
                        "nut_relative_change": 0.4,
                        "omega": [
                            {
                                "cell": 7,
                                "raw_old": 1.0,
                                "raw_trial": 2.0,
                                "delta": 1.0,
                                "position": [0.2, 0.3, 0.0],
                            },
                            {
                                "cell": 7,
                                "raw_old": 1.0,
                                "raw_trial": 2.0,
                                "delta": 1.0,
                                "position": [0.2, 0.3, 0.0],
                            },
                            {
                                "cell": 6,
                                "raw_old": 1.0,
                                "raw_trial": 2.0,
                                "delta": 1.0,
                                "position": [0.2, 0.3, 0.0],
                            },
                        ],
                        "omega_budget_delta": {
                            "convection": 1.0,
                            "diffusion": 1.0,
                            "production": -2.0,
                            "destruction": 1.0,
                            "cross": 0.0,
                        },
                        "v65_accepted": False,
                    }
                ],
                "trial_count": 1,
                "budget_count": 1,
                "physical_qualification": False,
                "convergence_claim": False,
            },
        )

    def test_two_trials_and_accepted_window(self):
        text = group(22, 0, accepted=True) + commit(22) + physical(22)
        text += group(23, 0) + group(23, 1)
        result = audit(text)
        self.assertEqual(result["trial_count"], 3)
        self.assertEqual(result["budget_count"], 2)

    def test_large_cancelling_budget_closes(self):
        text = group(budget=budget(scale=1e6))
        self.assertEqual(audit(text)["budget_count"], 1)

    def test_unavailable_old_rau_gap_zero(self):
        text = group(
            carrier=carrier(old_rau_carrier_available="0", old_rau_carrier_gap=sci(0.0))
        )
        self.assertEqual(audit(text)["trial_count"], 1)


class ParsingTests(unittest.TestCase):
    def test_malformed_records(self):
        base = sample()
        lines = base.splitlines(keepends=True)
        cases = {
            "duplicate field": base.replace(
                "beta=" + sci(1.0), "beta=" + sci(9.0) + " beta=" + sci(1.0), 1
            ),
            "unknown field": base.replace("worst_face=5", "worst_face=5 junk=1"),
            "junk token": base.replace("worst_face=5", "worst_face=5 stray"),
            "truncated carrier": "".join(
                [lines[0].rsplit(" ", 1)[0] + "\n", *lines[1:]]
            ),
            "truncated trial": base.rsplit(" ", 1)[0] + "\n",
            "old fixture trial": base.replace(
                trial(),
                "GLOBAL_SAME_OPERATOR_TRIAL_V65 iteration=23 retry=0 "
                "beta=1 accepted=0 committed=0 qualified=0\n",
            ),
            "cited marker": "see " + base,
            "indented marker": " " + base,
            "marker suffix junk": base + "BFS_OMEGA_BUDGET_V66XYZ iteration=23\n",
            "double space": base.replace(" retry=0", "  retry=0", 1),
            "trailing space": base.replace("\n", " \n", 1),
            "tab separator": base.replace(" retry=0", "\tretry=0", 1),
            "field reorder": base.replace(
                "worst_face=5 worst_div_cell=7", "worst_div_cell=7 worst_face=5"
            ),
            "crlf junk": base.replace("\n", "\r\r\n", 1),
            "nul": base + "\x00\n",
        }
        for name, text in cases.items():
            with self.subTest(name=name):
                self.assertRaises(ValueError, audit, text)

    def test_claims(self):
        base = sample()
        for claim in (
            "qualified=1\n",
            "physical_qualified=true\n",
            '{"physical_qualification": true}\n',
            "physically_qualified=yes\n",
            "committed=1\n",
            "convergence_claim=1\n",
            "qualified: 01\n",
        ):
            with self.subTest(claim=claim):
                self.assertRaises(ValueError, audit, base + claim)

    def test_coercions(self):
        base = sample()
        cases = {
            "iteration leading zero": base.replace("iteration=23", "iteration=023", 1),
            "iteration plus": base.replace("iteration=23", "iteration=+23", 1),
            "iteration float": base.replace("iteration=23", "iteration=23.0", 1),
            "retry double zero": base.replace("retry=0", "retry=00", 1),
            "beta plain": base.replace("beta=" + sci(1.0), "beta=1", 1),
            "beta short mantissa": base.replace("beta=" + sci(1.0), "beta=1.0e+00", 1),
            "beta short exponent": base.replace(
                "beta=" + sci(1.0), "beta=1.000000000000e+0", 1
            ),
            "beta unnormalised": base.replace(
                "beta=" + sci(1.0), "beta=01.000000000000e+00", 1
            ),
            "beta zero mantissa": base.replace(
                "beta=" + sci(1.0), "beta=0.100000000000e+01", 1
            ),
            "beta negative": base.replace("beta=" + sci(1.0), "beta=" + sci(-1.0), 1),
            "beta underflow": base.replace(
                "beta=" + sci(1.0), "beta=1.000000000000e-999", 1
            ),
            "beta inf": base.replace("beta=" + sci(1.0), "beta=inf", 1),
            "worst_face negative": base.replace("worst_face=5", "worst_face=-1"),
            "worst_face float": base.replace("worst_face=5", "worst_face=5.0"),
            "cell unicode": base.replace(" cell=7", " cell=٧", 1),
            "flag double zero": base.replace("committed=0", "committed=00", 1),
            "flag true": base.replace("committed=0", "committed=true", 1),
            "gap underscore": base.replace(
                "rau_change=" + sci(0.2), "rau_change=2_0", 1
            ),
        }
        for name, text in cases.items():
            with self.subTest(name=name):
                self.assertRaises(ValueError, audit, text)

    def test_text_type(self):
        self.assertRaises(TypeError, audit, None)
        self.assertRaises(TypeError, audit, sample().encode())


class RelationTests(unittest.TestCase):
    def test_v65_relations(self):
        cases = {
            "ratio": group(trial=trial(ratio=sci(0.25))),
            "joint_ok": group(trial=trial(joint_ok="1")),
            "monotone_ok": group(trial=trial(monotone_ok="0")),
            "accepted gate": group(trial=trial(accepted="1")),
            "baseline": group(trial=trial(baseline="1")),
            "worst_block": group(trial=trial(worst_block="6")),
            "rc gap": group(trial=trial(old_rc_gap=sci(1e-6))),
            "same operator": group(trial=trial(same_state_operator="0")),
            "qualified": group(trial=trial(qualified="1")),
        }
        for name, text in cases.items():
            with self.subTest(name=name):
                self.assertRaises(ValueError, audit, text)

    def test_carrier_relations(self):
        cases = {
            "beta mismatch": group(carrier=carrier(beta=sci(0.5))),
            "hotspot beta": group(
                hotspots=hotspot(7, beta=sci(0.5)) + hotspot(7) + hotspot(6)
            ),
            "budget beta": group(budget=budget(beta=sci(0.5))),
            "unavailable old rau": group(
                carrier=carrier(old_rau_carrier_available="0")
            ),
            "available flag": group(carrier=carrier(old_rau_carrier_available="2")),
            "rau change above one": group(carrier=carrier(rau_change=sci(1.5))),
            "nut change above one": group(carrier=carrier(nut_change=sci(1.5))),
            "trial rau gap above one": group(
                carrier=carrier(trial_rau_carrier_gap=sci(1.5))
            ),
            "old nut gap above one": group(
                carrier=carrier(old_nut_carrier_gap=sci(1.5))
            ),
            "worst div cell": group(carrier=carrier(worst_div_cell="152")),
            "rau cell": group(carrier=carrier(rau_cell="152")),
            "rau component": group(carrier=carrier(rau_component="3")),
            "trial rau component": group(
                carrier=carrier(trial_rau_carrier_component="3")
            ),
            "trial nut cell": group(carrier=carrier(trial_nut_carrier_cell="152")),
            "omega change cell": group(carrier=carrier(omega_change_cell="8")),
            "negative div gap": group(
                carrier=carrier(old_carrier_div_gap=sci(-0.0001))
            ),
        }
        for name, text in cases.items():
            with self.subTest(name=name):
                self.assertRaises(ValueError, audit, text)

    def test_hotspot_relations(self):
        cases = {
            "same cell position": group(
                hotspots=hotspot(7) + hotspot(7, x=sci(0.9)) + hotspot(6)
            ),
            "ranking change": group(
                carrier=carrier(omega_trial_cell="8"),
                hotspots=hotspot(7, trial_raw=sci(1.2), delta=sci(0.2))
                + hotspot(8)
                + hotspot(6),
                budget=budget(cell="8"),
            ),
            "ranking trial": group(
                hotspots=hotspot(7)
                + hotspot(7, old_raw=sci(0.5), trial_raw=sci(1.5))
                + hotspot(6)
            ),
            "negative omega": group(
                hotspots=hotspot(7, omega_old=sci(-1.0))
                + hotspot(7, omega_old=sci(-1.0))
                + hotspot(6)
            ),
            "negative k": group(
                hotspots=hotspot(7, k_trial=sci(-0.4))
                + hotspot(7, k_trial=sci(-0.4))
                + hotspot(6)
            ),
            "negative nut": group(
                hotspots=hotspot(7, nut_old=sci(-0.1))
                + hotspot(7, nut_old=sci(-0.1))
                + hotspot(6)
            ),
            "cell bound": group(
                carrier=carrier(omega_old_cell="152"),
                hotspots=hotspot(7) + hotspot(7) + hotspot(152),
            ),
        }
        for name, text in cases.items():
            with self.subTest(name=name):
                self.assertRaises(ValueError, audit, text)

    def test_budget_relations(self):
        cases = {
            "sum": group(budget=budget(sum=sci(2.0))),
            "oracle negative": group(budget=budget(oracle_gap_old=sci(-1e-12))),
            "oracle large": group(budget=budget(oracle_gap_trial=sci(1e-2))),
            "owner flag": group(budget=budget(owner_constraint="2")),
            "wrong cell": group(budget=budget(cell="6")),
            "closure": group(budget=budget(closure=sci(1e-2))),
        }
        for name, text in cases.items():
            with self.subTest(name=name):
                self.assertRaises(ValueError, audit, text)


class SequenceTests(unittest.TestCase):
    def test_sequence(self):
        accepted22 = group(22, 0, accepted=True)
        cases = {
            "trial before carrier": trial()
            + carrier()
            + hotspot(7) * 2
            + hotspot(6)
            + budget(),
            "two hotspots": carrier() + hotspot(7) * 2 + budget() + trial(),
            "four hotspots": carrier()
            + hotspot(7) * 3
            + hotspot(6)
            + budget()
            + trial(),
            "budget missing retry0": group(with_budget=False),
            "budget at retry1": group(23, 0) + group(23, 1, with_budget=True),
            "carrier outside window": group(21, 0) + sample(),
            "trial without carrier in window": trial(22, 0, accepted=True)
            + commit(22)
            + physical(22)
            + sample(),
            "accepted without commit": accepted22 + sample(),
            "commit merit mismatch": accepted22
            + commit(22, merit=sci(2.0))
            + physical(22)
            + sample(),
            "physical before commit": accepted22 + physical(22) + commit(22) + sample(),
            "records after halted": sample() + group(24, 0),
            "trial after accepted same iteration": group(23, 0, accepted=True)
            + group(23, 1),
            "retry skip": group(23, 0) + group(23, 2),
            "iteration regression": sample() + group(22, 0),
            "duplicate group": sample() + sample(),
            "terminal cited": sample() + "note Converged YES Iterations 22\n",
            "terminal count": group(22, 0, accepted=True)
            + commit(22)
            + physical(22)
            + group(23, 0, accepted=True)
            + commit(23)
            + physical(23)
            + "Converged YES Iterations 1\n",
            "terminal duplicate": sample()
            + "Converged NO Iterations 22\nConverged NO Iterations 22\n",
            "no iteration 23": group(22, 0, accepted=True) + commit(22) + physical(22),
        }
        for name, text in cases.items():
            with self.subTest(name=name):
                self.assertRaises(ValueError, audit, text)


class ParityTests(unittest.TestCase):
    def reference(self):
        return trial(1, 0, accepted=True) + commit(1) + physical(1) + trial()

    def test_parity_ok_and_mismatch(self):
        current = trial(1, 0, accepted=True) + commit(1) + physical(1) + sample()
        self.assertEqual(
            check_unmodified_v65_trace(current, self.reference()),
            {
                "GLOBAL_SAME_OPERATOR_TRIAL_V65": 2,
                "GLOBAL_SAME_OPERATOR_COMMITTED_V65": 1,
                "GLOBAL_NONLINEAR_COMMITTED_V13": 1,
            },
        )
        other = self.reference().replace("merit=1 converged", "merit=2 converged")
        self.assertRaises(ValueError, check_unmodified_v65_trace, current, other)

    def test_parity_fail_closed(self):
        current = trial(1, 0, accepted=True) + commit(1) + physical(1) + sample()
        cases = {
            "cited current": ("see " + current, self.reference()),
            "v66 in reference": (current, self.reference() + carrier()),
            "claim reference": (current, self.reference() + "qualified=1\n"),
            "truncated commit": (
                current,
                self.reference().replace(" qualified=0\n", "\n", 1),
            ),
            "terminal mismatch": (
                current + "Converged NO Iterations 1\n",
                self.reference(),
            ),
            "empty reference": (current, ""),
            "type": (current, None),
        }
        for name, (cur, ref) in cases.items():
            with self.subTest(name=name):
                self.assertRaises(
                    (ValueError, TypeError),
                    check_unmodified_v65_trace,
                    cur,
                    ref,
                )


class MainTests(unittest.TestCase):
    def run_main(self, argv):
        out, err = io.StringIO(), io.StringIO()
        with contextlib.redirect_stdout(out), contextlib.redirect_stderr(err):
            code = main(argv)
        return code, out.getvalue(), err.getvalue()

    def test_main_nominal_and_errors(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            log = root / "run.log"
            log.write_text(sample())
            out = root / "nested" / "audit.json"
            code, stdout, _ = self.run_main(["--log", str(log), "--out", str(out)])
            self.assertEqual(code, 0)
            self.assertEqual(
                stdout,
                "V66_CAUSAL_AUDIT_OK trials= 1 budgets= 1 physical_qualification=0\n",
            )
            self.assertEqual(
                json.loads(out.read_text())["schema"], "CFDX-BFS-V66-CAUSAL/1"
            )
            # Output aliasing the evidence is refused without writing.
            before = log.read_text()
            code, _, stderr = self.run_main(["--log", str(log), "--out", str(log)])
            self.assertEqual(code, 3)
            self.assertIn("V66_AUDIT_FAIL", stderr)
            self.assertEqual(log.read_text(), before)
            # Symlinked log and output are refused.
            link = root / "link.log"
            link.symlink_to(log)
            code, _, _ = self.run_main(["--log", str(link), "--out", str(out)])
            self.assertEqual(code, 3)
            out_link = root / "out-link.json"
            out_link.symlink_to(out)
            code, _, _ = self.run_main(["--log", str(log), "--out", str(out_link)])
            self.assertEqual(code, 3)
            # Missing log: clean error, no traceback.
            code, _, stderr = self.run_main(
                ["--log", str(root / "absent.log"), "--out", str(out)]
            )
            self.assertEqual(code, 3)
            self.assertNotIn("Traceback", stderr)
            # Non-UTF-8 log is refused.
            bad = root / "bad.log"
            bad.write_bytes(b"\xff\xfe")
            code, _, _ = self.run_main(["--log", str(bad), "--out", str(out)])
            self.assertEqual(code, 3)

    def test_main_fifo_does_not_block(self):
        with tempfile.TemporaryDirectory() as tmp:
            fifo = Path(tmp) / "run.fifo"
            os.mkfifo(fifo)

            def handler(signum, frame):
                raise TimeoutError("FIFO read blocked")

            previous = signal.signal(signal.SIGALRM, handler)
            signal.alarm(5)
            try:
                code, _, _ = self.run_main(
                    ["--log", str(fifo), "--out", str(Path(tmp) / "o.json")]
                )
            finally:
                signal.alarm(0)
                signal.signal(signal.SIGALRM, previous)
            self.assertEqual(code, 3)


if __name__ == "__main__":
    unittest.main()
