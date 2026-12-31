"""Fail-closed validation for the V72 BFS fixed-point auditor.

Producer contract (``steady_incompressible_solver.h`` +
``bfs_joint_fixed_point_v72.h``): V72 requires V71/V69/V68/V65 with
V70/V73/V74/V75 disabled; at iteration 23, retry 8, after the two V69
cycle rows and before that retry's V65 trial row, it runs at most
eight private cycles. Each cycle tries, in order, the five
``(gamma, pressure_fraction)`` choices ``(1/32,1/4)``, ``(1/32,1/2)``,
``(0,1/2)``, ``(0,1/4)``, ``(1/32,1)`` from the same private state and
emits one attempt row per choice (``scientific<<setprecision(12)``,
fixed field order; an unevaluated attempt carries zero metrics and the
exception text as ``rejected_reason``). A cycle selects the first
admissible attempt (V65 guards and strictly decreasing reassembled
mass) with minimal mass, or stalls and ends the loop. Attempt rows are
followed by one certificate row per accepted cycle, one summary row,
and the transaction row proving the live state unchanged. The baseline
is the V69 log: identical historical evidence and no V72 row. Anything
else -- duplicated/extra/reordered fields, coerced numbers,
inadmissible choices, incoherent counters/mass chain/status, junk
historical lines identical in both logs, a qualification claim,
symlinked or aliased evidence -- must fail closed.
"""

import contextlib
import io
import json
import os
import tempfile
import unittest
from pathlib import Path

from scripts.audit_bfs_v72_fixed_point import audit, main
from tests.python.test_bfs_v70_conservative_validation import (
    TRANSACTION,
    nominal_logs,
    sci,
)

CHOICES = (
    (1.0 / 32.0, 0.25),
    (1.0 / 32.0, 0.5),
    (0.0, 0.5),
    (0.0, 0.25),
    (1.0 / 32.0, 1.0),
)
STALLED = "stalled_no_trial_satisfies_both_original_guards_and_physical_mass"
BUDGET = "cycle_budget_exhausted_without_full_certificate"
CLOSED = "physical_blocks_closed_but_native_linear_certificates_missing"


def attempt_line(
    cycle,
    choice,
    mass_before,
    mass_after,
    merit=0.93,
    growth=0.93,
    evaluated=1,
    guards=1,
    improved=1,
    selected=0,
    reason="none",
    omega=7.0e-4,
):
    gamma, fraction = CHOICES[choice]
    if not evaluated:
        mass_after = merit = growth = omega = 0.0
    return (
        f"BFS_JOINT_FIXED_POINT_V72 iteration=23 retry=8 cycle={cycle:d} "
        f"gamma={sci(gamma)} pressure_fraction={sci(fraction)} "
        f"mass_before={sci(mass_before)} mass_after={sci(mass_after)} "
        f"omega_after={sci(omega)} merit_ratio={sci(merit)} "
        f"worst_growth={sci(growth)} "
        f"rAU_change={sci(4.0 if evaluated else 0.0)} "
        f"nut_change={sci(0.001 if evaluated else 0.0)} "
        f"phi_change={sci(0.0001 if evaluated else 0.0)} "
        f"evaluated={evaluated:d} v65_guards={guards:d} "
        f"mass_improved={improved:d} selected={selected:d} "
        f"rejected_reason={reason} "
        "private_trial=1 committed=0 qualified=0"
    )


def cert_line(cycle, mass, mass_closed=0, six_closed=0, rc=3.0e-14):
    return (
        f"BFS_JOINT_CERTIFICATE_V72 iteration=23 cycle={cycle:d} "
        f"mass={sci(mass)} boundary_net={sci(-0.25 * mass)} "
        f"face_identity={sci(1.0e-13)} continuity_face_gap={sci(2.0e-14)} "
        f"rc_fixed_point={sci(rc)} momentum_scaled={sci(0.1)} "
        f"k_scaled={sci(0.1)} omega_scaled={sci(0.01)} replay=1 "
        f"mass_closed={mass_closed:d} six_blocks_closed={six_closed:d} "
        "linear_momentum_reissued=0 linear_sst_reissued=0 "
        "commit_authorized=0 private_trial=1 committed=0 qualified=0"
    )


def summary_line(
    attempted, accepted, initial, final, status, mass_closed=0, all_closed=0
):
    return (
        f"BFS_JOINT_SUMMARY_V72 iteration=23 "
        f"attempted_cycles={attempted:d} "
        f"accepted_private_cycles={accepted:d} "
        f"initial_mass={sci(initial)} final_mass={sci(final)} "
        f"mass_closed={mass_closed:d} "
        f"all_physical_blocks_closed={all_closed:d} status={status} "
        "commit_authorized=0 committed=0 qualified=0"
    )


def cycle_rows(cycle, before, selected_mass):
    """One cycle selecting choice 0, or stalling when mass is None."""
    rows = [
        attempt_line(
            cycle,
            0,
            before,
            selected_mass if selected_mass is not None else before * 1.1,
            merit=0.93 if selected_mass is not None else 1.1,
            growth=0.93 if selected_mass is not None else 2.0,
            guards=int(selected_mass is not None),
            improved=int(selected_mass is not None),
            selected=int(selected_mass is not None),
            reason="none" if selected_mass is not None else "V65_original_guards",
        ),
        attempt_line(
            cycle,
            1,
            before,
            before * 0.625,
            merit=1.08,
            growth=4.5,
            guards=0,
            reason="V65_original_guards",
        ),
        attempt_line(
            cycle,
            2,
            before,
            before * 1.0625,
            merit=0.95,
            growth=1.0,
            improved=0,
            reason="physical_mass_not_decreasing",
        ),
        attempt_line(
            cycle,
            3,
            before,
            before * 0.875,
            merit=0.96,
            growth=1.1,
        ),
        attempt_line(
            cycle,
            4,
            before,
            0.0,
            evaluated=0,
            guards=0,
            improved=0,
            reason="V71 private SST transport failed bounds",
        ),
    ]
    if selected_mass is None:
        # Choice 3 must not be admissible in a stalled cycle.
        rows[3] = attempt_line(
            cycle,
            3,
            before,
            before * 0.875,
            merit=1.2,
            growth=3.0,
            guards=0,
            reason="V65_original_guards",
        )
    return rows


def v72_rows():
    """Two cycles: one accepted, then a stall (the nominal fixture)."""
    rows = cycle_rows(1, 8.0e-4, 6.0e-4)
    rows += cycle_rows(2, 6.0e-4, None)
    rows.append(cert_line(1, 6.0e-4))
    rows.append(summary_line(2, 1, 8.0e-4, 6.0e-4, STALLED))
    rows.append(TRANSACTION)
    return rows


def nominal_v72(rows=None):
    """Producer-form campaign; baseline is the V69 log (no V72 rows)."""
    if rows is None:
        rows = v72_rows()
    experimental, baseline = nominal_logs(rows)
    return baseline, experimental


def mutate(text, old, new, count=1):
    assert old in text, old
    return text.replace(old, new, count)


class NominalTests(unittest.TestCase):
    def test_nominal_output(self):
        baseline, candidate = nominal_v72()
        result = audit(baseline, candidate)
        self.assertEqual(
            result,
            {
                "status": "diagnostic_only_no_commit_certificate",
                "historical_identity": {
                    "GLOBAL_SAME_OPERATOR_TRIAL_V65": 149,
                    "GLOBAL_SAME_OPERATOR_COMMITTED_V65": 22,
                    "BFS_SST_RC_PICARD_V69": 6,
                    "INCOMPRESSIBLE_ITER": 22,
                },
                "attempts": 10,
                "evaluated": 8,
                "accepted_private_cycles": 1,
                "final_physical_mass": 6.0e-4,
                "mass_closed": False,
                "full_production_convergence_qualified": False,
            },
        )

    def test_budget_exhausted_eight_cycles(self):
        rows = []
        before = 8.0e-4
        for cycle in range(1, 9):
            after = before * 0.75
            rows += cycle_rows(cycle, before, after)
            before = after
        before = 8.0e-4
        for cycle in range(1, 9):
            before *= 0.75
            rows.append(cert_line(cycle, before))
        rows.append(summary_line(8, 8, 8.0e-4, before, BUDGET))
        rows.append(TRANSACTION)
        baseline, candidate = nominal_v72(rows)
        result = audit(baseline, candidate)
        self.assertEqual(result["attempts"], 40)
        self.assertEqual(result["accepted_private_cycles"], 8)
        self.assertEqual(result["final_physical_mass"], float(sci(before)))

    def test_closed_and_zero_accepted_terminations(self):
        rows = cycle_rows(1, 8.0e-4, 5.0e-11)
        rows.append(cert_line(1, 5.0e-11, mass_closed=1, six_closed=1))
        rows.append(
            summary_line(1, 1, 8.0e-4, 5.0e-11, CLOSED, mass_closed=1, all_closed=1)
        )
        rows.append(TRANSACTION)
        baseline, candidate = nominal_v72(rows)
        result = audit(baseline, candidate)
        self.assertTrue(result["mass_closed"])
        self.assertEqual(result["final_physical_mass"], 5.0e-11)

        rows = cycle_rows(1, 8.0e-4, None)
        rows.append(summary_line(1, 0, 8.0e-4, 8.0e-4, STALLED))
        rows.append(TRANSACTION)
        baseline, candidate = nominal_v72(rows)
        result = audit(baseline, candidate)
        self.assertEqual(result["accepted_private_cycles"], 0)
        self.assertEqual(result["final_physical_mass"], 8.0e-4)

    def test_unclosed_rc_certificate_is_producer_form(self):
        # The producer only folds rc_fixed_point into mass_closed; a
        # certificate above 1e-10 with mass_closed=0 is legitimate.
        rows = v72_rows()
        rows[-3] = cert_line(1, 6.0e-4, rc=1.0e-9)
        baseline, candidate = nominal_v72(rows)
        self.assertEqual(audit(baseline, candidate)["attempts"], 10)

    def test_crlf_and_other_lines_tolerated(self):
        baseline, candidate = nominal_v72()
        text = "solver banner\n" + candidate.replace("\n", "\r\n")
        self.assertEqual(audit(baseline, text)["attempts"], 10)


class ForgeryTests(unittest.TestCase):
    def reject(self, candidate, baseline=None):
        if baseline is None:
            baseline, _ = nominal_v72()
        with self.assertRaises((ValueError, TypeError)):
            audit(baseline, candidate)

    def test_non_text_rejected(self):
        baseline, candidate = nominal_v72()
        for bad in (None, b"log", 23, ["line"]):
            with self.subTest(bad=type(bad).__name__):
                with self.assertRaises((ValueError, TypeError)):
                    audit(bad, candidate)
                with self.assertRaises((ValueError, TypeError)):
                    audit(baseline, bad)
        self.reject(candidate + "\x00\n")
        self.reject(candidate + "x" * 70000 + "\n")

    def test_attempt_forgeries(self):
        _, candidate = nominal_v72()
        selected = "mass_after=" + sci(6.0e-4)
        cases = {
            "extra field": mutate(
                candidate,
                "selected=1 rejected_reason",
                "selected=1 extra=1 rejected_reason",
            ),
            "missing field": mutate(candidate, f" phi_change={sci(0.0001)}", "", 1),
            "reordered fields": mutate(
                candidate,
                f"omega_after={sci(7.0e-4)} merit_ratio={sci(0.93)}",
                f"merit_ratio={sci(0.93)} omega_after={sci(7.0e-4)}",
            ),
            "garbage token": mutate(
                candidate,
                "selected=1 rejected_reason",
                "selected=1 garbage rejected_reason",
            ),
            "glued prefix": candidate + "XBFS_JOINT_FIXED_POINT_V72 "
            "iteration=23 committed=0 qualified=0\n",
            "duplicate key": mutate(
                candidate,
                "selected=1 rejected_reason",
                "selected=1 selected=0 rejected_reason",
            ),
            "plain decimal mass": mutate(candidate, selected, "mass_after=0.0006"),
            "plus-signed mass": mutate(
                candidate, selected, "mass_after=+" + sci(6.0e-4)
            ),
            "underscore mass": mutate(candidate, selected, "mass_after=6_0e-04"),
            "underflow omega": mutate(
                candidate,
                "omega_after=" + sci(7.0e-4),
                "omega_after=5.000000000000e-999",
            ),
            "negative zero omega": mutate(
                candidate,
                "omega_after=" + sci(7.0e-4),
                "omega_after=-0.000000000000e+00",
            ),
            "nan merit": mutate(
                candidate, "merit_ratio=" + sci(0.93), "merit_ratio=nan"
            ),
            "plain gamma": mutate(
                candidate, "gamma=" + sci(1.0 / 32.0), "gamma=0.03125"
            ),
            "wrong choice order": mutate(
                candidate,
                "pressure_fraction=" + sci(0.25),
                "pressure_fraction=" + sci(0.5),
            ),
            "fraction above one": mutate(
                candidate,
                "pressure_fraction=" + sci(1.0),
                "pressure_fraction=" + sci(2.0),
            ),
            "iteration drift": mutate(
                candidate,
                "BFS_JOINT_FIXED_POINT_V72 iteration=23",
                "BFS_JOINT_FIXED_POINT_V72 iteration=24",
            ),
            "retry drift": mutate(candidate, "retry=8 cycle=1", "retry=7 cycle=1"),
            "cycle drift": mutate(candidate, "retry=8 cycle=2", "retry=8 cycle=3"),
            "guards contradict merit": mutate(
                candidate, "merit_ratio=" + sci(0.93), "merit_ratio=" + sci(1.08)
            ),
            "guards contradict growth": mutate(
                candidate, "worst_growth=" + sci(0.93), "worst_growth=" + sci(1.5)
            ),
            "improved but mass grows": mutate(
                candidate, selected, "mass_after=" + sci(9.0e-4)
            ),
            "selected not minimal": mutate(
                candidate, "mass_after=" + sci(7.0e-4), "mass_after=" + sci(5.5e-4)
            ),
            "reason contradicts guards": mutate(
                candidate, "rejected_reason=V65_original_guards", "rejected_reason=none"
            ),
            "reason contradicts improvement": mutate(
                candidate,
                "rejected_reason=physical_mass_not_decreasing",
                "rejected_reason=V65_original_guards",
            ),
            "evaluated free-text reason": mutate(
                candidate,
                "selected=1 rejected_reason=none",
                "selected=1 rejected_reason=looks fine",
            ),
            "unevaluated nonzero metric": mutate(
                candidate, "omega_after=" + sci(0.0), "omega_after=" + sci(0.001)
            ),
            "unevaluated none reason": mutate(
                candidate,
                "rejected_reason=V71 private SST transport failed bounds",
                "rejected_reason=none",
            ),
            "committed attempt": mutate(
                candidate, "private_trial=1 committed=0", "private_trial=1 committed=1"
            ),
            "qualified attempt": mutate(
                candidate, "committed=0 qualified=0", "committed=0 qualified=1"
            ),
            "mass chain broken": mutate(
                candidate, "mass_before=" + sci(6.0e-4), "mass_before=" + sci(6.5e-4)
            ),
            "shared mass_before broken": mutate(
                candidate, "mass_before=" + sci(8.0e-4), "mass_before=" + sci(8.5e-4)
            ),
        }
        for name, forged in cases.items():
            with self.subTest(case=name):
                self.reject(forged)

    def test_certificate_and_summary_forgeries(self):
        _, candidate = nominal_v72()
        cases = {
            "cert extra field": mutate(
                candidate, "replay=1 mass_closed", "replay=1 extra=1 mass_closed"
            ),
            "cert cycle drift": mutate(
                candidate,
                "BFS_JOINT_CERTIFICATE_V72 iteration=23 cycle=1",
                "BFS_JOINT_CERTIFICATE_V72 iteration=23 cycle=2",
            ),
            "cert mass token drift": mutate(
                candidate, "mass=" + sci(6.0e-4), "mass=" + sci(6.000000001e-4)
            ),
            "cert boundary beyond cells": mutate(
                candidate, "boundary_net=" + sci(-1.5e-4), "boundary_net=" + sci(1.0)
            ),
            "cert face identity open": mutate(
                candidate,
                "face_identity=" + sci(1.0e-13),
                "face_identity=" + sci(1.0e-9),
            ),
            "cert false mass closure": mutate(
                candidate, "replay=1 mass_closed=0", "replay=1 mass_closed=1"
            ),
            "cert six closed summary open": mutate(
                candidate, "six_blocks_closed=0", "six_blocks_closed=1"
            ),
            "cert linear reissued": mutate(
                candidate, "linear_momentum_reissued=0", "linear_momentum_reissued=1"
            ),
            "cert commit authorized": mutate(
                candidate,
                "commit_authorized=0 private_trial",
                "commit_authorized=1 private_trial",
            ),
            "attempted cycles inflated": mutate(
                candidate, "attempted_cycles=2", "attempted_cycles=3"
            ),
            "attempted cycles coerced": mutate(
                candidate, "attempted_cycles=2", "attempted_cycles=+2"
            ),
            "attempted cycles padded": mutate(
                candidate, "attempted_cycles=2", "attempted_cycles=02"
            ),
            "accepted cycles inflated": mutate(
                candidate, "accepted_private_cycles=1", "accepted_private_cycles=2"
            ),
            "initial mass drift": mutate(
                candidate, "initial_mass=" + sci(8.0e-4), "initial_mass=" + sci(9.0e-4)
            ),
            "final mass token drift": mutate(
                candidate,
                "final_mass=" + sci(6.0e-4),
                "final_mass=" + sci(6.000000001e-4),
            ),
            "status budget but stalled": mutate(
                candidate, "status=" + STALLED, "status=" + BUDGET
            ),
            "status garbage": mutate(
                candidate, "status=" + STALLED, "status=converged"
            ),
            "summary all blocks closed": mutate(
                candidate,
                "all_physical_blocks_closed=0",
                "all_physical_blocks_closed=1",
            ),
            "summary false mass closure": mutate(
                candidate,
                "final_mass=" + sci(6.0e-4) + " mass_closed=0",
                "final_mass=" + sci(6.0e-4) + " mass_closed=1",
            ),
            "summary committed": mutate(
                candidate,
                "status=" + STALLED + " commit_authorized=0 committed=0",
                "status=" + STALLED + " commit_authorized=0 committed=1",
            ),
            "summary duplicated": mutate(
                candidate,
                "BFS_JOINT_SUMMARY_V72",
                "BFS_JOINT_SUMMARY_V72 iteration=23 attempted_cycles=2 "
                "accepted_private_cycles=1 initial_mass="
                + sci(8.0e-4)
                + " final_mass="
                + sci(6.0e-4)
                + " mass_closed=0 all_physical_blocks_closed=0 status="
                + STALLED
                + " commit_authorized=0 committed=0 qualified=0\n"
                "BFS_JOINT_SUMMARY_V72",
            ),
        }
        for name, forged in cases.items():
            with self.subTest(case=name):
                self.reject(forged)

    def test_window_and_campaign_forgeries(self):
        baseline, candidate = nominal_v72()
        rows = v72_rows()
        variants = {
            "cert before attempts": rows[-3:] + rows[:-3],
            "summary before cert": rows[:-3] + [rows[-2], rows[-3], rows[-1]],
            "transaction missing": rows[:-1],
            "transaction duplicated": rows + [TRANSACTION],
            "attempt duplicated": rows[:1] + rows,
            "attempt missing": rows[1:],
            "cert missing": rows[:-3] + rows[-2:],
            "summary missing": rows[:-2] + rows[-1:],
            "v71 row inside": rows[:5]
            + [("BFS_JOINT_PICARD_V71 iteration=23 retry=8 committed=0 qualified=0")]
            + rows[5:],
            "v73 row inside": rows[:5]
            + [("BFS_POST_SST_DIRECTION_V73 iteration=23 committed=0 qualified=0")]
            + rows[5:],
            "v70 row inside": rows[:5]
            + [("BFS_SST_RC_CONSERVATIVE_V70 iteration=23 committed=0 qualified=0")]
            + rows[5:],
        }
        for name, forged_rows in variants.items():
            with self.subTest(case=name):
                _, forged = nominal_v72(forged_rows)
                self.reject(forged, baseline)
        with self.subTest(case="v72 rows in baseline"):
            self.reject(candidate, candidate)
        with self.subTest(case="junk history identical in both"):
            junk = "GLOBAL_SAME_OPERATOR_TRIAL_V65 iteration=23 committed=0\n"
            self.reject(junk + candidate, junk + baseline)
        with self.subTest(case="qualification claim"):
            self.reject(candidate + "qualified=1\n", baseline)
        with self.subTest(case="terminal missing"):
            lines = candidate.splitlines(keepends=True)
            self.reject("".join(lines[:-1]), baseline)
        with self.subTest(case="history trial removed from both"):
            trial = next(
                line
                for line in baseline.splitlines()
                if "GLOBAL_SAME_OPERATOR_TRIAL_V65" in line
            )
            self.reject(
                candidate.replace(trial + "\n", "", 1),
                baseline.replace(trial + "\n", "", 1),
            )
        with self.subTest(case="history differs"):
            self.reject(
                mutate(
                    candidate,
                    "INCOMPRESSIBLE_ITER iter=1 ",
                    "INCOMPRESSIBLE_ITER iter=2 ",
                ),
                baseline,
            )


class MainTests(unittest.TestCase):
    def test_main_roundtrip_and_failures(self):
        baseline, candidate = nominal_v72()
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            base = root / "baseline.log"
            log = root / "candidate.log"
            out = root / "result.json"
            base.write_text(baseline, encoding="utf-8")
            log.write_text(candidate, encoding="utf-8")
            with contextlib.redirect_stdout(io.StringIO()) as stdout:
                code = main(
                    [
                        "--baseline",
                        str(base),
                        "--log",
                        str(log),
                        "--output",
                        str(out),
                    ]
                )
            self.assertEqual(code, 0)
            printed = json.loads(stdout.getvalue())
            written = json.loads(out.read_text(encoding="utf-8"))
            self.assertEqual(printed, written)
            self.assertEqual(written["attempts"], 10)
            self.assertEqual(
                list(root.glob("*.partial")),
                [],
            )
            # Output must not overwrite the evidence, by path or alias.
            for target in (log, base):
                with contextlib.redirect_stderr(io.StringIO()):
                    self.assertEqual(
                        main(
                            [
                                "--baseline",
                                str(base),
                                "--log",
                                str(log),
                                "--output",
                                str(target),
                            ]
                        ),
                        3,
                    )
            hardlink = root / "alias.json"
            os.link(log, hardlink)
            with contextlib.redirect_stderr(io.StringIO()):
                self.assertEqual(
                    main(
                        [
                            "--baseline",
                            str(base),
                            "--log",
                            str(log),
                            "--output",
                            str(hardlink),
                        ]
                    ),
                    3,
                )
            self.assertEqual(log.read_text(encoding="utf-8"), candidate)
            # Symlinked evidence and output are refused.
            link = root / "link.log"
            link.symlink_to(log)
            with contextlib.redirect_stderr(io.StringIO()):
                self.assertEqual(
                    main(
                        [
                            "--baseline",
                            str(base),
                            "--log",
                            str(link),
                            "--output",
                            str(out),
                        ]
                    ),
                    3,
                )
            out_link = root / "out-link.json"
            out_link.symlink_to(out)
            with contextlib.redirect_stderr(io.StringIO()):
                self.assertEqual(
                    main(
                        [
                            "--baseline",
                            str(base),
                            "--log",
                            str(log),
                            "--output",
                            str(out_link),
                        ]
                    ),
                    3,
                )
            # Non-UTF-8 and missing logs fail cleanly, no traceback.
            bad = root / "bad.log"
            bad.write_bytes(b"\xff\xfe\x00binary")
            with contextlib.redirect_stderr(io.StringIO()) as stderr:
                self.assertEqual(
                    main(
                        [
                            "--baseline",
                            str(base),
                            "--log",
                            str(bad),
                            "--output",
                            str(out),
                        ]
                    ),
                    3,
                )
            self.assertIn("V72_AUDIT_FAIL", stderr.getvalue())
            with contextlib.redirect_stderr(io.StringIO()):
                self.assertEqual(
                    main(
                        [
                            "--baseline",
                            str(base),
                            "--log",
                            str(root / "missing.log"),
                            "--output",
                            str(out),
                        ]
                    ),
                    3,
                )
            # Abbreviated, duplicated or missing options are refused.
            for argv in (
                ["--bas", str(base), "--log", str(log), "--output", str(out)],
                [
                    "--baseline",
                    str(base),
                    "--log",
                    str(log),
                    "--log",
                    str(log),
                    "--output",
                    str(out),
                ],
                ["--baseline", str(base), "--log", str(log)],
            ):
                with self.subTest(argv=argv[0]):
                    with (
                        contextlib.redirect_stderr(io.StringIO()),
                        self.assertRaises(SystemExit) as caught,
                    ):
                        main(argv)
                    self.assertNotEqual(caught.exception.code, 0)


if __name__ == "__main__":
    unittest.main()
