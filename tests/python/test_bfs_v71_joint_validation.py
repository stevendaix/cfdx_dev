"""Fail-closed validation for the V71 BFS joint momentum/SST auditor.

Producer contract (``steady_incompressible_solver.h`` +
``bfs_joint_momentum_sst_v71.h``): V71 requires V69 with V70
disabled; at iteration 23, retry 8, after the two V69 cycle rows and
before that retry's V65 trial row, it tries gamma in {0, 1/32, 1/8}
by pressure_fraction in {1/2, 1/4}. Each combination emits a rejected
row, or a success row followed by the face-3 budget rows for cells 0
then 12 (a face-inspection failure after a success row emits the
rejected row after zero or one face row). Exactly one transaction
row then proves the live state unchanged. The baseline is the V69
log: identical historical evidence and no V71 row. Anything else --
duplicated/extra/reordered fields, coerced numbers, inadmissible
gamma/fraction, incoherent mass/gate/eligibility/face-budget values,
junk historical lines identical in both logs, a qualification claim,
symlinked or aliased evidence -- must fail closed.
"""

import contextlib
import io
import json
import os
import tempfile
import unittest
from pathlib import Path

from scripts.audit_bfs_v71_joint import audit, main
from tests.python.test_bfs_v70_conservative_validation import (
    TERMINAL,
    TRANSACTION,
    nominal_logs,
    sci,
    trial_line,
)

# (gamma, pressure_fraction, merit_ratio, worst_growth, mass_after_sst,
#  omega_after) -- the documented BFS152 replay values.
COMBOS = (
    (0.0, 0.5, 1.086784, 12.8694, 3.87401e-4, 3.15529e-2),
    (0.0, 0.25, 0.952308, 5.90678, 6.10722e-4, 1.46679e-2),
    (1.0 / 32.0, 0.5, 1.082802, 4.56199, 3.95882e-4, 1.13604e-2),
    (1.0 / 32.0, 0.25, 0.928348, 0.928348, 6.24857e-4, 7.07376e-4),
    (1.0 / 8.0, 0.5, 1.070647, 8.96282, 4.21982e-4, 2.26949e-2),
    (1.0 / 8.0, 0.25, 0.866005, 11.1907, 6.67313e-4, 2.79319e-2),
)


def picard_line(gamma, fraction, merit, growth, mass_sst, omega_after):
    joint = growth <= 1.20
    monotone = merit <= 0.995
    guards = joint and monotone
    mass_closed = mass_sst <= 1e-10
    return (
        f"BFS_JOINT_PICARD_V71 iteration=23 retry=8 gamma={sci(gamma)} "
        f"pressure_fraction={sci(fraction)} "
        f"delta_u_linf={sci(0.0 if gamma == 0.0 else 0.01)} "
        f"mass_before={sci(8e-4)} mass_after_predictor={sci(9e-4)} "
        f"mass_after_frozen_pressure={sci(4e-4)} "
        f"mass_after_sst={sci(mass_sst)} omega_before={sci(0.005)} "
        f"omega_after={sci(omega_after)} merit_ratio={sci(merit)} "
        f"worst_growth={sci(growth)} worst_block=5 "
        f"rAU_change_linf={sci(10.0)} nut_change_linf={sci(0.001)} "
        f"joint_ok={int(joint):d} monotone_ok={int(monotone):d} "
        f"physical_mass_closed={int(mass_closed):d} "
        f"original_guards_ok={int(guards):d} "
        f"physically_eligible={int(mass_closed and guards):d} "
        "private_trial=1 committed=0 qualified=0"
    )


_FACE_BEFORE = {
    0: (1291.714, 0.00914235, 0.001),
    12: (516.474, 0.00621995, 0.004720596),
}
_FACE_AFTER = {
    0: (1296.439, 0.00902796, 0.0005),
    12: (524.387, 0.00623654, 0.000635473),
}


def face_line(cell, gamma, fraction):
    rau_b, nut_b, omega_b = _FACE_BEFORE[cell]
    rau_a, nut_a, omega_a = _FACE_AFTER[cell]
    return (
        f"BFS_JOINT_FACE3_V71 iteration=23 cell={cell:d} gamma={sci(gamma)} "
        f"pressure_fraction={sci(fraction)} phi3_before={sci(4.64782e-4)} "
        f"phi3_after={sci(3.428729e-4)} rAUx_before={sci(rau_b)} "
        f"rAUx_after={sci(rau_a)} nut_before={sci(nut_b)} "
        f"nut_after={sci(nut_a)} omega_raw_before={sci(omega_b)} "
        f"omega_raw_after={sci(omega_a)} "
        f"convection_delta={sci(omega_a - omega_b)} diffusion_delta={sci(0.0)} "
        f"production_delta={sci(0.0)} destruction_delta={sci(0.0)} "
        f"cross_delta={sci(0.0)} private_trial=1 committed=0 qualified=0"
    )


def rejected_line(gamma, fraction):
    return (
        f"BFS_JOINT_PICARD_V71 iteration=23 retry=8 gamma={sci(gamma)} "
        f"pressure_fraction={sci(fraction)} rejected=1 "
        "reason=V71 private SST transport failed convergence or bounds "
        "private_trial=1 committed=0 qualified=0"
    )


def combo_rows(combo):
    gamma, fraction = combo[0], combo[1]
    return [
        picard_line(*combo),
        face_line(0, gamma, fraction),
        face_line(12, gamma, fraction),
    ]


def v71_rows():
    rows = [row for combo in COMBOS for row in combo_rows(combo)]
    return rows + [TRANSACTION]


def nominal_v71(rows=None):
    """Producer-form campaign; baseline is the V69 log (no V71 rows)."""
    if rows is None:
        rows = v71_rows()
    experimental, baseline = nominal_logs(rows)
    return baseline, experimental


def mutate(text, old, new, count=1):
    assert old in text, old
    return text.replace(old, new, count)


class NominalTests(unittest.TestCase):
    def test_nominal_output(self):
        baseline, candidate = nominal_v71()
        result = audit(baseline, candidate)
        self.assertEqual(result["status"], "diagnostic_only_no_convergence_certificate")
        self.assertEqual(
            result["historical_identity"],
            {
                "GLOBAL_SAME_OPERATOR_TRIAL_V65": 149,
                "GLOBAL_SAME_OPERATOR_COMMITTED_V65": 22,
                "BFS_SST_RC_PICARD_V69": 6,
                "INCOMPRESSIBLE_ITER": 22,
            },
        )
        self.assertEqual(result["joint_trial_attempts"], 6)
        self.assertEqual(result["successful_joint_trial_evaluations"], 6)
        self.assertEqual(result["face_cell_budget_rows"], 12)
        self.assertLess(result["maximum_signed_omega_budget_closure"], 1e-12)
        self.assertEqual(result["best_merit_trial"]["gamma"], sci(0.125))
        self.assertEqual(result["best_merit_trial"]["pressure_fraction"], sci(0.25))
        self.assertEqual(result["best_guarded_trial"]["gamma"], sci(1.0 / 32.0))
        self.assertEqual(result["candidates_passing_v65_guards"], 1)
        self.assertEqual(result["candidates_conservative_and_guarded"], 0)
        self.assertEqual(result["accepted_new_production_states"], 0)
        self.assertFalse(result["physical_convergence_qualified"])

    def test_rejected_and_truncated_face_combinations(self):
        rows = [rejected_line(*COMBOS[0][:2])]
        rows += combo_rows(COMBOS[1])
        rows += [
            picard_line(*COMBOS[2]),
            face_line(0, *COMBOS[2][:2]),
            rejected_line(*COMBOS[2][:2]),
        ]
        for combo in COMBOS[3:]:
            rows += combo_rows(combo)
        baseline, candidate = nominal_v71(rows + [TRANSACTION])
        result = audit(baseline, candidate)
        self.assertEqual(result["joint_trial_attempts"], 7)
        self.assertEqual(result["successful_joint_trial_evaluations"], 5)
        self.assertEqual(result["face_cell_budget_rows"], 9)

    def test_all_combinations_rejected(self):
        rows = [rejected_line(*combo[:2]) for combo in COMBOS] + [TRANSACTION]
        baseline, candidate = nominal_v71(rows)
        result = audit(baseline, candidate)
        self.assertEqual(result["joint_trial_attempts"], 6)
        self.assertEqual(result["successful_joint_trial_evaluations"], 0)
        self.assertEqual(result["face_cell_budget_rows"], 0)
        self.assertIsNone(result["best_merit_trial"])
        self.assertIsNone(result["best_guarded_trial"])

    def test_eligible_candidate_still_not_qualified(self):
        combos = list(COMBOS)
        gamma, fraction, merit, growth, _mass, omega = combos[3]
        combos[3] = (gamma, fraction, merit, growth, 5e-11, omega)
        rows = [row for combo in combos for row in combo_rows(combo)]
        baseline, candidate = nominal_v71(rows + [TRANSACTION])
        result = audit(baseline, candidate)
        self.assertEqual(result["candidates_conservative_and_guarded"], 1)
        self.assertEqual(result["accepted_new_production_states"], 0)
        self.assertFalse(result["physical_convergence_qualified"])

    def test_crlf_and_other_lines_tolerated(self):
        baseline, candidate = nominal_v71()
        text = "solver banner\n" + candidate.replace("\n", "\r\n")
        self.assertEqual(audit(baseline, text)["joint_trial_attempts"], 6)

    def test_non_text_rejected(self):
        baseline, candidate = nominal_v71()
        with self.assertRaises(TypeError):
            audit(None, candidate)
        with self.assertRaises(TypeError):
            audit(baseline, 123)


class ForgeryTests(unittest.TestCase):
    def assert_forged(self, candidate, baseline=None):
        if baseline is None:
            baseline, _ = nominal_v71()
        with self.assertRaises(ValueError):
            audit(baseline, candidate)

    def test_picard_forgeries(self):
        baseline, candidate = nominal_v71()
        first = picard_line(*COMBOS[0])
        guarded = picard_line(*COMBOS[3])
        cases = {
            "duplicate committed last-wins": mutate(
                candidate,
                first,
                first.replace("committed=0", "committed=1 committed=0"),
            ),
            "extra field": mutate(candidate, first, first + " extra=1"),
            "junk token": mutate(candidate, first, first + " junk"),
            "fields reordered": mutate(
                candidate,
                first,
                first.replace("iteration=23 retry=8", "retry=8 iteration=23"),
            ),
            "missing producer field": mutate(
                candidate, first, first.replace(f" delta_u_linf={sci(0.0)}", "")
            ),
            "gamma inadmissible": mutate(
                candidate,
                first,
                first.replace(f"gamma={sci(0.0)}", f"gamma={sci(0.9)}"),
            ),
            "fraction inadmissible": mutate(
                candidate,
                first,
                first.replace(
                    f"pressure_fraction={sci(0.5)}", f"pressure_fraction={sci(0.9)}"
                ),
            ),
            "gamma coerced": mutate(
                candidate, first, first.replace(f"gamma={sci(0.0)}", "gamma=0")
            ),
            "iteration coerced": mutate(
                candidate, first, first.replace("iteration=23", "iteration=023")
            ),
            "flag coerced": mutate(
                candidate,
                guarded,
                guarded.replace("original_guards_ok=1", "original_guards_ok=01"),
            ),
            "float underscore": mutate(
                candidate,
                first,
                first.replace(
                    f"merit_ratio={sci(COMBOS[0][2])}", "merit_ratio=1.0_86784"
                ),
            ),
            "float plus": mutate(
                candidate,
                first,
                first.replace(
                    f"merit_ratio={sci(COMBOS[0][2])}", "merit_ratio=+1.086784"
                ),
            ),
            "float nan": mutate(
                candidate,
                first,
                first.replace(f"merit_ratio={sci(COMBOS[0][2])}", "merit_ratio=NaN"),
            ),
            "float underflow": mutate(
                candidate,
                first,
                first.replace(
                    f"mass_after_sst={sci(COMBOS[0][4])}",
                    "mass_after_sst=1.000000000000e-999",
                ),
            ),
            "negative mass": mutate(
                candidate,
                first,
                first.replace(
                    f"mass_after_sst={sci(COMBOS[0][4])}",
                    f"mass_after_sst={sci(-COMBOS[0][4])}",
                ),
            ),
            "negative merit": mutate(
                candidate,
                first,
                first.replace(
                    f"merit_ratio={sci(COMBOS[0][2])}",
                    f"merit_ratio={sci(-COMBOS[0][2])}",
                ),
            ),
            "eligible without mass closure": mutate(
                candidate,
                guarded,
                guarded.replace("physically_eligible=0", "physically_eligible=1"),
            ),
            "mass closed flag incoherent": mutate(
                candidate,
                first,
                first.replace("physical_mass_closed=0", "physical_mass_closed=1"),
            ),
            "guards despite growth": mutate(
                candidate,
                first,
                first.replace("original_guards_ok=0", "original_guards_ok=1"),
            ),
            "joint flag incoherent": mutate(
                candidate, guarded, guarded.replace("joint_ok=1", "joint_ok=0")
            ),
            "monotone flag incoherent": mutate(
                candidate, guarded, guarded.replace("monotone_ok=1", "monotone_ok=0")
            ),
            "frozen pressure not reduced": mutate(
                candidate,
                first,
                first.replace(
                    f"mass_after_frozen_pressure={sci(4e-4)}",
                    f"mass_after_frozen_pressure={sci(9e-4)}",
                ),
            ),
            "gamma zero moved momentum": mutate(
                candidate,
                first,
                first.replace(f"delta_u_linf={sci(0.0)}", f"delta_u_linf={sci(0.01)}"),
            ),
            "worst block out of range": mutate(
                candidate, first, first.replace("worst_block=5", "worst_block=6")
            ),
            "mass before mismatch": mutate(
                candidate,
                guarded,
                guarded.replace(f"mass_before={sci(8e-4)}", f"mass_before={sci(7e-4)}"),
            ),
            "omega before mismatch": mutate(
                candidate,
                guarded,
                guarded.replace(
                    f"omega_before={sci(0.005)}", f"omega_before={sci(0.006)}"
                ),
            ),
            "quoted marker": mutate(candidate, first, '"' + first + '"'),
            "leading spaces": mutate(candidate, first, "  " + first),
        }
        for name, forged in cases.items():
            with self.subTest(name=name):
                self.assert_forged(forged, baseline)

    def test_face_and_window_forgeries(self):
        baseline, candidate = nominal_v71()
        face0 = face_line(0, *COMBOS[0][:2])
        face12 = face_line(12, *COMBOS[0][:2])
        rows = v71_rows()
        cases = {
            "face missing private_trial": mutate(
                candidate, face0, face0.replace(" private_trial=1", "")
            ),
            "face pair swapped": mutate(
                candidate, face0 + "\n" + face12, face12 + "\n" + face0
            ),
            "face duplicated cell": mutate(
                candidate, face12, face12.replace("cell=12", "cell=0")
            ),
            "face cell out of range": mutate(
                candidate, face12, face12.replace("cell=12", "cell=13")
            ),
            "face gamma mismatch": mutate(
                candidate,
                face12,
                face12.replace(f"gamma={sci(0.0)}", f"gamma={sci(0.125)}"),
            ),
            "face budget broken": mutate(
                candidate,
                face0,
                face0.replace(
                    f"convection_delta={sci(-0.0005)}",
                    f"convection_delta={sci(0.0005)}",
                ),
            ),
            "face rAU zero": mutate(
                candidate,
                face0,
                face0.replace(
                    f"rAUx_before={sci(1291.714)}", f"rAUx_before={sci(0.0)}"
                ),
            ),
            "face nut negative": mutate(
                candidate,
                face0,
                face0.replace(
                    f"nut_before={sci(0.00914235)}", f"nut_before={sci(-0.00914235)}"
                ),
            ),
            "face phi before mismatch": mutate(
                candidate,
                face_line(0, *COMBOS[1][:2]),
                face_line(0, *COMBOS[1][:2]).replace(
                    f"phi3_before={sci(4.64782e-4)}", f"phi3_before={sci(5e-4)}"
                ),
            ),
            "face phi after pair mismatch": mutate(
                candidate,
                face12,
                face12.replace(
                    f"phi3_after={sci(3.428729e-4)}", f"phi3_after={sci(3.5e-4)}"
                ),
            ),
            "face change above linf": mutate(
                candidate,
                face0,
                face0.replace(
                    f"rAUx_after={sci(1296.439)}", f"rAUx_after={sci(2000.0)}"
                ),
            ),
            "face omega above linf": mutate(
                candidate,
                face12,
                face12.replace(
                    f"omega_raw_before={sci(0.004720596)}",
                    f"omega_raw_before={sci(0.006)}",
                ),
            ),
            "missing combination": nominal_v71(rows[:15] + [TRANSACTION])[1],
            "duplicated combination": nominal_v71(rows[:3] + rows[:3] + rows[6:])[1],
            "extra combination": nominal_v71(
                rows[:-1] + combo_rows(COMBOS[0]) + [TRANSACTION]
            )[1],
            "rejected after complete pair": nominal_v71(
                rows[:3] + [rejected_line(*COMBOS[0][:2])] + rows[3:]
            )[1],
            "rejected zero is not a rejection": nominal_v71(
                [rejected_line(*COMBOS[0][:2]).replace("rejected=1", "rejected=0")]
                + rows[3:]
            )[1],
            "transaction missing": nominal_v71(rows[:-1])[1],
            "transaction duplicated": nominal_v71(rows + [TRANSACTION])[1],
            "transaction claiming commit": mutate(
                candidate,
                TRANSACTION,
                TRANSACTION.replace("committed=0", "committed=1"),
            ),
            "v70 row inside comparison": nominal_v71(
                rows[:-1]
                + [
                    (
                        "BFS_SST_RC_CONSERVATIVE_V70 iteration=23 retry=8 closed=0 "
                        "reason=x private_trial=1 committed=0 qualified=0"
                    ),
                    TRANSACTION,
                ]
            )[1],
            "v72 row inside comparison": nominal_v71(
                rows[:-1]
                + [
                    "BFS_JOINT_SUMMARY_V72 iteration=23 committed=0 qualified=0",
                    TRANSACTION,
                ]
            )[1],
            "v71 after trial": mutate(
                candidate,
                "\n".join(rows) + "\n" + trial_line(23, 8, 2.0**-8, False),
                trial_line(23, 8, 2.0**-8, False) + "\n" + "\n".join(rows),
            ),
        }
        for name, forged in cases.items():
            with self.subTest(name=name):
                self.assert_forged(forged, baseline)

    def test_campaign_forgeries(self):
        baseline, candidate = nominal_v71()
        cases = {
            "baseline carries v71": (candidate, candidate),
            "baseline carries transaction": (candidate, baseline + TRANSACTION + "\n"),
            "no v71 executed": (baseline, baseline),
            "v69 altered vs baseline": (
                mutate(
                    candidate,
                    f"omega_phys_after={sci(0.1)}",
                    f"omega_phys_after={sci(0.2)}",
                ),
                baseline,
            ),
            "committed junk identical in both": (
                mutate(
                    candidate,
                    TERMINAL,
                    "GLOBAL_SAME_OPERATOR_COMMITTED_V65 iteration=23\n" + TERMINAL,
                ),
                mutate(
                    baseline,
                    TERMINAL,
                    "GLOBAL_SAME_OPERATOR_COMMITTED_V65 iteration=23\n" + TERMINAL,
                ),
            ),
            "incompressible junk identical in both": (
                mutate(
                    candidate,
                    TERMINAL,
                    "INCOMPRESSIBLE_ITER iter=3 junk=1\n" + TERMINAL,
                ),
                mutate(
                    baseline, TERMINAL, "INCOMPRESSIBLE_ITER iter=3 junk=1\n" + TERMINAL
                ),
            ),
            "terminal missing": (candidate.replace(TERMINAL + "\n", ""), baseline),
            "terminal not last": (candidate + "solver banner\n", baseline),
            "qualification claim": (
                candidate.replace(TERMINAL, "qualified=1\n" + TERMINAL),
                baseline,
            ),
            "claim in baseline": (
                candidate,
                baseline.replace(TERMINAL, "qualified: yes\n" + TERMINAL),
            ),
        }
        for name, (cand, base) in cases.items():
            with self.subTest(name=name):
                self.assert_forged(cand, base)


class CliTests(unittest.TestCase):
    def test_main_roundtrip_and_failures(self):
        baseline, candidate = nominal_v71()
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            base, log, out = root / "v69.log", root / "v71.log", root / "audit.json"
            base.write_text(baseline)
            log.write_text(candidate)
            with contextlib.redirect_stdout(io.StringIO()):
                self.assertEqual(
                    main(
                        [
                            "--baseline",
                            str(base),
                            "--log",
                            str(log),
                            "--output",
                            str(out),
                        ]
                    ),
                    0,
                )
            self.assertEqual(json.loads(out.read_text())["joint_trial_attempts"], 6)
            with contextlib.redirect_stderr(io.StringIO()):
                self.assertEqual(
                    main(
                        [
                            "--baseline",
                            str(base),
                            "--log",
                            str(log),
                            "--output",
                            str(log),
                        ]
                    ),
                    3,
                )
            self.assertEqual(log.read_text(), candidate)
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
            hard = root / "hard.json"
            os.link(base, hard)
            with contextlib.redirect_stderr(io.StringIO()):
                self.assertEqual(
                    main(
                        [
                            "--baseline",
                            str(base),
                            "--log",
                            str(log),
                            "--output",
                            str(hard),
                        ]
                    ),
                    3,
                )
            self.assertEqual(base.read_text(), baseline)
            bad = root / "bad.log"
            bad.write_bytes(candidate.encode() + b"\xff\xfe\n")
            with contextlib.redirect_stderr(io.StringIO()):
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
            missing_out = root / "missing.json"
            with contextlib.redirect_stderr(io.StringIO()):
                self.assertEqual(
                    main(
                        [
                            "--baseline",
                            str(base),
                            "--log",
                            str(root / "absent.log"),
                            "--output",
                            str(missing_out),
                        ]
                    ),
                    3,
                )
            self.assertFalse(missing_out.exists())


if __name__ == "__main__":
    unittest.main()
