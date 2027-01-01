"""Mutation tests: do not let a V45 damped trial masquerade as physical convergence."""

from __future__ import annotations

import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts"))
from compare_bfs_cycle_escape_v45 import compare

FP = (
    "COUPLED_MATRIX_FINGERPRINT_V40 A=0123456789abcdef b=fedcba9876543210 "
    "x0=0011223344556677 rows=608 nnz=7080 fnv64_not_sha256=1 "
    "physical_converged=0\n"
)


def commit(i, merit):
    return (
        f"GLOBAL_NONLINEAR_COMMITTED_V13 iteration={i} U={merit} "
        f"p_continuity=0.00001 k=1e-12 omega=1e-13 nut_closure=0 "
        f"merit={merit} converged=0 qualified=0\n"
    )


def sample(n):
    if n <= 12:
        count, candidate, four, previous = n - 4, int(n == 12), "0.0005", "0.01"
    else:
        count, candidate, four, previous = 0, 0, "0.01", "0.02"
    return (
        f"OUTER_FIELD_PERIOD_V43 iteration={n} Ux_four={four} Uy_four=0.0001 "
        f"Uz_four=0 p_gauge_four=0.0001 phi_four=0.0001 k_four=0.0001 "
        f"omega_four=0.0001 nut_four=0.0001 max_four={four} "
        f"max_previous={previous} worst_channel=0 worst_index=3 "
        f"same_phase_count={count} period_four_candidate={candidate} "
        f"physical_qualified=0\n"
    )


TRIGGER = (
    "COUPLED_PERIOD4_FULL_V44 iteration=13 retry=0 k_omega_averaged=1 "
    "nut_recomputed=1 strain_recomputed=1 pressure_gauge_preserved=1 "
    "committed=0 physical_qualified=0\n"
    "COUPLED_PERIOD4_PREDICTOR_V43 iteration=13 retry=0 mean_phases=4 "
    "predicted_accepted=0 true_residual_must_be_reassembled=1 "
    "final_flux_rederived_by_coupled=1\n"
)
EVENT = (
    "COUPLED_PHASE_ESCAPE_V45 iteration=13 retry=0 triggered=1 "
    "remaining=2 beta=0.5 linear_candidate_certified=1 "
    "updated_linear_solution_certified=0 physical_qualified=0\n"
)
EVENT2 = (
    "COUPLED_PHASE_ESCAPE_V45 iteration=14 retry=0 triggered=0 remaining=1 "
    "beta=0.5 linear_candidate_certified=1 updated_linear_solution_certified=0 "
    "physical_qualified=0\n"
)


def log(changed=False):
    text = FP
    for i in range(1, 17):
        if changed and i == 13:
            text += TRIGGER + EVENT
        if changed and i == 14:
            text += EVENT2
        if i >= 5:
            text += sample(i)
        merit = round(0.20 - 0.01 * i + (0.002 if changed and i >= 13 else 0.0), 3)
        text += commit(i, merit)
    return text + "Converged NO Iterations 16\n"


BASE = log()
TRIAL = log(True)


class TestV45Evidence(unittest.TestCase):
    def test_good(self):
        out = compare(BASE, TRIAL, requested_beta=0.5, steps=2)
        self.assertEqual(out["first_trigger"], 13)
        self.assertFalse(out["physical_converged"])
        self.assertEqual(out["post_trigger_min_merit"], 0.042)

    def test_pre_history_mutation(self):
        with self.assertRaisesRegex(ValueError, "BEFORE"):
            compare(
                BASE,
                TRIAL.replace(
                    "iteration=2 U=0.18 p_continuity=0.00001",
                    "iteration=2 U=0.18 p_continuity=0.00002",
                ),
                requested_beta=0.5,
                steps=2,
            )

    def test_stale_initial_matrix(self):
        with self.assertRaisesRegex(ValueError, "fingerprint"):
            compare(
                BASE,
                TRIAL.replace("A=0123456789abcdef", "A=dd"),
                requested_beta=0.5,
                steps=2,
            )

    def test_false_certificate(self):
        with self.assertRaises(ValueError):
            compare(
                BASE,
                TRIAL.replace(
                    "updated_linear_solution_certified=0",
                    "updated_linear_solution_certified=1",
                ),
                requested_beta=0.5,
                steps=2,
            )

    def test_no_complete_final(self):
        with self.assertRaises(ValueError):
            compare(
                BASE,
                TRIAL.replace("Converged NO Iterations 16", ""),
                requested_beta=0.5,
                steps=2,
            )

    def test_window_leak(self):
        with self.assertRaisesRegex(ValueError, "window"):
            compare(
                BASE,
                TRIAL.replace("iteration=14 retry=0", "iteration=15 retry=0"),
                requested_beta=0.5,
                steps=2,
            )

    def test_no_committed_orbit(self):
        with self.assertRaises(ValueError):
            compare(
                BASE,
                TRIAL.replace("period_four_candidate=1", "period_four_candidate=0"),
                requested_beta=0.5,
                steps=2,
            )

    def test_unattested_trigger(self):
        with self.assertRaises(ValueError):
            compare(
                BASE,
                TRIAL.replace("COUPLED_PERIOD4_FULL_V44", "COUPLED_PERIOD4_FAKE"),
                requested_beta=0.5,
                steps=2,
            )


if __name__ == "__main__":
    unittest.main()
