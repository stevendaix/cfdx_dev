import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts"))
from compare_bfs_period4_v44 import compare

FP = (
    "COUPLED_MATRIX_FINGERPRINT_V40 A=0123456789abcdef b=fedcba9876543210 "
    "x0=0011223344556677 rows=608 nnz=7000 fnv64_not_sha256=1 "
    "physical_converged=0\n"
)


def commit(n, merit):
    return (
        f"GLOBAL_NONLINEAR_COMMITTED_V13 iteration={n} U={merit} "
        f"p_continuity=0.001 k=1e-11 omega=1e-13 nut_closure=0 "
        f"merit={merit} converged=0 qualified=0\n"
    )


def trace(n):
    if n <= 12:
        count, phase, four, previous = n - 4, int(n == 12), "0.0005", "0.01"
    else:
        count, phase, four, previous = 0, 0, "0.01", "0.02"
    return (
        f"OUTER_FIELD_PERIOD_V43 iteration={n} Ux_four={four} Uy_four=0.0001 "
        f"Uz_four=0 p_gauge_four=0.0001 phi_four=0.0001 k_four=0.0001 "
        f"omega_four=0.0001 nut_four=0.0001 max_four={four} "
        f"max_previous={previous} worst_channel=0 worst_index=3 "
        f"same_phase_count={count} period_four_candidate={phase} "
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


def log(changed=False, with_trigger=True, corrupt=None):
    text = FP
    for i in range(1, 17):
        if with_trigger and changed and i == 13:
            text += TRIGGER
        if i >= 5:
            text += trace(i)
        merit = round(0.20 - 0.01 * i + (0.002 if changed and i >= 13 else 0.0), 3)
        text += commit(i, merit)
    text += "Converged NO Iterations 16\n"
    return text if corrupt is None else text.replace(*corrupt)


class TestV44Comparison(unittest.TestCase):
    def test_matched_preintervention_and_true_return(self):
        data = compare(log(), log(True), True)
        self.assertEqual(data["first_full_sst_predictor"], 13)
        self.assertEqual(data["common_committed_states"], 16)
        self.assertFalse(data["physical_converged"])
        self.assertTrue(data["merit_ratio_at_first_trial"] > 1)

    def test_fail_closed_wrong_matrix(self):
        with self.assertRaisesRegex(ValueError, "fingerprint"):
            compare(log(), log(True).replace("A=0123456789abcdef", "A=xxx"), True)

    def test_fail_closed_without_trigger(self):
        with self.assertRaisesRegex(ValueError, "never triggered"):
            compare(log(), log(), True)

    def test_fail_closed_fabricated_convergence(self):
        with self.assertRaisesRegex(ValueError, "certification"):
            compare(log(), log(True).replace("qualified=0", "qualified=1"), True)

    def test_fail_closed_noncommitted_predictor(self):
        with self.assertRaisesRegex(ValueError, "precedes|preceding"):
            compare(
                log(),
                log(True).replace("period_four_candidate=1", "period_four_candidate=0"),
                True,
            )

    def test_fail_closed_drift_before_trigger(self):
        with self.assertRaisesRegex(ValueError, "BEFORE"):
            compare(
                log(),
                log(True)
                .replace("iteration=4 U=0.16", "iteration=4 U=0.5")
                .replace("merit=0.16", "merit=0.5"),
                True,
            )


if __name__ == "__main__":
    unittest.main()
