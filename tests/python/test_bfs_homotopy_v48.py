import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts"))
from analyze_bfs_homotopy_v48 import inspect

TRIAL_FLAGS = (
    "search_kind=geometric carrier_linear_candidate_certified=1 "
    "damped_linear_solution_certified=0 flux_rederived=1 "
    "sst_transport_pending=1 physical_qualified=0 committed=0"
)
BASE = (
    f"COUPLED_COMPOSITE_TRIAL_V47 iteration=1 retry=0 beta=1 {TRIAL_FLAGS}\n"
    "GLOBAL_NONLINEAR_COMMITTED_V13 iteration=1 U=0.5 p_continuity=0.1 k=0.01 omega=0.02 nut_closure=0 merit=0.5 converged=0 qualified=0\n"
    "CFDX nonlinear iteration 2 rejected; retry=1 alpha_u=0.5 alpha_p=0.5 reason=coupled linear failure\n"
    f"COUPLED_COMPOSITE_TRIAL_V47 iteration=2 retry=1 beta=0.5 {TRIAL_FLAGS}\n"
    "COUPLED_RAU_HOMOTOPY_V48 iteration=2 retry=1 beta=0.5 previous_identity_l1=0 previous_identity_linf=0 effective_rAU_rederived=1 exact_physical_residual_oracle=0 committed=0 qualified=0\n"
    "COUPLED_NATIVE_FLUX_GAP_V48 iteration=2 retry=1 beta=0.5 relative_l1=0.03 absolute_linf=0.001 worst_face=7 native_operator_qualified=0 committed=0\n"
    "GLOBAL_NONLINEAR_COMMITTED_V13 iteration=2 U=0.4 p_continuity=0.11 k=0.01 omega=0.02 nut_closure=0 merit=0.4 converged=0 qualified=0\n"
    "CFDX production solver error: V14 independently rejected later state\n"
)


class TestV48Forensics(unittest.TestCase):
    def test_valid(self):
        o = inspect(BASE, 2)
        self.assertEqual(o["status"], "ABORTED_UNQUALIFIED")
        self.assertEqual(o["native_gap_samples"], 1)
        self.assertFalse(o["physical_qualification"])

    def test_reject_missing_gap(self):
        with self.assertRaises(ValueError):
            inspect(
                "\n".join(
                    s
                    for s in BASE.splitlines()
                    if not s.startswith("COUPLED_NATIVE_FLUX_GAP_V48")
                )
            )

    def test_reject_identity_drift(self):
        with self.assertRaises(ValueError):
            inspect(
                BASE.replace(
                    "previous_identity_l1=0 previous_identity_linf=0",
                    "previous_identity_l1=0.01 previous_identity_linf=0",
                    1,
                )
            )

    def test_reject_false_certification(self):
        with self.assertRaises(ValueError):
            inspect(BASE.replace("converged=0 qualified=0", "converged=1 qualified=1"))

    def test_reject_wrong_merit(self):
        with self.assertRaises(ValueError):
            inspect(BASE.replace("merit=0.4", "merit=0.3"))

    def test_baseline_noncontraction_accepted(self):
        # Merit monotonicity is V14's contract: a baseline reset on
        # operator change may commit a non-contracting merit, and the
        # merit may exceed printed components (unprinted U_global).
        o = inspect(BASE.replace("merit=0.4", "merit=0.7"))
        self.assertEqual(o["last"]["merit"], 0.7)

    def test_reject_bad_attempt(self):
        with self.assertRaises(ValueError):
            inspect(
                BASE.replace(
                    "COUPLED_RAU_HOMOTOPY_V48 iteration=2 retry=1",
                    "COUPLED_RAU_HOMOTOPY_V48 iteration=2 retry=0",
                )
            )

    def test_reject_missing_commit(self):
        with self.assertRaises(ValueError):
            inspect(
                BASE.replace(
                    "GLOBAL_NONLINEAR_COMMITTED_V13 iteration=2",
                    "GLOBAL_NONLINEAR_COMMITTED_V13 iteration=1",
                )
            )

    def test_reject_truncated_requirement(self):
        with self.assertRaises(ValueError):
            inspect(BASE, 3)


if __name__ == "__main__":
    unittest.main()
