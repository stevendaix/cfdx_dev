import unittest

from scripts.audit_bfs_causal_v66 import audit, check_unmodified_v65_trace


class BfsCausalV66Tests(unittest.TestCase):
    def sample(self):
        # Producer form: carrier, three hotspots, budget, then the V65
        # trial, all scientific<<setprecision(12) (see validation tests).
        def sci(v):
            return f"{v:.12e}"

        car = (
            "BFS_CARRIER_COHERENCE_V66 iteration=23 retry=0 beta="
            + sci(1)
            + " old_carrier_gap="
            + sci(0.002)
            + " trial_carrier_gap="
            + sci(0.003)
            + " old_carrier_div_gap="
            + sci(0.0001)
            + " trial_carrier_div_gap="
            + sci(0.0002)
            + " worst_face=5 worst_div_cell=7"
            + " old_rau_carrier_gap="
            + sci(0.01)
            + " trial_rau_carrier_gap="
            + sci(0.3)
            + " old_rau_carrier_available=1 trial_rau_carrier_cell=3"
            + " trial_rau_carrier_component=1"
            + " old_nut_carrier_gap="
            + sci(0.02)
            + " trial_nut_carrier_gap="
            + sci(0.04)
            + " trial_nut_carrier_cell=8"
            + " rau_change="
            + sci(0.2)
            + " rau_cell=3 rau_component=1"
            + " nut_change="
            + sci(0.4)
            + " nut_cell=8"
            + " omega_change_cell=7 omega_trial_cell=7 omega_old_cell=6"
            + " physical_qualified=0 committed=0\n"
        )

        def hot(c):
            return (
                f"BFS_OMEGA_HOTSPOT_V66 iteration=23 retry=0 beta={sci(1)}"
                f" cell={c} x={sci(0.2)} y={sci(0.3)} z={sci(0)}"
                f" old_raw={sci(1)} trial_raw={sci(2)} delta={sci(1)}"
                f" omega_old={sci(1)} omega_trial={sci(2)}"
                f" k_old={sci(0.3)} k_trial={sci(0.4)}"
                f" nut_old={sci(0.1)} nut_trial={sci(0.2)}"
                " physical_qualified=0 committed=0\n"
            )

        bud = (
            "BFS_OMEGA_BUDGET_V66 iteration=23 retry=0 beta="
            + sci(1)
            + " cell=7 convection="
            + sci(1)
            + " diffusion="
            + sci(1)
            + " production="
            + sci(-2)
            + " destruction="
            + sci(1)
            + " cross="
            + sci(0)
            + " sum="
            + sci(1)
            + " residual_delta="
            + sci(1)
            + " closure="
            + sci(0)
            + " old_row="
            + sci(1)
            + " trial_row="
            + sci(2)
            + " old_wall_flux="
            + sci(0)
            + " trial_wall_flux="
            + sci(0)
            + " owner_constraint=0 oracle_gap_old="
            + sci(0)
            + " oracle_gap_trial="
            + sci(0)
            + " physical_qualified=0 committed=0\n"
        )
        v65 = (
            "GLOBAL_SAME_OPERATOR_TRIAL_V65 iteration=23 retry=0 beta="
            + sci(1)
            + " baseline=0 old_merit="
            + sci(2)
            + " trial_merit="
            + sci(1)
            + " ratio="
            + sci(0.5)
            + " largest_growth="
            + sci(20)
            + " worst_block=5"
            + " joint_ok=0 monotone_ok=1 accepted=0"
            + " old_rc_gap="
            + sci(1e-12)
            + " trial_rc_gap="
            + sci(2e-12)
            + " old_div_gap="
            + sci(1e-12)
            + " trial_div_gap="
            + sci(2e-12)
            + " old_authoritative_phi_gap="
            + sci(0.002)
            + " trial_authoritative_phi_gap="
            + sci(0.003)
            + " same_state_operator=1 qualified=0 committed=0\n"
        )
        return car + hot(7) + hot(7) + hot(6) + bud + v65

    def test_valid(self):
        r = audit(self.sample())
        self.assertEqual(r["trial_count"], 1)
        self.assertEqual(r["budget_count"], 1)
        self.assertFalse(r["physical_qualification"])

    def test_negative_roundoff_closure(self):
        result = audit(
            self.sample().replace(
                "closure=0.000000000000e+00", "closure=-1.000000000000e-14"
            )
        )
        self.assertEqual(result["budget_count"], 1)

    def test_significant_negative_closure_rejected(self):
        self.assertRaises(
            ValueError,
            audit,
            self.sample().replace(
                "closure=0.000000000000e+00", "closure=-1.000000000000e-02"
            ),
        )

    def test_missing(self):
        t = self.sample()
        self.assertRaises(
            ValueError, audit, t.replace("BFS_OMEGA_BUDGET_V66", "BAD_OMEGA_BUDGET_V66")
        )

    def test_inconsistent_flux(self):
        self.assertRaises(
            ValueError,
            audit,
            self.sample().replace(
                "trial_carrier_gap=3.000000000000e-03",
                "trial_carrier_gap=4.000000000000e-03",
            ),
        )

    def test_fake_omega(self):
        self.assertRaises(
            ValueError,
            audit,
            self.sample().replace(
                "delta=1.000000000000e+00", "delta=3.000000000000e+00", 1
            ),
        )

    def test_wrong_residual(self):
        self.assertRaises(
            ValueError,
            audit,
            self.sample().replace(
                "residual_delta=1.000000000000e+00", "residual_delta=2.000000000000e+00"
            ),
        )

    def test_forged_pass(self):
        self.assertRaises(
            ValueError,
            audit,
            self.sample().replace("qualified=0 committed=0", "qualified=1 committed=1"),
        )

    def test_missing_cell(self):
        self.assertRaises(
            ValueError, audit, self.sample().replace(" cell=7", " cell=153", 1)
        )

    def test_duplicate(self):
        self.assertRaises(ValueError, audit, self.sample() + self.sample())

    def test_nonfinite(self):
        self.assertRaises(
            ValueError,
            audit,
            self.sample().replace("rau_change=2.000000000000e-01", "rau_change=nan"),
        )

    def test_reference_parity(self):
        # Producer-form V65 history; the current log adds only the V66
        # rows before the same rejected iteration-23 trial.
        trial_line = self.sample().splitlines(keepends=True)[-1]
        prefix = (
            trial_line.replace("iteration=23", "iteration=1")
            .replace("baseline=0", "baseline=1")
            .replace(
                "largest_growth=2.000000000000e+01", "largest_growth=1.000000000000e+00"
            )
            .replace("joint_ok=0", "joint_ok=1")
            .replace("accepted=0", "accepted=1")
            + "GLOBAL_SAME_OPERATOR_COMMITTED_V65 iteration=1"
            " merit=1.000000000000e+00 ratio=5.000000000000e-01"
            " baseline=1 physical_converged=0 qualified=0\n"
            + "GLOBAL_NONLINEAR_COMMITTED_V13 iteration=1 U=0.5"
            " p_continuity=0.25 k=0.125 omega=0.0625 nut_closure=0"
            " merit=1 converged=0 qualified=0\n"
        )
        reference = prefix + trial_line
        current = prefix + self.sample()
        self.assertTrue(check_unmodified_v65_trace(current, reference))
        forged = reference.replace(
            "trial_merit=1.000000000000e+00", "trial_merit=2.000000000000e+00"
        )
        self.assertRaises(ValueError, check_unmodified_v65_trace, current, forged)

    def test_missing_iteration23(self):
        self.assertRaises(
            ValueError, audit, self.sample().replace("iteration=23", "iteration=22")
        )


if __name__ == "__main__":
    unittest.main()
