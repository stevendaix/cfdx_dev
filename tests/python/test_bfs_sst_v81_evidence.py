import tempfile
import unittest
from pathlib import Path

from scripts.plot_bfs_sst_v81 import get_number, parse_line, read_native

# Fixtures follow the exact producer records (sst_solver.h diagnostic at
# iterations 1 and 40, steady_incompressible_solver.h begin/end pair).
END = (
    "BFS_PHASE_V10 iteration=1 phase=SST_TRANSPORT_END committed=0 converged=0 "
    "iterations=40 k_residual=1 omega_residual=2 "
    "k_floor_events=0 omega_floor_events=0\n"
)
START = "BFS_PHASE_V10 iteration=1 phase=SST_TRANSPORT_BEGIN budget=40 target=1e-08\n"


def diag(iteration):
    return (
        f"SST_TRANSPORT_DIAGNOSTIC iteration={iteration} "
        "picard_damping=1.000000000e+00 linear_relaxation=7.000000000e-01 "
        "dk_inf=1.000000000e-02 domega_inf=1.000000000e+03 "
        "dk_relative_global=1.000000000e-01 domega_relative_global=2.000000000e-01 "
        "k_reference_scale=1.090000000e-03 omega_reference_scale=3.700000000e+06 "
        "k_raw=1.000000000e+00 omega_raw=2.000000000e+00 relative_criterion=1 "
        "k_returned_nonlinear_raw=1.000000000e+00 "
        "omega_returned_nonlinear_raw=2.000000000e+00 "
        "k_returned_row_scaled=2.000000000e-02 omega_returned_row_scaled=1.000000000e+02 "
        "k_local_relative=3.000000000e-02 omega_local_relative=5.000000000e-03 "
        "compensated_gate=0 k_local_compensated=3.000000000e-02 "
        "omega_local_compensated=5.000000000e-03 "
        "k_local_roundoff_gap=0.000000000e+00 omega_local_roundoff_gap=0.000000000e+00 "
        "k_local_worst_cell=5939 omega_local_worst_cell=6028 k_inner_converged=1 "
        "k_linear_status=converged omega_linear_status=converged "
        "k_linear_relative_before_relaxation=1.000000000e-12 "
        "k_linear_relative_after_relaxation=1.000000000e-01 "
        "omega_linear_relative_before_relaxation=2.000000000e-12 "
        "omega_linear_relative_after_relaxation=2.000000000e-01 "
        "finite_events=0 floor_k=0 floor_omega=0\n"
    )


DIAG = diag(1) + diag(40)


class TestV81(unittest.TestCase):
    def check(self, text, should_pass):
        with tempfile.TemporaryDirectory() as d:
            p = Path(d) / "native.log"
            p.write_text(text)
            if should_pass:
                x = read_native(p)
                self.assertEqual(x["end"]["committed"], "0")
            else:
                with self.assertRaises(ValueError):
                    read_native(p)

    def test_reference(self):
        self.check(START + DIAG + END, True)

    def test_no_end(self):
        self.check(START + DIAG, False)

    def test_false_commit(self):
        self.check(START + DIAG + END.replace("committed=0", "committed=1"), False)

    def test_missing_physical(self):
        self.check(START + END, False)

    def test_loosened_target(self):
        self.check(START.replace("1e-08", "1e-05") + DIAG + END, False)

    def test_nonfinite(self):
        self.check(
            START
            + DIAG.replace(
                "omega_returned_row_scaled=1.000000000e+02",
                "omega_returned_row_scaled=nan",
                1,
            )
            + END,
            False,
        )

    def test_duplicate_metric(self):
        self.check(
            START + DIAG.replace("dk_inf=", "dk_inf=0.4 dk_inf=", 1) + END, False
        )

    def test_budget_falsification(self):
        budget = (
            "SST_CELL_BUDGET iteration=40 field=omega cell=1 "
            "convection=0.000000000000e+00 diffusion=-2.000000000000e+00 "
            "production=-3.000000000000e+00 destruction=2.000000000000e+00 "
            "physical_production=-3.000000000000e+00 "
            "physical_destruction=2.000000000000e+00 "
            "physical_cross=0.000000000000e+00 "
            "source_identity_error=0.000000000000e+00 "
            "local_relative=5.000000000000e-01 sum=-3.000000000000e+00 "
            "residual=4.000000000000e+00 decomposition_error=0.000000000000e+00 "
            "div_phi=0.000000000000e+00 wall_faces=1 "
            "wall_orth_flux=0.000000000000e+00 wall_owner_flux=0.000000000000e+00 "
            "wall_molecular_flux=0.000000000000e+00 qualified=0\n"
        )
        self.check(START + DIAG + budget + END, False)

    def test_invalid_iter(self):
        self.check(START + diag(1) + diag(41) + END, False)

    def test_negative(self):
        self.check(
            START
            + DIAG.replace("dk_inf=1.000000000e-02", "dk_inf=-1.000000000e-02", 1)
            + END,
            False,
        )

    def test_duplicate_field(self):
        with self.assertRaises(ValueError):
            parse_line("A k=2 k=3")

    def test_missing_number(self):
        with self.assertRaises(ValueError):
            get_number({}, "omega")


if __name__ == "__main__":
    unittest.main()
