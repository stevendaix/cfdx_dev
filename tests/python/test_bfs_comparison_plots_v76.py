"""Fail-closed tests for V76 plots and the V75 budget import.

No synthetic data is ever sent to the reference plotter or reported as
measured CFDX curves. These deliberately fabricated rows test the parser only.
"""

import importlib.util
import json
import sys
import tempfile
import unittest
from pathlib import Path
from unittest import mock

SCRIPT = Path(__file__).resolve().parents[2] / "scripts" / "bfs_comparison_plots_v76.py"
spec = importlib.util.spec_from_file_location("bfsplot", SCRIPT)
module = importlib.util.module_from_spec(spec)
spec.loader.exec_module(module)


def row(**kwargs):
    values = {
        "iteration": 23,
        "retry": 8,
        "cycle": 2,
        "cell": 0,
        "equation": "k",
        "trace_selected": 0,
        "committed": 0,
        "convection_delta": 0.01,
        "diffusion_delta": -0.04,
        "production_delta": 0.03,
        "destruction_delta": -0.02,
        "cross_delta": 0.01,
        "terms_delta_sum": -0.01,
        "raw_delta": -0.01,
        "closure_error": 0.0,
    }
    values.update(kwargs)
    return "BFS_SST_BUDGET_V75 " + " ".join(f"{k}={v}" for k, v in values.items())


class PlotAndBudgetContract(unittest.TestCase):
    def parse(self, text):
        with tempfile.TemporaryDirectory() as d:
            filename = Path(d) / "synthetic.log"
            filename.write_text(text)
            return module.parse_budgets(filename)

    def test_valid_signed_budget(self):
        records = self.parse(row())
        self.assertEqual(len(records), 1)
        self.assertAlmostEqual(records[0][6], -0.01)

    def test_invalid_sum(self):
        with self.assertRaisesRegex(ValueError, "nonconservative"):
            self.parse(row(raw_delta=0.02))

    def test_false_commit(self):
        with self.assertRaisesRegex(ValueError, "fabricated commit"):
            self.parse(row(committed=1))

    def test_duplicate(self):
        with self.assertRaisesRegex(ValueError, "duplicate"):
            self.parse(row() + "\n" + row())

    def test_nonfinite(self):
        with self.assertRaisesRegex(ValueError, "nonfinite"):
            self.parse(row(production_delta="nan"))

    def test_fake_sum_certificate(self):
        with self.assertRaisesRegex(ValueError, "certificate inconsistent"):
            self.parse(row(terms_delta_sum=123.0))

    def test_fake_closure_certificate(self):
        with self.assertRaisesRegex(ValueError, "certificate inconsistent"):
            self.parse(row(closure_error=0.1))

    def test_incoherent_raw_states(self):
        with self.assertRaisesRegex(ValueError, "residual delta inconsistent"):
            self.parse(row(raw_before=1.0, raw_after=2.0))

    def test_no_budget(self):
        with self.assertRaisesRegex(ValueError, "no V75"):
            self.parse("INCOMPRESSIBLE_ITER n=22\n")

    def test_reference_reattachment(self):
        root = module.bzero(module.CF_EXP[:, :2])
        predicted = module.bzero(module.CF_NASA)
        self.assertAlmostEqual(root, 6.278656716417911, places=8)
        self.assertAlmostEqual(predicted, 6.543471646121761, places=8)
        self.assertGreater(predicted, root)

    def test_external_curve_validator(self):
        with tempfile.TemporaryDirectory() as d:
            filename = Path(d) / "curve.csv"
            filename.write_text("x_over_h,cf\n3,-0.001\n5,-0.0007\n7,0.0005\n9,0.001\n")
            values = module.load_code_curve_csv(filename, "cf")
            self.assertEqual(values.shape, (4, 2))
            self.assertAlmostEqual(module.bzero(values), 6.166666666666667)
            filename.write_text("x_over_h,cf\n3,-0.001\n7,-0.0007\n7,0.0005\n9,0.001\n")
            with self.assertRaisesRegex(ValueError, "strictly"):
                module.load_code_curve_csv(filename, "cf")

    def test_budget_qualified_claim_rejected(self):
        with self.assertRaisesRegex(ValueError, "qualified"):
            self.parse(row(qualified=1))

    def test_budget_garbage_token_and_unknown_key_rejected(self):
        with self.assertRaisesRegex(ValueError, "malformed V75"):
            self.parse(row() + " garbage")
        with self.assertRaisesRegex(ValueError, "unknown V75"):
            self.parse(row(invented_certificate=1))

    def test_budget_nonfinite_raw_states_rejected(self):
        with self.assertRaisesRegex(ValueError, "nonfinite"):
            self.parse(row(raw_before="nan", raw_after="nan"))

    def test_budget_term_states_must_match_delta(self):
        with self.assertRaisesRegex(ValueError, "convection.*inconsistent"):
            self.parse(row(convection_before=0.0, convection_after=9.0))

    def test_budget_largest_abs_delta_checked(self):
        with self.assertRaisesRegex(ValueError, "largest_abs_delta"):
            self.parse(row(largest_abs_delta=0.001))

    def test_budget_strict_integer_and_cell_contract(self):
        with self.assertRaisesRegex(ValueError, "integer"):
            self.parse(row(iteration="2_3"))
        with self.assertRaisesRegex(ValueError, "cell"):
            self.parse(row(cell=5))
        with self.assertRaisesRegex(ValueError, "nonnegative"):
            self.parse(row(retry=-1))

    def test_budget_symlink_log_rejected(self):
        with tempfile.TemporaryDirectory() as d:
            target = Path(d) / "real.log"
            target.write_text(row())
            link = Path(d) / "link.log"
            link.symlink_to(target)
            with self.assertRaisesRegex(ValueError, "regular|symlink"):
                module.parse_budgets(link)

    def test_tecplot_malformed_rows_not_dropped(self):
        with tempfile.TemporaryDirectory() as d:
            filename = Path(d) / "cf.dat"
            filename.write_text("1 -0.001\n2 nan\n3 0.001\n")
            with self.assertRaisesRegex(ValueError, "tecplot|nonfinite"):
                module.load_tecplot(filename, 2)
            filename.write_text("1 -0.001 99\n2 0.001 99\n")
            with self.assertRaisesRegex(ValueError, "tecplot|columns"):
                module.load_tecplot(filename, 2)

    def test_tecplot_duplicate_zone_rejected(self):
        with tempfile.TemporaryDirectory() as d:
            filename = Path(d) / "cp.dat"
            filename.write_text(
                'zone t="bottom wall"\n1 0.1 0.2\nzone t="bottom wall"\n2 0.1 0.2\n'
            )
            with self.assertRaisesRegex(ValueError, "duplicate.*zone"):
                module.load_tecplot(filename, 3)

    def test_external_curve_strict_csv_contract(self):
        cases = [
            "x_over_h,x_over_h,cf\n3,99,-0.001\n5,99,0\n7,99,0.1\n9,99,0.2\n",
            "x_over_h,cf,extra\n3,-0.001,1\n5,0,1\n7,0.1,1\n9,0.2,1\n",
            "x_over_h,cf\n3,-0.001,999\n5,0\n7,0.1\n9,0.2\n",
            "x_over_h,cf\n3,-0.001\n5,\n7,0.1\n9,0.2\n",
            "x_over_h,cf\n3,-0.001\n5,0_0\n7,0.1\n9,0.2\n",
        ]
        with tempfile.TemporaryDirectory() as d:
            filename = Path(d) / "curve.csv"
            for text in cases:
                filename.write_text(text)
                with self.assertRaises(ValueError, msg=text):
                    module.load_code_curve_csv(filename, "cf")

    def test_bzero_zero_crossing_and_ordering(self):
        points = module.np.array([[3.0, -1.0], [5.0, 0.0], [7.0, 1.0]])
        self.assertEqual(module.bzero(points), 5.0)
        exact = module.np.array([[3.0, 0.0], [5.0, 1.0]])
        self.assertEqual(module.bzero(exact), 3.0)
        unsorted = module.np.array([[5.0, -1.0], [3.0, 1.0], [7.0, 2.0]])
        with self.assertRaisesRegex(ValueError, "strictly increasing"):
            module.bzero(unsorted)

    def run_main(self, argv):
        with (
            mock.patch.object(module, "plot_bfs", return_value={}),
            mock.patch.object(module, "plot_experimental_nearwall", return_value=[]),
            mock.patch.object(sys, "argv", argv),
        ):
            return module.main()

    def test_main_does_not_credit_stale_plots(self):
        with tempfile.TemporaryDirectory() as d:
            out = Path(d) / "out"
            out.mkdir()
            (out / "stale_from_previous_run.png").write_bytes(b"old")
            self.run_main(["prog", "--output-dir", str(out)])
            metrics = json.loads((out / "metrics_v76.json").read_text())
            self.assertNotIn("stale_from_previous_run.png", metrics["plots"])

    def test_main_refuses_symlinked_metrics(self):
        with tempfile.TemporaryDirectory() as d:
            out = Path(d) / "out"
            out.mkdir()
            victim = Path(d) / "victim.txt"
            victim.write_text("keep")
            (out / "metrics_v76.json").symlink_to(victim)
            with self.assertRaisesRegex(ValueError, "symlink"):
                self.run_main(["prog", "--output-dir", str(out)])
            self.assertEqual(victim.read_text(), "keep")

    def test_main_missing_nasa_dir_rejected(self):
        with (
            tempfile.TemporaryDirectory() as d,
            self.assertRaisesRegex(ValueError, "nasa-dir|NASA"),
        ):
            self.run_main(
                [
                    "prog",
                    "--output-dir",
                    str(Path(d) / "out"),
                    "--nasa-dir",
                    str(Path(d) / "absent"),
                ]
            )

    def test_main_cp_without_bottom_zone_is_value_error(self):
        with tempfile.TemporaryDirectory() as d:
            nasa = Path(d) / "nasa"
            nasa.mkdir()
            (nasa / "cp.expnew.dat").write_text(
                'zone t="top wall"\n'
                + "\n".join(f"{i} 0.1 0.2" for i in range(6))
                + "\n"
            )
            with self.assertRaisesRegex(ValueError, "bottom"):
                self.run_main(
                    [
                        "prog",
                        "--output-dir",
                        str(Path(d) / "out"),
                        "--nasa-dir",
                        str(nasa),
                    ]
                )

    def test_profile_missing_station_not_silently_skipped(self):
        with tempfile.TemporaryDirectory() as d:
            nasa = Path(d)
            exp = "".join(
                f'zone t="exp, x/H={station}"\n'
                + "\n".join(
                    f"{i} {i * 0.1} 0.5 0.2 1 1 -10 0 0 0 0" for i in range(1, 6)
                )
                + "\n"
                for station in (1, 4, 6)
            )
            (nasa / "profiles.exp.dat").write_text(exp)
            model = "".join(
                f'zone t="cfl3d, x/H={station}"\n'
                + "\n".join(f"{i} {i * 0.1} 0.5" for i in range(1, 6))
                + "\n"
                for station in (1, 4, 6, 10)
            )
            (nasa / "backstep_cfl3d_vel_sst.dat").write_text(model)
            (nasa / "backstep_cfl3d_uv_sst.dat").write_text(model)
            with self.assertRaisesRegex(ValueError, "station|profile"):
                module.profile_plots(Path(d) / "out", nasa)

    def test_full_producer_budget_row_accepted(self):
        # Every key emitted by steady_incompressible_solver.h, consistent.
        extra = {
            "raw_before": 0.0,
            "raw_after": -0.01,
            "convection_before": 0.0,
            "convection_after": 0.01,
            "diffusion_before": 0.0,
            "diffusion_after": -0.04,
            "production_before": 0.0,
            "production_after": 0.03,
            "destruction_before": 0.0,
            "destruction_after": -0.02,
            "cross_before": 0.0,
            "cross_after": 0.01,
            "largest_abs_delta": 0.04,
            "k_before": 1.0,
            "k_after": 1.1,
            "omega_before": 2.0,
            "omega_after": 2.1,
            "nut_before": 0.01,
            "nut_after": 0.011,
            "rAUx_before": 100.0,
            "rAUx_after": 101.0,
            "phi3_before": 0.001,
            "phi3_after": 0.0011,
            "normalized_before": 0.5,
            "normalized_after": 0.49,
            "independently_closed": 1,
            "limiter_branches_captured": 0,
            "private_trial": 1,
            "qualified": 0,
        }
        records = self.parse(row(**extra))
        self.assertEqual(len(records), 1)

    def test_reference_constants_are_well_formed(self):
        for curve, cols in (
            (module.CF_EXP, 3),
            (module.CP_EXP_BOTTOM, 2),
            (module.CP_EXP_TOP, 2),
            (module.CF_NASA, 2),
            (module.CP_NASA, 2),
        ):
            self.assertEqual(curve.shape[1], cols)
            self.assertTrue(module.np.isfinite(curve).all())
            self.assertTrue((module.np.diff(curve[:, 0]) > 0).all())
        self.assertTrue((module.CF_EXP[:, 2] > 0).all())
        self.assertTrue(all(len(values) == 3 for values in module.V74.values()))

    def test_v74_transcription(self):
        self.assertGreater(module.V74["k"][2], module.V74["k"][1])
        self.assertGreater(module.V74["omega"][2], module.V74["omega"][1])
        self.assertLess(module.V74["mass"][2], module.V74["mass"][1])


if __name__ == "__main__":
    unittest.main()
