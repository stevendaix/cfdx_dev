"""Fail-closed validation for scripts/plot_bfs_sst_v81.py.

Producer contract: ``steady_incompressible_solver.h`` emits one
``BFS_PHASE_V10`` SST_TRANSPORT_BEGIN (budget/target) and END
(committed/converged/iterations/residuals/floor events) pair;
``sst_solver.h`` emits ``SST_TRANSPORT_DIAGNOSTIC`` only at iteration 1,
multiples of 100 and the final iteration, and ``SST_CELL_BUDGET`` k/omega
pairs for one requested cell at iteration 1, multiples of 100 and the
budget, always with ``qualified=0``.
"""

import contextlib
import io
import json
import os
import tempfile
import unittest
from pathlib import Path
from unittest import mock

from scripts import plot_bfs_sst_v81 as v81
from scripts.plot_bfs_sst_v81 import (
    analyze_logs,
    export_csv,
    get_number,
    parse_line,
    read_native,
)


def diag(iteration, **over):
    row = {
        "iteration": str(iteration),
        "picard_damping": "1.000000000e+00",
        "linear_relaxation": "7.000000000e-01",
        "dk_inf": "1.000000000e-02",
        "domega_inf": "1.000000000e+03",
        "dk_relative_global": "1.000000000e-01",
        "domega_relative_global": "2.000000000e-01",
        "k_reference_scale": "1.090000000e-03",
        "omega_reference_scale": "3.700000000e+06",
        "k_raw": "1.000000000e+00",
        "omega_raw": "2.000000000e+00",
        "relative_criterion": "1",
        "k_returned_nonlinear_raw": "1.000000000e+00",
        "omega_returned_nonlinear_raw": "2.000000000e+00",
        "k_returned_row_scaled": "2.000000000e-02",
        "omega_returned_row_scaled": "1.000000000e+02",
        "k_local_relative": "3.000000000e-02",
        "omega_local_relative": "5.000000000e-03",
        "compensated_gate": "0",
        "k_local_compensated": "3.000000000e-02",
        "omega_local_compensated": "5.000000000e-03",
        "k_local_roundoff_gap": "0.000000000e+00",
        "omega_local_roundoff_gap": "0.000000000e+00",
        "k_local_worst_cell": "5939",
        "omega_local_worst_cell": "6028",
        "k_inner_converged": "1",
        "k_linear_status": "converged",
        "omega_linear_status": "converged",
        "k_linear_relative_before_relaxation": "1.000000000e-12",
        "k_linear_relative_after_relaxation": "1.000000000e-01",
        "omega_linear_relative_before_relaxation": "2.000000000e-12",
        "omega_linear_relative_after_relaxation": "2.000000000e-01",
        "finite_events": "0",
        "floor_k": "0",
        "floor_omega": "0",
    }
    row.update(over)
    return "SST_TRANSPORT_DIAGNOSTIC " + " ".join(
        f"{key}={value}" for key, value in row.items()
    )


def budget(iteration, field, cell, **over):
    # convection+diffusion+physical = residual; production+destruction
    # matches the physical split, so source_identity_error is zero.
    row = {
        "iteration": str(iteration),
        "field": field,
        "cell": str(cell),
        "convection": "1.000000000000e+00",
        "diffusion": "-2.000000000000e+00",
        "production": "-3.000000000000e+00",
        "destruction": "2.000000000000e+00",
        "physical_production": "-3.000000000000e+00",
        "physical_destruction": "2.000000000000e+00",
        "physical_cross": "0.000000000000e+00",
        "source_identity_error": "0.000000000000e+00",
        "local_relative": "5.000000000000e-01",
        "sum": "-2.000000000000e+00",
        "residual": "-2.000000000000e+00",
        "decomposition_error": "0.000000000000e+00",
        "div_phi": "0.000000000000e+00",
        "wall_faces": "1",
        "wall_orth_flux": "0.000000000000e+00",
        "wall_owner_flux": "0.000000000000e+00",
        "wall_molecular_flux": "0.000000000000e+00",
        "qualified": "0",
    }
    row.update(over)
    return "SST_CELL_BUDGET " + " ".join(f"{k}={v}" for k, v in row.items())


def budget_pair(iteration, cell):
    return [budget(iteration, "k", cell), budget(iteration, "omega", cell)]


def cadence(iterations):
    rows = {1, iterations}
    rows.update(range(100, iterations + 1, 100))
    return sorted(rows)


def log_text(budget_n=40, iterations=40, cell=None, outer=1, **diag_over):
    begin = (
        f"BFS_PHASE_V10 iteration={outer} phase=SST_TRANSPORT_BEGIN "
        f"budget={budget_n} target=1e-08"
    )
    lines = [begin]
    for it in cadence(iterations):
        if cell is not None and it in (1, budget_n):
            lines += budget_pair(it, cell)
        lines.append(diag(it, **diag_over))
    lines.append(
        f"BFS_PHASE_V10 iteration={outer} phase=SST_TRANSPORT_END "
        f"committed=0 converged=0 iterations={iterations} "
        "k_residual=1 omega_residual=2 k_floor_events=0 omega_floor_events=0"
    )
    return "\n".join(lines) + "\n"


class RejectMixin:
    def reject_text(self, text):
        with tempfile.TemporaryDirectory() as d:
            p = Path(d) / "native.log"
            p.write_text(text)
            with self.assertRaises(ValueError):
                read_native(p)

    def accept_text(self, text):
        with tempfile.TemporaryDirectory() as d:
            p = Path(d) / "native.log"
            p.write_text(text)
            return read_native(p)


class TestParsing(RejectMixin, unittest.TestCase):
    def test_producer_log_accepted(self):
        result = self.accept_text(log_text(cell=5939))
        self.assertEqual(result["budget"], 40)
        self.assertEqual(len(result["diagnostics"]), 2)
        self.assertEqual(len(result["budgets"]), 4)

    def test_inner_and_returned_residuals_are_independent(self):
        text = log_text(k_raw="9.000000000e+00", omega_raw="3.000000000e+00")
        result = self.accept_text(text)
        self.assertEqual(result["diagnostics"][-1]["k_raw"], "9.000000000e+00")
        self.assertEqual(
            result["diagnostics"][-1]["k_returned_nonlinear_raw"], "1.000000000e+00"
        )
        self.reject_text(text.replace("k_residual=1", "k_residual=9"))
        self.reject_text(text.replace("omega_residual=2", "omega_residual=3"))

    def test_parse_line_junk_token(self):
        with self.assertRaises(ValueError):
            parse_line("SST_CELL_BUDGET iteration=1 junk")

    def test_parse_line_empty_value_and_key(self):
        for line in ("A k=", "A =2", "A k=1=2"):
            with self.subTest(line=line), self.assertRaises(ValueError):
                parse_line(line)

    def test_parse_line_double_space_and_leading_space(self):
        for line in ("A  k=1", " A k=1", "A\tk=1"):
            with self.subTest(line=line), self.assertRaises(ValueError):
                parse_line(line)

    def test_get_number_coercions(self):
        for token in ("1_0", "+1", ".5", "1.", "01", "1e-999", "nan", "inf", " 1"):
            with self.subTest(token=token), self.assertRaises(ValueError):
                get_number({"x": token}, "x")

    def test_marker_suffix_forgery(self):
        self.reject_text(log_text().replace("BFS_PHASE_V10", "BFS_PHASE_V10X", 1))

    def test_phase_substring_forgery(self):
        text = log_text().replace(
            "phase=SST_TRANSPORT_END", "note=phase=SST_TRANSPORT_END"
        )
        self.reject_text(text)

    def test_marker_cited_in_other_text(self):
        self.reject_text("see SST_TRANSPORT_DIAGNOSTIC iteration=1\n" + log_text())

    def test_qualification_claim(self):
        self.reject_text(log_text() + "qualified=1\n")
        self.reject_text("physical_qualified=true\n" + log_text())

    def test_extra_and_missing_and_reordered_fields(self):
        self.reject_text(log_text().replace("target=1e-08", "target=1e-08 extra=1"))
        self.reject_text(log_text().replace(" budget=40", ""))
        self.reject_text(
            log_text().replace("budget=40 target=1e-08", "target=1e-08 budget=40")
        )
        self.reject_text(log_text().replace(" floor_omega=0", "", 1))

    def test_begin_after_diagnostics(self):
        lines = log_text().splitlines()
        self.reject_text("\n".join([lines[1], lines[0]] + lines[2:]) + "\n")

    def test_outer_iteration_mismatch(self):
        self.reject_text(
            log_text().replace(
                "iteration=1 phase=SST_TRANSPORT_END",
                "iteration=2 phase=SST_TRANSPORT_END",
            )
        )

    def test_target_must_be_exactly_1e_minus_8(self):
        self.reject_text(log_text().replace("target=1e-08", "target=1e-09"))
        self.reject_text(log_text().replace("target=1e-08", "target=0"))

    def test_iterations_exceed_budget(self):
        self.reject_text(log_text(budget_n=40, iterations=41))

    def test_diagnostic_cadence(self):
        # A lone final diagnostic is not producer output (iteration 1 missing).
        lines = log_text().splitlines()
        self.reject_text("\n".join([lines[0]] + lines[2:]) + "\n")
        # An off-cadence extra diagnostic is not producer output either.
        extra = log_text().replace(diag(40), diag(2) + "\n" + diag(40))
        self.reject_text(extra)

    def test_end_fields_validated(self):
        for old, new in (
            ("k_residual=1", "k_residual=-1"),
            ("k_residual=1", "k_residual=nan"),
            ("k_floor_events=0", "k_floor_events=-1"),
            ("k_floor_events=0", "k_floor_events=3"),
            ("committed=0", "committed=00"),
        ):
            with self.subTest(new=new):
                self.reject_text(log_text().replace(old, new))

    def test_diagnostic_values_validated(self):
        for over in (
            {"omega_reference_scale": "0.000000000e+00"},
            {"k_reference_scale": "-1.000000000e-03"},
            {"k_linear_status": "forged"},
            {"relative_criterion": "2"},
            {"k_raw": "-9.000000000e+00"},
            {"k_returned_nonlinear_raw": "-9.000000000e+00"},
            {"floor_k": "-1"},
            {"picard_damping": "2.000000000e+00"},
            {"linear_relaxation": "0.000000000e+00"},
            {"k_local_worst_cell": "01"},
        ):
            with self.subTest(over=over):
                self.reject_text(log_text(**over))

    def test_floor_events_monotonic(self):
        text = log_text().replace(diag(1), diag(1, floor_k="5"))
        self.reject_text(text)


class TestBudgets(RejectMixin, unittest.TestCase):
    def test_budget_identities(self):
        for over in (
            {"production": "9.000000000000e+00"},
            {"sum": "9.000000000000e+00"},
            {"source_identity_error": "1.000000000000e+00"},
            {"decomposition_error": "1.000000000000e+00"},
            {"local_relative": "-1.000000000000e+00"},
            {"qualified": "1"},
            {"wall_faces": "-1"},
        ):
            with self.subTest(over=over):
                text = log_text(cell=5939).replace(
                    budget(1, "k", 5939), budget(1, "k", 5939, **over)
                )
                self.reject_text(text)

    def test_budget_unknown_field(self):
        text = log_text(cell=5939).replace("field=k", "field=forged", 1)
        self.reject_text(text)

    def test_budget_pair_and_single_cell(self):
        text = log_text(cell=5939).replace(budget(1, "omega", 5939) + "\n", "")
        self.reject_text(text)
        text = log_text(cell=5939).replace(
            budget(40, "omega", 5939), budget(40, "omega", 6028)
        )
        self.reject_text(text)

    def test_budget_off_cadence(self):
        text = log_text(cell=5939).replace(
            diag(40), "\n".join(budget_pair(2, 5939)) + "\n" + diag(40)
        )
        self.reject_text(text)


class TestRoles(unittest.TestCase):
    def write_logs(self, d, **overrides):
        specs = {
            "picard800": log_text(budget_n=800, iterations=800),
            "baseline40": log_text(),
            "molecular40": log_text(),
            "omega_first40": log_text(),
            "k5939": log_text(cell=5939),
            "w6028": log_text(cell=6028),
        }
        specs.update(overrides)
        paths = {}
        for key, text in specs.items():
            p = Path(d) / f"{key}.log"
            p.write_text(text)
            paths[key] = p
        return paths

    def test_roles_accepted(self):
        with tempfile.TemporaryDirectory() as d:
            results = analyze_logs(self.write_logs(d))
            self.assertEqual(set(results), set(self.write_logs(d)))

    def test_role_budget_mismatch(self):
        with tempfile.TemporaryDirectory() as d:
            paths = self.write_logs(d, picard800=log_text())
            with self.assertRaises(ValueError):
                analyze_logs(paths)
        with tempfile.TemporaryDirectory() as d:
            paths = self.write_logs(
                d, baseline40=log_text(budget_n=800, iterations=800)
            )
            with self.assertRaises(ValueError):
                analyze_logs(paths)

    def test_budget_role_cell_mismatch(self):
        with tempfile.TemporaryDirectory() as d:
            paths = self.write_logs(d, k5939=log_text(cell=1234))
            with self.assertRaises(ValueError):
                analyze_logs(paths)

    def test_same_file_for_two_roles(self):
        with tempfile.TemporaryDirectory() as d:
            paths = self.write_logs(d)
            paths["molecular40"] = paths["baseline40"]
            with self.assertRaises(ValueError):
                analyze_logs(paths)

    def test_hardlink_alias_for_two_roles(self):
        with tempfile.TemporaryDirectory() as d:
            paths = self.write_logs(d)
            alias = Path(d) / "alias.log"
            os.link(paths["baseline40"], alias)
            paths["molecular40"] = alias
            with self.assertRaises(ValueError):
                analyze_logs(paths)

    def test_missing_role(self):
        with tempfile.TemporaryDirectory() as d:
            paths = self.write_logs(d)
            del paths["molecular40"]
            with self.assertRaises(ValueError):
                analyze_logs(paths)


class TestIO(RejectMixin, unittest.TestCase):
    def test_symlink_log_refused(self):
        with tempfile.TemporaryDirectory() as d:
            p = Path(d) / "native.log"
            p.write_text(log_text())
            link = Path(d) / "link.log"
            link.symlink_to(p)
            with self.assertRaises(ValueError):
                read_native(link)

    def test_fifo_log_refused_without_blocking(self):
        # Guarded in a subprocess: the pre-fix reader blocks forever on a
        # FIFO, and that must surface as a failure, not a hung suite.
        import subprocess
        import sys

        with tempfile.TemporaryDirectory() as d:
            fifo = Path(d) / "fifo.log"
            os.mkfifo(fifo)
            code = (
                "from scripts.plot_bfs_sst_v81 import read_native\n"
                "try:\n"
                f"    read_native({str(fifo)!r})\n"
                "except ValueError:\n"
                "    raise SystemExit(0)\n"
                "raise SystemExit(3)\n"
            )
            try:
                proc = subprocess.run(
                    [sys.executable, "-c", code],
                    capture_output=True,
                    timeout=10,
                    check=False,
                )
            except subprocess.TimeoutExpired:
                self.fail("read_native blocked on a FIFO")
            self.assertEqual(proc.returncode, 0, proc.stderr.decode())

    def test_directory_and_missing_log(self):
        with tempfile.TemporaryDirectory() as d:
            with self.assertRaises(ValueError):
                read_native(Path(d))
            with self.assertRaises(ValueError):
                read_native(Path(d) / "absent.log")

    def test_oversized_line_refused(self):
        self.reject_text("x" * 70000 + "\n" + log_text())

    def test_export_csv_heterogeneous_rows(self):
        with tempfile.TemporaryDirectory() as d:
            with self.assertRaises(ValueError):
                export_csv(Path(d) / "out.csv", [{"a": 1}, {"a": 1, "b": 2}])
            self.assertFalse((Path(d) / "out.csv").exists())

    def test_export_csv_symlink_refused(self):
        with tempfile.TemporaryDirectory() as d:
            target = Path(d) / "target.csv"
            target.write_text("keep\n")
            link = Path(d) / "out.csv"
            link.symlink_to(target)
            with self.assertRaises(ValueError):
                export_csv(link, [{"a": 1}])
            self.assertEqual(target.read_text(), "keep\n")


class TestMain(unittest.TestCase):
    def argv(self, d, out, **over):
        paths = TestRoles().write_logs(d, **over)
        return [
            "--picard800",
            str(paths["picard800"]),
            "--baseline40",
            str(paths["baseline40"]),
            "--molecular40",
            str(paths["molecular40"]),
            "--omega-first40",
            str(paths["omega_first40"]),
            "--budget-k40",
            str(paths["k5939"]),
            "--budget-omega40",
            str(paths["w6028"]),
            "--output-dir",
            str(out),
        ]

    def test_main_success_and_legend_scope(self):
        with tempfile.TemporaryDirectory() as d:
            out = Path(d) / "out"
            stdout = io.StringIO()
            with contextlib.redirect_stdout(stdout):
                rc = v81.main(self.argv(d, out))
            self.assertEqual(rc, 0)
            self.assertEqual(json.loads(stdout.getvalue())["plots"], 7)
            legend = json.loads((out / "evidence_legend.json").read_text())
            self.assertFalse(legend["physical_comparison_valid"])
            self.assertNotIn("wall_distance_inferred_from_HDF5", legend)
            self.assertNotIn("CFDX_outer_accepted", legend)
            self.assertEqual(legend["first_transport_committed"], 0)
            self.assertTrue((out / "native_sst_comparison_v81.csv").exists())

    def test_main_missing_input_creates_no_output_dir(self):
        with tempfile.TemporaryDirectory() as d:
            out = Path(d) / "out"
            argv = self.argv(d, out)
            argv[1] = str(Path(d) / "absent.log")
            with contextlib.redirect_stderr(io.StringIO()):
                rc = v81.main(argv)
            self.assertEqual(rc, 1)
            self.assertFalse(out.exists())

    def test_main_output_aliasing_input_refused(self):
        with tempfile.TemporaryDirectory() as d:
            out = Path(d) / "out"
            out.mkdir()
            argv = self.argv(d, out)
            victim = Path(argv[1])
            before = victim.read_text()
            os.link(victim, out / "native_sst_comparison_v81.csv")
            with contextlib.redirect_stderr(io.StringIO()):
                rc = v81.main(argv)
            self.assertEqual(rc, 1)
            self.assertEqual(victim.read_text(), before)
            self.assertFalse((out / "01_distance_to_sst_acceptance.png").exists())

    def test_main_zero_baseline_ratio_refused_before_writing(self):
        with tempfile.TemporaryDirectory() as d:
            out = Path(d) / "out"
            zero = log_text(k_returned_row_scaled="0.000000000e+00")
            with contextlib.redirect_stderr(io.StringIO()):
                rc = v81.main(self.argv(d, out, baseline40=zero))
            self.assertEqual(rc, 1)
            self.assertFalse(out.exists())

    def test_main_abbreviated_flag_refused(self):
        with tempfile.TemporaryDirectory() as d:
            argv = self.argv(d, Path(d) / "out")
            argv[0] = "--picard"
            with (
                contextlib.redirect_stderr(io.StringIO()),
                self.assertRaises(SystemExit),
            ):
                v81.main(argv)

    def test_mesh_validation(self):
        # A forged mesh (wrong cell count type / non-finite points) must be
        # refused before any plot is written.
        try:
            import h5py
            import numpy as np
        except ImportError:
            self.skipTest("h5py unavailable")
        with tempfile.TemporaryDirectory() as d:
            mesh = Path(d) / "mesh.h5"
            with h5py.File(mesh, "w") as f:
                f.attrs["n_cells"] = 20540
                f.create_dataset("points", data=np.zeros((4, 3)))
                f.create_dataset("cell_offsets", data=np.zeros(20541, dtype=int))
                f.create_dataset("cell_faces", data=np.zeros(0, dtype=int))
                f.create_dataset("face_offsets", data=np.zeros(1, dtype=int))
                f.create_dataset("face_vertices", data=np.zeros(0, dtype=int))
            out = Path(d) / "out"
            argv = self.argv(d, out) + ["--mesh", str(mesh)]
            with contextlib.redirect_stderr(io.StringIO()):
                rc = v81.main(argv)
            self.assertEqual(rc, 1)
            self.assertFalse(out.exists())

    def test_atomic_write_failure_leaves_no_partial(self):
        with tempfile.TemporaryDirectory() as d:
            out = Path(d) / "out"
            argv = self.argv(d, out)
            real_replace = os.replace
            calls = {"n": 0}

            def flaky(src, dst):
                calls["n"] += 1
                if calls["n"] == 3:
                    raise OSError("simulated failure")
                return real_replace(src, dst)

            with (
                mock.patch.object(v81.os, "replace", flaky),
                contextlib.redirect_stderr(io.StringIO()),
            ):
                rc = v81.main(argv)
            self.assertEqual(rc, 1)
            leftovers = list(out.iterdir()) if out.exists() else []
            self.assertEqual(leftovers, [])


if __name__ == "__main__":
    unittest.main()
