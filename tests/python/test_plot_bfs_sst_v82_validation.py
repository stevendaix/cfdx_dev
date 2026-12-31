"""Fail-closed validation for scripts/plot_bfs_sst_v82.py.

Producer contract: ``steady_incompressible_solver.h`` emits, for outer
iteration 1, ``PRESSURE_HILO_PHYSICAL_FLUX`` per pressure corrector, one
``INCOMPRESSIBLE_ITER`` and one ``BFS_PHASE_V10`` SST_TRANSPORT_BEGIN
(budget=10, target=1e-8) / SST_TRANSPORT_END pair for the first private,
rejected, nonconverged SST transport; ``sst_solver.h`` emits
``SST_TRANSPORT_DIAGNOSTIC`` only at inner iteration 1 and at the budget
(10), and, when the V82 search is enabled, ``SST_IMPLICIT_V82`` rows whose
selected/accepted/alpha/reason/merit fields follow
``sst_implicit_spatial_rescue_v82.h`` (merit is max(k, omega), a rejected
search keeps the before state, the legacy Picard fallback is never a
descent).  Anything else must fail closed instead of being credited.
"""

import contextlib
import io
import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

from scripts import plot_bfs_sst_v82 as v82
from scripts.plot_bfs_sst_v82 import build_plots, main, parse_private_cycle

PRESSURE = (
    "PRESSURE_HILO_PHYSICAL_FLUX iteration=1 corrector=0 "
    "exact_relative=5.0000000000000000e-14 "
    "stored_fp64_relative=8.8700000000000000e-14 alpha_p=3.0000000000000000e-01 "
    "physical_pressure_low_max=1.0000000000000000e-16 accepted_iteration=0"
)
MOMENTUM = (
    "INCOMPRESSIBLE_ITER iter=1 momentum_residual_rhs_relative=5.8000000000000000e-01 "
    "momentum_residual_reference_relative=5.8000000000000000e-01 "
    "momentum_residual_raw=5.8000000000000000e+00 momentum_rhs_scale=1.0000000000000000e+01 "
    "momentum_residual_reference=1.0000000000000000e+01 "
    "momentum_active_component_residual_max=5.8000000000000000e-01 "
    "momentum_rhs_scale_components=(1.0000000000000000e+01,1.0000000000000000e+01,"
    "1.0000000000000000e+01) "
    "momentum_rhs_relative_components=(5.8000000000000000e-01,1.0000000000000000e-01,"
    "1.0000000000000000e-01) "
    "continuity_normalized=1.0000000000000000e-12 velocity_change_inf=1.0000000000000000e-01 "
    "pressure_change_inf=1.0000000000000000e-01 alpha_u=7.0000000000000000e-01 "
    "alpha_p=3.0000000000000000e-01 pressure_linear_iterations=42 "
    "pressure_relative_residual=1.0000000000000000e-12 momentum_linear_iterations=7 "
    "flux_velocity_mismatch_linf=1.0000000000000000e-13 worst_momentum_cell=123 "
    "worst_momentum_patch=inlet high_order_fraction=1.0000000000000000e+00 "
    "full_order_eligible=1"
)
BEGIN = "BFS_PHASE_V10 iteration=1 phase=SST_TRANSPORT_BEGIN budget=10 target=1e-08"
END = (
    "BFS_PHASE_V10 iteration=1 phase=SST_TRANSPORT_END committed=0 converged=0 "
    "iterations=10 k_residual=1.000000000e-02 omega_residual=4.000000000e+01 "
    "k_floor_events=0 omega_floor_events=0"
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
        "k_raw": "1.000000000e-02",
        "omega_raw": "4.000000000e+01",
        "relative_criterion": "1",
        "k_returned_nonlinear_raw": "1.000000000e-02",
        "omega_returned_nonlinear_raw": "4.000000000e+01",
        "k_returned_row_scaled": "5.000000000e-02",
        "omega_returned_row_scaled": "8.000000000e+02",
        "k_local_relative": "4.000000000e-01",
        "omega_local_relative": "1.200000000e+00",
        "compensated_gate": "0",
        "k_local_compensated": "4.000000000e-01",
        "omega_local_compensated": "1.200000000e+00",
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
    return "SST_TRANSPORT_DIAGNOSTIC " + " ".join(f"{k}={v}" for k, v in row.items())


def update(iteration=1, **over):
    row = {
        "iteration": str(iteration),
        "selected": "picard_full",
        "accepted": "1",
        "alpha": "1.00000000000e+00",
        "evaluations": "4",
        "spatial_skipped_at_floor": "0",
        "legacy_picard_fallback": "0",
        "k_before": "7.00000000000e-01",
        "k_after": "8.00000000000e-01",
        "omega_before": "4.00000000000e+02",
        "omega_after": "1.00000000000e+00",
        "old_merit": "4.00000000000e+02",
        "new_merit": "1.00000000000e+00",
        "reason": "reassembled_global_max_descent",
        "fixed_rhie_chow": "1",
        "outer_U_p_flux_qualified": "0",
        "physical_qualified": "0",
    }
    row.update(over)
    return "SST_IMPLICIT_V82 " + " ".join(f"{k}={v}" for k, v in row.items())


def log_text(*, implicit=True, iterations=10):
    lines = [PRESSURE, MOMENTUM, BEGIN]
    if implicit:
        lines.append(update(1))
    lines.append(diag(1))
    if iterations == 10:
        lines.append(diag(10))
    end = END.replace("iterations=10", f"iterations={iterations}")
    lines.append(end)
    return "\n".join(lines) + "\n"


class RejectMixin:
    def write(self, directory, text, name="native.log"):
        path = Path(directory) / name
        path.write_text(text)
        return path

    def reject_text(self, text, *, implicit=True):
        with tempfile.TemporaryDirectory() as d, self.assertRaises(ValueError):
            parse_private_cycle(self.write(d, text), implicit=implicit)

    def accept_text(self, text, *, implicit=True):
        with tempfile.TemporaryDirectory() as d:
            return parse_private_cycle(self.write(d, text), implicit=implicit)


class TestProducerLog(RejectMixin, unittest.TestCase):
    def test_valid_implicit_and_baseline(self):
        result = self.accept_text(log_text())
        self.assertEqual(sorted(result["samples"]), [1, 10])
        self.assertEqual(result["updates"][0]["selected"], "picard_full")
        self.assertEqual(result["sst_iterations"], 10)
        base = self.accept_text(log_text(implicit=False), implicit=False)
        self.assertEqual(base["updates"], [])

    def test_inner_and_returned_residuals_are_independent(self):
        for implicit in (True, False):
            with self.subTest(implicit=implicit):
                text = log_text(implicit=implicit)
                for it in (1, 10):
                    text = text.replace(
                        diag(it),
                        diag(it, k_raw="9.000000000e-01", omega_raw="3.000000000e+01"),
                    )
                result = self.accept_text(text, implicit=implicit)
                self.assertEqual(result["k_final_raw"], 0.01)
                self.assertEqual(result["omega_final_raw"], 40.0)
                self.reject_text(
                    text.replace(
                        "k_residual=1.000000000e-02", "k_residual=9.000000000e-01"
                    ),
                    implicit=implicit,
                )
                self.reject_text(
                    text.replace(
                        "omega_residual=4.000000000e+01",
                        "omega_residual=3.000000000e+01",
                    ),
                    implicit=implicit,
                )

    def test_valid_early_stall_has_only_first_diagnostic(self):
        result = self.accept_text(log_text(iterations=8))
        self.assertEqual(sorted(result["samples"]), [1])

    def test_valid_rejected_search_with_legacy_fallback(self):
        text = log_text().replace(
            update(1),
            update(
                1,
                selected="none",
                accepted="0",
                alpha="0.00000000000e+00",
                legacy_picard_fallback="1",
                k_after="7.00000000000e-01",
                omega_after="4.00000000000e+02",
                new_merit="4.00000000000e+02",
                reason="legacy_picard_private_not_descent",
            ),
        )
        result = self.accept_text(text)
        self.assertEqual(result["updates"][0]["legacy_picard_fallback"], 1)


class TestForgedRecords(RejectMixin, unittest.TestCase):
    def test_marker_suffix_and_cited_marker(self):
        self.reject_text(log_text().replace("BFS_PHASE_V10", "BFS_PHASE_V10X", 1))
        self.reject_text("see SST_IMPLICIT_V82 iteration=1\n" + log_text())
        self.reject_text(log_text().replace("SST_IMPLICIT_V82", "SST_IMPLICIT_V82X"))

    def test_phase_substring_in_other_field(self):
        self.reject_text(
            log_text().replace(
                BEGIN, "BFS_PHASE_V10 iteration=1 note=phase=SST_TRANSPORT_BEGIN"
            )
        )

    def test_duplicate_field_last_wins(self):
        self.reject_text(log_text().replace("budget=10", "budget=200 budget=10"))
        self.reject_text(log_text().replace("committed=0", "committed=1 committed=0"))

    def test_junk_and_unknown_tokens(self):
        self.reject_text(log_text().replace(BEGIN, BEGIN + " junk=1"))
        self.reject_text(log_text().replace(BEGIN, BEGIN + " junk"))
        self.reject_text(log_text().replace("target=1e-08", "target=1e-08 extra=0"))

    def test_truncated_producer_records(self):
        # The historical synthetic shapes: only the fields the old parser
        # read.  The producer never emits these.
        self.reject_text(
            log_text().replace(
                PRESSURE, "PRESSURE_HILO_PHYSICAL_FLUX stored_fp64_relative=8.87e-14"
            )
        )
        self.reject_text(
            log_text().replace(
                MOMENTUM, "INCOMPRESSIBLE_ITER momentum_residual_rhs_relative=0.58"
            )
        )
        self.reject_text(
            log_text().replace(
                diag(1),
                "SST_TRANSPORT_DIAGNOSTIC iteration=1 k_returned_row_scaled=0.05 "
                "omega_returned_row_scaled=800 k_local_relative=0.4 "
                "omega_local_relative=1.2",
            )
        )
        self.reject_text(
            log_text().replace(
                END,
                "BFS_PHASE_V10 iteration=1 phase=SST_TRANSPORT_END committed=0 "
                "converged=0 iterations=10 k_residual=0.01 omega_residual=40",
            )
        )

    def test_coerced_numbers(self):
        for old, new in [
            ("budget=10", "budget=1_0"),
            ("budget=10", "budget=+10"),
            ("budget=10", "budget=010"),
            ("target=1e-08", "target=1_0e-09"),
            ("committed=0", "committed=00"),
            ("committed=0", "committed=+0"),
            ("iterations=10", "iterations=1_0"),
            ("accepted=1", "accepted=2"),
            ("evaluations=4", "evaluations=-1"),
            ("evaluations=4", "evaluations=99"),
            ("k_local_relative=4.000000000e-01", "k_local_relative=.4"),
            ("k_local_relative=4.000000000e-01", "k_local_relative=4e-1"),
            (
                "stored_fp64_relative=8.8700000000000000e-14",
                "stored_fp64_relative=1e-999",
            ),
        ]:
            with self.subTest(new=new):
                self.reject_text(log_text().replace(old, new, 1))

    def test_negative_and_nonfinite_evidence(self):
        for old, new in [
            (
                "stored_fp64_relative=8.8700000000000000e-14",
                "stored_fp64_relative=-1.0000000000000000e-14",
            ),
            (
                "exact_relative=5.0000000000000000e-14",
                "exact_relative=1.0000000000000000e-04",
            ),
            (
                "momentum_residual_rhs_relative=5.8000000000000000e-01",
                "momentum_residual_rhs_relative=-5.8000000000000000e-01",
            ),
            ("k_local_relative=4.000000000e-01", "k_local_relative=-4.000000000e-01"),
            ("k_residual=1.000000000e-02", "k_residual=-1.000000000e-02"),
            ("omega_local_relative=1.200000000e+00", "omega_local_relative=inf"),
            ("new_merit=1.00000000000e+00", "new_merit=nan"),
        ]:
            with self.subTest(new=new):
                self.reject_text(log_text().replace(old, new, 1))

    def test_missing_field_is_value_error_not_key_error(self):
        self.reject_text(log_text().replace(" budget=10", ""))
        self.reject_text(log_text().replace(" evaluations=4", ""))

    def test_qualification_claim_elsewhere(self):
        self.reject_text(log_text() + "physical_qualified=1\n")
        self.reject_text("qualified=true\n" + log_text())


class TestStructure(RejectMixin, unittest.TestCase):
    def test_outer_iteration_must_be_first(self):
        self.reject_text(log_text().replace("iteration=1 phase", "iteration=2 phase"))
        self.reject_text(
            log_text().replace(
                "PRESSURE_HILO_PHYSICAL_FLUX iteration=1",
                "PRESSURE_HILO_PHYSICAL_FLUX iteration=2",
            )
        )
        self.reject_text(
            log_text().replace(
                "INCOMPRESSIBLE_ITER iter=1", "INCOMPRESSIBLE_ITER iter=2"
            )
        )

    def test_records_outside_transaction(self):
        lines = log_text().splitlines()
        # Diagnostic before BEGIN.
        moved = [lines[0], lines[1], diag(1), BEGIN, update(1), diag(10), END]
        self.reject_text("\n".join(moved) + "\n")
        # Update before BEGIN.
        moved = [lines[0], lines[1], update(1), BEGIN, diag(1), diag(10), END]
        self.reject_text("\n".join(moved) + "\n")
        # Pressure after BEGIN.
        moved = [MOMENTUM, BEGIN, PRESSURE, update(1), diag(1), diag(10), END]
        self.reject_text("\n".join(moved) + "\n")

    def test_repeated_begin(self):
        self.reject_text(log_text().replace(BEGIN, BEGIN + "\n" + BEGIN))

    def test_second_pressure_corrector_failure_not_ignored(self):
        second = PRESSURE.replace("corrector=0", "corrector=1").replace(
            "stored_fp64_relative=8.8700000000000000e-14",
            "stored_fp64_relative=1.0000000000000000e-04",
        )
        self.reject_text(log_text().replace(MOMENTUM, second + "\n" + MOMENTUM))
        # Non-sequential corrector.
        skipped = PRESSURE.replace("corrector=0", "corrector=1")
        self.reject_text(log_text().replace(PRESSURE, skipped))
        # Accepted-iteration claim on the flux row.
        self.reject_text(
            log_text().replace("accepted_iteration=0", "accepted_iteration=1")
        )

    def test_duplicate_momentum_row(self):
        self.reject_text(log_text().replace(MOMENTUM, MOMENTUM + "\n" + MOMENTUM))

    def test_diagnostic_cadence_and_duplicates(self):
        # Off-cadence inner iteration.
        self.reject_text(log_text().replace(diag(10), diag(5)))
        # Duplicate iteration 1 overwriting the first sample.
        self.reject_text(log_text().replace(diag(10), diag(1) + "\n" + diag(10)))
        # Missing budget diagnostic at iterations=10.
        self.reject_text(log_text().replace(diag(10) + "\n", ""))
        # Diagnostic beyond the reported iterations.
        self.reject_text(
            log_text(iterations=8).replace(diag(1), diag(1) + "\n" + diag(10))
        )

    def test_update_iterations_bounded_and_increasing(self):
        self.reject_text(log_text().replace(update(1), update(11)))
        self.reject_text(log_text().replace(update(1), update(0)))
        dup = update(1) + "\n" + update(1)
        self.reject_text(log_text().replace(update(1), dup))
        out_of_order = update(3) + "\n" + update(2)
        self.reject_text(log_text().replace(update(1), out_of_order))

    def test_end_disagrees_with_last_diagnostic(self):
        self.reject_text(log_text().replace("k_floor_events=0", "k_floor_events=3"))
        self.reject_text(
            log_text().replace(
                "k_residual=1.000000000e-02", "k_residual=9.000000000e-01"
            )
        )


class TestUpdateCoherence(RejectMixin, unittest.TestCase):
    def test_selected_and_reason_enums(self):
        self.reject_text(
            log_text().replace("selected=picard_full", "selected=anything")
        )
        self.reject_text(
            log_text().replace(
                "reason=reassembled_global_max_descent", "reason=trust_me"
            )
        )
        self.reject_text(
            log_text().replace(
                "reason=reassembled_global_max_descent", "reason=not_computed"
            )
        )

    def test_accepted_alpha_and_fallback_coherence(self):
        # picard_full is evaluated at alpha=1 exactly.
        self.reject_text(
            log_text().replace("alpha=1.00000000000e+00", "alpha=5.00000000000e-01")
        )
        # Accepted search cannot also be the legacy fallback.
        self.reject_text(
            log_text().replace("legacy_picard_fallback=0", "legacy_picard_fallback=1")
        )
        # Spatial selection while the spatial model was skipped at a floor.
        spatial = update(
            1,
            selected="fv_spatial_2x2",
            alpha="2.50000000000e-01",
            spatial_skipped_at_floor="1",
        )
        self.reject_text(log_text().replace(update(1), spatial))
        # Rejected search must keep the before state and alpha=0.
        rejected = update(
            1,
            selected="none",
            accepted="0",
            alpha="1.00000000000e+00",
            k_after="7.00000000000e-01",
            omega_after="4.00000000000e+02",
            new_merit="4.00000000000e+02",
            reason="no_reassembled_merit_descent",
        )
        self.reject_text(log_text().replace(update(1), rejected))

    def test_merit_is_max_of_components(self):
        # Descent claimed on a merit unrelated to k/omega.
        forged = update(1, old_merit="9.00000000000e+02")
        self.reject_text(log_text().replace(update(1), forged))
        forged = update(1, new_merit="5.00000000000e-01")
        self.reject_text(log_text().replace(update(1), forged))
        # Component increase hidden behind a smaller printed merit.
        forged = update(1, omega_after="3.00000000000e+02")
        self.reject_text(log_text().replace(update(1), forged))


class TestFileHandling(RejectMixin, unittest.TestCase):
    def test_symlink_and_fifo_and_directory_rejected(self):
        with tempfile.TemporaryDirectory() as d:
            real = self.write(d, log_text())
            link = Path(d) / "link.log"
            link.symlink_to(real)
            with self.assertRaises(ValueError):
                parse_private_cycle(link, implicit=True)
            with self.assertRaises(ValueError):
                parse_private_cycle(Path(d), implicit=True)
            if hasattr(os, "mkfifo"):
                fifo = Path(d) / "fifo.log"
                os.mkfifo(fifo)
                code = (
                    "from scripts.plot_bfs_sst_v82 import parse_private_cycle\n"
                    "import sys\n"
                    "try:\n"
                    "    parse_private_cycle(sys.argv[1], implicit=True)\n"
                    "except ValueError:\n"
                    "    print('rejected')\n"
                )
                proc = subprocess.run(
                    [sys.executable, "-c", code, str(fifo)],
                    check=False,
                    capture_output=True,
                    text=True,
                    timeout=10,
                    cwd=Path(v82.__file__).resolve().parents[1],
                )
                self.assertEqual(proc.stdout.strip(), "rejected")

    def test_missing_and_non_utf8_rejected_cleanly(self):
        with tempfile.TemporaryDirectory() as d:
            with self.assertRaises(ValueError):
                parse_private_cycle(Path(d) / "absent.log", implicit=True)
            bad = Path(d) / "bad.log"
            bad.write_bytes(b"\xff\xfe" + log_text().encode())
            with self.assertRaises(ValueError):
                parse_private_cycle(bad, implicit=True)


class TestOutputsAndCli(RejectMixin, unittest.TestCase):
    def parsed_pair(self, directory):
        base = parse_private_cycle(
            self.write(directory, log_text(implicit=False), "base.log")
        )
        implicit = parse_private_cycle(
            self.write(directory, log_text(), "v82.log"), implicit=True
        )
        return base, implicit

    def test_build_plots_writes_expected_files(self):
        with tempfile.TemporaryDirectory() as d:
            base, implicit = self.parsed_pair(d)
            out = Path(d) / "out"
            payload = build_plots(base, implicit, out)
            self.assertEqual(payload["v82"]["sst_committed"], 0)
            for name in (
                "01_k_reassembled.png",
                "05_v82_merit_private.png",
                "evidence_v82.json",
                "reassembled_samples_v82.csv",
            ):
                self.assertTrue((out / name).is_file(), name)

    def test_output_symlink_and_input_alias_refused(self):
        with tempfile.TemporaryDirectory() as d:
            base, implicit = self.parsed_pair(d)
            victim = Path(d) / "victim.txt"
            victim.write_text("keep me")
            out = Path(d) / "out"
            out.mkdir()
            (out / "evidence_v82.json").symlink_to(victim)
            with self.assertRaises(ValueError):
                build_plots(base, implicit, out)
            self.assertEqual(victim.read_text(), "keep me")
            # Output file hard-linked to an input log.
            out2 = Path(d) / "out2"
            out2.mkdir()
            os.link(Path(d) / "base.log", out2 / "evidence_v82.json")
            before = (Path(d) / "base.log").read_text()
            with self.assertRaises(ValueError):
                build_plots(base, implicit, out2)
            self.assertEqual((Path(d) / "base.log").read_text(), before)
            # Symlinked output directory.
            link = Path(d) / "linkdir"
            link.symlink_to(out2, target_is_directory=True)
            with self.assertRaises(ValueError):
                build_plots(base, implicit, link)

    def test_forged_payload_refused(self):
        with tempfile.TemporaryDirectory() as d:
            base, implicit = self.parsed_pair(d)
            forged = dict(implicit, sst_committed=1)
            with self.assertRaises(ValueError):
                build_plots(base, forged, Path(d) / "out")
            forged = dict(
                base,
                samples={
                    1: {
                        "k_returned_row_scaled": -1.0,
                        "omega_returned_row_scaled": 1.0,
                        "k_local_relative": 1.0,
                        "omega_local_relative": 1.0,
                    }
                },
            )
            with self.assertRaises(ValueError):
                build_plots(forged, implicit, Path(d) / "out")

    def test_cli_clean_failure_and_no_abbreviation(self):
        with tempfile.TemporaryDirectory() as d:
            bad = self.write(d, "not evidence\n", "bad.log")
            good = self.write(d, log_text(), "v82.log")
            stderr = io.StringIO()
            with contextlib.redirect_stderr(stderr):
                code = main(
                    [
                        "--picard",
                        str(bad),
                        "--v82",
                        str(good),
                        "--out",
                        str(Path(d) / "out"),
                    ]
                )
            self.assertEqual(code, 1)
            self.assertIn("plot_bfs_sst_v82", stderr.getvalue())
            self.assertFalse((Path(d) / "out").exists())
            with (
                contextlib.redirect_stderr(io.StringIO()),
                self.assertRaises(SystemExit),
            ):
                main(
                    [
                        "--pic",
                        str(bad),
                        "--v82",
                        str(good),
                        "--out",
                        str(Path(d) / "out"),
                    ]
                )


if __name__ == "__main__":
    unittest.main()
