from __future__ import annotations

import hashlib
import json
import subprocess
import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts"))

from diagnose_augmented_schur import analyze
from prototype_augmented_lagrangian_coupling import run_prototype


def nonsymmetric_payload() -> dict:
    return {
        "metadata": {"case": "synthetic-nonsymmetric-small-matrix"},
        "A": [[4.0, 1.2, 0.0], [0.8, 3.0, 0.2], [0.0, 0.2, 2.0]],
        "D": [[1.0, -1.0, 0.0], [0.0, 1.0, -1.0]],
        "G": [[-0.98, -0.01], [1.03, -0.985], [-0.02, 1.025]],
        "H": [[1.0, 0.0], [-1.0, 1.0], [0.0, -1.0]],
        "W": [[2.0, 0.2], [0.2, 1.5]],
        "C": [[0.10, 0.025], [-0.015, 0.08]],
        "gamma": [0.05, 0.7, 5.0],
    }


class AugmentedSchurDiagnosticTests(unittest.TestCase):
    def test_nonsymmetric_c_aware_identity_without_spd_assumptions(self) -> None:
        report = analyze(nonsymmetric_payload())
        self.assertFalse(report["scope"]["physical_qualification"])
        self.assertFalse(report["scope"]["production_solver_integration"])
        self.assertTrue(report["input_operators"]["A"]["full_rank"])
        self.assertEqual(
            [case["status"] for case in report["cases"]],
            ["algebraic_identity_consistent"] * 3,
        )
        self.assertLess(
            max(case["identity_error_relative_frobenius"] for case in report["cases"]),
            1e-12,
        )

    def test_singular_base_schur_is_reported_but_not_inverted(self) -> None:
        payload = {
            "A": [[1.0, 0.0], [0.0, 1.0]],
            "D": [[1.0, 0.0]],
            "G": [[1.0], [0.0]],
            "H": [[1.0], [0.0]],
            "W": [[1.0]],
            "C": [[1.0]],  # C - D A^{-1} G = 0 exactly.
            "gamma": 1.0,
        }
        report = analyze(payload)
        case = report["cases"][0]
        self.assertTrue(report["input_operators"]["A"]["full_rank"])
        self.assertEqual(case["operators"]["S_base"]["rank"], 0)
        self.assertEqual(case["status"], "algebraic_identity_consistent")
        self.assertLess(case["identity_error_relative_frobenius"], 1e-14)

    def test_c_through_g_factorization_reports_nonzero_remainder(self) -> None:
        payload = {
            "A": [[2.0, 0.0], [0.0, 3.0]],
            "D": [[1.0, 0.0], [0.0, 1.0]],
            "G": [[1.0, 0.0], [0.0, 0.0]],
            "H": [[1.0, 0.0], [0.0, 1.0]],
            "W": [[1.0, 0.0], [0.0, 1.0]],
            "C": [[0.2, 0.0], [0.0, 1.0]],
            "gamma": 0.5,
        }
        report = analyze(payload)
        factor = report["C_through_G_factorization"]
        self.assertEqual(factor["rank_of_G_transpose"], 1)
        self.assertGreater(factor["relative_residual_frobenius"], 0.1)
        self.assertEqual(report["cases"][0]["status"], "algebraic_identity_consistent")

    def test_dense_size_limit_and_shape_validation_fail_closed(self) -> None:
        payload = nonsymmetric_payload()
        with self.assertRaisesRegex(ValueError, "dense diagnostic limit"):
            analyze(payload, max_unknowns=2)
        payload["H"] = [[1.0], [2.0], [3.0]]
        with self.assertRaisesRegex(ValueError, "H has shape"):
            analyze(payload)
        payload = nonsymmetric_payload()
        payload["gamma"] = [0.5, True]
        with self.assertRaisesRegex(ValueError, "gamma must be"):
            analyze(payload)

    def test_cli_writes_strict_json_report(self) -> None:
        import tempfile

        with tempfile.TemporaryDirectory() as directory:
            tmp_path = Path(directory)
            payload_path = tmp_path / "operators.json"
            output_path = tmp_path / "report.json"
            payload_path.write_text(
                json.dumps(nonsymmetric_payload()), encoding="utf-8"
            )
            completed = subprocess.run(
                [
                    sys.executable,
                    str(ROOT / "scripts" / "diagnose_augmented_schur.py"),
                    str(payload_path),
                    "--output",
                    str(output_path),
                ],
                capture_output=True,
                text=True,
                check=False,
            )
            self.assertEqual(completed.returncode, 0, completed.stderr)
            report = json.loads(output_path.read_text(encoding="utf-8"))
            self.assertEqual(report["schema"], "cfdx.augmented_schur_diagnostic.v1")
            self.assertEqual(len(report["cases"]), 3)

    def test_cli_returns_nonzero_when_a_required_operator_is_singular(self) -> None:
        import tempfile

        payload = {
            "A": [[1.0, 0.0], [0.0, 0.0]],
            "D": [[1.0, 0.0]],
            "G": [[1.0], [0.0]],
            "H": [[1.0], [0.0]],
            "W": [[1.0]],
            "C": [[0.0]],
            "gamma": 1.0,
        }
        with tempfile.TemporaryDirectory() as directory:
            input_path = Path(directory) / "singular.json"
            output_path = Path(directory) / "report.json"
            input_path.write_text(json.dumps(payload), encoding="utf-8")
            completed = subprocess.run(
                [
                    sys.executable,
                    str(ROOT / "scripts" / "diagnose_augmented_schur.py"),
                    str(input_path),
                    "--output",
                    str(output_path),
                ],
                capture_output=True,
                text=True,
                check=False,
            )
            self.assertEqual(completed.returncode, 3)
            report = json.loads(output_path.read_text(encoding="utf-8"))
            self.assertEqual(report["cases"][0]["status"], "not_evaluable")

    def test_fgmres_prototype_preserves_original_coupled_solution(self) -> None:
        payload = nonsymmetric_payload()
        payload["f"] = [1.0, 0.2, -0.1]
        payload["g"] = [0.1, -0.2]
        report = run_prototype(payload)
        self.assertFalse(report["scope"]["physical_qualification"])
        self.assertFalse(report["scope"]["production_solver_integration"])
        self.assertEqual(len(report["runs"]), 4)
        self.assertTrue(all(run["status"] == "converged" for run in report["runs"]))
        for run in report["runs"]:
            self.assertLess(run["original_system_relative_residual"], 1e-10)
            self.assertLess(run["relative_difference_from_direct_reference"], 1e-10)
            self.assertEqual(
                len(run["transformed_relative_residual_history"]),
                run["iterations"] + 1,
            )
            self.assertEqual(
                len(run["original_relative_residual_history"]),
                run["iterations"] + 1,
            )
            self.assertAlmostEqual(
                run["original_relative_residual_history"][-1],
                run["original_system_relative_residual"],
            )
            self.assertGreaterEqual(run["solve_elapsed_seconds"], 0.0)
        for run in report["runs"][1:]:
            self.assertLess(run["row_operator_relative_error"], 1e-12)
            self.assertLess(run["row_rhs_relative_error"], 1e-12)

    def test_prototype_requires_gauge_fixed_invertible_block_system(self) -> None:
        payload = {
            "A": [[1.0]],
            "D": [[1.0]],
            "G": [[-1.0]],
            "H": [[1.0]],
            "W": [[1.0]],
            "C": [[-1.0]],
            "f": [0.0],
            "g": [0.0],
            "gamma": [0.5],
        }
        with self.assertRaisesRegex(ValueError, "original block system is singular"):
            run_prototype(payload)

    def test_prototype_cli_records_input_hash_and_reproducibility_parameters(
        self,
    ) -> None:
        import tempfile

        payload = nonsymmetric_payload()
        payload["f"] = [1.0, 0.2, -0.1]
        payload["g"] = [0.1, -0.2]
        with tempfile.TemporaryDirectory() as directory:
            folder = Path(directory)
            input_path = folder / "operators.json"
            output_path = folder / "report.json"
            input_bytes = (json.dumps(payload) + "\n").encode("utf-8")
            input_path.write_bytes(input_bytes)
            completed = subprocess.run(
                [
                    sys.executable,
                    str(
                        ROOT / "scripts" / "prototype_augmented_lagrangian_coupling.py"
                    ),
                    str(input_path),
                    "--tolerance",
                    "1e-10",
                    "--restart",
                    "12",
                    "--max-iterations",
                    "80",
                    "--preconditioner",
                    "identity",
                    "block-lower",
                    "--output",
                    str(output_path),
                ],
                capture_output=True,
                text=True,
                check=False,
            )
            self.assertEqual(completed.returncode, 0, completed.stderr)
            report = json.loads(output_path.read_text(encoding="utf-8"))
            repro = report["reproducibility"]
            self.assertEqual(
                repro["input_sha256"], hashlib.sha256(input_bytes).hexdigest()
            )
            self.assertEqual(repro["input_bytes"], len(input_bytes))
            self.assertEqual(repro["restart"], 12)
            self.assertEqual(repro["max_iterations"], 80)
            self.assertEqual(repro["preconditioners"], ["identity", "block-lower"])
            self.assertEqual(
                len(report["runs"][0]["original_relative_residual_history"]),
                report["runs"][0]["iterations"] + 1,
            )

    def test_prototype_preconditioner_ablation_preserves_original_solution(
        self,
    ) -> None:
        payload = nonsymmetric_payload()
        payload["f"] = [1.0, 0.2, -0.1]
        payload["g"] = [0.1, -0.2]
        models = ["identity", "velocity-jacobi", "block-jacobi", "block-lower"]
        report = run_prototype(payload, preconditioners=models)
        self.assertEqual(report["reproducibility"]["preconditioners"], models)
        self.assertEqual(len(report["runs"]), 4 * len(models))
        for run in report["runs"]:
            self.assertTrue(run["converged"], run)
            self.assertLess(run["original_system_relative_residual"], 1e-10)
            self.assertLess(run["relative_difference_from_direct_reference"], 1e-10)


if __name__ == "__main__":
    unittest.main()
