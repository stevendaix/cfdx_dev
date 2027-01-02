"""Fail-closed validation regressions for the V38 PCD Schur diagnostic."""

from __future__ import annotations

import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import numpy as np
from scipy.io import mmwrite

ROOT = Path(__file__).resolve().parents[2]
SCRIPT = ROOT / "scripts"
sys.path.insert(0, str(SCRIPT))
sys.path.insert(0, str(Path(__file__).resolve().parent))
from diagnose_pcd_schur_v38 import (
    analyze,
    main,
    matrix_market,
    normalized_gap,
    qualification_gates,
    spectral_info,
)
from test_diagnose_pcd_schur_v38 import save_operator


class SchurV38ValidationTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory(prefix="cfdx_pcd_v38_val_")
        self.dir = Path(self.tmp.name)
        u = np.diag(np.arange(1.0, 7.0))
        g = np.zeros((6, 2))
        g[0, 0] = 0.5
        g[1, 1] = -0.2
        d = np.zeros((2, 6))
        d[0, 0] = 0.7
        d[1, 1] = -0.9
        c = -np.eye(2) + d @ np.linalg.solve(u, g)
        self.A = self.dir / "A.mtx"
        self.b = self.dir / "b.mtx"
        mmwrite(self.A, np.block([[u, g], [d, c]]))
        mmwrite(self.b, np.arange(1.0, 9.0).reshape((-1, 1)))
        self.ops = []
        for name in ("mp", "kp", "fp"):
            path = self.dir / f"{name}.cfp"
            save_operator(path, np.eye(2))
            self.ops.append(path)

    def tearDown(self):
        self.tmp.cleanup()

    def cli_args(self, output):
        return [
            "--coupled-A",
            str(self.A),
            "--coupled-b",
            str(self.b),
            "--mp",
            str(self.ops[0]),
            "--kp",
            str(self.ops[1]),
            "--fp",
            str(self.ops[2]),
            "--output",
            str(output),
        ]

    def test_matrix_market_rejects_non_producer_forms(self):
        forged = {
            "complex": "%%MatrixMarket matrix coordinate complex general\n"
            "2 2 2\n1 1 2 99\n2 2 2 0\n",
            "pattern": "%%MatrixMarket matrix coordinate pattern general\n"
            "2 2 2\n1 1\n2 2\n",
            "symmetric_upper": "%%MatrixMarket matrix coordinate real symmetric\n"
            "2 2 1\n1 2 3\n",
            "duplicate": "%%MatrixMarket matrix coordinate real general\n"
            "2 2 3\n1 1 1\n1 1 1\n2 2 1\n",
            "unsorted": "%%MatrixMarket matrix coordinate real general\n"
            "2 2 2\n2 2 1\n1 1 1\n",
            "underscore": "%%MatrixMarket matrix coordinate real general\n"
            "2 2 2\n1 1 1_0\n2 2 1\n",
            "underflow": "%%MatrixMarket matrix coordinate real general\n"
            "2 2 2\n1 1 1e-999\n2 2 1\n",
            "overflow": "%%MatrixMarket matrix coordinate real general\n"
            "2 2 2\n1 1 1e999\n2 2 1\n",
            "leading_zero_dim": "%%MatrixMarket matrix coordinate real general\n"
            "02 02 1\n1 1 1\n",
            "plus_value": "%%MatrixMarket matrix coordinate real general\n"
            "2 2 1\n1 1 +1\n",
            "trailing_token": "%%MatrixMarket matrix coordinate real general\n"
            "2 2 1\n1 1 1 9\n",
            "missing_entry": "%%MatrixMarket matrix coordinate real general\n"
            "2 2 2\n1 1 1\n",
            "huge_header": "%%MatrixMarket matrix coordinate real general\n"
            "5000 5000 1\n1 1 1\n",
            "array_short": "%%MatrixMarket matrix array real general\n2 1\n1\n",
            "nan_token": "%%MatrixMarket matrix array real general\n1 1\nnan\n",
        }
        for name, text in forged.items():
            with self.subTest(name=name):
                path = self.dir / f"{name}.mtx"
                path.write_text(text)
                with self.assertRaises(ValueError):
                    matrix_market(path)

    def test_matrix_market_accepts_producer_forms(self):
        coord = self.dir / "coord.mtx"
        coord.write_text(
            "%%MatrixMarket matrix coordinate real general\n"
            "2 2 2\n1 1 1.0000000000000000e+00\n2 2 -0\n"
        )
        np.testing.assert_array_equal(
            matrix_market(coord), np.array([[1.0, 0.0], [0.0, 0.0]])
        )
        array = self.dir / "array.mtx"
        array.write_text("%%MatrixMarket matrix array real general\n%\n2 1\n0.5\n-2\n")
        np.testing.assert_array_equal(matrix_market(array), np.array([[0.5], [-2.0]]))
        symmetric = self.dir / "symmetric.mtx"
        symmetric.write_text(
            "%%MatrixMarket matrix array real symmetric\n%\n2 2\n1\n3\n2\n"
        )
        np.testing.assert_array_equal(
            matrix_market(symmetric), np.array([[1.0, 3.0], [3.0, 2.0]])
        )

    def test_analyze_rejects_coerced_max_cells_and_shared_operator(self):
        for bad in (True, 2.0, "2", None):
            with (
                self.subTest(max_cells=bad),
                self.assertRaises((TypeError, ValueError)),
            ):
                analyze(self.A, self.b, *self.ops, max_cells=bad)
        with self.assertRaises(ValueError):
            analyze(self.A, self.b, self.ops[0], self.ops[0], self.ops[0])

    def test_qualification_gates_reject_forged_report(self):
        forged = {
            "schur_action_error": {
                "legacy_frobenius_action_error_over_sqrt_n": -5.0,
                "commutator_frobenius_action_error_over_sqrt_n": False,
            },
            "spectral": {
                "Fp": {"numerical_nullity": True},
                "true_saddle_S": {"numerical_nullity": 1},
            },
        }
        with self.assertRaises(ValueError):
            qualification_gates(
                forged, max_action_error=True, require_fp_nullity_match=True
            )
        with self.assertRaises(ValueError):
            qualification_gates({}, max_action_error=1.0)
        with self.assertRaises(ValueError):
            qualification_gates(
                forged,
                require_fp_nullity_match="yes",  # type: ignore[arg-type]
            )
        string_value = {
            "schur_action_error": {
                "legacy_frobenius_action_error_over_sqrt_n": "0",
                "commutator_frobenius_action_error_over_sqrt_n": 0.0,
            }
        }
        with self.assertRaises(ValueError):
            qualification_gates(string_value, max_action_error=1.0)

    def test_spectral_and_gap_reject_coercions_but_scale(self):
        with self.assertRaises(ValueError):
            spectral_info(np.ones((2, 3)))
        with self.assertRaises(ValueError):
            spectral_info(np.eye(2), rtol=True)  # type: ignore[arg-type]
        with self.assertRaises(ValueError):
            normalized_gap(np.array([True, False]), np.array([1.0, 0.0]), np.eye(2))
        # A tiny but nonzero RHS is scale-invariant, not a zero RHS.
        gap = normalized_gap(
            np.array([1e-320, 0.0]), np.array([1e-320, 0.0]), np.eye(2)
        )
        self.assertEqual(gap["schur_true_residual_relative"], 0.0)
        with self.assertRaises(ValueError):
            normalized_gap(np.zeros(2), np.zeros(2), np.eye(2))

    def test_output_never_overwrites_input_existing_or_symlink(self):
        before = self.A.read_bytes()
        self.assertEqual(main(self.cli_args(self.A)), 2)
        self.assertEqual(self.A.read_bytes(), before)

        output = self.dir / "report.json"
        self.assertEqual(main(self.cli_args(output)), 0)
        first = output.read_bytes()
        self.assertEqual(main(self.cli_args(output)), 2)
        self.assertEqual(output.read_bytes(), first)

        victim = self.dir / "victim.txt"
        victim.write_text("keep")
        link = self.dir / "link.json"
        link.symlink_to(victim)
        self.assertEqual(main(self.cli_args(link)), 2)
        self.assertEqual(victim.read_text(), "keep")

        planted = self.dir / "planted.json"
        (self.dir / "planted.json.tmp").symlink_to(victim)
        self.assertEqual(main(self.cli_args(planted)), 0)
        self.assertEqual(victim.read_text(), "keep")

    def test_cli_rejects_coerced_numbers_and_bad_argv(self):
        self.assertEqual(
            main(self.cli_args(self.dir / "a.json") + ["--max-cells", "0_2"]), 2
        )
        self.assertEqual(
            main(self.cli_args(self.dir / "b.json") + ["--max-action-error", "1_0"]),
            2,
        )
        self.assertEqual(
            main(self.cli_args(self.dir / "c.json") + ["--max-action-error", "1e-999"]),
            2,
        )
        self.assertEqual(main("--help"), 2)  # type: ignore[arg-type]
        self.assertFalse((self.dir / "a.json").exists())

    def test_fifo_input_is_rejected_without_blocking(self):
        if not hasattr(os, "mkfifo"):
            self.skipTest("no mkfifo")
        fifo = self.dir / "fifo.mtx"
        os.mkfifo(fifo)
        code = (
            f"import sys; sys.path.insert(0, {str(SCRIPT)!r});"
            "from pathlib import Path;"
            "from diagnose_pcd_schur_v38 import matrix_market;"
            f"matrix_market(Path({str(fifo)!r}))"
        )
        try:
            proc = subprocess.run(
                [sys.executable, "-c", code],
                check=False,
                capture_output=True,
                text=True,
                timeout=10,
            )
        except subprocess.TimeoutExpired:
            self.fail("FIFO input blocked the diagnostic")
        self.assertNotEqual(proc.returncode, 0)
        self.assertIn("regular file", proc.stderr)


if __name__ == "__main__":
    unittest.main()
