import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts"))
import export_coupled_capture_to_al_json as exporter


class CoupledCaptureExportTests(unittest.TestCase):
    def _capture(self, directory: Path, matrix: np.ndarray, rhs: np.ndarray) -> Path:
        prefix = directory / "capture"
        rows, cols = matrix.shape
        entries = [
            (i + 1, j + 1, value)
            for i, row in enumerate(matrix)
            for j, value in enumerate(row)
            if value != 0.0
        ]
        with Path(f"{prefix}_A.mtx").open("w", encoding="ascii") as stream:
            stream.write("%%MatrixMarket matrix coordinate real general\n")
            stream.write(f"{rows} {cols} {len(entries)}\n")
            stream.writelines(f"{i} {j} {value:.17g}\n" for i, j, value in entries)
        for suffix, value in (("_b.mtx", rhs), ("_x0.mtx", np.zeros_like(rhs))):
            with Path(f"{prefix}{suffix}").open("w", encoding="ascii") as stream:
                stream.write("%%MatrixMarket matrix array real general\n")
                stream.write(f"{len(value)} 1\n")
                stream.writelines(f"{entry:.17g}\n" for entry in value)
        return prefix

    def _run_cli(self, prefix: Path, output: Path):
        return subprocess.run(
            [
                sys.executable,
                str(ROOT / "scripts" / "export_coupled_capture_to_al_json.py"),
                str(prefix),
                "--nx",
                "1",
                "--ny",
                "1",
                "--output",
                str(output),
            ],
            capture_output=True,
            text=True,
            check=False,
        )

    def test_cli_rejects_out_of_range_matrix_coordinates(self):
        for row, col in ((0, 1), (1, 0), (-1, 1), (1, -1), (5, 1), (1, 5)):
            with self.subTest(row=row, col=col), tempfile.TemporaryDirectory() as temp:
                directory = Path(temp)
                prefix = self._capture(directory, np.eye(4), np.ones(4))
                path = Path(f"{prefix}_A.mtx")
                path.write_text(
                    "%%MatrixMarket matrix coordinate real general\n"
                    f"4 4 1\n{row} {col} 99\n",
                    encoding="ascii",
                )
                output = directory / "out.json"
                result = self._run_cli(prefix, output)
                self.assertNotEqual(result.returncode, 0, result.stdout)
                self.assertIn(f"coordinate ({row}, {col}) out of bounds", result.stderr)
                self.assertFalse(output.exists())

    def test_cli_rejects_negative_matrix_entry_count(self):
        with tempfile.TemporaryDirectory() as temp:
            directory = Path(temp)
            prefix = self._capture(directory, np.eye(4), np.ones(4))
            Path(f"{prefix}_A.mtx").write_text(
                "%%MatrixMarket matrix coordinate real general\n4 4 -1\n",
                encoding="ascii",
            )
            output = directory / "out.json"
            result = self._run_cli(prefix, output)
            self.assertNotEqual(result.returncode, 0, result.stdout)
            self.assertIn("entry count must be non-negative", result.stderr)
            self.assertFalse(output.exists())

    def test_splits_gauged_system_in_documented_velocity_pressure_order(self):
        matrix = np.arange(1.0, 17.0).reshape(4, 4)
        rhs = np.array([1.0, 2.0, 3.0, 4.0])
        with tempfile.TemporaryDirectory() as temp:
            prefix = self._capture(Path(temp), matrix, rhs)
            payload = exporter.convert(prefix, nx=1, ny=1, reynolds=100.0, gammas=[0.5])
        np.testing.assert_array_equal(payload["A"], matrix[:3, :3])
        np.testing.assert_array_equal(payload["G"], matrix[:3, 3:])
        np.testing.assert_array_equal(payload["D"], matrix[3:, :3])
        np.testing.assert_array_equal(payload["C"], matrix[3:, 3:])
        self.assertEqual(payload["f"], [1.0, 2.0, 3.0])
        self.assertEqual(payload["g"], [4.0])
        self.assertEqual(payload["H"], payload["G"])
        self.assertEqual(payload["W"], [[1.0]])
        self.assertIn("pressure_gauge", payload["metadata"])

    def test_rejects_dimensions_not_matching_grid_and_block_order(self):
        matrix = np.eye(5)
        rhs = np.ones(5)
        with tempfile.TemporaryDirectory() as temp:
            prefix = self._capture(Path(temp), matrix, rhs)
            with self.assertRaisesRegex(ValueError, "does not match"):
                exporter.convert(prefix, nx=1, ny=1, reynolds=100.0, gammas=[1.0])


if __name__ == "__main__":
    unittest.main()
