"""Tests for independent symmetry/integral audit of NACA wall profiles."""

import importlib.util
import tempfile
import unittest
from pathlib import Path

PATH = Path(__file__).resolve().parents[2] / "scripts/analyze_naca_wall_profiles.py"
SPEC = importlib.util.spec_from_file_location("wall_profile_audit", PATH)
assert SPEC and SPEC.loader
MODULE = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(MODULE)


def fake_profiles(path):
    # 16 exact mirrored pairs plus the single centreline face of the
    # producer O-grid topology (2*N+1 faces), in producer form
    # (std::setprecision(17) default format). No fabricated NACA
    # aerodynamic benchmark.
    def fmt(value):
        return format(value, ".17g")

    lines = [",".join(MODULE.FIELDS)]
    for i in range(16):
        for side in (-1, 1):
            lines.append(
                ",".join(
                    (
                        str(2 * i + (side + 1) // 2),
                        fmt(i / 15),
                        fmt(side * 0.04),
                        fmt(-0.1 + i * 0.01),
                        fmt(0.03 + i * 0.001),
                        fmt(0.005),
                        fmt(0.003),
                    )
                )
            )
    lines.append(
        ",".join(("32", fmt(1.0), fmt(0.0), fmt(-0.1), fmt(0.03), fmt(0.0), fmt(0.0)))
    )
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


class ProfileAuditTests(unittest.TestCase):
    def test_symmetric_profiles_and_integrals(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "wall.csv"
            fake_profiles(path)
            report = MODULE.analyze(
                path, expected_pressure=0.16, expected_viscous=0.096
            )
            self.assertEqual(report["paired_faces_per_side"], 16)
            self.assertEqual(report["faces"], 33)
            self.assertEqual(report["physical_reference_validation"], "NOT_PERFORMED")

    def test_bad_reported_force_rejected(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "wall.csv"
            fake_profiles(path)
            with self.assertRaises(ValueError):
                MODULE.analyze(path, expected_pressure=0.17)

    def test_bad_symmetry_rejected(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "wall.csv"
            fake_profiles(path)
            text = path.read_text(encoding="utf-8").replace(
                format(-0.1, ".17g"), format(-0.9, ".17g"), 1
            )
            path.write_text(text, encoding="utf-8")
            with self.assertRaises(ValueError):
                MODULE.analyze(path)

    def test_missing_data_rejected(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "wall.csv"
            path.write_text("face,Cp\n1,0\n", encoding="utf-8")
            with self.assertRaises(ValueError):
                MODULE.analyze(path)


if __name__ == "__main__":
    unittest.main()
