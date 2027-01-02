from __future__ import annotations

import importlib.util
import unittest
from pathlib import Path

SCRIPT = (
    Path(__file__).resolve().parents[2] / "scripts/naca_wall_pressure_grid_audit.py"
)
SPEC = importlib.util.spec_from_file_location("naca_pressure_audit", SCRIPT)
MODULE = importlib.util.module_from_spec(SPEC)
assert SPEC and SPEC.loader
SPEC.loader.exec_module(MODULE)


def sample(factor: int):
    return [
        {
            "face": i,
            "x_over_c": (i + 0.5) / (7 * factor),
            "y_over_c": 0.01,
            "Cp": 0.2,
            "Cf_tangent": 0.03,
            "Cd_pressure_face": 0.01 / factor,
            "Cd_viscous_face": 0.02 / factor,
        }
        for i in range(7 * factor)
    ]


def producer_rows():
    # Producer form: 2*N+1 faces, one centreline, setprecision(17) tokens.
    rows = []
    for i in range(15):
        rows.append(
            {
                "face": i,
                "x_over_c": (i + 0.5) / 15,
                "y_over_c": 0.0 if i == 7 else 0.01 + i * 1e-4,
                "Cp": 0.2,
                "Cf_tangent": 0.03,
                "Cd_pressure_face": 0.01,
                "Cd_viscous_face": 0.02,
            }
        )
    return rows


def write_producer(path, rows):
    lines = [",".join(MODULE.COLUMNS)]
    for row in rows:
        lines.append(
            ",".join(
                [str(row["face"])]
                + [
                    format(row[k], ".17g") if isinstance(row[k], float) else str(row[k])
                    for k in MODULE.COLUMNS[1:]
                ]
            )
        )
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


class AuditTest(unittest.TestCase):
    def test_two_grid_nonqualification(self):
        # Populate every chord interval rather than implying statistical coverage.
        coarse = []
        fine = []
        for j, (lo, hi) in enumerate(MODULE.BINS):
            for k in range(1):
                coarse.append(
                    {
                        "face": len(coarse),
                        "x_over_c": (lo + hi) / 2,
                        "y_over_c": 0.02,
                        "Cp": 0.4,
                        "Cf_tangent": 0.01,
                        "Cd_pressure_face": 0.01,
                        "Cd_viscous_face": 0.02,
                    }
                )
            for k in range(2):
                fine.append(
                    {
                        "face": len(fine),
                        "x_over_c": (lo + hi) / 2,
                        "y_over_c": 0.02,
                        "Cp": 0.5,
                        "Cf_tangent": 0.01,
                        "Cd_pressure_face": 0.005,
                        "Cd_viscous_face": 0.01,
                    }
                )
        result = MODULE.audit(coarse, fine)
        self.assertEqual(result["gci"], "NOT_PERFORMED_NEEDS_CONVERGED_N256")
        self.assertAlmostEqual(result["cd_total_delta"], 0)

    def test_missing_region_rejected(self):
        with self.assertRaises(ValueError):
            MODULE.audit(sample(1), sample(2))

    def test_duplicate_face_rejected(self):
        import tempfile

        with tempfile.TemporaryDirectory() as directory:
            p = Path(directory) / "profile.csv"
            rows = producer_rows()
            for row in rows:
                row["face"] = 1
            write_producer(p, rows)
            with self.assertRaises(ValueError):
                MODULE.read_profile(p)

    def test_nonfinite_rejected(self):
        import tempfile

        with tempfile.TemporaryDirectory() as directory:
            p = Path(directory) / "profile.csv"
            rows = producer_rows()
            for row in rows:
                row["Cp"] = float("nan")
            write_producer(p, rows)
            with self.assertRaises(ValueError):
                MODULE.read_profile(p)


if __name__ == "__main__":
    unittest.main()
