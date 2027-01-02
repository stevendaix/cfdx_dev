"""Hostile turbulence-matrix inputs must fail closed, never crash or PASS."""

from __future__ import annotations

import copy
import json
import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SCRIPT = ROOT / "scripts/validate_turbulence_qualification_matrix.py"
MATRIX_PATH = ROOT / "docs/validation/TURBULENCE_QUALIFICATION_MATRIX.json"
MATRIX = json.loads(MATRIX_PATH.read_text(encoding="utf-8"))


class ValidateTurbulenceMatrixTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.base = Path(self.tmp.name)

    def run_validator(self, payload=None, raw=None, target=None, args=None):
        if args is None:
            if target is None:
                target = self.base / "matrix.json"
                target.write_text(
                    raw if raw is not None else json.dumps(payload),
                    encoding="utf-8",
                )
            args = [str(target)]
        return subprocess.run(
            [sys.executable, str(SCRIPT), *args],
            capture_output=True,
            text=True,
            timeout=30,
            check=False,
        )

    def assert_rejected(self, result):
        self.assertNotEqual(result.returncode, 0, result.stdout + result.stderr)
        self.assertIn("TURBULENCE_QUALIFICATION_MATRIX: FAIL", result.stdout)
        self.assertNotIn("PASS", result.stdout)
        self.assertNotIn("Traceback", result.stderr)

    def mutated(self, mutate):
        matrix = copy.deepcopy(MATRIX)
        mutate(matrix)
        return matrix

    @staticmethod
    def model(matrix, key):
        return next(item for item in matrix["models"] if item["key"] == key)

    def test_real_matrix_passes(self):
        result = self.run_validator(target=MATRIX_PATH)
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        self.assertIn(
            "TURBULENCE_QUALIFICATION_MATRIX: PASS (13 catalogue models)",
            result.stdout,
        )

    def test_promotion_without_evidence_is_rejected(self):
        def solver_ready_without_stages(matrix):
            sst = self.model(matrix, "SST")
            sst["status"] = "SOLVER_READY"
            sst["stages"] = {key: False for key in sst["stages"]}

        def kernel_claims_solver(matrix):
            des = self.model(matrix, "DES")
            des["stages"]["solver_verification"] = True
            des["stages"]["conservation_convergence"] = True

        def solver_ready_while_production_blocked(matrix):
            sst = self.model(matrix, "SST")
            sst["status"] = "SOLVER_READY"
            for stage in ("solver_verification", "conservation_convergence"):
                sst["stages"][stage] = True

        for mutate in (
            solver_ready_without_stages,
            kernel_claims_solver,
            solver_ready_while_production_blocked,
        ):
            with self.subTest(mutate=mutate.__name__):
                self.assert_rejected(self.run_validator(self.mutated(mutate)))

    def test_catalogue_identity_is_exact(self):
        mutations = [
            lambda m: self.model(m, "SST").update(family="LES"),
            lambda m: self.model(m, "KEPSILON").update(
                family="LES", wall_distance=True
            ),
            lambda m: self.model(m, "LAMINAR").pop("wall_distance"),
            lambda m: self.model(m, "LAMINAR").pop("equation_level"),
            lambda m: self.model(m, "SST").update(wall_distance="false"),
            lambda m: self.model(m, "SST").update(equation_level="invented"),
            lambda m: self.model(m, "LAMINAR").update(extra_typo=True),
            lambda m: m.update(schema_version=999),
            lambda m: m.update(schema_version=True),
            lambda m: m.pop("purpose"),
            lambda m: m.pop("production_integration_audit"),
            lambda m: m["promotion_rules"].update(extra_rule=False),
            lambda m: m.update(models={"key": "SST"}),
            lambda m: self.model(m, "LAMINAR").update(key=["LAMINAR"]),
            lambda m: m["models"].append(copy.deepcopy(m["models"][0])),
        ]
        for index, mutate in enumerate(mutations):
            with self.subTest(index=index):
                self.assert_rejected(self.run_validator(self.mutated(mutate)))

    def test_malformed_inputs_fail_without_traceback(self):
        duplicate = json.dumps(MATRIX).replace(
            '"status": "COMPONENT_READY"',
            '"status": "SOLVER_READY", "status": "COMPONENT_READY"',
            1,
        )
        for raw in ("[]", "{", duplicate, json.dumps(MATRIX)[:-1] + ',"x":NaN}'):
            with self.subTest(raw=raw[:20]):
                self.assert_rejected(self.run_validator(raw=raw))
        self.assert_rejected(self.run_validator(args=[]))
        self.assert_rejected(self.run_validator(args=[str(MATRIX_PATH), "extra"]))
        self.assert_rejected(self.run_validator(target=self.base / "missing.json"))
        self.assert_rejected(self.run_validator(target=self.base))

    @unittest.skipUnless(hasattr(os, "mkfifo"), "FIFO unavailable")
    def test_fifo_is_rejected_without_blocking(self):
        fifo = self.base / "matrix.fifo"
        os.mkfifo(fifo)
        self.assert_rejected(self.run_validator(target=fifo))


if __name__ == "__main__":
    unittest.main()
