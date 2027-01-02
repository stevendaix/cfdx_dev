"""Hostile N14 reference-matrix inputs must fail closed, never crash or PASS."""

from __future__ import annotations

import copy
import json
import os
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SCRIPT = ROOT / "scripts/validate_n14_reference_matrix.py"
MATRIX_PATH = ROOT / "docs/validation/N14_REFERENCE_CODE_MATRIX.json"
BASE = json.loads(MATRIX_PATH.read_text(encoding="utf-8"))


class ValidateN14ReferenceMatrixTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.base = Path(self.tmp.name)
        (self.base / "scripts").mkdir()
        shutil.copy(SCRIPT, self.base / "scripts" / SCRIPT.name)
        paths = {BASE["benchmark_cross_reference"], *BASE["source_dossiers"].values()}
        for record in BASE["records"]:
            paths.update(record["benchmark_evidence"])
        for relative in paths:
            target = self.base / relative
            target.parent.mkdir(parents=True, exist_ok=True)
            target.write_text("evidence\n", encoding="utf-8")
        self.matrix = self.base / "docs/validation/N14_REFERENCE_CODE_MATRIX.json"

    def run_validator(self, payload=None, raw=None, args=()):
        if payload is not None or raw is not None:
            self.matrix.parent.mkdir(parents=True, exist_ok=True)
            self.matrix.write_text(
                raw if raw is not None else json.dumps(payload), encoding="utf-8"
            )
        return subprocess.run(
            [sys.executable, str(self.base / "scripts" / SCRIPT.name), *args],
            capture_output=True,
            text=True,
            timeout=30,
            check=False,
        )

    def assert_rejected(self, result):
        self.assertNotEqual(result.returncode, 0, result.stdout + result.stderr)
        self.assertNotIn("Traceback", result.stderr)
        self.assertNotIn("N14 matrix OK", result.stdout)

    @staticmethod
    def mutated(mutate):
        data = copy.deepcopy(BASE)
        mutate(data)
        return data

    def test_real_matrix_passes(self):
        result = subprocess.run(
            [sys.executable, str(SCRIPT)],
            capture_output=True,
            text=True,
            timeout=30,
            check=False,
        )
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        self.assertIn("9 method records", result.stdout)
        self.assertIn("4 unavailable capabilities", result.stdout)

    def test_copied_baseline_passes_and_extra_argument_is_rejected(self):
        result = self.run_validator(copy.deepcopy(BASE))
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        self.assert_rejected(self.run_validator(args=("extra",)))

    def test_top_level_contract(self):
        cases = {
            "issue float": lambda d: d.update(issue=461.0),
            "schema": lambda d: d.update(schema_version="999"),
            "status vocabulary": lambda d: d.update(status="done"),
            "comparison fields": lambda d: d.update(comparison_fields=["x"]),
            "cross reference missing": lambda d: d.update(
                benchmark_cross_reference="nope.md"
            ),
            "cross reference absolute": lambda d: d.update(
                benchmark_cross_reference="/etc/hostname"
            ),
            "extra key": lambda d: d.update(extra=1),
            "title hostile": lambda d: d.update(title="x\x1b[31m" + "y" * 100_000),
            "semantics empty": lambda d: d.update(status_semantics={}),
            "duplicate category": lambda d: d["comparison_categories"].append(
                d["comparison_categories"][0]
            ),
        }
        for name, mutate in cases.items():
            with self.subTest(name=name):
                self.assert_rejected(self.run_validator(self.mutated(mutate)))

    def test_reference_codes_contract(self):
        cases = {
            "duplicate code": lambda d: d["reference_codes"].append(
                dict(d["reference_codes"][0])
            ),
            "name missing": lambda d: d["reference_codes"][0].pop("name"),
            "evidence class bogus": lambda d: d["reference_codes"][0].update(
                evidence_classes=["made_up"]
            ),
            "evidence classes string": lambda d: d["reference_codes"][0].update(
                evidence_classes="official_documentation"
            ),
            "dossiers empty": lambda d: d.update(source_dossiers={}),
            "dossier absolute": lambda d: d["source_dossiers"].update(
                su2="/etc/hostname"
            ),
            "dossier not a string": lambda d: d["source_dossiers"].update(su2=42),
            "dossier duplicated": lambda d: d["source_dossiers"].update(
                su2=d["source_dossiers"]["openfoam"]
            ),
        }
        for name, mutate in cases.items():
            with self.subTest(name=name):
                self.assert_rejected(self.run_validator(self.mutated(mutate)))

    def test_record_contract(self):
        cases = {
            "records empty": lambda d: d.update(records=[]),
            "records not a list": lambda d: d.update(records={}),
            "duplicate id": lambda d: d["records"].append(
                copy.deepcopy(d["records"][0])
            ),
            "references empty": lambda d: d["records"][0].update(references={}),
            "reference missing": lambda d: d["records"][0]["references"].pop("fluent"),
            "source evidence string": lambda d: d["records"][0]["references"][
                "su2"
            ].update(source_evidence="official_documentation"),
            "source evidence bogus": lambda d: d["records"][0]["references"][
                "su2"
            ].update(source_evidence=["made_up"]),
            "source evidence undeclared for code": lambda d: d["records"][0][
                "references"
            ]["fluent"].update(source_evidence=["publication"]),
            "reference method empty": lambda d: d["records"][0]["references"][
                "su2"
            ].update(method=""),
            "reference category unavailable": lambda d: d["records"][0]["references"][
                "su2"
            ].update(category="unavailable_in_cfdx"),
            "cfdx method empty": lambda d: d["records"][0].update(cfdx_method=""),
            "cfdx method not a string": lambda d: d["records"][0].update(
                cfdx_method=42
            ),
            "known differences empty": lambda d: d["records"][0].update(
                known_differences=[]
            ),
            "family missing": lambda d: d["records"][0].pop("family"),
            "formulation missing": lambda d: d["records"][0].pop(
                "mathematical_formulation"
            ),
            "extra record key": lambda d: d["records"][0].update(extra=1),
            "status unhashable": lambda d: d["records"][0].update(
                implementation_status=["verified"]
            ),
            "parity claim": lambda d: d["records"][0].update(parity_claim=True),
        }
        for name, mutate in cases.items():
            with self.subTest(name=name):
                self.assert_rejected(self.run_validator(self.mutated(mutate)))

    def test_evidence_and_promotion_contract(self):
        def qualified_without_evidence(data):
            for record in data["records"]:
                if record["qualification_status"] == "qualified":
                    record["benchmark_evidence"] = []

        cases = {
            "evidence string": lambda d: d["records"][0].update(benchmark_evidence="."),
            "evidence absolute": lambda d: d["records"][0].update(
                benchmark_evidence=["/etc/hostname"]
            ),
            "evidence directory": lambda d: d["records"][0].update(
                benchmark_evidence=["."]
            ),
            "evidence empty path": lambda d: d["records"][0].update(
                benchmark_evidence=[""]
            ),
            "evidence duplicated": lambda d: d["records"][0].update(
                benchmark_evidence=d["records"][0]["benchmark_evidence"] * 2
            ),
            "qualified without evidence": qualified_without_evidence,
            "qualified while implementation missing": lambda d: d["records"][0].update(
                implementation_status="missing", qualification_status="qualified"
            ),
            "validated while verification partial": lambda d: d["records"][0].update(
                verification_status="partial", validation_status="validated"
            ),
        }
        for name, mutate in cases.items():
            with self.subTest(name=name):
                self.assert_rejected(self.run_validator(self.mutated(mutate)))

    def test_unavailable_contract(self):
        cases = {
            "capability missing": lambda d: d["unavailable_reference_capabilities"][
                0
            ].pop("capability"),
            "duplicate entry": lambda d: d["unavailable_reference_capabilities"].append(
                dict(d["unavailable_reference_capabilities"][0])
            ),
            "extra key": lambda d: d["unavailable_reference_capabilities"][0].update(
                extra=1
            ),
        }
        for name, mutate in cases.items():
            with self.subTest(name=name):
                self.assert_rejected(self.run_validator(self.mutated(mutate)))

    def test_strict_json_and_shape(self):
        raw_cases = {
            "top-level list": "[]",
            "invalid json": "{",
            "duplicate parity key": json.dumps(BASE).replace(
                '"parity_claim": false',
                '"parity_claim": true, "parity_claim": false',
                1,
            ),
            "nan constant": json.dumps(BASE).replace('"issue": 461', '"issue": NaN'),
        }
        for name, raw in raw_cases.items():
            with self.subTest(name=name):
                self.assert_rejected(self.run_validator(raw=raw))

    @unittest.skipUnless(hasattr(os, "mkfifo"), "requires mkfifo")
    def test_fifo_matrix_does_not_block(self):
        self.matrix.parent.mkdir(parents=True, exist_ok=True)
        if self.matrix.exists():
            self.matrix.unlink()
        os.mkfifo(self.matrix)
        self.assert_rejected(self.run_validator())


if __name__ == "__main__":
    unittest.main()
