"""Hostile thermohydraulic reference contracts must fail closed, never PASS."""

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
SCRIPT = ROOT / "scripts/validate_thermohydraulic_reference.py"
CASE_DIR = ROOT / "docs/validation/14-benchmarks/09-thermohydraulics"
CASE_IDS = ("TH-01", "TH-03", "TH-07", "TH-08")
ORIGINALS = {
    case_id: json.loads((CASE_DIR / f"{case_id}.json").read_text(encoding="utf-8"))
    for case_id in CASE_IDS
}


class ValidateThermohydraulicReferenceTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.base = Path(self.tmp.name)
        (self.base / "scripts").mkdir()
        shutil.copy(SCRIPT, self.base / "scripts" / SCRIPT.name)
        self.case_dir = self.base / "docs/validation/14-benchmarks/09-thermohydraulics"
        self.case_dir.mkdir(parents=True)
        for case_id in CASE_IDS:
            shutil.copy(CASE_DIR / f"{case_id}.json", self.case_dir / f"{case_id}.json")

    def run_validator(self, args=("--case", "TH-01")):
        return subprocess.run(
            [sys.executable, str(self.base / "scripts" / SCRIPT.name), *args],
            capture_output=True,
            text=True,
            timeout=10,
            check=False,
        )

    def run_mutated(self, case_id, mutate):
        data = copy.deepcopy(ORIGINALS[case_id])
        mutate(data)
        (self.case_dir / f"{case_id}.json").write_text(
            json.dumps(data), encoding="utf-8"
        )
        return self.run_validator(("--case", case_id))

    def assert_rejected(self, result):
        self.assertNotEqual(result.returncode, 0, result.stdout + result.stderr)
        self.assertNotIn("Traceback", result.stderr)
        self.assertNotIn('"contract_status": "PASS"', result.stdout)

    def test_real_and_copied_contracts_pass(self):
        result = subprocess.run(
            [sys.executable, str(SCRIPT)],
            capture_output=True,
            text=True,
            timeout=10,
            check=False,
        )
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        report = json.loads(result.stdout)
        self.assertEqual([case["case_id"] for case in report["cases"]], list(CASE_IDS))
        copied = self.run_validator(())
        self.assertEqual(copied.returncode, 0, copied.stdout + copied.stderr)
        self.assertEqual(json.loads(copied.stdout), report)

    def test_output_contract(self):
        output = self.base / "build/report.json"
        result = self.run_validator(("--case", "TH-01", "--output", str(output)))
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        self.assertEqual(output.read_text(encoding="utf-8"), result.stdout)

        self.assert_rejected(self.run_validator(("--case", "TH-01", "--case", "TH-01")))
        contract = self.case_dir / "TH-01.json"
        before = contract.read_bytes()
        self.assert_rejected(
            self.run_validator(("--case", "TH-01", "--output", str(contract)))
        )
        self.assertEqual(contract.read_bytes(), before)
        script = self.base / "scripts" / SCRIPT.name
        before = script.read_bytes()
        self.assert_rejected(
            self.run_validator(("--case", "TH-01", "--output", str(script)))
        )
        self.assertEqual(script.read_bytes(), before)
        self.assert_rejected(
            self.run_validator(("--case", "TH-01", "--output", str(self.base)))
        )

    def test_generic_contract_is_fail_closed(self):
        mutations = {
            "schema bool": lambda d: d.update(schema_version=True),
            "schema float": lambda d: d.update(schema_version=1.0),
            "title missing": lambda d: d.pop("title"),
            "extra top-level key": lambda d: d.update(solver_qualified=True),
            "qoi empty": lambda d: d.update(qoi={}),
            "citation int": lambda d: d["reference"].update(citation=123),
            "citation bidi": lambda d: d["reference"].update(
                citation="x\u202e\nFORGED"
            ),
            "primary url javascript": lambda d: d["reference"].update(
                primary_url="javascript:alert(1)"
            ),
            "primary url int": lambda d: d["reference"].update(primary_url=123),
            "blocked prefix only": lambda d: d["status"].update(
                physical_validation="BLOCKED_"
            ),
            "reason missing": lambda d: d["status"].pop("reason"),
            "reference list": lambda d: d.update(reference=[]),
            "physical validation int": lambda d: d["status"].update(
                physical_validation=123
            ),
        }
        for name, mutate in mutations.items():
            with self.subTest(name=name):
                self.assert_rejected(self.run_mutated("TH-01", mutate))

        raw_cases = {
            "non-object": "[]",
            "duplicate key": json.dumps(ORIGINALS["TH-01"]).replace(
                '"physical_validation": "BLOCKED_PERIODIC_CHANNEL_DNS_LES_AND_FULL_SST_PHYSICAL_QUALIFICATION"',
                '"physical_validation": "QUALIFIED", '
                '"physical_validation": "BLOCKED_X"',
            ),
            "nan constant": json.dumps(ORIGINALS["TH-01"]).replace(
                '"schema_version": 1', '"schema_version": 1, "bogus": NaN'
            ),
        }
        for name, raw in raw_cases.items():
            with self.subTest(name=name):
                (self.case_dir / "TH-01.json").write_text(raw, encoding="utf-8")
                self.assert_rejected(self.run_validator())

    def test_case_specific_types_are_exact(self):
        mutations = [
            ("TH-01", lambda d: d["reference"].update(datasets="abc")),
            ("TH-01", lambda d: d["reference"].update(datasets=[1, 2, 3])),
            (
                "TH-01",
                lambda d: d["physics"].update(re_tau_targets=[180.0, 395.0, 590.0]),
            ),
            ("TH-01", lambda d: d["physics"].update(forcing=["constant mass flux"])),
            (
                "TH-01",
                lambda d: d["reference"].update(
                    data_contents=d["reference"]["data_contents"]
                    + ["mean profiles", "bogus"]
                ),
            ),
            (
                "TH-03",
                lambda d: d["physics"]["flow"].update(reynolds_step=37500.0),
            ),
            (
                "TH-03",
                lambda d: d["physics"]["flow"].update(velocity_reference_m_s="44.2"),
            ),
            (
                "TH-03",
                lambda d: d["physics"]["flow"].update(kinematic_viscosity_m2_s=0),
            ),
            (
                "TH-07",
                lambda d: d["physics"]["dimensionless"].update(
                    grashof_cases=[0.0, 640000.0, 950000.0, 1600000.0]
                ),
            ),
            (
                "TH-07",
                lambda d: d["physics"]["dimensionless"].update(
                    richardson_cases=[
                        str(value)
                        for value in d["physics"]["dimensionless"]["richardson_cases"]
                    ]
                ),
            ),
            (
                "TH-07",
                lambda d: d["reference_targets"]["wall_shear_stress_mean"][
                    "Gr_6.4e5"
                ].update(heated="0.0047"),
            ),
            ("TH-07", lambda d: d.update(qoi={})),
            (
                "TH-08",
                lambda d: d["physics"]["inlets"]["main_cold"].update(diameter_m=0),
            ),
            (
                "TH-08",
                lambda d: d["physics"]["inlets"]["branch_hot"].update(
                    temperature_C="37"
                ),
            ),
        ]
        for index, (case_id, mutate) in enumerate(mutations):
            with self.subTest(index=index, case_id=case_id):
                self.assert_rejected(self.run_mutated(case_id, mutate))

    def test_unreadable_contract_fails_closed(self):
        contract = self.case_dir / "TH-01.json"
        contract.unlink()
        os.mkfifo(contract)
        self.assert_rejected(self.run_validator())


if __name__ == "__main__":
    unittest.main()
