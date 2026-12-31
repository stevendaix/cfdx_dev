"""Hostile #461 maturity-audit inputs must fail closed, never crash or PASS."""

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
SCRIPT = ROOT / "scripts/validate_numerical_maturity_audit.py"
PACKAGES_PATH = ROOT / "docs/validation/NUMERICAL_METHOD_MATURITY_AUDIT.json"
REQUIREMENTS_PATH = ROOT / "docs/validation/NUMERICAL_METHOD_REQUIREMENTS_AUDIT.json"
PACKAGES = json.loads(PACKAGES_PATH.read_text(encoding="utf-8"))
REQUIREMENTS = json.loads(REQUIREMENTS_PATH.read_text(encoding="utf-8"))


class ValidateNumericalMaturityAuditTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.base = Path(self.tmp.name)

    def run_validator(self, payload=None, raw=None, target=None, args=None):
        if args is None:
            if target is None:
                target = self.base / "audit.json"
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
        self.assertNotIn("Traceback", result.stderr)

    @staticmethod
    def mutated(source, mutate):
        data = copy.deepcopy(source)
        mutate(data)
        return data

    def test_real_audits_pass_together(self):
        result = self.run_validator(args=[str(PACKAGES_PATH), str(REQUIREMENTS_PATH)])
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        self.assertIn("17 packages", result.stdout)
        self.assertIn("140 requirements", result.stdout)

    def test_no_argument_is_usage_error(self):
        result = self.run_validator(args=[])
        self.assertEqual(result.returncode, 2)
        self.assertNotIn("Traceback", result.stderr)

    def test_both_schemas_in_one_file_are_rejected(self):
        # Previously 'packages' shadowed 'requirements', so a bogus
        # requirements section was never validated at all.
        def add_requirements(data):
            data["requirements"] = [
                {
                    "package_id": "XX",
                    "requirement": "r",
                    "status": "qualified",
                    "evidence": [],
                }
            ]

        result = self.run_validator(self.mutated(PACKAGES, add_requirements))
        self.assert_rejected(result)

    def test_promoted_status_needs_real_in_repo_evidence(self):
        for evidence in ([""], ["/etc/hostname"], ["../.."], ["."], ["docs"]):
            with self.subTest(evidence=evidence):

                def promote(data, evidence=evidence):
                    data["packages"][0]["status"] = "qualified"
                    data["packages"][0]["evidence"] = evidence

                result = self.run_validator(self.mutated(PACKAGES, promote))
                self.assert_rejected(result)

    def test_dangling_evidence_is_rejected_without_hostile_echo(self):
        def dangle(data):
            data["packages"][0]["evidence"] = ["docs/no-such-file-461.md"]

        result = self.run_validator(self.mutated(PACKAGES, dangle))
        self.assert_rejected(result)
        self.assertIn("N1", result.stderr)

    def test_issue_must_be_exact_int_461(self):
        for issue in (461.0, "461", True, 462):
            with self.subTest(issue=issue):
                result = self.run_validator(
                    self.mutated(PACKAGES, lambda d, issue=issue: d.update(issue=issue))
                )
                self.assert_rejected(result)

    def test_duplicate_keys_and_constants_are_rejected(self):
        raw = (
            '{"issue": 999, "issue": 461, "packages": '
            + json.dumps(PACKAGES["packages"])
            + "}"
        )
        self.assert_rejected(self.run_validator(raw=raw))
        raw = json.dumps(PACKAGES)[:-1] + ', "extra": NaN}'
        self.assert_rejected(self.run_validator(raw=raw))

    def test_malformed_inputs_fail_without_traceback(self):
        for raw in ("[1, 2]", "{bad json", '"text"', "461"):
            with self.subTest(raw=raw):
                self.assert_rejected(self.run_validator(raw=raw))
        missing = self.base / "absent.json"
        self.assert_rejected(self.run_validator(target=missing))

    def test_non_object_items_and_bad_field_types_are_rejected(self):
        mutations = [
            lambda d: d["packages"].__setitem__(0, "oops"),
            lambda d: d["packages"][0].update(id=["N1"]),
            lambda d: d["packages"][0].update(name=42),
            lambda d: d["packages"][0].update(gaps=[123, None]),
            lambda d: d["packages"][0].update(status="bogus\x1b[31mEVIL"),
            lambda d: d["packages"][0].update(evidence="README.md"),
            lambda d: d["packages"][0].update(
                evidence=d["packages"][0]["evidence"][:1] * 2
            ),
            lambda d: d["packages"][0].update(unexpected="x"),
            lambda d: d.update(unexpected="x"),
        ]
        for mutate in mutations:
            with self.subTest(mutate=mutate):
                result = self.run_validator(self.mutated(PACKAGES, mutate))
                self.assert_rejected(result)
                self.assertNotIn("EVIL", result.stdout + result.stderr)

    def test_requirement_field_types_are_rejected(self):
        mutations = [
            lambda d: d["requirements"][0].update(requirement=42),
            lambda d: d["requirements"][0].update(package_id=["N1"]),
            lambda d: d["requirements"][0].update(note=42),
            lambda d: d["requirements"].append(copy.deepcopy(d["requirements"][0])),
        ]
        for mutate in mutations:
            with self.subTest(mutate=mutate):
                result = self.run_validator(self.mutated(REQUIREMENTS, mutate))
                self.assert_rejected(result)

    def test_fifo_and_oversized_inputs_do_not_block_or_pass(self):
        fifo = self.base / "audit.fifo"
        os.mkfifo(fifo)
        self.assert_rejected(self.run_validator(target=fifo))
        big = self.base / "big.json"
        big.write_bytes(b" " * (1024 * 1024 + 1))
        self.assert_rejected(self.run_validator(target=big))

    def test_deeply_nested_json_is_rejected(self):
        raw = '{"issue": 461, "packages": [], "x": ' + "[" * 200 + "]" * 200 + "}"
        self.assert_rejected(self.run_validator(raw=raw))


if __name__ == "__main__":
    unittest.main()
