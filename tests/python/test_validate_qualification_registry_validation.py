"""Hostile registry inputs must fail closed, never crash or become PASS."""

from __future__ import annotations

import copy
import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SCRIPT = ROOT / "scripts/validate_qualification_registry.py"
REGISTRY = json.loads(
    (ROOT / "docs/validation/CFDX_QUALIFICATION_REGISTRY.json").read_text(
        encoding="utf-8"
    )
)


class ValidateQualificationRegistryTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.base = Path(self.tmp.name)

    def run_validator(self, payload=None, raw=None, target=None):
        if target is None:
            target = self.base / "registry.json"
            target.write_text(
                raw if raw is not None else json.dumps(payload), encoding="utf-8"
            )
        return subprocess.run(
            [sys.executable, str(SCRIPT), str(target)],
            capture_output=True,
            text=True,
            timeout=30,
            check=False,
        )

    def assert_rejected(self, result):
        self.assertNotEqual(result.returncode, 0, result.stdout + result.stderr)
        self.assertIn("CFDX_QUALIFICATION_REGISTRY: FAIL", result.stdout)
        self.assertNotIn("Traceback", result.stderr)
        self.assertNotIn("id=FAKE", result.stdout)

    def mutated(self, mutate):
        registry = copy.deepcopy(REGISTRY)
        mutate(registry)
        return registry

    def test_real_registry_passes(self):
        result = self.run_validator(
            target=ROOT / "docs/validation/CFDX_QUALIFICATION_REGISTRY.json"
        )
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        self.assertIn("CFDX_QUALIFICATION_REGISTRY: PASS cases=25", result.stdout)

    def test_missing_identity_fields_fail_without_pass_banner_or_crash(self):
        for field in ("id", "domain", "case", "status"):
            with self.subTest(field=field):
                registry = self.mutated(lambda r, f=field: r["cases"][0].pop(f))
                result = self.run_validator(registry)
                self.assert_rejected(result)
                self.assertNotIn(": PASS", result.stdout)

    def test_registry_contract_matches_center_reader(self):
        mutations = [
            lambda r: r.pop("campaign"),
            lambda r: r.pop("status_policy"),
            lambda r: r["status_policy"].pop("PASS"),
            lambda r: r.update(required_fields=["reference", "extra_required"]),
            lambda r: r.update(required_fields=r["required_fields"] * 2),
            lambda r: r["cases"][0].update(id=" lam "),
            lambda r: r["cases"][0].update(id=["LAM-COUETTE"]),
            lambda r: r["cases"].__setitem__(0, "not-a-case"),
            lambda r: r["cases"][1].update(id=r["cases"][0]["id"]),
        ]
        for index, mutate in enumerate(mutations):
            with self.subTest(mutation=index):
                self.assert_rejected(self.run_validator(self.mutated(mutate)))

    def test_required_fields_must_be_nonempty_bounded_clean_strings(self):
        for value in ([], {}, 0, False, "   ", "x" * 8193, "bad\x1b[31m", "a\u202eb"):
            with self.subTest(value=repr(value)[:30]):
                registry = self.mutated(
                    lambda r, v=value: r["cases"][0].update(error=v)
                )
                self.assert_rejected(self.run_validator(registry))

    def test_pass_declaration_is_scoped_to_regression_status(self):
        def mutate(registry):
            case = registry["cases"][0]
            for key in list(case):
                if key not in ("id", "domain", "case", "status"):
                    case[key] = "declared"
            case["reference"] = "regression PASS mentioned elsewhere"
            case["regression_status"] = "declared"

        self.assert_rejected(self.run_validator(self.mutated(mutate)))

    def test_emitted_identity_cannot_inject_log_lines(self):
        registry = self.mutated(
            lambda r: r["cases"][0].update(
                domain="X\nQUALIFICATION_CASE id=FAKE domain=X status=PASS"
            )
        )
        self.assert_rejected(self.run_validator(registry))
        registry = self.mutated(
            lambda r: r["cases"][0].update(domain="\x1b[31mEVIL\u202e" + "A" * 100_000)
        )
        result = self.run_validator(registry)
        self.assert_rejected(result)
        self.assertLess(len(result.stdout), 4096)

    def test_strict_bounded_json_and_input_file(self):
        raw_cases = [
            "[]",
            "{",
            json.dumps(REGISTRY).replace(
                '"status": "PASS"', '"status": "BLOCKED", "status": "PASS"', 1
            ),
            json.dumps(REGISTRY).replace('"error":', '"error": NaN, "unused":', 1),
            '{"schema_version":"1.0","cases":' + "[" * 100_000 + "]" * 100_000 + "}",
            json.dumps(REGISTRY) + " " * (4 * 1024 * 1024),
        ]
        for index, raw in enumerate(raw_cases):
            with self.subTest(raw=index):
                self.assert_rejected(self.run_validator(raw=raw))
        self.assert_rejected(self.run_validator(target=self.base / "missing.json"))
        self.assert_rejected(self.run_validator(target=self.base))
        self.assert_rejected(self.run_validator(target=Path("")))

    def test_case_count_is_bounded(self):
        def mutate(registry):
            cases = []
            for index in range(5001):
                case = copy.deepcopy(registry["cases"][0])
                case["id"] = f"CASE-{index}"
                cases.append(case)
            registry["cases"] = cases

        self.assert_rejected(self.run_validator(self.mutated(mutate)))


if __name__ == "__main__":
    unittest.main()
