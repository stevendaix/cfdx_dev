"""Fail-closed validation regressions for scripts/ci/verify_shards.py."""

from __future__ import annotations

import importlib.util
import json
import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SCRIPT = ROOT / "scripts/ci/verify_shards.py"
SPEC = importlib.util.spec_from_file_location("verify_shards_validation", SCRIPT)
assert SPEC and SPEC.loader
MODULE = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(MODULE)

COST_POLICY = (
    "observed CTestCostData when present, otherwise TIMEOUT upper bound / "
    "180s heuristic; not a runtime estimate"
)


def plan() -> dict:
    return {
        "suite_label": "long",
        "total_selected": 3,
        "number_of_lanes": 2,
        "cost_policy": COST_POLICY,
        "lanes": [
            {"index": 0, "test_count": 2, "planning_weight": 2.0, "tests": ["a", "b"]},
            {"index": 1, "test_count": 1, "planning_weight": 1.0, "tests": ["c"]},
        ],
    }


def evidence(root: Path) -> Path:
    payload = plan()
    for shard, names in enumerate((["a", "b"], ["c"])):
        sub = root / f"cfdx-total-validation-long-evidence-{shard}" / "build-validation"
        (sub / "ci-shards").mkdir(parents=True)
        (sub / "ci-shards/long-manifest.json").write_text(
            json.dumps(payload, indent=2) + "\n", encoding="utf-8"
        )
        (sub / f"ci-shards/long-shard-{shard}.txt").write_text(
            "\n".join(names) + "\n", encoding="utf-8"
        )
        cases = "".join(
            f'<testcase name="{name}" status="run" time="1.0"/>' for name in names
        )
        (sub / f"ctest-long-{shard}.xml").write_text(
            f'<testsuite tests="{len(names)}">{cases}</testsuite>', encoding="utf-8"
        )
    return root


def shard_file(root: Path, shard: int, name: str) -> Path:
    return next((root / f"cfdx-total-validation-long-evidence-{shard}").rglob(name))


def rewrite_plan(root: Path, mutate, shard: int = 0, both: bool = True) -> None:
    shards = (0, 1) if both else (shard,)
    for index in shards:
        path = shard_file(root, index, "long-manifest.json")
        payload = json.loads(path.read_text(encoding="utf-8"))
        mutate(payload)
        path.write_text(json.dumps(payload), encoding="utf-8")


class VerifyShardsValidationTests(unittest.TestCase):
    def assert_rejected(self, root: Path, label: object = "long", lanes: object = 2):
        with self.assertRaises(ValueError):
            MODULE.verify(root, label, lanes)

    def test_producer_form_passes(self):
        with tempfile.TemporaryDirectory() as tmp:
            summary = MODULE.verify(evidence(Path(tmp)), "long", 2)
            self.assertEqual(summary["long_tests_completed"], 3)
            self.assertEqual(summary["fixture_or_auxiliary_tests"], [])

    def test_argument_types_and_label_rejected(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = evidence(Path(tmp))
            for label, lanes in [
                ("long", True),
                ("long", 2.0),
                ("long", 0),
                ("long", 1025),
                ("", 2),
                ("../long", 2),
                ("long*", 2),
                ("long shard", 2),
                (None, 2),
            ]:
                with self.subTest(label=label, lanes=lanes):
                    self.assert_rejected(root, label, lanes)

    def test_plan_schema_rejected(self):
        mutations = {
            "extra field": lambda p: p.update(extra=1),
            "missing cost policy": lambda p: p.pop("cost_policy"),
            "float total": lambda p: p.update(total_selected=3.0),
            "bool lanes": lambda p: p.update(number_of_lanes=True),
            "extra empty lane": lambda p: p["lanes"].append(
                {"index": 2, "test_count": 0, "planning_weight": 0.0, "tests": []}
            ),
            "empty lane": lambda p: (
                p["lanes"][1].update(test_count=0, tests=[]),
                p.update(total_selected=2),
            ),
            "unsorted tests": lambda p: p["lanes"][0].update(tests=["b", "a"]),
            "duplicate test": lambda p: p["lanes"][1].update(tests=["a"]),
            "float index": lambda p: p["lanes"][0].update(index=0.0),
            "float count": lambda p: p["lanes"][0].update(test_count=2.0),
            "negative weight": lambda p: p["lanes"][0].update(planning_weight=-1),
            "huge weight": lambda p: p["lanes"][0].update(planning_weight=604801),
            "extra lane field": lambda p: p["lanes"][0].update(extra=1),
            "blank test name": lambda p: p["lanes"][1].update(tests=[" c"]),
            "tests not list": lambda p: p["lanes"][0].update(tests="ab"),
        }
        for name, mutate in mutations.items():
            with self.subTest(name=name), tempfile.TemporaryDirectory() as tmp:
                root = evidence(Path(tmp))
                rewrite_plan(root, mutate)
                # Keep shard txt/xml consistent where the mutation is only
                # about plan shape; rejection must come from the plan itself.
                self.assert_rejected(root)

    def test_plan_not_object_and_duplicate_keys_and_nan_rejected(self):
        for raw in ("[]", "null", '"long"'):
            with self.subTest(raw=raw), tempfile.TemporaryDirectory() as tmp:
                root = evidence(Path(tmp))
                for shard in (0, 1):
                    shard_file(root, shard, "long-manifest.json").write_text(raw)
                self.assert_rejected(root)
        with tempfile.TemporaryDirectory() as tmp:
            root = evidence(Path(tmp))
            for shard in (0, 1):
                path = shard_file(root, shard, "long-manifest.json")
                text = path.read_text(encoding="utf-8")
                path.write_text(
                    text.replace(
                        '"total_selected": 3',
                        '"total_selected": 999, "total_selected": 3',
                    ),
                    encoding="utf-8",
                )
            self.assert_rejected(root)
        with tempfile.TemporaryDirectory() as tmp:
            root = evidence(Path(tmp))
            rewrite_plan(
                root, lambda p: p["lanes"][0].update(planning_weight=float("nan"))
            )
            self.assert_rejected(root)

    def test_shard_txt_must_be_producer_form(self):
        for raw in ("a\nb", "a\r\nb\r\n", "a\nb\n\n", "b\na\n"):
            with self.subTest(raw=raw), tempfile.TemporaryDirectory() as tmp:
                root = evidence(Path(tmp))
                shard_file(root, 0, "long-shard-0.txt").write_text(raw)
                self.assert_rejected(root)

    def test_junit_must_be_ctest_form(self):
        variants = {
            "wrong root": '<testsuites tests="2"><testcase name="a" time="1"/><testcase name="b" time="1"/></testsuites>',
            "nested testcase": '<testsuite tests="2"><testcase name="a" time="1"><system-out><testcase name="b" time="1"/></system-out></testcase></testsuite>',
            "nested failure": '<testsuite tests="2"><testcase name="a" time="1"><system-out><failure/></system-out></testcase><testcase name="b" time="1"/></testsuite>',
            "unknown child": '<testsuite tests="2"><testcase name="a" time="1"><bogus/></testcase><testcase name="b" time="1"/></testsuite>',
            "declared count": '<testsuite tests="99"><testcase name="a" time="1"/><testcase name="b" time="1"/></testsuite>',
            "missing time": '<testsuite tests="2"><testcase name="a"/><testcase name="b" time="1"/></testsuite>',
            "noncanonical time": '<testsuite tests="2"><testcase name="a" time="+1"/><testcase name="b" time="1"/></testsuite>',
            "underscore time": '<testsuite tests="2"><testcase name="a" time="1_0"/><testcase name="b" time="1"/></testsuite>',
            "huge time": '<testsuite tests="2"><testcase name="a" time="604801"/><testcase name="b" time="1"/></testsuite>',
            "duplicate auxiliary": '<testsuite tests="4"><testcase name="a" time="1"/><testcase name="b" time="1"/><testcase name="fixture" time="1"/><testcase name="fixture" time="1"/></testsuite>',
            "doctype": '<!DOCTYPE testsuite [<!ENTITY x "a">]><testsuite tests="2"><testcase name="&x;" time="1"/><testcase name="b" time="1"/></testsuite>',
            "blank name": '<testsuite tests="3"><testcase name="a" time="1"/><testcase name="b" time="1"/><testcase name=" fixture" time="1"/></testsuite>',
        }
        for name, raw in variants.items():
            with self.subTest(name=name), tempfile.TemporaryDirectory() as tmp:
                root = evidence(Path(tmp))
                shard_file(root, 0, "ctest-long-0.xml").write_text(raw)
                self.assert_rejected(root)

    def test_symlinked_evidence_and_extra_shard_rejected(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = evidence(Path(tmp) / "root")
            outside = Path(tmp) / "outside.json"
            outside.write_text(
                shard_file(root, 0, "long-manifest.json").read_text(encoding="utf-8")
            )
            target = shard_file(root, 0, "long-manifest.json")
            target.unlink()
            target.symlink_to(outside)
            self.assert_rejected(root)
        with tempfile.TemporaryDirectory() as tmp:
            root = evidence(Path(tmp))
            (root / "cfdx-total-validation-long-evidence-2").mkdir()
            self.assert_rejected(root)
        with tempfile.TemporaryDirectory() as tmp:
            base = Path(tmp)
            real = evidence(base / "real")
            link = base / "link"
            link.symlink_to(real, target_is_directory=True)
            self.assert_rejected(link)

    def run_cli(self, *args: str) -> subprocess.CompletedProcess:
        return subprocess.run(
            [sys.executable, str(SCRIPT), *args],
            capture_output=True,
            text=True,
            timeout=15,
            check=False,
        )

    def test_cli_strict_and_output_protected(self):
        with tempfile.TemporaryDirectory() as tmp:
            base = Path(tmp)
            root = evidence(base / "root")
            victim = base / "victim.json"
            victim.write_text("keep\n", encoding="utf-8")
            output_link = base / "out.json"
            output_link.symlink_to(victim)
            fifo = base / "fifo"
            os.mkfifo(fifo)
            manifest = shard_file(root, 0, "long-manifest.json")
            manifest_before = manifest.read_bytes()
            cases = [
                ("--root", str(root), "--lanes", "+2"),
                ("--root", str(root), "--lanes", "02"),
                ("--root", str(root), "--lanes", "1_0"),
                ("--ro", str(root), "--lanes", "2"),
                ("--root", str(root), "--root", str(root), "--lanes", "2"),
                ("--root", "", "--lanes", "2"),
                ("--root", str(root), "--lanes", "2", "--label", "../long"),
                ("--root", str(root), "--lanes", "2", "--output", str(output_link)),
                ("--root", str(root), "--lanes", "2", "--output", str(fifo)),
                ("--root", str(root), "--lanes", "2", "--output", str(manifest)),
                (
                    "--root",
                    str(root),
                    "--lanes",
                    "2",
                    "--output",
                    str(root / "summary.json"),
                ),
            ]
            for args in cases:
                with self.subTest(args=args):
                    result = self.run_cli(*args)
                    self.assertEqual(
                        result.returncode, 2, result.stdout + result.stderr
                    )
                    self.assertNotIn("Traceback", result.stderr)
            self.assertEqual(victim.read_text(encoding="utf-8"), "keep\n")
            self.assertEqual(manifest.read_bytes(), manifest_before)
            self.assertFalse((root / "summary.json").exists())

    def test_cli_nominal_output(self):
        with tempfile.TemporaryDirectory() as tmp:
            base = Path(tmp)
            root = evidence(base / "root")
            output = base / "summary.json"
            result = self.run_cli(
                "--root", str(root), "--lanes", "2", "--output", str(output)
            )
            self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
            self.assertEqual(
                json.loads(output.read_text(encoding="utf-8"))["status"], "PASS"
            )


if __name__ == "__main__":
    unittest.main()
