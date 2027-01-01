"""Fail-closed validation regressions for scripts/ci/qualification.py."""

from __future__ import annotations

import copy
import importlib.util
import json
import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[2]
SPEC = importlib.util.spec_from_file_location(
    "qualification_validation", ROOT / "scripts/ci/qualification.py"
)
assert SPEC and SPEC.loader
Q = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(Q)
CATALOG = Q.read_catalog()
SCRIPT = ROOT / "scripts/ci/qualification.py"


def make(name, **properties):
    return {
        "name": name,
        "properties": [{"name": k, "value": v} for k, v in properties.items()],
    }


def smoke_tests(**overrides):
    tests = [make(n) for n in CATALOG["smoke"]["quick"]]
    for name, props in overrides.items():
        for test in tests:
            if test["name"] == name:
                test["properties"].extend(
                    {"name": k, "value": v} for k, v in props.items()
                )
    return tests


def catalog_doc():
    return json.loads((ROOT / "scripts/ci/qualification_profiles.json").read_text())


class CatalogTests(unittest.TestCase):
    def write(self, directory, payload):
        path = Path(directory) / "catalog.json"
        path.write_text(payload if isinstance(payload, str) else json.dumps(payload))
        return path

    def test_malformed_catalog_shapes_fail_closed(self):
        cases = []
        cases.append([])
        doc = catalog_doc()
        doc["schema"] = True
        cases.append(doc)
        doc = catalog_doc()
        doc["schema"] = 1.0
        cases.append(doc)
        doc = catalog_doc()
        doc["extra"] = 1
        cases.append(doc)
        doc = catalog_doc()
        doc["profiles"] = ["smoke"]
        cases.append(doc)
        doc = catalog_doc()
        doc["profiles"][0]["extra"] = 1
        cases.append(doc)
        doc = catalog_doc()
        del doc["profiles"][0]["quick"]
        cases.append(doc)
        for reserved in ("total", "none"):
            doc = catalog_doc()
            doc["profiles"][0]["id"] = reserved
            doc["profiles"][0]["label"] = f"qualification:{reserved}"
            cases.append(doc)
        doc = catalog_doc()
        doc["profiles"][0]["id"] = "smoke-"
        doc["profiles"][0]["label"] = "qualification:smoke-"
        cases.append(doc)
        for key, value in (
            ("quick", ["test_a\ntest_b"]),
            ("quick", [" test_a"]),
            ("quick", ["-test_a"]),
            ("quick", ["test_a;test_b"]),
            ("quick_targets", ["--parallel"]),
            ("required_extended", [""]),
            ("extended_regex", "^test_a\n"),
            ("extended_regex", "^("),
            ("extended_regex", "test_a"),
        ):
            doc = catalog_doc()
            doc["profiles"][0][key] = value
            cases.append(doc)
        with tempfile.TemporaryDirectory() as tmp:
            for index, payload in enumerate(cases):
                with self.subTest(case=index), self.assertRaises(Q.QualificationError):
                    Q.read_catalog(self.write(tmp, payload))
            dup = '{"schema": 1, "schema": 1, "profiles": []}'
            with self.assertRaises(Q.QualificationError):
                Q.read_catalog(self.write(tmp, dup))
            with self.assertRaises(Q.QualificationError):
                Q.read_catalog(self.write(tmp, '{"schema": NaN, "profiles": []}'))

    def test_catalog_symlink_and_fifo_rejected_without_hanging(self):
        with tempfile.TemporaryDirectory() as tmp:
            target = self.write(tmp, catalog_doc())
            link = Path(tmp) / "link.json"
            link.symlink_to(target)
            with self.assertRaises(Q.QualificationError):
                Q.read_catalog(link)
            fifo = Path(tmp) / "fifo.json"
            os.mkfifo(fifo)
            result = subprocess.run(
                [sys.executable, str(SCRIPT), "--catalog", str(fifo), "list"],
                capture_output=True,
                text=True,
                timeout=10,
                check=False,
            )
            self.assertEqual(result.returncode, 2)
            self.assertNotIn("Traceback", result.stderr)


class ManifestPlanTests(unittest.TestCase):
    def test_malformed_manifest_shapes_fail_closed(self):
        payloads = [
            [],
            {"tests": "smoke"},
            {"tests": ["test_a"]},
            {"tests": [{"name": "test_a\ntest_b"}]},
            {"tests": [{"name": "test_a", "properties": "LABELS"}]},
            {"tests": [{"name": "test_a", "properties": ["LABELS"]}]},
            {"tests": [{"name": "test_a", "properties": [{"name": "LABELS"}]}]},
            {"kind": "other", "tests": [{"name": "test_a"}]},
            {"version": {"major": 2}, "tests": [{"name": "test_a"}]},
        ]
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "manifest.json"
            for index, payload in enumerate(payloads):
                path.write_text(json.dumps(payload))
                with self.subTest(case=index), self.assertRaises(Q.QualificationError):
                    Q.read_manifest(Path(tmp), path)
            path.write_text('{"tests": [{"name": "a", "name": "b"}]}')
            with self.assertRaises(Q.QualificationError):
                Q.read_manifest(Path(tmp), path)
            link = Path(tmp) / "link.json"
            link.symlink_to(path)
            with self.assertRaises(Q.QualificationError):
                Q.read_manifest(Path(tmp), link)

    def test_duplicate_property_cannot_hide_disabled(self):
        tests = smoke_tests()
        tests[0]["properties"] = [
            {"name": "DISABLED", "value": True},
            {"name": "DISABLED", "value": False},
        ]
        with self.assertRaises(Q.QualificationError):
            Q.plan_profile(tests, "smoke", "quick", CATALOG)

    def test_disabled_cmake_boolean_spellings(self):
        first = CATALOG["smoke"]["quick"][0]
        for value in ("true", "TRUE", "Yes", "on", "y", "1", 1, True):
            with self.subTest(value=value), self.assertRaises(Q.QualificationError):
                Q.plan_profile(
                    smoke_tests(**{first: {"DISABLED": value}}),
                    "smoke",
                    "quick",
                    CATALOG,
                )
        for value in ("false", "OFF", "no", "n", "0", "", 0, False, "x-NOTFOUND"):
            with self.subTest(value=value):
                plan = Q.plan_profile(
                    smoke_tests(**{first: {"DISABLED": value}}),
                    "smoke",
                    "quick",
                    CATALOG,
                )
                self.assertEqual(plan["test_count"], len(CATALOG["smoke"]["quick"]))
        for value in ("maybe", ["TRUE"], 2, None):
            with self.subTest(value=value), self.assertRaises(Q.QualificationError):
                Q.plan_profile(
                    smoke_tests(**{first: {"DISABLED": value}}),
                    "smoke",
                    "quick",
                    CATALOG,
                )

    def test_semicolon_label_cannot_hide_long_from_quick(self):
        first = CATALOG["smoke"]["quick"][0]
        with self.assertRaises(Q.QualificationError):
            Q.plan_profile(
                smoke_tests(**{first: {"LABELS": "unit;long"}}),
                "smoke",
                "quick",
                CATALOG,
            )

    def test_duplicate_manifest_names_and_bad_property_values(self):
        tests = smoke_tests()
        tests.append(make(tests[0]["name"]))
        with self.assertRaises(Q.QualificationError):
            Q.plan_profile(tests, "smoke", "quick", CATALOG)
        first = CATALOG["smoke"]["quick"][0]
        for props in (
            {"DEPENDS": [""]},
            {"DEPENDS": ["a\nb"]},
            {"FIXTURES_REQUIRED": [1]},
            {"LABELS": "a;;b"},
        ):
            with self.subTest(props=props), self.assertRaises(Q.QualificationError):
                Q.plan_profile(smoke_tests(**{first: props}), "smoke", "quick", CATALOG)

    def test_self_dependency_and_self_only_fixture_rejected(self):
        first = CATALOG["smoke"]["quick"][0]
        with self.assertRaises(Q.QualificationError):
            Q.plan_profile(
                smoke_tests(**{first: {"DEPENDS": [first]}}), "smoke", "quick", CATALOG
            )
        with self.assertRaises(Q.QualificationError):
            Q.plan_profile(
                smoke_tests(
                    **{
                        first: {
                            "FIXTURES_SETUP": ["mesh"],
                            "FIXTURES_REQUIRED": ["mesh"],
                        }
                    }
                ),
                "smoke",
                "quick",
                CATALOG,
            )

    def test_fixture_cleanup_is_selected_as_prerequisite(self):
        first = CATALOG["smoke"]["quick"][0]
        tests = smoke_tests(**{first: {"FIXTURES_REQUIRED": ["mesh"]}})
        tests += [
            make("mesh_setup", FIXTURES_SETUP=["mesh"]),
            make("mesh_cleanup", FIXTURES_CLEANUP=["mesh"]),
        ]
        plan = Q.plan_profile(tests, "smoke", "quick", CATALOG)
        self.assertEqual(plan["prerequisites"], ["mesh_cleanup", "mesh_setup"])


class ResolveTests(unittest.TestCase):
    def test_malformed_pr_event_is_not_fake_none(self):
        events = [
            {},
            {"pull_request": None},
            {"pull_request": []},
            {"pull_request": {}},
            {"pull_request": {"labels": "qualification:naca"}},
            {"pull_request": {"labels": {"name": "qualification:naca"}}},
            {"pull_request": {"labels": ["qualification:naca"]}},
            {"pull_request": {"labels": [{"name": ["qualification:naca"]}]}},
            {"pull_request": {"labels": [{}]}},
        ]
        for index, event in enumerate(events):
            with self.subTest(case=index), self.assertRaises(Q.QualificationError):
                Q.resolve("pull_request", event, "", "", CATALOG)
        self.assertEqual(
            Q.resolve(
                "pull_request", {"pull_request": {"labels": []}}, "", "", CATALOG
            )[0],
            "none",
        )


class CliTests(unittest.TestCase):
    def run_cli(self, *args, **kwargs):
        return subprocess.run(
            [sys.executable, str(SCRIPT), *args],
            capture_output=True,
            text=True,
            timeout=15,
            check=False,
            **kwargs,
        )

    def test_unknown_profile_extended_build_never_builds_everything(self):
        with tempfile.TemporaryDirectory() as tmp:
            build = Path(tmp)
            (build / "CTestTestfile.cmake").write_text("")
            with patch.object(Q.subprocess, "call", return_value=0) as call:
                code = Q.cli(
                    [
                        "build",
                        "--profile",
                        "bogus",
                        "--scope",
                        "extended",
                        "--build-dir",
                        tmp,
                    ]
                )
            self.assertEqual(code, 2)
            call.assert_not_called()

    def test_cli_strictness(self):
        cases = [
            ["--catalo", str(ROOT / "scripts/ci/qualification_profiles.json"), "list"],
            ["list", "list"],
            ["resolve", "--event-name", "pull_request"],
            [
                "resolve",
                "--event-name",
                "workflow_dispatch",
                "--manual-profile",
                "naca",
                "--manual-profile",
                "smoke",
            ],
            [
                "plan",
                "--profile",
                "smoke",
                "--build-dir",
                "/nonexistent-qual",
                "--manifest",
                str(ROOT / "scripts/ci/qualification_profiles.json"),
                "--parallel",
                "2",
            ],
            [
                "build",
                "--profile",
                "smoke",
                "--build-dir",
                "/nonexistent-qual",
                "--manifest",
                "x.json",
            ],
            [
                "build",
                "--profile",
                "smoke",
                "--build-dir",
                "/nonexistent-qual",
                "--output-dir",
                "out",
            ],
            [
                "run",
                "--profile",
                "smoke",
                "--build-dir",
                "/nonexistent-qual",
                "--manifest",
                "x.json",
            ],
            [
                "build",
                "--profile",
                "smoke",
                "--build-dir",
                "/nonexistent-qual",
                "--parallel",
                "+2",
            ],
            [
                "build",
                "--profile",
                "smoke",
                "--build-dir",
                "/nonexistent-qual",
                "--parallel",
                "02",
            ],
            [
                "build",
                "--profile",
                "smoke",
                "--build-dir",
                "/nonexistent-qual",
                "--parallel",
                "99999",
            ],
        ]
        for args in cases:
            with self.subTest(args=args):
                result = self.run_cli(*args)
                self.assertEqual(result.returncode, 2, result.stdout + result.stderr)
                self.assertNotIn("Traceback", result.stderr)

    def test_run_manifest_rejected_before_any_plan_evidence(self):
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp) / "out"
            manifest = Path(tmp) / "manifest.json"
            manifest.write_text(
                json.dumps({"tests": [{"name": n} for n in CATALOG["smoke"]["quick"]]})
            )
            result = self.run_cli(
                "run",
                "--profile",
                "smoke",
                "--build-dir",
                tmp,
                "--output-dir",
                str(out),
                "--manifest",
                str(manifest),
            )
            self.assertEqual(result.returncode, 2)
            self.assertFalse(out.exists())

    def test_save_plan_rejects_symlink_targets_and_bad_names(self):
        plan = {"selected_tests": ["test_a"], "profile": "smoke"}
        with tempfile.TemporaryDirectory() as tmp:
            victim = Path(tmp) / "victim.txt"
            victim.write_text("keep\n")
            out = Path(tmp) / "out"
            out.mkdir()
            (out / "tests.txt").symlink_to(victim)
            with self.assertRaises(Q.QualificationError):
                Q.save_plan(plan, out)
            self.assertEqual(victim.read_text(), "keep\n")
            link_dir = Path(tmp) / "link-dir"
            link_dir.symlink_to(out, target_is_directory=True)
            with self.assertRaises(Q.QualificationError):
                Q.save_plan(plan, link_dir)
            with self.assertRaises(Q.QualificationError):
                Q.save_plan({"selected_tests": ["a\nb"]}, Path(tmp) / "fresh")

    def test_write_output_rejects_injection_and_symlink(self):
        with tempfile.TemporaryDirectory() as tmp:
            victim = Path(tmp) / "victim"
            victim.write_text("keep\n")
            link = Path(tmp) / "out"
            link.symlink_to(victim)
            with self.assertRaises(Q.QualificationError):
                Q.write_output("naca", "quick", "manual", link)
            with self.assertRaises(Q.QualificationError):
                Q.write_output(
                    "naca\nscope=extended", "quick", "manual", Path(tmp) / "o"
                )
            self.assertEqual(victim.read_text(), "keep\n")

    def test_signal_exit_from_build_is_failure_code_one(self):
        with tempfile.TemporaryDirectory() as tmp:
            (Path(tmp) / "CTestTestfile.cmake").write_text("")
            with patch.object(Q.subprocess, "call", return_value=-9):
                code = Q.cli(
                    [
                        "build",
                        "--profile",
                        "smoke",
                        "--scope",
                        "extended",
                        "--build-dir",
                        tmp,
                    ]
                )
            self.assertEqual(code, 1)

    def test_catalog_copy_is_not_mutated_by_plan(self):
        catalog = copy.deepcopy(CATALOG)
        Q.plan_profile(smoke_tests(), "smoke", "extended", catalog)
        self.assertEqual(catalog, CATALOG)


if __name__ == "__main__":
    unittest.main()
