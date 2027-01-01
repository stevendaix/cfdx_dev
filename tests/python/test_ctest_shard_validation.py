"""Fail-closed validation regressions for scripts/ci/ctest_shard.py."""

from __future__ import annotations

import importlib.util
import json
import os
import subprocess
import sys
import tempfile
import time
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SCRIPT = ROOT / "scripts/ci/ctest_shard.py"
SPEC = importlib.util.spec_from_file_location("ctest_shard_validation", SCRIPT)
assert SPEC and SPEC.loader
MODULE = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(MODULE)


def fake(name, labels="long", **props):
    return {
        "name": name,
        "command": [str(name)],
        "properties": [
            {"name": "LABELS", "value": labels.split(";")},
            *({"name": k, "value": v} for k, v in props.items()),
        ],
    }


def manifest(tests):
    return json.dumps(
        {"kind": "ctestInfo", "version": {"major": 1, "minor": 0}, "tests": tests}
    )


class CTestShardValidationTests(unittest.TestCase):
    def make_build(self, td: Path, payload: str) -> tuple[Path, dict]:
        build = td / "build"
        build.mkdir()
        (build / "CTestTestfile.cmake").write_text("# probe\n", encoding="utf-8")
        payload_file = td / "manifest.json"
        payload_file.write_text(payload, encoding="utf-8")
        bindir = td / "bin"
        bindir.mkdir()
        ctest = bindir / "ctest"
        ctest.write_text('#!/bin/sh\ncat "$FAKE_CTEST_MANIFEST"\n', encoding="utf-8")
        ctest.chmod(0o755)
        env = {
            **os.environ,
            "PATH": f"{bindir}{os.pathsep}{os.environ['PATH']}",
            "FAKE_CTEST_MANIFEST": str(payload_file),
        }
        return build, env

    def run_cli(self, args, env=None, cwd=None):
        return subprocess.run(
            [sys.executable, str(SCRIPT), *args],
            text=True,
            capture_output=True,
            timeout=15,
            env=env,
            cwd=cwd,
            check=False,
        )

    def test_nominal_cli_and_rerun(self):
        tests = [fake(f"test_{i}", TIMEOUT=60 * i) for i in range(1, 5)]
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            build, env = self.make_build(root, manifest(tests))
            cost = root / "CTestCostData.txt"
            cost.write_text("test_1 2 3.5\n---\n", encoding="utf-8")
            out = root / "shards"
            args = [
                "--build-dir",
                str(build),
                "--label",
                "long",
                "--lanes",
                "2",
                "--output-dir",
                str(out),
                "--required-test",
                "test_1",
                "--cost-data",
                str(cost),
            ]
            for _ in range(2):  # rerun into the same directory stays allowed
                result = self.run_cli(args, env=env)
                self.assertEqual(result.returncode, 0, result.stderr)
            plan = json.loads((out / "long-manifest.json").read_text())
            assigned = [n for lane in plan["lanes"] for n in lane["tests"]]
            self.assertCountEqual(assigned, [f"test_{i}" for i in range(1, 5)])

    def test_cli_rejects_abbreviations_duplicates_and_noncanonical(self):
        tests = [fake("a"), fake("b")]
        bad_arg_sets = [
            ["--lab", "long"],
            ["--label", "long", "--label", "long"],
            ["--lanes", "2", "--lanes", "2"],
            ["--lanes", "+2"],
            ["--lanes", "02"],
            ["--lanes", "2_0"],
            ["--lanes", " 2"],
            ["--build-dir", ""],
            ["--output-dir", ""],
            ["--required-test", "a", "--required-test", "a"],
            ["--required-test", ""],
            ["--cost-data", "/tmp/nope", "--cost-data", "/tmp/nope2"],
        ]
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            build, env = self.make_build(root, manifest(tests))
            base = [
                "--build-dir",
                str(build),
                "--label",
                "long",
                "--lanes",
                "2",
                "--output-dir",
                str(root / "out"),
            ]
            for extra in bad_arg_sets:
                with self.subTest(extra=extra):
                    args = list(base)
                    # Replace the option under test when it is already in base.
                    option = extra[0]
                    if option in args:
                        index = args.index(option)
                        args = args[:index] + args[index + 2 :]
                    result = self.run_cli(args + extra, env=env, cwd=root)
                    self.assertEqual(result.returncode, 2, result.stdout)
                    self.assertNotIn("Traceback", result.stderr)
                    self.assertNotIn("planning FAILED", result.stderr)

    def test_build_plan_rejects_malformed_manifest_shapes(self):
        cases = {
            "tests not list": ({"a": 1}, {}),
            "test not dict": (["a", fake("b")], {}),
            "empty name": ([fake(""), fake("b")], {}),
            "newline name": ([fake("a\nb"), fake("b")], {}),
            "int name": ([fake(3), fake("b")], {}),
            "duplicate names": ([fake("a"), fake("a")], {}),
            "properties not list": (
                [{"name": "a", "properties": "LABELS"}, fake("b")],
                {},
            ),
            "property missing value": (
                [
                    {
                        "name": "a",
                        "properties": [
                            {"name": "LABELS", "value": ["long"]},
                            {"name": "TIMEOUT"},
                        ],
                    },
                    fake("b"),
                ],
                {},
            ),
            "duplicate property": (
                [
                    {
                        "name": "a",
                        "properties": [
                            {"name": "LABELS", "value": ["long"]},
                            {"name": "LABELS", "value": ["unit"]},
                        ],
                    },
                    fake("b"),
                    fake("c"),
                ],
                {},
            ),
            "labels non-string member": (
                [
                    {"name": "a", "properties": [{"name": "LABELS", "value": [None]}]},
                    fake("b"),
                    fake("c"),
                ],
                {},
            ),
            "labels empty member": (
                [
                    {"name": "a", "properties": [{"name": "LABELS", "value": [""]}]},
                    fake("b"),
                    fake("c"),
                ],
                {},
            ),
            "disabled yes": ([fake("a", DISABLED="YES"), fake("b")], {}),
            "disabled y": ([fake("a", DISABLED="y"), fake("b")], {}),
            "disabled invalid": ([fake("a", DISABLED="maybe"), fake("b")], {}),
            "disabled int 2": ([fake("a", DISABLED=2), fake("b")], {}),
            "timeout bool": ([fake("a", TIMEOUT=True), fake("b")], {}),
            "timeout negative": ([fake("a", TIMEOUT=-5), fake("b")], {}),
            "timeout huge": ([fake("a", TIMEOUT=1e308), fake("b", TIMEOUT=1e308)], {}),
            "timeout string": ([fake("a", TIMEOUT="60"), fake("b")], {}),
            "depends empty member": ([fake("a", DEPENDS=[""]), fake("b")], {}),
            "fixture without producer": (
                [fake("a", FIXTURES_REQUIRED=["gen"]), fake("b")],
                {},
            ),
            "fixture producer disabled": (
                [
                    fake("setup", "mesh", FIXTURES_SETUP=["gen"], DISABLED=True),
                    fake("a", DEPENDS=["setup"], FIXTURES_REQUIRED=["gen"]),
                    fake("b"),
                ],
                {},
            ),
            "lanes bool": ([fake("a"), fake("b")], {"lanes": True}),
            "lanes float": ([fake("a"), fake("b")], {"lanes": 2.0}),
            "required duplicate": (
                [fake("a"), fake("b")],
                {"required_tests": ("a", "a")},
            ),
            "measured cost inf": (
                [fake("a"), fake("b")],
                {"measured_costs": {"a": float("inf")}},
            ),
            "measured cost huge": (
                [fake("a"), fake("b")],
                {"measured_costs": {"a": 1e308, "b": 1e308}},
            ),
        }
        for label, (tests, kwargs) in cases.items():
            with self.subTest(label=label):
                lanes = kwargs.pop("lanes", 2)
                with self.assertRaises(ValueError):
                    MODULE.build_plan(tests, "long", lanes, **kwargs)

    def test_cost_data_strict(self):
        bad = {
            "duplicate": "a 1 1\na 1 2\n---\n",
            "extra field": "a 1 1 extra\n---\n",
            "bad count": "a x 1\n---\n",
            "zero count": "a 0 1\n---\n",
            "nan elapsed": "a 1 nan\n---\n",
            "negative elapsed": "a 1 -1\n---\n",
            "huge elapsed": "a 1 1e308\n---\n",
            "underscore elapsed": "a 1 1_0\n---\n",
            "blank line": "a 1 1\n\n---\n",
            "empty file": "",
            "bad separator": "a 1 1\n----\n",
        }
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            for label, text in bad.items():
                with self.subTest(label=label):
                    path = root / "cost.txt"
                    path.write_text(text, encoding="utf-8")
                    with self.assertRaises((ValueError, OSError)):
                        MODULE.costs_from_ctest(path)
            with self.assertRaises((ValueError, OSError)):
                MODULE.costs_from_ctest(root / "missing.txt")
            with self.assertRaises((ValueError, OSError)):
                MODULE.costs_from_ctest(root)  # directory
            target = root / "real.txt"
            target.write_text("a 1 1\n---\n", encoding="utf-8")
            link = root / "link.txt"
            link.symlink_to(target)
            with self.assertRaises((ValueError, OSError)):
                MODULE.costs_from_ctest(link)
            self.assertEqual(MODULE.costs_from_ctest(None), {})
            self.assertEqual(MODULE.costs_from_ctest(target), {"a": 1.0})

    def test_cost_data_fifo_does_not_block(self):
        tests = [fake("a"), fake("b")]
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            build, env = self.make_build(root, manifest(tests))
            fifo = root / "cost.fifo"
            os.mkfifo(fifo)
            try:
                result = subprocess.run(
                    [
                        sys.executable,
                        str(SCRIPT),
                        "--build-dir",
                        str(build),
                        "--lanes",
                        "2",
                        "--output-dir",
                        str(root / "out"),
                        "--cost-data",
                        str(fifo),
                    ],
                    text=True,
                    capture_output=True,
                    timeout=5,
                    env=env,
                    check=False,
                )
            except subprocess.TimeoutExpired:
                self.fail("FIFO cost-data blocked the planner")
            self.assertEqual(result.returncode, 2)
            self.assertNotIn("Traceback", result.stderr)

    def test_write_plan_refuses_symlink_and_stale_shards(self):
        plan = MODULE.build_plan([fake("a"), fake("b")], "long", 2)
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            out = root / "out"
            out.mkdir()
            victim = root / "victim"
            victim.write_text("keep\n", encoding="utf-8")
            (out / "long-shard-0.txt").symlink_to(victim)
            with self.assertRaises((ValueError, OSError)):
                MODULE.write_plan(plan, out)
            self.assertEqual(victim.read_text(), "keep\n")
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            out = root / "out"
            out.mkdir()
            (out / "long-shard-9.txt").write_text("stale\n", encoding="utf-8")
            with self.assertRaises((ValueError, OSError)):
                MODULE.write_plan(plan, out)
            self.assertFalse((out / "long-manifest.json").exists())
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            real = root / "real"
            real.mkdir()
            link = root / "link"
            link.symlink_to(real, target_is_directory=True)
            with self.assertRaises((ValueError, OSError)):
                MODULE.write_plan(plan, link)

    def test_load_manifest_rejects_malformed_ctest_output(self):
        payloads = {
            "not json": "nope",
            "duplicate keys": '{"tests": [], "tests": []}',
            "tests not list": '{"tests": {"a": 1}}',
            "nan timeout": manifest([fake("a", TIMEOUT=float("nan")), fake("b")]),
            "missing tests": '{"kind": "ctestInfo"}',
        }
        for label, payload in payloads.items():
            with self.subTest(label=label), tempfile.TemporaryDirectory() as td:
                build, env = self.make_build(Path(td), payload)
                old = os.environ.get("PATH")
                os.environ["PATH"] = env["PATH"]
                os.environ["FAKE_CTEST_MANIFEST"] = env["FAKE_CTEST_MANIFEST"]
                try:
                    with self.assertRaises((ValueError, OSError)):
                        MODULE.load_manifest(build)
                finally:
                    if old is not None:
                        os.environ["PATH"] = old

    def test_load_manifest_timeout_and_size_cap(self):
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            build = root / "build"
            build.mkdir()
            (build / "CTestTestfile.cmake").write_text("# probe\n", encoding="utf-8")
            bindir = root / "bin"
            bindir.mkdir()
            ctest = bindir / "ctest"
            ctest.write_text("#!/bin/sh\nsleep 30\n", encoding="utf-8")
            ctest.chmod(0o755)
            old_path = os.environ["PATH"]
            os.environ["PATH"] = f"{bindir}{os.pathsep}{old_path}"
            old_timeout = getattr(MODULE, "CTEST_TIMEOUT_SECONDS", None)
            MODULE.CTEST_TIMEOUT_SECONDS = 0.2
            started = time.monotonic()
            try:
                with self.assertRaises((ValueError, OSError)):
                    MODULE.load_manifest(build)
                self.assertLess(time.monotonic() - started, 10)
            finally:
                os.environ["PATH"] = old_path
                if old_timeout is not None:
                    MODULE.CTEST_TIMEOUT_SECONDS = old_timeout


if __name__ == "__main__":
    unittest.main()
