"""Local preflight contract tests, without the CFDX native build."""

import json
import os
import py_compile
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

from local_ci import execute, native_evidence, plan

SCRIPT = Path(__file__).with_name("local_ci.py")


class LocalCITests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name) / "repo"
        self.root.mkdir()
        self.work = Path(self.temp.name) / "work"
        self.git("init", "-q")
        self.git("config", "user.name", "CI test")
        self.git("config", "user.email", "ci@example.invalid")
        (self.root / ".gitignore").write_text("__pycache__/\n")
        self.git("add", ".")
        self.git("commit", "-qm", "fixture")

    def git(self, *args):
        subprocess.run(["git", "-C", str(self.root), *args], check=True)

    def run_ci(self, *args):
        return subprocess.run(
            [
                sys.executable,
                str(SCRIPT),
                "knowledge",
                "--root",
                str(self.root),
                "--base",
                "HEAD",
                "--work-dir",
                str(self.work),
                *args,
            ],
            capture_output=True,
            text=True,
            check=False,
        )

    def add_test(self, passes):
        path = self.root / "tools/knowledge/test_sample.py"
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(
            "import unittest\nclass Test(unittest.TestCase):\n"
            f"    def test_one(self): self.assertTrue({passes})\n"
        )
        self.git("add", ".")
        self.git("commit", "-qm", "test fixture")

    def test_native_evidence_counts_only_executed_passes(self):
        path = self.work / "ctest.xml"
        self.assertIn("error", native_evidence(path))
        self.work.mkdir()
        path.write_text("<broken")
        self.assertIn("error", native_evidence(path))
        skipped = (
            '<testcase name="a" status="notrun"><skipped/></testcase>'
            '<testcase name="b" status="disabled"/>'
        )
        path.write_text(f"<testsuite>{skipped}</testsuite>")
        self.assertEqual(
            native_evidence(path), {"passed": 0, "skipped": 2, "invalid": 0}
        )
        status = (
            '<testcase name="c" status="run"/>'
            '<testcase name="d" status="run"><failure/></testcase>'
            '<testcase name="e" status="unknown"/>'
        )
        path.write_text(
            f"<testsuites><testsuite>{skipped}{status}</testsuite></testsuites>"
        )
        self.assertEqual(
            native_evidence(path), {"passed": 1, "skipped": 2, "invalid": 2}
        )

    def test_plan_is_not_evidence(self):
        self.add_test(True)
        result = self.run_ci("--plan")
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(json.loads(result.stdout)["status"], "PLAN_ONLY")
        self.assertFalse(self.work.exists())

    def test_real_test_pass_and_fail(self):
        for passes in (True, False):
            with self.subTest(passes=passes):
                self.add_test(passes)
                result = self.run_ci()
                self.assertEqual(result.returncode, 0 if passes else 1, result.stderr)
                report = json.loads(Path(result.stdout.splitlines()[-1]).read_text())
                self.assertEqual(report["status"], "PASS" if passes else "FAIL")
                self.assertEqual(report["kind"], "local_preflight_only")
                self.assertTrue(report["source_unchanged"])

    def test_python_cache_cannot_validate_another_commit(self):
        self.add_test(True)
        source = self.root / "tools/knowledge/test_sample.py"
        stamp = source.stat()
        py_compile.compile(
            str(source),
            doraise=True,
            invalidation_mode=py_compile.PycInvalidationMode.TIMESTAMP,
        )
        self.add_test("0==1")
        self.assertEqual(source.stat().st_size, stamp.st_size)
        os.utime(source, ns=(stamp.st_atime_ns, stamp.st_mtime_ns))

        result = self.run_ci()
        report = json.loads(Path(result.stdout.splitlines()[-1]).read_text())
        self.assertTrue(report["source_unchanged"])
        self.assertEqual(report["status"], "FAIL", result.stderr)
        self.assertEqual(result.returncode, 1)
        self.assertIn("AssertionError", result.stderr)

    def test_only_actual_success_can_qualify_unittest_suite(self):
        path = self.root / "tools/knowledge/test_sample.py"
        path.parent.mkdir(parents=True)
        (self.root / "fixture_helper.py").write_text("EXPECTED = True\n")
        for label, body, expected in (
            ("empty", "", False),
            (
                "skipped",
                "    @unittest.skip('fixture')\n    def test_one(self): pass\n",
                False,
            ),
            (
                "expected_failure",
                "    @unittest.expectedFailure\n    def test_one(self): self.fail()\n",
                False,
            ),
            (
                "actual_success",
                "    def test_one(self): self.assertTrue(EXPECTED)\n",
                True,
            ),
            (
                "mixed",
                (
                    "    @unittest.skip('fixture')\n    def test_one(self): pass\n"
                    "    def test_two(self): pass\n"
                ),
                True,
            ),
            (
                "unexpected_success",
                "    @unittest.expectedFailure\n    def test_one(self): pass\n",
                False,
            ),
        ):
            with self.subTest(label=label):
                path.write_text(
                    "import unittest\nfrom fixture_helper import EXPECTED\n"
                    "class Test(unittest.TestCase):\n    pass\n" + body
                )
                self.git("add", ".")
                self.git("commit", "-qm", label)
                result = self.run_ci()
                report = json.loads(Path(result.stdout.splitlines()[-1]).read_text())
                self.assertEqual(report["status"], "PASS" if expected else "FAIL")
                self.assertEqual(result.returncode, 0 if expected else 1)

    def test_missing_suite_and_dirty_tree(self):
        self.assertNotEqual(self.run_ci().returncode, 0)
        self.add_test(True)
        (self.root / "untracked").touch()
        self.assertNotEqual(self.run_ci().returncode, 0)
        self.assertFalse(self.work.exists())

    def test_hidden_index_flags_cannot_qualify_another_source(self):
        self.add_test(False)
        source = self.root / "tools/knowledge/test_sample.py"
        relative = str(source.relative_to(self.root))
        committed = source.read_text()
        for flag, unset in (
            ("--assume-unchanged", "--no-assume-unchanged"),
            ("--skip-worktree", "--no-skip-worktree"),
        ):
            with self.subTest(flag=flag):
                self.git("update-index", flag, relative)
                source.write_text(committed.replace("False", "True"))
                status = subprocess.check_output(
                    ["git", "-C", str(self.root), "status", "--porcelain"],
                    text=True,
                )
                self.assertEqual(status, "")
                result = self.run_ci()
                self.git("update-index", unset, relative)
                source.write_text(committed)
                self.assertNotEqual(result.returncode, 0, result.stdout)
                self.assertFalse(self.work.exists())

    def test_index_flag_added_during_run_invalidates_evidence(self):
        path = self.root / "tools/knowledge/test_sample.py"
        path.parent.mkdir(parents=True)
        path.write_text(
            "import subprocess, unittest\n"
            "class Test(unittest.TestCase):\n"
            "    def test_one(self):\n"
            "        subprocess.check_call(['git', 'update-index', "
            "'--assume-unchanged', 'tools/knowledge/test_sample.py'])\n"
        )
        self.git("add", ".")
        self.git("commit", "-qm", "test fixture")
        result = self.run_ci()
        report = json.loads(Path(result.stdout.splitlines()[-1]).read_text())
        self.assertEqual(result.returncode, 1, result.stdout)
        self.assertFalse(report["source_unchanged"])
        self.assertEqual(report["status"], "FAIL")

    def test_timeout_and_fail_fast(self):
        commands = [
            [sys.executable, "-c", "import time; time.sleep(5)"],
            [sys.executable, "-c", "raise SystemExit(0)"],
        ]
        results = execute(self.root, commands, 1)
        self.assertEqual(len(results), 1)
        self.assertEqual(results[0]["exit_code"], 124)

    def test_native_selection_matches_ci(self):
        commands = plan(self.root, self.work, "sanitizers", 2, [], evidence=self.work)
        self.assertIn("-DCMAKE_BUILD_TYPE=DebugSanitizers", commands[0])
        self.assertIn("long|benchmark|campaign|sanitizer-slow", commands[-1])
        self.assertIn("--no-tests=error", commands[-1])


if __name__ == "__main__":
    unittest.main()
