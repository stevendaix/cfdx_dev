"""Exercise targeted preflight with real Git, CMake, Ninja and CTest."""

import json
import os
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

SCRIPT = Path(__file__).with_name("local_ci.py")
TIMINGS = SCRIPT.parents[2] / "scripts/ci/ctest_timings.py"


@unittest.skipUnless(
    all(shutil.which(x) for x in ("git", "cmake", "ninja", "c++")),
    "requires local C++ toolchain",
)
class TargetedCITests(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name) / "repo"
        self.work = Path(temp.name) / "work"
        (self.root / "scripts/ci").mkdir(parents=True)
        shutil.copyfile(TIMINGS, self.root / "scripts/ci/ctest_timings.py")
        (self.root / "CMakeLists.txt").write_text(
            "cmake_minimum_required(VERSION 3.20)\nproject(probe LANGUAGES CXX)\n"
            "enable_testing()\nadd_executable(probe probe.cpp)\n"
            "add_test(NAME pass.test COMMAND probe 0)\n"
            "add_test(NAME fail.test COMMAND probe 1)\n",
            encoding="utf-8",
        )
        (self.root / "probe.cpp").write_text(
            "#include <cstdlib>\n"
            "int main(int argc,char**argv){return argc>1?std::atoi(argv[1]):1;}\n",
            encoding="utf-8",
        )
        self.git("init", "-q")
        self.git("add", ".")
        self.git(
            "-c",
            "user.name=Test",
            "-c",
            "user.email=test@example.invalid",
            "commit",
            "-qm",
            "fixture",
        )

    def git(self, *args):
        subprocess.run(["git", *args], cwd=self.root, check=True, capture_output=True)

    def run_ci(self, *args):
        return subprocess.run(
            [
                sys.executable,
                str(SCRIPT),
                "targeted",
                "--root",
                str(self.root),
                "--base",
                "HEAD",
                "--work-dir",
                str(self.work),
                "--mpi",
                "OFF",
                *args,
            ],
            capture_output=True,
            text=True,
            check=False,
        )

    def report(self, result):
        return json.loads(Path(result.stdout.splitlines()[-1]).read_text())

    def test_exact_target_and_fresh_evidence(self):
        reports = []
        for _ in range(2):
            result = self.run_ci("--target", "probe", "--test", "pass.test")
            self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
            report = self.report(result)
            reports.append(report)
            self.assertEqual(report["status"], "PASS")
            self.assertEqual(report["kind"], "local_preflight_only")
            self.assertTrue(report["source_unchanged"])
            self.assertTrue((Path(report["artifacts"]) / "timings.json").is_file())
            self.assertEqual(report["tests"], ["pass.test"])
        self.assertNotEqual(reports[0]["artifacts"], reports[1]["artifacts"])
        build_dirs = sorted(
            self.work.glob("builds/*/*/targeted-mpi-off/CMakeCache.txt")
        )
        self.assertEqual(len(build_dirs), 1)
        self.assertEqual(build_dirs[0].parents[1].name, reports[0]["head"])

    def test_release_wires_optional_compiler_cache(self):
        # A transparent compiler launcher proves the wiring, not a cache hit.
        bin_dir = self.work.parent / "bin"
        bin_dir.mkdir()
        launcher = bin_dir / "ccache"
        log = bin_dir / "launcher.log"
        launcher.write_text(
            '#!/bin/sh\nprintf "%s\\n" "$@" >> "$CFDX_TEST_LAUNCH_LOG"\nexec "$@"\n',
            encoding="utf-8",
        )
        launcher.chmod(0o755)
        env = dict(
            os.environ,
            PATH=f"{bin_dir}{os.pathsep}{os.environ['PATH']}",
            CFDX_TEST_LAUNCH_LOG=str(log),
        )
        cmd = [
            sys.executable,
            str(SCRIPT),
            "release",
            "--root",
            str(self.root),
            "--base",
            "HEAD",
            "--work-dir",
            str(self.work),
        ]
        # The standard release profile should use the launcher even though
        # only a target-specific run had ccache wiring before this regression.
        (self.root / "CMakeLists.txt").write_text(
            (self.root / "CMakeLists.txt")
            .read_text(encoding="utf-8")
            .replace("add_test(NAME fail.test COMMAND probe 1)\n", ""),
            encoding="utf-8",
        )
        self.git("add", "CMakeLists.txt")
        self.git(
            "-c",
            "user.name=Test",
            "-c",
            "user.email=test@example.invalid",
            "commit",
            "-qm",
            "single passing test fixture",
        )
        result = subprocess.run(
            cmd, capture_output=True, text=True, env=env, check=False
        )
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        self.assertTrue(log.exists(), result.stdout)
        self.assertIn("probe.cpp", log.read_text(encoding="utf-8"))

    def test_build_cache_cannot_reuse_objects_from_another_commit(self):
        args = ("--target", "probe", "--test", "pass.test")
        first = self.run_ci(*args)
        self.assertEqual(first.returncode, 0, first.stdout + first.stderr)
        source = self.root / "probe.cpp"
        stat = source.stat()
        code = source.read_text(encoding="utf-8")
        source.write_text(code.replace("std::atoi(argv[1])", "1"), encoding="utf-8")
        os.utime(source, ns=(stat.st_atime_ns, stat.st_mtime_ns))
        self.git("add", "probe.cpp")
        self.git(
            "-c",
            "user.name=Test",
            "-c",
            "user.email=test@example.invalid",
            "commit",
            "-qm",
            "change native result without refreshing source mtime",
        )
        result = self.run_ci(*args)
        self.assertEqual(result.returncode, 1, result.stdout + result.stderr)
        report = self.report(result)
        self.assertEqual(report["status"], "FAIL")
        self.assertTrue(report["source_unchanged"])
        self.assertNotEqual(report["head"], self.report(first)["head"])

    def test_failed_or_missing_native_test(self):
        for name in ("fail.test", "missing.test"):
            with self.subTest(name=name):
                result = self.run_ci("--target", "probe", "--test", name)
                self.assertEqual(result.returncode, 1, result.stdout + result.stderr)
                self.assertEqual(self.report(result)["status"], "FAIL")
        result = self.run_ci(
            "--target", "probe", "--test", "pass.test", "--test", "missing.test"
        )
        self.assertEqual(result.returncode, 1, result.stdout + result.stderr)
        self.assertEqual(self.report(result)["steps"][-1]["exit_code"], 2)

    def test_skipped_junit_evidence_is_rejected(self):
        # Exercise the evidence boundary without disabling any native tests.
        names = self.root / "required.txt"
        names.write_text("skip.test\n", encoding="utf-8")
        junit = self.root / "ctest.xml"
        junit.write_text(
            '<testsuite><testcase name="skip.test" status="notrun" time="0">'
            '<skipped message="fixture"/></testcase></testsuite>',
            encoding="utf-8",
        )
        result = subprocess.run(
            [
                sys.executable,
                str(TIMINGS),
                str(junit),
                "--require-names-file",
                str(names),
                "--output",
                str(self.root / "timings.json"),
            ],
            capture_output=True,
            text=True,
            check=False,
        )
        self.assertEqual(result.returncode, 2, result.stdout + result.stderr)
        self.assertIn("failing/skipped=['skip.test']", result.stdout + result.stderr)

    def test_domain_plan_and_invalid_options(self):
        result = self.run_ci("--domain", "linalg", "--plan")
        self.assertEqual(result.returncode, 0, result.stderr)
        plan = json.loads(result.stdout)
        self.assertEqual(plan["status"], "PLAN_ONLY")
        self.assertEqual(
            [cmd[2] for cmd in plan["commands"][1:]], ["plan", "build", "run"]
        )
        self.assertFalse(self.work.exists())
        for args in (
            ("--domain", "total"),
            ("--target", "probe"),
            ("--target", "probe", "--test", "pass.test", "--test", "pass.test"),
        ):
            self.assertEqual(self.run_ci(*args).returncode, 2)
        self.assertFalse(self.work.exists())


if __name__ == "__main__":
    unittest.main()
