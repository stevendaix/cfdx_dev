"""Fail-closed validation tests for scripts/ci_capture_validation.py.

The capture step runs ``if: always()`` in cfdx-validation.yml and must
record the CTest inventory plus CI provenance even when the preceding
gate failed, so the evidence upload is not suppressed.  These tests pin
that contract (a failing/missing/hanging ``ctest`` is recorded, never a
traceback or an unbounded wait) while keeping the nominal output schema
and the exact producer invocation accepted.
"""

import importlib.util
import json
import os
import stat
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path
from unittest import mock

ROOT = Path(__file__).resolve().parents[2]
SCRIPT = ROOT / "scripts" / "ci_capture_validation.py"
SPEC = importlib.util.spec_from_file_location("cfdx_ci_capture_validation", SCRIPT)
assert SPEC is not None and SPEC.loader is not None
CAPTURE = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(CAPTURE)

METADATA_KEYS = [
    "status",
    "inventory_return_code",
    "python",
    "platform",
    "commit",
    "workflow",
    "run_id",
    "run_attempt",
    "ref",
    "full_solver_log",
]


def write_fake_ctest(directory: Path, body: str) -> Path:
    directory.mkdir(parents=True, exist_ok=True)
    fake = directory / "ctest"
    fake.write_text("#!/bin/sh\n" + body, encoding="utf-8")
    fake.chmod(0o755)
    return directory


def run_cli(args, env=None, cwd=None, timeout=10):
    return subprocess.run(
        [sys.executable, str(SCRIPT), *args],
        capture_output=True,
        text=True,
        check=False,
        timeout=timeout,
        env=env,
        cwd=cwd,
    )


class CiCaptureValidationTests(unittest.TestCase):
    def setUp(self):
        self._tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self._tmp.cleanup)
        self.root = Path(self._tmp.name)
        self.build = self.root / "build"
        self.build.mkdir()
        self.output = self.root / "diagnostic-evidence"
        self.bin_dir = write_fake_ctest(
            self.root / "bin", "printf 'Test #1: alpha\\nTotal Tests: 1\\n'\n"
        )

    def env(self, **extra):
        env = dict(os.environ)
        env["PATH"] = str(self.bin_dir)
        for key in list(env):
            if key.startswith("GITHUB_"):
                del env[key]
        env.update(extra)
        return env

    def args(self, build=None, output=None):
        return [
            "--build-dir",
            str(self.build if build is None else build),
            "--output-dir",
            str(self.output if output is None else output),
        ]

    def metadata(self):
        return json.loads(
            (self.output / "diagnostic_metadata.json").read_text(encoding="utf-8")
        )

    def test_nominal_capture_preserves_schema_and_inventory(self):
        proc = run_cli(
            self.args(),
            env=self.env(
                GITHUB_SHA="a" * 40,
                GITHUB_WORKFLOW="CFDX validation",
                GITHUB_RUN_ID="123",
                GITHUB_RUN_ATTEMPT="1",
                GITHUB_REF="refs/heads/master",
            ),
        )
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertEqual(
            (self.output / "ctest-inventory.log").read_text(encoding="utf-8"),
            "Test #1: alpha\nTotal Tests: 1\n",
        )
        metadata = self.metadata()
        self.assertEqual(list(metadata), METADATA_KEYS)
        self.assertEqual(metadata["status"], "DIAGNOSTIC_ONLY")
        self.assertEqual(metadata["inventory_return_code"], 0)
        self.assertEqual(metadata["commit"], "a" * 40)
        self.assertEqual(metadata["full_solver_log"], "../ctest-full.log")

    def test_failing_ctest_is_recorded_and_step_still_succeeds(self):
        write_fake_ctest(self.bin_dir, "printf 'no tests\\n' >&2\nexit 8\n")
        proc = run_cli(self.args(), env=self.env())
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertEqual(
            (self.output / "ctest-inventory.log").read_text(encoding="utf-8"),
            "no tests\n",
        )
        self.assertEqual(self.metadata()["inventory_return_code"], 8)

    def test_missing_ctest_is_recorded_without_traceback(self):
        empty_bin = self.root / "empty-bin"
        empty_bin.mkdir()
        env = self.env()
        env["PATH"] = str(empty_bin)
        proc = run_cli(self.args(), env=env)
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertNotIn("Traceback", proc.stderr)
        metadata = self.metadata()
        self.assertIsNone(metadata["inventory_return_code"])
        self.assertIn("inventory_error", metadata)
        self.assertTrue((self.output / "ctest-inventory.log").is_file())

    def test_hanging_ctest_times_out_and_is_recorded(self):
        write_fake_ctest(
            self.bin_dir,
            "printf 'partial\\n'\n"
            f"exec {sys.executable} -c 'import time; time.sleep(30)'\n",
        )
        with (
            mock.patch.object(CAPTURE, "INVENTORY_TIMEOUT_SECONDS", 0.2),
            mock.patch.dict(os.environ, {"PATH": str(self.bin_dir)}),
        ):
            code = CAPTURE.main(self.args())
        self.assertEqual(code, 0)
        metadata = self.metadata()
        self.assertIsNone(metadata["inventory_return_code"])
        self.assertIn("inventory_error", metadata)
        self.assertIn(b"partial", (self.output / "ctest-inventory.log").read_bytes())

    def test_non_utf8_ctest_output_is_preserved_byte_exact(self):
        write_fake_ctest(self.bin_dir, "printf 'bad \\377\\376 bytes\\n'\n")
        proc = run_cli(self.args(), env=self.env())
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertEqual(
            (self.output / "ctest-inventory.log").read_bytes(),
            b"bad \xff\xfe bytes\n",
        )

    def test_oversized_ctest_output_is_bounded_with_marker(self):
        write_fake_ctest(
            self.bin_dir,
            "python3 -c \"import sys; sys.stdout.write('x' * 100000)\"\n",
        )
        with (
            mock.patch.object(CAPTURE, "MAX_INVENTORY_BYTES", 1024),
            mock.patch.dict(
                os.environ,
                {"PATH": str(self.bin_dir) + os.pathsep + os.environ["PATH"]},
            ),
        ):
            code = CAPTURE.main(self.args())
        self.assertEqual(code, 0)
        log = (self.output / "ctest-inventory.log").read_bytes()
        self.assertLess(len(log), 4096)
        self.assertIn(b"truncated", log)

    def test_output_symlink_is_not_followed(self):
        self.output.mkdir()
        victim = self.root / "victim.txt"
        victim.write_text("keep me\n", encoding="utf-8")
        (self.output / "ctest-inventory.log").symlink_to(victim)
        proc = run_cli(self.args(), env=self.env())
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertEqual(victim.read_text(encoding="utf-8"), "keep me\n")
        log = self.output / "ctest-inventory.log"
        self.assertFalse(log.is_symlink())
        self.assertIn("Total Tests: 1", log.read_text(encoding="utf-8"))

    def test_output_fifo_does_not_block(self):
        self.output.mkdir()
        os.mkfifo(self.output / "ctest-inventory.log")
        proc = run_cli(self.args(), env=self.env(), timeout=10)
        self.assertEqual(proc.returncode, 0, proc.stderr)
        log = self.output / "ctest-inventory.log"
        self.assertTrue(stat.S_ISREG(log.lstat().st_mode))

    def test_output_dir_symlink_is_rejected_cleanly(self):
        target = self.root / "elsewhere"
        target.mkdir()
        self.output.symlink_to(target, target_is_directory=True)
        proc = run_cli(self.args(), env=self.env())
        self.assertEqual(proc.returncode, 2)
        self.assertNotIn("Traceback", proc.stderr)
        self.assertEqual(list(target.iterdir()), [])

    def test_output_dir_existing_file_is_clean_error(self):
        self.output.write_text("not a dir\n", encoding="utf-8")
        proc = run_cli(self.args(), env=self.env())
        self.assertEqual(proc.returncode, 2)
        self.assertNotIn("Traceback", proc.stderr)

    def test_metadata_path_directory_is_clean_error(self):
        (self.output / "diagnostic_metadata.json").mkdir(parents=True)
        proc = run_cli(self.args(), env=self.env())
        self.assertEqual(proc.returncode, 2)
        self.assertNotIn("Traceback", proc.stderr)

    def test_empty_output_dir_does_not_write_into_cwd(self):
        proc = run_cli(
            ["--build-dir", str(self.build), "--output-dir", ""],
            env=self.env(),
            cwd=self.root,
        )
        self.assertEqual(proc.returncode, 2)
        self.assertNotIn("Traceback", proc.stderr)
        self.assertFalse((self.root / "ctest-inventory.log").exists())
        self.assertFalse((self.root / "diagnostic_metadata.json").exists())

    def test_cli_abbreviations_and_duplicates_are_rejected(self):
        abbreviated = run_cli(
            ["--build", str(self.build), "--output", str(self.output)],
            env=self.env(),
        )
        self.assertEqual(abbreviated.returncode, 2)
        duplicate = run_cli(
            [*self.args(), "--build-dir", str(self.build)], env=self.env()
        )
        self.assertEqual(duplicate.returncode, 2)
        self.assertFalse(self.output.exists())

    def test_surrogate_environment_value_is_sanitized(self):
        env = {os.fsencode(k): os.fsencode(v) for k, v in self.env().items()}
        env[b"GITHUB_SHA"] = b"bad\xffsha"
        proc = subprocess.run(
            [sys.executable, str(SCRIPT), *self.args()],
            capture_output=True,
            check=False,
            timeout=10,
            env=env,
        )
        self.assertEqual(proc.returncode, 0, proc.stderr)
        commit = self.metadata()["commit"]
        self.assertFalse(any(0xD800 <= ord(c) <= 0xDFFF for c in commit))


if __name__ == "__main__":
    unittest.main()
