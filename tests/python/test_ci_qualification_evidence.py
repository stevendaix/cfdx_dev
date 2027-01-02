"""A qualification rerun must consume evidence produced by that invocation."""

import importlib.util
import subprocess
import sys
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[2]
SPEC = importlib.util.spec_from_file_location(
    "qualification_freshness", ROOT / "scripts/ci/qualification.py"
)
assert SPEC and SPEC.loader
Q = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(Q)


class QualificationFreshnessTests(unittest.TestCase):
    def test_missing_current_junit_does_not_inherit_the_previous_pass(self):
        names = Q.read_catalog()["smoke"]["quick"]
        xml = (
            "<testsuite>"
            + "".join(
                f'<testcase name="{name}" status="run" time="1"/>' for name in names
            )
            + "</testsuite>"
        )
        with TemporaryDirectory() as directory:
            out = Path(directory)
            junit, timing = out / "ctest.xml", out / "timings.json"
            args = [
                "qualification.py",
                "run",
                "--profile",
                "smoke",
                "--build-dir",
                directory,
                "--output-dir",
                directory,
            ]

            def run_once(write_evidence, status):
                original = subprocess.call

                def execute(command):
                    if command[0] == "ctest":
                        if write_evidence:
                            junit.write_text(xml)
                        return status
                    return original(command)

                with (
                    patch.object(sys, "argv", args),
                    patch.object(
                        Q, "read_manifest", return_value=[{"name": n} for n in names]
                    ),
                    patch.object(Q.subprocess, "call", side_effect=execute),
                ):
                    return Q.cli()

            self.assertEqual(run_once(True, 0), 0)
            self.assertTrue(junit.is_file() and timing.is_file())
            self.assertNotEqual(run_once(False, 0), 0)
            self.assertFalse(junit.exists() or timing.exists())
            self.assertEqual(run_once(True, 0), 0)
            self.assertNotEqual(run_once(False, 8), 0)
            self.assertFalse(junit.exists() or timing.exists())
