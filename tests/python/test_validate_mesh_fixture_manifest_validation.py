"""Hostile mesh-fixture manifest inputs must fail closed, never PASS."""

from __future__ import annotations

import os
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SCRIPT = ROOT / "scripts/validate_mesh_fixture_manifest.py"
MANIFEST_PATH = ROOT / "tests/fixtures/mesh_sources.yaml"
BASE = MANIFEST_PATH.read_text(encoding="utf-8")
SHA = "58c56bef6d32ae93e4c8ab6fbd5ab92676bd353ea0d160a702fd6bb101b4b16c"


class ValidateMeshFixtureManifestTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.base = Path(self.tmp.name)
        (self.base / "scripts").mkdir()
        shutil.copy(SCRIPT, self.base / "scripts" / SCRIPT.name)
        self.manifest = self.base / "tests/fixtures/mesh_sources.yaml"
        self.manifest.parent.mkdir(parents=True)

    def run_validator(self, text=BASE, args=(), raw=None):
        if raw is not None:
            self.manifest.write_bytes(raw)
        else:
            self.manifest.write_text(text, encoding="utf-8")
        return subprocess.run(
            [sys.executable, str(self.base / "scripts" / SCRIPT.name), *args],
            capture_output=True,
            text=True,
            timeout=30,
            check=False,
        )

    def assert_rejected(self, result):
        self.assertNotEqual(result.returncode, 0, result.stdout + result.stderr)
        self.assertNotIn("Traceback", result.stderr)
        self.assertNotIn("validated", result.stdout)

    def test_real_manifest_passes(self):
        result = subprocess.run(
            [sys.executable, str(SCRIPT)],
            capture_output=True,
            text=True,
            timeout=30,
            check=False,
        )
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        self.assertIn("(4 sources, 5 fixtures)", result.stdout)

    def test_copied_baseline_passes_and_extra_argument_is_rejected(self):
        result = self.run_validator()
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        self.assert_rejected(self.run_validator(args=("--bogus",)))

    def test_header_and_structure(self):
        cases = {
            "empty sections": "version: 1\nschema: 1\nsources:\nfixtures:\n",
            "version in comment": "# version: 1 schema: 1\nsources:\nfixtures:\n",
            "version 10": BASE.replace("version: 1", "version: 10"),
            "schema 10": BASE.replace("schema: 1", "schema: 10"),
            "duplicate version": BASE.replace(
                "version: 1\n", "version: 1\nversion: 1\n", 1
            ),
            "duplicate section": BASE + "\nsources:\n  - id: extra\n",
            "fixtures before sources": BASE.replace("sources:", "fixtures:", 1).replace(
                "fixtures:\n  - id: meshio-su2", "sources:\n  - id: meshio-su2"
            ),
            "tab indentation": BASE.replace("    project: meshio", "\tproject: meshio"),
            "no final newline": BASE.rstrip("\n"),
            "crlf": BASE.replace("\n", "\r\n"),
            "flow entry": BASE.replace("  - id: gmsh", "  - {id: gmsh}"),
            "nested garbage": BASE.replace(
                "    project: meshio", "    project: meshio\n      nested: x"
            ),
        }
        for name, text in cases.items():
            with self.subTest(name=name):
                self.assert_rejected(self.run_validator(text))

    def test_entry_contract(self):
        cases = {
            "duplicate key": BASE.replace(
                "sha256: null", "sha256: null\n    sha256: " + "b" * 64
            ),
            "unknown key": BASE.replace(
                "status: verified_reference",
                "status: verified_reference\n    bogus: 1",
                1,
            ),
            "missing project": BASE.replace("    project: meshio\n", ""),
            "missing repository": BASE.replace(
                "    repository: https://github.com/nschloe/meshio\n", ""
            ),
            "missing path": BASE.replace("    path: tests/meshes/su2/square.su2\n", ""),
            "missing mandatory": BASE.replace("    mandatory_ci: false\n", "", 1),
            "empty id": BASE.replace("- id: gmsh", "- id:"),
            "traversal id": BASE.replace("- id: gmsh", "- id: ../gmsh"),
            "duplicate source id": BASE.replace("- id: gmsh", "- id: meshio"),
            "duplicate fixture id": BASE.replace(
                "- id: meshio-gmsh-insulated-2-2", "- id: meshio-su2-square"
            ),
            "duplicate source path": BASE.replace(
                "path: tests/meshes/msh/insulated-2.2.msh",
                "path: tests/meshes/su2/square.su2",
            ),
            "unknown source": BASE.replace("source: meshio", "source: nope", 1),
            "quoted boolean": BASE.replace(
                "mandatory_ci: false", 'mandatory_ci: "false"', 1
            ),
            "boolean True": BASE.replace(
                "mandatory_ci: false", "mandatory_ci: True", 1
            ),
            "boolean comment": BASE.replace(
                "mandatory_ci: false", "mandatory_ci: true # promote", 1
            ),
            "unknown status": BASE.replace(
                "status: verified_reference", "status: whatever", 1
            ),
            "unknown acquisition": BASE.replace(
                "acquisition: pinned_raw", "acquisition: whatever", 1
            ),
            "unknown license": BASE.replace(
                "license_status: verified", "license_status: whatever", 1
            ),
            "unknown redistribution": BASE.replace(
                "redistribution: verified", "redistribution: whatever", 1
            ),
        }
        for name, text in cases.items():
            with self.subTest(name=name):
                self.assert_rejected(self.run_validator(text))

    def test_source_and_path_contract(self):
        cases = {
            "http repository": BASE.replace(
                "https://github.com/nschloe/meshio", "http://github.com/nschloe/meshio"
            ),
            "credential repository": BASE.replace(
                "https://github.com/nschloe/meshio",
                "https://user:pass@github.com/nschloe/meshio",
            ),
            "evil repository": BASE.replace(
                "https://github.com/nschloe/meshio", "https://evil.example/x"
            ),
            "null public repository": BASE.replace(
                "repository: https://github.com/nschloe/meshio", "repository: null"
            ),
            "branch ref": BASE.replace(
                "ref: b2ee99842e119901349fdeee06b5bf61e01f450a", "ref: main"
            ),
            "uppercase ref": BASE.replace(
                "ref: b2ee99842e119901349fdeee06b5bf61e01f450a",
                "ref: B2EE99842E119901349FDEEE06B5BF61E01F450A",
            ),
            "traversal path": BASE.replace(
                "path: tests/meshes/su2/square.su2", "path: ../../etc/passwd"
            ),
            "absolute path": BASE.replace(
                "path: tests/meshes/su2/square.su2", "path: /etc/passwd"
            ),
            "uppercase sha": BASE.replace(SHA, SHA.upper()),
            "short sha": BASE.replace(SHA, SHA[:-1]),
        }
        for name, text in cases.items():
            with self.subTest(name=name):
                self.assert_rejected(self.run_validator(text))

    def test_promotion_and_proprietary_gates(self):
        cases = {
            "mandatory on pending source": BASE.replace(
                "source: meshio", "source: gmsh", 1
            )
            .replace("mandatory_ci: false", "mandatory_ci: true", 1)
            .replace("reference_only: true", "reference_only: false", 1),
            "mandatory with null sha": BASE.replace(SHA, "null").replace(
                "mandatory_ci: false", "mandatory_ci: true", 1
            ),
            "mandatory reference only": BASE.replace(
                "mandatory_ci: false", "mandatory_ci: true", 1
            ),
            "verified reference null sha": BASE.replace(SHA, "null"),
            "verified reference pending license": BASE.replace(
                "source: meshio", "source: gmsh", 1
            ),
            "ansys renamed": BASE.replace("ansys-vmfl", "ansys-vmfl2")
            .replace("ref: authorized_artifact_only", "ref: " + "a" * 40)
            .replace("redistribution: prohibited", "redistribution: verified")
            .replace(
                "reference_only: true\n    acquisition: authorized_artifact",
                "reference_only: false\n    acquisition: authorized_artifact",
            ),
            "ansys redistribution verified": BASE.replace(
                "redistribution: prohibited", "redistribution: verified"
            ),
            "ansys repository public": BASE.replace(
                "repository: null", "repository: https://github.com/x/y"
            ),
            "ansys fixture pinned": BASE.replace(
                "acquisition: authorized_artifact", "acquisition: pinned_raw"
            ),
            "ansys fixture sha": BASE.replace("sha256: null", "sha256: " + "b" * 64),
            "proprietary renamed source": BASE.replace(
                "license_status: verified", "license_status: proprietary", 1
            ),
            "no ansys source": BASE.replace("ansys-vmfl", "external-manual").replace(
                "ANSYS Fluent Verification Manual", "External Manual"
            ),
        }
        for name, text in cases.items():
            with self.subTest(name=name):
                self.assert_rejected(self.run_validator(text))

    def test_mandatory_promotion_of_verified_fixture_passes(self):
        text = BASE.replace("mandatory_ci: false", "mandatory_ci: true", 1).replace(
            "reference_only: true", "reference_only: false", 1
        )
        result = self.run_validator(text)
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)

    def test_unreadable_inputs_fail_closed(self):
        self.assert_rejected(self.run_validator(raw=b"\xff\xfe version: 1\n"))
        self.assert_rejected(self.run_validator(raw=b"version: 1\n" + b"x" * (2 << 20)))
        self.manifest.unlink()
        os.mkfifo(self.manifest)
        result = subprocess.run(
            [sys.executable, str(self.base / "scripts" / SCRIPT.name)],
            capture_output=True,
            text=True,
            timeout=30,
            check=False,
        )
        self.assert_rejected(result)


if __name__ == "__main__":
    unittest.main()
