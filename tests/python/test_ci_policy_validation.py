"""Fail-closed validation regressions for scripts/ci/ci_policy.py."""

from __future__ import annotations

import importlib.util
import json
import os
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SCRIPT = ROOT / "scripts/ci/ci_policy.py"


def load_module(path: Path = SCRIPT, name: str = "ci_policy_validation"):
    spec = importlib.util.spec_from_file_location(name, path)
    assert spec and spec.loader
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


MODULE = load_module()


class CIPolicyValidationTests(unittest.TestCase):
    def copied_workflows(self, tmp: str) -> Path:
        workflows = Path(tmp) / "workflows"
        shutil.copytree(ROOT / ".github/workflows", workflows)
        return workflows

    def mutate(self, workflows: Path, name: str, old: str, new: str) -> None:
        path = workflows / name
        text = path.read_text(encoding="utf-8")
        self.assertIn(old, text)
        path.write_text(text.replace(old, new, 1), encoding="utf-8")

    def assert_audit_rejected(self, mutate) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            workflows = self.copied_workflows(tmp)
            mutate(workflows)
            with self.assertRaises(ValueError):
                MODULE.audit(workflows)

    # --- load() structure -------------------------------------------------
    def test_load_rejects_malformed_structures(self):
        cases = {
            "complex key": "? [a, b]\n: 1\non:\n  push:\njobs:\n  a: {}\n",
            "custom tag": "on:\n  push: !mytag {}\njobs:\n  a: {}\n",
            "merge key": "base: &b\n  push:\non:\n  <<: *b\njobs:\n  a: {}\n",
            "alias": "x: &x {}\non:\n  push: *x\njobs:\n  a: {}\n",
            "empty jobs": "on:\n  push:\njobs: {}\n",
            "scalar job": "on:\n  push:\njobs:\n  a: oops\n",
            "empty events": "on: {}\njobs:\n  a: {}\n",
            "scalar event": "on:\n  push: oops\njobs:\n  a: {}\n",
            "deep nesting": "on:\n  push:\njobs:\n  a: "
            + "[" * 3000
            + "]" * 3000
            + "\n",
        }
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "x.yml"
            for label, text in cases.items():
                with self.subTest(label=label):
                    path.write_text(text, encoding="utf-8")
                    with self.assertRaises(ValueError):
                        MODULE.load(path)

    def test_load_rejects_unsafe_files(self):
        with tempfile.TemporaryDirectory() as tmp:
            base = Path(tmp)
            target = base / "target.yml"
            target.write_text("on:\n  push:\njobs:\n  a: {}\n", encoding="utf-8")
            link = base / "link.yml"
            link.symlink_to(target)
            with self.assertRaises(ValueError):
                MODULE.load(link)
            directory = base / "dir.yml"
            directory.mkdir()
            with self.assertRaises(ValueError):
                MODULE.load(directory)
            bad_utf8 = base / "bad.yml"
            bad_utf8.write_bytes(b"on:\n  push: \xff\njobs:\n  a: {}\n")
            with self.assertRaises(ValueError):
                MODULE.load(bad_utf8)
            oversized = base / "big.yml"
            oversized.write_text(
                "# " + "x" * (1024 * 1024) + "\non:\n  push:\njobs:\n  a: {}\n",
                encoding="utf-8",
            )
            with self.assertRaises(ValueError):
                MODULE.load(oversized)

    # --- audit() topology bypasses ----------------------------------------
    def test_yaml_extension_workflows_are_checked(self):
        def add_dup_yaml(workflows: Path) -> None:
            (workflows / "evil.yaml").write_text(
                "name: x\non:\n  push:\n  push:\njobs:\n  a: {}\n",
                encoding="utf-8",
            )

        self.assert_audit_rejected(add_dup_yaml)

        def add_upper(workflows: Path) -> None:
            (workflows / "evil.YML").write_text(
                "name: x\non:\n  push:\n  push:\njobs:\n  a: {}\n",
                encoding="utf-8",
            )

        self.assert_audit_rejected(add_upper)
        with tempfile.TemporaryDirectory() as tmp:
            workflows = self.copied_workflows(tmp)
            (workflows / "extra.yaml").write_text(
                "name: x\non:\n  workflow_dispatch:\njobs:\n  a: {}\n",
                encoding="utf-8",
            )
            self.assertEqual(MODULE.audit(workflows)["workflows_checked"], 27)

    def test_needs_must_be_exact_job_names(self):
        block = "needs:\n      - prepare\n      - fast-tests\n      - long-tests"
        for replacement in ("needs: xlong-testsx", "needs: {long-tests: {}}"):
            with self.subTest(replacement=replacement):
                self.assert_audit_rejected(
                    lambda w, r=replacement: self.mutate(
                        w, "cfdx-validation.yml", block, r
                    )
                )
        with tempfile.TemporaryDirectory() as tmp:
            workflows = self.copied_workflows(tmp)
            self.mutate(workflows, "cfdx-validation.yml", block, "needs: long-tests")
            self.mutate(
                workflows,
                "cfdx-qualification.yml",
                "    needs: select\n",
                "    needs: [select]\n",
            )
            MODULE.audit(workflows)  # valid GitHub shorthand forms still pass

    def test_scalar_sections_are_rejected_not_tracebacks(self):
        mutations = [
            ("cfdx-validation.yml", "  final-gate:\n", "  final-gate: oops\n  x:\n"),
            (
                "cfdx-validation.yml",
                "    strategy:\n",
                "    strategy: oops\n    strategy-x:\n",
            ),
            (
                "cfdx-qualification.yml",
                "      - name: Install C++ and Python prerequisites\n",
                "      - oops\n      - name: Install C++ and Python prerequisites\n",
            ),
            (
                "cfdx-qualification.yml",
                "  workflow_dispatch:\n    inputs:",
                "  workflow_dispatch: oops\n  workflow_dispatch-x:\n    inputs:",
            ),
        ]
        for name, old, new in mutations:
            with self.subTest(name=name, old=old):
                self.assert_audit_rejected(
                    lambda w, n=name, o=old, v=new: self.mutate(w, n, o, v)
                )

    def test_qualification_steps_must_actually_run(self):
        for verb in ("plan", "run"):
            for replacement in (
                f"echo qualification.py {verb}",
                f"# python3 scripts/ci/qualification.py {verb}",
                f"true # qualification.py {verb}",
            ):
                with self.subTest(replacement=replacement):
                    self.assert_audit_rejected(
                        lambda w, v=verb, r=replacement: self.mutate(
                            w,
                            "cfdx-qualification.yml",
                            f"python3 scripts/ci/qualification.py {v}",
                            r,
                        )
                    )
        self.assert_audit_rejected(
            lambda w: self.mutate(
                w,
                "cfdx-qualification.yml",
                "      - name: Plan selected tests (must not be empty or missing)\n",
                "      - name: Plan selected tests (must not be empty or missing)\n"
                "        if: false\n",
            )
        )

    def test_gated_jobs_cannot_be_disabled_or_continue_on_error(self):
        self.assert_audit_rejected(
            lambda w: self.mutate(
                w,
                "cfdx-validation.yml",
                "  final-gate:\n    name: Total validation gate\n",
                "  final-gate:\n    name: Total validation gate\n"
                "    continue-on-error: true\n",
            )
        )
        self.assert_audit_rejected(
            lambda w: self.mutate(
                w,
                "cfdx-qualification.yml",
                "  targeted:\n",
                "  targeted:\n    if: false\n",
            )
        )

    def test_malformed_catalog_is_rejected(self):
        catalogs = [
            {"profiles": "oops"},
            {"profiles": []},
            {"profiles": [{"label": "x"}]},
            {"profiles": [{"id": 1}]},
            {"profiles": [{"id": "a"}, {"id": "a"}]},
        ]
        for catalog in catalogs:
            with self.subTest(catalog=catalog), tempfile.TemporaryDirectory() as tmp:
                base = Path(tmp)
                script = base / "ci_policy.py"
                shutil.copy(SCRIPT, script)
                (base / "qualification_profiles.json").write_text(
                    json.dumps(catalog), encoding="utf-8"
                )
                module = load_module(script, f"ci_policy_cat_{id(catalog)}")
                with self.assertRaises(ValueError):
                    module.audit(ROOT / ".github/workflows")

    # --- CLI ----------------------------------------------------------------
    def run_cli(self, *args: str) -> subprocess.CompletedProcess:
        return subprocess.run(
            [sys.executable, str(SCRIPT), *args],
            capture_output=True,
            text=True,
            timeout=15,
            check=False,
        )

    def test_cli_is_strict_and_fail_closed(self):
        result = self.run_cli("--work", str(ROOT / ".github/workflows"))
        self.assertEqual(result.returncode, 2, result.stderr)
        result = self.run_cli(
            "--workflows",
            "/nonexistent",
            "--workflows",
            str(ROOT / ".github/workflows"),
        )
        self.assertEqual(result.returncode, 2, result.stderr)
        with tempfile.TemporaryDirectory() as tmp:
            (Path(tmp) / "x.yml").write_text(
                "on: push\njobs:\n  a: {}\n", encoding="utf-8"
            )
            result = self.run_cli("--workflows", tmp)
            self.assertEqual(result.returncode, 2, result.stderr)
            self.assertNotIn("Traceback", result.stderr)

    def test_cli_fifo_workflow_does_not_block(self):
        with tempfile.TemporaryDirectory() as tmp:
            workflows = self.copied_workflows(tmp)
            os.mkfifo(workflows / "aaa.yml")
            result = self.run_cli("--workflows", str(workflows))
            self.assertEqual(result.returncode, 2, result.stderr)
            self.assertNotIn("Traceback", result.stderr)


if __name__ == "__main__":
    unittest.main()
