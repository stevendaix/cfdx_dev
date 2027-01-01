"""Fail-closed validation tests for scripts/check_audit_gate.py.

The audit gate is a blocking CI control: a false green (accepting a
nonexistent fiche reference, a hidden/malformed fiche, or a lax CLI)
silently disables Rule of Gold 1. These tests pin the strict contract
while keeping every form the repository actually produces accepted
(line-anchored headings with free suffixes, ``- Statut :`` / bold
Statut headers, DOI and ISBN-10/13 references).
"""

import importlib.util
import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SCRIPT = ROOT / "scripts" / "check_audit_gate.py"
SPEC = importlib.util.spec_from_file_location("cfdx_check_audit_gate", SCRIPT)
assert SPEC is not None and SPEC.loader is not None
GATE = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(GATE)

NUMERIC = "src/cfdx/physics/wall_distance.h"
FICHE_NAME = "01-gate-fixture.md"


def valid_fiche_text():
    lines = [
        "# FICHE METHODE (synthetic audit-gate test fixture)",
        "",
        "- Statut : APPROUVEE",
        "",
        "## 1. References",
        *GATE.MATH_SECTION_TITLES,
        "## 6. Precision and validation",
        GATE.SECTION7_VARIANTS[0],
        "",
        "DOI: 10.1016/0045-7825(74)90029-2",
        "",
    ]
    return "\n".join(lines)


def write_fiche(root, name=FICHE_NAME, text=None):
    audits = root / "docs" / "audits"
    audits.mkdir(parents=True, exist_ok=True)
    if text is None:
        text = valid_fiche_text()
    (audits / name).write_text(text, encoding="utf-8")
    return audits / name


def run_cli(args, timeout=10):
    return subprocess.run(
        [sys.executable, str(SCRIPT), *args],
        capture_output=True,
        text=True,
        check=False,
        timeout=timeout,
    )


class ValidateFichesFailClosedTests(unittest.TestCase):
    def test_only_exempt_reports_is_not_a_valid_fiche_set(self):
        with tempfile.TemporaryDirectory() as tmp:
            write_fiche(Path(tmp), name="audit_v2.md", text="# report\n")
            self.assertNotEqual(GATE.validate_fiches(Path(tmp)), [])

    def test_hidden_draft_and_readme_like_names_are_validated(self):
        for name in ("_draft.md", "README-notes.md"):
            with self.subTest(name=name), tempfile.TemporaryDirectory() as tmp:
                write_fiche(Path(tmp))
                write_fiche(Path(tmp), name=name, text="# not a fiche\n")
                self.assertNotEqual(GATE.validate_fiches(Path(tmp)), [])

    def test_uppercase_extension_fiche_is_not_skipped(self):
        with tempfile.TemporaryDirectory() as tmp:
            write_fiche(Path(tmp))
            write_fiche(Path(tmp), name="01-fixture.MD", text="# not a fiche\n")
            self.assertNotEqual(GATE.validate_fiches(Path(tmp)), [])

    def test_nested_fiche_is_not_skipped(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            write_fiche(root)
            nested = root / "docs" / "audits" / "sub"
            nested.mkdir()
            (nested / "02-hidden.md").write_text("# hidden\n", encoding="utf-8")
            self.assertNotEqual(GATE.validate_fiches(root), [])

    def test_headings_must_be_line_anchored_in_order_and_unique(self):
        base = valid_fiche_text()
        cases = {
            "inline": base.replace(
                "## 6. Precision and validation",
                "see ## 6. Precision and validation inline",
            ),
            "fenced": base.replace(
                "## 6. Precision and validation",
                "```\n## 6. Precision and validation\n```",
            ),
            "duplicate": base + "\n## 6. Precision and validation\n",
            "out_of_order": base.replace(
                "## 6. Precision and validation\n" + GATE.SECTION7_VARIANTS[0],
                GATE.SECTION7_VARIANTS[0] + "\n## 6. Precision and validation",
            ),
        }
        for label, text in cases.items():
            with self.subTest(label=label), tempfile.TemporaryDirectory() as tmp:
                write_fiche(Path(tmp), text=text)
                self.assertNotEqual(GATE.validate_fiches(Path(tmp)), [])

    def test_statut_must_be_an_anchored_header_line(self):
        text = valid_fiche_text().replace(
            "- Statut : APPROUVEE", "Le Statut : APPROUVEE est mentionne ici."
        )
        with tempfile.TemporaryDirectory() as tmp:
            write_fiche(Path(tmp), text=text)
            self.assertNotEqual(GATE.validate_fiches(Path(tmp)), [])

    def test_bold_statut_header_is_accepted(self):
        text = valid_fiche_text().replace("- Statut : APPROUVEE", "**Statut :** DRAFT")
        with tempfile.TemporaryDirectory() as tmp:
            write_fiche(Path(tmp), text=text)
            self.assertEqual(GATE.validate_fiches(Path(tmp)), [])

    def test_punctuation_only_doi_suffix_is_not_a_reference(self):
        text = valid_fiche_text().replace(
            "DOI: 10.1016/0045-7825(74)90029-2", "DOI: 10.1016/."
        )
        with tempfile.TemporaryDirectory() as tmp:
            write_fiche(Path(tmp), text=text)
            self.assertNotEqual(GATE.validate_fiches(Path(tmp)), [])

    def test_short_isbn_is_not_a_reference(self):
        text = valid_fiche_text().replace(
            "DOI: 10.1016/0045-7825(74)90029-2", "ISBN 123456789"
        )
        with tempfile.TemporaryDirectory() as tmp:
            write_fiche(Path(tmp), text=text)
            self.assertNotEqual(GATE.validate_fiches(Path(tmp)), [])

    def test_isbn13_reference_is_accepted(self):
        text = valid_fiche_text().replace(
            "DOI: 10.1016/0045-7825(74)90029-2", "ISBN : 978-3-319-16873-9"
        )
        with tempfile.TemporaryDirectory() as tmp:
            write_fiche(Path(tmp), text=text)
            self.assertEqual(GATE.validate_fiches(Path(tmp)), [])

    def test_symlink_fiche_is_rejected(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            outside = root / "outside.md"
            outside.write_text(valid_fiche_text(), encoding="utf-8")
            audits = root / "docs" / "audits"
            audits.mkdir(parents=True)
            os.symlink(outside, audits / FICHE_NAME)
            self.assertNotEqual(GATE.validate_fiches(root), [])

    def test_directory_named_like_fiche_is_rejected_cleanly(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            (root / "docs" / "audits" / FICHE_NAME).mkdir(parents=True)
            self.assertNotEqual(GATE.validate_fiches(root), [])

    def test_invalid_utf8_fiche_is_an_error_not_a_traceback(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            fiche = write_fiche(root)
            fiche.write_bytes(b"# fiche \xff\xfe\n")
            self.assertNotEqual(GATE.validate_fiches(root), [])

    def test_fifo_fiche_does_not_hang_the_gate(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            audits = root / "docs" / "audits"
            audits.mkdir(parents=True)
            os.mkfifo(audits / FICHE_NAME)
            proc = run_cli(["--root", str(root), "--validate-fiches"], timeout=5)
            self.assertNotEqual(proc.returncode, 0)
            self.assertNotIn("Traceback", proc.stderr)


class RuleOfGoldOneFailClosedTests(unittest.TestCase):
    def test_body_reference_to_nonexistent_fiche_is_rejected(self):
        body = "Fiche: docs/audits/99-inexistante.md"
        errors = GATE.check_audit_gate(ROOT, [NUMERIC], body)
        self.assertEqual(len(errors), 1)

    def test_body_reference_to_report_or_readme_is_rejected(self):
        for ref in (
            "docs/audits/audit_v2.md",
            "docs/audits/README.md",
            "docs/audits/_FICHE_METHODE_TEMPLATE.md",
            "docs/audits/07-benchmarks-references.md",
        ):
            with self.subTest(ref=ref):
                errors = GATE.check_audit_gate(ROOT, [NUMERIC], "Ref " + ref)
                self.assertEqual(len(errors), 1)

    def test_body_reference_with_wrong_extension_is_rejected(self):
        for ref in (
            "docs/audits/10-thermique-chtXmd",
            "docs/audits/10-thermique-cht.md.evil",
            "docs/audits/10-thermique-cht.mdx",
        ):
            with self.subTest(ref=ref):
                errors = GATE.check_audit_gate(ROOT, [NUMERIC], "Ref " + ref)
                self.assertEqual(len(errors), 1)

    def test_changed_non_fiche_under_audits_does_not_satisfy(self):
        for changed in (
            "docs/audits/README.md",
            "docs/audits/diagram.png",
            "docs/audits/sub/01-fixture.md",
            "docs/audits/99-deleted-fiche.md",
        ):
            with self.subTest(changed=changed):
                errors = GATE.check_audit_gate(ROOT, [NUMERIC, changed], "")
                self.assertEqual(len(errors), 1)

    def test_existing_method_fiche_reference_is_accepted(self):
        body = "Fiche: docs/audits/10-thermique-cht.md (approved)."
        self.assertEqual(GATE.check_audit_gate(ROOT, [NUMERIC], body), [])
        changed = [NUMERIC, "docs/audits/11-rayonnement.md"]
        self.assertEqual(GATE.check_audit_gate(ROOT, changed, ""), [])

    def test_numeric_extensions_and_case_are_gated(self):
        for path in (
            "src/cfdx/physics/kernel.cuh",
            "src/cfdx/physics/impl.inl",
            "src/cfdx/physics/impl.tpp",
            "src/cfdx/physics/impl.cc",
            "src/cfdx/physics/impl.H",
            "src/cfdx/physics/impl.CPP",
        ):
            with self.subTest(path=path):
                errors = GATE.check_audit_gate(ROOT, [path], "")
                self.assertEqual(len(errors), 1)

    def test_git_quoted_and_dotdot_numeric_paths_are_gated(self):
        for path in (
            '"src/cfdx/physics/caf\\303\\251.h"',
            "src/cfdx/io/../physics/wall_distance.h",
            "./src/cfdx/physics/wall_distance.h",
        ):
            with self.subTest(path=path):
                errors = GATE.check_audit_gate(ROOT, [path], "")
                self.assertEqual(len(errors), 1)

    def test_api_types_are_checked(self):
        with self.assertRaises(TypeError):
            GATE.check_audit_gate(ROOT, NUMERIC, "")
        with self.assertRaises(TypeError):
            GATE.check_audit_gate(ROOT, [NUMERIC], None)
        with self.assertRaises(TypeError):
            GATE.validate_fiches(123)


class CliFailClosedTests(unittest.TestCase):
    def test_no_mode_is_not_a_pass(self):
        proc = run_cli(["--root", str(ROOT)])
        self.assertNotEqual(proc.returncode, 0)
        self.assertNotIn("AUDIT GATE PASSED", proc.stdout)

    def test_pr_body_without_changed_files_is_rejected(self):
        with tempfile.TemporaryDirectory() as tmp:
            body = Path(tmp) / "body.txt"
            body.write_text("docs/audits/10-thermique-cht.md", encoding="utf-8")
            proc = run_cli(["--root", str(ROOT), "--pr-body", str(body)])
            self.assertNotEqual(proc.returncode, 0)

    def test_abbreviations_and_duplicates_are_rejected(self):
        proc = run_cli(["--root", str(ROOT), "--validate"])
        self.assertNotEqual(proc.returncode, 0)
        proc = run_cli(["--root", str(ROOT), "--root", str(ROOT), "--validate-fiches"])
        self.assertNotEqual(proc.returncode, 0)

    def test_missing_changed_file_is_a_clean_failure(self):
        proc = run_cli(
            ["--root", str(ROOT), "--changed-files", "/nonexistent/changed.txt"]
        )
        self.assertNotEqual(proc.returncode, 0)
        self.assertNotIn("Traceback", proc.stderr)

    def test_fifo_changed_file_does_not_hang(self):
        with tempfile.TemporaryDirectory() as tmp:
            fifo = Path(tmp) / "changed.txt"
            os.mkfifo(fifo)
            proc = run_cli(
                ["--root", str(ROOT), "--changed-files", str(fifo)], timeout=5
            )
            self.assertNotEqual(proc.returncode, 0)
            self.assertNotIn("Traceback", proc.stderr)

    def test_symlink_changed_file_is_rejected(self):
        with tempfile.TemporaryDirectory() as tmp:
            target = Path(tmp) / "real.txt"
            target.write_text("README.md\n", encoding="utf-8")
            link = Path(tmp) / "changed.txt"
            os.symlink(target, link)
            proc = run_cli(["--root", str(ROOT), "--changed-files", str(link)])
            self.assertNotEqual(proc.returncode, 0)

    def test_main_accepts_argv(self):
        self.assertEqual(GATE.main(["--root", str(ROOT), "--validate-fiches"]), 0)


if __name__ == "__main__":
    unittest.main()
