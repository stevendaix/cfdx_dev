"""Full-audit regressions: producer-exact inputs, never a guessed PASS."""

from __future__ import annotations

import contextlib
import copy
import importlib.util
import io
import json
import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path
from unittest import mock

ROOT = Path(__file__).resolve().parents[2]
sys.path.append(str(ROOT / "scripts"))
SPEC = importlib.util.spec_from_file_location(
    "qualification_portfolio", ROOT / "scripts/qualification_portfolio.py"
)
assert SPEC is not None and SPEC.loader is not None
portfolio = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(portfolio)

REGISTRY = portfolio.read_json(portfolio.REGISTRY)
LINKS = portfolio.read_json(portfolio.LINKS)
REAL_CTEST_JUNIT = """<?xml version="1.0" encoding="UTF-8"?>
<testsuite name="(empty)" tests="4" failures="1" disabled="1" skipped="1"
\thostname="" time="0" timestamp="2027-01-01T14:01:10">
\t<testcase name="pass_test" classname="pass_test" time="0.0107" status="run">
\t\t<properties/><system-out></system-out>
\t</testcase>
\t<testcase name="fail_test" classname="fail_test" time="0.0127" status="fail">
\t\t<failure message="Failed"/><properties/><system-out></system-out>
\t</testcase>
\t<testcase name="disabled_test" classname="disabled_test" time="0" status="disabled">
\t\t<properties/><system-out>Disabled</system-out>
\t</testcase>
\t<testcase name="skip_test" classname="skip_test" time="0.0023" status="notrun">
\t\t<skipped message="skipped by return code"/><properties/><system-out></system-out>
\t</testcase>
</testsuite>
"""


class PortfolioValidationTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.base = Path(self.tmp.name)
        self.env = mock.patch.dict(os.environ)
        self.env.start()
        self.addCleanup(self.env.stop)
        os.environ.pop("GITHUB_STEP_SUMMARY", None)
        os.environ.pop("GITHUB_SHA", None)

    def write(self, name: str, data: str | bytes) -> Path:
        path = self.base / name
        if isinstance(data, bytes):
            path.write_bytes(data)
        else:
            path.write_text(data, encoding="utf-8")
        return path

    def test_real_ctest_junit_disabled_is_not_an_input_error(self):
        results = portfolio.read_junits([self.write("ctest.xml", REAL_CTEST_JUNIT)])
        self.assertEqual(
            results,
            {
                "pass_test": "PASS",
                "fail_test": "FAIL",
                "disabled_test": "DISABLED",
                "skip_test": "SKIPPED",
            },
        )
        self.assertEqual(
            portfolio.aggregate_status({"disabled_test": "DISABLED"}), "DISABLED"
        )

    def test_junit_declared_counts_must_match_testcases(self):
        for xml in (
            '<testsuite tests="99" failures="98"><testcase name="t" status="run"/></testsuite>',
            '<testsuite tests="x"><testcase name="t" status="run"/></testsuite>',
            '<testsuite tests="1" failures="-1"><testcase name="t" status="run"/></testsuite>',
            '<testsuite tests="01"><testcase name="t" status="run"/></testsuite>',
            '<testsuite tests="1" skipped="1"><testcase name="t" status="run"/></testsuite>',
            '<testsuite tests="1" disabled="1"><testcase name="t" status="run"/></testsuite>',
            '<testsuites tests="5"><testsuite tests="1"><testcase name="t" status="run"/></testsuite></testsuites>',
        ):
            with self.subTest(xml=xml), self.assertRaises(portfolio.PortfolioError):
                portfolio.read_junits([self.write("counts.xml", xml)])
        # Minimal JUnit without declared counts stays accepted (existing contract).
        self.assertEqual(
            portfolio.read_junits(
                [
                    self.write(
                        "minimal.xml", '<testsuite><testcase name="t"/></testsuite>'
                    )
                ]
            ),
            {"t": "PASS"},
        )

    def test_junit_unknown_child_and_utf16_doctype_rejected(self):
        with self.assertRaises(portfolio.PortfolioError):
            portfolio.read_junits(
                [
                    self.write(
                        "bogus.xml",
                        '<testsuite><testcase name="t" status="run"><bogus/></testcase></testsuite>',
                    )
                ]
            )
        utf16 = (
            '<?xml version="1.0" encoding="UTF-16"?>'
            '<!DOCTYPE testsuite [<!ENTITY x "expanded">]>'
            '<testsuite><testcase name="&x;" status="run"/></testsuite>'
        ).encode("utf-16")
        with self.assertRaises(portfolio.PortfolioError):
            portfolio.read_junits([self.write("utf16.xml", utf16)])

    def test_junit_duplicate_path_and_cumulative_cap_rejected(self):
        path = self.write(
            "dup.xml", '<testsuite><testcase name="t" status="run"/></testsuite>'
        )
        with self.assertRaises(portfolio.PortfolioError):
            portfolio.read_junits([path, path])
        first = self.write(
            "a.xml", '<testsuite><testcase name="a"/><testcase name="b"/></testsuite>'
        )
        second = self.write(
            "b.xml", '<testsuite><testcase name="c"/><testcase name="d"/></testsuite>'
        )
        with (
            mock.patch.object(portfolio, "MAX_JUNIT_CASES", 3),
            self.assertRaises(portfolio.PortfolioError),
        ):
            portfolio.read_junits([first, second])

    def test_manifest_kind_and_version_are_checked(self):
        for doc in (
            {"kind": "other", "tests": [{"name": "t"}]},
            {"kind": "ctestInfo", "version": {"major": 99}, "tests": [{"name": "t"}]},
            {"kind": "ctestInfo", "version": {"major": True}, "tests": [{"name": "t"}]},
            {"kind": "ctestInfo", "version": "1", "tests": [{"name": "t"}]},
        ):
            with self.subTest(doc=doc), self.assertRaises(portfolio.PortfolioError):
                portfolio.read_manifest(self.write("manifest.json", json.dumps(doc)))
        real = {
            "kind": "ctestInfo",
            "version": {"major": 1, "minor": 0},
            "tests": [{"name": "t"}],
        }
        self.assertEqual(
            portfolio.read_manifest(self.write("real.json", json.dumps(real))),
            {"t": True},
        )

    def test_registry_schema_status_and_links_shape_are_exact(self):
        registry = copy.deepcopy(REGISTRY)
        registry["schema_version"] = "999"
        with self.assertRaises(portfolio.PortfolioError):
            portfolio.validate_links(registry, LINKS)
        registry = copy.deepcopy(REGISTRY)
        registry["cases"][0]["status"] = "GREEN"
        with self.assertRaises(portfolio.PortfolioError):
            portfolio.validate_links(registry, LINKS)
        registry = copy.deepcopy(REGISTRY)
        del registry["cases"][0]["status"]
        with self.assertRaises(portfolio.PortfolioError):
            portfolio.validate_links(registry, LINKS)
        links = copy.deepcopy(LINKS)
        links["extra"] = 1
        with self.assertRaises(portfolio.PortfolioError):
            portfolio.validate_links(REGISTRY, links)
        links = copy.deepcopy(LINKS)
        links["cases"]["LAM-COUETTE"]["bogus_key"] = "x"
        with self.assertRaises(portfolio.PortfolioError):
            portfolio.validate_links(REGISTRY, links)

    def test_strict_json_rejects_overflow_huge_int_and_surrogate(self):
        for text in ('{"a": 1e999}', '{"a": ' + "1" * 5000 + "}", '{"a": "\\ud800"}'):
            with (
                self.subTest(text=text[:30]),
                self.assertRaises(portfolio.PortfolioError),
            ):
                portfolio.read_json(self.write("doc.json", text))

    def test_input_symlinks_and_empty_archive_rejected(self):
        registry_link = self.base / "registry.json"
        registry_link.symlink_to(portfolio.REGISTRY)
        with self.assertRaises(portfolio.PortfolioError):
            portfolio.read_json(registry_link)
        junit = self.write("real.xml", '<testsuite><testcase name="t"/></testsuite>')
        junit_link = self.base / "link.xml"
        junit_link.symlink_to(junit)
        with self.assertRaises(portfolio.PortfolioError):
            portfolio.read_junits([junit_link])
        archive = self.write("source.zip", b"PK\x03\x04payload")
        archive_link = self.base / "archive.zip"
        archive_link.symlink_to(archive)
        with self.assertRaises(portfolio.PortfolioError):
            portfolio.file_sha256(archive_link)
        with self.assertRaises(portfolio.PortfolioError):
            portfolio.file_sha256(self.write("empty.zip", b""))

    def test_evidence_dir_must_be_a_real_directory_when_present(self):
        evidence_file = self.write("evidence", "not a directory")
        with self.assertRaises(portfolio.PortfolioError):
            portfolio.make_portfolio(REGISTRY, LINKS, set(), {}, evidence_file)
        real = self.base / "real-evidence"
        real.mkdir()
        link = self.base / "evidence-link"
        link.symlink_to(real, target_is_directory=True)
        with self.assertRaises(portfolio.PortfolioError):
            portfolio.make_portfolio(REGISTRY, LINKS, set(), {}, link)

    def test_markdown_cells_cannot_inject_links_or_images(self):
        links = copy.deepcopy(LINKS)
        links["cases"]["LAM-COUETTE"]["domain_group"] = (
            "[click](https://example.invalid) ![img](https://example.invalid/x.png)"
        )
        board, _ = portfolio.make_portfolio(
            REGISTRY, links, set(), {}, self.base / "none"
        )
        md = portfolio.markdown_report(board)
        self.assertNotIn("[click](", md)
        self.assertNotIn("![img](", md)
        self.assertIn("\\[click\\]", md)

    def test_previous_report_schema_statuses_and_removed_case(self):
        board, _ = portfolio.make_portfolio(
            REGISTRY, LINKS, set(), {}, self.base / "none"
        )
        with self.assertRaises(portfolio.PortfolioError):
            portfolio.markdown_report(board, {"schema": "other", "cases": []})
        previous = copy.deepcopy(board)
        del previous["cases"][0]["contract_status"]
        with self.assertRaises(portfolio.PortfolioError):
            portfolio.markdown_report(board, previous)
        previous = copy.deepcopy(board)
        previous["cases"][0]["contract_status"] = "GREEN"
        with self.assertRaises(portfolio.PortfolioError):
            portfolio.markdown_report(board, previous)
        previous = copy.deepcopy(board)
        previous["cases"].append(
            {
                "id": "REMOVED-CASE",
                "registry_status": "PASS",
                "contract_status": "PASS",
                "campaign_status": "PASS",
                "physical_evidence_status": "EVIDENCE_GATES_PASS",
            }
        )
        md = portfolio.markdown_report(board, previous)
        self.assertIn("REMOVED-CASE", md)
        self.assertIn("retiré", md)

    def test_unhashable_statuses_raise_portfolio_error_not_type_error(self):
        registry = copy.deepcopy(REGISTRY)
        registry["cases"][0]["status"] = ["PASS"]
        with self.assertRaises(portfolio.PortfolioError):
            portfolio.validate_links(registry, LINKS)
        with self.assertRaises(portfolio.PortfolioError):
            portfolio.aggregate_status({"t": ["PASS"]})
        board, _ = portfolio.make_portfolio(
            REGISTRY, LINKS, set(), {}, self.base / "none"
        )
        previous = copy.deepcopy(board)
        previous["cases"][0]["contract_status"] = ["PASS"]
        with self.assertRaises(portfolio.PortfolioError):
            portfolio.markdown_report(board, previous)

    def test_malformed_report_and_csv_row_raise_portfolio_error(self):
        with self.assertRaises(portfolio.PortfolioError):
            portfolio.markdown_report({})
        with self.assertRaises(portfolio.PortfolioError):
            portfolio._csv_payload([{"id": "x"}])

    def test_atomic_write_refuses_symlink_target_parent_and_surrogate(self):
        victim = self.write("victim.txt", "ORIGINAL")
        target_link = self.base / "report.txt"
        target_link.symlink_to(victim)
        with self.assertRaises(portfolio.PortfolioError):
            portfolio.atomic_write(target_link, "PAYLOAD")
        self.assertEqual(victim.read_text(encoding="utf-8"), "ORIGINAL")
        parent_link = self.base / "parent-link"
        parent_link.symlink_to(self.base, target_is_directory=True)
        with self.assertRaises(portfolio.PortfolioError):
            portfolio.atomic_write(parent_link / "new.txt", "PAYLOAD")
        self.assertFalse((self.base / "new.txt").exists())
        with self.assertRaises(portfolio.PortfolioError):
            portfolio.atomic_write(self.base / "surrogate.txt", "\ud800")

    def test_cli_abbreviation_duplicate_unknown_and_empty_are_code_2(self):
        out = self.base / "out"
        cases = (
            ["--out", str(out)],
            ["--output-dir", str(out), "--output-dir", str(self.base / "other")],
            ["--output-dir", str(out), "--strict-links", "--strict-links"],
            ["--output-dir", str(out), "--bogus"],
            ["--output-dir", str(out), "--source-revision", ""],
            ["--output-dir"],
            "not-a-list",
            [123],
        )
        for argv in cases:
            with self.subTest(argv=argv), contextlib.redirect_stderr(io.StringIO()):
                self.assertEqual(portfolio.main(argv), 2)
        cwd = Path.cwd()
        os.chdir(self.base)
        try:
            with contextlib.redirect_stderr(io.StringIO()):
                self.assertEqual(portfolio.main(["--output-dir="]), 2)
            self.assertFalse((self.base / "qualification_portfolio.md").exists())
        finally:
            os.chdir(cwd)
        with contextlib.redirect_stdout(io.StringIO()):
            self.assertEqual(portfolio.main(["--help"]), 0)

    def test_empty_github_sha_env_means_absent_revision(self):
        os.environ["GITHUB_SHA"] = ""
        out = self.base / "out"
        code = portfolio.main(
            ["--evidence-dir", str(self.base / "none"), "--output-dir", str(out)]
        )
        self.assertEqual(code, 0)
        report = json.loads((out / "qualification_portfolio.json").read_text())
        self.assertIsNone(report["provenance"]["declared_source_revision"])

    def test_output_and_summary_symlinks_are_not_followed(self):
        real = self.base / "real"
        real.mkdir()
        link = self.base / "out-link"
        link.symlink_to(real, target_is_directory=True)
        with contextlib.redirect_stderr(io.StringIO()):
            code = portfolio.main(
                [
                    "--evidence-dir",
                    str(self.base / "none"),
                    "--output-dir",
                    str(link / "board"),
                ]
            )
        self.assertEqual(code, 2)
        self.assertFalse((real / "board").exists())

        victim = self.write("victim.txt", "ORIGINAL")
        summary_link = self.base / "summary"
        summary_link.symlink_to(victim)
        os.environ["GITHUB_STEP_SUMMARY"] = str(summary_link)
        with contextlib.redirect_stderr(io.StringIO()):
            code = portfolio.main(
                [
                    "--evidence-dir",
                    str(self.base / "none"),
                    "--output-dir",
                    str(self.base / "board"),
                ]
            )
        self.assertEqual(code, 2)
        self.assertEqual(victim.read_text(encoding="utf-8"), "ORIGINAL")

    def test_summary_inside_evidence_or_output_is_refused(self):
        evidence = self.base / "evidence"
        evidence.mkdir()
        victim = evidence / "keep.txt"
        victim.write_text("EVIDENCE", encoding="utf-8")
        os.environ["GITHUB_STEP_SUMMARY"] = str(victim)
        with contextlib.redirect_stderr(io.StringIO()):
            code = portfolio.main(
                [
                    "--evidence-dir",
                    str(evidence),
                    "--output-dir",
                    str(self.base / "board"),
                ]
            )
        self.assertEqual(code, 2)
        self.assertEqual(victim.read_text(encoding="utf-8"), "EVIDENCE")

    def test_stale_fifo_removed_and_stale_directory_is_reported(self):
        bad = self.write("bad.json", "{")
        out = self.base / "fifo-out"
        out.mkdir()
        os.mkfifo(out / "qualification_portfolio.md")
        with contextlib.redirect_stderr(io.StringIO()):
            code = portfolio.main(["--registry", str(bad), "--output-dir", str(out)])
        self.assertEqual(code, 2)
        self.assertFalse((out / "qualification_portfolio.md").exists())

        out = self.base / "dir-out"
        (out / "qualification_portfolio.md").mkdir(parents=True)
        stderr = io.StringIO()
        with contextlib.redirect_stderr(stderr):
            code = portfolio.main(["--registry", str(bad), "--output-dir", str(out)])
        self.assertEqual(code, 2)
        self.assertTrue((out / "qualification_portfolio.md").is_dir())
        self.assertIn("stale", stderr.getvalue())

    def test_strict_links_also_covers_backlog_anchors(self):
        anchors = {
            name
            for info in LINKS["cases"].values()
            for name in info["contract_tests"] + info["campaign_tests"]
        }
        manifest = self.write(
            "manifest.json",
            json.dumps({"tests": [{"name": name} for name in sorted(anchors)]}),
        )
        out = self.base / "board"
        code = portfolio.main(
            [
                "--ctest-manifest",
                str(manifest),
                "--evidence-dir",
                str(self.base / "none"),
                "--output-dir",
                str(out),
                "--strict-links",
            ]
        )
        self.assertEqual(code, 2)
        report = json.loads((out / "qualification_portfolio.json").read_text())
        self.assertTrue(report["summary"]["backlog_missing_ctest_anchors"])

    def test_script_imports_evidence_gate_from_its_own_directory(self):
        code = (
            "import importlib.util, sys;"
            "spec = importlib.util.spec_from_file_location('qp', sys.argv[1]);"
            "module = importlib.util.module_from_spec(spec);"
            "spec.loader.exec_module(module);"
            "print(module.evidence_gate.__file__)"
        )
        result = subprocess.run(
            [
                sys.executable,
                "-c",
                code,
                str(ROOT / "scripts/qualification_portfolio.py"),
            ],
            cwd=self.base,
            capture_output=True,
            text=True,
            timeout=30,
            check=False,
        )
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(
            Path(result.stdout.strip()),
            ROOT / "scripts/qualification_evidence_gate.py",
        )


if __name__ == "__main__":
    unittest.main()
