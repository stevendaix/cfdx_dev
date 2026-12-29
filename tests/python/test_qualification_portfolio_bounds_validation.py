"""Hostile portfolio inputs must fail closed, never crash or become PASS."""

from __future__ import annotations

import copy
import importlib.util
import json
import sys
import tempfile
import unittest
from pathlib import Path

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


class PortfolioBoundsTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.base = Path(self.tmp.name)

    def write(self, name: str, text: str) -> Path:
        path = self.base / name
        path.write_text(text, encoding="utf-8")
        return path

    def test_malformed_registry_and_links_raise_portfolio_error(self):
        registry = copy.deepcopy(REGISTRY)
        registry["cases"][0] = "not-a-case"
        with self.assertRaises(portfolio.PortfolioError):
            portfolio.validate_links(registry, LINKS)

        links = copy.deepcopy(LINKS)
        links["schema_version"] = True
        with self.assertRaises(portfolio.PortfolioError):
            portfolio.validate_links(REGISTRY, links)

        links = copy.deepcopy(LINKS)
        links["unregistered_backlog"][0]["id"] = ["x"]
        with self.assertRaises(portfolio.PortfolioError):
            portfolio.validate_links(REGISTRY, links)

        links = copy.deepcopy(LINKS)
        del links["unregistered_backlog"][0]["domain"]
        with self.assertRaises(portfolio.PortfolioError):
            portfolio.make_portfolio(REGISTRY, links, set(), {}, self.base / "none")

        links = copy.deepcopy(LINKS)
        links["unregistered_backlog"][0]["existing_checks"] = ["a", "a"]
        with self.assertRaises(portfolio.PortfolioError):
            portfolio.validate_links(REGISTRY, links)

    def test_hostile_text_is_rejected_without_echo(self):
        links = copy.deepcopy(LINKS)
        links["cases"]["LAM-COUETTE"]["next_action"] = "\x1b[31m\u202e" + "A" * 5000
        with self.assertRaises(portfolio.PortfolioError) as caught:
            portfolio.validate_links(REGISTRY, links)
        self.assertNotIn("\x1b", str(caught.exception))
        self.assertLess(len(str(caught.exception)), 200)

        registry = copy.deepcopy(REGISTRY)
        registry["cases"][0]["status"] = ["PASS"]
        with self.assertRaises(portfolio.PortfolioError):
            portfolio.make_portfolio(registry, LINKS, set(), {}, self.base / "none")

        with self.assertRaises(portfolio.PortfolioError):
            portfolio.make_portfolio(
                REGISTRY,
                LINKS,
                set(),
                {},
                self.base / "none",
                source_revision="x`\n# injected",
            )

    def test_manifest_disabled_parsing_is_strict(self):
        def manifest(properties) -> Path:
            return self.write(
                "manifest.json",
                json.dumps({"tests": [{"name": "t", "properties": properties}]}),
            )

        for properties in (
            "not-a-list",
            ["not-a-dict"],
            [
                {"name": "DISABLED", "value": True},
                {"name": "DISABLED", "value": False},
            ],
            [{"name": "DISABLED", "value": "maybe"}],
        ):
            with self.assertRaises(portfolio.PortfolioError):
                portfolio.read_manifest(manifest(properties))
        for value in (True, 1, "TRUE", "true", "yes", "ON"):
            self.assertEqual(
                portfolio.read_manifest(
                    manifest([{"name": "DISABLED", "value": value}])
                ),
                {"t": False},
            )
        for value in (False, 0, "FALSE", "off", "NO"):
            self.assertEqual(
                portfolio.read_manifest(
                    manifest([{"name": "DISABLED", "value": value}])
                ),
                {"t": True},
            )

    def test_junit_explicit_failure_and_unknown_status_never_pass(self):
        for xml, expected in (
            ('<testsuite><testcase name="t" status="failed"/></testsuite>', "FAIL"),
            ('<testsuite><testcase name="t" status="error"/></testsuite>', "FAIL"),
            (
                (
                    '<testsuite><testcase name="t"><system-out>'
                    "<failure/></system-out></testcase></testsuite>"
                ),
                "FAIL",
            ),
            ('<testsuite><testcase name="t" status="run"/></testsuite>', "PASS"),
        ):
            self.assertEqual(
                portfolio.read_junits([self.write("j.xml", xml)]), {"t": expected}
            )
        for xml in (
            '<testsuite><testcase name="t" status="unknown"/></testsuite>',
            "<testsuite/>",
            (
                '<?xml version="1.0"?><!DOCTYPE testsuite [<!ENTITY x "y">]>'
                '<testsuite><testcase name="&x;"/></testsuite>'
            ),
        ):
            with self.assertRaises(portfolio.PortfolioError):
                portfolio.read_junits([self.write("j.xml", xml)])

    def test_strict_json_rejects_duplicates_constants_and_deep_nesting(self):
        for text in (
            '{"a": 1, "a": 2}',
            '{"a": NaN}',
            '{"a": ' + "[" * 200 + "]" * 200 + "}",
        ):
            with self.assertRaises(portfolio.PortfolioError):
                portfolio.read_json(self.write("doc.json", text))

    def test_previous_report_structure_is_validated(self):
        board, _ = portfolio.make_portfolio(REGISTRY, LINKS, set(), {}, self.base / "n")
        for previous in (
            {"cases": "x"},
            {"cases": ["x"]},
            {"cases": [{"id": ["x"]}]},
            {"cases": [{"id": "A"}, {"id": "A"}]},
        ):
            with self.assertRaises(portfolio.PortfolioError):
                portfolio.markdown_report(board, previous)

    def test_markdown_and_csv_escape_untrusted_cells(self):
        cell = portfolio.markdown_table_cell("a|b`c<d>\x1b[31m\r\nnext")
        self.assertNotIn("\x1b", cell)
        self.assertNotIn("\n", cell)
        self.assertIn("\\|", cell)
        self.assertIn("\\`", cell)
        self.assertNotIn("<d>", cell)

        links = copy.deepcopy(LINKS)
        links["cases"]["LAM-COUETTE"]["domain_group"] = "=cmd|' /C calc'!A0"
        board, _ = portfolio.make_portfolio(REGISTRY, links, set(), {}, self.base / "n")
        out = self.base / "board.csv"
        portfolio.write_csv(out, board["cases"])
        self.assertIn("'=cmd", out.read_text(encoding="utf-8"))

    def test_atomic_write_does_not_follow_predictable_tmp_symlink(self):
        victim = self.write("victim.txt", "ORIGINAL")
        (self.base / "report.json.tmp").symlink_to(victim)
        portfolio.atomic_write(self.base / "report.json", "PAYLOAD")
        self.assertEqual(victim.read_text(encoding="utf-8"), "ORIGINAL")
        self.assertEqual(
            (self.base / "report.json").read_text(encoding="utf-8"), "PAYLOAD"
        )
        self.assertFalse((self.base / "report.json").is_symlink())

    def test_cli_strict_links_requires_manifest(self):
        code = portfolio.main(
            [
                "--evidence-dir",
                str(self.base / "none"),
                "--output-dir",
                str(self.base / "out"),
                "--strict-links",
            ]
        )
        self.assertEqual(code, 2)

    def test_cli_failure_removes_stale_reports(self):
        out = self.base / "out"
        out.mkdir()
        (out / "qualification_portfolio.md").write_text("STALE PASS", encoding="utf-8")
        bad = self.write("bad.json", "{")
        code = portfolio.main(["--registry", str(bad), "--output-dir", str(out)])
        self.assertEqual(code, 2)
        self.assertFalse((out / "qualification_portfolio.md").exists())

    def test_cli_refuses_to_overwrite_its_registry(self):
        out = self.base / "out"
        out.mkdir()
        registry_file = out / "qualification_portfolio.json"
        registry_file.write_text(json.dumps(REGISTRY), encoding="utf-8")
        code = portfolio.main(
            [
                "--registry",
                str(registry_file),
                "--evidence-dir",
                str(self.base / "none"),
                "--output-dir",
                str(out),
            ]
        )
        self.assertEqual(code, 2)
        self.assertEqual(
            json.loads(registry_file.read_text(encoding="utf-8"))["schema_version"],
            REGISTRY["schema_version"],
        )

    def test_source_archive_must_be_regular_file(self):
        with self.assertRaises(portfolio.PortfolioError):
            portfolio.file_sha256(self.base)


if __name__ == "__main__":
    unittest.main()
