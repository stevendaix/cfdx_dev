"""Validate CTest JUnit structure and declared counters before reporting PASS."""

import tempfile
import unittest
import xml.etree.ElementTree as ET
from pathlib import Path

from local_ci import native_evidence


class NativeJUnitIntegrity(unittest.TestCase):
    def test_declaration_integrity(self):
        case = '<testcase name="a" status="run" time="0.01"/>'
        skip = '<testcase name="b" status="notrun"><skipped/></testcase>'
        disabled = '<testcase name="c" status="disabled"/>'
        suite = (
            '<testsuite tests="3" failures="0" errors="0" skipped="1" disabled="1">'
            + case
            + skip
            + disabled
            + "</testsuite>"
        )
        examples = {
            "real-mixed": (suite, True),
            "group": (
                '<testsuites tests="3" failures="0" errors="0" skipped="1" disabled="1">'
                + suite
                + "</testsuites>",
                True,
            ),
            "minimal": ("<testsuite>" + case + "</testsuite>", True),
            "all-skipped": ("<testsuite>" + skip + "</testsuite>", False),
            "wrong-root": ("<unknown>" + case + "</unknown>", False),
            "bad-nesting": (
                "<testsuite><wrapper>" + case + "</wrapper></testsuite>",
                False,
            ),
            "duplicate": ("<testsuite>" + case + case + "</testsuite>", False),
            "wrong-count": (suite.replace('tests="3"', 'tests="4"'), False),
            "invalid-count": (suite.replace('tests="3"', 'tests="NaN"'), False),
            "declared-failure": (suite.replace('failures="0"', 'failures="1"'), False),
            "declared-error": (suite.replace('errors="0"', 'errors="1"'), False),
            "nan-time": (suite.replace('time="0.01"', 'time="nan"'), False),
            "negative-time": (suite.replace('time="0.01"', 'time="-1"'), False),
        }
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "ctest.xml"
            for label, (xml, passed) in examples.items():
                with self.subTest(label=label):
                    ET.fromstring(xml)
                    path.write_text(xml, encoding="utf-8")
                    evidence = native_evidence(path)
                    actual = evidence.get("passed", 0) > 0 and not evidence["invalid"]
                    self.assertEqual(actual, passed, evidence)

    def test_terminal_marker_scope_and_status(self):
        pass_case = '<testcase name="pass" status="run" time="0.01"/>'
        suspect = {
            "nested-failure": '<testcase name="bad" status="run"><wrapper><failure/></wrapper></testcase>',
            "nested-error": '<testcase name="bad" status="run"><wrapper><error/></wrapper></testcase>',
            "suite-failure": '<failure message="not attached to a testcase"/>',
            "unknown-skip": '<testcase name="bad" status="unknown"><skipped/></testcase>',
            "run-skip": '<testcase name="bad" status="run"><skipped/></testcase>',
            "duplicate-skip": '<testcase name="bad" status="notrun"><skipped/><skipped/></testcase>',
            "disabled-skip": '<testcase name="bad" status="disabled"><skipped/></testcase>',
        }
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "ctest.xml"
            for label, xml in suspect.items():
                with self.subTest(label=label):
                    path.write_text(
                        "<testsuite>" + pass_case + xml + "</testsuite>",
                        encoding="utf-8",
                    )
                    evidence = native_evidence(path)
                    self.assertGreater(evidence["invalid"], 0, evidence)

    def test_selected_inventory_requires_every_name_even_disabled(self):
        cases = (
            '<testcase name="a" status="run"/><testcase name="b" status="disabled"/>'
        )
        expected = {"a", "b"}
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "ctest.xml"
            for label, content, valid in (
                ("complete", cases, True),
                ("missing-disabled", cases.split('<testcase name="b"')[0], False),
                ("unexpected", cases.replace('name="b"', 'name="c"'), False),
                ("extra", cases + '<testcase name="c" status="run"/>', False),
            ):
                with self.subTest(label=label):
                    path.write_text(
                        "<testsuite>" + content + "</testsuite>", encoding="utf-8"
                    )
                    result = native_evidence(path, expected)
                    self.assertEqual(result["invalid"] == 0, valid, result)
