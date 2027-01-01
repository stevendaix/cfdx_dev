"""Fail-closed validation tests for scripts/ci/ctest_timings.py.

The producer is CTest ``--output-junit``: a single ``<testsuite>`` root whose
direct ``<testcase>`` children carry name/classname/time/status attributes and
at most one failure/error/skipped result child. The expected-names file is
written by ctest_shard.py / qualification.py as one name per line, LF
terminated. Anything else is malformed evidence, never a guessed report.
"""

from __future__ import annotations

import importlib.util
import json
import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SCRIPT = ROOT / "scripts/ci/ctest_timings.py"
SPEC = importlib.util.spec_from_file_location("ctest_timings_validation", SCRIPT)
assert SPEC and SPEC.loader
MODULE = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(MODULE)

REAL_CTEST = """<?xml version="1.0" encoding="UTF-8"?>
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
\t\t<skipped message="SKIP_RETURN_CODE=77"/><properties/><system-out></system-out>
\t</testcase>
</testsuite>
"""


def suite(*cases: str, attrs: str = "") -> str:
    return f"<testsuite{attrs}>{''.join(cases)}</testsuite>"


def case(
    name: str = "a", time: str | None = "1", extra: str = "", child: str = ""
) -> str:
    time_attr = "" if time is None else f' time="{time}"'
    return f'<testcase name="{name}"{time_attr}{extra}>{child}</testcase>'


class SummarizeValidationTests(unittest.TestCase):
    def summarize(self, xml: str) -> dict:
        with tempfile.TemporaryDirectory() as td:
            path = Path(td) / "junit.xml"
            path.write_text(xml, encoding="utf-8")
            return MODULE.summarize([path])

    def assert_invalid(self, xml: str) -> None:
        with self.assertRaises(ValueError):
            self.summarize(xml)

    def test_real_ctest_shape_and_disabled_status(self):
        result = self.summarize(REAL_CTEST)
        self.assertEqual(result["executed"], 4)
        by_name = {r["name"]: r["status"] for r in result["failed_or_skipped"]}
        self.assertEqual(
            by_name,
            {
                "fail_test": "FAILURE",
                "disabled_test": "SKIPPED",
                "skip_test": "SKIPPED",
            },
        )

    def test_root_must_be_testsuite(self):
        self.assert_invalid(f"<results>{case()}</results>")
        self.assert_invalid(f"<testsuites>{suite(case())}</testsuites>")

    def test_nested_testcase_is_not_counted_or_accepted(self):
        self.assert_invalid(
            suite(case(child=f"<system-out>{case('hidden')}</system-out>"))
        )
        self.assert_invalid(suite(case(child=case("nested"))))
        self.assert_invalid(suite(case(), "<properties/>"))

    def test_unknown_or_duplicate_result_children_rejected(self):
        self.assert_invalid(suite(case(child="<bogus/>")))
        self.assert_invalid(suite(case(child="<failure/><error/>")))
        self.assert_invalid(suite(case(child="<failure/><failure/>")))

    def test_status_contradicting_result_child_rejected(self):
        self.assert_invalid(suite(case(extra=' status="fail"', child="<skipped/>")))
        self.assert_invalid(suite(case(extra=' status="run"', child="<failure/>")))
        self.assert_invalid(suite(case(extra=' status="disabled"', child="<skipped/>")))

    def test_duplicate_test_names_rejected(self):
        self.assert_invalid(suite(case("a"), case("a", time="2")))

    def test_same_file_twice_rejected(self):
        with tempfile.TemporaryDirectory() as td:
            path = Path(td) / "junit.xml"
            path.write_text(suite(case()), encoding="utf-8")
            with self.assertRaises(ValueError):
                MODULE.summarize([path, path])

    def test_symlink_junit_rejected(self):
        with tempfile.TemporaryDirectory() as td:
            real = Path(td) / "real.xml"
            real.write_text(suite(case()), encoding="utf-8")
            link = Path(td) / "link.xml"
            link.symlink_to(real)
            with self.assertRaises(ValueError):
                MODULE.summarize([link])

    def test_fifo_junit_rejected_without_hanging(self):
        with tempfile.TemporaryDirectory() as td:
            fifo = Path(td) / "junit.xml"
            os.mkfifo(fifo)
            with self.assertRaises(ValueError):
                MODULE.summarize([fifo])

    def test_doctype_rejected(self):
        self.assert_invalid(
            '<!DOCTYPE testsuite [<!ENTITY x "a">]>'
            + suite('<testcase name="&x;" time="1"/>')
        )

    def test_testsuite_count_attribute_must_match(self):
        self.assert_invalid(suite(case(), attrs=' tests="2"'))
        self.assert_invalid(suite(case(), attrs=' tests="x"'))
        self.assert_invalid(suite(case(), attrs=' tests="01"'))
        self.assertEqual(
            self.summarize(suite(case(), attrs=' tests="1"'))["executed"], 1
        )

    def test_time_is_required_canonical_and_bounded(self):
        for bad in (
            None,
            "",
            " 1",
            "1 ",
            "+1",
            "1_0",
            "nan",
            "inf",
            "-1",
            "1e999",
            "604801",
            "0x10",
        ):
            with self.subTest(time=bad):
                self.assert_invalid(suite(case(time=bad)))
        self.assertEqual(self.summarize(suite(case(time="0")))["executed"], 1)

    def test_name_is_canonical(self):
        for bad in ("", " a", "a ", "a&#10;b", "a&#9;b", "x" * 1025):
            with self.subTest(name=bad[:12]):
                self.assert_invalid(suite(case(name=bad)))
        self.assert_invalid(suite('<testcase time="1"/>'))

    def test_no_paths_rejected(self):
        with self.assertRaises(ValueError):
            MODULE.summarize([])


class CliValidationTests(unittest.TestCase):
    def run_cli(self, args: list[str], summary: Path | None = None):
        env = dict(os.environ)
        env.pop("GITHUB_STEP_SUMMARY", None)
        if summary is not None:
            env["GITHUB_STEP_SUMMARY"] = str(summary)
        return subprocess.run(
            [sys.executable, str(SCRIPT), *args],
            capture_output=True,
            text=True,
            timeout=15,
            env=env,
            check=False,
        )

    def assert_clean_failure(self, proc: subprocess.CompletedProcess) -> None:
        self.assertEqual(proc.returncode, 2, proc.stdout + proc.stderr)
        self.assertNotIn("Traceback", proc.stderr)

    def write_junit(self, td: str, xml: str | None = None) -> Path:
        path = Path(td) / "junit.xml"
        path.write_text(xml if xml is not None else suite(case()), encoding="utf-8")
        return path

    def test_main_accepts_argv(self):
        with tempfile.TemporaryDirectory() as td:
            junit = self.write_junit(td)
            self.assertEqual(MODULE.main([str(junit)]), 0)

    def test_coverage_exact_pass_and_unexpected_case_fails(self):
        with tempfile.TemporaryDirectory() as td:
            names = Path(td) / "names.txt"
            names.write_text("a\n", encoding="utf-8")
            junit = self.write_junit(td)
            proc = self.run_cli([str(junit), "--require-names-file", str(names)])
            self.assertEqual(proc.returncode, 0, proc.stderr)
            self.write_junit(td, suite(case("a"), case("extra", time="2")))
            proc = self.run_cli([str(junit), "--require-names-file", str(names)])
            self.assert_clean_failure(proc)
            self.assertIn("extra", proc.stderr)

    def test_names_file_shape_is_exact(self):
        with tempfile.TemporaryDirectory() as td:
            junit = self.write_junit(td, suite(case("a"), case("b", time="2")))
            names = Path(td) / "names.txt"
            for raw in (
                b"a\nb",
                b"a\r\nb\r\n",
                b"a\n\na\n",
                b"a\na\nb\n",
                b"",
                b"\n",
                b"a\nb\n\n",
                b" a\nb\n",
                b"\xff\n",
            ):
                with self.subTest(raw=raw):
                    names.write_bytes(raw)
                    proc = self.run_cli(
                        [str(junit), "--require-names-file", str(names)]
                    )
                    self.assert_clean_failure(proc)

    def test_missing_or_symlink_names_file_is_clean_failure(self):
        with tempfile.TemporaryDirectory() as td:
            junit = self.write_junit(td)
            proc = self.run_cli(
                [str(junit), "--require-names-file", str(Path(td) / "absent.txt")]
            )
            self.assert_clean_failure(proc)
            real = Path(td) / "real.txt"
            real.write_text("a\n", encoding="utf-8")
            link = Path(td) / "link.txt"
            link.symlink_to(real)
            proc = self.run_cli([str(junit), "--require-names-file", str(link)])
            self.assert_clean_failure(proc)

    def test_output_refuses_symlink_fifo_dir_and_input_alias(self):
        with tempfile.TemporaryDirectory() as td:
            junit = self.write_junit(td)
            victim = Path(td) / "victim.json"
            victim.write_text("keep\n", encoding="utf-8")
            link = Path(td) / "out.json"
            link.symlink_to(victim)
            self.assert_clean_failure(self.run_cli([str(junit), "--output", str(link)]))
            self.assertEqual(victim.read_text(encoding="utf-8"), "keep\n")
            fifo = Path(td) / "out.fifo"
            os.mkfifo(fifo)
            self.assert_clean_failure(self.run_cli([str(junit), "--output", str(fifo)]))
            self.assert_clean_failure(self.run_cli([str(junit), "--output", td]))
            before = junit.read_text(encoding="utf-8")
            self.assert_clean_failure(
                self.run_cli([str(junit), "--output", str(junit)])
            )
            self.assertEqual(junit.read_text(encoding="utf-8"), before)

    def test_output_overwrites_regular_file_atomically(self):
        with tempfile.TemporaryDirectory() as td:
            junit = self.write_junit(td)
            output = Path(td) / "nested" / "timings.json"
            proc = self.run_cli([str(junit), "--output", str(output)])
            self.assertEqual(proc.returncode, 0, proc.stderr)
            self.assertEqual(json.loads(output.read_text())["executed"], 1)
            proc = self.run_cli([str(junit), "--output", str(output)])
            self.assertEqual(proc.returncode, 0, proc.stderr)
            self.assertEqual(
                [p.name for p in output.parent.iterdir()], ["timings.json"]
            )

    def test_cli_rejects_abbreviation_and_duplicate_options(self):
        with tempfile.TemporaryDirectory() as td:
            junit = self.write_junit(td)
            self.assert_clean_failure(
                self.run_cli([str(junit), "--out", str(Path(td) / "x.json")])
            )
            self.assert_clean_failure(
                self.run_cli(
                    [
                        str(junit),
                        "--output",
                        str(Path(td) / "x.json"),
                        "--output",
                        str(Path(td) / "y.json"),
                    ]
                )
            )

    def test_huge_junit_rejected(self):
        with tempfile.TemporaryDirectory() as td:
            junit = Path(td) / "huge.xml"
            with junit.open("wb") as stream:
                stream.truncate(64 * 1024 * 1024 + 1)
            self.assert_clean_failure(self.run_cli([str(junit)]))

    def test_step_summary_refuses_symlink_fifo_and_dir(self):
        with tempfile.TemporaryDirectory() as td:
            junit = self.write_junit(td)
            victim = Path(td) / "victim.md"
            victim.write_text("keep\n", encoding="utf-8")
            link = Path(td) / "summary.md"
            link.symlink_to(victim)
            self.assert_clean_failure(self.run_cli([str(junit)], summary=link))
            self.assertEqual(victim.read_text(encoding="utf-8"), "keep\n")
            fifo = Path(td) / "summary.fifo"
            os.mkfifo(fifo)
            self.assert_clean_failure(self.run_cli([str(junit)], summary=fifo))
            self.assert_clean_failure(self.run_cli([str(junit)], summary=Path(td)))

    def test_step_summary_escapes_name_and_appends(self):
        with tempfile.TemporaryDirectory() as td:
            junit = self.write_junit(td, suite(case(name="a|b`c")))
            summary = Path(td) / "summary.md"
            summary.write_text("before\n", encoding="utf-8")
            proc = self.run_cli([str(junit)], summary=summary)
            self.assertEqual(proc.returncode, 0, proc.stderr)
            text = summary.read_text(encoding="utf-8")
            self.assertTrue(text.startswith("before\n"))
            self.assertIn(r"`a\|b\`c`", text)


if __name__ == "__main__":
    unittest.main()
