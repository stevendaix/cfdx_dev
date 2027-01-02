import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
AGG = ROOT / "scripts" / "aggregate_validation_runs.py"


class AggregateValidationRunsTest(unittest.TestCase):
    def run_agg(self, runs, output, *extra):
        return subprocess.run(
            [
                sys.executable,
                str(AGG),
                "--input-dir",
                str(runs),
                "--output",
                str(output),
                *extra,
            ],
            capture_output=True,
            text=True,
            timeout=10,
            check=False,
        )

    def make_runs(self, directory, files):
        runs = Path(directory) / "runs"
        runs.mkdir()
        for name, content in files.items():
            path = runs / name
            path.parent.mkdir(parents=True, exist_ok=True)
            if isinstance(content, bytes):
                path.write_bytes(content)
            else:
                path.write_text(content, encoding="utf-8")
        return runs

    def assert_rejected(self, files, *extra, needle=None):
        with tempfile.TemporaryDirectory() as directory:
            runs = self.make_runs(directory, files)
            output = Path(directory) / "out.csv"
            result = self.run_agg(runs, output, *extra)
            self.assertNotEqual(result.returncode, 0, result.stdout)
            self.assertNotIn("Traceback", result.stderr)
            if needle:
                self.assertIn(needle, result.stderr)
            self.assertFalse(output.exists())

    def test_valid_deterministic_and_rerun_onto_output(self):
        with tempfile.TemporaryDirectory() as directory:
            runs = self.make_runs(
                directory,
                {
                    "b.csv": "case,Cd\nb,0.2\n",
                    "a.csv": "Cd,case\n0.1,a\n",
                },
            )
            output = runs / "all.csv"
            for _ in range(2):
                result = self.run_agg(runs, output)
                self.assertEqual(result.returncode, 0, result.stderr)
            self.assertEqual(
                output.read_text(encoding="utf-8"),
                "Cd,case,source_file\n0.1,a,a.csv\n0.2,b,b.csv\n",
            )

    def test_schema_must_match_across_files(self):
        self.assert_rejected(
            {"a.csv": "case,Cd\na,0.1\n", "b.csv": "case,Cl\nb,0\n"},
            needle="schema",
        )

    def test_header_only_file_is_not_evidence(self):
        self.assert_rejected({"a.csv": "case,Cd\n"}, needle="no data rows")

    def test_padded_and_reserved_headers_rejected(self):
        for content in (
            "case, source_file\na,forged\n",
            "case, case\na,b\n",
            " case,Cd\na,0.1\n",
        ):
            with self.subTest(content=content):
                self.assert_rejected({"a.csv": content}, needle="header")

    def test_bom_nul_and_non_utf8_rejected_cleanly(self):
        for content in (
            b"\xef\xbb\xbfcase,Cd\na,0.1\n",
            b"case,Cd\na,\x00\n",
            b"case,Cd\na,\xff\n",
        ):
            with self.subTest(content=content):
                self.assert_rejected({"a.csv": content})

    def test_truncated_quoted_value_cannot_become_valid_evidence(self):
        for content in (
            'case,Cd\na,"0.1',
            'case,Cd\na,"0.1"x\n',
            '"case,Cd\na,0.1',
        ):
            with self.subTest(content=content):
                self.assert_rejected({"a.csv": content}, needle="invalid CSV")
        with tempfile.TemporaryDirectory() as directory:
            runs = self.make_runs(directory, {"a.csv": 'case,Cd\na,"0.1'})
            output = Path(directory) / "all.csv"
            output.write_text("unchanged\n", encoding="utf-8")
            result = self.run_agg(runs, output)
            self.assertNotEqual(result.returncode, 0)
            self.assertEqual(output.read_text(encoding="utf-8"), "unchanged\n")

    def test_valid_quoted_fields_remain_supported(self):
        with tempfile.TemporaryDirectory() as directory:
            runs = self.make_runs(
                directory,
                {"a.csv": 'case,Cd,note\n"a","0.1","quoted ""text"", comma"\n'},
            )
            output = Path(directory) / "all.csv"
            result = self.run_agg(runs, output)
            self.assertEqual(result.returncode, 0, result.stderr)
            self.assertEqual(
                output.read_text(encoding="utf-8"),
                'case,Cd,note,source_file\na,0.1,"quoted ""text"", comma",a.csv\n',
            )

    def test_pattern_cannot_escape_input_dir(self):
        self.assert_rejected(
            {"a.csv": "case\na\n"},
            "--pattern",
            "../runs/*.csv",
            needle="pattern",
        )
        self.assert_rejected(
            {"a.csv": "case\na\n"}, "--pattern", "/*.csv", needle="pattern"
        )

    def test_key_arguments_validated(self):
        self.assert_rejected(
            {"a.csv": "case\na\n"}, "--key", "case", "case", needle="key"
        )
        self.assert_rejected(
            {"a.csv": "case\na\n"}, "--key", "source_file", needle="key"
        )
        self.assert_rejected({"a.csv": "case\na\n"}, "--key", "missing", needle="key")

    def test_padded_key_value_rejected(self):
        self.assert_rejected({"a.csv": "case,Cd\n a,0.1\n"}, needle="key")

    def test_symlink_and_fifo_inputs_rejected(self):
        with tempfile.TemporaryDirectory() as directory:
            runs = self.make_runs(directory, {})
            outside = Path(directory) / "outside.csv"
            outside.write_text("case\nx\n", encoding="utf-8")
            (runs / "link.csv").symlink_to(outside)
            result = self.run_agg(runs, Path(directory) / "out.csv")
            self.assertNotEqual(result.returncode, 0)
            self.assertIn("regular", result.stderr)
        with tempfile.TemporaryDirectory() as directory:
            runs = self.make_runs(directory, {})
            os.mkfifo(runs / "a.csv")
            result = self.run_agg(runs, Path(directory) / "out.csv")
            self.assertNotEqual(result.returncode, 0)
            self.assertIn("regular", result.stderr)

    def test_output_aliases_of_inputs_rejected_and_input_preserved(self):
        with tempfile.TemporaryDirectory() as directory:
            runs = self.make_runs(
                directory, {"a.csv": "case\na\n", "b.csv": "case\nb\n"}
            )
            output = Path(directory) / "out.csv"
            output.symlink_to(runs / "a.csv")
            result = self.run_agg(runs, output)
            self.assertNotEqual(result.returncode, 0)
            self.assertEqual((runs / "a.csv").read_text(encoding="utf-8"), "case\na\n")
        with tempfile.TemporaryDirectory() as directory:
            runs = self.make_runs(directory, {"a.csv": "case\na\n"})
            output = Path(directory) / "out.csv"
            os.link(runs / "a.csv", output)
            result = self.run_agg(runs, output)
            self.assertNotEqual(result.returncode, 0)
            self.assertEqual((runs / "a.csv").read_text(encoding="utf-8"), "case\na\n")

    def test_cli_abbreviations_and_duplicate_options_rejected(self):
        with tempfile.TemporaryDirectory() as directory:
            runs = self.make_runs(directory, {"a.csv": "case\na\n"})
            result = subprocess.run(
                [
                    sys.executable,
                    str(AGG),
                    "--input",
                    str(runs),
                    "--out",
                    str(Path(directory) / "out.csv"),
                ],
                capture_output=True,
                text=True,
                timeout=10,
                check=False,
            )
            self.assertNotEqual(result.returncode, 0)
            result = self.run_agg(
                runs,
                Path(directory) / "out.csv",
                "--output",
                str(Path(directory) / "other.csv"),
            )
            self.assertNotEqual(result.returncode, 0)
            self.assertFalse((Path(directory) / "other.csv").exists())


if __name__ == "__main__":
    unittest.main()
