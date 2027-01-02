import json
import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
CMP = ROOT / "scripts" / "compare_validation_results.py"

COMPUTED = "case,Cd,Cl\na,0.12,1e-6\n"
REFERENCE = "case,Cd,Cl\na,0.12,0\n"


class CompareValidationResultsTest(unittest.TestCase):
    def run_cmp(self, computed, reference, *extra, qoi=("Cd",)):
        return subprocess.run(
            [
                sys.executable,
                str(CMP),
                "--computed",
                str(computed),
                "--reference",
                str(reference),
                "--qoi",
                *qoi,
                *extra,
            ],
            capture_output=True,
            text=True,
            timeout=10,
            check=False,
        )

    def make_inputs(self, directory, computed=COMPUTED, reference=REFERENCE):
        base = Path(directory)
        computed_path = base / "computed.csv"
        reference_path = base / "reference.csv"
        for path, content in ((computed_path, computed), (reference_path, reference)):
            if isinstance(content, bytes):
                path.write_bytes(content)
            else:
                path.write_text(content, encoding="utf-8")
        return computed_path, reference_path

    def assert_rejected(self, computed=COMPUTED, reference=REFERENCE, qoi=("Cd",)):
        with tempfile.TemporaryDirectory() as directory:
            computed_path, reference_path = self.make_inputs(
                directory, computed, reference
            )
            output = Path(directory) / "report.json"
            result = self.run_cmp(
                computed_path, reference_path, "--output", str(output), qoi=qoi
            )
            self.assertNotEqual(result.returncode, 0, result.stdout)
            self.assertNotIn("Traceback", result.stderr)
            self.assertFalse(output.exists())

    def test_valid_comparison_zero_reference_and_aggregated_input(self):
        with tempfile.TemporaryDirectory() as directory:
            # aggregate_validation_runs.py appends a source_file provenance
            # column; the documented pipeline must be able to compare it.
            computed, reference = self.make_inputs(
                directory,
                "case,Cd,Cl,source_file\na,0.12,1e-6,run-a.csv\n",
                REFERENCE,
            )
            output = Path(directory) / "nested" / "report.json"
            result = self.run_cmp(
                computed, reference, "--output", str(output), qoi=("Cd", "Cl")
            )
            self.assertEqual(result.returncode, 0, result.stderr)
            report = json.loads(output.read_text(encoding="utf-8"))
            self.assertEqual(report["results"][0]["absolute_error"], 0.0)
            self.assertIsNone(report["results"][1]["relative_error"])

    def test_empty_evidence_is_not_a_successful_comparison(self):
        for content in ("case,Cd\n", "case,Cd"):
            with self.subTest(content=content):
                self.assert_rejected(content, content)

    def test_duplicate_and_malformed_headers_rejected(self):
        for content in (
            "case,Cd,Cd\na,9.9,0.12\n",  # last duplicate silently wins
            "case,case,Cd\na,b,0.12\n",
            " case,Cd\na,0.12\n",
            "case,Cd,\na,0.12,0.3\n",
            "case, Cd\na,0.12\n",
        ):
            with self.subTest(content=content):
                self.assert_rejected(computed=content)

    def test_row_shape_and_case_identifiers_validated(self):
        for content in (
            "case,Cd,Cl\na,0.12,0,extra\n",  # more fields than header
            "case,Cd,Cl\na,0.12\n",  # fewer fields than header
            "case,Cd\n,0.12\n",
            "case,Cd\n  ,0.12\n",
            "case,Cd\n a,0.12\n",
            "case,Cd\na,0.12\na,0.13\n",
        ):
            with self.subTest(content=content):
                self.assert_rejected(computed=content)

    def test_qoi_values_must_be_strict_finite_decimals(self):
        for value in ("nan", "inf", "1e999", "1_0", " 0.12", "0.12 ", "0x10", ""):
            with self.subTest(value=value):
                self.assert_rejected(computed=f"case,Cd\na,{value}\n")
        # Non-numeric values in non-provenance columns stay rejected.
        self.assert_rejected(computed="case,Cd,notes\na,0.12,hello\n")

    def test_nonzero_decimal_must_not_silently_underflow_to_zero(self):
        for value in (
            "1e-400",
            "-1e-400",
            "+2e-324",
            "-2e-324",
            ".01e-400",
            "-9e-999999",
        ):
            with self.subTest(value=value, input="computed"):
                self.assert_rejected(
                    computed=f"case,Cd\na,{value}\n", reference="case,Cd\na,0\n"
                )
            with self.subTest(value=value, input="reference"):
                self.assert_rejected(
                    computed="case,Cd\na,0\n", reference=f"case,Cd\na,{value}\n"
                )

    def test_exact_zero_and_representable_subnormal_remain_valid(self):
        for value in (
            "0",
            "-0.0",
            "+0e-999999",
            "0.000e500",
            "5e-324",
            "-5e-324",
            "3e-324",
        ):
            with self.subTest(value=value), tempfile.TemporaryDirectory() as directory:
                computed, reference = self.make_inputs(
                    directory, f"case,Cd\na,{value}\n", "case,Cd\na,0\n"
                )
                result = self.run_cmp(computed, reference)
                self.assertEqual(result.returncode, 0, result.stderr)
                row = json.loads(result.stdout)["results"][0]
                self.assertEqual(row["computed"], float(value))
                self.assertEqual(row["absolute_error"], abs(float(value)))
                self.assertIsNone(row["relative_error"])

    def test_bom_nul_non_utf8_and_bad_quoting_rejected_cleanly(self):
        for content in (
            b"\xef\xbb\xbfcase,Cd\na,0.12\n",
            b"case,Cd\na,\x00\n",
            b"case,Cd\na,\xff\n",
            'case,Cd\n"a"x,0.12\n',
        ):
            with self.subTest(content=content):
                self.assert_rejected(computed=content)

    def test_missing_case_qoi_and_mismatch_rejected_cleanly(self):
        self.assert_rejected(reference="case,Cd\nb,0.12\n")
        self.assert_rejected(qoi=("Cm",))
        self.assert_rejected(reference="case,Cl\na,0\n")

    def test_derived_errors_must_stay_finite(self):
        self.assert_rejected(
            computed="case,Cd\na,1e308\n", reference="case,Cd\na,-1e308\n"
        )
        self.assert_rejected(
            computed="case,Cd\na,1.0\n", reference="case,Cd\na,1e-320\n"
        )

    def test_qoi_arguments_validated(self):
        for qoi in (("Cd", "Cd"), ("case",), ("source_file",), (" Cd",), ("",)):
            with self.subTest(qoi=qoi):
                self.assert_rejected(qoi=qoi)

    def test_cli_abbreviations_and_duplicate_options_rejected(self):
        with tempfile.TemporaryDirectory() as directory:
            computed, reference = self.make_inputs(directory)
            output = Path(directory) / "report.json"
            result = subprocess.run(
                [
                    sys.executable,
                    str(CMP),
                    "--comp",
                    str(computed),
                    "--ref",
                    str(reference),
                    "--qoi",
                    "Cd",
                ],
                capture_output=True,
                text=True,
                timeout=10,
                check=False,
            )
            self.assertNotEqual(result.returncode, 0)
            result = self.run_cmp(
                computed,
                reference,
                "--output",
                str(output),
                "--output",
                str(Path(directory) / "other.json"),
            )
            self.assertNotEqual(result.returncode, 0)
            self.assertFalse(output.exists())
            self.assertFalse((Path(directory) / "other.json").exists())

    def test_input_must_be_regular_bounded_file(self):
        with tempfile.TemporaryDirectory() as directory:
            computed, reference = self.make_inputs(directory)
            result = self.run_cmp(Path(directory) / "missing.csv", reference)
            self.assertNotEqual(result.returncode, 0)
            self.assertNotIn("Traceback", result.stderr)
            result = self.run_cmp(Path(directory), reference)
            self.assertNotEqual(result.returncode, 0)
            self.assertNotIn("Traceback", result.stderr)
            link = Path(directory) / "link.csv"
            link.symlink_to(computed)
            result = self.run_cmp(link, reference)
            self.assertNotEqual(result.returncode, 0)
            self.assertIn("regular", result.stderr)
            oversized = Path(directory) / "oversized.csv"
            with oversized.open("wb") as handle:
                handle.truncate(16 * 1024 * 1024 + 1)
            result = self.run_cmp(oversized, reference)
            self.assertNotEqual(result.returncode, 0)
            self.assertNotIn("Traceback", result.stderr)
            self.assertIn("exceeds", result.stderr)
        with tempfile.TemporaryDirectory() as directory:
            _, reference = self.make_inputs(directory)
            fifo = Path(directory) / "fifo.csv"
            os.mkfifo(fifo)
            result = self.run_cmp(fifo, reference)
            self.assertNotEqual(result.returncode, 0)
            self.assertIn("regular", result.stderr)

    def test_computed_and_reference_must_not_alias(self):
        with tempfile.TemporaryDirectory() as directory:
            computed, _ = self.make_inputs(directory)
            result = self.run_cmp(computed, computed)
            self.assertNotEqual(result.returncode, 0)
            self.assertNotIn("Traceback", result.stderr)
            hardlink = Path(directory) / "hardlink.csv"
            os.link(computed, hardlink)
            result = self.run_cmp(computed, hardlink)
            self.assertNotEqual(result.returncode, 0)

    def test_output_must_not_alias_or_follow_symlink(self):
        with tempfile.TemporaryDirectory() as directory:
            computed, reference = self.make_inputs(directory)
            victim = Path(directory) / "victim.txt"
            victim.write_text("keep\n", encoding="utf-8")
            link = Path(directory) / "report.json"
            link.symlink_to(victim)
            result = self.run_cmp(computed, reference, "--output", str(link))
            self.assertNotEqual(result.returncode, 0)
            self.assertEqual(victim.read_text(encoding="utf-8"), "keep\n")
            result = self.run_cmp(computed, reference, "--output", str(computed))
            self.assertNotEqual(result.returncode, 0)
            self.assertEqual(computed.read_text(encoding="utf-8"), COMPUTED)
            hardlink = Path(directory) / "hardlink.json"
            os.link(reference, hardlink)
            result = self.run_cmp(computed, reference, "--output", str(hardlink))
            self.assertNotEqual(result.returncode, 0)
            self.assertEqual(reference.read_text(encoding="utf-8"), REFERENCE)
            result = self.run_cmp(computed, reference, "--output", str(Path(directory)))
            self.assertNotEqual(result.returncode, 0)
            self.assertNotIn("Traceback", result.stderr)
        with tempfile.TemporaryDirectory() as directory:
            computed, reference = self.make_inputs(directory)
            fifo = Path(directory) / "report.json"
            os.mkfifo(fifo)
            result = self.run_cmp(computed, reference, "--output", str(fifo))
            self.assertNotEqual(result.returncode, 0)
            self.assertIn("regular", result.stderr)

    def test_existing_output_preserved_on_failure(self):
        with tempfile.TemporaryDirectory() as directory:
            computed, reference = self.make_inputs(
                directory, reference="case,Cd\nb,0.12\n"
            )
            output = Path(directory) / "report.json"
            output.write_text("previous\n", encoding="utf-8")
            result = self.run_cmp(computed, reference, "--output", str(output))
            self.assertNotEqual(result.returncode, 0)
            self.assertEqual(output.read_text(encoding="utf-8"), "previous\n")


if __name__ == "__main__":
    unittest.main()
