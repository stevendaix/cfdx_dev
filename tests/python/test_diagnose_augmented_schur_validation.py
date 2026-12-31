from __future__ import annotations

import json
import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts"))

from diagnose_augmented_schur import analyze, main


def payload() -> dict:
    return {
        "metadata": {"case": "synthetic"},
        "A": [[2.0]],
        "D": [[1.0]],
        "G": [[1.0]],
        "H": [[1.0]],
        "W": [[1.0]],
        "C": [[0.0]],
        "gamma": 1.0,
    }


class MatrixValidationTests(unittest.TestCase):
    def assert_rejected(self, mutate, **kwargs) -> None:
        data = payload()
        mutate(data)
        with self.assertRaises((TypeError, ValueError)):
            analyze(data, **kwargs)

    def test_bool_and_numeric_string_entries_rejected(self) -> None:
        self.assert_rejected(lambda d: d.update(A=[[True]]))
        self.assert_rejected(lambda d: d.update(A=[["2.5"]]))
        self.assert_rejected(lambda d: d.update(A=[[None]]))
        self.assert_rejected(lambda d: d.update(A=[[2 + 5j]]))

    def test_non_list_matrix_and_rows_rejected(self) -> None:
        self.assert_rejected(lambda d: d.update(A=((2.0,),)))
        self.assert_rejected(lambda d: d.update(A=[(2.0,)]))
        self.assert_rejected(lambda d: d.update(A="2"))
        self.assert_rejected(lambda d: d.update(A=[[2.0], [1.0, 2.0]]))
        self.assert_rejected(lambda d: d.update(A=[[]]))

    def test_huge_int_entry_rejected_not_overflow(self) -> None:
        self.assert_rejected(lambda d: d.update(A=[[10**400]]))

    def test_nonfinite_entries_rejected(self) -> None:
        self.assert_rejected(lambda d: d.update(A=[[float("nan")]]))
        self.assert_rejected(lambda d: d.update(A=[[float("inf")]]))

    def test_oversized_matrix_rejected_by_limit(self) -> None:
        data = payload()
        data["A"] = [[1.0, 0.0], [0.0, 1.0]]
        with self.assertRaisesRegex(ValueError, "dense diagnostic limit"):
            analyze(data, max_unknowns=1)


class GammaAndParameterValidationTests(unittest.TestCase):
    def assert_rejected(self, mutate=None, **kwargs) -> None:
        data = payload()
        if mutate is not None:
            mutate(data)
        with self.assertRaises((TypeError, ValueError)):
            analyze(data, **kwargs)

    def test_gamma_forms(self) -> None:
        self.assert_rejected(lambda d: d.update(gamma=10**400))
        self.assert_rejected(lambda d: d.update(gamma="1.0"))
        self.assert_rejected(lambda d: d.update(gamma=True))
        self.assert_rejected(lambda d: d.update(gamma=[]))
        self.assert_rejected(lambda d: d.update(gamma=[1.0] * 1025))
        self.assert_rejected(lambda d: d.update(gamma=float("nan")))
        self.assert_rejected(lambda d: d.pop("gamma"))

    def test_max_unknowns_strict(self) -> None:
        self.assert_rejected(max_unknowns=True)
        self.assert_rejected(max_unknowns=2.5)
        self.assert_rejected(max_unknowns="64")
        self.assert_rejected(max_unknowns=0)
        self.assert_rejected(max_unknowns=513)

    def test_identity_tolerance_strict(self) -> None:
        self.assert_rejected(identity_tolerance=True)
        self.assert_rejected(identity_tolerance="1e-10")
        self.assert_rejected(identity_tolerance=0.0)
        self.assert_rejected(identity_tolerance=float("inf"))
        self.assert_rejected(identity_tolerance=2.0)


class MetadataValidationTests(unittest.TestCase):
    def assert_rejected(self, metadata) -> None:
        data = payload()
        data["metadata"] = metadata
        with self.assertRaises((TypeError, ValueError)):
            analyze(data)

    def test_metadata_must_be_json_object(self) -> None:
        self.assert_rejected([1, 2])
        self.assert_rejected("case")
        self.assert_rejected({"x": float("nan")})
        self.assert_rejected({"x": {1, 2}})
        self.assert_rejected({"x": (1, 2)})
        self.assert_rejected({1: "x"})
        self.assert_rejected({"x": 2**100})

    def test_metadata_depth_bounded(self) -> None:
        nested: dict = {}
        cursor = nested
        for _ in range(64):
            cursor["x"] = {}
            cursor = cursor["x"]
        self.assert_rejected(nested)

    def test_non_string_payload_key_rejected(self) -> None:
        data = payload()
        data[1] = "x"  # type: ignore[index]
        with self.assertRaises((TypeError, ValueError)):
            analyze(data)

    def test_extra_producer_keys_still_allowed(self) -> None:
        data = payload()
        data["f"] = [1.0]
        data["g"] = [0.0]
        report = analyze(data)
        self.assertEqual(report["cases"][0]["status"], "algebraic_identity_consistent")


class DerivedOverflowTests(unittest.TestCase):
    def test_tiny_gamma_report_is_strict_json(self) -> None:
        data = payload()
        data["gamma"] = 5e-324
        report = analyze(data)
        json.dumps(report, allow_nan=False)
        self.assertEqual(report["cases"][0]["status"], "not_evaluable")

    def test_huge_gamma_report_is_strict_json(self) -> None:
        data = payload()
        data["gamma"] = 1e308
        data["H"] = [[1e308]]
        report = analyze(data)
        json.dumps(report, allow_nan=False)
        self.assertEqual(report["cases"][0]["status"], "not_evaluable")

    def test_base_overflow_report_is_strict_json(self) -> None:
        data = payload()
        data.update(
            A=[[1e308]],
            D=[[1e308]],
            G=[[1e308]],
            H=[[1e308]],
            W=[[1e-308]],
            C=[[1e308]],
        )
        report = analyze(data)
        json.dumps(report, allow_nan=False)
        self.assertEqual(report["cases"][0]["status"], "not_evaluable")
        self.assertIsNone(report["base_schur"])

    def test_factor_residual_overflow_report_is_strict_json(self) -> None:
        data = {
            "A": [[1.0, 0.0], [0.0, 1.0]],
            "D": [[1.0, 0.0], [0.0, 1.0]],
            "G": [[0.0, 0.0], [0.0, 0.0]],
            "H": [[1.0, 0.0], [0.0, 1.0]],
            "W": [[1.0, 0.0], [0.0, 1.0]],
            "C": [[1.5e308, 0.0], [0.0, 1.5e308]],
            "gamma": 1.0,
        }
        report = analyze(data)
        json.dumps(report, allow_nan=False)
        factor = report["C_through_G_factorization"]
        self.assertIsNone(factor["residual_frobenius"])
        self.assertAlmostEqual(factor["relative_residual_frobenius"], 1.0)


class CliValidationTests(unittest.TestCase):
    def run_cli(self, *args: str) -> subprocess.CompletedProcess:
        return subprocess.run(
            [
                sys.executable,
                str(ROOT / "scripts" / "diagnose_augmented_schur.py"),
                *args,
            ],
            capture_output=True,
            text=True,
            check=False,
            timeout=30,
        )

    def test_duplicate_json_key_rejected(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "dup.json"
            path.write_text(
                '{"A":[[999.0]],"A":[[2.0]],"D":[[1.0]],"G":[[1.0]],'
                '"H":[[1.0]],"W":[[1.0]],"C":[[0.0]],"gamma":1.0}',
                encoding="utf-8",
            )
            completed = self.run_cli(str(path))
            self.assertEqual(completed.returncode, 1)
            self.assertIn("duplicate", completed.stderr)

    def test_nonfinite_json_constant_and_underflow_rejected(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            for label, text in (
                ("nan", json.dumps(payload())[:-1] + ',"metadata":{"x":NaN}}'),
                ("underflow", json.dumps(payload()).replace("2.0", "1e-999", 1)),
                ("overflow", json.dumps(payload()).replace("2.0", "1e999", 1)),
            ):
                path = Path(directory) / f"{label}.json"
                path.write_text(text, encoding="utf-8")
                completed = self.run_cli(str(path))
                self.assertEqual(completed.returncode, 1, label)
                self.assertNotIn("Traceback", completed.stderr)

    def test_deeply_nested_json_rejected_without_traceback(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "deep.json"
            path.write_text(
                '{"zzz":' + "[" * 100000 + "]" * 100000 + "}", encoding="utf-8"
            )
            completed = self.run_cli(str(path))
            self.assertEqual(completed.returncode, 1)
            self.assertNotIn("Traceback", completed.stderr)

    def test_oversized_input_rejected(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "big.json"
            path.write_bytes(b" " * (16 * 1024 * 1024 + 1))
            completed = self.run_cli(str(path))
            self.assertEqual(completed.returncode, 1)
            self.assertIn("exceeds", completed.stderr)

    def test_fifo_input_rejected_without_blocking(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            fifo = Path(directory) / "fifo"
            os.mkfifo(fifo)
            completed = self.run_cli(str(fifo))
            self.assertEqual(completed.returncode, 1)
            self.assertIn("regular file", completed.stderr)

    def test_output_must_not_overwrite_input_or_follow_symlink(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            folder = Path(directory)
            input_path = folder / "in.json"
            original = json.dumps(payload())
            input_path.write_text(original, encoding="utf-8")
            completed = self.run_cli(str(input_path), "-o", str(input_path))
            self.assertEqual(completed.returncode, 1)
            self.assertEqual(input_path.read_text(encoding="utf-8"), original)

            victim = folder / "victim.txt"
            victim.write_text("keep", encoding="utf-8")
            link = folder / "link.json"
            link.symlink_to(victim)
            completed = self.run_cli(str(input_path), "-o", str(link))
            self.assertEqual(completed.returncode, 1)
            self.assertEqual(victim.read_text(encoding="utf-8"), "keep")

    def test_output_replaces_regular_file_and_preserves_mode(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            folder = Path(directory)
            input_path = folder / "in.json"
            input_path.write_text(json.dumps(payload()), encoding="utf-8")
            output_path = folder / "report.json"
            output_path.write_text("old", encoding="utf-8")
            output_path.chmod(0o640)
            completed = self.run_cli(str(input_path), "-o", str(output_path))
            self.assertEqual(completed.returncode, 0, completed.stderr)
            self.assertEqual(output_path.stat().st_mode & 0o777, 0o640)
            self.assertEqual(
                json.loads(output_path.read_text(encoding="utf-8"))["schema"],
                "cfdx.augmented_schur_diagnostic.v1",
            )
            self.assertEqual(
                [p.name for p in folder.iterdir() if p.name.startswith(".diagnose")],
                [],
            )

    def test_main_argv_validation(self) -> None:
        self.assertEqual(main([]), 2)
        self.assertEqual(main(["--help"]), 0)
        self.assertEqual(main("x"), 2)  # type: ignore[arg-type]
        self.assertEqual(main([123]), 2)  # type: ignore[list-item]

    def test_cli_parameter_bounds(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "in.json"
            path.write_text(json.dumps(payload()), encoding="utf-8")
            for args in (
                ("--max-unknowns", "513"),
                ("--max-unknowns", "0"),
                ("--identity-tolerance", "2"),
                ("--identity-tolerance", "nan"),
            ):
                completed = self.run_cli(str(path), *args)
                self.assertEqual(completed.returncode, 1, args)
                self.assertNotIn("Traceback", completed.stderr)


if __name__ == "__main__":
    unittest.main()
