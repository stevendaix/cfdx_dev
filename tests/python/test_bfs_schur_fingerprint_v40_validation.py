from __future__ import annotations

import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts"))
from bfs_schur_fingerprint_v40 import compare_six_fingerprints, parse_fingerprint
from generate_th03_bfs_case import SCHUR_MODELS

LINE = (
    "COUPLED_MATRIX_FINGERPRINT_V40 A=0123456789abcdef b=fedcba9876543210 "
    "x0=0011223344556677 rows=608 nnz=12345 fnv64_not_sha256=1 "
    "physical_converged=0"
)
CAPTURE = {
    "A": "0123456789abcdef",
    "b": "fedcba9876543210",
    "x0": "0011223344556677",
    "rows": 608,
    "nnz": 12345,
    "hash_algorithm": "FNV64_NOT_CRYPTOGRAPHIC",
}
ALL_FALSE = {
    "all_six_present": False,
    "all_six_original_operators_fingerprinted": False,
    "all_six_same_A_b_x0_fingerprint": False,
    "identity_is_cryptographic_proof": False,
    "nonlinear_convergence_implied": False,
}


def rows_with(capture):
    return [
        {"schur": key, "operator_fingerprint_v40": dict(capture)}
        for key in SCHUR_MODELS
    ]


class TestParseFingerprint(unittest.TestCase):
    def test_nominal_exact(self):
        self.assertEqual(parse_fingerprint("noise\n" + LINE + "\nmore"), CAPTURE)
        self.assertIsNone(parse_fingerprint("no capture here"))

    def test_malformed_marker_lines_raise(self):
        malformed = [
            LINE.replace("fnv64_not_sha256=1", "fnv64_not_sha256=0"),
            LINE.replace("physical_converged=0", "physical_converged=1"),
            LINE + " extra=1",
            LINE + " ",
            LINE + "\r",
            "prefix " + LINE,
            LINE.replace("A=0123456789abcdef", "A=0123456789ABCDEF"),
            LINE.replace("A=0123456789abcdef", "A=0123456789abcde"),
            LINE.replace("rows=608", "rows=0608"),
            LINE.replace("rows=608", "rows=+608"),
            LINE.replace("rows=608", "rows=6_08"),
            LINE.replace("rows=608", "rows=٦٠٨"),
            LINE.replace("rows=608", "rows=" + "9" * 5000),
            LINE.replace("rows=608", "rows=0"),
            LINE.replace("rows=608", "rows=606"),
            LINE.replace("nnz=12345", "nnz=0"),
            LINE.replace("nnz=12345", "nnz=369665"),  # > 608**2
            LINE.replace("b=fedcba9876543210 ", ""),
            LINE.replace(
                "A=0123456789abcdef b=fedcba9876543210",
                "b=fedcba9876543210 A=0123456789abcdef",
            ),
            LINE + " A=0123456789abcdef",
        ]
        for bad in malformed:
            with self.subTest(bad=bad[:80]), self.assertRaises(ValueError):
                parse_fingerprint(bad)

    def test_valid_plus_malformed_or_duplicate_raises(self):
        with self.assertRaises(ValueError):
            parse_fingerprint(LINE + "\n" + LINE.replace("rows=608", "rows=0608"))
        with self.assertRaises(ValueError):
            parse_fingerprint(LINE + "\n" + LINE)

    def test_bad_input_types(self):
        with self.assertRaises(TypeError):
            parse_fingerprint(None)
        with self.assertRaises(TypeError):
            parse_fingerprint(LINE.encode())
        with self.assertRaises(ValueError):
            parse_fingerprint(LINE + "\x00")


class TestCompareSix(unittest.TestCase):
    def test_nominal(self):
        result = compare_six_fingerprints(rows_with(CAPTURE), SCHUR_MODELS)
        self.assertTrue(result["all_six_present"])
        self.assertTrue(result["all_six_original_operators_fingerprinted"])
        self.assertTrue(result["all_six_same_A_b_x0_fingerprint"])
        self.assertFalse(result["identity_is_cryptographic_proof"])
        self.assertFalse(result["nonlinear_convergence_implied"])

    def test_forged_captures_fail_closed(self):
        forged = []
        for key, value in [
            ("A", 123),
            ("A", "not-hex-at-all!!"),
            ("A", "0123456789ABCDEF"),
            ("A", "0123456789abcde"),
            ("rows", "608"),
            ("rows", True),
            ("rows", 608.0),
            ("rows", 606),
            ("rows", 0),
            ("nnz", -1),
            ("nnz", 0),
            ("nnz", 369665),
            ("nnz", "12345"),
            ("hash_algorithm", "SHA256"),
            ("hash_algorithm", None),
        ]:
            capture = dict(CAPTURE)
            capture[key] = value
            forged.append(capture)
        missing = dict(CAPTURE)
        del missing["hash_algorithm"]
        forged.append(missing)
        missing = dict(CAPTURE)
        del missing["x0"]
        forged.append(missing)
        extra = dict(CAPTURE)
        extra["physical_converged"] = 1
        forged.append(extra)
        for capture in forged:
            with self.subTest(capture=capture):
                result = compare_six_fingerprints(rows_with(capture), SCHUR_MODELS)
                self.assertTrue(result["all_six_present"])
                self.assertFalse(result["all_six_original_operators_fingerprinted"])
                self.assertFalse(result["all_six_same_A_b_x0_fingerprint"])

    def test_invalid_name_sets_fail_closed(self):
        cases = [
            (rows_with(CAPTURE), ("pcd",) * 6),
            (rows_with(CAPTURE)[:2], SCHUR_MODELS[:2]),
            ([], ()),
            (rows_with(CAPTURE), "pcdblock"),
            (rows_with(CAPTURE), None),
            (rows_with(CAPTURE), (*SCHUR_MODELS[:5], "")),
            (rows_with(CAPTURE), (*SCHUR_MODELS[:5], 6)),
        ]
        for results, names in cases:
            with self.subTest(names=names):
                self.assertEqual(compare_six_fingerprints(results, names), ALL_FALSE)

    def test_malformed_results_fail_closed_without_crashing(self):
        duplicate = rows_with(CAPTURE)
        duplicate[-1]["schur"] = duplicate[0]["schur"]
        unhashable = rows_with(CAPTURE)
        unhashable[-1]["schur"] = ["pcd"]
        cases = [
            None,
            "six results",
            {"schur": "pcd"},
            [None] * 6,
            ["pcd"] * 6,
            duplicate,
            unhashable,
            rows_with(CAPTURE)[:5],
            rows_with(CAPTURE) + rows_with(CAPTURE)[:1],
        ]
        for results in cases:
            with self.subTest(results=type(results).__name__):
                result = compare_six_fingerprints(results, SCHUR_MODELS)
                self.assertFalse(result["all_six_same_A_b_x0_fingerprint"])
                self.assertFalse(result["all_six_original_operators_fingerprinted"])


if __name__ == "__main__":
    unittest.main()
