import contextlib
import hashlib
import io
import json
import tempfile
import unittest
from pathlib import Path

import numpy as np
from scipy.io import mmwrite
from scipy.sparse import csr_matrix

from scripts.bfs_pressure_precision_oracle_v79 import (
    extended_residual,
    factor_and_split,
    main,
    run,
)

GENERAL = (
    "%%MatrixMarket matrix coordinate real general\n"
    "2 2 4\n1 1 2\n1 2 -1\n2 1 -1\n2 2 2\n"
)
RHS = "1\n0\n"


class PressureOracleV79ValidationTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.d = Path(self.temp.name)
        (self.d / "m.mtx").write_text(GENERAL, encoding="ascii")
        (self.d / "b.rhs").write_text(RHS, encoding="ascii")

    def tearDown(self):
        self.temp.cleanup()

    def test_producer_general_and_scipy_symmetric_forms(self):
        calc = factor_and_split(self.d / "m.mtx", self.d / "b.rhs")
        self.assertTrue(calc["report"]["algebraically_closed"])
        self.assertEqual(
            calc["report"]["matrix_sha256"],
            hashlib.sha256(GENERAL.encode()).hexdigest(),
        )
        mmwrite(self.d / "s.mtx", csr_matrix(np.array([[2.0, -1.0], [-1.0, 2.0]])))
        calc = factor_and_split(self.d / "s.mtx", self.d / "b.rhs")
        self.assertEqual(calc["report"]["nnz"], 4)

    def test_parameters_are_strictly_typed(self):
        for tolerance in (True, "1e-11", float("nan"), float("inf"), 0, 1, -1e-11):
            with self.subTest(tolerance=tolerance), self.assertRaises(ValueError):
                factor_and_split(self.d / "m.mtx", self.d / "b.rhs", tolerance)
        for passes in (True, 2.5, "6", -1, 13, None):
            with self.subTest(passes=passes), self.assertRaises(ValueError):
                factor_and_split(self.d / "m.mtx", self.d / "b.rhs", 1e-11, passes)

    def test_matrix_must_be_producer_coordinate_real(self):
        variants = {
            "pattern": "%%MatrixMarket matrix coordinate pattern general\n"
            "2 2 2\n1 1\n2 2\n",
            "complex": "%%MatrixMarket matrix coordinate complex general\n"
            "2 2 2\n1 1 2 0\n2 2 2 0\n",
            "array": "%%MatrixMarket matrix array real general\n2 2\n2\n-1\n-1\n2\n",
            "integer": "%%MatrixMarket matrix coordinate integer general\n"
            "2 2 2\n1 1 2\n2 2 2\n",
            "skew": "%%MatrixMarket matrix coordinate real skew-symmetric\n"
            "2 2 1\n2 1 -1\n",
            "duplicate": GENERAL.replace("2 2 4", "2 2 5") + "2 2 0\n",
            "unsorted": GENERAL.replace("1 2 -1\n2 1 -1", "2 1 -1\n1 2 -1"),
            "symmetric_upper": "%%MatrixMarket matrix coordinate real symmetric\n"
            "2 2 3\n1 1 2\n1 2 -1\n2 2 2\n",
            "extra_entry": GENERAL + "2 2 0\n",
            "missing_entry": GENERAL.replace("2 2 2\n", ""),
            "huge_header": "%%MatrixMarket matrix coordinate real general\n"
            "1000000000 1000000000 1\n1 1 1\n",
            "plus_value": GENERAL.replace("1 1 2", "1 1 +2"),
            "underscore_value": GENERAL.replace("1 1 2", "1 1 2_0"),
            "leading_zero_index": GENERAL.replace("1 1 2", "01 1 2"),
            "underflow_value": GENERAL.replace("1 2 -1", "1 2 -1e-999"),
            "nan_value": GENERAL.replace("1 1 2", "1 1 nan"),
            "blank_line": GENERAL.replace("2 2 4\n", "2 2 4\n\n"),
            "crlf": GENERAL.replace("\n", "\r\n"),
            "no_final_newline": GENERAL.rstrip("\n"),
            "extra_token": GENERAL.replace("1 1 2\n", "1 1 2 3\n"),
            "padded_line": GENERAL.replace("1 1 2\n", " 1 1 2\n"),
            "missing_diagonal": "%%MatrixMarket matrix coordinate real general\n"
            "2 2 3\n1 1 2\n1 2 -1\n2 1 -1\n",
            "zero_diagonal": GENERAL.replace("2 2 2", "2 2 0"),
            "non_square": "%%MatrixMarket matrix coordinate real general\n"
            "2 3 2\n1 1 2\n2 2 2\n",
        }
        for name, text in variants.items():
            with self.subTest(name=name):
                (self.d / "m.mtx").write_text(text, encoding="ascii")
                with self.assertRaises(ValueError):
                    factor_and_split(self.d / "m.mtx", self.d / "b.rhs")

    def test_rhs_must_be_one_canonical_value_per_line(self):
        variants = {
            "one_line": "1 0\n",
            "comment": "# capture\n1\n0\n",
            "blank_line": "1\n\n0\n",
            "underscore": "1_0\n0\n",
            "plus": "+1\n0\n",
            "underflow": "1\n1e-999\n",
            "nan": "nan\n0\n",
            "extra": "1\n0\n0\n",
            "missing": "1\n",
            "no_final_newline": "1\n0",
            "crlf": "1\r\n0\r\n",
            "zero": "0\n0\n",
            "padded": " 1\n0\n",
        }
        for name, text in variants.items():
            with self.subTest(name=name):
                (self.d / "b.rhs").write_text(text, encoding="ascii")
                with self.assertRaises(ValueError):
                    factor_and_split(self.d / "m.mtx", self.d / "b.rhs")

    def test_inputs_must_be_bounded_regular_non_symlinks(self):
        (self.d / "real.mtx").write_text(GENERAL, encoding="ascii")
        (self.d / "link.mtx").symlink_to(self.d / "real.mtx")
        with self.assertRaises(ValueError):
            factor_and_split(self.d / "link.mtx", self.d / "b.rhs")
        (self.d / "real.rhs").write_text(RHS, encoding="ascii")
        (self.d / "link.rhs").symlink_to(self.d / "real.rhs")
        with self.assertRaises(ValueError):
            factor_and_split(self.d / "m.mtx", self.d / "link.rhs")
        with self.assertRaises(ValueError):
            factor_and_split(self.d, self.d / "b.rhs")
        with self.assertRaises(ValueError):
            factor_and_split(self.d / "absent.mtx", self.d / "b.rhs")
        with self.assertRaises(ValueError):
            factor_and_split(123, self.d / "b.rhs")

    def test_extended_residual_validates_its_inputs(self):
        a = csr_matrix(np.array([[2.0, -1.0], [-1.0, 2.0]]))
        b = np.array([1.0, 0.0])
        z = np.zeros(2)
        bad_calls = [
            (a, b, np.zeros(3), z),
            (a, b, z, np.zeros(1)),
            (a, np.zeros((2, 1)), z, z),
            (a, b, np.array([1.0 + 1.0j, 0.0]), z),
            (a, b, np.array([True, False]), z),
            (a, b, np.array([np.inf, 0.0]), z),
            (a, np.array([np.nan, 0.0]), z, z),
            (a.toarray(), b, z, z),
            (csr_matrix(np.eye(2, 3)), b, z, z),
            (
                csr_matrix((np.array([2.0]), np.array([5]), np.array([0, 1, 1]))),
                b,
                z,
                z,
            ),
            (
                csr_matrix(
                    (np.array([2.0, 2.0]), np.array([0, 1]), np.array([0, 2, 1]))
                ),
                b,
                z,
                z,
            ),
        ]
        for args in bad_calls:
            with self.subTest(args=repr(args)[:60]), self.assertRaises(ValueError):
                extended_residual(*args)

    def test_report_values_stay_finite_and_scaled(self):
        (self.d / "m.mtx").write_text(
            "%%MatrixMarket matrix coordinate real general\n"
            "2 2 2\n1 1 1e308\n2 2 1e-308\n",
            encoding="ascii",
        )
        (self.d / "b.rhs").write_text("1\n1\n", encoding="ascii")
        with self.assertRaises(ValueError):
            factor_and_split(self.d / "m.mtx", self.d / "b.rhs")

        (self.d / "m.mtx").write_text(
            "%%MatrixMarket matrix coordinate real general\n2 2 2\n1 1 3\n2 2 3\n",
            encoding="ascii",
        )
        (self.d / "b.rhs").write_text("1e308\n0\n", encoding="ascii")
        report = factor_and_split(self.d / "m.mtx", self.d / "b.rhs")["report"]
        self.assertGreater(report["fp64_direct_relative"], 0.0)
        self.assertLess(report["fp64_direct_relative"], 1e-12)
        json.dumps(report, allow_nan=False)

    def test_outputs_refuse_symlinks_aliases_and_partial_pairs(self):
        out = self.d / "out"
        out.mkdir()
        victim = self.d / "victim.txt"
        victim.write_text("keep\n", encoding="ascii")
        (out / "oracle_v79.json").symlink_to(victim)
        with self.assertRaises(ValueError):
            run(self.d / "m.mtx", self.d / "b.rhs", out)
        self.assertEqual(victim.read_text(encoding="ascii"), "keep\n")

        alias_dir = self.d / "alias"
        alias_dir.mkdir()
        (alias_dir / "oracle_v79.json").write_text(GENERAL, encoding="ascii")
        with self.assertRaises(ValueError):
            run(alias_dir / "oracle_v79.json", self.d / "b.rhs", alias_dir)
        self.assertEqual(
            (alias_dir / "oracle_v79.json").read_text(encoding="ascii"), GENERAL
        )

        pair = self.d / "pair"
        pair.mkdir()
        (pair / "oracle_v79.json").write_text("sentinel\n", encoding="ascii")
        (pair / "oracle_v79.split").mkdir()
        with self.assertRaises(ValueError):
            run(self.d / "m.mtx", self.d / "b.rhs", pair)
        self.assertEqual(
            (pair / "oracle_v79.json").read_text(encoding="ascii"), "sentinel\n"
        )

        file_dir = self.d / "not-a-dir"
        file_dir.write_text("x\n", encoding="ascii")
        with self.assertRaises(ValueError):
            run(self.d / "m.mtx", self.d / "b.rhs", file_dir)
        link_dir = self.d / "link-dir"
        link_dir.symlink_to(pair, target_is_directory=True)
        with self.assertRaises(ValueError):
            run(self.d / "m.mtx", self.d / "b.rhs", link_dir)
        with self.assertRaises(ValueError):
            run(self.d / "m.mtx", self.d / "b.rhs", self.d / "plot-out", plot=1)

    def test_cli_is_strict_and_returns_status(self):
        base = [
            "--matrix",
            str(self.d / "m.mtx"),
            "--rhs",
            str(self.d / "b.rhs"),
            "--output-dir",
            str(self.d / "cli-out"),
        ]
        with contextlib.redirect_stdout(io.StringIO()):
            self.assertEqual(main(base), 0)
        bad = [
            base + ["--tolerance", "nan"],
            base + ["--tolerance", "1_0"],
            base + ["--passes", "06"],
            ["--mat", str(self.d / "m.mtx")] + base[2:],
            base + ["--matrix", str(self.d / "m.mtx")],
            base + ["--unknown"],
        ]
        for argv in bad:
            with (
                self.subTest(argv=argv[-2:]),
                contextlib.redirect_stdout(io.StringIO()),
                contextlib.redirect_stderr(io.StringIO()),
            ):
                self.assertEqual(main(argv), 2)

    def test_exact_gate_rejects_extended_cancellation(self):
        from fractions import Fraction

        a = float.fromhex("0x1.d047ae7a43591p+0")
        b = float.fromhex("0x1.6b451b81378b2p+0")
        h = float.fromhex("0x1.909b9c096a695p-1")
        exact = abs(Fraction(b) - Fraction(a) * Fraction(h)) / Fraction(b)
        target = float(exact) / 2
        (self.d / "m.mtx").write_text(
            f"%%MatrixMarket matrix coordinate real general\n1 1 1\n1 1 {a:.17g}\n"
        )
        (self.d / "b.rhs").write_text(f"{b:.17g}\n")
        calc = factor_and_split(self.d / "m.mtx", self.d / "b.rhs", target, 0)
        actual = abs(
            Fraction(b)
            - Fraction(a)
            * (Fraction(float(calc["high"][0])) + Fraction(float(calc["low"][0])))
        ) / Fraction(b)
        self.assertGreater(actual, Fraction(target))
        self.assertFalse(calc["report"]["algebraically_closed"])
        self.assertEqual(calc["report"]["exact_algebraic_verdict"], "not_certified")

    def test_exact_gate_budget_is_explicit_not_a_pass(self):
        from unittest.mock import patch

        with patch("scripts.bfs_pressure_precision_oracle_v79._EXACT_MAX_ROWS", 1):
            report = factor_and_split(self.d / "m.mtx", self.d / "b.rhs")["report"]
        self.assertFalse(report["algebraically_closed"])
        self.assertEqual(report["exact_algebraic_verdict"], "not_evaluated_size_limit")

    def test_exact_gate_distinguishes_small_low_component(self):
        from scripts.bfs_pressure_precision_oracle_v79 import _exact_algebraic_gate

        a = csr_matrix([[1.0]])
        b = np.array([1.0])
        h = np.array([1.0])
        self.assertFalse(_exact_algebraic_gate(a, b, h, np.array([2.0**-80]), 1e-30))
        self.assertTrue(_exact_algebraic_gate(a, b, h, np.array([0.0]), 1e-30))


if __name__ == "__main__":
    unittest.main()
