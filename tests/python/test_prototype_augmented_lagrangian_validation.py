from __future__ import annotations

import json
import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts"))

from prototype_augmented_lagrangian_coupling import fgmres, main, run_prototype


def payload() -> dict:
    return {
        "metadata": {"case": "synthetic"},
        "A": [[2.0]],
        "D": [[1.0]],
        "G": [[1.0]],
        "H": [[1.0]],
        "W": [[1.0]],
        "C": [[0.0]],
        "f": [1.0],
        "g": [0.0],
        "gamma": [0.5],
    }


def nonsymmetric_payload() -> dict:
    return {
        "metadata": {"case": "synthetic-nonsymmetric-small-matrix"},
        "A": [[4.0, 1.2, 0.0], [0.8, 3.0, 0.2], [0.0, 0.2, 2.0]],
        "D": [[1.0, -1.0, 0.0], [0.0, 1.0, -1.0]],
        "G": [[-0.98, -0.01], [1.03, -0.985], [-0.02, 1.025]],
        "H": [[1.0, 0.0], [-1.0, 1.0], [0.0, -1.0]],
        "W": [[2.0, 0.2], [0.2, 1.5]],
        "C": [[0.10, 0.025], [-0.015, 0.08]],
        "f": [1.0, 0.2, -0.1],
        "g": [0.1, -0.2],
        "gamma": [0.05, 0.7, 5.0],
    }


class RowErrorPerGammaTests(unittest.TestCase):
    def test_row_errors_belong_to_each_gamma(self) -> None:
        data = nonsymmetric_payload()
        report = run_prototype(data)
        A = np.asarray(data["A"], dtype=float)
        D = np.asarray(data["D"], dtype=float)
        G = np.asarray(data["G"], dtype=float)
        H = np.asarray(data["H"], dtype=float)
        W = np.asarray(data["W"], dtype=float)
        C = np.asarray(data["C"], dtype=float)
        f = np.asarray(data["f"], dtype=float)
        g = np.asarray(data["g"], dtype=float)
        K = np.block([[A, G], [D, C]])
        rhs = np.concatenate((f, g))

        def rel(value: np.ndarray, reference: np.ndarray) -> float:
            return float(np.linalg.norm(value)) / max(
                float(np.linalg.norm(reference)), np.finfo(float).tiny
            )

        augmented = [run for run in report["runs"] if run["method"] == "augmented"]
        self.assertEqual([run["gamma"] for run in augmented], data["gamma"])
        for run in augmented:
            gamma = run["gamma"]
            A_gamma = A + gamma * (H @ np.linalg.solve(W, D))
            G_gamma = G + gamma * (H @ np.linalg.solve(W, C))
            f_gamma = f + gamma * (H @ np.linalg.solve(W, g))
            K_gamma = np.block([[A_gamma, G_gamma], [D, C]])
            rhs_gamma = np.concatenate((f_gamma, g))
            E = np.block(
                [
                    [np.eye(3), gamma * np.linalg.solve(W.T, H.T).T],
                    [np.zeros((2, 3)), np.eye(2)],
                ]
            )
            self.assertAlmostEqual(
                run["row_operator_relative_error"],
                rel(K_gamma - E @ K, E @ K),
                delta=1e-18,
            )
            self.assertAlmostEqual(
                run["row_rhs_relative_error"],
                rel(rhs_gamma - E @ rhs, E @ rhs),
                delta=1e-18,
            )


class PayloadValidationTests(unittest.TestCase):
    def assert_rejected(self, mutate=None, **kwargs) -> None:
        data = payload()
        if mutate is not None:
            mutate(data)
        with self.assertRaises((TypeError, ValueError, ArithmeticError)):
            run_prototype(data, **kwargs)

    def test_matrix_and_vector_coercions_rejected(self) -> None:
        self.assert_rejected(lambda d: d.update(A=[[True]]))
        self.assert_rejected(lambda d: d.update(A=[["2.0"]]))
        self.assert_rejected(lambda d: d.update(A=((2.0,),)))
        self.assert_rejected(lambda d: d.update(A=[(2.0,)]))
        self.assert_rejected(lambda d: d.update(A=[[2 + 5j]]))
        self.assert_rejected(lambda d: d.update(A=[[10**400]]))
        self.assert_rejected(lambda d: d.update(A=[[float("nan")]]))
        self.assert_rejected(lambda d: d.update(f=[True]))
        self.assert_rejected(lambda d: d.update(f=["1.0"]))
        self.assert_rejected(lambda d: d.update(f=(1.0,)))
        self.assert_rejected(lambda d: d.update(g=[10**400]))

    def test_gamma_validation(self) -> None:
        self.assert_rejected(lambda d: d.update(gamma=[10**400]))
        self.assert_rejected(lambda d: d.update(gamma=[0.1] * 1025))
        self.assert_rejected(lambda d: d.update(gamma=[True]))
        self.assert_rejected(lambda d: d.update(gamma=0.5))
        self.assert_rejected(lambda d: d.update(gamma=[]))
        self.assert_rejected(lambda d: d.update(gamma=[0.0]))
        self.assert_rejected(lambda d: d.update(gamma=[-1.0]))

    def test_parameter_validation(self) -> None:
        self.assert_rejected(max_unknowns=True)
        self.assert_rejected(max_unknowns=2.5)
        self.assert_rejected(max_unknowns="64")
        self.assert_rejected(max_unknowns=0)
        self.assert_rejected(max_unknowns=4097)
        self.assert_rejected(tolerance=True)
        self.assert_rejected(tolerance="1e-10")
        self.assert_rejected(tolerance=0.0)
        self.assert_rejected(tolerance=float("inf"))
        self.assert_rejected(tolerance=2.0)
        self.assert_rejected(max_iterations=True)
        self.assert_rejected(max_iterations=2.5)
        self.assert_rejected(max_iterations=0)
        self.assert_rejected(max_iterations=100_001)
        self.assert_rejected(restart=True)
        self.assert_rejected(restart=2.5)
        self.assert_rejected(restart=0)
        self.assert_rejected(preconditioners="identity")
        self.assert_rejected(preconditioners=123)
        self.assert_rejected(preconditioners=[])
        self.assert_rejected(preconditioners=["identity", "identity"])
        self.assert_rejected(preconditioners=["unknown"])

    def test_preconditioner_tuple_still_accepted(self) -> None:
        report = run_prototype(payload(), preconditioners=("identity",))
        self.assertEqual(report["reproducibility"]["preconditioners"], ["identity"])

    def test_metadata_must_be_json_object(self) -> None:
        self.assert_rejected(lambda d: d.update(metadata=[1, 2]))
        self.assert_rejected(lambda d: d.update(metadata={"x": float("nan")}))
        self.assert_rejected(lambda d: d.update(metadata={"x": {1, 2}}))
        self.assert_rejected(lambda d: d.update(metadata={1: "x"}))
        self.assert_rejected(lambda d: d.update({1: "x"}))

    def test_derived_overflow_rejected_not_nan_report(self) -> None:
        self.assert_rejected(
            lambda d: d.update(gamma=[1e308], H=[[1e308]]),
        )


class FgmresValidationTests(unittest.TestCase):
    def test_parameter_validation(self) -> None:
        matrix = np.eye(2)
        rhs = np.array([1.0, 0.0])
        for kwargs in (
            {"tolerance": 2.0},
            {"tolerance": float("nan")},
            {"tolerance": "1e-10"},
            {"max_iterations": 0},
            {"max_iterations": 2.5},
            {"restart": 2.5},
            {"restart": True},
        ):
            with self.assertRaises((TypeError, ValueError)):
                fgmres(matrix, rhs, lambda v: v.copy(), **kwargs)

    def test_restart_zero_rejected_without_hanging(self) -> None:
        code = (
            "import sys; sys.path.insert(0, 'scripts');"
            "import numpy as np;"
            "from prototype_augmented_lagrangian_coupling import fgmres;"
            "fgmres(np.eye(2), np.array([1.0, 0.0]), lambda v: v.copy(), restart=0)"
        )
        completed = subprocess.run(
            [sys.executable, "-c", code],
            cwd=ROOT,
            capture_output=True,
            text=True,
            check=False,
            timeout=15,
        )
        self.assertNotEqual(completed.returncode, 0)
        self.assertIn("ValueError", completed.stderr)

    def test_input_validation(self) -> None:
        with self.assertRaises((TypeError, ValueError)):
            fgmres(np.array([[np.nan]]), np.array([1.0]), lambda v: v.copy())
        with self.assertRaises((TypeError, ValueError)):
            fgmres(np.eye(3), np.array([1.0, 0.0]), lambda v: v.copy())
        with self.assertRaises((TypeError, ValueError)):
            fgmres([[1.0]], [1.0], lambda v: v)  # type: ignore[arg-type]
        with self.assertRaises((TypeError, ValueError)):
            fgmres(np.array([[True]]), np.array([1.0]), lambda v: v.copy())

    def test_complex_preconditioner_return_rejected(self) -> None:
        with self.assertRaises((TypeError, ValueError, np.linalg.LinAlgError)):
            fgmres(
                np.eye(2),
                np.array([1.0, 0.0]),
                lambda v: np.array([1 + 5j, 0.0]),
            )


class CliValidationTests(unittest.TestCase):
    def run_cli(self, *args: str) -> subprocess.CompletedProcess:
        return subprocess.run(
            [
                sys.executable,
                str(ROOT / "scripts" / "prototype_augmented_lagrangian_coupling.py"),
                *args,
            ],
            capture_output=True,
            text=True,
            check=False,
            timeout=30,
        )

    def test_strict_json_rejected_without_traceback(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            folder = Path(directory)
            cases = {
                "dup": (
                    '{"A":[[999.0]],"A":[[2.0]],"D":[[1.0]],"G":[[1.0]],'
                    '"H":[[1.0]],"W":[[1.0]],"C":[[0.0]],"f":[1.0],"g":[0.0],'
                    '"gamma":[0.5]}'
                ),
                "nan": json.dumps(payload())[:-1] + ',"metadata":{"x":NaN}}',
                "underflow": json.dumps(payload()).replace("2.0", "1e-999", 1),
                "overflow": json.dumps(payload()).replace("2.0", "1e999", 1),
                "deep": '{"zzz":' + "[" * 100000 + "]" * 100000 + "}",
            }
            for label, text in cases.items():
                path = folder / f"{label}.json"
                path.write_text(text, encoding="utf-8")
                completed = self.run_cli(str(path))
                self.assertEqual(completed.returncode, 1, label)
                self.assertNotIn("Traceback", completed.stderr, label)

    def test_fifo_and_oversized_input_rejected(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            folder = Path(directory)
            fifo = folder / "fifo"
            os.mkfifo(fifo)
            completed = self.run_cli(str(fifo))
            self.assertEqual(completed.returncode, 1)
            self.assertIn("regular file", completed.stderr)

            big = folder / "big.json"
            with big.open("wb") as stream:
                stream.truncate(256 * 1024 * 1024 + 1)
            completed = self.run_cli(str(big))
            self.assertEqual(completed.returncode, 1)
            self.assertIn("exceeds", completed.stderr)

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
                ("--max-unknowns", "4097"),
                ("--max-unknowns", "0"),
                ("--tolerance", "2"),
                ("--tolerance", "nan"),
                ("--restart", "0"),
                ("--max-iterations", "0"),
            ):
                completed = self.run_cli(str(path), *args)
                self.assertEqual(completed.returncode, 1, args)
                self.assertNotIn("Traceback", completed.stderr, args)


if __name__ == "__main__":
    unittest.main()
