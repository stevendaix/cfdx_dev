#!/usr/bin/env python3
"""Experimental dense GMRES prototype for augmented-Lagrangian coupling.

For K=[A G; D C] and residual rhs=(f,g), apply the invertible row operation
r_m <- r_m + gamma H W^{-1} r_c to BOTH the block operator and rhs. Thus
A_gamma=A+gamma H W^{-1}D, G_gamma=G+gamma H W^{-1}C, and
f_gamma=f+gamma H W^{-1}g. The pressure equation is unchanged.

A right-flexible GMRES solve can compare identity, velocity-Jacobi,
block-Jacobi, and block-lower actions using the same Jacobi-based Schur
approximation. This is a small dense research prototype, not a production
solver or physical CFD qualification.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
import platform
import sys
import time
from collections.abc import Callable
from pathlib import Path
from typing import Any

import numpy as np

SCHEMA = "cfdx.al_prototype_run.v1"
PRECONDITIONERS = ("identity", "velocity-jacobi", "block-jacobi", "block-lower")


def _matrix(payload: dict[str, Any], name: str) -> np.ndarray:
    if name not in payload:
        raise ValueError(f"missing required matrix '{name}'")
    try:
        result = np.asarray(payload[name], dtype=float)
    except (TypeError, ValueError) as exc:
        raise ValueError(f"'{name}' must be a numeric 2D array") from exc
    if result.ndim != 2 or not result.size or not np.isfinite(result).all():
        raise ValueError(f"'{name}' must be a non-empty finite 2D array")
    return result


def _vector(payload: dict[str, Any], name: str, length: int) -> np.ndarray:
    if name not in payload:
        raise ValueError(f"missing required vector '{name}'")
    try:
        result = np.asarray(payload[name], dtype=float)
    except (TypeError, ValueError) as exc:
        raise ValueError(f"'{name}' must be a numeric 1D array") from exc
    if result.shape != (length,) or not np.isfinite(result).all():
        raise ValueError(f"'{name}' must be a finite vector of length {length}")
    return result


def _condition(matrix: np.ndarray) -> float | None:
    value = float(np.linalg.cond(matrix))
    return value if math.isfinite(value) else None


def _make_preconditioner(
    model: str,
    A: np.ndarray,
    G: np.ndarray,
    D: np.ndarray,
    C: np.ndarray,
) -> Callable[[np.ndarray], np.ndarray]:
    if model not in PRECONDITIONERS:
        raise ValueError(f"unknown preconditioner '{model}'")
    if model == "identity":
        return lambda vector: vector.copy()
    diagonal = np.diag(A)
    if np.any(~np.isfinite(diagonal)) or np.any(diagonal == 0.0):
        raise np.linalg.LinAlgError("zero/non-finite momentum Jacobi diagonal")
    if model == "velocity-jacobi":
        nu = A.shape[0]

        def apply_velocity_jacobi(vector: np.ndarray) -> np.ndarray:
            return np.concatenate((vector[:nu] / diagonal, vector[nu:]))

        return apply_velocity_jacobi

    schur_jacobi = C - (D / diagonal[np.newaxis, :]) @ G
    # Fail closed instead of silently regularizing a singular pressure block.
    np.linalg.solve(schur_jacobi, np.zeros(C.shape[0]))

    nu = A.shape[0]

    def apply(vector: np.ndarray) -> np.ndarray:
        velocity_rhs = vector[:nu]
        pressure_rhs = vector[nu:]
        velocity = velocity_rhs / diagonal
        if model == "block-lower":
            pressure_rhs = pressure_rhs - D @ velocity
        pressure = np.linalg.solve(schur_jacobi, pressure_rhs)
        return np.concatenate((velocity, pressure))

    return apply


def fgmres(
    matrix: np.ndarray,
    rhs: np.ndarray,
    precondition: Callable[[np.ndarray], np.ndarray],
    *,
    tolerance: float = 1e-10,
    max_iterations: int = 200,
    restart: int = 30,
    original_matrix: np.ndarray | None = None,
    original_rhs: np.ndarray | None = None,
) -> tuple[np.ndarray, dict[str, Any]]:
    """Right-preconditioned FGMRES with modified Gram-Schmidt and least squares."""
    n = rhs.size
    if (original_matrix is None) != (original_rhs is None):
        raise ValueError("original_matrix and original_rhs must be supplied together")
    if original_matrix is not None and (
        original_matrix.shape != matrix.shape
        or original_rhs is None
        or original_rhs.shape != rhs.shape
    ):
        raise ValueError("original system dimensions must match the transformed system")
    x = np.zeros(n, dtype=float)
    rhs_scale = max(float(np.linalg.norm(rhs)), np.finfo(float).tiny)
    iterations = 0
    residual = float(np.linalg.norm(rhs - matrix @ x)) / rhs_scale
    residual_history = [residual]
    original_residual_history = (
        [_relative_norm(original_matrix @ x - original_rhs, original_rhs)]
        if original_matrix is not None and original_rhs is not None
        else []
    )
    if residual <= tolerance:
        return x, {
            "converged": True,
            "iterations": 0,
            "relative_residual": residual,
            "transformed_relative_residual_history": residual_history,
            "original_relative_residual_history": original_residual_history,
        }

    while iterations < max_iterations:
        residual_vector = rhs - matrix @ x
        beta = float(np.linalg.norm(residual_vector))
        if not math.isfinite(beta) or beta == 0.0:
            break
        width = min(restart, max_iterations - iterations, n)
        V = np.zeros((n, width + 1), dtype=float)
        Z = np.zeros((n, width), dtype=float)
        H = np.zeros((width + 1, width), dtype=float)
        V[:, 0] = residual_vector / beta
        best_x = x.copy()
        best_residual = residual

        for j in range(width):
            z = precondition(V[:, j])
            if z.shape != (n,) or not np.isfinite(z).all():
                raise np.linalg.LinAlgError(
                    "block preconditioner returned invalid vector"
                )
            Z[:, j] = z
            w = matrix @ z
            for i in range(j + 1):
                H[i, j] = np.dot(V[:, i], w)
                w -= H[i, j] * V[:, i]
            H[j + 1, j] = np.linalg.norm(w)
            if H[j + 1, j] > np.finfo(float).eps:
                V[:, j + 1] = w / H[j + 1, j]

            target = np.zeros(j + 2)
            target[0] = beta
            y, *_ = np.linalg.lstsq(H[: j + 2, : j + 1], target, rcond=None)
            candidate = x + Z[:, : j + 1] @ y
            actual_residual = (
                float(np.linalg.norm(rhs - matrix @ candidate)) / rhs_scale
            )
            iterations += 1
            if not math.isfinite(actual_residual):
                raise FloatingPointError("non-finite GMRES residual")
            best_x, best_residual = candidate, actual_residual
            residual_history.append(actual_residual)
            if original_matrix is not None and original_rhs is not None:
                original_residual_history.append(
                    _relative_norm(
                        original_matrix @ candidate - original_rhs, original_rhs
                    )
                )
            if actual_residual <= tolerance:
                return candidate, {
                    "converged": True,
                    "iterations": iterations,
                    "relative_residual": actual_residual,
                    "transformed_relative_residual_history": residual_history,
                    "original_relative_residual_history": original_residual_history,
                }
            if H[j + 1, j] <= np.finfo(float).eps:
                break

        x = best_x
        residual = best_residual
        if residual <= tolerance:
            return x, {
                "converged": True,
                "iterations": iterations,
                "relative_residual": residual,
                "transformed_relative_residual_history": residual_history,
                "original_relative_residual_history": original_residual_history,
            }
    return x, {
        "converged": False,
        "iterations": iterations,
        "relative_residual": residual,
        "transformed_relative_residual_history": residual_history,
        "original_relative_residual_history": original_residual_history,
    }


def _relative_norm(value: np.ndarray, reference: np.ndarray) -> float:
    return float(np.linalg.norm(value)) / max(
        float(np.linalg.norm(reference)), np.finfo(float).tiny
    )


def run_prototype(
    payload: dict[str, Any],
    *,
    max_unknowns: int = 64,
    tolerance: float = 1e-10,
    max_iterations: int = 200,
    restart: int = 30,
    preconditioners: list[str] | None = None,
) -> dict[str, Any]:
    if not isinstance(payload, dict):
        raise TypeError("input document must be a JSON object")
    if max_unknowns < 1 or max_iterations < 1 or restart < 1:
        raise ValueError("size and iteration limits must be positive")
    if not math.isfinite(tolerance) or tolerance <= 0:
        raise ValueError("tolerance must be finite and positive")
    preconditioner_names = (
        ["block-jacobi"] if preconditioners is None else list(preconditioners)
    )
    if not preconditioner_names or any(
        name not in PRECONDITIONERS for name in preconditioner_names
    ):
        raise ValueError(
            f"preconditioners must be a non-empty list selected from {PRECONDITIONERS}"
        )
    if len(set(preconditioner_names)) != len(preconditioner_names):
        raise ValueError("preconditioner names must be unique")

    A, D, G, H, W, C = (
        _matrix(payload, name) for name in ("A", "D", "G", "H", "W", "C")
    )
    if A.shape[0] != A.shape[1]:
        raise ValueError("A must be square")
    nu = A.shape[0]
    if D.ndim != 2 or D.shape[1] != nu:
        raise ValueError("D must have n_velocity columns")
    npres = D.shape[0]
    expected = {
        "G": (nu, npres),
        "H": (nu, npres),
        "W": (npres, npres),
        "C": (npres, npres),
    }
    for name, matrix in (("G", G), ("H", H), ("W", W), ("C", C)):
        if matrix.shape != expected[name]:
            raise ValueError(
                f"{name} has shape {matrix.shape}, expected {expected[name]}"
            )
    if max(nu, npres) > max_unknowns:
        raise ValueError(f"dense diagnostic limit exceeded (limit={max_unknowns})")

    f = _vector(payload, "f", nu)
    g = _vector(payload, "g", npres)
    raw_gammas = payload.get("gamma")
    if not isinstance(raw_gammas, list) or not raw_gammas:
        raise ValueError("gamma must be a non-empty array of positive numbers")
    if any(
        not isinstance(value, (int, float)) or isinstance(value, bool)
        for value in raw_gammas
    ):
        raise ValueError("gamma must contain only numeric values")
    gammas = [float(value) for value in raw_gammas]
    if any(not math.isfinite(value) or value <= 0.0 for value in gammas):
        raise ValueError("every gamma must be finite and positive")

    K = np.block([[A, G], [D, C]])
    rhs = np.concatenate((f, g))
    try:
        reference = np.linalg.solve(K, rhs)
    except np.linalg.LinAlgError as exc:
        raise ValueError(
            "original block system is singular; gauge fixing/compatibility is required"
        ) from exc
    if not np.isfinite(reference).all():
        raise ValueError("direct reference solution is non-finite")

    runs: list[dict[str, Any]] = []
    configurations: list[
        tuple[str, float | None, np.ndarray, np.ndarray, np.ndarray, np.ndarray]
    ] = [("baseline", None, A, G, K, rhs)]
    for gamma in gammas:
        try:
            W_inv_D = np.linalg.solve(W, D)
            W_inv_C = np.linalg.solve(W, C)
            W_inv_g = np.linalg.solve(W, g)
        except np.linalg.LinAlgError as exc:
            raise ValueError("W must be nonsingular for augmentation") from exc
        A_gamma = A + gamma * (H @ W_inv_D)
        G_gamma = G + gamma * (H @ W_inv_C)
        f_gamma = f + gamma * (H @ W_inv_g)
        K_gamma = np.block([[A_gamma, G_gamma], [D, C]])
        rhs_gamma = np.concatenate((f_gamma, g))
        E_top_right = gamma * np.linalg.solve(W.T, H.T).T
        E = np.block(
            [[np.eye(nu), E_top_right], [np.zeros((npres, nu)), np.eye(npres)]]
        )
        row_operator_error = _relative_norm(K_gamma - E @ K, E @ K)
        row_rhs_error = _relative_norm(rhs_gamma - E @ rhs, E @ rhs)
        if row_operator_error > 1e-12 or row_rhs_error > 1e-12:
            raise ArithmeticError(
                "row augmentation failed its C-aware equivalence check"
            )
        configurations.append(
            ("augmented", gamma, A_gamma, G_gamma, K_gamma, rhs_gamma)
        )

    condition_by_matrix = {
        id(matrix): _condition(matrix) for _, _, _, _, matrix, _ in configurations
    }
    for preconditioner_name in preconditioner_names:
        for method, gamma, A_block, G_block, matrix, solve_rhs in configurations:
            run: dict[str, Any] = {
                "method": method,
                "gamma": gamma,
                "preconditioner": preconditioner_name,
                "operator_condition_2": condition_by_matrix[id(matrix)],
            }
            started = time.perf_counter()
            try:
                precondition = _make_preconditioner(
                    preconditioner_name, A_block, G_block, D, C
                )
                solution, krylov = fgmres(
                    matrix,
                    solve_rhs,
                    precondition,
                    tolerance=tolerance,
                    max_iterations=max_iterations,
                    restart=restart,
                    original_matrix=K,
                    original_rhs=rhs,
                )
                original_residual = _relative_norm(K @ solution - rhs, rhs)
                solution_difference = _relative_norm(solution - reference, reference)
                run.update(krylov)
                run["original_system_relative_residual"] = original_residual
                run["relative_difference_from_direct_reference"] = solution_difference
                run["status"] = "converged" if krylov["converged"] else "max_iterations"
            except (np.linalg.LinAlgError, FloatingPointError) as exc:
                run.update(
                    {
                        "status": "not_evaluable",
                        "reason": str(exc),
                        "converged": False,
                        "iterations": 0,
                        "relative_residual": None,
                        "original_system_relative_residual": None,
                        "relative_difference_from_direct_reference": None,
                    }
                )
            run["solve_elapsed_seconds"] = time.perf_counter() - started
            if method == "augmented":
                run["row_operator_relative_error"] = row_operator_error
                run["row_rhs_relative_error"] = row_rhs_error
            runs.append(run)

    return {
        "schema": SCHEMA,
        "scope": {
            "classification": "experimental_small_dense_numerical_prototype",
            "physical_qualification": False,
            "production_solver_integration": False,
            "discretization_accuracy_or_convergence_claim": False,
            "method": "C-aware row-equivalent augmented-Lagrangian transform + right FGMRES + block-Jacobi pressure Schur approximation",
        },
        "metadata": payload.get("metadata", {}),
        "reproducibility": {
            "python_version": platform.python_version(),
            "numpy_version": np.__version__,
            "platform": platform.platform(),
            "thread_environment": {
                name: os.environ.get(name)
                for name in (
                    "OPENBLAS_NUM_THREADS",
                    "OMP_NUM_THREADS",
                    "MKL_NUM_THREADS",
                )
            },
            "tolerance": tolerance,
            "max_iterations": max_iterations,
            "restart": restart,
            "dense_block_limit": max_unknowns,
            "preconditioners": preconditioner_names,
            "preconditioner": preconditioner_names[0]
            if len(preconditioner_names) == 1
            else "multiple",
        },
        "dimensions": {"velocity_unknowns": nu, "pressure_unknowns": npres},
        "tolerance": tolerance,
        "direct_reference_condition_2": condition_by_matrix[id(K)],
        "direct_reference_solution": reference.tolist(),
        "runs": runs,
    }


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "input", type=Path, help="JSON containing A,D,G,H,W,C,f,g,gamma"
    )
    parser.add_argument(
        "-o", "--output", type=Path, help="report path (default stdout)"
    )
    parser.add_argument("--max-unknowns", type=int, default=64)
    parser.add_argument("--tolerance", type=float, default=1e-10)
    parser.add_argument("--max-iterations", type=int, default=200)
    parser.add_argument("--restart", type=int, default=30)
    parser.add_argument(
        "--preconditioner", nargs="+", choices=PRECONDITIONERS, default=["block-jacobi"]
    )
    args = parser.parse_args(argv)
    try:
        input_bytes = args.input.read_bytes()
        payload = json.loads(input_bytes.decode("utf-8"))
        report = run_prototype(
            payload,
            max_unknowns=args.max_unknowns,
            tolerance=args.tolerance,
            max_iterations=args.max_iterations,
            restart=args.restart,
            preconditioners=args.preconditioner,
        )
        report["reproducibility"].update(
            {
                "input_file": args.input.name,
                "input_bytes": len(input_bytes),
                "input_sha256": hashlib.sha256(input_bytes).hexdigest(),
            }
        )
        text = json.dumps(report, indent=2, sort_keys=True, allow_nan=False) + "\n"
        if args.output is None:
            sys.stdout.write(text)
        else:
            args.output.write_text(text, encoding="utf-8")
        return 0 if all(run["status"] == "converged" for run in report["runs"]) else 2
    except (
        OSError,
        json.JSONDecodeError,
        TypeError,
        ValueError,
        np.linalg.LinAlgError,
        ArithmeticError,
    ) as exc:
        print(f"augmented-Lagrangian prototype: {exc}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
