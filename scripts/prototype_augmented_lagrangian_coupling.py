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
import stat
import sys
import tempfile
import time
from collections.abc import Callable
from pathlib import Path
from typing import Any

import numpy as np

SCHEMA = "cfdx.al_prototype_run.v1"
PRECONDITIONERS = ("identity", "velocity-jacobi", "block-jacobi", "block-lower")
# The documented Ghia 16x16 campaign explicitly uses --max-unknowns 768 and a
# multi-megabyte JSON payload, so these caps sit well above that use while
# still bounding dense work and input size.
_MAX_UNKNOWNS = 4096
_MAX_GAMMAS = 1024
_MAX_ITERATIONS = 100_000
_MAX_INPUT_BYTES = 256 * 1024 * 1024
_MAX_PATH_CHARS = 4096
_MAX_METADATA_DEPTH = 32
_MAX_METADATA_NODES = 10_000


def _finite_float(value: object, label: str) -> float:
    if type(value) not in (int, float):
        raise ValueError(f"{label} must be a finite number")
    try:
        result = float(value)
    except OverflowError:
        raise ValueError(f"{label} must be a finite number") from None
    if not math.isfinite(result):
        raise ValueError(f"{label} must be a finite number")
    return result


def _positive_int(value: object, label: str, maximum: int) -> int:
    if type(value) is not int or not 1 <= value <= maximum:
        raise ValueError(f"{label} must be an integer in [1, {maximum}]")
    return value


def _validate_tolerance(value: object) -> float:
    tolerance = _finite_float(value, "tolerance")
    if not 0.0 < tolerance <= 1.0:
        raise ValueError("tolerance must be in (0, 1]")
    return tolerance


def _matrix(payload: dict[str, Any], name: str, max_unknowns: int) -> np.ndarray:
    if name not in payload:
        raise ValueError(f"missing required matrix '{name}'")
    raw = payload[name]
    if type(raw) is not list or not raw:
        raise ValueError(f"'{name}' must be a non-empty finite 2D array")
    if len(raw) > max_unknowns:
        raise ValueError(
            f"dense diagnostic limit exceeded: matrix '{name}' has "
            f"{len(raw)} rows, limit={max_unknowns}"
        )
    width: int | None = None
    rows: list[list[float]] = []
    for row in raw:
        if type(row) is not list or not row:
            raise ValueError(f"'{name}' must be a non-empty finite 2D array")
        if width is None:
            width = len(row)
            if width > max_unknowns:
                raise ValueError(
                    f"dense diagnostic limit exceeded: matrix '{name}' has "
                    f"{width} columns, limit={max_unknowns}"
                )
        elif len(row) != width:
            raise ValueError(f"'{name}' must be a rectangular 2D array")
        rows.append([_finite_float(entry, f"'{name}' entry") for entry in row])
    return np.asarray(rows, dtype=float)


def _vector(payload: dict[str, Any], name: str, length: int) -> np.ndarray:
    if name not in payload:
        raise ValueError(f"missing required vector '{name}'")
    raw = payload[name]
    if type(raw) is not list or len(raw) != length:
        raise ValueError(f"'{name}' must be a finite vector of length {length}")
    return np.asarray(
        [_finite_float(entry, f"'{name}' entry") for entry in raw], dtype=float
    )


def _validate_metadata(value: object) -> dict[str, Any]:
    if type(value) is not dict:
        raise ValueError("metadata must be a JSON object")
    nodes = 0
    stack: list[tuple[object, int]] = [(value, 0)]
    while stack:
        item, depth = stack.pop()
        nodes += 1
        if nodes > _MAX_METADATA_NODES:
            raise ValueError("metadata exceeds the node limit")
        if depth > _MAX_METADATA_DEPTH:
            raise ValueError("metadata exceeds the depth limit")
        if item is None or type(item) in (bool, str):
            continue
        if type(item) is int:
            if item.bit_length() > 64:
                raise ValueError("metadata integer is out of range")
            continue
        if type(item) is float:
            if not math.isfinite(item):
                raise ValueError("metadata numbers must be finite")
            continue
        if type(item) is list:
            stack.extend((child, depth + 1) for child in item)
            continue
        if type(item) is dict:
            for key, child in item.items():
                if type(key) is not str:
                    raise ValueError("metadata keys must be strings")
                stack.append((child, depth + 1))
            continue
        raise ValueError("metadata must contain only JSON values")
    return value


def _condition(matrix: np.ndarray) -> float | None:
    try:
        with np.errstate(over="ignore", invalid="ignore", divide="ignore"):
            value = float(np.linalg.cond(matrix))
    except np.linalg.LinAlgError:
        return None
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

    with np.errstate(over="ignore", invalid="ignore", divide="ignore"):
        schur_jacobi = C - (D / diagonal[np.newaxis, :]) @ G
    if not np.isfinite(schur_jacobi).all():
        raise np.linalg.LinAlgError("non-finite Schur-Jacobi approximation")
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
    tolerance = _validate_tolerance(tolerance)
    max_iterations = _positive_int(max_iterations, "max_iterations", _MAX_ITERATIONS)
    restart = _positive_int(restart, "restart", _MAX_ITERATIONS)
    if not callable(precondition):
        raise TypeError("precondition must be callable")

    def _real_array(value: object, label: str) -> np.ndarray:
        if (
            not isinstance(value, np.ndarray)
            or value.dtype.kind not in "fiu"
            or not np.isfinite(value).all()
        ):
            raise ValueError(f"{label} must be a finite real array")
        return np.asarray(value, dtype=float)

    matrix = _real_array(matrix, "matrix")
    rhs = _real_array(rhs, "rhs")
    if matrix.ndim != 2 or matrix.shape[0] != matrix.shape[1] or not matrix.size:
        raise ValueError("matrix must be a non-empty square array")
    n = matrix.shape[0]
    if rhs.shape != (n,):
        raise ValueError("rhs must be a vector matching the matrix size")
    if (original_matrix is None) != (original_rhs is None):
        raise ValueError("original_matrix and original_rhs must be supplied together")
    if original_matrix is not None and original_rhs is not None:
        original_matrix = _real_array(original_matrix, "original_matrix")
        original_rhs = _real_array(original_rhs, "original_rhs")
        if original_matrix.shape != matrix.shape or original_rhs.shape != rhs.shape:
            raise ValueError(
                "original system dimensions must match the transformed system"
            )
    x = np.zeros(n, dtype=float)
    iterations = 0
    with np.errstate(over="ignore", invalid="ignore", divide="ignore"):
        residual = _relative_norm(rhs - matrix @ x, rhs)
    if not math.isfinite(residual):
        raise FloatingPointError("non-finite GMRES residual")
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
        with np.errstate(over="ignore", invalid="ignore", divide="ignore"):
            residual_vector = rhs - matrix @ x
            beta = float(np.linalg.norm(residual_vector))
        if not math.isfinite(beta):
            raise FloatingPointError("non-finite GMRES residual")
        if beta == 0.0:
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
            if (
                not isinstance(z, np.ndarray)
                or z.shape != (n,)
                or z.dtype.kind not in "fiu"
                or not np.isfinite(z).all()
            ):
                raise np.linalg.LinAlgError(
                    "block preconditioner returned invalid vector"
                )
            z = np.asarray(z, dtype=float)
            Z[:, j] = z
            with np.errstate(over="ignore", invalid="ignore", divide="ignore"):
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
            with np.errstate(over="ignore", invalid="ignore", divide="ignore"):
                candidate = x + Z[:, : j + 1] @ y
                actual_residual = _relative_norm(rhs - matrix @ candidate, rhs)
            iterations += 1
            if not np.isfinite(candidate).all() or not math.isfinite(actual_residual):
                raise FloatingPointError("non-finite GMRES residual")
            best_x, best_residual = candidate, actual_residual
            residual_history.append(actual_residual)
            if original_matrix is not None and original_rhs is not None:
                with np.errstate(over="ignore", invalid="ignore", divide="ignore"):
                    original_residual = _relative_norm(
                        original_matrix @ candidate - original_rhs, original_rhs
                    )
                if not math.isfinite(original_residual):
                    raise FloatingPointError("non-finite original-system residual")
                original_residual_history.append(original_residual)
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
    with np.errstate(over="ignore", invalid="ignore", divide="ignore"):
        numerator = float(np.linalg.norm(value))
        denominator = max(float(np.linalg.norm(reference)), np.finfo(float).tiny)
        if math.isfinite(numerator) and math.isfinite(denominator):
            return numerator / denominator
        # Rescale both operands so the ratio stays representable even when
        # either norm alone overflows.
        value_scale = float(np.max(np.abs(value))) if value.size else 0.0
        reference_scale = float(np.max(np.abs(reference))) if reference.size else 0.0
        if not math.isfinite(value_scale):
            return math.inf
        if value_scale == 0.0:
            return 0.0
        scaled_numerator = float(np.linalg.norm(value / value_scale))
        if reference_scale == 0.0 or not math.isfinite(reference_scale):
            scaled_denominator = np.finfo(float).tiny / value_scale
            return scaled_numerator / scaled_denominator
        scaled_denominator = float(np.linalg.norm(reference / reference_scale))
        return (scaled_numerator / scaled_denominator) * (value_scale / reference_scale)


def run_prototype(
    payload: dict[str, Any],
    *,
    max_unknowns: int = 64,
    tolerance: float = 1e-10,
    max_iterations: int = 200,
    restart: int = 30,
    preconditioners: list[str] | None = None,
) -> dict[str, Any]:
    if type(payload) is not dict:
        raise TypeError("input document must be a JSON object")
    if any(type(key) is not str for key in payload):
        raise TypeError("input document keys must be strings")
    max_unknowns = _positive_int(max_unknowns, "max_unknowns", _MAX_UNKNOWNS)
    max_iterations = _positive_int(max_iterations, "max_iterations", _MAX_ITERATIONS)
    restart = _positive_int(restart, "restart", _MAX_ITERATIONS)
    tolerance = _validate_tolerance(tolerance)
    if preconditioners is None:
        preconditioner_names = ["block-jacobi"]
    elif type(preconditioners) in (list, tuple):
        preconditioner_names = list(preconditioners)
    else:
        raise ValueError(
            f"preconditioners must be a non-empty list selected from {PRECONDITIONERS}"
        )
    if not preconditioner_names or any(
        type(name) is not str or name not in PRECONDITIONERS
        for name in preconditioner_names
    ):
        raise ValueError(
            f"preconditioners must be a non-empty list selected from {PRECONDITIONERS}"
        )
    if len(set(preconditioner_names)) != len(preconditioner_names):
        raise ValueError("preconditioner names must be unique")
    metadata = _validate_metadata(payload.get("metadata", {}))

    A, D, G, H, W, C = (
        _matrix(payload, name, max_unknowns) for name in ("A", "D", "G", "H", "W", "C")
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
    if type(raw_gammas) is not list or not 1 <= len(raw_gammas) <= _MAX_GAMMAS:
        raise ValueError("gamma must be a non-empty array of positive numbers")
    gammas = [_finite_float(value, "gamma") for value in raw_gammas]
    if any(value <= 0.0 for value in gammas):
        raise ValueError("every gamma must be finite and positive")

    K = np.block([[A, G], [D, C]])
    rhs = np.concatenate((f, g))
    try:
        with np.errstate(over="ignore", invalid="ignore", divide="ignore"):
            reference = np.linalg.solve(K, rhs)
    except np.linalg.LinAlgError as exc:
        raise ValueError(
            "original block system is singular; gauge fixing/compatibility is required"
        ) from exc
    if not np.isfinite(reference).all():
        raise ValueError("direct reference solution is non-finite")

    runs: list[dict[str, Any]] = []
    # Each configuration carries its own row-equivalence errors; reporting the
    # last gamma's errors for every augmented run would misstate the check.
    configurations: list[
        tuple[
            str,
            float | None,
            np.ndarray,
            np.ndarray,
            np.ndarray,
            np.ndarray,
            float | None,
            float | None,
        ]
    ] = [("baseline", None, A, G, K, rhs, None, None)]
    for gamma in gammas:
        try:
            with np.errstate(over="ignore", invalid="ignore", divide="ignore"):
                W_inv_D = np.linalg.solve(W, D)
                W_inv_C = np.linalg.solve(W, C)
                W_inv_g = np.linalg.solve(W, g)
                A_gamma = A + gamma * (H @ W_inv_D)
                G_gamma = G + gamma * (H @ W_inv_C)
                f_gamma = f + gamma * (H @ W_inv_g)
                E_top_right = gamma * np.linalg.solve(W.T, H.T).T
        except np.linalg.LinAlgError as exc:
            raise ValueError("W must be nonsingular for augmentation") from exc
        if not all(
            np.isfinite(block).all()
            for block in (A_gamma, G_gamma, f_gamma, E_top_right)
        ):
            raise ArithmeticError(
                f"augmented system is non-finite for gamma={gamma} (overflow)"
            )
        K_gamma = np.block([[A_gamma, G_gamma], [D, C]])
        rhs_gamma = np.concatenate((f_gamma, g))
        E = np.block(
            [[np.eye(nu), E_top_right], [np.zeros((npres, nu)), np.eye(npres)]]
        )
        with np.errstate(over="ignore", invalid="ignore", divide="ignore"):
            row_operator_error = _relative_norm(K_gamma - E @ K, E @ K)
            row_rhs_error = _relative_norm(rhs_gamma - E @ rhs, E @ rhs)
        if (
            not math.isfinite(row_operator_error)
            or not math.isfinite(row_rhs_error)
            or row_operator_error > 1e-12
            or row_rhs_error > 1e-12
        ):
            raise ArithmeticError(
                "row augmentation failed its C-aware equivalence check"
            )
        configurations.append(
            (
                "augmented",
                gamma,
                A_gamma,
                G_gamma,
                K_gamma,
                rhs_gamma,
                row_operator_error,
                row_rhs_error,
            )
        )

    condition_by_matrix = {
        id(matrix): _condition(matrix) for _, _, _, _, matrix, _, _, _ in configurations
    }
    for preconditioner_name in preconditioner_names:
        for (
            method,
            gamma,
            A_block,
            G_block,
            matrix,
            solve_rhs,
            row_operator_error,
            row_rhs_error,
        ) in configurations:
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
                with np.errstate(over="ignore", invalid="ignore", divide="ignore"):
                    original_residual = _relative_norm(K @ solution - rhs, rhs)
                    solution_difference = _relative_norm(
                        solution - reference, reference
                    )
                if not math.isfinite(original_residual) or not math.isfinite(
                    solution_difference
                ):
                    raise FloatingPointError(
                        "non-finite original-system residual or reference difference"
                    )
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
        "metadata": metadata,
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


def _checked_path(path: object) -> str:
    if isinstance(path, (str, os.PathLike)):
        text = os.fspath(path)
        if type(text) is not str:
            raise ValueError("path must be a text path")
    else:
        raise TypeError("path must be a path")
    if not text or len(text) > _MAX_PATH_CHARS or "\x00" in text:
        raise ValueError("path must be a bounded non-empty path")
    if any(ord(char) < 0x20 or ord(char) == 0x7F for char in text):
        raise ValueError("path must not contain control characters")
    return text


def _read_input(path: str) -> bytes:
    flags = os.O_RDONLY | getattr(os, "O_NONBLOCK", 0)
    try:
        fd = os.open(path, flags)
    except (FileNotFoundError, NotADirectoryError):
        raise
    except OSError as exc:
        raise ValueError(f"cannot open {path}: {exc.strerror or exc}") from None
    try:
        info = os.fstat(fd)
        if not stat.S_ISREG(info.st_mode):
            raise ValueError(f"{path} is not a regular file")
        if info.st_size > _MAX_INPUT_BYTES:
            raise ValueError(f"{path} exceeds the {_MAX_INPUT_BYTES}-byte cap")
        chunks: list[bytes] = []
        remaining = _MAX_INPUT_BYTES + 1
        while remaining > 0:
            chunk = os.read(fd, min(1024 * 1024, remaining))
            if not chunk:
                break
            chunks.append(chunk)
            remaining -= len(chunk)
        data = b"".join(chunks)
        if len(data) > _MAX_INPUT_BYTES:
            raise ValueError(f"{path} exceeds the {_MAX_INPUT_BYTES}-byte cap")
        return data
    finally:
        os.close(fd)


def _strict_object(pairs: list[tuple[str, object]]) -> dict:
    record: dict = {}
    for key, value in pairs:
        if key in record:
            raise ValueError(f"duplicate JSON key: {key}")
        record[key] = value
    return record


def _reject_constant(name: str) -> object:
    raise ValueError(f"non-finite JSON constant: {name}")


def _strict_float(text: str) -> float:
    value = float(text)
    if not math.isfinite(value):
        raise ValueError(f"JSON number overflows to a non-finite value: {text}")
    if value == 0.0 and any(
        char in "123456789" for char in text.split("e")[0].split("E")[0]
    ):
        raise ValueError(f"JSON number underflows to zero: {text}")
    return value


def _load_payload(path: str) -> tuple[dict[str, Any], bytes]:
    raw = _read_input(path)
    try:
        payload = json.loads(
            raw.decode("utf-8"),
            object_pairs_hook=_strict_object,
            parse_constant=_reject_constant,
            parse_float=_strict_float,
        )
    except RecursionError:
        raise ValueError("input JSON is nested too deeply") from None
    except (UnicodeDecodeError, json.JSONDecodeError) as exc:
        raise ValueError(f"invalid input JSON: {exc}") from None
    if type(payload) is not dict:
        raise ValueError("input document must be a JSON object")
    return payload, raw


def _write_output(path: str, text: str, protected: tuple[str, ...]) -> None:
    for protected_path in protected:
        try:
            same = os.path.samefile(path, protected_path)
        except OSError:
            same = os.path.realpath(path) == os.path.realpath(protected_path)
        if same:
            raise ValueError("output would overwrite an input or the script")
    if os.path.islink(path) or (os.path.lexists(path) and not os.path.isfile(path)):
        raise ValueError("output is not a regular file")
    parent = Path(path).parent
    fd, temporary = tempfile.mkstemp(
        dir=parent, prefix=".prototype_augmented_lagrangian-", suffix=".tmp"
    )
    try:
        with os.fdopen(fd, "w", encoding="utf-8") as stream:
            stream.write(text)
        mode = stat.S_IMODE(os.stat(path).st_mode) if os.path.exists(path) else 0o644
        os.chmod(temporary, mode)
        os.replace(temporary, path)
    except BaseException:
        try:
            os.unlink(temporary)
        except OSError:
            pass
        raise


def main(argv: list[str] | None = None) -> int:
    if argv is not None and (
        type(argv) not in (list, tuple) or any(type(item) is not str for item in argv)
    ):
        print(
            "augmented-Lagrangian prototype: argv must be a list of strings",
            file=sys.stderr,
        )
        return 2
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
    try:
        args = parser.parse_args(argv)
    except SystemExit as exc:  # argparse already printed usage/help
        return exc.code if type(exc.code) is int else 2
    try:
        input_path = _checked_path(args.input)
        payload, input_bytes = _load_payload(input_path)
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
                "input_file": Path(input_path).name,
                "input_bytes": len(input_bytes),
                "input_sha256": hashlib.sha256(input_bytes).hexdigest(),
            }
        )
        text = json.dumps(report, indent=2, sort_keys=True, allow_nan=False) + "\n"
        if args.output is None:
            sys.stdout.write(text)
        else:
            _write_output(_checked_path(args.output), text, (input_path, __file__))
        return 0 if all(run["status"] == "converged" for run in report["runs"]) else 2
    except BrokenPipeError:
        return 2
    except (
        OSError,
        TypeError,
        ValueError,
        OverflowError,
        RecursionError,
        np.linalg.LinAlgError,
        ArithmeticError,
    ) as exc:
        print(f"augmented-Lagrangian prototype: {exc}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
