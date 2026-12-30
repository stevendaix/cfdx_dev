#!/usr/bin/env python3
"""Small dense, matrix-level diagnostic for a C-aware augmented Schur update.

Input JSON keys (all matrices are row-major arrays): A, D, G, H, W, C, gamma.
The tool checks
    A_gamma = A + gamma H W^{-1} D,
    S = C - D A^{-1} G,
    T = gamma^{-1} W + D A^{-1} H,
    S_gamma = C - D A_gamma^{-1} G
against S + (D A^{-1} H) T^{-1} (D A^{-1} G).

This is a bounded dense algebra diagnostic, not a CFD physical qualification,
solver integration, scalable sparse method, or acceptance gate.
"""

from __future__ import annotations

import argparse
import json
import math
import os
import stat
import sys
import tempfile
from pathlib import Path
from typing import Any

import numpy as np

SCHEMA = "cfdx.augmented_schur_diagnostic.v1"
_MAX_UNKNOWNS = 512
_MAX_GAMMAS = 1024
_MAX_INPUT_BYTES = 16 * 1024 * 1024
_MAX_PATH_CHARS = 4096
_MAX_METADATA_DEPTH = 32
_MAX_METADATA_NODES = 10_000
SCOPE = {
    "classification": "matrix_algebra_diagnostic_only",
    "physical_qualification": False,
    "production_solver_integration": False,
    "full_block_system_equivalence": False,
    "dense_reference_limit": True,
    "notes": [
        "A small-matrix consistency check, not evidence of CFD model validity.",
        "This checks a Schur identity with G and C held fixed; it is not a row-equivalence transformation of the full block system.",
        "No symmetry, positive-definiteness, or invertibility of the base Schur S is assumed.",
        "A, W, T and each A_gamma must be nonsingular for the identity comparison.",
        "C=L G is reported as a least-squares factorization residual, not assumed.",
    ],
}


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


def _matrix(payload: dict[str, Any], name: str, max_unknowns: int) -> np.ndarray:
    if name not in payload:
        raise ValueError(f"missing required matrix '{name}'")
    raw = payload[name]
    if type(raw) is not list or not raw:
        raise ValueError(f"matrix '{name}' must be a non-empty 2D array")
    if len(raw) > max_unknowns:
        raise ValueError(
            f"dense diagnostic limit exceeded: matrix '{name}' has "
            f"{len(raw)} rows, limit={max_unknowns}"
        )
    width: int | None = None
    rows: list[list[float]] = []
    for row in raw:
        if type(row) is not list or not row:
            raise ValueError(f"matrix '{name}' must be a non-empty 2D array")
        if width is None:
            width = len(row)
            if width > max_unknowns:
                raise ValueError(
                    f"dense diagnostic limit exceeded: matrix '{name}' has "
                    f"{width} columns, limit={max_unknowns}"
                )
        elif len(row) != width:
            raise ValueError(f"matrix '{name}' must be a rectangular 2D array")
        rows.append([_finite_float(entry, f"matrix '{name}' entry") for entry in row])
    return np.asarray(rows, dtype=float)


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


def _rank_condition(matrix: np.ndarray) -> dict[str, Any]:
    with np.errstate(over="ignore", invalid="ignore", divide="ignore"):
        singular_values = np.linalg.svd(matrix, compute_uv=False)
        rank = int(np.linalg.matrix_rank(matrix))
        cond = float(np.linalg.cond(matrix))

    def _finite_or_none(value: float) -> float | None:
        return value if math.isfinite(value) else None

    return {
        "shape": [int(matrix.shape[0]), int(matrix.shape[1])],
        "rank": rank,
        "full_rank": rank == min(matrix.shape),
        "condition_2": _finite_or_none(cond),
        "sigma_max": _finite_or_none(float(singular_values[0]))
        if singular_values.size
        else 0.0,
        "sigma_min": _finite_or_none(float(singular_values[-1]))
        if singular_values.size
        else 0.0,
    }


def _scaled_frobenius(matrix: np.ndarray) -> tuple[float, float]:
    """Return (norm / scale, scale) without overflowing the norm itself."""
    scale = float(np.max(np.abs(matrix))) if matrix.size else 0.0
    if scale == 0.0 or not math.isfinite(scale):
        return 0.0, scale
    with np.errstate(over="ignore", invalid="ignore", divide="ignore"):
        return float(np.linalg.norm(matrix / scale, ord="fro")), scale


def _relative_frobenius_error(actual: np.ndarray, expected: np.ndarray) -> float:
    with np.errstate(over="ignore", invalid="ignore", divide="ignore"):
        difference = actual - expected
        numerator = float(np.linalg.norm(difference, ord="fro"))
        denominator = max(
            float(np.linalg.norm(actual, ord="fro")),
            float(np.linalg.norm(expected, ord="fro")),
            np.finfo(float).tiny,
        )
        if math.isfinite(numerator) and math.isfinite(denominator):
            return numerator / denominator
    diff_norm, diff_scale = _scaled_frobenius(difference)
    actual_norm, actual_scale = _scaled_frobenius(actual)
    expected_norm, expected_scale = _scaled_frobenius(expected)
    denominator = max(
        actual_norm * actual_scale,
        expected_norm * expected_scale,
        np.finfo(float).tiny,
    )
    if not math.isfinite(denominator):
        # Both operands are near the float ceiling; rescale by the larger
        # operand scale so the ratio stays representable.
        scale = max(actual_scale, expected_scale)
        denominator = max(
            actual_norm * (actual_scale / scale),
            expected_norm * (expected_scale / scale),
            np.finfo(float).tiny,
        )
        return (diff_norm * (diff_scale / scale)) / denominator
    return (diff_norm * diff_scale) / denominator


def _all_finite(*matrices: np.ndarray) -> bool:
    return all(bool(np.isfinite(matrix).all()) for matrix in matrices)


def analyze(
    payload: dict[str, Any],
    *,
    max_unknowns: int = 64,
    identity_tolerance: float = 1e-10,
) -> dict[str, Any]:
    if type(payload) is not dict:
        raise TypeError("input document must be a JSON object")
    if any(type(key) is not str for key in payload):
        raise TypeError("input document keys must be strings")
    if type(max_unknowns) is not int or not 1 <= max_unknowns <= _MAX_UNKNOWNS:
        raise ValueError(f"max_unknowns must be an integer in [1, {_MAX_UNKNOWNS}]")
    tolerance = _finite_float(identity_tolerance, "identity_tolerance")
    if not 0.0 < tolerance <= 1.0:
        raise ValueError("identity_tolerance must be in (0, 1]")
    metadata = _validate_metadata(payload.get("metadata", {}))

    A, D, G, H, W, C = (
        _matrix(payload, key, max_unknowns) for key in ("A", "D", "G", "H", "W", "C")
    )
    nv = A.shape[0]
    if A.shape != (nv, nv):
        raise ValueError("A must be square")
    if D.shape[1] != nv:
        raise ValueError("D must have the same velocity-column count as A")
    npres = D.shape[0]
    expected_shapes = {
        "G": (nv, npres),
        "H": (nv, npres),
        "W": (npres, npres),
        "C": (npres, npres),
    }
    for name, expected in expected_shapes.items():
        actual = {"G": G, "H": H, "W": W, "C": C}[name].shape
        if actual != expected:
            raise ValueError(f"{name} has shape {actual}, expected {expected}")

    gammas_raw = payload.get("gamma")
    if type(gammas_raw) in (int, float):
        gamma_values: list[object] = [gammas_raw]
    elif type(gammas_raw) is list and 1 <= len(gammas_raw) <= _MAX_GAMMAS:
        gamma_values = list(gammas_raw)
    else:
        raise ValueError(
            "gamma must be a non-zero number or a non-empty array of numbers"
        )
    gammas = [_finite_float(value, "gamma") for value in gamma_values]
    if any(gamma == 0.0 for gamma in gammas):
        raise ValueError("every gamma must be finite and non-zero")

    try:
        base_ops = {
            name: _rank_condition(matrix)
            for name, matrix in {
                "A": A,
                "D": D,
                "G": G,
                "H": H,
                "W": W,
                "C": C,
            }.items()
        }
    except np.linalg.LinAlgError as exc:
        raise ValueError(f"operator SVD did not converge: {exc}") from None

    # Find the least-squares L for C ~= L G, without assuming that G is full rank.
    with np.errstate(over="ignore", invalid="ignore", divide="ignore"):
        try:
            least_squares_solution, _, factor_rank, _ = np.linalg.lstsq(
                G.T, C.T, rcond=None
            )
        except np.linalg.LinAlgError as exc:
            raise ValueError(
                f"C-through-G least squares did not converge: {exc}"
            ) from None
        L = least_squares_solution.T
        factor_difference = L @ G - C
    if not _all_finite(L, factor_difference):
        raise ValueError("C-through-G factorization is not finite")
    diff_norm, diff_scale = _scaled_frobenius(factor_difference)
    c_norm, c_scale = _scaled_frobenius(C)
    with np.errstate(over="ignore", invalid="ignore", divide="ignore"):
        factor_residual = diff_norm * diff_scale
        factor_scale = max(c_norm * c_scale, np.finfo(float).tiny)
        if math.isfinite(factor_scale):
            relative_residual = factor_residual / factor_scale
        else:
            relative_residual = (diff_norm * (diff_scale / c_scale)) / max(
                c_norm, np.finfo(float).tiny
            )
    if not math.isfinite(relative_residual):
        raise ValueError("C-through-G relative residual is not finite")

    base_schur = None
    base_R = None
    base_X = None
    W_inv_D = None
    base_failure = None
    try:
        if not base_ops["A"]["full_rank"]:
            raise np.linalg.LinAlgError("A is rank deficient")
        if not base_ops["W"]["full_rank"]:
            raise np.linalg.LinAlgError("W is rank deficient")
        with np.errstate(over="ignore", invalid="ignore", divide="ignore"):
            AinvG = np.linalg.solve(A, G)
            AinvH = np.linalg.solve(A, H)
            W_inv_D = np.linalg.solve(W, D)
            base_X = D @ AinvG
            base_R = D @ AinvH
            base_schur = C - base_X
        if not _all_finite(AinvG, AinvH, W_inv_D, base_X, base_R, base_schur):
            raise np.linalg.LinAlgError("non-finite derived base operator (overflow)")
    except np.linalg.LinAlgError as exc:
        base_failure = str(exc)
        base_schur = None
        base_R = None
        base_X = None
        W_inv_D = None

    cases: list[dict[str, Any]] = []
    for gamma in gammas:
        case: dict[str, Any] = {"gamma": gamma}
        if base_failure is not None:
            case.update(
                {
                    "status": "not_evaluable",
                    "reason": base_failure,
                    "identity_error_relative_frobenius": None,
                    "identity_within_tolerance": None,
                }
            )
            cases.append(case)
            continue
        assert (
            base_R is not None
            and base_X is not None
            and base_schur is not None
            and W_inv_D is not None
        )
        with np.errstate(over="ignore", invalid="ignore", divide="ignore"):
            A_gamma = A + gamma * H @ W_inv_D
            T = W / gamma + base_R
        try:
            case_ops = {
                name: _rank_condition(matrix)
                for name, matrix in {
                    "A_gamma": A_gamma,
                    "T": T,
                    "S_base": base_schur,
                }.items()
            }
            case["operators"] = case_ops
            if not _all_finite(A_gamma, T):
                raise np.linalg.LinAlgError("non-finite derived operator (overflow)")
            if not case_ops["A_gamma"]["full_rank"]:
                raise np.linalg.LinAlgError("A_gamma is rank deficient")
            if not case_ops["T"]["full_rank"]:
                raise np.linalg.LinAlgError("T is rank deficient")
            with np.errstate(over="ignore", invalid="ignore", divide="ignore"):
                direct_schur = C - D @ np.linalg.solve(A_gamma, G)
                predicted_schur = base_schur + base_R @ np.linalg.solve(T, base_X)
            if not _all_finite(direct_schur, predicted_schur):
                raise np.linalg.LinAlgError(
                    "non-finite derived Schur complement (overflow)"
                )
            error = _relative_frobenius_error(direct_schur, predicted_schur)
            if not math.isfinite(error):
                raise np.linalg.LinAlgError("non-finite identity error (overflow)")
            case_ops["S_augmented"] = _rank_condition(direct_schur)
            case["direct_schur"] = direct_schur.tolist()
            case["woodbury_predicted_schur"] = predicted_schur.tolist()
            case["identity_error_relative_frobenius"] = error
            case["identity_within_tolerance"] = error <= tolerance
            case["status"] = (
                "algebraic_identity_consistent"
                if error <= tolerance
                else "algebraic_identity_mismatch"
            )
        except np.linalg.LinAlgError as exc:
            case.update(
                {
                    "status": "not_evaluable",
                    "reason": str(exc),
                    "identity_error_relative_frobenius": None,
                    "identity_within_tolerance": None,
                }
            )
        cases.append(case)

    return {
        "schema": SCHEMA,
        "scope": SCOPE,
        "metadata": metadata,
        "dimensions": {"velocity_unknowns": nv, "pressure_unknowns": npres},
        "input_operators": base_ops,
        "base_schur": None if base_schur is None else base_schur.tolist(),
        "C_through_G_factorization": {
            "relation_tested": "C approximately equals L times G",
            "L_least_squares": L.tolist(),
            "rank_of_G_transpose": int(factor_rank),
            "residual_frobenius": factor_residual
            if math.isfinite(factor_residual)
            else None,
            "relative_residual_frobenius": relative_residual,
            "interpretation": "diagnostic only; boundary/remainder blocks may prevent exact factorization",
        },
        "identity_tolerance": tolerance,
        "cases": cases,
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


def _load_payload(path: str) -> dict[str, Any]:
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
    return payload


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
        dir=parent, prefix=".diagnose_augmented_schur-", suffix=".tmp"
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
            "augmented Schur diagnostic: argv must be a list of strings",
            file=sys.stderr,
        )
        return 2
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "input",
        type=Path,
        help="JSON file containing dense A,D,G,H,W,C matrices and gamma",
    )
    parser.add_argument(
        "-o", "--output", type=Path, help="write report JSON here (default: stdout)"
    )
    parser.add_argument(
        "--max-unknowns",
        type=int,
        default=64,
        help="dense block-size limit (default: 64)",
    )
    parser.add_argument(
        "--identity-tolerance",
        type=float,
        default=1e-10,
        help="relative algebraic residual tolerance",
    )
    try:
        args = parser.parse_args(argv)
    except SystemExit as exc:  # argparse already printed usage/help
        return exc.code if type(exc.code) is int else 2
    try:
        input_path = _checked_path(args.input)
        payload = _load_payload(input_path)
        report = analyze(
            payload,
            max_unknowns=args.max_unknowns,
            identity_tolerance=args.identity_tolerance,
        )
        text = json.dumps(report, indent=2, sort_keys=True, allow_nan=False) + "\n"
        if args.output is None:
            sys.stdout.write(text)
        else:
            _write_output(_checked_path(args.output), text, (input_path, __file__))
        if any(
            case["status"] == "algebraic_identity_mismatch" for case in report["cases"]
        ):
            return 2
        if any(
            case["status"] != "algebraic_identity_consistent"
            for case in report["cases"]
        ):
            return 3
        return 0
    except BrokenPipeError:
        return 2
    except (
        OSError,
        TypeError,
        ValueError,
        OverflowError,
        RecursionError,
        np.linalg.LinAlgError,
    ) as exc:
        print(f"augmented Schur diagnostic: {exc}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
