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
import sys
from pathlib import Path
from typing import Any

import numpy as np

SCHEMA = "cfdx.augmented_schur_diagnostic.v1"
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


def _matrix(payload: dict[str, Any], name: str) -> np.ndarray:
    if name not in payload:
        raise ValueError(f"missing required matrix '{name}'")
    try:
        value = np.asarray(payload[name], dtype=float)
    except (TypeError, ValueError) as exc:
        raise ValueError(f"matrix '{name}' must be a numeric 2D array") from exc
    if value.ndim != 2 or not value.size:
        raise ValueError(f"matrix '{name}' must be a non-empty 2D array")
    if not np.isfinite(value).all():
        raise ValueError(f"matrix '{name}' contains a non-finite entry")
    return value


def _rank_condition(matrix: np.ndarray) -> dict[str, Any]:
    singular_values = np.linalg.svd(matrix, compute_uv=False)
    rank = int(np.linalg.matrix_rank(matrix))
    cond = float(np.linalg.cond(matrix))
    return {
        "shape": [int(matrix.shape[0]), int(matrix.shape[1])],
        "rank": rank,
        "full_rank": rank == min(matrix.shape),
        "condition_2": cond if math.isfinite(cond) else None,
        "sigma_max": float(singular_values[0]) if singular_values.size else 0.0,
        "sigma_min": float(singular_values[-1]) if singular_values.size else 0.0,
    }


def _relative_frobenius_error(actual: np.ndarray, expected: np.ndarray) -> float:
    numerator = float(np.linalg.norm(actual - expected, ord="fro"))
    denominator = max(
        float(np.linalg.norm(actual, ord="fro")),
        float(np.linalg.norm(expected, ord="fro")),
        np.finfo(float).tiny,
    )
    return numerator / denominator


def analyze(
    payload: dict[str, Any],
    *,
    max_unknowns: int = 64,
    identity_tolerance: float = 1e-10,
) -> dict[str, Any]:
    if not isinstance(payload, dict):
        raise TypeError("input document must be a JSON object")
    if max_unknowns < 1:
        raise ValueError("max_unknowns must be positive")
    if not math.isfinite(identity_tolerance) or identity_tolerance <= 0:
        raise ValueError("identity_tolerance must be finite and positive")

    A, D, G, H, W, C = (_matrix(payload, key) for key in ("A", "D", "G", "H", "W", "C"))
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
    if max(nv, npres) > max_unknowns:
        raise ValueError(
            f"dense diagnostic limit exceeded: velocity={nv}, pressure={npres}, "
            f"limit={max_unknowns}"
        )

    gammas_raw = payload.get("gamma")
    if isinstance(gammas_raw, (int, float)) and not isinstance(gammas_raw, bool):
        gammas = [float(gammas_raw)]
    elif (
        isinstance(gammas_raw, list)
        and gammas_raw
        and all(
            isinstance(value, (int, float)) and not isinstance(value, bool)
            for value in gammas_raw
        )
    ):
        gammas = [float(value) for value in gammas_raw]
    else:
        raise ValueError(
            "gamma must be a non-zero number or a non-empty array of numbers"
        )
    if any(not math.isfinite(gamma) or gamma == 0.0 for gamma in gammas):
        raise ValueError("every gamma must be finite and non-zero")

    base_ops = {
        name: _rank_condition(matrix)
        for name, matrix in {"A": A, "D": D, "G": G, "H": H, "W": W, "C": C}.items()
    }

    # Find the least-squares L for C ~= L G, without assuming that G is full rank.
    least_squares_solution, _, factor_rank, _ = np.linalg.lstsq(G.T, C.T, rcond=None)
    L = least_squares_solution.T
    factor_residual = float(np.linalg.norm(L @ G - C, ord="fro"))
    factor_scale = max(float(np.linalg.norm(C, ord="fro")), np.finfo(float).tiny)

    base_schur = None
    base_R = None
    base_X = None
    base_failure = None
    try:
        if not base_ops["A"]["full_rank"]:
            raise np.linalg.LinAlgError("A is rank deficient")
        if not base_ops["W"]["full_rank"]:
            raise np.linalg.LinAlgError("W is rank deficient")
        AinvG = np.linalg.solve(A, G)
        AinvH = np.linalg.solve(A, H)
        W_inv_D = np.linalg.solve(W, D)
        base_X = D @ AinvG
        base_R = D @ AinvH
        base_schur = C - base_X
    except np.linalg.LinAlgError as exc:
        base_failure = str(exc)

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
        assert base_R is not None and base_X is not None and base_schur is not None
        A_gamma = A + gamma * H @ W_inv_D
        T = W / gamma + base_R
        case_ops = {
            name: _rank_condition(matrix)
            for name, matrix in {
                "A_gamma": A_gamma,
                "T": T,
                "S_base": base_schur,
            }.items()
        }
        case["operators"] = case_ops
        try:
            if not case_ops["A_gamma"]["full_rank"]:
                raise np.linalg.LinAlgError("A_gamma is rank deficient")
            if not case_ops["T"]["full_rank"]:
                raise np.linalg.LinAlgError("T is rank deficient")
            direct_schur = C - D @ np.linalg.solve(A_gamma, G)
            predicted_schur = base_schur + base_R @ np.linalg.solve(T, base_X)
            error = _relative_frobenius_error(direct_schur, predicted_schur)
            case_ops["S_augmented"] = _rank_condition(direct_schur)
            case["direct_schur"] = direct_schur.tolist()
            case["woodbury_predicted_schur"] = predicted_schur.tolist()
            case["identity_error_relative_frobenius"] = error
            case["identity_within_tolerance"] = error <= identity_tolerance
            case["status"] = (
                "algebraic_identity_consistent"
                if error <= identity_tolerance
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
        "metadata": payload.get("metadata", {}),
        "dimensions": {"velocity_unknowns": nv, "pressure_unknowns": npres},
        "input_operators": base_ops,
        "base_schur": None if base_schur is None else base_schur.tolist(),
        "C_through_G_factorization": {
            "relation_tested": "C approximately equals L times G",
            "L_least_squares": L.tolist(),
            "rank_of_G_transpose": int(factor_rank),
            "residual_frobenius": factor_residual,
            "relative_residual_frobenius": factor_residual / factor_scale,
            "interpretation": "diagnostic only; boundary/remainder blocks may prevent exact factorization",
        },
        "identity_tolerance": identity_tolerance,
        "cases": cases,
    }


def main(argv: list[str] | None = None) -> int:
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
    args = parser.parse_args(argv)
    try:
        payload = json.loads(args.input.read_text(encoding="utf-8"))
        report = analyze(
            payload,
            max_unknowns=args.max_unknowns,
            identity_tolerance=args.identity_tolerance,
        )
        text = json.dumps(report, indent=2, sort_keys=True, allow_nan=False) + "\n"
        if args.output is None:
            sys.stdout.write(text)
        else:
            args.output.write_text(text, encoding="utf-8")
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
    except (
        OSError,
        json.JSONDecodeError,
        TypeError,
        ValueError,
        np.linalg.LinAlgError,
    ) as exc:
        print(f"augmented Schur diagnostic: {exc}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
