"""V39 forensic PCD composition A/B on one production-captured saddle matrix.

The two noncommuting orders and both signs are compared against the same
true frozen Schur. This does not select or validate a production solver.
A SIMPLE diagonal-velocity and cell-local 3x3 surrogate are oracle-only
comparators (their exact dense inverse is NOT a production preconditioner).

Inputs are parsed strictly and fail-closed through the V38 single-read
capture analysis: the matrices analyzed here are exactly the bytes whose
SHA-256 digests are reported, never a second read. The optional native
HDF5 mesh must use the producer form (float64 points, uint64 CSR), is read
once as a bounded regular file, must be a distinct physical file from the
five captures, and its topology is validated before any center is emitted.
The JSON report is created exclusively and never overwrites an existing
file, an input, the mesh, a symlink target or this script.
"""

from __future__ import annotations

import argparse
import io
import json
import math
import os
import sys
import warnings
from pathlib import Path

import numpy as np
from diagnose_pcd_schur_v38 import (
    _checked_max_cells,
    _checked_path,
    _cli_float,
    _cli_int,
    _read_bounded,
    _write_output_exclusive,
    analyze_with_operators,
    matrix_market,
    normalized_gap,
    pressure_operator,
)
from scipy.linalg import LinAlgWarning, lu_factor, lu_solve

SCHEMA = "cfdx-pcd-orientation-audit/v39"

# Kept importable for callers/tests that referenced the V38 readers through
# this module; analyze() itself no longer re-reads any capture.
__all__ = [
    "SCHEMA",
    "analyze",
    "certify_action",
    "exact_schur",
    "hotspot_coordinates",
    "main",
    "matrix_market",
    "pressure_operator",
    "surrogate_schur",
]

_MAX_CELLS = 1024
_MAX_MESH_BYTES = 64 * 1024 * 1024
_MESH_DATASETS = (
    "points",
    "cell_offsets",
    "cell_faces",
    "face_offsets",
    "face_vertices",
)


def _checked_cells(n: object) -> int:
    if type(n) is not int or not 1 <= n <= _MAX_CELLS:
        raise ValueError(f"pressure cells must be an integer within 1..{_MAX_CELLS}")
    return n


def _checked_array(value: object, label: str, shape: tuple[int, ...]) -> np.ndarray:
    if not isinstance(value, np.ndarray) or value.dtype.kind not in "fiu":
        raise ValueError(f"{label} must be a real numeric NumPy array")
    if value.shape != shape:
        raise ValueError(f"{label} dimensions inconsistent with pressure size")
    with np.errstate(over="ignore", invalid="ignore"):
        array = np.asarray(value, dtype=np.float64)
    if not np.isfinite(array).all():
        raise ValueError(f"{label} must be finite")
    return array


def _lu_solve(matrix: np.ndarray, rhs: np.ndarray, label: str) -> np.ndarray:
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("error", LinAlgWarning)
            with np.errstate(over="ignore", invalid="ignore", divide="ignore"):
                lu, piv = lu_factor(matrix, check_finite=True)
                result = lu_solve((lu, piv), rhs, check_finite=True)
    except (LinAlgWarning, np.linalg.LinAlgError, ValueError) as exc:
        raise ValueError(f"singular/nonfinite {label}: {exc}") from None
    if not np.isfinite(result).all():
        raise ValueError(f"nonfinite solution from {label}")
    return result


def _split_coupled(a: np.ndarray, n: int):
    return (
        a[: 3 * n, : 3 * n],
        a[: 3 * n, 3 * n :],
        a[3 * n :, : 3 * n],
        a[3 * n :, 3 * n :],
    )


def exact_schur(a: np.ndarray, b: np.ndarray, n: int) -> tuple[np.ndarray, np.ndarray]:
    n = _checked_cells(n)
    a = _checked_array(a, "V39 coupled A", (4 * n, 4 * n))
    b = _checked_array(b, "V39 coupled b", (4 * n, 1))
    u, g, d, c = _split_coupled(a, n)
    with np.errstate(over="ignore", invalid="ignore"):
        s = c - d @ _lu_solve(u, g, "coupled velocity block")
        r = b[3 * n :, 0] - d @ _lu_solve(u, b[: 3 * n, 0], "coupled velocity block")
    if not np.isfinite(s).all() or not np.isfinite(r).all():
        raise ValueError("nonfinite exact Schur matrix or RHS")
    return s, r


def surrogate_schur(a: np.ndarray, n: int, mode: str) -> np.ndarray:
    """Construct a diagnostic C-D Hinv G from diag or local 3x3 velocity H."""
    n = _checked_cells(n)
    a = _checked_array(a, "V39 coupled A", (4 * n, 4 * n))
    if type(mode) is not str or mode not in (
        "scalar_velocity_diagonal",
        "cell_local_3x3",
    ):
        raise ValueError("unknown local velocity surrogate")
    u, g, d, c = _split_coupled(a, n)
    if mode == "scalar_velocity_diagonal":
        diag = np.diag(u)
        if np.any(diag == 0):
            raise ValueError("zero velocity diagonal in surrogate")
        with np.errstate(over="ignore", invalid="ignore", divide="ignore"):
            h_inv_g = g / diag[:, None]
    else:
        h_inv_g = np.zeros_like(g)
        for cell in range(n):
            ids = [cell + comp * n for comp in range(3)]
            block = u[np.ix_(ids, ids)]
            h_inv_g[ids, :] = _lu_solve(block, g[ids, :], "cell-local 3x3 block")
    with np.errstate(over="ignore", invalid="ignore"):
        approx = c - d @ h_inv_g
    if not np.isfinite(h_inv_g).all() or not np.isfinite(approx).all():
        raise ValueError("nonfinite local Schur surrogate")
    return approx


def certify_action(s: np.ndarray, rhs: np.ndarray, action: np.ndarray) -> dict:
    if not isinstance(s, np.ndarray) or s.ndim != 2 or s.shape[0] != s.shape[1]:
        raise ValueError("Schur operator must be a square NumPy array")
    n = _checked_cells(int(s.shape[0]))
    s = _checked_array(s, "Schur operator", (n, n))
    rhs = _checked_array(rhs, "Schur right-hand side", (n,))
    action = _checked_array(action, "Schur pressure action", (n, n))
    gap = normalized_gap(rhs, action @ rhs, s)
    with np.errstate(over="ignore", invalid="ignore"):
        defect = s @ action - np.eye(n)
        err = float(np.linalg.norm(defect, ord="fro") / np.sqrt(n))
    if not np.isfinite(defect).all() or not math.isfinite(err):
        raise ValueError("nonfinite Frobenius action defect")
    return {"frobenius_defect_over_sqrt_n": err, "actual_schur_rhs": gap}


def _checked_top_rows(top_rows: object, n: int) -> list[dict]:
    if type(top_rows) not in (list, tuple) or not 1 <= len(top_rows) <= n:
        raise ValueError("V39 hotspot rows must be a bounded list of cells")
    seen: set[int] = set()
    rows: list[dict] = []
    for probe in top_rows:
        if type(probe) is not dict or "cell" not in probe or "center_m" in probe:
            raise ValueError("V39 hotspot row must be an object with a cell")
        if any(type(key) is not str for key in probe):
            raise ValueError("V39 hotspot row keys must be text")
        cell = probe["cell"]
        if type(cell) is not int or not 0 <= cell < n or cell in seen:
            raise ValueError("V39 hotspot cell is duplicated or out of range")
        seen.add(cell)
        rows.append(probe)
    return rows


def _mesh_arrays(data: bytes, label: str, n: int) -> dict[str, np.ndarray]:
    """Parse producer-form native CSR geometry from one bounded read."""
    try:
        import h5py
    except Exception:  # noqa: BLE001 - any h5py load failure is fail-closed
        raise ValueError(
            "V39 mesh geometry requires h5py, which is not available"
        ) from None
    caps = {
        "points": 64 * n,
        "cell_offsets": n + 1,
        "cell_faces": 64 * n,
        "face_offsets": 64 * n + 1,
        "face_vertices": 256 * n,
    }
    arrays: dict[str, np.ndarray] = {}
    try:
        with h5py.File(io.BytesIO(data), "r") as h5:
            for name in _MESH_DATASETS:
                link = h5.get(name, getlink=True)
                if link is None:
                    raise ValueError("V39 mesh lacks native CSR geometry datasets")
                if not isinstance(link, h5py.HardLink):
                    raise ValueError(  # noqa: TRY004 - uniform fail-closed contract
                        f"V39 mesh dataset {name} is not a hard link"
                    )
                dataset = h5[name]
                if not isinstance(dataset, h5py.Dataset):
                    raise ValueError(  # noqa: TRY004 - uniform fail-closed contract
                        f"V39 mesh {name} is not a dataset"
                    )
                expected_dtype = (
                    np.dtype("<f8") if name == "points" else np.dtype("<u8")
                )
                if dataset.dtype != expected_dtype:
                    raise ValueError(
                        f"V39 mesh {name} must use the producer dtype "
                        f"{expected_dtype.name}"
                    )
                shape = dataset.shape
                if name == "points":
                    valid_shape = (
                        len(shape) == 2
                        and shape[1] == 3
                        and 4 <= shape[0] <= caps[name]
                    )
                elif name == "cell_offsets":
                    valid_shape = shape == (n + 1,)
                else:
                    valid_shape = len(shape) == 1 and 1 <= shape[0] <= caps[name]
                if not valid_shape:
                    raise ValueError(
                        f"V39 mesh {name} shape is inconsistent or exceeds "
                        "the bounded diagnostic cap"
                    )
                arrays[name] = np.asarray(dataset[:])
    except ValueError:
        raise
    except Exception as exc:  # noqa: BLE001 - h5py errors are fail-closed
        raise ValueError(f"V39 mesh {label} is not readable HDF5: {exc}") from None
    return arrays


def _hotspots_from_bytes(
    data: bytes, label: str, top_rows: list[dict], n: int
) -> list[dict]:
    arrays = _mesh_arrays(data, label, n)
    points = arrays["points"]
    # Convert validated uint64 CSR to Python ints: NumPy uint64 values are
    # not valid slice indices, which crashed the producer form outright.
    co = [int(v) for v in arrays["cell_offsets"]]
    cf = [int(v) for v in arrays["cell_faces"]]
    fo = [int(v) for v in arrays["face_offsets"]]
    fv = [int(v) for v in arrays["face_vertices"]]
    n_faces = len(fo) - 1
    if (
        not np.isfinite(points).all()
        or co[0] != 0
        or co[-1] != len(cf)
        or fo[0] != 0
        or fo[-1] != len(fv)
        or any(co[i + 1] <= co[i] or co[i + 1] - co[i] > 256 for i in range(n))
        or any(fo[i + 1] - fo[i] < 3 or fo[i + 1] - fo[i] > 256 for i in range(n_faces))
        or any(face >= n_faces for face in cf)
        or any(vertex >= len(points) for vertex in fv)
    ):
        raise ValueError("V39 mesh CSR geometry is inconsistent with pressure cells")
    for cell in range(n):
        faces = cf[co[cell] : co[cell + 1]]
        if len(set(faces)) != len(faces):
            raise ValueError("V39 mesh cell references a face more than once")
    for face in range(n_faces):
        vertices = fv[fo[face] : fo[face + 1]]
        if len(set(vertices)) != len(vertices):
            raise ValueError("V39 mesh face references a vertex more than once")
    result = []
    for probe in top_rows:
        i = probe["cell"]
        vertices = sorted(
            {v for f in cf[co[i] : co[i + 1]] for v in fv[fo[f] : fo[f + 1]]}
        )
        if len(vertices) < 4:
            raise ValueError("V39 mesh cell contains fewer than four vertices")
        with np.errstate(over="ignore", invalid="ignore"):
            center = np.mean(points[vertices, :], axis=0)
        if not np.isfinite(center).all():
            raise ValueError("V39 mesh cell center is not representable as finite")
        result.append({**probe, "center_m": [float(v) for v in center]})
    return result


def hotspot_coordinates(mesh_file: Path, top_rows: list[dict], n: int) -> list[dict]:
    """Use the native HDF5 cell-to-face-to-vertex connectivity, if requested."""
    n = _checked_cells(n)
    rows = _checked_top_rows(top_rows, n)
    label = _checked_path(mesh_file)
    data, _ = _read_bounded(label, _MAX_MESH_BYTES)
    return _hotspots_from_bytes(data, label, rows, n)


def _pinv(matrix: np.ndarray, label: str) -> np.ndarray:
    try:
        with np.errstate(over="ignore", invalid="ignore", divide="ignore"):
            inverse = np.linalg.pinv(matrix, rcond=1e-12)
    except np.linalg.LinAlgError as exc:
        raise ValueError(f"nonfinite {label} pseudoinverse: {exc}") from None
    if not np.isfinite(inverse).all():
        raise ValueError(f"nonfinite {label} pseudoinverse")
    return inverse


def analyze(
    coupled_A: Path,
    coupled_b: Path,
    mp_file: Path,
    kp_file: Path,
    fp_file: Path,
    max_cells: int = 256,
    mesh_file: Path | None = None,
) -> dict:
    max_cells = _checked_max_cells(max_cells)
    mesh_label = _checked_path(mesh_file) if mesh_file is not None else None
    mesh_data: bytes | None = None
    mesh_identity: tuple[int, int] | None = None
    if mesh_label is not None:
        mesh_data, mesh_identity = _read_bounded(mesh_label, _MAX_MESH_BYTES)
    parent, operators, identities = analyze_with_operators(
        coupled_A, coupled_b, mp_file, kp_file, fp_file, max_cells=max_cells
    )
    if mesh_identity is not None and mesh_identity in identities.values():
        raise ValueError(
            "V39 mesh is the same physical file as a capture; "
            "a distinct native mesh is required"
        )
    n = parent["pressure_cells"]
    a = operators["coupled_A"]
    b = operators["coupled_b"]
    mp = operators["Mp"]
    kp = operators["Kp"]
    fp = operators["Fp"]
    s, r = exact_schur(a, b, n)
    # Norm mismatch is an operator diagnostic, not a statement of the PCD
    # boundary condition's physical correctness on the whole domain.
    with np.errstate(over="ignore", invalid="ignore"):
        sr = np.linalg.norm(s, axis=1)
        fr = np.linalg.norm(fp, axis=1)
        ratios = sr / np.maximum(fr, 1e-300)
    if not (
        np.isfinite(sr).all() and np.isfinite(fr).all() and np.isfinite(ratios).all()
    ):
        raise ValueError("Schur/Fp row norm ratio is not representable as finite")
    mass_diag = np.diag(mp)
    with np.errstate(over="ignore", invalid="ignore", divide="ignore"):
        mass_inverse = 1.0 / mass_diag
    if not np.isfinite(mass_inverse).all():
        raise ValueError("pressure mass inverse is not representable as finite")
    minv = np.diag(mass_inverse)
    kp_inv = _pinv(kp, "Kp")
    fp_inv = _pinv(fp, "Fp")
    with np.errstate(over="ignore", invalid="ignore"):
        inverse_actions = {
            "legacy_negative_fp_inverse": -fp_inv,
            "old_negative_Minv_Fp_Kinv": -minv @ fp @ kp_inv,
            "v39_negative_Kinv_Fp_Minv": -kp_inv @ fp @ minv,
            "v39_positive_Kinv_Fp_Minv_oracle_only": kp_inv @ fp @ minv,
        }
    for kind in ("scalar_velocity_diagonal", "cell_local_3x3"):
        approx_s = surrogate_schur(a, n, kind)
        inverse_actions[kind + "_exact_dense_inverse_oracle_only"] = _pinv(
            approx_s, kind + " surrogate"
        )
    for name, action in inverse_actions.items():
        if not np.isfinite(action).all():
            raise ValueError(f"nonfinite {name} inverse action")
    report_actions = {
        key: certify_action(s, r, val) for key, val in inverse_actions.items()
    }
    idx = np.argsort(ratios)[-5:][::-1]
    sample = [
        {
            "cell": int(i),
            "schur_row_l2": float(sr[i]),
            "Fp_row_l2": float(fr[i]),
            "ratio_schur_over_fp": float(ratios[i]),
        }
        for i in idx
    ]
    best = min(
        report_actions,
        key=lambda key: report_actions[key]["frobenius_defect_over_sqrt_n"],
    )
    model_only = [
        "legacy_negative_fp_inverse",
        "old_negative_Minv_Fp_Kinv",
        "v39_negative_Kinv_Fp_Minv",
    ]
    best_negative = min(
        model_only, key=lambda key: report_actions[key]["frobenius_defect_over_sqrt_n"]
    )
    if mesh_data is not None and mesh_label is not None:
        sample = _hotspots_from_bytes(
            mesh_data, mesh_label, _checked_top_rows(sample, n), n
        )
    report = {
        "schema": SCHEMA,
        "input_sha256": {k: v["sha256"] for k, v in parent["inputs"].items()},
        "cells": n,
        "spectral": parent["spectral"],
        "pressure_schur_frozen_only": True,
        "full_nonlinear_U_p_k_omega_jacobian": False,
        "pressure_nullity_mismatch": parent["spectral"]["Fp"]["numerical_nullity"]
        != parent["spectral"]["true_saddle_S"]["numerical_nullity"],
        "actions": report_actions,
        "largest_S_vs_Fp_row_norm_ratios": sample,
        "mesh_geometry_used": mesh_file is not None,
        "best_observed_frobenius_model_not_recommended": best,
        "best_tested_negative_pcd_model_not_recommended": best_negative,
        "selected_for_production": False,
        "physical_converged": False,
        "constraints": {
            "both_PCD_operator_orders_noncommute": True,
            "true_S_computed_dense_in_a_bounded_diagnostic": True,
            "no_silent_solver_or_sign_choice": True,
            "no_relaxed_linear_or_physical_tolerances": True,
        },
    }
    json.dumps(report, allow_nan=False)
    return report


def main(argv=None) -> int:
    if argv is not None and (
        type(argv) not in (list, tuple) or any(type(item) is not str for item in argv)
    ):
        print(
            "PCD_V39_ORIENTATION_ERROR: argv must be a list of strings", file=sys.stderr
        )
        return 2
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--coupled-A", type=Path, required=True)
    parser.add_argument("--coupled-b", type=Path, required=True)
    parser.add_argument("--mp", type=Path, required=True)
    parser.add_argument("--kp", type=Path, required=True)
    parser.add_argument("--fp", type=Path, required=True)
    parser.add_argument("--max-cells", type=_cli_int, default=256)
    parser.add_argument(
        "--mesh",
        type=Path,
        help="optional exact native HDF5 mesh for Schur-row cell centers",
    )
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument(
        "--maximum-v39-action-defect",
        type=_cli_float,
        help="optional strict ALGORITHMIC gate; never a physical gate",
    )
    try:
        args = parser.parse_args(argv)
    except SystemExit as exc:
        return exc.code if type(exc.code) is int else 2
    try:
        output = _checked_path(args.output)
        inputs = (
            _checked_path(args.coupled_A),
            _checked_path(args.coupled_b),
            _checked_path(args.mp),
            _checked_path(args.kp),
            _checked_path(args.fp),
        )
        protected = list(inputs)
        if args.mesh is not None:
            protected.append(_checked_path(args.mesh))
        protected.append(__file__)
        if os.path.realpath(output) in {os.path.realpath(item) for item in protected}:
            raise ValueError("output would overwrite an input, the mesh or the script")
        if os.path.lexists(output):
            raise ValueError(
                f"output {output} already exists; refusing to overwrite it"
            )
        limit = args.maximum_v39_action_defect
        if limit is not None and (not math.isfinite(limit) or limit <= 0):
            raise ValueError("maximum-v39-action-defect must be positive and finite")
        report = analyze(
            args.coupled_A,
            args.coupled_b,
            args.mp,
            args.kp,
            args.fp,
            max_cells=args.max_cells,
            mesh_file=args.mesh,
        )
        v39err = report["actions"]["v39_negative_Kinv_Fp_Minv"][
            "frobenius_defect_over_sqrt_n"
        ]
        failed = limit is not None and v39err > limit
        report["algebraic_gate"] = {
            "requested": limit is not None,
            "maximum": limit,
            "pass": not failed,
            "physical_gate": False,
        }
        _write_output_exclusive(
            output,
            json.dumps(report, indent=2, allow_nan=False) + "\n",
            tuple(protected),
        )
        print(
            "PCD_V39_ORIENTATION cells={} old={:.6g} reverse={:.6g} "
            "gate={} physical_qualified=0".format(
                report["cells"],
                report["actions"]["old_negative_Minv_Fp_Kinv"][
                    "frobenius_defect_over_sqrt_n"
                ],
                v39err,
                "FAIL" if failed else "PASS",
            )
        )
        return 2 if failed else 0
    except BrokenPipeError:
        return 2
    except (
        ValueError,
        TypeError,
        OSError,
        RuntimeError,
        FloatingPointError,
        OverflowError,
        MemoryError,
        np.linalg.LinAlgError,
    ) as error:
        print("PCD_V39_ORIENTATION_ERROR: " + str(error), file=sys.stderr)
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
