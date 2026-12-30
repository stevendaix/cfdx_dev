"""V38: audit the PCD pressure Schur models on ONE real captured saddle A.

The exact finite-volume coupled matrix A and its RHS must come from the same
production state as Mp/Kp/Fp. The CFP01 pressure operator files contain ZERO
placeholder RHS/initial vectors. An independent capture of an actual Fp RHS
is NOT a pressure operator file. No physical convergence is certified here.

This bounded-size forensic audit compares *ideal algebraic inverse actions*,
not finite-budget GMRES/FGMRES actions. Any discrepancy is model error even
if the inner solvers could be made exact. Computational cost is O(n^3).

Inputs are parsed strictly and fail-closed: only the producer forms are
accepted (MatrixMarket ``coordinate``/``array real general``/``symmetric``
and CFP01 with
zero placeholder vectors), each file is read once as a bounded regular file
and the reported SHA-256 covers exactly the bytes that were analyzed. The
JSON report is created with O_EXCL and never overwrites an existing file,
an input, a symlink target or this script.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
import re
import stat
import struct
import sys
import warnings
from pathlib import Path

import numpy as np
from scipy.linalg import LinAlgWarning, lu_factor, lu_solve

SCHEMA = "cfdx-pcd-exact-schur-audit/v38"

_MAX_CELLS = 1024
_MAX_DIMENSION = 4 * _MAX_CELLS
_MAX_PATH_CHARS = 4096
_MAX_MATRIX_BYTES = 64 * 1024 * 1024
_MAX_CAPTURE_BYTES = 4 * 1024 * 1024
_INT_TOKEN = re.compile(r"(?:0|[1-9][0-9]*)\Z")
# Producer forms: C++ setprecision(17) default formatting and SciPy mmwrite,
# e.g. ``1``, ``-0``, ``0.5``, ``1.0000000000000000e+00``. A leading ``+``,
# underscores, leading zeros and nan/inf spellings are not producer output.
_FLOAT_TOKEN = re.compile(r"-?(?:0|[1-9][0-9]*)(?:\.[0-9]+)?(?:[eE][+-]?[0-9]+)?\Z")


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


def _read_bounded(path: str, cap: int) -> tuple[bytes, tuple[int, int]]:
    """Read one bounded regular file once; return its bytes and identity."""
    flags = os.O_RDONLY | getattr(os, "O_NONBLOCK", 0)
    try:
        fd = os.open(path, flags)
    except OSError as exc:
        raise ValueError(f"cannot open {path}: {exc.strerror or exc}") from None
    try:
        info = os.fstat(fd)
        if not stat.S_ISREG(info.st_mode):
            raise ValueError(f"{path} is not a regular file")
        if info.st_size > cap:
            raise ValueError(f"{path} exceeds the {cap}-byte cap")
        chunks: list[bytes] = []
        remaining = cap + 1
        while remaining > 0:
            chunk = os.read(fd, min(1024 * 1024, remaining))
            if not chunk:
                break
            chunks.append(chunk)
            remaining -= len(chunk)
        data = b"".join(chunks)
        if len(data) > cap:
            raise ValueError(f"{path} exceeds the {cap}-byte cap")
        return data, (info.st_dev, info.st_ino)
    finally:
        os.close(fd)


def digest(path: Path) -> str:
    data, _ = _read_bounded(_checked_path(path), _MAX_MATRIX_BYTES)
    return hashlib.sha256(data).hexdigest()


def _parse_int(token: str, label: str) -> int:
    if not _INT_TOKEN.match(token):
        raise ValueError(f"invalid {label} token: {token!r}")
    return int(token)


def _parse_float(token: str) -> float:
    if not _FLOAT_TOKEN.match(token):
        raise ValueError(f"invalid numeric token: {token!r}")
    value = float(token)
    if not math.isfinite(value):
        raise ValueError(f"numeric token overflows to non-finite: {token!r}")
    if value == 0.0 and any(char in "123456789" for char in token):
        raise ValueError(f"numeric token underflows to zero: {token!r}")
    return value


def _parse_matrix_market(
    data: bytes,
    label: str,
    *,
    max_dimension: int = _MAX_DIMENSION,
    expected_shape: tuple[int, int] | None = None,
) -> np.ndarray:
    try:
        text = data.decode("ascii")
    except UnicodeDecodeError:
        raise ValueError(f"{label} must be ASCII MatrixMarket") from None
    if "\r" in text or not text.endswith("\n"):
        raise ValueError(f"{label} must use LF line endings and end with a newline")
    lines = text[:-1].split("\n")
    if any(not line or line != line.strip() for line in lines):
        raise ValueError(f"{label} contains a blank or padded line")
    banner = lines[0].split(" ")
    if (
        len(banner) != 5
        or banner[:2] != ["%%MatrixMarket", "matrix"]
        or banner[2] not in ("coordinate", "array")
        or banner[3] != "real"
        or banner[4] not in ("general", "symmetric")
    ):
        raise ValueError(
            f"{label} must be MatrixMarket coordinate/array real general/symmetric"
        )
    symmetric = banner[4] == "symmetric"
    index = 1
    while index < len(lines) and lines[index].startswith("%"):
        index += 1
    if index >= len(lines):
        raise ValueError(f"{label} is missing its size line")
    size = lines[index].split(" ")
    index += 1
    if banner[2] == "coordinate":
        if len(size) != 3:
            raise ValueError(f"{label} size line must hold rows cols nnz")
        rows, cols, nnz = (_parse_int(token, "size") for token in size)
    else:
        if len(size) != 2:
            raise ValueError(f"{label} size line must hold rows cols")
        rows, cols = (_parse_int(token, "size") for token in size)
        nnz = rows * (rows + 1) // 2 if symmetric else rows * cols
    if not (1 <= rows <= max_dimension and 1 <= cols <= max_dimension):
        raise ValueError(
            f"{label} dimensions {rows}x{cols} exceed the bounded "
            f"diagnostic limit {max_dimension}"
        )
    if expected_shape is not None and (rows, cols) != expected_shape:
        raise ValueError(
            "V38 expects exact 3-component U + 1 pressure block A and b; "
            f"{label} shape {(rows, cols)} does not match {expected_shape}"
        )
    if symmetric and rows != cols:
        raise ValueError(f"{label} symmetric storage requires a square shape")
    if nnz > rows * cols:
        raise ValueError(f"{label} declares more entries than its shape allows")
    body = lines[index:]
    if len(body) != nnz:
        raise ValueError(
            f"{label} holds {len(body)} entries, its header declares {nnz}"
        )
    matrix = np.zeros((rows, cols), dtype=np.float64)
    if banner[2] == "array":
        values = []
        for line in body:
            tokens = line.split(" ")
            if len(tokens) != 1:
                raise ValueError(f"{label} array entries must be one per line")
            values.append(_parse_float(tokens[0]))
        if symmetric:
            # Lower triangle, column-major (SciPy mmwrite fixture form).
            matrix = np.zeros((rows, cols), dtype=np.float64)
            cursor = iter(values)
            for col in range(cols):
                for row in range(col, rows):
                    matrix[row, col] = next(cursor)
            return matrix + np.tril(matrix, -1).T
        # MatrixMarket array storage is column-major.
        return np.asarray(values, dtype=np.float64).reshape((rows, cols), order="F")
    previous = (-1, -1)
    for line in body:
        tokens = line.split(" ")
        if len(tokens) != 3:
            raise ValueError(f"{label} coordinate entries must be 'row col value'")
        row = _parse_int(tokens[0], "row index")
        col = _parse_int(tokens[1], "column index")
        if not (1 <= row <= rows and 1 <= col <= cols):
            raise ValueError(f"{label} entry index out of range: {line!r}")
        if (row, col) <= previous:
            raise ValueError(
                f"{label} entries must be strictly increasing row-major "
                "(duplicates are not producer output)"
            )
        if symmetric and row < col:
            raise ValueError(
                f"{label} symmetric entries must lie in the lower triangle"
            )
        previous = (row, col)
        value = _parse_float(tokens[2])
        matrix[row - 1, col - 1] = value
        if symmetric and row != col:
            matrix[col - 1, row - 1] = value
    return matrix


def matrix_market(path: Path) -> np.ndarray:
    text = _checked_path(path)
    data, _ = _read_bounded(text, _MAX_MATRIX_BYTES)
    return _parse_matrix_market(data, text)


def _checked_max_cells(max_cells: object) -> int:
    if type(max_cells) is not int or not 1 <= max_cells <= _MAX_CELLS:
        raise ValueError(
            f"V38 audit max_cells must be an integer within 1..{_MAX_CELLS}"
        )
    return max_cells


def _parse_pressure_operator(data: bytes, label: str, nmax: int) -> np.ndarray:
    """Parse one CFP01 capture; placeholder vectors must be exactly zero."""
    if len(data) < 24 or data[:8] != b"CFDXFP01":
        raise ValueError(f"{label}: invalid CFP01 magic or truncated header")
    n, nnz = struct.unpack_from("<QQ", data, 8)
    if not 1 <= n <= nmax or not n <= nnz <= 32 * n:
        raise ValueError(
            f"{label}: invalid/unsupported CSR dimensions; dense audit limit exceeded"
        )
    expected = 24 + 4 * (n + 1 + nnz) + 8 * (nnz + 2 * n)
    if len(data) != expected:
        raise ValueError(f"{label}: CFP01 payload size mismatch or trailing bytes")
    pos = 24

    def take(dtype: str, count: int) -> np.ndarray:
        nonlocal pos
        array = np.frombuffer(data, dtype=dtype, count=count, offset=pos).copy()
        pos += np.dtype(dtype).itemsize * count
        return array

    offsets = take("<u4", n + 1)
    columns = take("<u4", nnz)
    values = take("<f8", nnz)
    rhs = take("<f8", n)
    initial = take("<f8", n)
    if (
        offsets[0] != 0
        or offsets[-1] != nnz
        or np.any(offsets[1:] < offsets[:-1])
        or np.any(columns >= n)
    ):
        raise ValueError(f"{label}: invalid CSR offsets or columns")
    if not np.isfinite(values).all():
        raise ValueError(f"{label}: nonfinite operator values")
    for row in range(n):
        segment = columns[offsets[row] : offsets[row + 1]]
        if len(segment) and np.any(segment[1:] <= segment[:-1]):
            raise ValueError(f"{label}: CSR columns must be strictly sorted and unique")
    if np.any(rhs != 0.0) or np.any(initial != 0.0):
        raise ValueError(
            "V38 pressure-operator capture requires ZERO placeholder vectors"
        )
    dense = np.zeros((n, n), dtype=np.float64)
    for row in range(n):
        start, stop = int(offsets[row]), int(offsets[row + 1])
        dense[row, columns[start:stop]] = values[start:stop]
    return dense


def pressure_operator(path: Path, nmax: int) -> np.ndarray:
    nmax = _checked_max_cells(nmax)
    text = _checked_path(path)
    data, _ = _read_bounded(text, _MAX_CAPTURE_BYTES)
    return _parse_pressure_operator(data, text, nmax)


def _checked_matrix(value: object, label: str) -> np.ndarray:
    if not isinstance(value, np.ndarray) or value.dtype.kind not in "fiu":
        raise ValueError(f"{label} must be a real numeric NumPy array")
    matrix = np.asarray(value, dtype=np.float64)
    if not np.isfinite(matrix).all():
        raise ValueError(f"{label} must be finite")
    return matrix


def spectral_info(a: np.ndarray, rtol: float = 1e-12) -> dict:
    matrix = _checked_matrix(a, "spectral operator")
    if (
        matrix.ndim != 2
        or matrix.shape[0] != matrix.shape[1]
        or not 1 <= matrix.shape[0] <= _MAX_DIMENSION
    ):
        raise ValueError("spectral operator must be square and bounded")
    if type(rtol) not in (int, float) or not 0.0 < float(rtol) < 1.0:
        raise ValueError("spectral rtol must be a number in (0, 1)")
    scale = float(np.max(np.abs(matrix)))
    if scale == 0.0:
        raise ValueError("invalid/zero pressure spectral operator")
    values = np.linalg.svd(matrix / scale, compute_uv=False)
    if not np.all(np.isfinite(values)) or values[0] <= 0.0:
        raise ValueError("invalid/zero pressure spectral operator")
    rank = int(np.count_nonzero(values > float(rtol) * values[0]))
    last_nonzero = float(values[rank - 1] * scale)
    sigma_max = float(values[0] * scale)
    condition = float(values[0] / values[rank - 1])
    info = {
        "rows": int(matrix.shape[0]),
        "numerical_rank": rank,
        "numerical_nullity": int(matrix.shape[0] - rank),
        "sigma_max": sigma_max,
        "sigma_smallest_retained": last_nonzero,
        "sigma_min": float(values[-1] * scale),
        "condition_retained": condition,
    }
    if not all(
        math.isfinite(info[key])
        for key in (
            "sigma_max",
            "sigma_smallest_retained",
            "sigma_min",
            "condition_retained",
        )
    ):
        raise ValueError("spectral certificate is not representable as finite")
    return info


def normalized_gap(r: np.ndarray, action: np.ndarray, schur: np.ndarray) -> dict:
    rhs = _checked_matrix(r, "Schur right-hand side")
    act = _checked_matrix(action, "Schur action")
    operator = _checked_matrix(schur, "Schur operator")
    if (
        rhs.ndim != 1
        or act.shape != rhs.shape
        or operator.shape != (rhs.size, rhs.size)
        or rhs.size == 0
    ):
        raise ValueError("Schur gap shapes are inconsistent")
    if not np.any(rhs != 0.0):
        raise ValueError("zero tested Schur right-hand side")
    # Scale-invariant evaluation in long double: a tiny/huge but nonzero
    # finite RHS must neither be mistaken for zero nor overflow the norms.
    ld = np.longdouble
    rhs_scale = ld(np.max(np.abs(rhs)))
    rhs_unit = rhs.astype(ld) / rhs_scale
    norm_rhs = np.sqrt(np.sum(rhs_unit * rhs_unit))
    action_scale = ld(np.max(np.abs(act))) if np.any(act != 0.0) else ld(0)
    operator_scale = ld(np.max(np.abs(operator))) if np.any(operator != 0.0) else ld(0)
    if action_scale == 0 or operator_scale == 0:
        image = np.zeros(rhs.size, dtype=ld)
        factor = ld(0)
    else:
        image = (operator.astype(ld) / operator_scale) @ (act.astype(ld) / action_scale)
        factor = operator_scale * action_scale / rhs_scale
    scaled_image = factor * image
    denom = np.sum(scaled_image * scaled_image)
    alpha_scaled = np.sum(rhs_unit * scaled_image) / denom if denom > 0 else ld(0)
    # alpha multiplies the unscaled image; recover it from the scaled one.
    alpha = alpha_scaled / factor if factor > 0 else ld(0)
    output = {
        "schur_true_residual_relative": float(
            np.sqrt(np.sum((scaled_image - rhs_unit) ** 2)) / norm_rhs
        ),
        "best_scalar_alpha": float(alpha),
        "schur_true_residual_after_best_scalar": float(
            np.sqrt(np.sum((alpha_scaled * scaled_image - rhs_unit) ** 2)) / norm_rhs
        ),
        "action_amplification_l2": float(
            (action_scale / rhs_scale)
            * np.sqrt(np.sum((act.astype(ld) / action_scale) ** 2))
            / norm_rhs
            if action_scale > 0
            else ld(0)
        ),
    }
    if not all(math.isfinite(value) for value in output.values()):
        raise ValueError("nonfinite PCD pressure action certificate")
    return output


def analyze_with_operators(
    coupled_path: Path,
    coupled_rhs_path: Path,
    mp_path: Path,
    kp_path: Path,
    fp_path: Path,
    max_cells: int = 256,
) -> tuple[dict, dict[str, np.ndarray], dict[str, tuple[int, int]]]:
    """Analyze once and return the parsed operators and file identities.

    Downstream diagnostics (V39) must reuse these exact matrices instead of
    re-reading the captures, so their evidence always matches the reported
    SHA-256 digests even if a capture file changes after this read.
    """
    max_cells = _checked_max_cells(max_cells)
    paths = {
        "coupled_A": _checked_path(coupled_path),
        "coupled_b": _checked_path(coupled_rhs_path),
        "Mp": _checked_path(mp_path),
        "Kp": _checked_path(kp_path),
        "Fp": _checked_path(fp_path),
    }
    # Each input is read exactly once; the digests below cover the analyzed
    # bytes, and the five captures must be five distinct physical files.
    raw: dict[str, bytes] = {}
    identities: dict[tuple[int, int], str] = {}
    for key, path in paths.items():
        cap = _MAX_MATRIX_BYTES if key.startswith("coupled") else _MAX_CAPTURE_BYTES
        data, identity = _read_bounded(path, cap)
        if identity in identities:
            raise ValueError(
                f"V38 inputs {identities[identity]} and {key} are the same "
                "physical file; five distinct captures are required"
            )
        identities[identity] = key
        raw[key] = data
    mp = _parse_pressure_operator(raw["Mp"], paths["Mp"], max_cells)
    kp = _parse_pressure_operator(raw["Kp"], paths["Kp"], max_cells)
    fp = _parse_pressure_operator(raw["Fp"], paths["Fp"], max_cells)
    n = mp.shape[0]
    if any(a.shape != (n, n) for a in (kp, fp)):
        raise ValueError("PCD Mp/Kp/Fp pressure dimensions mismatch")
    if not np.allclose(mp, np.diag(np.diag(mp)), atol=0.0, rtol=0.0):
        raise ValueError("V38 mass action requires exact diagonal pressure mass")
    mass_diag = np.diag(mp)
    if not np.all(np.isfinite(mass_diag)) or np.any(mass_diag <= 0):
        raise ValueError("PCD mass must be positive and finite")
    A = _parse_matrix_market(
        raw["coupled_A"],
        paths["coupled_A"],
        max_dimension=4 * max_cells,
        expected_shape=(4 * n, 4 * n),
    )
    b = _parse_matrix_market(
        raw["coupled_b"],
        paths["coupled_b"],
        max_dimension=4 * max_cells,
        expected_shape=(4 * n, 1),
    )
    a_uu = A[: 3 * n, : 3 * n]
    G = A[: 3 * n, 3 * n :]
    D = A[3 * n :, : 3 * n]
    C = A[3 * n :, 3 * n :]
    # This is the TRUE frozen saddle Schur complement at the captured state.
    # It is not a reassembled nonlinear Jacobian or the FV physical residual.
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("error", LinAlgWarning)
            with np.errstate(over="ignore", invalid="ignore", divide="ignore"):
                lu, piv = lu_factor(a_uu, check_finite=True)
                schur = C - D @ lu_solve((lu, piv), G)
                schur_rhs = b[3 * n :, 0] - D @ lu_solve((lu, piv), b[: 3 * n, 0])
                fp_inverse = np.linalg.pinv(fp, rcond=1e-12)
                kp_inverse = np.linalg.pinv(kp, rcond=1e-12)
                schur_inverse = np.linalg.pinv(schur, rcond=1e-12)
    except (LinAlgWarning, np.linalg.LinAlgError) as exc:
        raise ValueError(f"singular/nonfinite coupled velocity block: {exc}") from None
    if not np.isfinite(schur).all() or not np.isfinite(schur_rhs).all():
        raise ValueError("nonfinite coupled Schur complement")
    if not (
        np.isfinite(fp_inverse).all()
        and np.isfinite(kp_inverse).all()
        and np.isfinite(schur_inverse).all()
    ):
        raise ValueError("nonfinite ideal PCD inverse action")
    # ACTUAL CFDX PcdSchurApproximation::apply formulae.
    legacy = -fp_inverse
    with np.errstate(over="ignore", invalid="ignore", divide="ignore"):
        commutator = -(fp @ kp_inverse) / mass_diag[:, None]
    if not np.isfinite(commutator).all():
        raise ValueError("nonfinite PCD commutator action")
    # Small-system ORACLE ONLY: exact diagonal of the true saddle S. The
    # production SIMPLE/BlockLocal methods do not have this exact diagonal.
    diag_s = np.diag(schur)
    valid_diag = bool(np.min(np.abs(diag_s)) > 1e-14 * max(1.0, np.max(np.abs(diag_s))))
    oracle_diag = np.diag(1.0 / diag_s) if valid_diag else None
    if oracle_diag is not None and not np.isfinite(oracle_diag).all():
        oracle_diag = None
        valid_diag = False
    tests = {"actual_coupled_schur_rhs": schur_rhs}
    for idx in sorted({0, n // 4, n // 2, n - 1}):
        vec = np.zeros(n)
        vec[idx] = 1.0
        tests[f"unit_cell_{idx}"] = vec
    # Fixed, deterministic probing vector, independent of the RHS.
    tests["seeded_random_20261111"] = np.random.default_rng(20261111).standard_normal(n)
    results = {}
    for name, r in tests.items():
        results[name] = {
            "legacy_negative_fp_inverse": normalized_gap(r, legacy @ r, schur),
            "pcd_lumped_commutator": normalized_gap(r, commutator @ r, schur),
            "exact_schur_pseudoinverse_reference": normalized_gap(
                r, schur_inverse @ r, schur
            ),
        }
        if oracle_diag is not None:
            results[name]["oracle_only_exact_schur_diagonal"] = normalized_gap(
                r, oracle_diag @ r, schur
            )
    eye = np.eye(n)

    def frobenius_defect(action: np.ndarray) -> float:
        with np.errstate(over="ignore", invalid="ignore", divide="ignore"):
            value = float(np.linalg.norm(schur @ action - eye, ord="fro") / np.sqrt(n))
        if not math.isfinite(value):
            raise ValueError("nonfinite Frobenius Schur action defect")
        return value

    overall = {
        "legacy_frobenius_action_error_over_sqrt_n": frobenius_defect(legacy),
        "commutator_frobenius_action_error_over_sqrt_n": frobenius_defect(commutator),
        "exact_pseudoinverse_frobenius_action_error_over_sqrt_n": frobenius_defect(
            schur_inverse
        ),
        "oracle_only_exact_schur_diagonal_available": valid_diag,
    }
    if oracle_diag is not None:
        overall[
            "oracle_only_exact_schur_diagonal_frobenius_action_error_over_sqrt_n"
        ] = frobenius_defect(oracle_diag)
    report = {
        "schema": SCHEMA,
        "inputs": {
            key: {"path": paths[key], "sha256": hashlib.sha256(raw[key]).hexdigest()}
            for key in ("coupled_A", "coupled_b", "Mp", "Kp", "Fp")
        },
        "pressure_cells": n,
        "saddle_matrix_n": int(A.shape[0]),
        "theory": {
            "exact_schur": "C - D Auu^{-1} G",
            "actual_rhs": "bp - D Auu^{-1} bu",
            "historical_cfdx_pcd_action": "-Fp_pseudoinverse * rhs",
            "optional_cfdx_pcd_commutator": "-diag(Mp)^{-1} Fp Kp_pseudoinverse * rhs",
            "best_scalar": "argmin_alpha ||r - alpha S (approximate action r)||_2",
            "oracle_only_exact_schur_diagonal": "diag(C-D Auu^{-1} G)^{-1}; NOT production SIMPLE",
            "warning": "pseudoinverse simulates ideal inversion, not nested Krylov; NOT physical validation",
        },
        "spectral": {
            "Fp": spectral_info(fp),
            "Kp": spectral_info(kp),
            "true_saddle_S": spectral_info(schur),
        },
        "schur_action_error": overall,
        "probes": results,
        "verified_physical_convergence": False,
        "operator_is_full_nonlinear_jacobian": False,
    }
    json.dumps(report, allow_nan=False)
    operators = {"coupled_A": A, "coupled_b": b, "Mp": mp, "Kp": kp, "Fp": fp}
    file_identities = {key: identity for identity, key in identities.items()}
    return report, operators, file_identities


def analyze(
    coupled_path: Path,
    coupled_rhs_path: Path,
    mp_path: Path,
    kp_path: Path,
    fp_path: Path,
    max_cells: int = 256,
) -> dict:
    report, _, _ = analyze_with_operators(
        coupled_path, coupled_rhs_path, mp_path, kp_path, fp_path, max_cells
    )
    return report


def _gate_error_value(report: object, key: str) -> float:
    if type(report) is not dict:
        raise ValueError("qualification report must be an object")
    errors = report.get("schur_action_error")
    if type(errors) is not dict or key not in errors:
        raise ValueError(f"qualification report is missing {key}")
    value = errors[key]
    if type(value) not in (int, float):
        raise ValueError(f"{key} must be a finite non-negative number")
    result = float(value)
    if not math.isfinite(result) or result < 0.0:
        raise ValueError(f"{key} must be a finite non-negative number")
    return result


def _gate_nullity(report: dict, key: str) -> int:
    spectral = report.get("spectral")
    if type(spectral) is not dict or type(spectral.get(key)) is not dict:
        raise ValueError(f"qualification report is missing spectral.{key}")
    value = spectral[key].get("numerical_nullity")
    if type(value) is not int or not 0 <= value <= _MAX_CELLS:
        raise ValueError(
            f"spectral.{key}.numerical_nullity must be an integer "
            f"within 0..{_MAX_CELLS}"
        )
    return value


def qualification_gates(
    report: dict,
    *,
    max_action_error: float | None = None,
    require_fp_nullity_match: bool = False,
) -> list[str]:
    """Optional fail-closed Schur-model gates. They are NEVER physics gates."""
    if type(require_fp_nullity_match) is not bool:
        raise ValueError("require_fp_nullity_match must be a boolean")
    failures = []
    if max_action_error is not None:
        if type(max_action_error) not in (int, float):
            raise ValueError("max_action_error must be positive and finite")
        limit = float(max_action_error)
        if not math.isfinite(limit) or limit <= 0:
            raise ValueError("max_action_error must be positive and finite")
        for model in ("legacy", "commutator"):
            value = _gate_error_value(
                report, model + "_frobenius_action_error_over_sqrt_n"
            )
            if value > limit:
                failures.append(f"{model} action error {value:.7g} > {limit:.7g}")
    if require_fp_nullity_match:
        if type(report) is not dict:
            raise ValueError("qualification report must be an object")
        fp = _gate_nullity(report, "Fp")
        exact = _gate_nullity(report, "true_saddle_S")
        if fp != exact:
            failures.append(f"Fp nullity {fp} differs from exact Schur nullity {exact}")
    return failures


def _cli_int(token: str) -> int:
    if not re.fullmatch(r"-?(?:0|[1-9][0-9]*)", token):
        raise argparse.ArgumentTypeError(f"invalid integer: {token!r}")
    return int(token)


def _cli_float(token: str) -> float:
    try:
        return _parse_float(token)
    except ValueError as exc:
        raise argparse.ArgumentTypeError(str(exc)) from None


def _write_output_exclusive(path: str, text: str, protected: tuple[str, ...]) -> None:
    resolved = os.path.realpath(path)
    for other in protected:
        if resolved == os.path.realpath(other):
            raise ValueError("output would overwrite an input or the script")
    parent = os.path.dirname(os.path.abspath(path))
    os.makedirs(parent, exist_ok=True)
    flags = os.O_WRONLY | os.O_CREAT | os.O_EXCL | getattr(os, "O_NOFOLLOW", 0)
    try:
        fd = os.open(path, flags, 0o644)
    except FileExistsError:
        raise ValueError(
            f"output {path} already exists; refusing to overwrite it"
        ) from None
    try:
        with os.fdopen(fd, "w", encoding="utf-8") as stream:
            stream.write(text)
            stream.flush()
            os.fsync(stream.fileno())
    except BaseException:
        try:
            os.unlink(path)
        except OSError:
            pass
        raise


def main(argv=None) -> int:
    if argv is not None and (
        type(argv) not in (list, tuple) or any(type(item) is not str for item in argv)
    ):
        print("PCD_SCHUR_V38_ERROR: argv must be a list of strings", file=sys.stderr)
        return 2
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--coupled-A", type=Path, required=True)
    parser.add_argument("--coupled-b", type=Path, required=True)
    parser.add_argument("--mp", type=Path, required=True)
    parser.add_argument("--kp", type=Path, required=True)
    parser.add_argument("--fp", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--max-cells", type=_cli_int, default=256)
    parser.add_argument(
        "--max-action-error",
        type=_cli_float,
        help="optional strict algebraic model gate, NOT a convergence tolerance",
    )
    parser.add_argument(
        "--require-fp-nullity-match",
        action="store_true",
        help="reject PCD Fp rank deficiency absent in the true pressure Schur",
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
        if os.path.realpath(output) in {
            os.path.realpath(item) for item in (*inputs, __file__)
        }:
            raise ValueError("output would overwrite an input or the script")
        if os.path.lexists(output):
            raise ValueError(
                f"output {output} already exists; refusing to overwrite it"
            )
        report = analyze(
            args.coupled_A,
            args.coupled_b,
            args.mp,
            args.kp,
            args.fp,
            max_cells=args.max_cells,
        )
        failures = qualification_gates(
            report,
            max_action_error=args.max_action_error,
            require_fp_nullity_match=args.require_fp_nullity_match,
        )
        report["algebraic_qualification_gate"] = {
            "requested": args.max_action_error is not None
            or args.require_fp_nullity_match,
            "pass": len(failures) == 0,
            "failure_reasons": failures,
            "is_physical_qualification": False,
        }
        _write_output_exclusive(
            output,
            json.dumps(report, indent=2, allow_nan=False) + "\n",
            (*inputs, __file__),
        )
        print(
            "PCD_SCHUR_V38 pressure_cells={} legacy_error={:.6e} "
            "commutator_error={:.6e} algebraic_gate={} physical_qualified=0".format(
                report["pressure_cells"],
                report["schur_action_error"][
                    "legacy_frobenius_action_error_over_sqrt_n"
                ],
                report["schur_action_error"][
                    "commutator_frobenius_action_error_over_sqrt_n"
                ],
                "FAIL" if failures else "PASS",
            )
        )
        for failure in failures:
            print("PCD_SCHUR_V38_GATE_FAIL: " + failure, file=sys.stderr)
        return 2 if failures else 0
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
    ) as exc:
        print(f"PCD_SCHUR_V38_ERROR: {exc}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
