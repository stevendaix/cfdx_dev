"""Independent SciPy certification of CFDX's ORIGINAL pressure-correction matrix.

Input: CFDX_PRESSURE_DUMP_PREFIX=/path/prefix from the production solver.
The report never substitutes a direct residual for a failed CFDX solve.
"""

from __future__ import annotations

import argparse
import io
import json
import math
import os
import stat
import sys
from pathlib import Path

import numpy as np
from scipy.io import mmread
from scipy.sparse.linalg import LinearOperator, onenormest, splu

_MAX_FILE_BYTES = 2 * 1024**3
_MAX_ROWS = 100_000_000
_MAX_NNZ = 500_000_000
_MAX_PATH_CHARS = 4096


def _checked_target(target: object) -> float:
    if type(target) not in (int, float):
        raise ValueError("target must be a finite positive number")
    value = float(target)
    if not math.isfinite(value) or value <= 0:
        raise ValueError("target must be finite and positive")
    return value


def _checked_prefix(prefix: object) -> str:
    if isinstance(prefix, (str, os.PathLike)):
        text = os.fspath(prefix)
        if type(text) is not str:
            raise ValueError("prefix must be a text path")
    else:
        raise TypeError("prefix must be a path")
    if not text or len(text) > _MAX_PATH_CHARS or "\x00" in text:
        raise ValueError("prefix must be a bounded non-empty path")
    if any(ord(ch) < 0x20 or ord(ch) == 0x7F for ch in text):
        raise ValueError("prefix must not contain control characters")
    return text


def _read_bounded(path: str) -> bytes:
    try:
        fd = os.open(path, os.O_RDONLY | getattr(os, "O_NONBLOCK", 0))
    except OSError as exc:
        raise ValueError(f"cannot open {path}: {exc.strerror or exc}") from None
    try:
        info = os.fstat(fd)
        if not stat.S_ISREG(info.st_mode):
            raise ValueError(f"{path} is not a regular file")
        if info.st_size > _MAX_FILE_BYTES:
            raise ValueError(f"{path} exceeds the {_MAX_FILE_BYTES}-byte cap")
        chunks = []
        remaining = _MAX_FILE_BYTES + 1
        while remaining > 0:
            chunk = os.read(fd, min(1024 * 1024, remaining))
            if not chunk:
                break
            chunks.append(chunk)
            remaining -= len(chunk)
        data = b"".join(chunks)
        if len(data) > _MAX_FILE_BYTES:
            raise ValueError(f"{path} exceeds the {_MAX_FILE_BYTES}-byte cap")
        return data
    finally:
        os.close(fd)


def _read_matrix(data: bytes):
    lines = data.split(b"\n", 64)
    banner = None
    size = None
    for raw in lines:
        text = raw.strip().decode("ascii", errors="strict") if raw.strip() else ""
        if banner is None:
            banner = text.lower().split()
            continue
        if not text or text.startswith("%"):
            continue
        size = text.split()
        break
    if (
        banner is None
        or len(banner) != 5
        or banner[:3] != ["%%matrixmarket", "matrix", "coordinate"]
        or banner[3] not in ("real", "integer")
        or banner[4] not in ("general", "symmetric", "skew-symmetric")
    ):
        raise ValueError("matrix must be MatrixMarket coordinate real/integer")
    if size is None or len(size) != 3:
        raise ValueError("matrix size line is missing or malformed")
    try:
        rows, cols, nnz = (int(token) for token in size)
    except ValueError:
        raise ValueError("matrix size line is malformed") from None
    if rows <= 0 or rows != cols or rows > _MAX_ROWS:
        raise ValueError("matrix must be square with a bounded positive size")
    if nnz <= 0 or nnz > _MAX_NNZ:
        raise ValueError("matrix nonzero count is out of bounds")
    try:
        matrix = mmread(io.BytesIO(data), spmatrix=True).tocsc()
    except (ValueError, TypeError, IndexError, MemoryError) as exc:
        raise ValueError(f"cannot parse matrix: {exc}") from None
    if matrix.shape != (rows, cols) or matrix.dtype.kind not in "fi":
        raise ValueError("parsed matrix does not match its header")
    if not np.all(np.isfinite(matrix.data)):
        raise ValueError("nonfinite matrix")
    return matrix


def _read_rhs(data: bytes, rows: int) -> np.ndarray:
    try:
        text = data.decode("ascii")
    except UnicodeDecodeError:
        raise ValueError("rhs must be ASCII") from None
    lines = text.split("\n")
    if lines and lines[-1] == "":
        lines.pop()
    if len(lines) != rows:
        raise ValueError("rhs length does not match the matrix")
    values = []
    for line in lines:
        tokens = line.split()
        if len(tokens) != 1:
            raise ValueError("rhs must hold exactly one value per line")
        try:
            value = float(tokens[0])
        except ValueError:
            raise ValueError("rhs holds a non-numeric value") from None
        if not math.isfinite(value):
            raise ValueError("nonfinite rhs")
        values.append(value)
    return np.asarray(values, dtype=float)


def _scaled_norm(values: np.ndarray) -> float:
    scale = float(np.max(np.abs(values))) if values.size else 0.0
    if scale == 0.0:
        return 0.0
    return scale * float(np.linalg.norm(values / scale))


def _finite_or_none(value: float) -> float | None:
    return value if math.isfinite(value) else None


def analyse(prefix: Path, target: float = 1e-11) -> dict:
    target = _checked_target(target)
    base = _checked_prefix(prefix)
    matrix = _read_matrix(_read_bounded(base + ".mtx"))
    rhs = _read_rhs(_read_bounded(base + ".rhs"), matrix.shape[0])
    diag = matrix.diagonal()
    symmetry = matrix - matrix.T
    symmetry_max = float(np.max(np.abs(symmetry.data))) if symmetry.nnz else 0.0
    try:
        lu = splu(matrix)
        correction = lu.solve(rhs)
    except (RuntimeError, ValueError, MemoryError) as exc:
        raise ValueError(f"direct factorisation failed (singular?): {exc}") from None
    if correction.shape != rhs.shape or not np.all(np.isfinite(correction)):
        raise ValueError("direct solver returned a nonfinite correction")
    residual = matrix @ correction - rhs
    if not np.all(np.isfinite(residual)):
        raise ValueError("direct solver residual is nonfinite")
    rhs_norm = _scaled_norm(rhs)
    if rhs_norm == 0:
        raise ValueError("zero RHS is not a pressure benchmark")
    physical_rel = float(_scaled_norm(residual) / rhs_norm)
    if not math.isfinite(physical_rel):
        raise ValueError("relative residual is nonfinite")
    # Condition estimate is invariant under a scalar matrix scaling; scale
    # first so extreme entries cannot overflow the norm products.
    entry_scale = float(np.max(np.abs(matrix.data))) if matrix.nnz else 0.0
    if entry_scale > 0:
        scaled = matrix / entry_scale
        try:
            scaled_lu = splu(scaled.tocsc())
            inverse = LinearOperator(
                scaled.shape,
                matvec=scaled_lu.solve,
                rmatvec=lambda x: scaled_lu.solve(x, trans="T"),
            )
            condition_1 = _finite_or_none(
                float(onenormest(scaled) * onenormest(inverse))
            )
        except (RuntimeError, ValueError, MemoryError):
            condition_1 = None
    else:
        condition_1 = None
    matrix_norm = float(np.max(np.asarray(abs(matrix).sum(axis=1)).ravel()))
    correction_norm = float(np.max(np.abs(correction)))
    rhs_inf = float(np.max(np.abs(rhs)))
    residual_inf = float(np.max(np.abs(residual)))
    if residual_inf == 0.0:
        backward_error: float | None = 0.0
    else:
        log_denom = float(
            np.logaddexp(
                math.log(matrix_norm) + math.log(correction_norm)
                if matrix_norm > 0 and correction_norm > 0
                else -math.inf,
                math.log(rhs_inf) if rhs_inf > 0 else -math.inf,
            )
        )
        log_value = math.log(residual_inf) - log_denom
        backward_error = (
            _finite_or_none(math.exp(log_value)) if log_value < 709 else None
        )
    all_positive = bool(np.all(diag > 0))
    if all_positive:
        log_range = math.log(float(diag.max())) - math.log(float(diag.min()))
        diagonal_range = (
            _finite_or_none(math.exp(log_range)) if log_range < 709 else None
        )
    else:
        diagonal_range = None
    return {
        "rows": int(matrix.shape[0]),
        "nonzeros": int(matrix.nnz),
        "symmetric_max_absolute_error": symmetry_max,
        "all_positive_diagonal": all_positive,
        "diagonal_dynamic_range": diagonal_range,
        "condition_1_estimate": condition_1,
        "direct_solver_true_relative_residual": physical_rel,
        "direct_solver_backward_error": backward_error,
        "requested_true_relative_tolerance": target,
        "status": "LINEAR_CERTIFIED"
        if physical_rel <= target
        else "LINEAR_NOT_CERTIFIED",
        "note": "Physical benchmark qualification still requires nonlinear conservation, y+, wall stress, and three-grid convergence",
    }


def main(argv: list[str] | None = None) -> int:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("prefix", type=Path)
    p.add_argument("--tolerance", type=float, default=1e-11)
    p.add_argument("--output", type=Path)
    args = p.parse_args(argv)
    try:
        report = analyse(args.prefix, args.tolerance)
        payload = json.dumps(report, indent=2, allow_nan=False) + "\n"
        if args.output is not None:
            fd = os.open(
                args.output,
                os.O_WRONLY | os.O_CREAT | os.O_EXCL,
                0o644,
            )
            try:
                os.write(fd, payload.encode("utf-8"))
                os.fsync(fd)
            finally:
                os.close(fd)
    except (ValueError, OSError) as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 2
    print(payload, end="")
    return 0 if report["status"] == "LINEAR_CERTIFIED" else 2


if __name__ == "__main__":
    raise SystemExit(main())
