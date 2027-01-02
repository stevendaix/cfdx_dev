"""Independent, original-system linear-residual certificate (never marks CFD as qualified).

Use a CFDX_PRESSURE_DUMP_PREFIX .mtx/.rhs pair. Recompute the direct-solver
residual in two accumulation precisions and distinguish residual norms from
backward error. An accurate backward error does NOT establish mass conservation.

Inputs are parsed strictly and fail-closed: only the producer forms are
accepted (MatrixMarket ``coordinate real general`` from the C++
``CFDX_PRESSURE_DUMP_PREFIX`` dump, or ``coordinate real symmetric`` from
SciPy ``mmwrite`` fixtures, and one canonical RHS value per line). Each
input is read once as a bounded regular non-symlink file. Norms are
accumulated in extended precision with scaling, so an extreme-but-finite
RHS cannot overflow or underflow the FP64 norm into a spurious zero,
infinite or NaN ratio. The JSON output is written atomically and never
through a symlink, onto a non-regular file, or over an input.
"""

from __future__ import annotations

import argparse
import json
import math
import os
import re
import stat
import sys
import tempfile
from pathlib import Path

import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.linalg import splu

_MAX_FILE_BYTES = 512 * 1024**2
_MAX_ROWS = 20_000_000
_MAX_NNZ = 200_000_000
_MAX_PATH_CHARS = 4096
# Producer forms: C++ setprecision(17) default formatting and SciPy
# mmwrite/savetxt, e.g. ``1``, ``-0``, ``0.5``, ``1.000000000000000000e+00``.
# A leading ``+``, underscores, leading zeros and nan/inf spellings are not
# producer output.
_INT_TOKEN = re.compile(r"(?:0|[1-9][0-9]*)\Z")
_FLOAT_TOKEN = re.compile(r"-?(?:0|[1-9][0-9]*)(?:\.[0-9]+)?(?:[eE][+-]?[0-9]+)?\Z")


def _checked_path(path: object) -> str:
    if isinstance(path, (str, os.PathLike)):
        text = os.fspath(path)
        if type(text) is not str:
            raise ValueError("path must be a text path")
    else:
        raise ValueError("path must be a path")  # noqa: TRY004 - uniform fail-closed contract
    if not text or len(text) > _MAX_PATH_CHARS or "\x00" in text:
        raise ValueError("path must be a bounded non-empty path")
    if any(ord(char) < 0x20 or ord(char) == 0x7F for char in text):
        raise ValueError("path must not contain control characters")
    return text


def _read_bounded(path: str) -> tuple[bytes, tuple[int, int]]:
    """Read one bounded regular non-symlink file once; return bytes+identity."""
    flags = os.O_RDONLY | getattr(os, "O_NONBLOCK", 0) | getattr(os, "O_NOFOLLOW", 0)
    try:
        fd = os.open(path, flags)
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
        return data, (info.st_dev, info.st_ino)
    finally:
        os.close(fd)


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


def _ascii_lines(data: bytes, label: str) -> list[str]:
    try:
        text = data.decode("ascii")
    except UnicodeDecodeError:
        raise ValueError(f"{label} must be ASCII") from None
    if "\r" in text or not text.endswith("\n"):
        raise ValueError(f"{label} must use LF line endings and end with a newline")
    lines = text[:-1].split("\n")
    if any(not line or line != line.strip() for line in lines):
        raise ValueError(f"{label} contains a blank or padded line")
    return lines


def _parse_matrix(data: bytes, label: str) -> csr_matrix:
    lines = _ascii_lines(data, label)
    banner = lines[0].split(" ")
    if (
        len(banner) != 5
        or banner[:3] != ["%%MatrixMarket", "matrix", "coordinate"]
        or banner[3] != "real"
        or banner[4] not in ("general", "symmetric")
    ):
        raise ValueError(
            f"{label} must be MatrixMarket coordinate real general/symmetric"
        )
    symmetric = banner[4] == "symmetric"
    index = 1
    while index < len(lines) and lines[index].startswith("%"):
        index += 1
    if index >= len(lines):
        raise ValueError(f"{label} is missing its size line")
    size = lines[index].split(" ")
    index += 1
    if len(size) != 3:
        raise ValueError(f"{label} size line must hold rows cols nnz")
    rows, cols, nnz = (_parse_int(token, "size") for token in size)
    if rows != cols:
        raise ValueError("matrix or RHS has invalid shape")
    if not 1 <= rows <= _MAX_ROWS:
        raise ValueError("matrix must have a bounded positive size")
    if not 1 <= nnz <= _MAX_NNZ or nnz > rows * cols:
        raise ValueError("matrix nonzero count is out of bounds")
    body = lines[index:]
    if len(body) != nnz:
        raise ValueError(
            f"{label} holds {len(body)} entries, its header declares {nnz}"
        )
    entries = []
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
        entries.append((row - 1, col - 1, value))
        if symmetric and row != col:
            entries.append((col - 1, row - 1, value))
    entries.sort()
    row_idx = np.fromiter((e[0] for e in entries), dtype=np.int64, count=len(entries))
    col_idx = np.fromiter((e[1] for e in entries), dtype=np.int64, count=len(entries))
    values = np.fromiter((e[2] for e in entries), dtype=np.float64, count=len(entries))
    matrix = csr_matrix((values, (row_idx, col_idx)), shape=(rows, cols))
    matrix.sort_indices()
    return matrix


def _parse_rhs(data: bytes, label: str, rows: int) -> np.ndarray:
    lines = _ascii_lines(data, label)
    if len(lines) != rows:
        raise ValueError("matrix or RHS has invalid shape")
    values = []
    for line in lines:
        tokens = line.split(" ")
        if len(tokens) != 1:
            raise ValueError("rhs must hold exactly one value per line")
        values.append(_parse_float(tokens[0]))
    rhs = np.asarray(values, dtype=np.float64)
    if not np.any(rhs):
        raise ValueError("zero RHS: relative benchmark undefined")
    return rhs


def _checked_target(target: object) -> float:
    if type(target) not in (int, float):
        raise ValueError("target must be positive and finite")
    value = float(target)
    if not math.isfinite(value) or not 0.0 < value < 1.0:
        raise ValueError("target must be positive and finite")
    return value


def _extended_norm(values: np.ndarray) -> np.longdouble:
    """Scaled extended-precision L2 norm; squares cannot overflow."""
    extended = np.abs(values.astype(np.longdouble))
    scale = np.max(extended) if extended.size else np.longdouble(0)
    if scale == 0:
        return np.longdouble(0)
    scaled = extended / scale
    return scale * np.sqrt(np.sum(scaled * scaled, dtype=np.longdouble))


def _finite_float(value: np.longdouble, label: str) -> float:
    result = float(value)
    if not math.isfinite(result):
        raise ValueError(f"{label} is not finite")
    return result


def audit(prefix: Path, target: float = 1.0e-11) -> dict:
    target = _checked_target(target)
    if np.finfo(np.longdouble).nmant <= np.finfo(np.float64).nmant:
        raise ValueError("extended long double unavailable on this architecture")
    prefix_text = _checked_path(prefix)
    matrix_path = prefix_text + ".mtx"
    rhs_path = prefix_text + ".rhs"
    matrix_bytes, matrix_id = _read_bounded(matrix_path)
    rhs_bytes, rhs_id = _read_bounded(rhs_path)
    if matrix_id == rhs_id:
        raise ValueError("matrix and rhs must be distinct files")
    matrix = _parse_matrix(matrix_bytes, matrix_path)
    rhs = _parse_rhs(rhs_bytes, rhs_path, matrix.shape[0])
    n = matrix.shape[0]
    # Extended-precision scale: a plain FP64 norm overflows for a huge
    # finite RHS (ratio faked to 0) and underflows to zero for a subnormal
    # one (valid RHS rejected), so neither may decide the gate.
    rhs_norm = _extended_norm(rhs)
    if not np.isfinite(rhs_norm) or rhs_norm <= 0:
        raise ValueError("zero RHS: relative benchmark undefined")
    try:
        x = splu(matrix.tocsc()).solve(rhs)
    except (RuntimeError, MemoryError) as exc:
        raise ValueError(f"direct solve failed: {exc}") from None
    if x.shape != rhs.shape or not np.all(np.isfinite(x)):
        raise ValueError("direct solve produced a nonfinite solution")
    r64 = (matrix @ x) - rhs
    if not np.all(np.isfinite(r64)):
        raise ValueError("float64 residual became nonfinite")
    # Recompute A*x-b with extended-precision row products and summation.
    # The factors and x remain FP64; this is a residual-audit, not an FP128 solve.
    rlong = np.zeros(n, dtype=np.longdouble)
    componentwise_denominator = np.zeros(n, dtype=np.longdouble)
    for i in range(n):
        begin, end = matrix.indptr[i : i + 2]
        a = matrix.data[begin:end].astype(np.longdouble)
        xi = x[matrix.indices[begin:end]].astype(np.longdouble)
        rlong[i] = np.sum(a * xi, dtype=np.longdouble) - np.longdouble(rhs[i])
        componentwise_denominator[i] = np.abs(np.longdouble(rhs[i])) + np.sum(
            np.abs(a * xi), dtype=np.longdouble
        )
    if not np.all(np.isfinite(rlong)):
        raise ValueError("extended residual became nonfinite")
    relative64 = _finite_float(
        _extended_norm(r64) / rhs_norm, "float64 relative true residual"
    )
    relative_ext = _finite_float(
        _extended_norm(rlong) / rhs_norm, "extended relative true residual"
    )
    row_abs_sums = np.zeros(n, dtype=np.longdouble)
    for i in range(n):
        begin, end = matrix.indptr[i : i + 2]
        row_abs_sums[i] = np.sum(
            np.abs(matrix.data[begin:end].astype(np.longdouble)),
            dtype=np.longdouble,
        )
    matrix_inf = np.max(row_abs_sums)
    x_inf = np.max(np.abs(x.astype(np.longdouble)))
    b_inf = np.max(np.abs(rhs.astype(np.longdouble)))
    residual_inf = np.max(np.abs(rlong))
    normwise_backward = _finite_float(
        residual_inf
        / max(matrix_inf * x_inf + b_inf, np.longdouble(np.finfo(float).tiny)),
        "normwise backward error",
    )
    positive_den = componentwise_denominator > 0
    if np.any(~positive_den & (rlong != 0)):
        raise ValueError("componentwise backward error is not finite")
    componentwise_error = (
        _finite_float(
            np.max(
                np.abs(rlong[positive_den]) / componentwise_denominator[positive_den]
            ),
            "componentwise backward error",
        )
        if np.any(positive_den)
        else 0.0
    )
    return {
        "matrix_size": n,
        "nonzero_entries": int(matrix.nnz),
        "float64_l2_relative_true_residual": relative64,
        "extended_accumulation_l2_relative_true_residual": relative_ext,
        "true_residual_inf": _finite_float(residual_inf, "true residual inf norm"),
        "normwise_backward_error": normwise_backward,
        "componentwise_backward_error": componentwise_error,
        "target_relative_residual": target,
        "linear_status": "CERTIFIED" if relative_ext <= target else "NOT_CERTIFIED",
        "physical_status": "NOT_EVALUATED",
        "warning": "Direct solve is not exact; extended accumulation does not change the precision of x or A",
    }


def _check_output_target(target: Path, protected: set) -> None:
    if target.is_symlink():
        raise ValueError(f"output must not be a symlink: {target}")
    if target.exists():
        info = target.stat()
        if not stat.S_ISREG(info.st_mode):
            raise ValueError(f"output is not a regular file: {target}")
        if (info.st_dev, info.st_ino) in protected:
            raise ValueError("output must not overwrite an input file")
    if str(target.resolve()) in protected:
        raise ValueError("output must not overwrite an input file")
    if not target.parent.is_dir():
        raise ValueError(f"output directory does not exist: {target.parent}")


def _atomic_write(target: Path, payload: bytes) -> None:
    fd, tmp_name = tempfile.mkstemp(
        dir=target.parent, prefix=target.name + ".", suffix=".partial"
    )
    try:
        os.fchmod(fd, 0o644)
        with os.fdopen(fd, "wb") as stream:
            stream.write(payload)
        os.replace(tmp_name, target)
    except BaseException:
        Path(tmp_name).unlink(missing_ok=True)
        raise


def _cli_target(token: str) -> float:
    return _checked_target(_parse_float(token))


def main(argv=None) -> int:
    argv = list(sys.argv[1:] if argv is None else argv)
    seen = [token.split("=", 1)[0] for token in argv if token.startswith("--")]
    if len(seen) != len(set(seen)):
        print("error: duplicate option", file=sys.stderr)
        return 2
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    parser.add_argument("prefix", type=Path)
    parser.add_argument("--tolerance", type=_cli_target, default=1.0e-11)
    parser.add_argument("--json", type=Path)
    try:
        args = parser.parse_args(argv)
    except SystemExit as exc:
        return int(exc.code or 0)
    try:
        protected = {
            str(Path(str(args.prefix) + suffix).resolve())
            for suffix in (".mtx", ".rhs")
        }
        for suffix in (".mtx", ".rhs"):
            try:
                info = os.stat(str(args.prefix) + suffix)
            except OSError:
                continue
            protected.add((info.st_dev, info.st_ino))
        if args.json is not None:
            _checked_path(args.json)
            _check_output_target(args.json, protected)
        result = audit(args.prefix, args.tolerance)
        content = json.dumps(result, indent=2, allow_nan=False) + "\n"
        if args.json is not None:
            _check_output_target(args.json, protected)
            _atomic_write(args.json, content.encode("utf-8"))
    except (ValueError, OSError, RuntimeError) as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 2
    print(content, end="")
    return 0 if result["linear_status"] == "CERTIFIED" else 2


if __name__ == "__main__":
    sys.exit(main())
