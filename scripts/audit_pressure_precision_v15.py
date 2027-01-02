#!/usr/bin/env python3
"""Independent sparse LU + iterative refinement precision audit, NOT a pressure solver patch.

The certificate is the unscaled true Euclidean residual ||A*x-b||2/||b||2.
High-precision summation is also reported, but DOES NOT replace the FP64
production residual gate, nor any mass-conservation or physical criterion.

Inputs are parsed strictly and fail-closed: only the producer forms are
accepted (MatrixMarket ``coordinate real general`` from the C++
``CFDX_PRESSURE_DUMP_PREFIX`` dump, or ``coordinate real symmetric`` from
SciPy ``mmwrite`` fixtures, and one canonical RHS value per line). Each
input is read once as a bounded regular non-symlink file. Residual norms
are accumulated in extended precision so an extreme-but-finite RHS cannot
overflow or underflow the FP64 norm into a spurious zero or NaN ratio.
Outputs are written atomically and never through a symlink, onto a
non-regular file, or over an input.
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
_MAX_ITERATIONS = 12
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
    if rows != cols or not 1 <= rows <= _MAX_ROWS:
        raise ValueError("matrix must be square with a bounded positive size")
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
        raise ValueError("rhs length does not match the matrix")
    values = []
    for line in lines:
        tokens = line.split(" ")
        if len(tokens) != 1:
            raise ValueError("rhs must hold exactly one value per line")
        values.append(_parse_float(tokens[0]))
    rhs = np.asarray(values, dtype=np.float64)
    if not np.any(rhs):
        raise ValueError("pressure audit requires a finite nonzero right-hand side")
    return rhs


def _checked_tolerance(tolerance: object) -> float:
    if type(tolerance) not in (int, float):
        raise ValueError("invalid pressure audit controls")
    value = float(tolerance)
    if not math.isfinite(value) or not 0.0 < value < 1.0:
        raise ValueError("invalid pressure audit controls")
    return value


def _checked_iterations(iterations: object) -> int:
    if type(iterations) is not int or not 0 <= iterations <= _MAX_ITERATIONS:
        raise ValueError("invalid pressure audit controls")
    return iterations


def _extended_norm(values: np.ndarray) -> np.longdouble:
    extended = values.astype(np.longdouble)
    return np.sqrt(np.sum(extended**2, dtype=np.longdouble))


def _finite_ratio(numerator: np.longdouble, scale: np.longdouble) -> float:
    ratio = float(numerator / scale)
    if not math.isfinite(ratio):
        raise ValueError("pressure residual ratio is not finite")
    return ratio


def inspect(
    mtx: Path, rhs_path: Path, tolerance: float = 1e-11, iterations: int = 8
) -> dict:
    tolerance = _checked_tolerance(tolerance)
    iterations = _checked_iterations(iterations)
    if np.finfo(np.longdouble).nmant <= np.finfo(np.float64).nmant:
        raise ValueError("extended long double unavailable on this architecture")
    matrix_text = _checked_path(mtx)
    rhs_text = _checked_path(rhs_path)
    matrix_bytes, matrix_id = _read_bounded(matrix_text)
    rhs_bytes, rhs_id = _read_bounded(rhs_text)
    if matrix_id == rhs_id:
        raise ValueError("matrix and rhs must be distinct files")
    A = _parse_matrix(matrix_bytes, matrix_text)
    b = _parse_rhs(rhs_bytes, rhs_text, A.shape[0])
    try:
        lu = splu(A.tocsc())
        x = lu.solve(b)
    except (RuntimeError, MemoryError) as exc:
        raise ValueError(f"pressure direct solve failed: {exc}") from None
    if x.shape != b.shape or not np.all(np.isfinite(x)):
        raise ValueError("pressure direct solve produced a nonfinite solution")
    # Extended-precision scale: a plain FP64 norm overflows for a huge
    # finite RHS (ratio faked to 0) and underflows to zero for a subnormal
    # one (valid RHS rejected), so neither may decide the gate.
    scale = _extended_norm(b)
    if not np.isfinite(scale) or scale <= 0:
        raise ValueError("pressure audit requires a finite nonzero right-hand side")

    def extended_residual(solution: np.ndarray) -> np.ndarray:
        xx = solution.astype(np.longdouble)
        bb = b.astype(np.longdouble)
        vals = A.data.astype(np.longdouble)
        for row in range(A.shape[0]):
            a, z = A.indptr[row : row + 2]
            bb[row] -= np.sum(vals[a:z] * xx[A.indices[a:z]], dtype=np.longdouble)
        return bb

    observations = []
    for step in range(iterations + 1):
        native = b - A @ x
        if not np.all(np.isfinite(native)):
            raise ValueError("pressure FP64 residual became nonfinite")
        more_precise = extended_residual(x)
        if not np.all(np.isfinite(more_precise)):
            raise ValueError("pressure extended residual became nonfinite")
        ratio_fp64 = _finite_ratio(_extended_norm(native), scale)
        ratio_long = _finite_ratio(_extended_norm(more_precise), scale)
        observations.append(
            {
                "refinement": step,
                "relative_true_residual_fp64": ratio_fp64,
                "relative_true_residual_extended": ratio_long,
                "passed_original_fp64_gate": ratio_fp64 <= tolerance,
            }
        )
        if step < iterations:
            try:
                correction = lu.solve(more_precise.astype(float))
            except (RuntimeError, MemoryError) as exc:
                raise ValueError(f"pressure refinement failed: {exc}") from None
            if not np.all(np.isfinite(correction)):
                raise ValueError("pressure refinement became nonfinite")
            x = x + correction
            if not np.all(np.isfinite(x)):
                raise ValueError("pressure refinement became nonfinite")
    min_fp64 = min(row["relative_true_residual_fp64"] for row in observations)
    return {
        "status": "DIAGNOSTIC_ONLY_NOT_QUALIFIED",
        "n": int(A.shape[0]),
        "nonzeros": int(A.nnz),
        "tolerance": tolerance,
        "initial_true_residual_fp64": observations[0]["relative_true_residual_fp64"],
        "best_true_residual_fp64": min_fp64,
        "initial_gate_passed": observations[0]["passed_original_fp64_gate"],
        "any_refinement_passed_original_gate": any(
            r["passed_original_fp64_gate"] for r in observations
        ),
        "observations": observations,
        "physical_qualification": "NOT_QUALIFIED",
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


def _cli_tolerance(token: str) -> float:
    return _checked_tolerance(_parse_float(token))


def _cli_iterations(token: str) -> int:
    return _checked_iterations(_parse_int(token, "iterations"))


def main(argv=None) -> int:
    argv = list(sys.argv[1:] if argv is None else argv)
    seen = [token.split("=", 1)[0] for token in argv if token.startswith("--")]
    if len(seen) != len(set(seen)):
        print("error: duplicate option", file=sys.stderr)
        return 2
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    parser.add_argument("--matrix", required=True, type=Path)
    parser.add_argument("--rhs", required=True, type=Path)
    parser.add_argument("--tolerance", type=_cli_tolerance, default=1e-11)
    parser.add_argument("--iterations", type=_cli_iterations, default=8)
    parser.add_argument("--output", type=Path)
    try:
        args = parser.parse_args(argv)
    except SystemExit as exc:
        return int(exc.code or 0)
    try:
        protected = {str(args.matrix.resolve()), str(args.rhs.resolve())}
        for path in (args.matrix, args.rhs):
            try:
                info = os.stat(path)
            except OSError:
                continue
            protected.add((info.st_dev, info.st_ino))
        if args.output is not None:
            _checked_path(args.output)
            _check_output_target(args.output, protected)
        report = inspect(args.matrix, args.rhs, args.tolerance, args.iterations)
        payload = json.dumps(report, indent=2, allow_nan=False) + "\n"
        if args.output is not None:
            _check_output_target(args.output, protected)
            _atomic_write(args.output, payload.encode("utf-8"))
    except (ValueError, OSError, RuntimeError) as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 2
    print(payload, end="")
    return 0


if __name__ == "__main__":
    sys.exit(main())
