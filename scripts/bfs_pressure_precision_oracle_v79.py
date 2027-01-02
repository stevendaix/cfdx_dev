"""Independent V79 SuperLU+double-double pressure CSR replay.

No CFD solver state is committed. Output is an oracle for diagnostic full FV
Rhie-Chow re-evaluation, not a nonlinear or physical certificate.

Inputs are parsed strictly and fail-closed: only the producer forms are
accepted (MatrixMarket ``coordinate real general`` from the C++ pressure
dump, or ``coordinate real symmetric`` from SciPy ``mmwrite`` fixtures, and
one canonical RHS value per line). Each input is read once as a bounded
regular non-symlink file and the reported SHA-256 covers exactly the bytes
that were analyzed. Outputs are written atomically and never through a
symlink, onto a non-regular file, or over an input.
"""

from __future__ import annotations

import argparse
import hashlib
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
# Explicit work bound for the offline exact diagnostic, not a physical gate.
_EXACT_MAX_ROWS = 50_000
_EXACT_MAX_NNZ = 200_000
# Producer forms: C++ setprecision(17) default formatting and SciPy mmwrite,
# e.g. ``1``, ``-0``, ``0.5``, ``1.0000000000000000e+00``. A leading ``+``,
# underscores, leading zeros and nan/inf spellings are not producer output.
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


def _parse_matrix(data: bytes, label: str):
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
    diagonal = np.zeros(rows, dtype=np.float64)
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
        if row == col:
            diagonal[row - 1] = value
    if np.any(diagonal <= 0.0):
        raise ValueError("requires an explicitly positive-diagonal pressure operator")
    entries.sort()
    row_idx = np.fromiter((e[0] for e in entries), dtype=np.int64, count=len(entries))
    col_idx = np.fromiter((e[1] for e in entries), dtype=np.int64, count=len(entries))
    values = np.fromiter((e[2] for e in entries), dtype=np.float64, count=len(entries))
    matrix = csr_matrix((values, (row_idx, col_idx)), shape=(rows, cols))
    matrix.sort_indices()
    return matrix, diagonal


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
        raise ValueError("reference RHS must be finite and nonzero")
    return rhs


def _checked_tolerance(tolerance: object) -> float:
    if type(tolerance) not in (int, float):
        raise ValueError("original tolerance must lie in (0,1)")
    value = float(tolerance)
    if not math.isfinite(value) or not 0.0 < value < 1.0:
        raise ValueError("original tolerance must lie in (0,1)")
    return value


def _checked_max_passes(max_passes: object) -> int:
    if type(max_passes) is not int or not 0 <= max_passes <= 12:
        raise ValueError("max_passes outside 0..12")
    return max_passes


def _checked_vector(values: object, size: int, label: str) -> np.ndarray:
    array = np.asarray(values)
    if (
        array.shape != (size,)
        or array.dtype.kind not in "fiu"
        or not np.all(np.isfinite(array.astype(np.float64)))
    ):
        raise ValueError(f"{label} must be a finite real vector of length {size}")
    return array


def extended_residual(a, b, hi, lo):
    if (
        not isinstance(a, csr_matrix)
        or a.shape[0] == 0
        or a.shape[0] != a.shape[1]
        or a.data.dtype.kind not in "fiu"
        or a.indices.dtype.kind not in "iu"
        or a.indptr.dtype.kind not in "iu"
        or a.indptr.shape != (a.shape[0] + 1,)
        or int(a.indptr[0]) != 0
        or int(a.indptr[-1]) != a.nnz
        or np.any(np.diff(a.indptr.astype(np.int64)) < 0)
        or (a.nnz and (int(a.indices.min()) < 0 or int(a.indices.max()) >= a.shape[0]))
        or not np.all(np.isfinite(a.data.astype(np.float64)))
    ):
        raise ValueError("matrix must be a finite square CSR operator")
    b = _checked_vector(b, a.shape[0], "rhs")
    hi = _checked_vector(hi, a.shape[0], "high")
    lo = _checked_vector(lo, a.shape[0], "low")
    ld = np.longdouble
    xv = hi.astype(ld) + lo.astype(ld)
    bv = b.astype(ld)
    data = a.data.astype(ld)
    r = np.empty(b.size, dtype=ld)
    for i in range(b.size):
        l, u = a.indptr[i], a.indptr[i + 1]
        r[i] = bv[i] - np.sum(data[l:u] * xv[a.indices[l:u]], dtype=ld)
    b2 = np.sum(bv * bv, dtype=ld)
    if not np.isfinite(b2) or b2 <= 0.0:
        raise ValueError("reference RHS must be finite and nonzero")
    relative = float(np.sqrt(np.sum(r * r, dtype=ld) / b2))
    if not np.isfinite(relative):
        raise ValueError("nonfinite compensated pressure residual")
    return r, relative


def _finite_report_value(value: np.longdouble, label: str) -> float:
    result = float(value)
    if not math.isfinite(result):
        raise ValueError(f"{label} is not representable as a finite report value")
    return result


def _binary64_units(value: float) -> int:
    numerator, denominator = float(value).as_integer_ratio()
    return numerator << (1075 - denominator.bit_length())


def _exact_algebraic_gate(a, b, high, low, tolerance):
    # All finite binary64 values are integer multiples of 2**-1074.
    # The residual has units 2**-2148; so does rhs * tolerance.
    # Compare squared norms without subtractive cancellation, rounding
    # or a square root. This certifies stored CSR/split values only.
    if (
        not isinstance(a, csr_matrix)
        or a.shape[0] != a.shape[1]
        or not 1 <= a.shape[0] <= _EXACT_MAX_ROWS
        or a.nnz > _EXACT_MAX_NNZ
    ):
        raise ValueError("outside bounded offline CSR oracle domain")
    a.check_format(full_check=True)
    if a.data.dtype != np.float64 or not np.all(np.isfinite(a.data)):
        raise ValueError("exact gate requires finite binary64 CSR")
    for vector in (b, high, low):
        if (
            not isinstance(vector, np.ndarray)
            or vector.dtype != np.float64
            or vector.shape != (a.shape[0],)
            or not np.all(np.isfinite(vector))
        ):
            raise ValueError("exact gate requires finite binary64 vectors")
    tolerance = _checked_tolerance(tolerance)
    if not np.any(b):
        raise ValueError("zero RHS")
    x = [_binary64_units(h) + _binary64_units(l) for h, l in zip(high, low)]
    rhs = [_binary64_units(v) for v in b]
    bsq = sum(y * y for y in rhs)
    rsq = 0
    for i, y in enumerate(rhs):
        r = (y << 1074) - sum(
            _binary64_units(a.data[k]) * x[a.indices[k]]
            for k in range(a.indptr[i], a.indptr[i + 1])
        )
        rsq += r * r
    return rsq <= bsq * _binary64_units(tolerance) ** 2


def factor_and_split(matrix_path, rhs_path, tolerance=1e-11, max_passes=6):
    tolerance = _checked_tolerance(tolerance)
    max_passes = _checked_max_passes(max_passes)
    if np.finfo(np.longdouble).nmant <= np.finfo(np.float64).nmant:
        raise ValueError("extended long double unavailable on this architecture")
    matrix_text = _checked_path(matrix_path)
    rhs_text = _checked_path(rhs_path)
    matrix_bytes, _ = _read_bounded(matrix_text)
    rhs_bytes, _ = _read_bounded(rhs_text)
    a, diag = _parse_matrix(matrix_bytes, matrix_text)
    b = _parse_rhs(rhs_bytes, rhs_text, a.shape[0])
    lu = splu(a.tocsc(), permc_spec="COLAMD")
    high = lu.solve(b)
    if high.shape != b.shape or not np.all(np.isfinite(high)):
        raise ValueError("direct solve produced nonfinite pressure")
    low = np.zeros_like(high)
    # Scaled in extended precision: plain fp64 norms overflow for extreme
    # (but finite) captures and would report a spurious 0 or NaN.
    ld = np.longdouble
    _, fp64_relative = extended_residual(a, b, high, low)
    history = []
    for it in range(max_passes + 1):
        r, relative = extended_residual(a, b, high, low)
        history.append({"pass": it, "relative_extended": relative})
        if relative <= tolerance or it == max_passes:
            break
        increment = lu.solve(r.astype(np.float64))
        if not np.all(np.isfinite(increment)):
            raise ValueError("nonfinite iterative refinement direction")
        exact = (
            high.astype(np.longdouble)
            + low.astype(np.longdouble)
            + increment.astype(np.longdouble)
        )
        next_high = exact.astype(np.float64)
        next_low = (exact - next_high.astype(np.longdouble)).astype(np.float64)
        if not (np.all(np.isfinite(next_high)) and np.all(np.isfinite(next_low))):
            raise ValueError("nonfinite iterative refinement split")
        _, next_relative = extended_residual(a, b, next_high, next_low)
        if not next_relative < relative:
            break
        high, low = next_high, next_low
    last = history[-1]["relative_extended"]
    if a.shape[0] > _EXACT_MAX_ROWS or a.nnz > _EXACT_MAX_NNZ:
        algebraically_closed = False
        exact_verdict = "not_evaluated_size_limit"
    else:
        algebraically_closed = _exact_algebraic_gate(a, b, high, low, tolerance)
        exact_verdict = "certified" if algebraically_closed else "not_certified"
    gap = a - a.T
    asymmetry = _finite_report_value(
        np.max(np.abs(gap.data.astype(ld))) if gap.nnz else ld(0),
        "matrix symmetric absolute defect",
    )
    diagonal_ratio = _finite_report_value(
        ld(diag.max()) / ld(diag.min()), "diagonal ratio"
    )
    return {
        "a": a,
        "b": b,
        "high": high,
        "low": low,
        "report": {
            "schema": "CFDX-PRESSURE-CSR-ORACLE-V79/1",
            "matrix_sha256": hashlib.sha256(matrix_bytes).hexdigest(),
            "rhs_sha256": hashlib.sha256(rhs_bytes).hexdigest(),
            "n": a.shape[0],
            "nnz": a.nnz,
            "matrix_symmetric_absolute_defect": asymmetry,
            "max_diagonal_to_min_diagonal": diagonal_ratio,
            "fp64_direct_relative": fp64_relative,
            "extended_split_relative": last,
            "original_tolerance": tolerance,
            "algebraically_closed": algebraically_closed,
            "exact_algebraic_verdict": exact_verdict,
            "physical_face_flux_certified": False,
            "native_linear_certificates": False,
            "production_commit_authorized": False,
            "history": history,
        },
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


def run(matrix_path, rhs_path, output_dir, tolerance=1e-11, max_passes=6, plot=False):
    if type(plot) is not bool:
        raise ValueError("plot must be a boolean")
    matrix_text = _checked_path(matrix_path)
    rhs_text = _checked_path(rhs_path)
    out = Path(_checked_path(output_dir))
    if out.is_symlink():
        raise ValueError("output directory must not be a symlink")
    if out.exists() and not out.is_dir():
        raise ValueError(f"output directory is not a directory: {out}")
    protected = {str(Path(matrix_text).resolve()), str(Path(rhs_text).resolve())}
    for text in (matrix_text, rhs_text):
        try:
            info = os.stat(text)
        except OSError:
            continue
        protected.add((info.st_dev, info.st_ino))
    names = ["oracle_v79.json", "oracle_v79.split"]
    if plot:
        names.append("pressure_csr_precision_v79.png")
    for name in names:
        _check_output_target(out / name, protected)

    calc = factor_and_split(matrix_text, rhs_text, tolerance, max_passes)
    report = calc["report"]
    json_payload = (json.dumps(report, indent=2, allow_nan=False) + "\n").encode()
    split_lines = [
        "CFDX_PRESSURE_SPLIT_V79",
        f"{report['n']} {report['nnz']}",
        *(f"{h:.17g} {l:.17g}" for h, l in zip(calc["high"], calc["low"])),
    ]
    split_payload = ("\n".join(split_lines) + "\n").encode("ascii")

    out.mkdir(parents=True, exist_ok=True)
    if out.is_symlink() or not out.is_dir():
        raise ValueError(f"output directory is not a directory: {out}")
    for name in names:
        _check_output_target(out / name, protected)

    plot_payload = None
    if plot:
        import matplotlib

        matplotlib.use("Agg")
        import matplotlib.pyplot as plt

        fig, ax = plt.subplots(figsize=(8.2, 4.5))
        try:
            ax.axhline(
                tolerance,
                color="black",
                ls="--",
                lw=1,
                label=f"Original gate: {tolerance:g}",
            )
            ax.scatter(
                [-1],
                [report["fp64_direct_relative"]],
                label="SuperLU / double (true CSR)",
                marker="s",
                s=50,
            )
            ax.plot(
                [p["pass"] for p in report["history"]],
                [p["relative_extended"] for p in report["history"]],
                marker="o",
                label="SuperLU + high/low (extended CSR)",
            )
            ax.set_yscale("log")
            ax.set_xlabel("Refinement passes (double is x=-1)")
            ax.set_ylabel("Relative L2 residual on original CSR")
            ax.set_title(
                "CFDX V79 - independent pressure precision (not FV convergence)"
            )
            ax.grid(alpha=0.25)
            ax.legend()
            fig.tight_layout()
            fd, tmp_name = tempfile.mkstemp(
                dir=out, prefix="pressure_csr_precision_v79.", suffix=".png"
            )
            os.close(fd)
            try:
                fig.savefig(tmp_name, dpi=180)
                plot_payload = Path(tmp_name).read_bytes()
            finally:
                Path(tmp_name).unlink(missing_ok=True)
        finally:
            plt.close(fig)

    _atomic_write(out / "oracle_v79.json", json_payload)
    _atomic_write(out / "oracle_v79.split", split_payload)
    if plot_payload is not None:
        _atomic_write(out / "pressure_csr_precision_v79.png", plot_payload)
    return report


def _cli_tolerance(token: str) -> float:
    return _checked_tolerance(_parse_float(token))


def _cli_passes(token: str) -> int:
    return _checked_max_passes(_parse_int(token, "passes"))


def main(argv=None):
    argv = list(sys.argv[1:] if argv is None else argv)
    seen = [token for token in argv if token.startswith("--")]
    if len(seen) != len(set(seen)):
        print("error: duplicate option", file=sys.stderr)
        return 2
    p = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    p.add_argument("--matrix", required=True, type=Path)
    p.add_argument("--rhs", required=True, type=Path)
    p.add_argument("--output-dir", required=True, type=Path)
    p.add_argument("--tolerance", type=_cli_tolerance, default=1e-11)
    p.add_argument("--passes", type=_cli_passes, default=6)
    p.add_argument("--plot", action="store_true")
    try:
        args = p.parse_args(argv)
    except SystemExit as exc:
        return int(exc.code or 0)
    try:
        report = run(
            args.matrix,
            args.rhs,
            args.output_dir,
            args.tolerance,
            args.passes,
            args.plot,
        )
    except (ValueError, OSError, RuntimeError) as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 2
    print(json.dumps(report, indent=2, allow_nan=False))
    return 0


if __name__ == "__main__":
    sys.exit(main())
