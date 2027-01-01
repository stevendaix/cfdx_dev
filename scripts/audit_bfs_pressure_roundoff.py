"""Independent pressure-roundoff audit on an *unchanged* CFDX CSR capture.

The long-double accumulator is an experiment on an initial pressure-correction
system; it is NOT a replacement for the production FV pressure equation,
pressure-face flux update, or any of the strict CFDX convergence gates.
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

import numpy as np
from scipy.sparse.linalg import splu

if __package__:
    from .seed_bfs_pressure_from_capture import read_capture
else:
    from seed_bfs_pressure_from_capture import read_capture


def extended_residual(A, b, x):
    """Compute b - A*x with explicit extended-precision CSR products and sum."""
    b = np.asarray(b)
    x = np.asarray(x)
    if (
        getattr(A, "ndim", None) != 2
        or A.shape[0] != A.shape[1]
        or b.ndim != 1
        or x.ndim != 1
        or b.size != A.shape[0]
        or x.size != b.size
    ):
        raise ValueError("incompatible CSR/rhs/solution shapes")
    indptr = np.asarray(A.indptr)
    indices = np.asarray(A.indices)
    data = np.asarray(A.data)
    if (
        indptr.shape != (A.shape[0] + 1,)
        or indices.shape != data.shape
        or indptr[0] != 0
        or indptr[-1] != data.size
        or np.any(indptr[1:] < indptr[:-1])
        or np.any(indices < 0)
        or np.any(indices >= A.shape[0])
    ):
        raise ValueError("invalid CSR structure")
    if not (np.isfinite(data).all() and np.isfinite(b).all() and np.isfinite(x).all()):
        raise ValueError("non-finite pressure data")
    wide = np.longdouble
    if np.finfo(wide).eps >= np.finfo(np.float64).eps:
        raise RuntimeError("this platform has no usable extended-precision accumulator")
    # CSR row_offsets are strictly increasing for the pressure matrices
    # emitted by CFDX. For an optional arbitrary CSR test with empty rows,
    # process only nonempty rows so reduceat cannot cross a row boundary.
    products = data.astype(wide) * x.astype(wide)[indices]
    out = np.zeros(b.size, dtype=wide)
    nonempty = np.flatnonzero(np.diff(indptr))
    if nonempty.size:
        out[nonempty] = np.add.reduceat(products, indptr[nonempty])
    return b.astype(wide) - out


def _finite_float(value, label: str) -> float:
    result = float(value)
    if not math.isfinite(result):
        raise ValueError(f"non-finite {label} in pressure roundoff audit")
    return result


def audit(capture: Path, passes: int = 2) -> dict:
    if type(passes) is not int or passes < 0 or passes > 8:
        raise ValueError("refinement passes must be an integer in [0,8]")
    A, b, meta = read_capture(capture)
    try:
        lu = splu(A.tocsc())
        x = lu.solve(b).astype(np.longdouble)
    except RuntimeError as exc:
        raise RuntimeError(
            "pressure capture matrix is singular or not factorizable"
        ) from exc
    if not np.isfinite(x).all():
        raise ValueError("direct pressure solution contains non-finite entries")
    ref = np.linalg.norm(b.astype(np.longdouble))
    if not ref or not np.isfinite(ref):
        raise ValueError(
            "zero/nonfinite pressure RHS norm is not supported in this audit"
        )
    rhs_norm = _finite_float(ref, "pressure RHS norm")
    tolerance = meta["target_tolerance"]
    if (
        isinstance(tolerance, bool)
        or not isinstance(tolerance, (int, float))
        or not math.isfinite(tolerance)
        or tolerance <= 0.0
    ):
        raise ValueError("invalid target tolerance in pressure capture")
    results = []
    for step in range(passes + 1):
        wide_r = extended_residual(A, b, x)
        restored_double = np.asarray(x, dtype=np.float64)
        with np.errstate(over="ignore", invalid="ignore"):
            stored_residual = np.linalg.norm(b - A @ restored_double)
        results.append(
            {
                "pass": step,
                "extended_precision_true_relative": _finite_float(
                    np.linalg.norm(wide_r) / ref, "extended residual"
                ),
                "stored_double_true_relative": _finite_float(
                    stored_residual / rhs_norm, "stored-double residual"
                ),
                "extended_pressure_norm_l2": _finite_float(
                    np.linalg.norm(x), "pressure norm"
                ),
            }
        )
        if step != passes:
            # Factorization remains the same: only residual accumulation and
            # solution update have increased precision in this reference audit.
            try:
                dx = lu.solve(np.asarray(wide_r, dtype=np.float64))
            except RuntimeError as exc:
                raise RuntimeError(
                    "pressure capture matrix is singular or not factorizable"
                ) from exc
            if not np.isfinite(dx).all():
                raise ValueError("direct correction contains non-finite entries")
            x += dx.astype(np.longdouble)
            if not np.isfinite(x).all():
                raise ValueError("refined pressure contains non-finite entries")
    return {
        "status": "DIAGNOSTIC_ONLY_NOT_PHYSICAL_CERTIFICATE",
        # Hash of exactly the bytes read_capture parsed, not a re-read.
        "capture_sha256": meta["capture_sha256"],
        "rows": int(A.shape[0]),
        "nonzeros": int(A.nnz),
        "rhs_norm_l2": rhs_norm,
        "target_tolerance": float(tolerance),
        "longdouble_mantissa_bits": int(np.finfo(np.longdouble).nmant),
        "steps": results,
        "production_double_pressure_correction_unchanged": True,
        "physical_convergence_proven": False,
    }


def _publish(path: Path, payload: str, source: Path) -> None:
    """Atomically publish *payload*, refusing symlink/alias outputs."""
    if path.is_symlink() or (path.exists() and not path.is_file()):
        raise ValueError(f"output must not be a symlink or special file: {path}")
    if path.exists() and os.path.samefile(path, source):
        raise ValueError("output must not alias the input capture")
    parent = path.absolute().parent
    for ancestor in (parent, *parent.parents):
        if ancestor.is_symlink():
            raise ValueError(f"output directory must not be a symlink: {ancestor}")
    parent.mkdir(parents=True, exist_ok=True)
    if not stat.S_ISDIR(parent.stat().st_mode):
        raise ValueError(f"output directory is not a directory: {parent}")
    fd, temporary = tempfile.mkstemp(dir=parent, prefix=".pressure-roundoff-")
    try:
        with os.fdopen(fd, "w", encoding="utf-8") as handle:
            handle.write(payload)
            handle.flush()
            os.fsync(handle.fileno())
        os.replace(temporary, parent / path.name)
    except BaseException:
        try:
            os.unlink(temporary)
        except OSError:
            pass
        raise


def _passes_arg(token: str) -> int:
    if len(token) != 1 or token not in "012345678":
        raise argparse.ArgumentTypeError("passes must be a canonical integer in [0,8]")
    return int(token)


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    parser.add_argument("--capture", type=Path, required=True)
    parser.add_argument("--passes", type=_passes_arg, default=2)
    parser.add_argument("--output", type=Path, required=True)
    args_list = list(sys.argv[1:] if argv is None else argv)
    seen = set()
    for token in args_list:
        if isinstance(token, str) and token.startswith("--"):
            option = token.split("=", 1)[0]
            if option in seen:
                parser.error(f"duplicate option: {option}")
            seen.add(option)
    args = parser.parse_args(args_list)
    try:
        report = audit(args.capture, args.passes)
        payload = json.dumps(report, indent=2, allow_nan=False) + "\n"
        _publish(args.output, payload, args.capture)
    except (OSError, ValueError, RuntimeError) as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 2
    print(payload, end="")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
