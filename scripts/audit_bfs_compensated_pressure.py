"""Compensated pressure-operator replay on an *actual captured* CSR.

This is NOT a pressure solver for CFDX production, nor a replacement for
Rhie-Chow face-flux validation. It shows whether FP64 rounding of the stored
pressure correction explains a pressure residual floor, while preserving the
original matrix, RHS, tolerance, and positive/negative qualification gates.

The algebraic face balance is a symmetric M-matrix graph decomposition of
A*x. It is not an independent geometric FV face reconstruction.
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

if __package__:
    from .seed_bfs_pressure_from_capture import read_capture
else:
    from seed_bfs_pressure_from_capture import read_capture

# Canonical producer fingerprint form: lowercase hex without leading zeroes
# (``f"{fingerprint:x}"``), so 1..16 digits, never zero-padded to 16.
_CHECKSUM = re.compile(r"(?:0|[1-9a-f][0-9a-f]{0,15})\Z")


def _real_vector(value, label: str) -> np.ndarray:
    array = np.asarray(value)
    if array.ndim != 1 or array.dtype.kind not in "fiu" or not np.isfinite(array).all():
        raise ValueError(f"non-finite or malformed {label} in pressure audit")
    return array.astype(np.float64)


def _validate_csr(a) -> csr_matrix:
    """Reject malformed CSR before any scipy kernel can wrap or crash.

    A negative column index fed to scipy sparse arithmetic aborts the
    process (double free), so structure is checked on the raw arrays
    first. Only CSR is accepted: that is what ``read_capture`` produces
    and what every in-repo consumer passes.
    """
    if not isinstance(a, csr_matrix) or a.ndim != 2 or a.shape[0] != a.shape[1]:
        raise ValueError("pressure audit requires a square CSR matrix")
    n = a.shape[0]
    indptr = np.asarray(a.indptr)
    indices = np.asarray(a.indices)
    data = np.asarray(a.data)
    if (
        n < 1
        or indptr.shape != (n + 1,)
        or indptr.dtype.kind not in "iu"
        or indices.ndim != 1
        or indices.dtype.kind not in "iu"
        or indices.shape != data.shape
        or data.dtype.kind not in "fiu"
        or indptr[0] != 0
        or np.any(indptr[1:] < indptr[:-1])
        or indptr[-1] != data.size
        or np.any(indices < 0)
        or np.any(indices >= n)
        or not np.isfinite(data).all()
    ):
        raise ValueError("invalid CSR structure in pressure audit")
    return a


def _finite_float(value, label: str) -> float:
    result = float(value)
    if not math.isfinite(result):
        raise ValueError(f"non-finite {label} in pressure audit")
    return result


def compensated_residual(
    a: csr_matrix, b: np.ndarray, hi: np.ndarray, lo: np.ndarray
) -> tuple[np.ndarray, np.ndarray, bool]:
    """Compute b-A*(hi+lo) without forming a rounded hi+lo vector.

    Laplacian row differences and row sums are evaluated separately. A is
    symmetrical for the BFS pressure capture, but residual computation itself
    also supports non-symmetric matrices. No external scaling changes A or b.
    """
    a = _validate_csr(a)
    b = _real_vector(b, "right-hand side")
    hi = _real_vector(hi, "pressure high part")
    lo = _real_vector(lo, "pressure low part")
    n = b.size
    if a.shape != (n, n) or hi.shape != (n,) or lo.shape != (n,):
        raise ValueError("non-finite or mismatched pressure inputs")
    dtype = np.longdouble
    ad = a.data.astype(dtype)
    hh = hi.astype(dtype)
    ll = lo.astype(dtype)
    bb = b.astype(dtype)
    residual = np.empty(n, dtype=dtype)
    row_sums = np.zeros(n, dtype=dtype)
    for i in range(n):
        start, end = a.indptr[i : i + 2]
        indices = a.indices[start:end]
        coeff = ad[start:end]
        total = np.sum(coeff, dtype=dtype)
        row_sums[i] = total
        # Explicitly group diagonal cancellation before the small correction.
        value = np.sum(coeff * (hh[indices] - hh[i]), dtype=dtype)
        value += np.sum(coeff * (ll[indices] - ll[i]), dtype=dtype)
        value += total * hh[i] + total * ll[i]
        residual[i] = bb[i] - value
    if not (np.isfinite(residual).all() and np.isfinite(row_sums).all()):
        raise ValueError("non-finite compensated pressure residual")
    # Graph eligibility is judged on the canonical matrix so duplicate or
    # explicitly stored zero entries cannot fake or hide symmetry.
    canonical = a.tocsr(copy=True)
    canonical.sum_duplicates()
    canonical.eliminate_zeros()
    symmetric = (canonical - canonical.T).nnz == 0 and np.all(canonical.diagonal() > 0)
    if symmetric:
        off = canonical.copy()
        off.setdiag(0)
        off.eliminate_zeros()
        symmetric = np.all(off.data <= 0)
    return residual, row_sums, bool(symmetric)


def algebraic_face_balance(
    a: csr_matrix,
    b: np.ndarray,
    hi: np.ndarray,
    lo: np.ndarray,
    row_sums: np.ndarray,
) -> dict:
    """Independent CSR edge-flux decomposition, not geometric Rhie-Chow.

    For symmetric pressure Laplacians, the off-diagonal entries define
    equal-and-opposite internal face corrections. The row sums represent
    boundary pressure leakage; physical FV faces still need verification.
    """
    a = _validate_csr(a)
    b = _real_vector(b, "right-hand side")
    hi = _real_vector(hi, "pressure high part")
    lo = _real_vector(lo, "pressure low part")
    row_sums = np.asarray(row_sums)
    n = len(b)
    if (
        a.shape != (n, n)
        or hi.shape != (n,)
        or lo.shape != (n,)
        or row_sums.shape != (n,)
        or row_sums.dtype.kind not in "fiu"
        or not np.isfinite(row_sums).all()
    ):
        raise ValueError("non-finite or mismatched pressure inputs")
    divergence = np.zeros(n, dtype=np.longdouble)
    h = hi.astype(np.longdouble)
    l = lo.astype(np.longdouble)
    a_values = a.data.astype(np.longdouble)
    for i in range(n):
        for k in range(a.indptr[i], a.indptr[i + 1]):
            j = int(a.indices[k])
            if j <= i:
                continue
            face_flux = -a_values[k] * ((h[i] - h[j]) + (l[i] - l[j]))
            divergence[i] += face_flux
            divergence[j] -= face_flux
    internal_sum = np.sum(divergence, dtype=np.longdouble)
    sums = row_sums.astype(np.longdouble)
    for i in range(n):
        divergence[i] += sums[i] * h[i] + sums[i] * l[i]
    bb = b.astype(np.longdouble)
    norm_b = np.sqrt(np.sum(bb * bb, dtype=np.longdouble))
    if not norm_b or not np.isfinite(norm_b):
        raise ValueError("pressure face balance requires a nonzero RHS")
    defect = bb - divergence
    return {
        "algebraic_face_relative_residual": _finite_float(
            np.sqrt(np.sum(defect * defect, dtype=np.longdouble)) / norm_b,
            "algebraic face residual",
        ),
        "internal_face_flux_pair_global_sum": _finite_float(
            internal_sum, "internal face flux sum"
        ),
        "boundary_leakage_global_sum": _finite_float(
            np.sum(divergence, dtype=np.longdouble) - internal_sum,
            "boundary leakage sum",
        ),
        "rhs_global_sum": _finite_float(
            np.sum(bb, dtype=np.longdouble), "right-hand side sum"
        ),
    }


def two_sum_update(hi: np.ndarray, lo: np.ndarray, delta: np.ndarray) -> None:
    """In-place vectorized TwoSum, maintaining an FP64 high/low expansion."""
    if (
        not isinstance(hi, np.ndarray)
        or not isinstance(lo, np.ndarray)
        or hi.dtype != np.float64
        or lo.dtype != np.float64
        or hi.ndim != 1
        or lo.shape != hi.shape
        or not hi.flags.writeable
        or not lo.flags.writeable
        or np.shares_memory(hi, lo)
        or not np.isfinite(hi).all()
        or not np.isfinite(lo).all()
    ):
        raise ValueError("malformed compensated pressure expansion")
    delta = _real_vector(delta, "LU correction")
    if delta.shape != hi.shape:
        raise ValueError("non-finite or mismatched LU correction")
    s = hi + delta
    bb = s - hi
    err = (hi - (s - bb)) + (delta - bb)
    t = lo + err
    updated = s + t
    leftover = t - (updated - s)
    if not np.isfinite(updated).all() or not np.isfinite(leftover).all():
        raise ValueError("compensated pressure update overflow")
    hi[:], lo[:] = updated, leftover


def _check_parent(path: Path) -> Path:
    parent = path.absolute().parent
    for ancestor in (parent, *parent.parents):
        if ancestor.is_symlink():
            raise ValueError(f"output directory must not be a symlink: {ancestor}")
    parent.mkdir(parents=True, exist_ok=True)
    if not stat.S_ISDIR(parent.stat().st_mode):
        raise ValueError(f"output directory is not a directory: {parent}")
    return parent


def _publish(path: Path, payload: str, sources: tuple[Path, ...]) -> None:
    """Atomically publish *payload*, refusing symlink/alias outputs."""
    if path.is_symlink() or (path.exists() and not path.is_file()):
        raise ValueError(f"output must not be a symlink or special file: {path}")
    for source in sources:
        if path.exists() and source.exists() and os.path.samefile(path, source):
            raise ValueError("output must not alias an input or split file")
    parent = _check_parent(path)
    fd, temporary = tempfile.mkstemp(dir=parent, prefix=".compensated-pressure-")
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


def _publish_new(path: Path, payload: str) -> None:
    """Atomically create *path* exactly once, refusing any existing name.

    ``os.link`` fails if the destination name already exists in any form
    (regular file, symlink, FIFO, hardlink to the capture), so a split
    export can never overwrite or follow an existing path, and a failed
    write never leaves a partial split behind.
    """
    parent = _check_parent(path)
    fd, temporary = tempfile.mkstemp(dir=parent, prefix=".pressure-split-")
    try:
        with os.fdopen(fd, "w", encoding="ascii") as handle:
            handle.write(payload)
            handle.flush()
            os.fsync(handle.fileno())
        try:
            os.link(temporary, parent / path.name)
        except FileExistsError:
            raise FileExistsError("refusing to overwrite an existing split") from None
    finally:
        try:
            os.unlink(temporary)
        except OSError:
            pass


def inspect(
    a: csr_matrix,
    b: np.ndarray,
    *,
    tolerance: float = 1e-11,
    refinements: int = 2,
    split_output: Path | None = None,
    capture_checksum: str | None = None,
) -> dict:
    if (
        isinstance(tolerance, bool)
        or not isinstance(tolerance, (int, float))
        or not math.isfinite(tolerance)
        or tolerance <= 0.0
        or type(refinements) is not int
        or not 0 <= refinements <= 8
    ):
        raise ValueError("invalid pressure replay controls")
    if capture_checksum is not None and (
        not isinstance(capture_checksum, str)
        or not _CHECKSUM.fullmatch(capture_checksum)
    ):
        raise ValueError("capture checksum must be canonical lowercase hex")
    if np.finfo(np.longdouble).eps >= np.finfo(np.float64).eps:
        raise RuntimeError("extended precision is unavailable on this platform")
    a = _validate_csr(a).tocsr(copy=True)
    a.sum_duplicates()
    b = _real_vector(b, "right-hand side")
    if a.shape[0] != b.size:
        raise ValueError("invalid pressure CSR dimensions")
    # Norms in extended precision: a finite RHS near float64 max must not
    # be rejected (or reported) through an overflowing float64 norm.
    b_scale = np.sqrt(np.sum(b.astype(np.longdouble) ** 2, dtype=np.longdouble))
    if not b_scale or not np.isfinite(b_scale):
        raise ValueError("pressure replay requires a nonzero RHS")
    try:
        factor = splu(a.tocsc())
        hi = np.asarray(factor.solve(b), dtype=np.float64)
    except RuntimeError as exc:
        raise RuntimeError("pressure matrix is singular or not factorizable") from exc
    if hi.shape != b.shape or not np.isfinite(hi).all():
        raise ValueError("direct pressure solution contains non-finite entries")
    lo = np.zeros_like(hi)
    observations = []
    for iteration in range(refinements + 1):
        residual, row_sums, graph_eligible = compensated_residual(a, b, hi, lo)
        corrected = _finite_float(
            np.sqrt(np.sum(residual * residual, dtype=np.longdouble)) / b_scale,
            "compensated residual",
        )
        with np.errstate(over="ignore", invalid="ignore"):
            stored = b - a @ hi
        rounded = _finite_float(
            np.sqrt(np.sum(stored.astype(np.longdouble) ** 2, dtype=np.longdouble))
            / b_scale,
            "stored FP64 residual",
        )
        observations.append(
            {
                "iteration": iteration,
                "stored_fp64_relative_residual": rounded,
                "compensated_original_relative_residual": corrected,
                "compensated_algebraic_gate_passed": corrected <= tolerance,
                "stored_fp64_gate_passed": rounded <= tolerance,
            }
        )
        if iteration == refinements:
            break
        try:
            delta = factor.solve(np.asarray(residual, dtype=np.float64))
        except RuntimeError as exc:
            raise RuntimeError(
                "pressure matrix is singular or not factorizable"
            ) from exc
        two_sum_update(hi, lo, delta)
    original_residual, row_sums, graph_eligible = compensated_residual(a, b, hi, lo)
    balance = _finite_float(
        np.sqrt(np.sum(original_residual**2, dtype=np.longdouble)) / b_scale,
        "compensated balance",
    )
    face_audit = (
        algebraic_face_balance(a, b, hi, lo, row_sums) if graph_eligible else None
    )
    if split_output is not None:
        if not graph_eligible or balance > tolerance or not capture_checksum:
            raise ValueError("cannot export uncertified or unlinked pressure split")
        if not isinstance(split_output, (str, os.PathLike)):
            raise ValueError("split output must be a path")
        split_output = Path(split_output)
        lines = ["CFDX_PRESSURE_SPLIT_V1", f"{b.size} {capture_checksum}"]
        lines.extend(
            f"{float(high).hex()} {float(low).hex()}" for high, low in zip(hi, lo)
        )
        _publish_new(split_output, "\n".join(lines) + "\n")
    row_abs = np.zeros(a.shape[0], dtype=np.longdouble)
    np.add.at(
        row_abs,
        np.repeat(np.arange(a.shape[0]), np.diff(a.indptr)),
        np.abs(a.data.astype(np.longdouble)),
    )
    return {
        "schema": "cfdx-bfs-pressure-compensated-audit/v1",
        "status": "ALGEBRAIC_REPLAY_ONLY_NOT_FV_QUALIFIED",
        "n": int(a.shape[0]),
        "nnz": int(a.nnz),
        "original_tolerance_unchanged": float(tolerance),
        "longdouble_machine_epsilon": float(np.finfo(np.longdouble).eps),
        "pressure_operator_symmetric_m_matrix": graph_eligible,
        "boundary_row_sum_nonzero_count": int(
            np.count_nonzero(abs(row_sums) > 1e-13 * row_abs)
        ),
        "algebraic_compensated_balance_relative": balance,
        "algebraic_face_audit": face_audit,
        "compensated_split_written": str(split_output) if split_output else None,
        "observations": observations,
        "final_split_low_norm": _finite_float(
            np.sqrt(np.sum(lo.astype(np.longdouble) ** 2, dtype=np.longdouble)),
            "split low norm",
        ),
        "final_split_high_norm": _finite_float(
            np.sqrt(np.sum(hi.astype(np.longdouble) ** 2, dtype=np.longdouble)),
            "split high norm",
        ),
        "original_fp64_pressure_gate_passed": observations[-1][
            "stored_fp64_gate_passed"
        ],
        "physical_face_flux_certified": False,
        "sst_yplus_cf_reattachment_certified": False,
        "accept_as_production_pressure_correction": False,
    }


def _refinements_arg(token: str) -> int:
    if len(token) != 1 or token not in "012345678":
        raise argparse.ArgumentTypeError(
            "refinements must be a canonical integer in [0,8]"
        )
    return int(token)


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    parser.add_argument("--capture", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--refinements", type=_refinements_arg, default=2)
    parser.add_argument(
        "--split-output",
        type=Path,
        help="optional export of high/low FP64 correction for C++ audit",
    )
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
        # Refuse aliasing outputs before any side effect: the report must
        # not destroy the capture or the split it certifies.
        if args.split_output is not None and (
            args.output.absolute() == args.split_output.absolute()
        ):
            raise ValueError("output must not alias the split output")
        if args.output.is_symlink() or (
            args.output.exists() and not args.output.is_file()
        ):
            raise ValueError(
                f"output must not be a symlink or special file: {args.output}"
            )
        if (
            args.output.exists()
            and args.capture.exists()
            and os.path.samefile(args.output, args.capture)
        ):
            raise ValueError("output must not alias the input capture")
        matrix, rhs, meta = read_capture(args.capture)
        report = inspect(
            matrix,
            rhs,
            tolerance=meta["target_tolerance"],
            refinements=args.refinements,
            split_output=args.split_output,
            # Checksum and hash of exactly the bytes read_capture parsed,
            # never a re-read of a possibly swapped capture file. The
            # producer footer is unpadded hex and may be under 16 digits.
            capture_checksum=meta["checksum"],
        )
        report["capture_sha256"] = meta["capture_sha256"]
        payload = json.dumps(report, indent=2, allow_nan=False) + "\n"
        sources = (args.capture,) + (
            (args.split_output,) if args.split_output is not None else ()
        )
        _publish(args.output, payload, sources)
    except (OSError, ValueError, RuntimeError) as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 2
    print(
        json.dumps(
            {
                "status": report["status"],
                "observations": report["observations"],
                "physical_face_flux_certified": False,
            },
            allow_nan=False,
        )
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
