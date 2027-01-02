"""Fail-closed two-sided nullspace and compatible RHS audit of a *captured* CFDX Fp.

Uses LAPACK SVD on a bounded-size CFP01 capture, never modifies a production
matrix/RHS and never promotes a PCD or physical convergence certificate.
No implicit pseudo-inverse is installed into the C++ Schur preconditioner.
For large sparse systems use a separately certified scalable deflation basis.

Inputs are read once as bounded regular files (a FIFO, directory or oversized
capture is refused without blocking), certification thresholds cannot be
weakened by the caller, and a basis is exported only for a certified
nullspace, bound to the exact capture bytes that were analyzed. Outputs are
created exclusively: an existing file, a symlink, the capture or this script
is never overwritten.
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
from pathlib import Path

import numpy as np
from scipy.sparse import csr_matrix

_MAX_ROWS = 1024
_MAX_PATH_CHARS = 4096
_MIN_GAP = 1e3
_SHA256_TOKEN = re.compile(r"[0-9a-f]{64}")
_INT_TOKEN = re.compile(r"-?(?:0|[1-9][0-9]*)")


class CertificateError(ValueError):
    pass


def _checked_path(path: object) -> str:
    if isinstance(path, (str, os.PathLike)):
        text = os.fspath(path)
        if type(text) is not str:
            raise CertificateError("path must be a text path")
    else:
        raise CertificateError("path must be a text path")
    if not text or len(text) > _MAX_PATH_CHARS or "\x00" in text:
        raise CertificateError("path must be a bounded non-empty path")
    if any(ord(char) < 0x20 or ord(char) == 0x7F for char in text):
        raise CertificateError("path must not contain control characters")
    return text


def _checked_max_rows(max_rows: object) -> int:
    if type(max_rows) is not int or not 1 <= max_rows <= _MAX_ROWS:
        raise CertificateError(
            f"max_rows must be an integer within 1..{_MAX_ROWS}; "
            "dense SVD limit exceeded"
        )
    return max_rows


def _checked_rank_rtol(rank_rtol: object) -> float:
    if type(rank_rtol) not in (int, float):
        raise CertificateError("invalid numerical rank threshold")
    value = float(rank_rtol)
    if not (math.isfinite(value) and 0 < value < 1e-6):
        raise CertificateError("invalid numerical rank threshold")
    return value


def _checked_min_gap(min_gap: object) -> float:
    # The gap gate is part of the certificate: callers may only tighten it.
    if type(min_gap) not in (int, float):
        raise CertificateError("invalid spectral gap threshold")
    value = float(min_gap)
    if not (math.isfinite(value) and value >= _MIN_GAP):
        raise CertificateError(
            f"spectral gap threshold must be finite and at least {_MIN_GAP:g}"
        )
    return value


def _capture_cap(max_rows: int) -> int:
    # Largest producer capture admitted by the dimension contract:
    # n <= max_rows and nnz <= 32*n.
    nnz = 32 * max_rows
    return 24 + 4 * (max_rows + 1 + nnz) + 8 * (nnz + 2 * max_rows)


def _read_bounded(path: str, cap: int) -> bytes:
    """Read one bounded regular file once, never blocking on a FIFO."""
    flags = os.O_RDONLY | getattr(os, "O_NONBLOCK", 0)
    try:
        fd = os.open(path, flags)
    except OSError as exc:
        raise CertificateError(
            f"cannot open capture {path}: {exc.strerror or exc}"
        ) from None
    try:
        info = os.fstat(fd)
        if not stat.S_ISREG(info.st_mode):
            raise CertificateError(f"capture {path} is not a regular file")
        if info.st_size > cap:
            raise CertificateError(f"capture {path} exceeds the {cap}-byte cap")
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
            raise CertificateError(f"capture {path} exceeds the {cap}-byte cap")
        return data
    except OSError as exc:
        raise CertificateError(
            f"cannot read capture {path}: {exc.strerror or exc}"
        ) from None
    finally:
        os.close(fd)


def _parse_capture(raw: bytes, max_rows: int):
    if len(raw) < 24 or raw[:8] != b"CFDXFP01":
        raise CertificateError("invalid CFP01 magic or truncated header")
    n, nnz = struct.unpack_from("<QQ", raw, 8)
    if not 1 <= n <= max_rows or not n <= nnz <= 32 * n:
        raise CertificateError(
            "invalid/unsupported CSR dimensions; dense SVD limit exceeded"
        )
    expected = 24 + 4 * (n + 1 + nnz) + 8 * (nnz + 2 * n)
    if len(raw) != expected:
        raise CertificateError("CFP01 payload size mismatch or trailing bytes")
    pos = 24

    def get(dtype, count):
        nonlocal pos
        arr = np.frombuffer(raw, dtype=dtype, count=count, offset=pos).copy()
        pos += np.dtype(dtype).itemsize * count
        return arr

    rows = get("<u4", n + 1)
    cols = get("<u4", nnz)
    vals = get("<f8", nnz)
    rhs = get("<f8", n)
    initial = get("<f8", n)
    if (
        rows[0] != 0
        or rows[-1] != nnz
        or np.any(rows[1:] < rows[:-1])
        or np.any(cols >= n)
    ):
        raise CertificateError("invalid CSR offsets or columns")
    if not (
        np.isfinite(vals).all()
        and np.isfinite(rhs).all()
        and np.isfinite(initial).all()
    ):
        raise CertificateError("nonfinite operator or vectors")
    for row in range(n):
        segment = cols[rows[row] : rows[row + 1]]
        if len(segment) and np.any(segment[1:] <= segment[:-1]):
            raise CertificateError("CSR columns must be strictly sorted and unique")
    matrix = csr_matrix((vals, cols, rows), shape=(n, n))
    with np.errstate(over="ignore", invalid="ignore"):
        rhs_norm = float(np.linalg.norm(rhs))
    if not math.isfinite(rhs_norm):
        raise CertificateError("nonfinite RHS norm (overflow)")
    return matrix, rhs, initial, hashlib.sha256(raw).hexdigest()


def read_capture(path: Path, max_rows: int = 1024):
    max_rows = _checked_max_rows(max_rows)
    raw = _read_bounded(_checked_path(path), _capture_cap(max_rows))
    return _parse_capture(raw, max_rows)


def _svd(dense: np.ndarray):
    try:
        with np.errstate(over="ignore", invalid="ignore", divide="ignore"):
            u, s, vt = np.linalg.svd(dense, full_matrices=False)
    except np.linalg.LinAlgError as exc:
        raise CertificateError(f"SVD failed: {exc}") from None
    if not np.isfinite(s).all():
        raise CertificateError("nonfinite singular values (overflow)")
    return u, s, vt


def analyze(
    path: Path, *, max_rows: int = 1024, rank_rtol: float = 1e-12, min_gap: float = 1e3
) -> dict:
    rank_rtol = _checked_rank_rtol(rank_rtol)
    min_gap = _checked_min_gap(min_gap)
    A, b, _initial, sha256 = read_capture(path, max_rows)
    dense = A.toarray()
    u, s, vt = _svd(dense)
    spectral = float(s[0])
    with np.errstate(over="ignore", invalid="ignore", divide="ignore"):
        fro = float(np.linalg.norm(dense))
        if spectral == 0 or fro == 0:
            raise CertificateError(
                "zero Fp matrix is not a certified pressure operator"
            )
        if not math.isfinite(fro):
            raise CertificateError("nonfinite Frobenius norm (overflow)")
        threshold = rank_rtol * spectral
        resolved = s > threshold
        rank = int(np.count_nonzero(resolved))
        nullity = len(b) - rank
        if nullity:
            gap = (
                float(s[rank - 1] / max(s[rank], np.finfo(float).tiny)) if rank else 0.0
            )
        else:
            gap = math.inf
        right = vt[~resolved].T
        left = u[:, ~resolved]
        right_defect = float(np.linalg.norm(dense @ right) / fro)
        left_defect = float(np.linalg.norm(dense.T @ left) / fro)
        # SVD explicitly supplies an orthonormal basis on BOTH sides. Its left
        # projection is the lower bound on ||Ax-b|| for an exact singular system.
        bnorm = float(np.linalg.norm(b))
        incompatible = left @ (left.T @ b)
        compatible_rhs = b - incompatible
        min_residual = float(np.linalg.norm(incompatible))
        # Construct the minimum-norm *compatible* pseudoinverse only for EVIDENCE.
        coeff = (u[:, resolved].T @ compatible_rhs) / s[resolved]
        x = vt[resolved].T @ coeff
        projected_true = float(np.linalg.norm(dense @ x - compatible_rhs))
        original_true = float(np.linalg.norm(dense @ x - b))
        right_orthogonality = float(np.linalg.norm(right.T @ x))
        projected_rhs_l2 = float(np.linalg.norm(compatible_rhs))
        projected_solution_l2 = float(np.linalg.norm(x))
    metrics = (
        right_defect,
        left_defect,
        bnorm,
        min_residual,
        projected_rhs_l2,
        projected_solution_l2,
        projected_true,
        original_true,
        right_orthogonality,
    )
    if not all(math.isfinite(value) for value in metrics) or not np.isfinite(x).all():
        raise CertificateError("nonfinite audit metric (overflow)")
    numerical_basis_certified = (
        rank > 0
        and gap >= min_gap
        and right_defect <= 1e-12
        and left_defect <= 1e-12
        and projected_true <= 1e-8 * max(1.0, bnorm)
        and np.isfinite(x).all()
    )
    return {
        "schema": "cfdx-pcd-fp-bisided-nullspace/v13",
        "capture_sha256": sha256,
        "matrix": {
            "rows": len(b),
            "nnz": A.nnz,
            "frobenius_norm": fro,
            "spectral_norm": spectral,
            "numerical_rank": rank,
            "numerical_nullity_left": nullity,
            "numerical_nullity_right": nullity,
            "smallest_nonzero_singular": float(s[rank - 1]) if rank else 0.0,
            "largest_null_singular": float(s[rank]) if nullity else 0.0,
            "spectral_gap": gap if math.isfinite(gap) else None,
        },
        "rank_relative_tolerance": rank_rtol,
        "left_null_transpose_residual_over_frobenius": left_defect,
        "right_null_residual_over_frobenius": right_defect,
        "rhs_l2": bnorm,
        "incompatible_rhs_component_l2": min_residual,
        "incompatible_rhs_relative": min_residual / bnorm if bnorm else 0.0,
        "projected_rhs_l2": projected_rhs_l2,
        "projected_solution_l2": projected_solution_l2,
        "projected_true_residual_l2": projected_true,
        "projected_true_residual_relative_rhs": projected_true / bnorm
        if bnorm
        else 0.0,
        "original_true_residual_l2": original_true,
        "original_true_residual_relative_rhs": original_true / bnorm if bnorm else 0.0,
        "right_gauge_orthogonality": right_orthogonality,
        "numerical_basis_certified": bool(numerical_basis_certified),
        "original_rhs_compatible_at_1e-8": bool(
            numerical_basis_certified and min_residual <= 1e-8 * bnorm
        ),
        "physical_convergence": False,
        "notice": "No physical FV equation or PCD operator modified; SVD is a bounded-size diagnostic",
    }


def _precheck_output(path: str, protected: tuple[str, ...]) -> None:
    resolved = os.path.realpath(path)
    for other in protected:
        if resolved == os.path.realpath(other):
            raise CertificateError(
                "output would overwrite an input, another output or the script"
            )
    if os.path.lexists(path):
        raise CertificateError(
            f"output {path} already exists; refusing to overwrite it"
        )


def _write_exclusive(path: str, data: bytes, protected: tuple[str, ...]) -> None:
    _precheck_output(path, protected)
    parent = os.path.dirname(os.path.abspath(path))
    try:
        os.makedirs(parent, exist_ok=True)
    except OSError as exc:
        raise CertificateError(
            f"cannot create output directory {parent}: {exc.strerror or exc}"
        ) from None
    flags = os.O_WRONLY | os.O_CREAT | os.O_EXCL | getattr(os, "O_NOFOLLOW", 0)
    try:
        fd = os.open(path, flags, 0o644)
    except OSError as exc:
        raise CertificateError(
            f"cannot create output {path}: {exc.strerror or exc}"
        ) from None
    try:
        with os.fdopen(fd, "wb") as stream:
            stream.write(data)
            stream.flush()
            os.fsync(stream.fileno())
    except BaseException:
        try:
            os.unlink(path)
        except OSError:
            pass
        raise


def export_basis(
    path: Path,
    output: Path,
    *,
    max_rows: int = 1024,
    expected_sha256: str | None = None,
) -> None:
    """Portable little-endian CFPB13; C++ rechecks Fp against its exact CSR.

    Only a certified nullspace is exported (nonzero operator, rank > 0,
    nullity 1..8, spectral gap >= 1e3, both defects <= 1e-12), bound to the
    capture bytes read here; ``expected_sha256`` additionally pins those
    bytes to a previously analyzed capture. The output is created
    exclusively and never overwrites an existing file or the capture.
    """
    capture = _checked_path(path)
    destination = _checked_path(output)
    protected = (capture, __file__)
    _precheck_output(destination, protected)
    if expected_sha256 is not None and (
        type(expected_sha256) is not str or not _SHA256_TOKEN.fullmatch(expected_sha256)
    ):
        raise CertificateError("invalid expected capture sha256")
    A, _, _, sha256 = read_capture(capture, max_rows)
    if expected_sha256 is not None and sha256 != expected_sha256:
        raise CertificateError(
            "capture sha256 changed since analysis; refusing to export"
        )
    dense = A.toarray()
    u, singular, vt = _svd(dense)
    with np.errstate(over="ignore", invalid="ignore", divide="ignore"):
        fro = float(np.linalg.norm(dense))
    if singular[0] == 0 or fro == 0 or not math.isfinite(fro):
        raise CertificateError(
            "basis export requires a certified nonempty small nullspace"
        )
    rank = int(np.count_nonzero(singular > 1e-12 * singular[0]))
    nullity = len(singular) - rank
    if not (rank > 0 and 1 <= nullity <= 8):
        raise CertificateError(
            "basis export requires a certified nonempty small nullspace"
        )
    gap = float(singular[rank - 1] / max(singular[rank], np.finfo(float).tiny))
    with np.errstate(over="ignore", invalid="ignore", divide="ignore"):
        left_defect = float(np.linalg.norm(dense.T @ u[:, rank:]) / fro)
        right_defect = float(np.linalg.norm(dense @ vt[rank:, :].T) / fro)
    if not (
        gap >= _MIN_GAP
        and math.isfinite(left_defect)
        and math.isfinite(right_defect)
        and left_defect <= 1e-12
        and right_defect <= 1e-12
    ):
        raise CertificateError(
            "basis export requires a certified nonempty small nullspace"
        )
    rows = A.indptr.astype("<u4").tobytes()
    cols = A.indices.astype("<u4").tobytes()
    values = A.data.astype("<f8").tobytes()
    h = 14695981039346656037
    for byte in struct.pack("<QQ", A.shape[0], A.nnz) + rows + cols + values:
        h = ((h ^ byte) * 1099511628211) & ((1 << 64) - 1)
    payload = b"CFDXNB13" + struct.pack("<QQQ", A.shape[0], nullity, h)
    for basis in (u[:, rank:], vt[rank:, :].T):
        for column in range(nullity):
            payload += np.asarray(basis[:, column], dtype="<f8").tobytes()
    _write_exclusive(destination, payload, protected)


def _cli_int(token: str) -> int:
    if not _INT_TOKEN.fullmatch(token):
        raise argparse.ArgumentTypeError(f"invalid integer: {token!r}")
    return int(token)


_OPTIONS = (
    "--capture",
    "--output",
    "--max-rows",
    "--basis-output",
    "--require-compatible",
)


def main(argv=None) -> int:
    if argv is not None and (
        type(argv) not in (list, tuple) or any(type(item) is not str for item in argv)
    ):
        print(
            "PCD_FP_BISIDED_V13_ERROR: argv must be a list of strings",
            file=sys.stderr,
        )
        return 2
    if argv is not None:
        seen: set[str] = set()
        for token in argv:
            if token == "--":
                break
            name = token.split("=", 1)[0]
            if name in _OPTIONS:
                if name in seen:
                    print(
                        f"PCD_FP_BISIDED_V13_ERROR: duplicate option {name}",
                        file=sys.stderr,
                    )
                    return 2
                seen.add(name)
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    parser.add_argument("--capture", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--max-rows", type=_cli_int, default=1024)
    parser.add_argument(
        "--basis-output",
        help="export certified two-sided basis tied to current CSR",
    )
    parser.add_argument(
        "--require-compatible",
        action="store_true",
        help="fail when original Fp rhs cannot satisfy 1e-8",
    )
    try:
        args = parser.parse_args(argv)
    except SystemExit as exc:
        return exc.code if type(exc.code) is int else 2
    try:
        capture = _checked_path(args.capture)
        output = _checked_path(args.output)
        basis_output = _checked_path(args.basis_output) if args.basis_output else None
        # Refuse destructive/distinctness violations before writing anything.
        _precheck_output(output, (capture, __file__))
        if basis_output is not None:
            _precheck_output(basis_output, (capture, output, __file__))
        report = analyze(capture, max_rows=args.max_rows)
        _write_exclusive(
            output,
            (json.dumps(report, indent=2, allow_nan=False) + "\n").encode("utf-8"),
            (capture, __file__),
        )
        print(
            f"PCD_FP_BISIDED_V13 nullity={report['matrix']['numerical_nullity_left']} "
            f"rhs_incompatible={report['incompatible_rhs_relative']:.12g} "
            f"projected_residual={report['projected_true_residual_relative_rhs']:.12g} "
            f"certified={int(report['numerical_basis_certified'])} "
            "physical_qualified=0"
        )
        if not report["numerical_basis_certified"]:
            return 2
        if basis_output is not None:
            export_basis(
                capture,
                basis_output,
                max_rows=args.max_rows,
                expected_sha256=report["capture_sha256"],
            )
        if args.require_compatible and not report["original_rhs_compatible_at_1e-8"]:
            return 3
        return 0
    except (CertificateError, OSError, ValueError, TypeError) as exc:
        print(f"PCD_FP_BISIDED_V13_ERROR: {exc}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
