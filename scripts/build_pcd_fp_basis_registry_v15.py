"""Build a fail-closed coefficient-keyed Fp nullspace registry from CFP01 captures.

The basis is a PRECOMPUTED research input to the C++ PCD preconditioner.
No solver tolerance, full coupled matrix, or physical acceptance rule is changed.
For large Fp captures, this bounded dense-SVD backend refuses the request;
no guessed modes or stale basis files are used. A sparse certified backend
would be required for production-scale matrices.

Every capture is read and certified before anything is written, so a failed
build leaves no partial registry behind. Certification thresholds cannot be
weakened by the caller, matrices must be canonical square CSR (a mutated CSR
is refused before any dense conversion), and existing registry entries are
never overwritten: an identical basis is kept, a different one, a symlink, a
FIFO or a manifest that would clobber a capture is a hard refusal. The
manifest itself is replaced atomically, and only when it is a plain regular
file (or absent).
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
from certify_pcd_fp_bi_nullspace_v13 import CertificateError, read_capture
from scipy.sparse import csr_matrix

_MAX_ROWS = 1024
_MAX_CAPTURES = 1024
_MAX_PATH_CHARS = 4096
_MIN_GAP = 1e3
_INT_TOKEN = re.compile(r"[0-9]+")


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


def _checked_csr(matrix: object) -> tuple[int, np.ndarray, np.ndarray, np.ndarray]:
    """Validate canonical square CSR before any dense conversion.

    scipy trusts the indptr/indices/data arrays it is handed: mutated arrays
    can segfault inside ``toarray()``, and complex data would be silently
    truncated to its real part in the fingerprint. Refuse anything that is
    not exactly the canonical CSR the CFP01 producer and the C++ consumer
    exchange. Returns (n, indptr, indices, data) with data as float64.
    """
    if type(matrix) is not csr_matrix:
        raise CertificateError("Fp matrix must be a scipy csr_matrix")
    shape = matrix.shape
    if (
        type(shape) is not tuple
        or len(shape) != 2
        or any(type(dim) is not int for dim in shape)
        or shape[0] != shape[1]
        or not 1 <= shape[0] <= _MAX_ROWS
    ):
        raise CertificateError(
            f"Fp matrix must be square within 1..{_MAX_ROWS} rows; "
            "dense SVD limit exceeded"
        )
    n = shape[0]
    indptr, indices, data = matrix.indptr, matrix.indices, matrix.data
    for name, array in (("indptr", indptr), ("indices", indices), ("data", data)):
        if not isinstance(array, np.ndarray) or array.ndim != 1:
            raise CertificateError(f"Fp CSR {name} must be a 1-D array")
    if indptr.dtype.kind not in "iu" or indices.dtype.kind not in "iu":
        raise CertificateError("Fp CSR indptr/indices must be integers")
    if data.dtype.kind not in "fiu":
        raise CertificateError("Fp CSR data must be real numeric")
    if len(indptr) != n + 1 or len(indices) != len(data):
        raise CertificateError("Fp CSR array lengths are inconsistent")
    offsets = [int(value) for value in indptr.tolist()]
    columns = [int(value) for value in indices.tolist()]
    if (
        offsets[0] != 0
        or offsets[-1] != len(columns)
        or any(offsets[row + 1] < offsets[row] for row in range(n))
    ):
        raise CertificateError("Fp CSR indptr is not a valid row partition")
    for row in range(n):
        segment = columns[offsets[row] : offsets[row + 1]]
        if any(column < 0 or column >= n for column in segment) or any(
            segment[i + 1] <= segment[i] for i in range(len(segment) - 1)
        ):
            raise CertificateError(
                "Fp CSR columns must be in range, strictly sorted and unique"
            )
    with np.errstate(over="ignore", invalid="ignore"):
        values = data.astype("<f8")
    if not np.isfinite(values).all():
        raise CertificateError("nonfinite Fp operator")
    return n, indptr, indices, values


def fnv64_matrix(matrix) -> int:
    n, indptr, indices, data = _checked_csr(matrix)
    payload = (
        struct.pack("<QQ", n, len(data))
        + indptr.astype("<u4").tobytes()
        + indices.astype("<u4").tobytes()
        + data.tobytes()
    )
    value = 14695981039346656037
    for byte in payload:
        value = ((value ^ byte) * 1099511628211) & ((1 << 64) - 1)
    return value


def certify_and_encode(matrix, *, rank_rtol=1e-12, min_gap=1e3):
    rank_rtol = _checked_rank_rtol(rank_rtol)
    min_gap = _checked_min_gap(min_gap)
    n, _, _, _ = _checked_csr(matrix)
    dense = np.asarray(matrix.toarray(), dtype=np.float64)
    try:
        with np.errstate(over="ignore", invalid="ignore", divide="ignore"):
            u, singular, vt = np.linalg.svd(dense, full_matrices=False)
    except np.linalg.LinAlgError as exc:
        raise CertificateError(f"SVD failed: {exc}") from None
    if (
        singular.size == 0
        or not singular[0] > 0
        or not np.isfinite(singular).all()
        or not np.isfinite(u).all()
        or not np.isfinite(vt).all()
    ):
        raise CertificateError("zero/nonfinite Fp spectrum")
    rank = int(np.count_nonzero(singular > rank_rtol * singular[0]))
    nullity = len(singular) - rank
    if not (rank > 0 and 1 <= nullity <= 8):
        raise CertificateError(
            "Fp nullspace dimension not in supported certified range 1..8"
        )
    with np.errstate(over="ignore", invalid="ignore", divide="ignore"):
        gap = float(singular[rank - 1] / max(singular[rank], np.finfo(float).tiny))
        fro = float(np.linalg.norm(dense))
        left = u[:, rank:]
        right = vt[rank:, :].T
        left_error = float(np.linalg.norm(dense.T @ left) / fro)
        right_error = float(np.linalg.norm(dense @ right) / fro)
    if not math.isfinite(fro) or fro == 0:
        raise CertificateError("nonfinite Frobenius norm (overflow)")
    if not (
        gap >= min_gap
        and math.isfinite(left_error)
        and math.isfinite(right_error)
        and left_error <= 1e-12
        and right_error <= 1e-12
    ):
        raise CertificateError(
            "Fp singular directions insufficiently separated/certified"
        )
    fingerprint = fnv64_matrix(matrix)
    header = b"CFDXNB13" + struct.pack("<QQQ", n, nullity, fingerprint)
    content = header
    for basis in (left, right):
        for col in range(nullity):
            content += np.asarray(basis[:, col], dtype="<f8").tobytes()
    return content, {
        "hash": f"{fingerprint:016x}",
        "modes": nullity,
        # An exactly-zero null singular value makes the gap overflow to inf;
        # report it as null (as the v13 certificate does) so the manifest
        # stays strict JSON instead of failing after the basis was written.
        "spectral_gap": gap if math.isfinite(gap) else None,
        "left_defect": left_error,
        "right_defect": right_error,
    }


def _read_existing_basis(path: str, payload: bytes) -> bool:
    """True when an identical basis is already registered at ``path``.

    Anything else already there (different bytes, symlink, FIFO, directory,
    oversized file) is refused without blocking or unbounded reads.
    """
    try:
        info = os.lstat(path)
    except FileNotFoundError:
        return False
    except OSError as exc:
        raise CertificateError(
            f"cannot inspect registry entry {path}: {exc.strerror or exc}"
        ) from None
    if not stat.S_ISREG(info.st_mode):
        raise CertificateError(f"registry entry {path} is not a regular file")
    if info.st_size != len(payload):
        raise CertificateError("existing numeric-matrix key has different basis bytes")
    flags = os.O_RDONLY | getattr(os, "O_NONBLOCK", 0) | getattr(os, "O_NOFOLLOW", 0)
    try:
        fd = os.open(path, flags)
    except OSError as exc:
        raise CertificateError(
            f"cannot open registry entry {path}: {exc.strerror or exc}"
        ) from None
    try:
        chunks = []
        remaining = len(payload) + 1
        while remaining > 0:
            chunk = os.read(fd, remaining)
            if not chunk:
                break
            chunks.append(chunk)
            remaining -= len(chunk)
    except OSError as exc:
        raise CertificateError(
            f"cannot read registry entry {path}: {exc.strerror or exc}"
        ) from None
    finally:
        os.close(fd)
    if b"".join(chunks) != payload:
        # SVD signs may differ; do not silently overwrite an existing
        # certificate. A human can explicitly rebuild a fresh directory.
        raise CertificateError("existing numeric-matrix key has different basis bytes")
    return True


def _check_manifest_target(path: str) -> None:
    """The manifest may only replace a plain regular file (or be created)."""
    try:
        info = os.lstat(path)
    except FileNotFoundError:
        return
    except OSError as exc:
        raise CertificateError(
            f"cannot inspect manifest {path}: {exc.strerror or exc}"
        ) from None
    if not stat.S_ISREG(info.st_mode):
        raise CertificateError(f"manifest {path} is not a regular file")


def _write_new_file(directory: str, destination: str, payload: bytes) -> None:
    """Create ``destination`` exclusively via a temp file in ``directory``."""
    flags = os.O_WRONLY | os.O_CREAT | os.O_EXCL | getattr(os, "O_NOFOLLOW", 0)
    temporary = None
    for attempt in range(100):
        candidate = os.path.join(directory, f".cfpb-{os.getpid()}-{attempt}.tmp")
        try:
            fd = os.open(candidate, flags, 0o644)
        except FileExistsError:
            continue
        except OSError as exc:
            raise CertificateError(
                f"cannot create registry entry {destination}: {exc.strerror or exc}"
            ) from None
        temporary = candidate
        break
    if temporary is None:
        raise CertificateError(
            f"cannot create registry entry {destination}: no free temp name"
        )
    try:
        with os.fdopen(fd, "wb") as stream:
            stream.write(payload)
            stream.flush()
            os.fsync(stream.fileno())
        # link() fails rather than overwriting if the destination appeared
        # since the pre-check; the temp name is then removed.
        os.link(temporary, destination)
    except OSError as exc:
        raise CertificateError(
            f"cannot create registry entry {destination}: {exc.strerror or exc}"
        ) from None
    finally:
        try:
            os.unlink(temporary)
        except OSError:
            pass


def _replace_manifest(directory: str, manifest: str, payload: bytes) -> None:
    flags = os.O_WRONLY | os.O_CREAT | os.O_EXCL | getattr(os, "O_NOFOLLOW", 0)
    temporary = None
    for attempt in range(100):
        candidate = os.path.join(directory, f".manifest-{os.getpid()}-{attempt}.tmp")
        try:
            fd = os.open(candidate, flags, 0o644)
        except FileExistsError:
            continue
        except OSError as exc:
            raise CertificateError(
                f"cannot write manifest {manifest}: {exc.strerror or exc}"
            ) from None
        temporary = candidate
        break
    if temporary is None:
        raise CertificateError(f"cannot write manifest {manifest}: no free temp name")
    try:
        with os.fdopen(fd, "wb") as stream:
            stream.write(payload)
            stream.flush()
            os.fsync(stream.fileno())
        # replace() swaps the directory entry itself, never following a
        # symlink that may have appeared since the pre-check.
        os.replace(temporary, manifest)
    except OSError as exc:
        raise CertificateError(
            f"cannot write manifest {manifest}: {exc.strerror or exc}"
        ) from None
    finally:
        try:
            os.unlink(temporary)
        except OSError:
            pass


def build_registry(captures: list[Path], directory: Path, max_rows: int = 1024) -> dict:
    max_rows = _checked_max_rows(max_rows)
    if type(captures) not in (list, tuple) or not 1 <= len(captures) <= _MAX_CAPTURES:
        raise CertificateError(
            f"captures must be a list of 1..{_MAX_CAPTURES} Fp capture paths"
        )
    capture_paths = [_checked_path(capture) for capture in captures]
    directory_path = _checked_path(directory)
    # Read and certify everything before touching the registry directory, so
    # a refused capture leaves no partial registry (and no stale manifest
    # silently describing a different set of bases).
    entries = []
    records = []
    seen: dict[str, bytes] = {}
    for capture in capture_paths:
        # Every capture is independently checked, never treated as a reusable matrix
        # merely because it has the same nonzero pattern.
        matrix, _, _, source_hash = read_capture(capture, max_rows=max_rows)
        payload, certificate = certify_and_encode(matrix)
        previous = seen.setdefault(certificate["hash"], payload)
        if previous != payload:
            raise CertificateError(
                "existing numeric-matrix key has different basis bytes"
            )
        entries.append((certificate["hash"], payload))
        records.append(
            {
                "source": capture,
                "capture_sha256": source_hash,
                "basis_sha256": hashlib.sha256(payload).hexdigest(),
                **certificate,
            }
        )
    report = {
        "schema": "cfdx-fp-basis-registry/v15",
        "selection": "exact coefficient FNV64, C++ rechecks entire CSR and both nullspaces",
        "stale_fallback": False,
        "physical_convergence": False,
        "dense_svd_max_rows": max_rows,
        "records": records,
    }
    manifest_payload = (json.dumps(report, indent=2, allow_nan=False) + "\n").encode(
        "utf-8"
    )
    try:
        os.makedirs(directory_path, exist_ok=True)
    except OSError as exc:
        raise CertificateError(
            f"cannot create registry directory {directory_path}: {exc.strerror or exc}"
        ) from None
    if not os.path.isdir(directory_path):
        raise CertificateError(f"registry {directory_path} is not a directory")
    manifest = os.path.join(directory_path, "manifest.json")
    destinations = {
        key: os.path.join(directory_path, key + ".cfpb") for key, _ in entries
    }
    protected = {os.path.realpath(path) for path in capture_paths}
    protected.add(os.path.realpath(__file__))
    for target in [manifest, *destinations.values()]:
        if os.path.realpath(target) in protected:
            raise CertificateError(
                "registry output would overwrite a capture or this script"
            )
    _check_manifest_target(manifest)
    pending = []
    for key, payload in entries:
        destination = destinations[key]
        if destination in [item[0] for item in pending]:
            continue
        if not _read_existing_basis(destination, payload):
            pending.append((destination, payload))
    for destination, payload in pending:
        _write_new_file(directory_path, destination, payload)
    _replace_manifest(directory_path, manifest, manifest_payload)
    return report


def _cli_int(token: str) -> int:
    if not _INT_TOKEN.fullmatch(token):
        raise argparse.ArgumentTypeError(f"invalid integer: {token!r}")
    return int(token)


_OPTIONS = ("--capture", "--directory", "--max-rows")


def main(argv=None) -> int:
    if argv is not None and (
        type(argv) not in (list, tuple) or any(type(item) is not str for item in argv)
    ):
        print(
            "PCD_FP_REGISTRY_V15_ERROR: argv must be a list of strings",
            file=sys.stderr,
        )
        return 2
    if argv is not None:
        seen: set[str] = set()
        for token in argv:
            if token == "--":
                break
            name = token.split("=", 1)[0]
            # --capture is repeatable by design; the others are not.
            if name in _OPTIONS and name != "--capture":
                if name in seen:
                    print(
                        f"PCD_FP_REGISTRY_V15_ERROR: duplicate option {name}",
                        file=sys.stderr,
                    )
                    return 2
                seen.add(name)
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    parser.add_argument("--capture", action="append", required=True)
    parser.add_argument("--directory", required=True)
    parser.add_argument("--max-rows", type=_cli_int, default=1024)
    try:
        args = parser.parse_args(argv)
    except SystemExit as exc:
        return exc.code if type(exc.code) is int else 2
    try:
        report = build_registry(args.capture, args.directory, args.max_rows)
        print(
            f"PCD_FP_REGISTRY_V15 bases={len(report['records'])} stale_fallback=0 qualified=0"
        )
        return 0
    except (OSError, ValueError, np.linalg.LinAlgError) as exc:
        print(f"PCD_FP_REGISTRY_V15_ERROR: {exc}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
