"""Fail-closed bridge from a captured CFDX pressure CSR to *real mesh faces*.

This audits ONLY the implicit, orthogonal pressure-correction operator. The
matrix coefficients come from CFDX's actual post-BC pressure assembly, while
face owner/neighbour topology comes from the original CFDX HDF5 mesh. A high/low
pressure correction is used without first rounding it to one float64.

It cannot certify the full Rhie--Chow flux (including predictor, nonorthogonal
terms, SIMPLEC response and velocity update), physical convergence, or SST.
The captured CSR has no cryptographic mesh identity: exact graph matching is
verified but source/mesh provenance remains an additional required contract.
"""

from __future__ import annotations

import argparse
import hashlib
import io
import json
import math
import os
import re
import stat
import sys
import tempfile
from pathlib import Path

import h5py
import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.linalg import splu

if __package__:
    from .audit_bfs_compensated_pressure import (
        _finite_float,
        _real_vector,
        _validate_csr,
        compensated_residual,
        two_sum_update,
    )
    from .seed_bfs_pressure_from_capture import read_capture, sha256
else:
    from audit_bfs_compensated_pressure import (
        _finite_float,
        _real_vector,
        _validate_csr,
        compensated_residual,
        two_sum_update,
    )
    from seed_bfs_pressure_from_capture import read_capture, sha256

__all__ = [
    "main",
    "read_mesh",
    "read_split",
    "refine_implicit_faces",
    "sha256",
    "verify_capture_checksum",
    "verify_face_operator",
]

# Canonical producer forms: the capture fingerprint is lowercase hex without
# leading zeroes (``f"{fingerprint:x}"``) and split values are ``float.hex()``.
_CHECKSUM = re.compile(r"(?:0|[1-9a-f][0-9a-f]{0,15})\Z")
_DECIMAL = re.compile(r"(?:0|[1-9][0-9]*)\Z")
# Same row bound as the capture reader; a split/mesh beyond it cannot belong
# to a captured pressure operator this audit accepts.
_MAX_CELLS = 2_000_000
_MAX_FACES = 100_000_000
_MAX_MESH_BYTES = 2 * 1024**3
_MAX_PATCH_METADATA = 1_000_000


def _as_path(value, label: str) -> Path:
    if not isinstance(value, (str, os.PathLike)):
        raise TypeError(f"{label} must be a path")
    return Path(value)


def _read_regular(path: Path, label: str, cap: int) -> bytes:
    """Read a bounded regular file exactly once; never symlink/FIFO/device.

    The returned bytes are the bytes parsed *and* hashed, so provenance
    cannot describe a different file swapped in after parsing.
    """
    try:
        before = path.lstat()
    except OSError as exc:
        raise OSError(f"cannot inspect {label}: {path}") from exc
    if stat.S_ISLNK(before.st_mode) or not stat.S_ISREG(before.st_mode):
        raise ValueError(f"{label} must be a regular file, not a symlink: {path}")
    if before.st_size > cap:
        raise ValueError(f"{label} exceeds the {cap}-byte audit bound: {path}")
    flags = os.O_RDONLY | getattr(os, "O_NOFOLLOW", 0) | getattr(os, "O_NONBLOCK", 0)
    try:
        fd = os.open(path, flags)
    except OSError as exc:
        raise OSError(f"cannot open {label}: {path}") from exc
    try:
        opened = os.fstat(fd)
        if (opened.st_dev, opened.st_ino) != (before.st_dev, before.st_ino) or not (
            stat.S_ISREG(opened.st_mode)
        ):
            raise ValueError(f"{label} changed while opening it: {path}")
        chunks = []
        remaining = cap + 1
        while remaining > 0:
            block = os.read(fd, min(1024 * 1024, remaining))
            if not block:
                break
            chunks.append(block)
            remaining -= len(block)
    finally:
        os.close(fd)
    payload = b"".join(chunks)
    if len(payload) > cap:
        raise ValueError(f"{label} exceeds the {cap}-byte audit bound: {path}")
    return payload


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
            raise ValueError("output must not alias an input file")
    parent = _check_parent(path)
    fd, temporary = tempfile.mkstemp(dir=parent, prefix=".fv-pressure-faces-")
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


def verify_capture_checksum(
    path: Path, matrix: csr_matrix, rhs: np.ndarray, expected_footer: str
) -> None:
    """Bind *matrix*/*rhs*/*expected_footer* to the capture's parsed bytes.

    ``read_capture`` already recomputes the native FNV64 fingerprint over
    exactly the bytes it parses and rejects a mismatch, so this only has to
    prove the caller's matrix, RHS (bitwise, so -0.0 differs) and footer are
    the ones from that single parse -- never a re-read of a swapped file.
    """
    if not isinstance(expected_footer, str) or not _CHECKSUM.fullmatch(expected_footer):
        raise ValueError("captured CSR checksum mismatch")
    matrix = _validate_csr(matrix)
    rhs = _real_vector(rhs, "right-hand side")
    captured, captured_rhs, meta = read_capture(_as_path(path, "capture"))
    if meta["checksum"] != expected_footer:
        raise ValueError("captured CSR checksum mismatch")
    if (
        matrix.shape != captured.shape
        or not np.array_equal(matrix.indptr, captured.indptr)
        or not np.array_equal(matrix.indices, captured.indices)
        or not np.array_equal(
            matrix.data.astype(np.float64).view(np.uint64),
            captured.data.view(np.uint64),
        )
        or rhs.shape != captured_rhs.shape
        or not np.array_equal(rhs.view(np.uint64), captured_rhs.view(np.uint64))
    ):
        raise ValueError("capture dimensions/data changed during verification")


def _read_split(
    path: Path, count: int, expected_checksum: str
) -> tuple[np.ndarray, np.ndarray, str]:
    if (
        isinstance(count, bool)
        or not isinstance(count, (int, np.integer))
        or not 1 <= int(count) <= _MAX_CELLS
    ):
        raise ValueError("invalid pressure-split row count")
    count = int(count)
    if not isinstance(expected_checksum, str) or not _CHECKSUM.fullmatch(
        expected_checksum
    ):
        raise ValueError("pressure split belongs to a different captured CSR")
    # Producer rows are two canonical float.hex() tokens: < 64 bytes a row.
    payload = _read_regular(
        _as_path(path, "pressure split"), "pressure split", 64 * (count + 2)
    )
    try:
        text = payload.decode("ascii")
    except UnicodeDecodeError as exc:
        raise ValueError("pressure split is not ASCII") from exc
    if not text.endswith("\n") or "\r" in text:
        raise ValueError("malformed pressure-split line endings")
    lines = text[:-1].split("\n")
    if len(lines) != count + 2:
        raise ValueError("extra or truncated pressure-split data")
    if lines[0] != "CFDX_PRESSURE_SPLIT_V1":
        raise ValueError("invalid CFDX pressure-split magic")
    if lines[1] != f"{count} {expected_checksum}":
        raise ValueError("pressure split belongs to a different captured CSR")
    high = np.empty(count, dtype=np.float64)
    low = np.empty(count, dtype=np.float64)
    for row, line in enumerate(lines[2:]):
        tokens = line.split(" ")
        if len(tokens) != 2:
            raise ValueError("truncated or malformed high/low row")
        for column, token in enumerate(tokens):
            try:
                value = float.fromhex(token)
            except ValueError as exc:
                raise ValueError("malformed high/low row") from exc
            # Only the producer's exact float.hex() spelling is accepted:
            # float.fromhex alone also reads decimal, inf/nan and signs.
            if not math.isfinite(value) or value.hex() != token:
                raise ValueError("non-canonical or nonfinite high/low row")
            (high if column == 0 else low)[row] = value
    return high, low, hashlib.sha256(payload).hexdigest()


def read_split(
    path: Path, count: int, expected_checksum: str
) -> tuple[np.ndarray, np.ndarray]:
    high, low, _ = _read_split(path, count, expected_checksum)
    return high, low


def _int_dataset(mesh: h5py.File, name: str, cap: int) -> np.ndarray:
    link = mesh.get(name, getlink=True)
    if type(link) is not h5py.HardLink:
        raise ValueError(f"invalid mesh {name} link")
    dataset = mesh[name]
    if (
        not isinstance(dataset, h5py.Dataset)
        or dataset.ndim != 1
        or dataset.dtype.kind not in "iu"
        or dataset.shape[0] > cap
    ):
        raise ValueError(f"mesh {name} must be a bounded 1-D integer dataset")
    values = dataset[:]
    # Range-check in the stored dtype: a uint64 above int64 max would
    # wrap to a plausible negative (e.g. neighbour -1) on astype.
    if values.size and (int(values.min()) < -(2**63) or int(values.max()) > 2**63 - 1):
        raise ValueError(f"mesh {name} values exceed int64")
    return values.astype(np.int64)


def _attr_text(value, label: str) -> str:
    if isinstance(value, bytes):
        try:
            value = value.decode("ascii")
        except UnicodeDecodeError as exc:
            raise ValueError(f"mesh {label} is not ASCII") from exc
    if type(value) is not str:
        raise ValueError(f"invalid mesh {label} attribute")
    return value


def _read_mesh(
    path: Path, pressure_patch: str
) -> tuple[int, np.ndarray, np.ndarray, np.ndarray, str]:
    if (
        not isinstance(pressure_patch, str)
        or not pressure_patch
        or any(char in pressure_patch for char in ":;")
        or any(char.isspace() or ord(char) < 32 for char in pressure_patch)
    ):
        raise ValueError("invalid pressure Dirichlet outlet patch name")
    payload = _read_regular(_as_path(path, "mesh"), "mesh", _MAX_MESH_BYTES)
    try:
        mesh = h5py.File(io.BytesIO(payload), "r")
    except OSError as exc:
        raise ValueError("mesh is not a readable HDF5 file") from exc
    with mesh:
        required = ("owner", "neighbour", "patch_face_offsets", "patch_face_ids")
        if not all(key in mesh for key in required) or not all(
            key in mesh.attrs for key in ("n_cells", "boundary_patches")
        ):
            raise ValueError("mesh does not contain native FV face ownership")
        raw_cells = mesh.attrs["n_cells"]
        n = None
        if isinstance(raw_cells, (str, bytes)):
            text = _attr_text(raw_cells, "n_cells")
            if _DECIMAL.fullmatch(text):
                n = int(text)
        elif isinstance(raw_cells, (int, np.integer)) and not isinstance(
            raw_cells, bool
        ):
            n = int(raw_cells)
        if n is None:
            raise ValueError("invalid mesh n_cells attribute")
        owner = _int_dataset(mesh, "owner", _MAX_FACES)
        neighbour = _int_dataset(mesh, "neighbour", _MAX_FACES)
        offsets = _int_dataset(mesh, "patch_face_offsets", _MAX_FACES)
        face_ids = _int_dataset(mesh, "patch_face_ids", _MAX_FACES)
        metadata = _attr_text(mesh.attrs["boundary_patches"], "boundary_patches")
    if len(metadata) > _MAX_PATCH_METADATA or not metadata:
        raise ValueError("missing or ambiguous pressure Dirichlet outlet patch")
    # Producer descriptor: name:first_face_id:count:type, with the CSR
    # offsets/ids datasets partitioning exactly the boundary faces.
    entries = []
    for item in metadata.split(";"):
        fields = item.split(":")
        if (
            len(fields) != 4
            or not fields[0]
            or any(char.isspace() or ord(char) < 32 for char in fields[0])
        ):
            raise ValueError("malformed boundary patch descriptor")
        if not all(_DECIMAL.fullmatch(field) for field in fields[1:]):
            raise ValueError("malformed boundary patch descriptor")
        first, count, patch_type = (int(field) for field in fields[1:])
        if patch_type > 2**32 - 1:
            raise ValueError("malformed boundary patch descriptor")
        entries.append((fields[0], first, count))
    names = [entry[0] for entry in entries]
    if (
        len(names) + 1 != len(offsets)
        or len(set(names)) != len(names)
        or names.count(pressure_patch) != 1
        or len(offsets) == 0
        or offsets[0] != 0
        or np.any(offsets[1:] < offsets[:-1])
        or offsets[-1] != len(face_ids)
    ):
        raise ValueError("missing or ambiguous pressure Dirichlet outlet patch")
    for index, (_, first, count) in enumerate(entries):
        start, end = int(offsets[index]), int(offsets[index + 1])
        if count != end - start or first != (int(face_ids[start]) if count else 0):
            raise ValueError("boundary patch descriptor disagrees with patch CSR")
    outlet_faces = face_ids[
        int(offsets[names.index(pressure_patch)]) : int(
            offsets[names.index(pressure_patch) + 1]
        )
    ]
    nf = len(owner)
    if (
        not 2 <= n <= _MAX_CELLS
        or len(neighbour) != nf
        or len(outlet_faces) == 0
        or np.any(owner < 0)
        or np.any(owner >= n)
        or np.any(neighbour < -1)
        or np.any(neighbour >= n)
        or np.any((neighbour >= 0) & (neighbour == owner))
        or np.any(face_ids < 0)
        or np.any(face_ids >= nf)
        or not np.array_equal(np.sort(face_ids), np.flatnonzero(neighbour == -1))
    ):
        raise ValueError("invalid FV topology or pressure boundary face list")
    return n, owner, neighbour, outlet_faces, hashlib.sha256(payload).hexdigest()


def read_mesh(
    path: Path, pressure_patch: str
) -> tuple[int, np.ndarray, np.ndarray, np.ndarray]:
    n, owner, neighbour, outlet_faces, _ = _read_mesh(path, pressure_patch)
    return n, owner, neighbour, outlet_faces


def _int_vector(value, label: str) -> np.ndarray:
    array = np.asarray(value)
    if array.ndim != 1 or array.dtype.kind not in "iu":
        raise ValueError(f"malformed {label} in FV topology")
    if array.size and (int(array.min()) < -(2**63) or int(array.max()) > 2**63 - 1):
        raise ValueError(f"{label} values exceed int64")
    return array.astype(np.int64)


def _tolerance(value) -> float:
    numeric = isinstance(value, (int, float, np.integer, np.floating)) and not (
        isinstance(value, bool)
    )
    result = float(value) if numeric else math.nan
    if not math.isfinite(result) or result <= 0:
        raise ValueError("invalid pressure target tolerance")
    return result


def verify_face_operator(
    matrix: csr_matrix,
    rhs: np.ndarray,
    high: np.ndarray,
    low: np.ndarray,
    owner: np.ndarray,
    neighbour: np.ndarray,
    outlet_faces: np.ndarray,
    *,
    target_tolerance: float,
) -> dict:
    """Check CSR/real-mesh edge bijection and reconstruct pressure flux divergence.

    The only supported boundary is one Dirichlet-pressure face per anchored
    cell. No coefficient is guessed or distributed across multiple faces.
    Mixed/nonorthogonal/Schur terms cannot be inferred from CSR and are not
    claimed here.
    """
    # Structure first, on the raw arrays: a negative CSR index fed to a
    # scipy kernel aborts the process, and duplicate/unsorted entries must
    # not be silently merged into a different operator than the capture's.
    a = _validate_csr(matrix)
    for i in range(a.shape[0]):
        columns = a.indices[a.indptr[i] : a.indptr[i + 1]]
        if np.any(columns[1:] <= columns[:-1]):
            raise ValueError("pressure CSR columns must be sorted and unique")
    rhs = _real_vector(rhs, "right-hand side")
    high = _real_vector(high, "pressure high part")
    low = _real_vector(low, "pressure low part")
    owner = _int_vector(owner, "face owner")
    neighbour = _int_vector(neighbour, "face neighbour")
    outlet_faces = _int_vector(outlet_faces, "outlet faces")
    target_tolerance = _tolerance(target_tolerance)
    n = a.shape[0]
    if (
        n < 2
        or len(rhs) != n
        or len(high) != n
        or len(low) != n
        or len(owner) != len(neighbour)
        or len(outlet_faces) == 0
        or np.any(owner < 0)
        or np.any(owner >= n)
        or np.any(neighbour < -1)
        or np.any(neighbour >= n)
        or np.any(outlet_faces < 0)
        or np.any(outlet_faces >= len(owner))
        or len(np.unique(outlet_faces)) != len(outlet_faces)
        or np.any(neighbour[outlet_faces] != -1)
    ):
        raise ValueError("invalid or nonfinite pressure operator/FV topology")
    internal = np.flatnonzero(neighbour >= 0)
    origins, destinations = owner[internal], neighbour[internal]
    if len(internal) == 0 or np.any(origins == destinations):
        raise ValueError("missing or degenerate internal FV faces")
    # Check *both directions* and the complete sparsity graph. This prevents
    # inventing a physical face based on a CSR edge that is not in the mesh.
    directed = np.concatenate((origins * n + destinations, destinations * n + origins))
    if len(np.unique(directed)) != len(directed):
        raise ValueError("multiple physical faces for one matrix adjacency")
    coo = a.tocoo()
    off = coo.row != coo.col
    graph = coo.row[off].astype(np.int64) * n + coo.col[off]
    if len(graph) != len(directed) or not np.array_equal(
        np.sort(graph), np.sort(directed)
    ):
        raise ValueError("CSR off-diagonal graph differs from real FV faces")
    forward = np.asarray(a[origins, destinations]).ravel()
    reverse = np.asarray(a[destinations, origins]).ravel()
    if (
        np.any(forward >= 0.0)
        or np.any(reverse >= 0.0)
        or not np.allclose(forward, reverse, rtol=1e-12, atol=0.0)
    ):
        raise ValueError("pressure CSR is not a symmetric M-matrix on FV faces")
    dtype = np.longdouble
    row_sums = np.empty(n, dtype=dtype)
    row_abs = np.empty(n, dtype=dtype)
    for i in range(n):
        values = a.data[a.indptr[i] : a.indptr[i + 1]].astype(dtype)
        row_sums[i] = np.sum(values, dtype=dtype)
        row_abs[i] = np.sum(np.abs(values), dtype=dtype)
    if not (np.isfinite(row_sums).all() and np.isfinite(row_abs).all()):
        raise ValueError("nonfinite pressure operator row sums")
    anchored = row_sums > row_abs * dtype(1e-11)
    if np.any(row_sums < -row_abs * dtype(1e-11)):
        raise ValueError("pressure matrix has negative boundary leakage")
    if len(outlet_faces) != int(np.count_nonzero(anchored)):
        raise ValueError("pressure anchor count != actual Dirichlet outlet faces")
    boundary_owner = owner[outlet_faces]
    if len(np.unique(boundary_owner)) != len(boundary_owner) or not np.array_equal(
        np.sort(boundary_owner), np.flatnonzero(anchored)
    ):
        raise ValueError("pressure anchor cells differ from outlet face owners")
    h = high.astype(dtype)
    l = low.astype(dtype)
    # True physical-face owner-to-neighbour orientation and original matrix
    # coefficient. The face response is one number, shared with opposite signs
    # by owner and neighbour. The nonorthogonal Rhie-Chow flux is NOT here.
    face_internal = -forward.astype(dtype) * (
        (h[origins] - h[destinations]) + (l[origins] - l[destinations])
    )
    face_boundary = row_sums[boundary_owner] * (h[boundary_owner] + l[boundary_owner])
    divergence = np.zeros(n, dtype=dtype)
    np.add.at(divergence, origins, face_internal)
    np.add.at(divergence, destinations, -face_internal)
    internal_global_sum = np.sum(divergence, dtype=dtype)
    np.add.at(divergence, boundary_owner, face_boundary)
    if not (
        np.isfinite(face_internal).all()
        and np.isfinite(face_boundary).all()
        and np.isfinite(divergence).all()
    ):
        raise ValueError("nonfinite implicit FV face divergence")
    residual, _, eligible = compensated_residual(a, rhs, high, low)
    if not eligible:
        raise ValueError("compensated original CSR is not symmetric positive-diagonal")
    scale = np.sqrt(np.sum(rhs.astype(dtype) ** 2, dtype=dtype))
    if not scale > 0 or not np.isfinite(scale):
        raise ValueError("zero RHS cannot support a relative-residual certificate")
    face_defect = rhs.astype(dtype) - divergence
    original = np.sqrt(np.sum(residual**2, dtype=dtype)) / scale
    face_norm = np.sqrt(np.sum(face_defect**2, dtype=dtype)) / scale
    identity = np.max(np.abs(face_defect - residual))
    # Do not equate linear balance with complete physical pressure correction:
    # one cannot infer the original predictor flux from an A*x=b capture.
    return {
        "schema": "cfdx-bfs-implicit-fv-pressure-face-audit/v1",
        "status": "IMPLICIT_PRESSURE_FACES_ONLY_NOT_FULL_RHIE_CHOW",
        "cells": n,
        "internal_fv_faces": len(internal),
        "outlet_pressure_faces": len(outlet_faces),
        "csr_nonzeros": int(a.nnz),
        "csr_face_topology_bijection": True,
        "relative_original_compensated_residual": _finite_float(
            original, "original compensated residual"
        ),
        "relative_real_mesh_implicit_face_defect": _finite_float(
            face_norm, "real-mesh implicit face defect"
        ),
        "max_cell_operator_face_identity": _finite_float(
            identity, "operator/face identity"
        ),
        "internal_face_pair_net": _finite_float(
            internal_global_sum, "internal face pair net"
        ),
        "unchanged_original_tolerance": float(target_tolerance),
        "original_csr_linear_gate_pass": bool(original <= target_tolerance),
        "real_mesh_implicit_face_gate_pass": bool(face_norm <= target_tolerance),
        "implicit_face_linear_gate_pass": bool(
            original <= target_tolerance and face_norm <= target_tolerance
        ),
        "actual_rhie_chow_predictor_and_nonorth_flux_replayed": False,
        "cell_velocity_and_pressure_update_replayed": False,
        "mesh_capture_cryptographic_binding_proven": False,
        "physical_fv_face_flux_certified": False,
        "sst_wall_shear_reattachment_qualified": False,
    }


def refine_implicit_faces(
    matrix: csr_matrix,
    rhs: np.ndarray,
    high: np.ndarray,
    low: np.ndarray,
    owner: np.ndarray,
    neighbour: np.ndarray,
    outlet_faces: np.ndarray,
    *,
    target_tolerance: float,
    iterations: int,
) -> dict:
    """Offline LU refinement of REAL FV topology's implicit pressure action.

    This is NOT the CFDX production solver. It deliberately tracks both the
    original rounded CSR residual and the physical-face implicit residual:
    improving one must never be represented as satisfying the other.
    """
    if (
        isinstance(iterations, bool)
        or not isinstance(iterations, (int, np.integer))
        or not 0 <= int(iterations) <= 3
    ):
        raise ValueError("FV face diagnostic refinement budget must be 0..3")
    iterations = int(iterations)
    high = _real_vector(high, "pressure high part").copy()
    low = _real_vector(low, "pressure low part").copy()
    before = verify_face_operator(
        matrix,
        rhs,
        high,
        low,
        owner,
        neighbour,
        outlet_faces,
        target_tolerance=target_tolerance,
    )
    observations = [before]
    if iterations:
        # A double-precision LU supplies only the directional correction;
        # accurate accumulation and the face residual remain high/low.
        try:
            factor = splu(matrix.tocsc())
        except RuntimeError as exc:
            raise RuntimeError(
                "pressure matrix is singular or not factorizable"
            ) from exc
        abs_rows = np.asarray(abs(matrix).sum(axis=1)).ravel().astype(np.longdouble)
        for _ in range(iterations):
            rcsr, rows, _ = compensated_residual(matrix, rhs, high, low)
            # For a non-Dirichlet cell the O(eps) row sum of the rounded
            # diagonal is NOT a boundary flux. Subtract its spurious action
            # from the CSR operator to match the real owner/neighbour faces.
            anchored = rows > abs_rows * np.longdouble(1e-11)
            face_residual = rcsr + np.where(
                ~anchored,
                rows * (high.astype(np.longdouble) + low.astype(np.longdouble)),
                np.longdouble(0.0),
            )
            delta = factor.solve(np.asarray(face_residual, dtype=np.float64))
            if not np.isfinite(delta).all():
                raise ArithmeticError("nonfinite FV pressure refinement")
            two_sum_update(high, low, delta)
            now = verify_face_operator(
                matrix,
                rhs,
                high,
                low,
                owner,
                neighbour,
                outlet_faces,
                target_tolerance=target_tolerance,
            )
            observations.append(now)
            if now["relative_real_mesh_implicit_face_defect"] > (
                observations[-2]["relative_real_mesh_implicit_face_defect"] * 1.01
            ):
                raise ArithmeticError(
                    "FV pressure refinement increased the true face defect"
                )
    final = observations[-1]
    return {
        "schema": "cfdx-bfs-implicit-face-refinement/v1",
        "status": "OFFLINE_IMPLICIT_FV_FACE_DIAGNOSTIC_ONLY",
        "refinement_count": iterations,
        "observations": observations,
        "final_implicit_face_gate_pass": final["implicit_face_linear_gate_pass"],
        "final_real_mesh_implicit_face_gate_pass": final[
            "real_mesh_implicit_face_gate_pass"
        ],
        "original_csr_and_face_operator_conflict": bool(
            final["real_mesh_implicit_face_gate_pass"]
            and not final["original_csr_linear_gate_pass"]
        ),
        "final_original_csr_residual": final["relative_original_compensated_residual"],
        "no_production_state_or_rhie_chow_flux_modified": True,
        "physical_fv_flux_qualified": False,
    }


def _refinements_arg(token: str) -> int:
    if len(token) != 1 or token not in "0123":
        raise argparse.ArgumentTypeError(
            "refinements must be a canonical integer in [0,3]"
        )
    return int(token)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    parser.add_argument("--mesh", type=Path, required=True)
    parser.add_argument("--capture", type=Path, required=True)
    parser.add_argument("--split", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--pressure-patch", default="outlet")
    parser.add_argument(
        "--refinements",
        type=_refinements_arg,
        default=0,
        help="offline face-residual LU corrections (0..3), never production",
    )
    args_list = list(sys.argv[1:] if argv is None else argv)
    if not all(isinstance(token, str) for token in args_list):
        parser.error("arguments must be strings")
    seen = set()
    for token in args_list:
        if token.startswith("--"):
            option = token.split("=", 1)[0]
            if option in seen:
                parser.error(f"duplicate option: {option}")
            seen.add(option)
    args = parser.parse_args(args_list)
    try:
        # Refuse aliasing outputs before any side effect: the report must
        # not destroy an input it certifies.
        if args.out.is_symlink() or (args.out.exists() and not args.out.is_file()):
            raise ValueError(
                f"output must not be a symlink or special file: {args.out}"
            )
        for source in (args.mesh, args.capture, args.split):
            if (
                args.out.exists()
                and source.exists()
                and os.path.samefile(args.out, source)
            ):
                raise ValueError("output must not alias an input file")
        # Checksum and hashes cover exactly the bytes parsed below, never
        # a re-read of a possibly swapped input file.
        a, rhs, meta = read_capture(args.capture)
        checksum = meta["checksum"]
        high, low, split_sha256 = _read_split(args.split, a.shape[0], checksum)
        n, owner, neighbour, outlet, mesh_sha256 = _read_mesh(
            args.mesh, args.pressure_patch
        )
        if n != a.shape[0]:
            raise ValueError("mesh and captured pressure matrix have different sizes")
        report = refine_implicit_faces(
            a,
            rhs,
            high,
            low,
            owner,
            neighbour,
            outlet,
            target_tolerance=meta["target_tolerance"],
            iterations=args.refinements,
        )
        report["provenance"] = {
            "mesh_sha256": mesh_sha256,
            "capture_sha256": meta["capture_sha256"],
            "split_sha256": split_sha256,
            "split_capture_checksum": checksum,
        }
        payload = json.dumps(report, indent=2, allow_nan=False) + "\n"
        _publish(args.out, payload, (args.mesh, args.capture, args.split))
    except (OSError, ValueError, RuntimeError, ArithmeticError) as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 2
    print(json.dumps(report, indent=2, allow_nan=False))
    return 0 if report["final_implicit_face_gate_pass"] else 2


if __name__ == "__main__":
    raise SystemExit(main())
