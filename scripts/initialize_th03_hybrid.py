"""Experimental self-contained hybrid TH-03 initialisation on the TARGET mesh.

Builds a physically motivated wall-damped velocity and positive k/omega,
projects face mass flux through a sparse finite-volume potential solve, and
writes a NEW CFDX HDF5 case.  This is a preconditioned starting state, NOT
an exact Navier--Stokes, SST, or wall-function solution. Final solver gates
must not change. No coarse-grid solution or external VTU is required.

The source case and the hybrid report are solver evidence, so nothing is
coerced: exact types only, bounded arrays/paths, CSR incidence coherent
with owner/neighbour, patch metadata coherent with the patch CSR datasets
and covering exactly the boundary faces, and both the destination case
and its ``.hybrid.json`` sidecar are created exclusively (never truncating
an existing file, a symlink/hardlink target, or the source case itself).
A non-finite flux fails the projection gate instead of being written.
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
import unicodedata
import warnings
from pathlib import Path, PosixPath, WindowsPath

import h5py
import numpy as np
from scipy.sparse import coo_matrix, diags
from scipy.sparse.linalg import MatrixRankWarning, splu
from scipy.spatial import cKDTree

from scripts.generate_th03_openfoam_blockmesh import (
    K_IN,
    MAX_MESH_ELEMENTS,
    MAX_PATH_CHARS,
    NU,
    OMEGA_IN,
    PATCH_TYPES,
    RHO,
    VELOCITY,
    H,
)

# Fail-closed bounds, aligned with the hardened TH family. The TH-03 domain
# spans about 1.7 m; a generous coordinate bound keeps every derived
# area/normal/flux finite instead of overflowing into NaN fields that the
# projection gate or strict JSON consumers would have to reject downstream.
MAX_CASE_BYTES = 2 << 30
MAX_COORDINATE_M = 1.0e6
MAX_PATCH_METADATA_CHARS = 8192
MAX_REPORT_BYTES = 16 << 20
# Boundary-layer surrogate thickness in step heights: the channel itself is
# 9h tall, so a thicker surrogate never reaches the core anywhere.
MAX_DELTA_H = 9.0
_PATH_TYPES = (Path, PosixPath, WindowsPath)
_COUNT_RE = re.compile(r"0|[1-9][0-9]{0,18}")
# boundary_patches descriptor codes, as written by cfdx.io.hdf5_writer
# (``name:first_face_id:count:type_code``).
_PATCH_TYPE_CODES = {
    "wall": 0,
    "inlet": 1,
    "outlet": 2,
    "symmetryPlane": 3,
    "cyclic": 4,
    "processor": 5,
    "empty": 6,
    "patch": 7,
}
_SST_STYLES = (
    "wall_aware",
    "soft_wall",
    "uniform",
    "precursor_1d",
    "precursor_1d_u_only",
)
_INDEX_DATASETS = (
    "face_offsets",
    "face_vertices",
    "cell_offsets",
    "cell_faces",
    "owner",
    "neighbour",
    "patch_face_ids",
    "patch_face_offsets",
)


def _is_clean_text(value: object, max_chars: int) -> bool:
    return (
        type(value) is str
        and bool(value)
        and len(value) <= max_chars
        and value == value.strip()
        and not any(
            unicodedata.category(char) in {"Cc", "Cf", "Cs", "Zl", "Zp"}
            for char in value
        )
    )


def _path_text(value: object, label: str) -> str:
    if type(value) is str:
        text = value
    elif type(value) in _PATH_TYPES:
        text = str(value)
    else:
        raise ValueError(f"{label}: invalid path")
    if (
        not _is_clean_text(text, MAX_PATH_CHARS)
        or text in (".", "..", "/")
        or text.startswith("//")
        or text.endswith("/")
        or any(len(part.encode("utf-8")) > 255 for part in text.split("/"))
    ):
        raise ValueError(f"{label}: invalid path")
    return text


def _finite_float(value: object) -> float | None:
    if type(value) not in (int, float):
        return None
    try:
        result = float(value)
    except OverflowError:
        return None
    return result if math.isfinite(result) else None


def _delta_h(value: object) -> float:
    result = _finite_float(value)
    if result is None or not 0.0 < result <= MAX_DELTA_H:
        raise ValueError("invalid BL ramp parameters")
    return result


def _checked_index_array(value: object, label: str) -> np.ndarray:
    """Return an int64 view/copy of an exact integer array.

    ``np.asarray(..., dtype=np.int64)`` used to truncate float owners,
    parse string ids, turn booleans into cell 0 and wrap negative or
    out-of-range ids onto real cells; all of those are malformed
    evidence, not a mesh.
    """
    if (
        type(value) is not np.ndarray
        or value.ndim != 1
        or value.dtype.kind not in "iu"
        or value.dtype.itemsize > 8
        or value.size > MAX_MESH_ELEMENTS
    ):
        raise ValueError(f"invalid {label}")
    if value.dtype.kind == "u" and value.size and int(value.max()) > 2**63 - 1:
        raise ValueError(f"invalid {label}")
    return value.astype(np.int64, copy=False)


def _checked_float_array(
    value: object, label: str, *, columns: int | None = None
) -> np.ndarray:
    if (
        type(value) is not np.ndarray
        or value.dtype != np.dtype(np.float64)
        or (value.ndim != 1 if columns is None else value.ndim != 2)
        or (columns is not None and value.shape[1] != columns)
        or value.size > MAX_MESH_ELEMENTS
        or not np.all(np.isfinite(value))
    ):
        raise ValueError(f"invalid {label}")
    return value


def _attr_text(value: object, label: str) -> str:
    if type(value) is str:
        return value
    if type(value) in (bytes, np.bytes_):
        try:
            return bytes(value).decode("ascii")
        except UnicodeDecodeError as exc:
            raise ValueError(f"invalid HDF5 {label}") from exc
    raise ValueError(f"invalid HDF5 {label}")


def _attr_count(attrs: h5py.AttributeManager, name: str) -> int:
    if name not in attrs:
        raise ValueError(f"HDF5 case is missing {name}")
    value = attrs[name]
    if type(value) is int or (
        isinstance(value, np.integer) and not isinstance(value, np.bool_)
    ):
        count = int(value)
    else:
        text = _attr_text(value, name)
        if _COUNT_RE.fullmatch(text) is None:
            raise ValueError(f"invalid HDF5 {name}")
        count = int(text)
    if not 1 <= count <= MAX_MESH_ELEMENTS:
        raise ValueError(f"invalid HDF5 {name}")
    return count


def _dataset(handle: h5py.File, name: str) -> np.ndarray:
    """Read one bounded hard-linked dataset, checking dtype/shape first.

    A soft/external link would silently substitute geometry from another
    file for the case being initialised, so only hard links are evidence.
    """
    if name not in handle or not isinstance(
        handle.get(name, getlink=True), h5py.HardLink
    ):
        raise ValueError(f"HDF5 case is missing dataset {name}")
    dataset = handle[name]
    if type(dataset) is not h5py.Dataset:
        raise ValueError(f"HDF5 case is missing dataset {name}")
    if name == "points":
        if (
            dataset.dtype != np.dtype(np.float64)
            or dataset.ndim != 2
            or dataset.shape[1] != 3
            or not 1 <= dataset.shape[0] <= MAX_MESH_ELEMENTS
        ):
            raise ValueError("invalid HDF5 points dataset")
    elif (
        dataset.dtype.kind not in "iu"
        or dataset.dtype.itemsize > 8
        or dataset.ndim != 1
        or dataset.size > MAX_MESH_ELEMENTS
    ):
        raise ValueError(f"invalid HDF5 {name} dataset")
    return dataset[:]


def _parse_patches(
    handle: h5py.File,
    patch_ids: np.ndarray,
    patch_offsets: np.ndarray,
    neighbour: np.ndarray,
    n_faces: int,
) -> dict:
    """Parse ``name:first_face_id:count:type_code`` descriptors strictly.

    The previous parser ignored the declared start and type code and let
    a duplicated patch name or face id overwrite/shadow real boundary
    faces, so lying metadata seeded the wrong inlet/wall physics.
    """
    if "boundary_patches" not in handle.attrs:
        raise ValueError("HDF5 case is missing boundary_patches")
    text = _attr_text(handle.attrs["boundary_patches"], "boundary_patches")
    if not text or len(text) > MAX_PATCH_METADATA_CHARS:
        raise ValueError("invalid HDF5 boundary_patches")
    descriptors = text.split(";")
    if any(not descriptor for descriptor in descriptors):
        raise ValueError("invalid HDF5 boundary_patches")
    if (
        len(patch_offsets) != len(descriptors) + 1
        or int(patch_offsets[0]) != 0
        or int(patch_offsets[-1]) != len(patch_ids)
        or np.any(np.diff(patch_offsets) < 0)
    ):
        raise ValueError("invalid HDF5 patch_face_offsets")
    if np.any(patch_ids < 0) or np.any(patch_ids >= n_faces):
        raise ValueError("invalid HDF5 patch_face_ids")
    patches: dict[str, np.ndarray] = {}
    for index, descriptor in enumerate(descriptors):
        fields = descriptor.split(":")
        if len(fields) != 4:
            raise ValueError("invalid HDF5 boundary_patches")
        name, start_text, count_text, code_text = fields
        if (
            not _is_clean_text(name, 256)
            or name in patches
            or _COUNT_RE.fullmatch(start_text) is None
            or _COUNT_RE.fullmatch(count_text) is None
            or _COUNT_RE.fullmatch(code_text) is None
        ):
            raise ValueError("invalid HDF5 boundary_patches")
        start, count, code = int(start_text), int(count_text), int(code_text)
        ids = patch_ids[patch_offsets[index] : patch_offsets[index + 1]]
        if (
            name not in PATCH_TYPES
            or code != _PATCH_TYPE_CODES[PATCH_TYPES[name]]
            or count != len(ids)
            or count < 1
            or start != int(ids[0])
            or np.any(neighbour[ids] >= 0)
        ):
            raise ValueError("boundary patch topology mismatch")
        patches[name] = ids
    if set(patches) != set(PATCH_TYPES):
        raise ValueError("boundary patch topology mismatch")
    listed = np.concatenate(list(patches.values()))
    boundary = np.flatnonzero(neighbour < 0)
    if not np.array_equal(np.sort(listed), boundary):
        raise ValueError("boundary patch topology mismatch")
    return patches


def _geometry(handle: h5py.File) -> dict:
    if type(handle) is not h5py.File:
        raise ValueError("invalid HDF5 case handle")
    xyz = _dataset(handle, "points")
    if not np.all(np.isfinite(xyz)) or float(np.max(np.abs(xyz))) > MAX_COORDINATE_M:
        raise ValueError("invalid non-finite mesh points")
    arrays = {
        name: _checked_index_array(_dataset(handle, name), f"HDF5 {name}")
        for name in _INDEX_DATASETS
    }
    face_offsets = arrays["face_offsets"]
    face_vertices = arrays["face_vertices"]
    cell_offsets = arrays["cell_offsets"]
    cell_faces = arrays["cell_faces"]
    owner = arrays["owner"]
    neighbour = arrays["neighbour"]
    n_cells = _attr_count(handle.attrs, "n_cells")
    n_faces = len(owner)
    if "n_faces" in handle.attrs and _attr_count(handle.attrs, "n_faces") != n_faces:
        raise ValueError("invalid HDF5 n_faces")
    if "n_points" in handle.attrs and _attr_count(handle.attrs, "n_points") != len(xyz):
        raise ValueError("invalid HDF5 n_points")
    if (
        n_faces < 1
        or len(neighbour) != n_faces
        or len(face_offsets) != n_faces + 1
        or len(cell_offsets) != n_cells + 1
        or int(face_offsets[0]) != 0
        or int(face_offsets[-1]) != len(face_vertices)
        or int(cell_offsets[0]) != 0
        or int(cell_offsets[-1]) != len(cell_faces)
        or np.any(np.diff(face_offsets) < 3)
        or np.any(np.diff(cell_offsets) < 4)
    ):
        raise ValueError("inconsistent cell/face CSR geometry")
    if (
        np.any(face_vertices < 0)
        or np.any(face_vertices >= len(xyz))
        or np.any(cell_faces < 0)
        or np.any(cell_faces >= n_faces)
        or np.any(owner < 0)
        or np.any(owner >= n_cells)
        or np.any(neighbour < -1)
        or np.any(neighbour >= n_cells)
        or np.any(owner == neighbour)
        or not np.any(neighbour >= 0)
    ):
        raise ValueError("inconsistent cell/face CSR geometry")
    # A repeated vertex in one face, or cell_faces incoherent with
    # owner/neighbour, used to seed centres/normals from the wrong cells
    # while every length check still passed.
    face_of_vertex = np.repeat(
        np.arange(n_faces, dtype=np.int64), np.diff(face_offsets)
    )
    if np.unique(face_of_vertex * len(xyz) + face_vertices).size != len(face_vertices):
        raise ValueError("inconsistent cell/face CSR geometry")
    entry_cell = np.repeat(np.arange(n_cells, dtype=np.int64), np.diff(cell_offsets))
    incidence = np.bincount(cell_faces, minlength=n_faces)
    if (
        not np.array_equal(incidence, 1 + (neighbour >= 0).astype(np.int64))
        or np.any(
            (owner[cell_faces] != entry_cell) & (neighbour[cell_faces] != entry_cell)
        )
        or np.unique(entry_cell * n_faces + cell_faces).size != len(cell_faces)
    ):
        raise ValueError("inconsistent cell/face CSR geometry")
    centres = np.empty((n_cells, 3))
    for i in range(n_cells):
        face_ids = cell_faces[cell_offsets[i] : cell_offsets[i + 1]]
        verts = np.unique(
            np.concatenate(
                [face_vertices[face_offsets[j] : face_offsets[j + 1]] for j in face_ids]
            )
        )
        if len(verts) < 4:
            raise ValueError("inconsistent cell/face CSR geometry")
        centres[i] = xyz[verts].mean(axis=0)
    face_centres = np.empty((n_faces, 3))
    sf = np.empty((n_faces, 3))
    for i in range(n_faces):
        verts = xyz[face_vertices[face_offsets[i] : face_offsets[i + 1]]]
        face_centres[i] = verts.mean(axis=0)
        normal = 0.5 * np.sum(np.cross(verts, np.roll(verts, -1, axis=0)), axis=0)
        toward = (
            centres[neighbour[i]] - centres[owner[i]]
            if neighbour[i] >= 0
            else face_centres[i] - centres[owner[i]]
        )
        alignment = float(np.dot(normal, toward))
        if not math.isfinite(alignment) or alignment == 0.0:
            raise ValueError("degenerate face normal")
        if alignment < 0:
            normal = -normal
        norm = float(np.linalg.norm(normal))
        if not math.isfinite(norm) or norm <= 1e-19:
            raise ValueError("degenerate face normal")
        sf[i] = normal
    if not (
        np.all(np.isfinite(centres))
        and np.all(np.isfinite(face_centres))
        and np.all(np.isfinite(sf))
    ):
        raise ValueError("inconsistent cell/face CSR geometry")
    patches = _parse_patches(
        handle,
        arrays["patch_face_ids"],
        arrays["patch_face_offsets"],
        neighbour,
        n_faces,
    )
    return {
        "centres": centres,
        "face_centres": face_centres,
        "sf": sf,
        "owner": owner,
        "nb": neighbour,
        "patches": patches,
    }


def _profile(
    xy: np.ndarray,
    wall_face_xy: np.ndarray,
    *,
    delta_h: float = 1.5,
    ramp_start_h: float = -110.0,
    ramp_end_h: float = -4.0,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Bounded 1/7-power BL surrogate, with inlet uniform and mass per x-slice.

    This is *not* the Driver--Seegmiller measured inlet profile; tests must
    reject physical qualification without a separately verified profile.
    """
    delta = _delta_h(delta_h)
    ramp_start = _finite_float(ramp_start_h)
    ramp_end = _finite_float(ramp_end_h)
    if (
        ramp_start is None
        or ramp_end is None
        or not -1000.0 <= ramp_start < ramp_end <= 1000.0
    ):
        raise ValueError("invalid BL ramp parameters")
    xy = _checked_float_array(xy, "cell centres", columns=2)
    wall_face_xy = _checked_float_array(wall_face_xy, "wall face centres", columns=2)
    if (
        len(xy) < 1
        or len(wall_face_xy) < 1
        or float(np.max(np.abs(xy))) > MAX_COORDINATE_M
        or float(np.max(np.abs(wall_face_xy))) > MAX_COORDINATE_M
    ):
        raise ValueError("invalid cell centres")
    x, y = xy.T
    xh = x / H
    yh = y / H
    ylo = np.where(xh < 0.0, 1.0, 0.0)
    h = 9.0 - ylo
    if np.any((yh <= ylo) | (yh >= 9.0)):
        raise ValueError("cell centre outside physical channel")
    # Smooth step to avoid discontinuous acceleration at the startup patch.
    t = np.clip((xh - ramp_start) / (ramp_end - ramp_start), 0.0, 1.0)
    ramp = t * t * (3.0 - 2.0 * t)

    def transverse_factor(eta, low):
        d = np.minimum(eta - low, 9.0 - eta)
        return np.minimum(1.0, np.maximum(d, 0.0) / delta) ** (1.0 / 7.0)

    shape = (1.0 - ramp) + ramp * transverse_factor(yh, ylo)
    # Integrate the same 1/7-power profile to preserve inlet volumetric flow.
    eta = np.linspace(0.0, 1.0, 129)
    sample_y = ylo[:, None] + h[:, None] * eta[None, :]
    sample = (1.0 - ramp[:, None]) + ramp[:, None] * transverse_factor(
        sample_y, ylo[:, None]
    )
    integral = np.trapezoid(sample, eta, axis=1) * h
    ux = VELOCITY * 8.0 * shape / integral
    if not np.all(np.isfinite(ux)) or np.any(ux <= 0):
        raise ValueError("nonphysical initial velocity profile")
    # Actual nearest wall distance includes vertical step and both flat walls.
    wall_dist = cKDTree(wall_face_xy).query(xy, k=1)[0]
    if not np.all(np.isfinite(wall_dist)) or np.any(wall_dist <= 0):
        raise ValueError("invalid sampled wall distance")
    # Damped positive turbulence in near-wall cells, consistent with k -> 0.
    # omega is first-cell oriented and capped to prevent singular seeds.
    damper = np.minimum(1.0, wall_dist / (delta * H))
    k = np.maximum(1e-10, K_IN * damper**2)
    omega = np.maximum(OMEGA_IN, 6.0 * NU / (0.075 * wall_dist**2))
    omega = np.minimum(omega, 1.0e9)
    # Startup boundary is symmetry: do not invent a wall layer there.
    k[xh < ramp_start] = K_IN
    omega[xh < ramp_start] = OMEGA_IN
    if not (
        np.all(np.isfinite(k))
        and np.all(k > 0)
        and np.all(np.isfinite(omega))
        and np.all(omega > 0)
    ):
        raise ValueError("nonphysical initial velocity profile")
    return np.column_stack((ux, np.zeros(len(ux)), np.zeros(len(ux)))), k, omega


def _raw_flux(geo: dict, u: np.ndarray) -> np.ndarray:
    owner = geo["owner"]
    nb = geo["nb"]
    sf = geo["sf"]
    u = _checked_float_array(u, "initial velocity", columns=3)
    if len(u) < 1:
        raise ValueError("invalid initial velocity")
    nf = len(owner)
    phi = np.zeros(nf)
    interior = nb >= 0
    phi[interior] = RHO * np.einsum(
        "ij,ij->i", 0.5 * (u[owner[interior]] + u[nb[interior]]), sf[interior]
    )
    # Boundary faces come from actual boundary contracts, not from ghosts.
    if "inlet" not in geo["patches"] or "outlet" not in geo["patches"]:
        raise ValueError("inlet and outlet patches required")
    inlet = geo["patches"]["inlet"]
    outlet = geo["patches"]["outlet"]
    if len(inlet) < 1 or len(outlet) < 1 or np.any(sf[inlet, 0] >= 0):
        raise ValueError("inlet and outlet patches required")
    phi[inlet] = RHO * VELOCITY * sf[inlet, 0]
    phi[outlet] = RHO * np.einsum("ij,ij->i", u[owner[outlet]], sf[outlet])
    # Everything else: wall, symmetry or front/back EMPTY => impermeable.
    if not np.all(np.isfinite(phi)):
        raise ValueError("non-finite initial mass flux")
    return phi


def _checked_topology(
    owner: object, nb: object, n: object
) -> tuple[np.ndarray, np.ndarray, int]:
    if type(n) is not int or not 1 <= n <= MAX_MESH_ELEMENTS:
        raise ValueError("invalid cell count")
    owner = _checked_index_array(owner, "owner")
    nb = _checked_index_array(nb, "neighbour")
    if (
        len(owner) < 1
        or len(nb) != len(owner)
        or np.any(owner < 0)
        or np.any(owner >= n)
        or np.any(nb < -1)
        or np.any(nb >= n)
        or np.any(owner == nb)
    ):
        raise ValueError("invalid owner/neighbour topology")
    return owner, nb, n


def divergence(
    owner: np.ndarray, nb: np.ndarray, phi: np.ndarray, n: int
) -> np.ndarray:
    owner, nb, n = _checked_topology(owner, nb, n)
    phi = _checked_float_array(phi, "face mass flux")
    if len(phi) != len(owner):
        raise ValueError("invalid face mass flux")
    acc = np.bincount(owner, weights=phi, minlength=n)
    inside = nb >= 0
    acc -= np.bincount(nb[inside], weights=phi[inside], minlength=n)
    if not np.all(np.isfinite(acc)):
        raise ValueError("non-finite flux divergence")
    return acc


def project_mass_flux(geo: dict, raw: np.ndarray, n: int) -> tuple[np.ndarray, dict]:
    """Dirichlet-outlet FV potential projection preserving fixed boundary fluxes.

    Internal phi' = phi + c*(psi_owner - psi_neighbour); outlet psi_B=0.
    L psi = -D phi; L is SPD if every component is outlet-connected.
    """
    if type(geo) is not dict or not {
        "owner",
        "nb",
        "sf",
        "centres",
        "face_centres",
        "patches",
    } <= set(geo):
        raise ValueError("invalid projection geometry")
    o, nb, n = _checked_topology(geo["owner"], geo["nb"], n)
    sf = _checked_float_array(geo["sf"], "face area vectors", columns=3)
    cen = _checked_float_array(geo["centres"], "cell centres", columns=3)
    fc = _checked_float_array(geo["face_centres"], "face centres", columns=3)
    raw = _checked_float_array(raw, "raw face mass flux")
    patches = geo["patches"]
    if type(patches) is not dict or "inlet" not in patches or "outlet" not in patches:
        raise ValueError("inlet and outlet patches required")
    inlet = _checked_index_array(patches["inlet"], "inlet patch")
    outlet = _checked_index_array(patches["outlet"], "outlet patch")
    if (
        len(sf) != len(o)
        or len(fc) != len(o)
        or len(cen) != n
        or len(raw) != len(o)
        or len(inlet) < 1
        or len(outlet) < 1
        or np.any(inlet < 0)
        or np.any(inlet >= len(o))
        or np.any(outlet < 0)
        or np.any(outlet >= len(o))
        or np.any(nb[inlet] >= 0)
        or np.any(nb[outlet] >= 0)
        or np.intersect1d(inlet, outlet).size
        or np.unique(inlet).size != len(inlet)
        or np.unique(outlet).size != len(outlet)
    ):
        raise ValueError("invalid projection geometry")
    inside = np.flatnonzero(nb >= 0)
    if not len(inside):
        raise ValueError("invalid projection geometry")
    norms = np.linalg.norm(sf, axis=1)
    dist = np.linalg.norm(cen[nb[inside]] - cen[o[inside]], axis=1)
    dist_out = np.linalg.norm(fc[outlet] - cen[o[outlet]], axis=1)
    if (
        not np.all(np.isfinite(norms))
        or np.any(norms <= 0)
        or not np.all(np.isfinite(dist))
        or np.any(dist <= 0)
        or not np.all(np.isfinite(dist_out))
        or np.any(dist_out <= 0)
    ):
        raise ValueError("nonpositive projection distance")
    c_int = RHO * norms[inside] / dist
    c_out = RHO * norms[outlet] / dist_out
    if not (
        np.all(np.isfinite(c_int))
        and np.all(c_int > 0)
        and np.all(np.isfinite(c_out))
        and np.all(c_out > 0)
    ):
        raise ValueError("nonpositive projection distance")
    ii = np.r_[o[inside], nb[inside], o[inside], nb[inside], o[outlet]]
    jj = np.r_[o[inside], nb[inside], nb[inside], o[inside], o[outlet]]
    data = np.r_[c_int, c_int, -c_int, -c_int, c_out]
    L = coo_matrix((data, (ii, jj)), shape=(n, n)).tocsc()
    rhs = -divergence(o, nb, raw, n)
    diag = L.diagonal()
    if np.any(diag <= 0) or not np.isfinite(diag).all():
        raise ValueError("nonpositive sparse projection diagonal")
    s = np.sqrt(diag)
    A = diags(1 / s) @ L @ diags(1 / s)
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("error", MatrixRankWarning)
            factor = splu(A.tocsc())
    except (RuntimeError, MatrixRankWarning) as exc:
        raise ArithmeticError("singular initial FV projection") from exc

    def solve(r):
        return factor.solve(r / s) / s

    psi = solve(rhs)
    # Iterative refinement on the original physical-scale linear equations.
    for _ in range(3):
        rr = rhs - L @ psi
        if np.max(np.abs(rr)) <= 1e-13 * max(1.0, np.max(np.abs(rhs))):
            break
        psi += solve(rr)
    phi = raw.copy()
    phi[inside] += c_int * (psi[o[inside]] - psi[nb[inside]])
    phi[outlet] += c_out * psi[o[outlet]]
    before = divergence(o, nb, raw, n)
    after = (
        divergence(o, nb, phi, n) if np.all(np.isfinite(phi)) else np.array([np.nan])
    )
    btotal = max(1e-30, np.sum(np.abs(raw[inlet])))
    diag_report = {
        "before_l1_kg_s": float(np.sum(np.abs(before))),
        "after_l1_kg_s": float(np.sum(np.abs(after))),
        "normalized_after_l1": float(np.sum(np.abs(after)) / btotal),
        "after_linf_kg_s": float(np.max(np.abs(after))),
        "linear_backward_error": float(
            np.linalg.norm(L @ psi - rhs, np.inf)
            / max(np.linalg.norm(rhs, np.inf), 1e-30)
        ),
        "inlet_kg_s": float(np.sum(phi[inlet])),
        "outlet_kg_s": float(np.sum(phi[outlet])),
        "max_flux_change_kg_s": float(np.max(np.abs(phi - raw))),
        "boundary_immutable": bool(np.array_equal(phi[inlet], raw[inlet])),
        "n_cells": n,
    }
    # Gate on actual face divergence, NOT on the scalar solver's claim of
    # convergence. ``not (x <= gate)`` fails closed on NaN, where the
    # previous ``x > gate`` comparison let a NaN flux through to disk.
    finite = all(
        math.isfinite(value)
        for key, value in diag_report.items()
        if key not in ("boundary_immutable", "n_cells")
    )
    if (
        not finite
        or not np.all(np.isfinite(phi))
        or not diag_report["normalized_after_l1"] <= 1.0e-7
        or not diag_report["boundary_immutable"]
    ):
        raise ArithmeticError(
            f"initial FV projection failed physical flux gate: {diag_report}"
        )
    return phi, diag_report


def _signature(info: os.stat_result) -> tuple[int, int, int, int]:
    return (info.st_dev, info.st_ino, info.st_size, info.st_mtime_ns)


def _discard_created(path_text: str, created: os.stat_result) -> None:
    """Remove a partial output we created, only if it is still that file."""
    try:
        current = os.stat(path_text)
        if (created.st_dev, created.st_ino) == (current.st_dev, current.st_ino):
            os.unlink(path_text)
    except OSError:
        pass


def _create_exclusive(path_text: str, flags: int, label: str) -> int:
    parent = os.path.dirname(path_text)
    if parent:
        try:
            os.makedirs(parent, exist_ok=True)
        except OSError as exc:
            raise ValueError(f"{label} directory cannot be created") from exc
    try:
        return os.open(
            path_text,
            flags | os.O_CREAT | os.O_EXCL | os.O_NONBLOCK,
            0o644,
        )
    except FileExistsError as exc:
        raise ValueError(
            "destination must be a new, absent HDF5 file"
            if label == "destination"
            else "hybrid report already exists; refusing to overwrite"
        ) from exc
    except OSError as exc:
        raise ValueError(f"{label} cannot be created") from exc


def _hash_stream(stream) -> tuple[str, int]:
    digest = hashlib.sha256()
    total = 0
    stream.seek(0)
    while True:
        chunk = stream.read(1 << 20)
        if not chunk:
            break
        digest.update(chunk)
        total += len(chunk)
    return digest.hexdigest(), total


def initialise_case(
    source: Path,
    destination: Path,
    *,
    delta_h: float = 1.5,
    sst_style: str = "wall_aware",
) -> dict:
    delta = _delta_h(delta_h)
    if type(sst_style) is not str or sst_style not in _SST_STYLES:
        raise ValueError("unsupported SST initialization style")
    source_text = _path_text(source, "source")
    destination_text = _path_text(destination, "destination")
    sidecar_text = str(Path(destination_text).with_suffix(".hybrid.json"))
    if destination_text == source_text:
        raise ValueError("destination must be a new, absent HDF5 file")
    if os.path.lexists(destination_text):
        raise ValueError("destination must be a new, absent HDF5 file")
    if os.path.lexists(sidecar_text):
        raise ValueError("hybrid report already exists; refusing to overwrite")
    try:
        descriptor = os.open(source_text, os.O_RDONLY | os.O_NONBLOCK)
    except OSError as exc:
        raise ValueError("source: missing or unreadable file") from exc
    created_destination: os.stat_result | None = None
    created_sidecar: os.stat_result | None = None
    try:
        before = os.fstat(descriptor)
        if not stat.S_ISREG(before.st_mode) or before.st_size > MAX_CASE_BYTES:
            raise ValueError("source: not a bounded regular file")
        source_stream = os.fdopen(descriptor, "rb")
        descriptor = -1
        with source_stream:
            try:
                with h5py.File(source_stream, "r") as handle:
                    if "fields" in handle:
                        raise ValueError(
                            "source case already has fields; refusing to modify"
                        )
                    geo = _geometry(handle)
            except ValueError:
                raise
            except (OSError, KeyError, TypeError, RuntimeError) as exc:
                raise ValueError("source: unreadable or corrupt HDF5 file") from exc
            n = len(geo["centres"])
            walls = np.concatenate(
                [geo["patches"][patch] for patch in ("lowerWall", "upperWall")]
            )
            u, k, omega = _profile(
                geo["centres"][:, :2], geo["face_centres"][walls, :2], delta_h=delta
            )
            precursor_evidence = None
            if sst_style in ("precursor_1d", "precursor_1d_u_only"):
                # This is a numerically solved, *fully developed channel*
                # precursor, not a claimed x-marching boundary layer or
                # measured NASA inflow. Keep the declared uniform inlet
                # condition at x/H=-130; transition the initial field only
                # between -110 and the upstream step station.
                from scripts.solve_th03_precursor_1d import (
                    PrecursorControls,
                    solve_precursor,
                )

                precursor = solve_precursor(PrecursorControls())
                if (
                    type(precursor) is not dict
                    or type(precursor.get("diagnostics")) is not dict
                ):
                    raise ArithmeticError("invalid 1D SST precursor evidence")
                precursor_evidence = precursor["diagnostics"]
                if precursor_evidence.get("converged") is not True:
                    raise ArithmeticError(
                        "unconverged 1D SST precursor cannot seed TH-03"
                    )
                try:
                    json.dumps(precursor_evidence, allow_nan=False)
                except (TypeError, ValueError) as exc:
                    raise ArithmeticError("invalid 1D SST precursor evidence") from exc
                stations = {
                    key: _checked_float_array(precursor.get(key), f"precursor {key}")
                    for key in ("y", "U", "k", "omega")
                }
                if (
                    len(stations["y"]) < 2
                    or any(
                        len(values) != len(stations["y"])
                        for values in stations.values()
                    )
                    or np.any(np.diff(stations["y"]) <= 0)
                    or np.any(stations["k"] <= 0)
                    or np.any(stations["omega"] <= 0)
                ):
                    raise ArithmeticError("invalid 1D SST precursor evidence")
                yy = geo["centres"][:, 1] - H
                xx = geo["centres"][:, 0] / H
                upstream = xx < 0.0
                # First reach the fully-developed 1D channel state before
                # the step. Downstream, advect an initial memory of the
                # incoming channel state; a sharp reset to the old
                # surrogate at x=0 introduces an artificial k/omega jump
                # unrelated to the actual separated-flow physics.
                t = np.clip((xx + 110.0) / 106.0, 0.0, 1.0)
                w = t * t * (3.0 - 2.0 * t)
                downstream = np.maximum(xx, 0.0)
                y_over_h = geo["centres"][:, 1] / H
                # The channel precursor is valid only for y/H in [1,9];
                # seed the newly exposed lower cavity from the original
                # post-step surrogate.
                bottom_gate = np.clip((y_over_h - 1.0) / 0.5, 0.0, 1.0)
                bottom_gate = bottom_gate * bottom_gate * (3.0 - 2.0 * bottom_gate)
                w[~upstream] = (
                    np.exp(-downstream[~upstream] / 8.0) * bottom_gate[~upstream]
                )
                # Interpolate from the 1D FV cell-centre state. Reject
                # extrapolated stations, since they would silently break
                # the 1D wall contract.
                if np.any(upstream & ((yy < 0.0) | (yy > 8.0 * H))):
                    raise ValueError(
                        "1D precursor station lies outside upstream channel"
                    )
                sample = np.clip(yy, stations["y"][0], stations["y"][-1])
                ux = np.interp(sample, stations["y"], stations["U"])
                kval = np.interp(sample, stations["y"], stations["k"])
                wval = np.interp(sample, stations["y"], stations["omega"])
                u[:, 0] = (1.0 - w) * u[:, 0] + w * ux
                if sst_style == "precursor_1d":
                    k[:] = (1.0 - w) * k + w * kval
                    omega[:] = (1.0 - w) * omega + w * wval
                if not (
                    np.isfinite(u).all()
                    and np.isfinite(k).all()
                    and np.isfinite(omega).all()
                    and np.all(k > 0.0)
                    and np.all(omega > 0.0)
                ):
                    raise ArithmeticError("invalid interpolated precursor state")
            if sst_style == "soft_wall":
                # Reduce the severity of near-wall initial gradients, not
                # the final SST BC.
                k = np.sqrt(k * K_IN)
                omega = np.sqrt(omega * OMEGA_IN)
            elif sst_style == "uniform":
                k = np.full(n, K_IN)
                omega = np.full(n, OMEGA_IN)
            if not (
                u.shape == (n, 3)
                and k.shape == (n,)
                and omega.shape == (n,)
                and np.isfinite(u).all()
                and np.isfinite(k).all()
                and np.isfinite(omega).all()
                and np.all(k > 0.0)
                and np.all(omega > 0.0)
            ):
                raise ArithmeticError("invalid initial SST state")
            phi_raw = _raw_flux(geo, u)
            phi, report = project_mass_flux(geo, phi_raw, n)
            # Hash the exact descriptor the geometry was read from, and
            # refuse a source that changed under us: the reported hash
            # must describe the bytes copied into the destination.
            source_sha256, source_bytes = _hash_stream(source_stream)
            if (
                source_bytes != before.st_size
                or _signature(os.fstat(source_stream.fileno())) != _signature(before)
                or _signature(os.stat(source_text)) != _signature(before)
            ):
                raise ValueError("source: file changed while being read")
            report.update(
                {
                    "source_sha256": source_sha256,
                    "output_case": destination_text,
                    "fields_imported": ["U", "k", "omega", "mdot"],
                    "velocity_range_m_s": [
                        float(np.min(u[:, 0])),
                        float(np.max(u[:, 0])),
                    ],
                    "k_range_m2_s2": [float(np.min(k)), float(np.max(k))],
                    "omega_range_s_inverse": [
                        float(np.min(omega)),
                        float(np.max(omega)),
                    ],
                    "initialisation": (
                        "1D channel U/k/omega plus face-flux projection"
                        if sst_style == "precursor_1d"
                        else "1D channel U plus UNVERIFIED k/omega surrogate and face-flux projection"
                        if sst_style == "precursor_1d_u_only"
                        else "per-mesh BL surrogate plus sparse mass-flux projection"
                    ),
                    "sst_style": sst_style,
                    "profile_validation": (
                        "1D_U_K_OMEGA_DISCRETE_CERTIFIED_NOT_2D_QUALIFIED"
                        if sst_style == "precursor_1d"
                        else "1D_U_DISCRETE_CERTIFIED_K_OMEGA_UNVERIFIED_NOT_2D_QUALIFIED"
                        if sst_style == "precursor_1d_u_only"
                        else "NOT_QUALIFIED"
                    ),
                    "precursor_1d_evidence": precursor_evidence,
                    "solver_flags": [
                        "--initial-velocity-field",
                        "--initial-sst-fields",
                        "--initial-face-mass-flux",
                        "--experimental-sst",
                    ],
                    "caveat": "Projected flux is a startup state, not a converged RANS solution; near-wall omega is approximate.",
                }
            )
            # Serialise strictly before creating anything: a report that
            # cannot be written must not leave an orphan destination that
            # then blocks every retry.
            try:
                payload = (json.dumps(report, indent=2, allow_nan=False) + "\n").encode(
                    "utf-8"
                )
            except (TypeError, ValueError) as exc:
                raise ValueError("hybrid report is not strict JSON") from exc
            if len(payload) > MAX_REPORT_BYTES:
                raise ValueError("hybrid report exceeds size bound")
            destination_descriptor = _create_exclusive(
                destination_text, os.O_RDWR, "destination"
            )
            created_destination = os.fstat(destination_descriptor)
            destination_stream = os.fdopen(destination_descriptor, "r+b")
            with destination_stream:
                copied_sha256, copied_bytes = _copy_stream(
                    source_stream, destination_stream
                )
                if (
                    copied_sha256 != source_sha256
                    or copied_bytes != source_bytes
                    or _signature(os.fstat(source_stream.fileno()))
                    != _signature(before)
                ):
                    raise ValueError("source: file changed while being read")
                destination_stream.flush()
                destination_stream.seek(0)
                try:
                    with h5py.File(destination_stream, "r+") as handle:
                        handle.require_group("fields").require_group(
                            "vector"
                        ).create_dataset("U", data=u, compression="gzip")
                        scalar = handle["fields"].require_group("scalar")
                        scalar.create_dataset("k", data=k, compression="gzip")
                        scalar.create_dataset("omega", data=omega, compression="gzip")
                        handle["fields"].require_group("face").create_dataset(
                            "mdot", data=phi, compression="gzip"
                        )
                        # The velocity-only variant DOES NOT import
                        # certified 1D SST fields: do not label its
                        # k/omega as a verified precursor.
                        handle.attrs["hybrid_initialisation"] = (
                            "self_grid_channel_1d_U_k_omega_precursor_v2"
                            if sst_style == "precursor_1d"
                            else "self_grid_channel_1d_U_only_SST_surrogate_v2"
                            if sst_style == "precursor_1d_u_only"
                            else "self_grid_BL_SST_FV_flux_projection_v1"
                        )
                        handle.attrs["hybrid_qualification"] = "NOT_QUALIFIED"
                        handle.attrs["hybrid_inlet_profile"] = (
                            "CONVERGED_1D_CHANNEL_NOT_MEASURED_BFS_INFLOW"
                            if sst_style in ("precursor_1d", "precursor_1d_u_only")
                            else "UNVERIFIED_turbulent_BL_surrogate"
                        )
                except (OSError, RuntimeError) as exc:
                    raise ValueError("destination case cannot be written") from exc
                destination_stream.flush()
                os.fsync(destination_stream.fileno())
            sidecar_descriptor = _create_exclusive(
                sidecar_text, os.O_WRONLY, "hybrid report"
            )
            created_sidecar = os.fstat(sidecar_descriptor)
            with os.fdopen(sidecar_descriptor, "wb") as sidecar_stream:
                sidecar_stream.write(payload)
                sidecar_stream.flush()
                os.fsync(sidecar_stream.fileno())
    except BaseException:
        if created_sidecar is not None:
            _discard_created(sidecar_text, created_sidecar)
        if created_destination is not None:
            _discard_created(destination_text, created_destination)
        raise
    finally:
        if descriptor >= 0:
            os.close(descriptor)
    return report


def _copy_stream(source_stream, destination_stream) -> tuple[str, int]:
    digest = hashlib.sha256()
    total = 0
    source_stream.seek(0)
    while True:
        chunk = source_stream.read(1 << 20)
        if not chunk:
            break
        destination_stream.write(chunk)
        digest.update(chunk)
        total += len(chunk)
    return digest.hexdigest(), total


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--delta-h", type=float, default=1.5)
    parser.add_argument(
        "--sst-style",
        choices=_SST_STYLES,
        default="wall_aware",
    )
    args = parser.parse_args()
    try:
        report = initialise_case(
            args.case, args.output, delta_h=args.delta_h, sst_style=args.sst_style
        )
        payload = json.dumps(report, indent=2, allow_nan=False)
    except (ArithmeticError, OSError, ValueError) as exc:
        print(f"TH-03 hybrid initialisation ERROR: {exc}", file=sys.stderr)
        return 2
    print(payload)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
