"""CFDX HDF5 case writer — writes case.cfdx.h5 from a ConversionResult.

This module bridges the Python conversion layer and the C++ thin-wrapper
adapters.  After the Python adapter populates a ``ConversionResult``
(mesh + setup + fields + GapAnalysis), this writer serialises it to the
CFDX HDF5 interchange format (``case.cfdx.h5``) that the C++ side reads
with ``read_case_cfdx_h5()``.

The mesh is stored in CFDX CSR (compressed-sparse-row) topology order so
that the C++ reader (``cfdx::io::read_mesh_hdf5``) can ingest it directly.
"""

from __future__ import annotations

import hashlib
import json
import os
import pathlib
import stat
import tempfile
import unicodedata

import h5py
import numpy as np

from cfdx.io.gap_analysis import GapAnalysis
from cfdx.io.interfaces import ConversionResult
from cfdx.io.schema import CFDX_SCHEMA_VERSION, CaseSetup, Severity, SourceInfo

# Bounds mirror the downstream consumers, so the writer never emits a case
# file its own readers reject: text/collections as in io/schema.py,
# io/interfaces.py and mesh_model.py (4096 chars, 100k entries/patches),
# topology/field element cap as in mesh_model.py/converter.py (100M), and
# the converter re-read limit for JSON attributes (16 MiB).  Gap detail
# keeps the gap_analysis bound (16384).
_MAX_TEXT_CHARS = 4096
_MAX_DETAIL_CHARS = 16384
_MAX_ITEMS = 100_000
_MAX_ELEMENTS = 100_000_000
_MAX_JSON_CHARS = 16_777_216
_MAX_PATH_CHARS = 4096
_MAX_COMPONENT_BYTES = 255
_MAX_DEPTH = 32
_UNCLEAN_CATEGORIES = frozenset({"Cc", "Cf", "Cs", "Zl", "Zp"})
_NP_INT_TYPES = frozenset(
    {
        np.int8,
        np.int16,
        np.int32,
        np.int64,
        np.uint8,
        np.uint16,
        np.uint32,
        np.uint64,
    }
)
_NP_FLOAT_TYPES = frozenset({np.float16, np.float32, np.float64, np.longdouble})

_ELEMENT_FACES: dict[str, list[list[int]]] = {
    "tetra": [[1, 2, 3], [0, 3, 2], [0, 1, 3], [0, 2, 1]],
    "hexahedron": [
        [0, 3, 2, 1],
        [4, 5, 6, 7],
        [0, 1, 5, 4],
        [1, 2, 6, 5],
        [2, 3, 7, 6],
        [0, 4, 7, 3],
    ],
    "wedge": [[0, 2, 1], [3, 5, 4], [0, 1, 4, 3], [1, 2, 5, 4], [0, 3, 5, 2]],
    "pyramid": [[0, 3, 2, 1], [0, 1, 4], [1, 2, 4], [2, 3, 4], [0, 4, 3]],
    # A 2D triangle is a volumetric element whose faces are its three
    # boundary edges. The C++ reader's CSR builder expects the same edge
    # decomposition so internal edges (shared by two triangles) resolve to
    # neighbour != -1 and boundary edges resolve to neighbour == -1. Without
    # this every triangle is treated as an isolated boundary face, which
    # inflates the boundary-face count far beyond the source mesh's own
    # boundary markers and leaves no named patch for the solver to match.
    "triangle": [[0, 1], [1, 2], [2, 0]],
    "quad": [[0, 1, 2, 3]],
}

# Root attribute naming the on-disk interchange layout. The C++ reader does not
# currently validate it, but mesh importers and tooling key off it.
CFDX_HDF5_FORMAT = "CFDX-HDF5-mesh-v1"

# FNV-1a parameters. The offset basis is intentionally *not* the full 64-bit
# FNV basis (14695981039346656037): the C++ reader in
# src/cfdx/io/hdf5/hdf5_reader.cpp seeds its hashes with a truncated constant,
# and these values must match it byte-for-byte or integrity checks fail.
_FNV_OFFSET_BASIS = 1469598103934665603
_FNV_PRIME = 1099511628211
_UINT64_MASK = 0xFFFFFFFFFFFFFFFF

# Boundary patch types, mirroring cfdx::core::PatchType.
_PATCH_TYPE_WALL = 0
_PATCH_TYPE_CODES = {
    "wall": 0,
    "inlet": 1,
    "outlet": 2,
    "symmetry": 3,
    "symmetryplane": 3,
    "cyclic": 4,
    "cyclicami": 4,
    "cyclicacmi": 4,
    "processor": 5,
    "empty": 6,
    "patch": 7,
    "unknown": 7,
}

_TYPE_ALIASES: dict[str, str] = {
    "tetrahedron": "tetra",
    "tetra": "tetra",
    "hexahedron": "hexahedron",
    "hex": "hexahedron",
    "wedge": "wedge",
    "prism": "wedge",
    "pyramid": "pyramid",
    "triangle": "triangle",
    "tri": "triangle",
    "quad": "quad",
    "quadrilateral": "quad",
}


def _check_text(
    value: object,
    label: str,
    *,
    allow_empty: bool = True,
    limit: int = _MAX_TEXT_CHARS,
    clean: bool = True,
) -> str:
    """Return ``value`` as exact bounded text HDF5 can store.

    Non-strings used to be stored with whatever HDF5 type h5py guessed
    (an ``int`` solver became an integer attribute), surrogates crashed
    mid-write, and unbounded/control text was emitted for capped
    consumers (mesh_model, converter re-read) to reject.  A str subclass
    is judged through the exact ``str`` slot, so hostile
    ``__contains__``/``__eq__``/``encode`` hooks never run, and the
    rejected value is never echoed (it can be arbitrarily long).
    """
    if not isinstance(value, str):
        raise ValueError(f"{label} must be a string")  # noqa: TRY004
    exact = str.__str__(value)
    if len(exact) > limit:
        raise ValueError(f"{label} exceeds {limit} characters")
    if not allow_empty and not exact:
        raise ValueError(f"{label} must not be empty")
    if "\x00" in exact:
        raise ValueError(f"{label} contains a NUL character")
    if clean and any(
        unicodedata.category(char) in _UNCLEAN_CATEGORIES for char in exact
    ):
        raise ValueError(f"{label} must not contain control or format characters")
    try:
        exact.encode("utf-8")
    except UnicodeEncodeError as exc:
        raise ValueError(f"{label} is not encodable as UTF-8") from exc
    return exact


def _check_patch_name(value: object) -> str:
    """Validate a boundary patch name for the ``boundary_patches`` metadata.

    Mirrors mesh_model's patch-name contract (no whitespace at all, no
    control/format characters, at most 4096 chars): names with spaces or
    bidi marks used to be written and then rejected on re-read.
    """
    name = _check_text(value, "boundary patch name", allow_empty=False)
    if ":" in name or ";" in name or any(char.isspace() for char in name):
        raise ValueError(
            "boundary patch name is empty or contains ':', ';' or "
            "whitespace, which the boundary_patches metadata cannot encode"
        )
    return name


def _patch_type_code(value: object, patch_name: str) -> int:
    """Map an adapter patch type to its code; unknown types stay unknown.

    An unrecognised type (e.g. OpenFOAM ``mappedPatch``) used to fall back
    to wall, silently turning the patch into a no-slip boundary.
    """
    exact = _check_text(value, f"boundary patch {patch_name!r} type")
    return _PATCH_TYPE_CODES.get(exact.strip().lower(), _PATCH_TYPE_CODES["unknown"])


def _raw_array(value: object, label: str) -> np.ndarray:
    """Materialise ``value`` rejecting masked/bool/text/complex/object data.

    ``np.asarray(..., dtype=np.float64)`` silently coerced booleans and
    numeric strings, discarded imaginary parts and unmasked masked arrays,
    so corrupt adapter output was written as if it were real data.
    """
    if isinstance(value, np.ma.MaskedArray):
        raise ValueError(f"{label} is a masked array; masked values cannot be written")  # noqa: TRY004
    if type(value) in (list, tuple):
        # np.asarray promotes [True, 0] to int64 and [True, 1.0] to float64,
        # hiding booleans (and strings/complex) inside otherwise numeric
        # lists, so check the leaves before converting.  Exact containers
        # and leaves only (subclass hooks must not run), depth-capped so
        # a self-referential list terminates, leaf-capped so validation
        # never allocates beyond the consumer element bound.
        leaves = 0
        stack: list[tuple[object, int]] = [(value, 0)]
        while stack:
            item, depth = stack.pop()
            if type(item) in (list, tuple):
                if depth > _MAX_DEPTH:
                    raise ValueError(f"{label} is nested too deeply")
                stack.extend((child, depth + 1) for child in item)
            elif type(item) in (int, float) or type(item) in (
                _NP_INT_TYPES | _NP_FLOAT_TYPES
            ):
                leaves += 1
                if leaves > _MAX_ELEMENTS:
                    raise ValueError(f"{label} exceeds {_MAX_ELEMENTS} elements")
            else:
                raise ValueError(f"{label} must contain real numbers")
    elif type(value) is np.ndarray:
        # Logical-size cap before any copy: a broadcast array claiming
        # 10**8+ elements in a few bytes used to force a proportional
        # allocation (raw MemoryError) in astype below.
        if value.size > _MAX_ELEMENTS:
            raise ValueError(f"{label} exceeds {_MAX_ELEMENTS} elements")
    else:
        raise ValueError(f"{label} must be a list or numeric array")
    try:
        arr = np.asarray(value)
    except (TypeError, ValueError, MemoryError) as exc:
        raise ValueError(f"{label} is not a regular numeric array") from exc
    if arr.size > _MAX_ELEMENTS:
        raise ValueError(f"{label} exceeds {_MAX_ELEMENTS} elements")
    if arr.dtype.kind not in "fiu":
        raise ValueError(f"{label} must contain real numbers, got dtype {arr.dtype}")
    return arr


def _real_array(value: object, label: str) -> np.ndarray:
    """Return ``value`` as a finite float64 array (see :func:`_raw_array`)."""
    arr = _raw_array(value, label)
    with np.errstate(over="ignore", invalid="ignore"):
        result = arr.astype(np.float64, copy=False)
    if result.size and not np.all(np.isfinite(result)):
        raise ValueError(f"{label} contains non-finite values")
    return result


def _int_array(value: object, label: str) -> np.ndarray:
    """Return ``value`` as an int64 array, rejecting floats and text."""
    arr = _raw_array(value, label)
    if arr.dtype.kind not in "iu":
        raise ValueError(f"{label} must contain integers, got dtype {arr.dtype}")
    if arr.dtype.kind == "u" and arr.size and int(arr.max()) > np.iinfo(np.int64).max:
        raise ValueError(f"{label} contains an integer too large for int64")
    return arr.astype(np.int64, copy=False)


def _strict_int(value: object, label: str) -> int:
    # Exact int / numpy scalar only: an int subclass can hook __int__ and
    # a hostile __repr__ must never enter the error message.
    if type(value) is int or type(value) in _NP_INT_TYPES:
        return int(value)
    raise ValueError(f"{label} must be an integer")


def _fnv1a_update(hash_value: int, values: np.ndarray) -> int:
    """Fold a raw array into an FNV-1a hash over its native byte image.

    Mirrors ``fnv1a_update_vector()`` in the C++ reader: an empty array
    contributes nothing and leaves the hash untouched.
    """
    arr = np.ascontiguousarray(values)
    if arr.size == 0:
        return hash_value
    for byte in arr.tobytes(order="C"):
        hash_value = ((hash_value ^ byte) * _FNV_PRIME) & _UINT64_MASK
    return hash_value


def _hash_hex(hash_value: int) -> str:
    """Render a hash as the C++ reader's 16-digit zero-padded lowercase hex."""
    return f"{hash_value:016x}"


def _integrity_hashes(m: dict) -> tuple[str, str, str]:
    """Compute ``(topology_hash, geometry_hash, mesh_hash)`` for a CFDX mesh.

    The digest order and seed values are dictated by ``read_mesh_hdf5()`` and
    must be reproduced exactly:

    * ``topology`` seeds from the basis and folds the CSR arrays, skipping the
      ``face_offsets``/``cell_offsets`` terms when the mesh has no faces/cells.
    * ``geometry`` seeds from the basis again and folds x/y/z as separate
      contiguous runs.
    * ``mesh`` continues from ``topology`` and folds the same coordinates.
    """
    points = m["points"]
    n_faces = m["n_faces"]
    n_cells = m["n_cells"]

    topology = _FNV_OFFSET_BASIS
    topology = _fnv1a_update(topology, m["face_vertices"])
    if n_faces > 0:
        topology = _fnv1a_update(topology, m["face_offsets"])
    topology = _fnv1a_update(topology, m["owner"])
    topology = _fnv1a_update(topology, m["neighbour"])
    topology = _fnv1a_update(topology, m["cell_faces"])
    if n_cells > 0:
        topology = _fnv1a_update(topology, m["cell_offsets"])

    coords = [np.ascontiguousarray(points[:, i], dtype=np.float64) for i in range(3)]

    geometry = _FNV_OFFSET_BASIS
    for c in coords:
        geometry = _fnv1a_update(geometry, c)

    mesh_hash = topology
    for c in coords:
        mesh_hash = _fnv1a_update(mesh_hash, c)

    return _hash_hex(topology), _hash_hex(geometry), _hash_hex(mesh_hash)


def _boundary_patch_metadata(m: dict) -> tuple[str | None, np.ndarray, np.ndarray]:
    """Derive named boundary patches from unmatched faces.

    The C++ reader treats the presence of the ``boundary_patches`` attribute as
    a promise that the ``patch_face_ids``/``patch_face_offsets`` CSR datasets
    exist and agree with it, so the attribute is only emitted together with
    them. Returns ``(metadata, patch_face_ids, patch_face_offsets)``.

    When the mesh carries an adapter-supplied ``boundary_patch_assignment``
    (list of ``{"name", "face_ids"}``), each patch is emitted under its own
    name so the C++ solver can match boundary conditions to patches. Without
    it, all unmatched faces collapse into a single generic ``boundary`` patch.
    Assignment entries are validated strictly: a face id that is not an
    unmatched face, or one claimed by two patches, used to be dropped or
    silently reassigned, losing the adapter's boundary information.
    """
    if type(m) is not dict:
        raise ValueError("mesh must be a dict")
    neighbour = _int_array(m.get("neighbour"), "mesh neighbour")
    if neighbour.ndim != 1:
        raise ValueError(f"mesh neighbour must be 1-D, got shape {neighbour.shape}")
    boundary_faces = np.flatnonzero(neighbour < 0).astype(np.uint64)
    if boundary_faces.size == 0:
        # Still validate a supplied assignment so bad entries are not hidden
        # by a mesh that happens to have no boundary faces.
        if m.get("boundary_patch_assignment"):
            _validated_assignment(m["boundary_patch_assignment"], neighbour)
        return None, np.empty(0, dtype=np.uint64), np.zeros(1, dtype=np.uint64)

    assignment = m.get("boundary_patch_assignment")
    if assignment:
        face_to_patch, patch_types = _validated_assignment(assignment, neighbour)
        by_name: dict[str, list[int]] = {}
        order: list[str] = []
        for fid in boundary_faces.tolist():
            name = face_to_patch.get(int(fid), "boundary")
            if name not in by_name:
                by_name[name] = []
                order.append(name)
            by_name[name].append(int(fid))
        merged = [(name, by_name[name]) for name in order]
        patch_ids = np.array(
            [fid for _, fids in merged for fid in fids], dtype=np.uint64
        )
        offsets = np.zeros(len(merged) + 1, dtype=np.uint64)
        for i, (_, fids) in enumerate(merged):
            offsets[i + 1] = offsets[i] + len(fids)
        entries = []
        for i, (name, _) in enumerate(merged):
            entries.append(
                f"{name}:{int(patch_ids[offsets[i]])}:{int(offsets[i + 1] - offsets[i])}:"
                f"{patch_types.get(name, _PATCH_TYPE_WALL)}"
            )
        metadata = ";".join(entries)
        return metadata, patch_ids, offsets

    offsets = np.append(np.zeros(1, dtype=np.uint64), np.uint64(boundary_faces.size))
    start = int(boundary_faces[0])
    metadata = f"boundary:{start}:{int(boundary_faces.size)}:{_PATCH_TYPE_WALL}"
    return metadata, boundary_faces, offsets


def _validated_assignment(
    assignment: object, neighbour: np.ndarray
) -> tuple[dict[int, str], dict[str, int]]:
    """Validate ``boundary_patch_assignment`` face-id entries.

    Returns ``(face_id -> patch name, patch name -> type code)``.
    """
    if type(assignment) not in (list, tuple) or len(assignment) > _MAX_ITEMS:
        raise ValueError(
            "boundary_patch_assignment must be a list of "
            f"{{'name', 'face_ids'}} entries (at most {_MAX_ITEMS})"
        )
    face_to_patch: dict[int, str] = {}
    patch_types: dict[str, int] = {}
    total_ids = 0
    for entry in assignment:
        if type(entry) is not dict:
            raise ValueError("boundary_patch_assignment entries must be dicts")
        name = _check_patch_name(entry.get("name", "boundary"))
        code = _patch_type_code(entry.get("type", "wall"), name)
        if name in patch_types and patch_types[name] != code:
            raise ValueError(f"boundary patch {name!r} is assigned conflicting types")
        patch_types[name] = code
        face_ids = entry.get("face_ids", [])
        if type(face_ids) not in (list, tuple) and type(face_ids) is not np.ndarray:
            raise ValueError(
                f"boundary patch {name!r} face_ids must be a list of integers"
            )
        if len(face_ids) == 0:
            raise ValueError(f"boundary patch {name!r} has no face_ids")
        # More ids than faces guarantees a duplicate/out-of-range id;
        # reject before walking an unbounded list/array.
        total_ids += len(face_ids)
        if total_ids > neighbour.size:
            raise ValueError("boundary_patch_assignment has more face_ids than faces")
        for raw_fid in face_ids:
            fid = _strict_int(raw_fid, f"boundary patch {name!r} face id")
            if fid < 0 or fid >= neighbour.size:
                raise ValueError(
                    f"boundary patch {name!r} face id {fid} is outside "
                    f"[0, {neighbour.size})"
                )
            if neighbour[fid] >= 0:
                raise ValueError(
                    f"boundary patch {name!r} face id {fid} is an internal "
                    "face, not a boundary face"
                )
            if fid in face_to_patch:
                raise ValueError(
                    f"boundary face {fid} is assigned to both "
                    f"{face_to_patch[fid]!r} and {name!r}"
                )
            face_to_patch[fid] = name
    return face_to_patch, patch_types


def _meshio_to_cfdx(mesh: dict) -> dict | None:
    """Convert a meshio-style mesh dict to CFDX CSR arrays.

    Returns ``None`` when the mesh contains no usable volumetric surface
    elements.
    """
    if mesh is None:
        return None
    if type(mesh) is not dict:
        raise ValueError("mesh must be a dict")
    if not mesh or mesh.get("points") is None:
        return None

    # Validate instead of crashing on a shape mismatch or silently writing
    # a corrupt CSR: a negative node used to wrap to uint64 max, an
    # out-of-range or fractional node was truncated/stored as-is, and a
    # short connectivity raised a bare IndexError.
    points = _real_array(mesh["points"], "mesh points")
    if points.ndim == 1:
        if points.size % 3:
            raise ValueError(
                f"flat mesh points have {points.size} values, not a multiple of 3"
            )
        points = points.reshape(-1, 3)
    if points.ndim != 2 or points.shape[1] != 3:
        raise ValueError(
            f"mesh points must have shape (n_points, 3), got {points.shape}"
        )
    n_points = points.shape[0]

    cells = mesh.get("cells", {})
    if cells is None:
        cells = {}
    if type(cells) is not dict or len(cells) > _MAX_ITEMS:
        raise ValueError(
            "mesh cells must be a dict of cell type to connectivity "
            f"(at most {_MAX_ITEMS} entries)"
        )
    if not cells:
        return None

    cell_list: list[tuple[str, np.ndarray]] = []
    seen_cells: set[tuple[str, tuple[int, ...]]] = set()
    total_conn = 0
    for raw_cell_type, conn in cells.items():
        cell_type = _check_text(raw_cell_type, "mesh cell type", allow_empty=False)
        cfdx_type = _TYPE_ALIASES.get(cell_type, cell_type)
        if cfdx_type not in _ELEMENT_FACES:
            continue
        n_nodes = max(i for face in _ELEMENT_FACES[cfdx_type] for i in face) + 1
        conn_arr = _raw_array(conn, f"{cell_type} connectivity")
        total_conn += conn_arr.size
        if total_conn > _MAX_ELEMENTS:
            raise ValueError(f"mesh connectivity exceeds {_MAX_ELEMENTS} elements")
        if conn_arr.size == 0:
            continue
        if conn_arr.ndim != 2 or conn_arr.shape[1] != n_nodes:
            raise ValueError(
                f"{cell_type} connectivity must have shape (n_cells, {n_nodes}), "
                f"got {conn_arr.shape}"
            )
        if conn_arr.dtype.kind in "iu":
            if int(conn_arr.min()) < 0 or int(conn_arr.max()) >= n_points:
                raise ValueError(
                    f"{cell_type} connectivity contains a node index "
                    f"outside [0, {n_points})"
                )
            conn_int = conn_arr.astype(np.int64)
        else:
            conn_float = conn_arr.astype(np.float64)
            if (
                not np.all(np.isfinite(conn_float))
                or not np.all(conn_float == np.floor(conn_float))
                or conn_float.min() < 0
                or conn_float.max() >= n_points
            ):
                raise ValueError(
                    f"{cell_type} connectivity contains a non-integer node "
                    f"index or one outside [0, {n_points})"
                )
            conn_int = conn_float.astype(np.int64)
        for row in conn_int:
            nodes = tuple(int(node) for node in row)
            if len(set(nodes)) != n_nodes:
                raise ValueError(
                    f"{cell_type} cell {list(nodes)} repeats a "
                    "node and would collapse its faces"
                )
            key = (cfdx_type, tuple(sorted(nodes)))
            if key in seen_cells:
                raise ValueError(
                    f"duplicate {cell_type} cell {list(nodes)} would turn "
                    "its boundary faces into internal faces"
                )
            seen_cells.add(key)
            cell_list.append((cfdx_type, row.astype(np.uint64)))

    if not cell_list:
        return None

    # Build a unique face index per canonical face. Each cell's face list
    # references the same index when two cells share a face, so the CSR
    # contract (one face entry per canonical face, owner + neighbour) holds.
    face_map: dict[tuple, int] = {}
    face_vertices: list[list[int]] = []
    cell_to_faces: list[list[int]] = [[] for _ in range(len(cell_list))]
    # Track which cells reference each face so owner/neighbour can be
    # assigned in a single pass after deduplication.
    face_cells: dict[int, list[int]] = {}

    for cell_id, (cell_type, nodes) in enumerate(cell_list):
        for face_def in _ELEMENT_FACES[cell_type]:
            face = tuple(int(nodes[i]) for i in face_def)
            canonical = tuple(sorted(face))
            face_index = face_map.get(canonical)
            if face_index is None:
                face_index = len(face_vertices)
                face_map[canonical] = face_index
                face_vertices.append(list(face))
                face_cells[face_index] = []
            cell_to_faces[cell_id].append(face_index)
            face_cells[face_index].append(cell_id)

    n_faces = len(face_vertices)
    owner = np.zeros(n_faces, dtype=np.uint64)
    neighbour = np.full(n_faces, -1, dtype=np.int64)

    for face_index, cells in face_cells.items():
        if len(cells) == 1:
            owner[face_index] = cells[0]
            neighbour[face_index] = -1
        elif len(cells) == 2:
            owner[face_index] = cells[0]
            neighbour[face_index] = cells[1]
        else:
            # 3+ cells sharing a face is non-manifold. The CSR can only
            # name an owner and one neighbour, so writing it would silently
            # drop a cell from the face (the old code overwrote owner with
            # each extra cell and lost the first one).
            raise ValueError(
                f"face {face_vertices[face_index]} is shared by "
                f"{len(cells)} cells {cells}; non-manifold meshes cannot "
                "be represented in CFDX CSR topology"
            )

    # Promote 2D edge faces to non-degenerate 3D triangles so the C++ case IO
    # reader's "face contains fewer than three vertices" check passes and the
    # solver's face-geometry stage does not see a zero-area (degenerate)
    # face. A 2D mesh's boundary edges are 2-vertex faces; we add a synthetic
    # midpoint vertex per edge so each promoted face is a real triangle.
    # Internal edges are shared by two triangles and remain matched through
    # their canonical 2-vertex key, so the neighbour relationship is preserved.
    is_2d = bool(points.size) and np.allclose(points[:, 2], points[0, 2])
    if is_2d:
        # Promote 2D edge faces to non-degenerate 3D triangles so the C++
        # case IO reader's "face contains fewer than three vertices" check
        # passes and the solver's face-geometry stage does not see a
        # zero-area (degenerate) face. A 2D mesh's boundary edges are 2-vertex
        # faces; we add a synthetic midpoint vertex per edge so each promoted
        # face is a real triangle. Each synthetic point gets a unique tiny z
        # offset so the promoted triangles are not coplanar with the original
        # mesh and therefore have non-zero area.
        synthetic_points: list[list[float]] = []
        synthetic_index: dict[tuple, int] = {}
        promoted: list[list[int]] = []
        for k, fv in enumerate(face_vertices):
            if len(fv) == 2:
                a, b = int(fv[0]), int(fv[1])
                key = (min(a, b), max(a, b))
                mid = synthetic_index.get(key)
                if mid is None:
                    pa = points[a]
                    pb = points[b]
                    synthetic_points.append(
                        [0.5 * (pa[0] + pb[0]), 0.5 * (pa[1] + pb[1]), 1e-6 * (k + 1)]
                    )
                    mid = n_points + len(synthetic_points) - 1
                    synthetic_index[key] = mid
                promoted.append([a, b, mid])
            else:
                promoted.append(list(fv))
        if synthetic_points:
            points = np.vstack([points, np.asarray(synthetic_points, dtype=np.float64)])
            n_points = points.shape[0]
        face_vertices = promoted

    fv_flat: list[int] = []
    for fv in face_vertices:
        fv_flat.extend(fv)

    cf_flat: list[int] = []
    for cf in cell_to_faces:
        cf_flat.extend(cf)

    face_offsets_arr = np.zeros(n_faces + 1, dtype=np.uint64)
    for i, fv in enumerate(face_vertices):
        face_offsets_arr[i + 1] = face_offsets_arr[i] + len(fv)

    cell_offsets_arr = np.zeros(len(cell_list) + 1, dtype=np.uint64)
    for i, cf in enumerate(cell_to_faces):
        cell_offsets_arr[i + 1] = cell_offsets_arr[i] + len(cf)

    csr = {
        "points": points,  # 2D array (n_points, 3) — CFDX reader expects rank 2
        "face_vertices": np.array(fv_flat, dtype=np.uint64),
        "face_offsets": face_offsets_arr,
        "owner": owner,
        "neighbour": neighbour,
        "cell_faces": np.array(cf_flat, dtype=np.uint64),
        "cell_offsets": cell_offsets_arr,
        "n_points": n_points,
        "n_faces": n_faces,
        "n_cells": len(cell_list),
    }

    # Resolve adapter-supplied named boundary patches onto CSR face indices.
    raw_assignment = mesh.get("boundary_patch_assignment")
    if raw_assignment is not None and not (
        type(raw_assignment) in (list, tuple) and len(raw_assignment) == 0
    ):
        if (
            type(raw_assignment) not in (list, tuple)
            or len(raw_assignment) > _MAX_ITEMS
        ):
            raise ValueError(
                "boundary_patch_assignment must be a list of "
                f"{{'name', 'faces'}} entries (at most {_MAX_ITEMS})"
            )
        # Boundary elements from external adapters are typically edges
        # (2 vertices) while CSR faces are triangles (3 vertices). Build
        # exact vertex-set and edge-pair indexes so each boundary element
        # resolves in O(1); the old linear containment scan was quadratic
        # and silently picked the first superset face for an ambiguous
        # edge shared by several faces.
        face_to_name: dict[int, str] = {}
        name_to_type: dict[str, str] = {}
        face_index: dict[frozenset, int] = {}
        pair_index: dict[frozenset, list[int]] = {}
        for i, fv in enumerate(face_vertices):
            vertices = [int(v) for v in fv]
            face_index[frozenset(vertices)] = i
            if len(vertices) <= 64:
                for a in range(len(vertices)):
                    for b in range(a + 1, len(vertices)):
                        pair_index.setdefault(
                            frozenset((vertices[a], vertices[b])), []
                        ).append(i)
        total_faces = 0
        for entry in raw_assignment:
            if type(entry) is not dict:
                raise ValueError("boundary_patch_assignment entries must be dicts")
            raw_name = entry.get("name")
            name = "boundary" if raw_name is None else _check_patch_name(raw_name)
            # Keep the adapter-supplied patch type: dropping it here made
            # every named patch a wall in the written metadata.
            if entry.get("type") is not None:
                patch_type = _check_text(entry["type"], "boundary patch type")
                _patch_type_code(patch_type, name)  # validate type early
                if name in name_to_type and name_to_type[name] != patch_type:
                    raise ValueError(
                        f"boundary patch {name!r} is assigned conflicting types"
                    )
                name_to_type[name] = patch_type
            faces = entry.get("faces", [])
            if type(faces) not in (list, tuple) and type(faces) is not np.ndarray:
                raise ValueError(
                    f"boundary patch {name!r} faces must be a list of node lists"
                )
            if len(faces) == 0:
                raise ValueError(f"boundary patch {name!r} has no faces")
            total_faces += len(faces)
            if total_faces > n_faces:
                raise ValueError(
                    "boundary_patch_assignment has more faces than the mesh"
                )
            for face in faces:
                if type(face) not in (list, tuple) and type(face) is not np.ndarray:
                    raise ValueError(
                        f"boundary patch {name!r} face must be a list of node indices"
                    )
                if len(face) > n_points:
                    raise ValueError(
                        f"boundary patch {name!r} face has more nodes "
                        "than the mesh has points"
                    )
                nodes = [
                    _strict_int(node, f"boundary patch {name!r} face node")
                    for node in face
                ]
                if not nodes:
                    raise ValueError(f"boundary patch {name!r} has an empty face")
                if len(set(nodes)) != len(nodes):
                    raise ValueError(
                        f"boundary patch {name!r} face {nodes} repeats a node"
                    )
                if min(nodes) < 0 or max(nodes) >= n_points:
                    raise ValueError(
                        f"boundary patch {name!r} face {nodes} contains a "
                        f"node outside [0, {n_points})"
                    )
                needle = frozenset(nodes)
                # Exact match first, then the edge-pair fallback for
                # edge-vs-triangle boundary elements.  An edge contained
                # in several faces is ambiguous, not first-match.
                idx = face_index.get(needle)
                if idx is None and len(nodes) == 2:
                    candidates = pair_index.get(needle, [])
                    if len(candidates) > 1:
                        raise ValueError(
                            f"boundary patch {name!r} face {nodes} is "
                            "ambiguous: it matches several mesh faces"
                        )
                    idx = candidates[0] if candidates else None
                if idx is None:
                    raise ValueError(
                        f"boundary patch {name!r} face {nodes} does not "
                        "match any mesh face"
                    )
                if neighbour[idx] >= 0:
                    raise ValueError(
                        f"boundary patch {name!r} face {nodes} is an "
                        "internal face, not a boundary face"
                    )
                if idx in face_to_name and face_to_name[idx] != name:
                    raise ValueError(
                        f"boundary face {idx} is assigned to both "
                        f"{face_to_name[idx]!r} and {name!r}"
                    )
                face_to_name[idx] = name

        # Collect unmatched faces per patch name. The C++ BoundaryPatches
        # rejects duplicate patch names outright, so faces are grouped by
        # name rather than emitted as contiguous CSR runs.
        assignment: list[dict] = []
        by_name: dict[str, list[int]] = {}
        order: list[str] = []
        for boundary_index in np.flatnonzero(neighbour < 0).tolist():
            name = face_to_name.get(int(boundary_index), "boundary")
            if name not in by_name:
                by_name[name] = []
                order.append(name)
            by_name[name].append(int(boundary_index))
        for name in order:
            entry = {"name": name, "face_ids": by_name[name]}
            if name in name_to_type:
                entry["type"] = name_to_type[name]
            assignment.append(entry)
        csr["boundary_patch_assignment"] = assignment

    return csr


def _numerical_selection_report(setup) -> str:
    """Render the canonical N1 selection deterministically for audit artifacts."""
    case_name = setup.source.case_name
    lines = [
        "case="
        + ("" if case_name is None else _check_text(case_name, "setup case_name"))
    ]
    entries = setup.numerics.selection.entries
    if type(entries) not in (list, tuple) or len(entries) > _MAX_ITEMS:
        raise ValueError(
            f"numerical selection entries must be a list (at most {_MAX_ITEMS})"
        )
    for entry in entries:
        family = _check_text(entry.family, "numerical selection family")
        key = _check_text(
            entry.configuration_key, "numerical selection configuration_key"
        )
        lines.append(f"scheme[{family}]={key}")
    if not entries:
        lines.append("error: no explicit numerical selections")
    return "\n".join(lines) + "\n"


def _validated_csr(m: object) -> dict:
    """Validate a native ``cfdx_csr`` mesh dict and normalise its dtypes.

    The CSR dict used to be written verbatim: inconsistent counts, offsets
    that go backwards, out-of-range owners and NaN points all produced a
    file whose integrity hashes happily matched its corrupt contents.
    ``n_points``/``n_faces``/``n_cells`` are derived from the arrays when
    absent (the converter's HDF5 re-read does not store them) and must
    agree with the arrays when present.
    """
    if type(m) is not dict:
        raise ValueError("cfdx_csr must be a dict")
    required = (
        "points",
        "face_vertices",
        "face_offsets",
        "owner",
        "neighbour",
        "cell_faces",
        "cell_offsets",
    )
    missing = [key for key in required if key not in m]
    if missing:
        raise ValueError(f"cfdx_csr is missing required arrays: {missing}")

    points = _real_array(m["points"], "cfdx_csr points")
    if points.ndim == 1 and points.size % 3 == 0:
        points = points.reshape(-1, 3)
    if points.ndim != 2 or points.shape[1] != 3:
        raise ValueError(
            f"cfdx_csr points must have shape (n_points, 3), got {points.shape}"
        )
    arrays: dict[str, np.ndarray] = {}
    for key in required[1:]:
        arr = _int_array(m[key], f"cfdx_csr {key}")
        if arr.ndim != 1:
            raise ValueError(f"cfdx_csr {key} must be 1-D, got shape {arr.shape}")
        arrays[key] = arr

    n_points = points.shape[0]
    face_offsets = arrays["face_offsets"]
    cell_offsets = arrays["cell_offsets"]
    if face_offsets.size == 0 or cell_offsets.size == 0:
        raise ValueError("cfdx_csr face_offsets/cell_offsets must not be empty")
    n_faces = face_offsets.size - 1
    n_cells = cell_offsets.size - 1
    for key, derived in (
        ("n_points", n_points),
        ("n_faces", n_faces),
        ("n_cells", n_cells),
    ):
        if key in m and m[key] is not None:
            declared = _strict_int(m[key], f"cfdx_csr {key}")
            if declared != derived:
                raise ValueError(
                    f"cfdx_csr {key} is {declared} but its arrays describe {derived}"
                )

    def check_offsets(offsets: np.ndarray, values: np.ndarray, label: str) -> None:
        if offsets[0] != 0:
            raise ValueError(f"cfdx_csr {label} must start at 0, got {offsets[0]}")
        if np.any(np.diff(offsets) < 0):
            raise ValueError(f"cfdx_csr {label} is not monotonic")
        if offsets[-1] != values.size:
            raise ValueError(
                f"cfdx_csr {label} ends at {offsets[-1]} but there are "
                f"{values.size} values"
            )

    check_offsets(face_offsets, arrays["face_vertices"], "face_offsets")
    check_offsets(cell_offsets, arrays["cell_faces"], "cell_offsets")

    owner = arrays["owner"]
    neighbour = arrays["neighbour"]
    if owner.size != n_faces or neighbour.size != n_faces:
        raise ValueError(
            f"cfdx_csr owner/neighbour must have {n_faces} entries, got "
            f"{owner.size}/{neighbour.size}"
        )
    face_vertices = arrays["face_vertices"]
    if face_vertices.size and (
        int(face_vertices.min()) < 0 or int(face_vertices.max()) >= n_points
    ):
        raise ValueError(
            f"cfdx_csr face_vertices contains a node outside [0, {n_points})"
        )
    cell_faces = arrays["cell_faces"]
    if cell_faces.size and (
        int(cell_faces.min()) < 0 or int(cell_faces.max()) >= n_faces
    ):
        raise ValueError(f"cfdx_csr cell_faces contains a face outside [0, {n_faces})")
    if n_faces and (int(owner.min()) < 0 or int(owner.max()) >= n_cells):
        raise ValueError(f"cfdx_csr owner contains a cell outside [0, {n_cells})")
    if n_faces and (int(neighbour.min()) < -1 or int(neighbour.max()) >= n_cells):
        raise ValueError(f"cfdx_csr neighbour contains a cell outside [-1, {n_cells})")
    if np.any(neighbour == owner):
        raise ValueError("cfdx_csr neighbour equals owner for at least one face")

    for face in range(n_faces):
        nodes = face_vertices[face_offsets[face] : face_offsets[face + 1]]
        if nodes.size < 3:
            raise ValueError(
                f"cfdx_csr face {face} has {nodes.size} vertices; the C++ "
                "reader requires at least 3"
            )
        if len(set(nodes.tolist())) != nodes.size:
            raise ValueError(f"cfdx_csr face {face} repeats a vertex")
    # The cells referencing each face must be exactly its owner (and its
    # neighbour for internal faces), not just the right count of cells.
    referencing: list[list[int]] = [[] for _ in range(n_faces)]
    for cell in range(n_cells):
        faces = cell_faces[cell_offsets[cell] : cell_offsets[cell + 1]]
        if faces.size == 0:
            raise ValueError(f"cfdx_csr cell {cell} has no faces")
        if len(set(faces.tolist())) != faces.size:
            raise ValueError(f"cfdx_csr cell {cell} repeats a face")
        for face in faces.tolist():
            referencing[face].append(cell)
    for face in range(n_faces):
        wanted = [int(owner[face])]
        if neighbour[face] >= 0:
            wanted.append(int(neighbour[face]))
        if sorted(referencing[face]) != sorted(wanted):
            raise ValueError(
                f"cfdx_csr face {face} owner/neighbour {wanted} do not match "
                f"the cells referencing it {referencing[face]}"
            )

    csr = {
        "points": points,
        "face_vertices": face_vertices.astype(np.uint64),
        "face_offsets": face_offsets.astype(np.uint64),
        "owner": owner.astype(np.uint64),
        "neighbour": neighbour.astype(np.int64),
        "cell_faces": cell_faces.astype(np.uint64),
        "cell_offsets": cell_offsets.astype(np.uint64),
        "n_points": n_points,
        "n_faces": n_faces,
        "n_cells": n_cells,
    }
    if m.get("boundary_patch_assignment") is not None:
        csr["boundary_patch_assignment"] = m["boundary_patch_assignment"]
        _validated_assignment(csr["boundary_patch_assignment"], neighbour)
    return csr


def _prepared_fields(fields: object, kind: str) -> list[tuple[str, np.ndarray]]:
    """Validate scalar/vector fields before any file is opened.

    A field name containing ``/`` used to create nested HDF5 groups the
    reader never finds, duplicate names crashed mid-write, and NaN/bool/
    string/complex/masked data was coerced or stored as-is. ``None`` and
    empty data keep the historical skip behaviour (the converter passes
    placeholder fields through), but their names are still validated.
    """
    if fields is None:
        return []
    if type(fields) not in (list, tuple) or len(fields) > _MAX_ITEMS:
        raise ValueError(
            f"{kind} fields must be a list of (name, data) pairs "
            f"(at most {_MAX_ITEMS} entries)"
        )
    prepared: list[tuple[str, np.ndarray]] = []
    seen: set[str] = set()
    for entry in fields:
        if type(entry) not in (list, tuple) or len(entry) != 2:
            raise ValueError(f"{kind} field entries must be (name, data) pairs")
        raw_name, data = entry
        name = _check_text(raw_name, f"{kind} field name", allow_empty=False)
        if "/" in name or name in {".", ".."} or name != name.strip():
            raise ValueError(
                f"{kind} field name {name!r} cannot be stored as a single "
                "HDF5 dataset name"
            )
        if data is None:
            continue
        arr = _real_array(data, f"{kind} field {name!r}")
        if arr.size == 0:
            continue
        if kind == "scalar" and arr.ndim != 1:
            raise ValueError(
                f"scalar field {name!r} must be 1-D, got shape {arr.shape}"
            )
        if kind == "vector" and arr.ndim != 2:
            raise ValueError(
                f"vector field {name!r} must be 2-D (n_cells, components), "
                f"got shape {arr.shape}"
            )
        if name in seen:
            raise ValueError(f"duplicate {kind} field name {name!r}")
        seen.add(name)
        prepared.append((name, arr))
    return prepared


def _checked_output_path(value: object) -> pathlib.Path:
    """Resolve ``output_path`` exactly once under a clean contract.

    A hostile ``__fspath__`` used to leak a raw ``RuntimeError`` (or
    ``TypeError`` for bytes), surrogates crashed in h5py with a raw
    ``UnicodeEncodeError``, an over-long component/directory/FIFO raised
    raw ``OSError``\\ s from inside HDF5, and the target was opened with
    ``"w"`` in place, truncating the previous case file before any
    mid-write failure.
    """
    if isinstance(value, bool) or not isinstance(value, (str, os.PathLike)):
        raise TypeError("output_path must be a string or path")
    try:
        raw = os.fspath(value)
    except Exception:  # noqa: BLE001 - hostile __fspath__ is invalid input
        raise ValueError("output_path must be a string or path") from None
    if not isinstance(raw, str):
        raise ValueError("output_path must be a string or path")  # noqa: TRY004
    raw = _check_text(raw, "output_path", allow_empty=False, limit=_MAX_PATH_CHARS)
    if not raw.strip():
        raise ValueError("output_path must not be empty")
    path = pathlib.Path(raw)
    if path.name in ("", ".", ".."):
        raise ValueError("output_path must name a file")
    if any(
        len(part.encode("utf-8")) > _MAX_COMPONENT_BYTES
        for part in path.parts
        if part not in (path.anchor, path.drive)
    ):
        raise ValueError("output_path component is too long")
    parent = path.parent
    try:
        parent_mode = parent.stat().st_mode
    except OSError:
        parent_mode = None
    if parent_mode is None or not stat.S_ISDIR(parent_mode):
        raise ValueError("output_path parent is not an existing directory")
    try:
        mode = path.stat().st_mode
    except OSError:
        mode = None
    if mode is not None and not stat.S_ISREG(mode):
        raise ValueError("output_path is not a regular file")
    if path.is_symlink():
        # Resolve so atomic replacement keeps the link pointing at the
        # case file (dat_io precedent); a loop stats as missing above.
        try:
            path = path.resolve()
        except (OSError, RuntimeError) as exc:
            raise ValueError("output_path cannot be resolved") from exc
        if path.name in ("", ".", "..") or not path.parent.is_dir():
            raise ValueError("output_path must name a file in an existing directory")
    return path


def _publish_atomically(destination: pathlib.Path, write) -> None:
    """Write via a sibling temp file and ``os.replace``.

    Opening the destination with ``"w"`` truncated the previous case
    file first, so a failed write (disk full, interruption) destroyed
    it and a concurrent reader could observe a partial file.
    """
    fd, temporary_name = tempfile.mkstemp(
        prefix=f".{destination.name[:32]}.",
        suffix=".tmp",
        dir=destination.parent,
    )
    os.close(fd)
    temporary = pathlib.Path(temporary_name)
    try:
        write(temporary)
        with temporary.open("rb") as stream:
            os.fsync(stream.fileno())
        try:
            mode = stat.S_IMODE(destination.stat().st_mode)
        except OSError:
            mode = None
        if mode is not None:
            temporary.chmod(mode)
        os.replace(temporary, destination)
    except BaseException:
        try:
            temporary.unlink()
        except OSError:
            pass
        raise


def _source_text(source: object, attribute: str, default: str) -> str:
    value = getattr(source, attribute, None)
    if value is None or (isinstance(value, str) and str.__str__(value) == ""):
        return default
    return _check_text(value, f"source.{attribute}")


def write_case_cfdx_h5(result: ConversionResult, output_path) -> None:
    """Write a full ConversionResult to a ``case.cfdx.h5`` file.

    The file layout matches the C++ ``read_mesh_hdf5()`` reader:

    * Root-level datasets: ``points``, ``face_vertices``, ``face_offsets``,
      ``owner``, ``neighbour``, ``cell_faces``, ``cell_offsets``.
    * Root-level string attributes: ``format``, ``format_version``,
      ``schema_version``, ``cfdx_version``, ``topology_hash``,
      ``geometry_hash``, ``mesh_hash``, ``n_points``, ``n_faces``,
      ``n_cells``, ``boundary_patches``.
    * Provenance attributes: ``source_solver``, ``source_format``,
      ``source_version``, ``source_case_path``, ``source_case_name``,
      ``case_setup_json``, ``gap_report_json``, ``mesh_topology``.
    * ``boundary_patches`` is written only together with the
      ``patch_face_ids``/``patch_face_offsets`` CSR datasets it describes, and
      only when the mesh has unmatched (boundary) faces.
    * ``/fields/scalar/<name>`` and ``/fields/vector/<name>`` datasets.

    Everything is validated and prepared before the output file is opened,
    so a malformed result raises without truncating a previous case file.
    """
    # Exact types only: a subclass can hook attribute access and lie or
    # crash after the interfaces layer validated the assignment.
    if type(result) is not ConversionResult:
        raise TypeError("result must be a ConversionResult")
    destination = _checked_output_path(output_path)

    source = result.source
    if type(source) is not SourceInfo:
        raise ValueError("result.source must be a SourceInfo")
    attrs: dict[str, str] = {
        "format": CFDX_HDF5_FORMAT,
        "format_version": "1",
        "schema_version": str(CFDX_SCHEMA_VERSION),
        "cfdx_version": "0.7",
        "source_solver": _source_text(source, "solver", "unknown"),
        "source_format": _source_text(source, "format", "unknown"),
        "source_version": _source_text(source, "version", "unknown"),
        "source_case_path": _source_text(source, "case_path", ""),
        "source_case_name": _source_text(source, "case_name", ""),
    }
    field_source = result.field_data_source
    if field_source is not None and not (
        isinstance(field_source, str) and str.__str__(field_source) == ""
    ):
        if isinstance(field_source, os.PathLike) and not isinstance(field_source, str):
            try:
                field_source = os.fspath(field_source)
            except Exception:  # noqa: BLE001 - hostile __fspath__
                raise ValueError("field_data_source path is not readable") from None
        attrs["field_data_source"] = _check_text(
            field_source, "field_data_source", allow_empty=False
        )
    available = result.available_fields
    if available is not None and not (type(available) is dict and not available):
        if type(available) is not dict or len(available) > _MAX_ITEMS:
            raise ValueError(
                "available_fields must be a dict of name lists "
                f"(at most {_MAX_ITEMS} entries)"
            )
        checked: dict[str, list[str]] = {}
        total_names = 0
        total_chars = 0
        for key, names in available.items():
            checked_key = _check_text(key, "available_fields key", allow_empty=False)
            if type(names) not in (list, tuple):
                raise ValueError("available_fields values must be lists of field names")
            total_names += len(names)
            if total_names > _MAX_ITEMS:
                raise ValueError(f"available_fields exceeds {_MAX_ITEMS} entries")
            checked_names = [
                _check_text(name, "available field name", allow_empty=False)
                for name in names
            ]
            # Bound the JSON before building it: 100k names of 4096
            # chars used to allocate/write hundreds of MiB (raw ENOSPC,
            # partial file) for an attribute no reader accepts that big.
            total_chars += len(checked_key) + sum(
                len(name) + 4 for name in checked_names
            )
            if total_chars > _MAX_JSON_CHARS:
                raise ValueError("available_fields_json is too large")
            checked[checked_key] = checked_names
        attrs["available_fields_json"] = json.dumps(checked, ensure_ascii=False)

    if result.setup is not None:
        if type(result.setup) is not CaseSetup:
            raise ValueError("result.setup must be a CaseSetup")
        try:
            setup_json = result.setup.model_dump(mode="json")
            attrs["case_setup_json"] = json.dumps(
                setup_json, default=str, ensure_ascii=False
            )
            attrs["numerical_selection_report"] = _numerical_selection_report(
                result.setup
            )
        except Exception as exc:
            raise ValueError("result.setup cannot be serialised") from exc
        _check_text(
            attrs["case_setup_json"],
            "case_setup_json",
            limit=_MAX_JSON_CHARS,
            clean=False,
        )
        _check_text(
            attrs["numerical_selection_report"],
            "numerical_selection_report",
            limit=_MAX_JSON_CHARS,
            clean=False,
        )

    attrs["gap_report_json"] = _check_text(
        _gap_report_to_json(result.gap_report),
        "gap_report_json",
        limit=_MAX_JSON_CHARS,
        clean=False,
    )

    cfdx_mesh = None
    if result.mesh is not None:
        if type(result.mesh) is not dict:
            raise ValueError("result.mesh must be a dict")
        if result.mesh.get("cfdx_csr") is not None:
            # Native polyhedral topology (OpenFOAM) is used exactly as
            # supplied, after validation, whether or not the mesh dict also
            # carries a top-level points array.
            cfdx_mesh = _validated_csr(result.mesh["cfdx_csr"])
        elif result.mesh.get("points") is not None:
            cfdx_mesh = _meshio_to_cfdx(result.mesh)
            if cfdx_mesh is not None:
                cfdx_mesh = _validated_csr(cfdx_mesh)
        elif result.mesh.get("cells"):
            raise ValueError(
                "result.mesh has cells but no points or cfdx_csr topology; "
                "refusing to write a case file without its mesh"
            )

    scalar_fields = _prepared_fields(result.scalar_fields, "scalar")
    vec_fields = _prepared_fields(result.vec_fields, "vector")
    patch_metadata = None
    if cfdx_mesh is not None:
        # Validate patch assignment now, not after datasets are written.
        patch_metadata = _boundary_patch_metadata(cfdx_mesh)
        if patch_metadata[0] is not None:
            _check_text(
                patch_metadata[0],
                "boundary_patches",
                limit=_MAX_JSON_CHARS,
                clean=False,
            )

    def _write(temporary: pathlib.Path) -> None:
        with h5py.File(temporary, "w") as f:
            for key, value in attrs.items():
                f.attrs[key] = value
            if cfdx_mesh is not None:
                _write_mesh_topology(f, cfdx_mesh, patch_metadata)
            fields_grp = f.create_group("fields")
            if scalar_fields:
                sgrp = fields_grp.create_group("scalar")
                for name, data in scalar_fields:
                    sgrp.create_dataset(name, data=data)
            if vec_fields:
                vgrp = fields_grp.create_group("vector")
                for name, data in vec_fields:
                    vgrp.create_dataset(name, data=data)

    _publish_atomically(destination, _write)


def _write_mesh_topology(
    f: h5py.File,
    m: dict,
    patch_metadata: tuple[str | None, np.ndarray, np.ndarray] | None = None,
) -> None:
    f.create_dataset("points", data=m["points"])
    f.create_dataset("face_vertices", data=m["face_vertices"])
    f.create_dataset("face_offsets", data=m["face_offsets"])
    f.create_dataset("owner", data=m["owner"])
    f.create_dataset("neighbour", data=m["neighbour"])
    f.create_dataset("cell_faces", data=m["cell_faces"])
    f.create_dataset("cell_offsets", data=m["cell_offsets"])
    f.attrs["mesh_topology"] = "cfdx-csr-v1"

    f.attrs["n_points"] = str(m["n_points"])
    f.attrs["n_faces"] = str(m["n_faces"])
    f.attrs["n_cells"] = str(m["n_cells"])

    topology_hash, geometry_hash, mesh_hash = _integrity_hashes(m)
    f.attrs["topology_hash"] = topology_hash
    f.attrs["geometry_hash"] = geometry_hash
    f.attrs["mesh_hash"] = mesh_hash

    if patch_metadata is None:
        patch_metadata = _boundary_patch_metadata(m)
    metadata, patch_ids, patch_offsets = patch_metadata
    if metadata is not None:
        f.attrs["boundary_patches"] = metadata
        f.attrs["boundary_patch_hash"] = _boundary_patch_integrity_hash(
            metadata, patch_ids, patch_offsets
        )
        f.create_dataset("patch_face_ids", data=patch_ids)
        f.create_dataset("patch_face_offsets", data=patch_offsets)


def _boundary_patch_integrity_hash(
    metadata: str, face_ids: np.ndarray, face_offsets: np.ndarray
) -> str:
    """Hash patch names/types and their ordered face assignment independently.

    The mesh topology hash deliberately excludes physical patch semantics.
    This second digest closes that gap for native OpenFOAM provenance checks.
    """
    digest = hashlib.sha256()
    digest.update(metadata.encode("utf-8"))
    for values in (face_ids, face_offsets):
        array = np.ascontiguousarray(values, dtype=np.uint64)
        digest.update(array.tobytes(order="C"))
    return digest.hexdigest()


def _gap_report_to_json(gap) -> str:
    if gap is None:
        return json.dumps(
            {
                "has_blocking": False,
                "summary": {
                    "supported": 0,
                    "approximated": 0,
                    "unsupported_nonblocking": 0,
                    "unsupported_blocking": 0,
                    "unavailable": 0,
                    "total": 0,
                },
                "findings": [],
            },
            ensure_ascii=False,
        )

    # Exact type + unbound revalidation: a subclass/mutated report used
    # to be trusted through getattr/counter hooks, and unbounded finding
    # text produced a gap_report_json the converter re-read rejects
    # (>16 MiB) after allocating it in full.
    if type(gap) is not GapAnalysis:
        raise ValueError("result.gap_report must be a GapAnalysis")
    try:
        validated = GapAnalysis._validated(gap)
    except Exception as exc:
        raise ValueError("result.gap_report findings are not valid") from exc
    if len(validated) > _MAX_ITEMS:
        raise ValueError(f"result.gap_report exceeds {_MAX_ITEMS} findings")
    findings = []
    total_chars = 0
    counts = {severity: 0 for severity in Severity}
    for finding in validated:
        counts[finding.severity] += 1
        entry = {"severity": finding.severity.value}
        for attribute in ("category", "feature", "detail", "suggestion"):
            limit = _MAX_DETAIL_CHARS if attribute == "detail" else _MAX_TEXT_CHARS
            entry[attribute] = _check_text(
                getattr(finding, attribute),
                f"gap finding {attribute}",
                limit=limit,
                clean=False,
            )
            total_chars += len(entry[attribute]) + 32
        if total_chars > _MAX_JSON_CHARS:
            raise ValueError("gap_report_json is too large")
        findings.append(entry)

    summary = {
        # n_supported() semantics: supported includes approximated.
        "supported": counts[Severity.SUPPORTED] + counts[Severity.APPROXIMATED],
        "approximated": counts[Severity.APPROXIMATED],
        "unsupported_nonblocking": counts[Severity.UNSUPPORTED_NONBLOCK],
        "unsupported_blocking": counts[Severity.UNSUPPORTED_BLOCK],
        "unavailable": counts[Severity.UNAVAILABLE],
        "total": len(validated),
    }
    return json.dumps(
        {
            "has_blocking": counts[Severity.UNSUPPORTED_BLOCK] > 0,
            "summary": summary,
            "findings": findings,
        },
        ensure_ascii=False,
    )
