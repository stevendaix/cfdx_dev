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

import h5py
import numpy as np

from cfdx.io.interfaces import ConversionResult
from cfdx.io.schema import CFDX_SCHEMA_VERSION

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
    """
    boundary_faces = np.flatnonzero(m["neighbour"] < 0).astype(np.uint64)
    if boundary_faces.size == 0:
        return None, np.empty(0, dtype=np.uint64), np.zeros(1, dtype=np.uint64)

    assignment = m.get("boundary_patch_assignment")
    if assignment:
        # Map each unmatched CSR face to its patch name. The C++ reader
        # rejects duplicate patch names outright, so faces are collected
        # per-name rather than emitted as contiguous runs.
        face_to_patch = {}
        patch_types = {}
        for entry in assignment:
            name = entry.get("name", "boundary")
            # The metadata is ``name:start:count:type`` entries joined by
            # ``;``; a separator inside a name would make the C++ reader
            # reject (or misread) the whole patch table, so fail here with
            # the offending name instead of writing an unreadable file.
            if not isinstance(name, str) or not name or ":" in name or ";" in name:
                raise ValueError(
                    f"boundary patch name {name!r} is empty or contains "
                    "':'/';', which the boundary_patches metadata cannot encode"
                )
            patch_types[name] = str(entry.get("type", "wall")).lower()
            for fid in entry.get("face_ids", []):
                face_to_patch[int(fid)] = name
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
                f"{_PATCH_TYPE_CODES.get(patch_types.get(name, 'wall'), _PATCH_TYPE_WALL)}"
            )
        metadata = ";".join(entries)
        return metadata, patch_ids, offsets

    offsets = np.append(np.zeros(1, dtype=np.uint64), np.uint64(boundary_faces.size))
    start = int(boundary_faces[0])
    metadata = f"boundary:{start}:{int(boundary_faces.size)}:{_PATCH_TYPE_WALL}"
    return metadata, boundary_faces, offsets


def _meshio_to_cfdx(mesh: dict) -> dict | None:
    """Convert a meshio-style mesh dict to CFDX CSR arrays.

    Returns ``None`` when the mesh contains no usable volumetric surface
    elements.
    """
    if not mesh or mesh.get("points") is None:
        return None

    # Validate instead of crashing on a shape mismatch or silently writing
    # a corrupt CSR: a negative node used to wrap to uint64 max, an
    # out-of-range or fractional node was truncated/stored as-is, and a
    # short connectivity raised a bare IndexError.
    try:
        points = np.asarray(mesh["points"], dtype=np.float64)
    except (TypeError, ValueError) as exc:
        raise ValueError(f"mesh points are not a numeric array: {exc}") from exc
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
    if not np.all(np.isfinite(points)):
        raise ValueError("mesh points contain non-finite coordinates")
    n_points = points.shape[0]

    cells = mesh.get("cells", {})
    if not cells:
        return None

    cell_list: list[tuple[str, np.ndarray]] = []
    for cell_type, conn in cells.items():
        cfdx_type = _TYPE_ALIASES.get(cell_type, cell_type)
        if cfdx_type not in _ELEMENT_FACES:
            continue
        n_nodes = max(i for face in _ELEMENT_FACES[cfdx_type] for i in face) + 1
        try:
            conn_arr = np.asarray(conn, dtype=np.float64)
        except (TypeError, ValueError) as exc:
            raise ValueError(
                f"{cell_type} connectivity is not a numeric array: {exc}"
            ) from exc
        if conn_arr.size == 0:
            continue
        if conn_arr.ndim != 2 or conn_arr.shape[1] != n_nodes:
            raise ValueError(
                f"{cell_type} connectivity must have shape (n_cells, {n_nodes}), "
                f"got {conn_arr.shape}"
            )
        if (
            not np.all(np.isfinite(conn_arr))
            or not np.all(conn_arr == np.floor(conn_arr))
            or conn_arr.min() < 0
            or conn_arr.max() >= n_points
        ):
            raise ValueError(
                f"{cell_type} connectivity contains a non-integer node index "
                f"or one outside [0, {n_points})"
            )
        for row in conn_arr:
            if len(set(row.tolist())) != n_nodes:
                raise ValueError(
                    f"{cell_type} cell {row.astype(np.int64).tolist()} repeats a "
                    "node and would collapse its faces"
                )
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
        elif len(cells) >= 2:
            owner[face_index] = cells[0]
            neighbour[face_index] = cells[1]
            # 3+ cells sharing a face is non-manifold; keep the extra
            # references as boundary faces so the CSR stays consistent.
            for extra in cells[2:]:
                owner[face_index] = extra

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
    if raw_assignment and n_faces > 0:
        # Boundary elements from external adapters are typically edges
        # (2 vertices) while CSR faces are triangles (3 vertices). Build a
        # vertex-set index so each boundary element resolves in O(1).
        face_to_name: dict[int, str] = {}
        name_to_type: dict[str, str] = {}
        face_index: dict[frozenset, int] = {}
        for i, fv in enumerate(face_vertices):
            face_index[frozenset(int(v) for v in fv)] = i
        for entry in raw_assignment:
            name = entry.get("name") or "boundary"
            # Keep the adapter-supplied patch type: dropping it here made
            # every named patch a wall in the written metadata.
            if entry.get("type"):
                name_to_type[name] = str(entry["type"])
            for face in entry.get("faces", []):
                if not face:
                    continue
                needle = frozenset(int(n) for n in face)
                # Exact match first, then containment fallback for
                # edge-vs-triangle boundary elements.
                idx = face_index.get(needle)
                if idx is None:
                    for fs, fi in face_index.items():
                        if needle <= fs:
                            idx = fi
                            break
                if idx is not None:
                    face_to_name[idx] = name

        # Collect unmatched faces per patch name. The C++ BoundaryPatches
        # rejects duplicate patch names outright, so faces are grouped by
        # name rather than emitted as contiguous CSR runs.
        assignment: list[dict] = []
        by_name: dict[str, list[int]] = {}
        order: list[str] = []
        for face_index in np.flatnonzero(neighbour < 0).tolist():
            name = face_to_name.get(int(face_index), "boundary")
            if name not in by_name:
                by_name[name] = []
                order.append(name)
            by_name[name].append(int(face_index))
        for name in order:
            entry = {"name": name, "face_ids": by_name[name]}
            if name in name_to_type:
                entry["type"] = name_to_type[name]
            assignment.append(entry)
        csr["boundary_patch_assignment"] = assignment

    return csr


def _numerical_selection_report(setup) -> str:
    """Render the canonical N1 selection deterministically for audit artifacts."""
    lines = ["case=" + (setup.source.case_name or "")]
    selection = setup.numerics.selection
    for entry in selection.entries:
        lines.append(f"scheme[{entry.family}]={entry.configuration_key}")
    if not selection.entries:
        lines.append("error: no explicit numerical selections")
    return "\n".join(lines) + "\n"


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
    """

    import pathlib

    output_path = pathlib.Path(output_path)

    with h5py.File(output_path, "w") as f:
        f.attrs["format"] = CFDX_HDF5_FORMAT
        f.attrs["format_version"] = "1"
        f.attrs["schema_version"] = str(CFDX_SCHEMA_VERSION)
        f.attrs["cfdx_version"] = "0.7"

        source = result.source
        f.attrs["source_solver"] = source.solver or "unknown"
        f.attrs["source_format"] = source.format or "unknown"
        f.attrs["source_version"] = source.version or "unknown"
        f.attrs["source_case_path"] = source.case_path or ""
        f.attrs["source_case_name"] = source.case_name or ""
        if result.field_data_source:
            f.attrs["field_data_source"] = str(result.field_data_source)
        if result.available_fields:
            f.attrs["available_fields_json"] = json.dumps(result.available_fields)

        if result.setup is not None:
            setup_json = result.setup.model_dump(mode="json")
            f.attrs["case_setup_json"] = json.dumps(setup_json, default=str)
            f.attrs["numerical_selection_report"] = _numerical_selection_report(
                result.setup
            )

        gap_json = _gap_report_to_json(result.gap_report)
        f.attrs["gap_report_json"] = gap_json

        if result.mesh is not None and result.mesh.get("points") is not None:
            # OpenFOAM supplies native polyhedral faces/owner/neighbour. Use
            # that exact CSR topology when available instead of reconstructing
            # volume cells from a surface-only meshio representation.
            cfdx_mesh = result.mesh.get("cfdx_csr")
            if cfdx_mesh is None:
                cfdx_mesh = _meshio_to_cfdx(result.mesh)
            if cfdx_mesh is not None:
                _write_mesh_topology(f, cfdx_mesh)

        fields_grp = f.create_group("fields")
        if result.scalar_fields:
            sgrp = fields_grp.create_group("scalar")
            for name, data in result.scalar_fields:
                if data is not None and len(data) > 0:
                    sgrp.create_dataset(name, data=np.asarray(data, dtype=np.float64))
        if result.vec_fields:
            vgrp = fields_grp.create_group("vector")
            for name, data in result.vec_fields:
                if data is not None and len(data) > 0:
                    arr = np.asarray(data, dtype=np.float64)
                    if arr.ndim == 1:
                        arr = arr.reshape(-1, 1)
                    vgrp.create_dataset(name, data=arr)


def _write_mesh_topology(f: h5py.File, m: dict) -> None:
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

    metadata, patch_ids, patch_offsets = _boundary_patch_metadata(m)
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
            }
        )

    findings = []
    for f in gap.findings:
        findings.append(
            {
                "severity": f.severity.value,
                "category": f.category,
                "feature": f.feature,
                "detail": f.detail,
                "suggestion": f.suggestion,
            }
        )

    return json.dumps(
        {
            "has_blocking": gap.has_blocking(),
            "summary": {
                "supported": gap.n_supported(),
                "approximated": gap.n_approximated(),
                "unsupported_nonblocking": gap.n_unsupported_nonblocking(),
                "unsupported_blocking": gap.n_unsupported_blocking(),
                "unavailable": gap.n_unavailable(),
                "total": len(gap.findings),
            },
            "findings": findings,
        }
    )
