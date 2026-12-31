"""Fail-closed topology/quality inspection of CFDX TH-03 blockMesh or polyMesh.

Independent of solver convergence. Face orientation, connectivity, 2D cell
areas, normal orthogonality, and geometric patch positions are checked.
These geometric gates alone do not establish SST wall resolution or accuracy.

The mesh and the HDF5 case are solver evidence, so nothing is coerced:
exact types only, bounded arrays/paths, CSR incidence coherent with
owner/neighbour, patch metadata coherent with the patch CSR datasets, and
the JSON report is created exclusively (never truncating an existing file,
a symlink target, or the audited case itself).
"""

from __future__ import annotations

import argparse
import json
import os
import re
import stat
import sys
import unicodedata
from pathlib import Path, PosixPath, WindowsPath

import h5py
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from generate_th03_openfoam_blockmesh import (
    MAX_MESH_ELEMENTS,
    MAX_PATH_CHARS,
    PATCH_TYPES,
    H,
    count_invalid_extrusion_patch_faces,
)

# The TH-03 domain spans about 1.7 m; a generous coordinate bound keeps every
# derived area/normal/skew finite instead of overflowing into NaN statistics
# that strict JSON consumers would reject (or silently accept as ``NaN``).
MAX_COORDINATE_M = 1.0e6
MAX_CASE_BYTES = 2 << 30
MAX_PATCHES = 1024
MAX_PATCH_METADATA_CHARS = 8192
_PATH_TYPES = (Path, PosixPath, WindowsPath)
_COUNT_RE = re.compile(r"0|[1-9][0-9]{0,18}")
# boundary_patches descriptor codes, as written by cfdx.io.hdf5_writer
# (``name:first_face_id:count:type_code``); 3 is symmetryPlane in TH-03.
_PATCH_TYPE_BY_CODE = {
    0: "wall",
    1: "inlet",
    2: "outlet",
    3: "symmetryPlane",
    4: "cyclic",
    5: "processor",
    6: "empty",
    7: "patch",
}
_REQUIRED_KEYS = frozenset(
    (
        "points",
        "face_vertices",
        "face_offsets",
        "owner",
        "neighbour",
        "cell_faces",
        "cell_offsets",
        "n_cells",
        "n_faces",
        "boundary_patch_assignment",
    )
)
_INDEX_KEYS = (
    "face_vertices",
    "face_offsets",
    "owner",
    "neighbour",
    "cell_faces",
    "cell_offsets",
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


def _exact_count(value: object) -> int | None:
    if type(value) is not int or not 1 <= value <= MAX_MESH_ELEMENTS:
        return None
    return value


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


def _checked_points(mesh: dict) -> np.ndarray:
    points = mesh.get("points")
    if (
        type(points) is not np.ndarray
        or points.dtype != np.dtype(np.float64)
        or points.ndim != 2
        or points.shape[1] != 3
        or not 1 <= points.shape[0] <= MAX_MESH_ELEMENTS
        or not np.all(np.isfinite(points))
        or float(np.max(np.abs(points))) > MAX_COORDINATE_M
    ):
        raise ValueError("invalid non-finite mesh points")
    return points


def _checked_index_array(mesh: dict, key: str) -> np.ndarray:
    """Return an int64 view/copy of an exact integer CSR array.

    ``np.asarray(..., dtype=np.int64)`` used to truncate float owners, parse
    string ids, turn booleans into cell 0 and overflow on wrapped uint64
    neighbours; all of those are malformed evidence, not a mesh.
    """
    value = mesh.get(key)
    if (
        type(value) is not np.ndarray
        or value.ndim != 1
        or value.dtype.kind not in "iu"
        or value.dtype.itemsize > 8
        or value.size > MAX_MESH_ELEMENTS
    ):
        raise ValueError(f"invalid mesh {key}")
    if value.dtype.kind == "u" and value.size and int(value.max()) > 2**63 - 1:
        raise ValueError(f"invalid mesh {key}")
    return value.astype(np.int64, copy=False)


def _checked_patch_assignment(mesh: dict) -> list[dict]:
    assignment = mesh.get("boundary_patch_assignment")
    if type(assignment) is not list or len(assignment) > MAX_PATCHES:
        raise ValueError("invalid boundary patch assignment")
    total = 0
    for entry in assignment:
        if type(entry) is not dict or set(entry) != {"name", "type", "face_ids"}:
            raise ValueError("invalid boundary patch assignment")
        if not _is_clean_text(entry["name"], 256) or not _is_clean_text(
            entry["type"], 256
        ):
            raise ValueError("invalid boundary patch assignment")
        face_ids = entry["face_ids"]
        if type(face_ids) is not list or any(
            type(face_id) is not int for face_id in face_ids
        ):
            raise ValueError("invalid boundary patch assignment")
        total += len(face_ids)
        if total > MAX_MESH_ELEMENTS:
            raise ValueError("invalid boundary patch assignment")
    return assignment


def _area_2d(points: np.ndarray) -> float:
    """Compute positive polygon area from convex hull of a hex prism's vertices."""
    p = sorted(set(map(tuple, points[:, :2])))
    if len(p) < 3:
        return 0.0

    def cross(o, a, b):
        return (a[0] - o[0]) * (b[1] - o[1]) - (a[1] - o[1]) * (b[0] - o[0])

    lower = []
    for pt in p:
        while len(lower) > 1 and cross(lower[-2], lower[-1], pt) <= 0:
            lower.pop()
        lower.append(pt)
    upper = []
    for pt in p[::-1]:
        while len(upper) > 1 and cross(upper[-2], upper[-1], pt) <= 0:
            upper.pop()
        upper.append(pt)
    h = lower[:-1] + upper[:-1]
    return abs(
        sum(
            h[i][0] * h[(i + 1) % len(h)][1] - h[(i + 1) % len(h)][0] * h[i][1]
            for i in range(len(h))
        )
        * 0.5
    )


def audit(mesh: dict) -> dict:
    if type(mesh) is not dict or not _REQUIRED_KEYS <= set(mesh):
        raise ValueError("invalid TH-03 mesh")
    nc = _exact_count(mesh["n_cells"])
    nf = _exact_count(mesh["n_faces"])
    if nc is None or nf is None:
        raise ValueError("invalid mesh counts")
    points = _checked_points(mesh)
    if "n_points" in mesh and _exact_count(mesh["n_points"]) != len(points):
        raise ValueError("invalid mesh counts")
    fv, fo, owners, neighbours, cf, co = (
        _checked_index_array(mesh, key) for key in _INDEX_KEYS
    )
    issues = []
    if not (
        len(fo) == nf + 1
        and len(co) == nc + 1
        and len(owners) == nf
        and len(neighbours) == nf
    ):
        raise ValueError("invalid CSR dimensions")
    if not (fo[0] == 0 and fo[-1] == len(fv) and co[0] == 0 and co[-1] == len(cf)):
        raise ValueError("invalid CSR offsets")
    if np.any(np.diff(fo) < 3) or np.any(np.diff(co) < 4):
        raise ValueError("too few vertices on a face or faces in a cell")
    if (
        np.any(fv < 0)
        or np.any(fv >= len(points))
        or np.any(cf < 0)
        or np.any(cf >= nf)
    ):
        raise ValueError("invalid CSR vertex/face index")
    if (
        np.any(owners < 0)
        or np.any(owners >= nc)
        or np.any(neighbours >= nc)
        or np.any(neighbours < -1)
    ):
        raise ValueError("owner or neighbour outside cell range")
    if np.any(owners == neighbours):
        raise ValueError("internal face is attached to itself")
    interior = np.flatnonzero(neighbours >= 0)
    if not len(interior):
        raise ValueError("mesh has no internal faces")
    # cell_faces must be the same topology as owner/neighbour: a duplicated,
    # misplaced or swapped entry used to pass while cell geometry was then
    # measured on cells that do not own those faces.
    entry_cell = np.repeat(np.arange(nc, dtype=np.int64), np.diff(co))
    incidence = np.bincount(cf, minlength=nf)
    if (
        not np.array_equal(incidence, 1 + (neighbours >= 0).astype(np.int64))
        or np.any((owners[cf] != entry_cell) & (neighbours[cf] != entry_cell))
        or np.unique(entry_cell * nf + cf).size != len(cf)
    ):
        raise ValueError("cell_faces are incoherent with owner/neighbour")
    assignment = _checked_patch_assignment(mesh)

    # Collect cell unique point sets from native CSR topology, not generated block IDs.
    cell_centers = np.zeros((nc, 3), dtype=float)
    areas = np.zeros(nc, dtype=float)
    for c in range(nc):
        faces = cf[co[c] : co[c + 1]]
        ids = np.unique(np.concatenate([fv[fo[f] : fo[f + 1]] for f in faces]))
        pts = points[ids]
        cell_centers[c] = pts.mean(axis=0)
        areas[c] = _area_2d(pts)
        if not np.isfinite(areas[c]) or areas[c] <= 1e-18:
            issues.append(f"degenerate cell {c}, area {areas[c]}")
    centroids = np.zeros((nf, 3))
    normal = np.zeros((nf, 3))
    for f in range(nf):
        poly = points[fv[fo[f] : fo[f + 1]]]
        centroids[f] = poly.mean(axis=0)
        # Newell's polygon normal works also for skewed quads.
        normal[f] = 0.5 * np.sum(np.cross(poly, np.roll(poly, -1, axis=0)), axis=0)
    magnitudes = np.linalg.norm(normal, axis=1)
    if not np.all(np.isfinite(magnitudes)) or np.any(magnitudes <= 0):
        issues.append("zero/non-finite face area")
    displacement = cell_centers[neighbours[interior]] - cell_centers[owners[interior]]
    dist = np.linalg.norm(displacement, axis=1)
    if np.any(dist <= 0):
        issues.append("coincident internal cell centers")
    dot = np.sum(normal[interior] * displacement, axis=1)
    cosine = np.divide(
        dot,
        magnitudes[interior] * dist,
        out=np.zeros_like(dot),
        where=(magnitudes[interior] * dist) > 0,
    )
    flipped = int(np.count_nonzero(cosine <= 0))
    if flipped:
        issues.append(f"{flipped} inward-oriented internal faces")
    angles = np.degrees(np.arccos(np.clip(cosine, -1, 1)))
    skew = np.linalg.norm(
        centroids[interior]
        - (
            cell_centers[owners[interior]]
            + displacement
            * np.divide(
                np.sum(
                    (centroids[interior] - cell_centers[owners[interior]])
                    * displacement,
                    axis=1,
                ),
                dist**2,
                out=np.zeros_like(dist),
                where=dist > 0,
            )[:, None]
        ),
        axis=1,
    )
    skew_rel = np.divide(skew, dist, out=np.zeros_like(skew), where=dist > 0)
    # Detect incorrect boundary normals independent of the case patch label.
    boundary = np.flatnonzero(neighbours < 0)
    outdot = np.sum(
        normal[boundary] * (centroids[boundary] - cell_centers[owners[boundary]]),
        axis=1,
    )
    bad_boundary = int(np.count_nonzero(outdot <= 0))
    if bad_boundary:
        issues.append(f"{bad_boundary} boundary normals point into owner")
    names = [entry["name"] for entry in assignment]
    if len(set(names)) != len(names):
        issues.append("duplicate patch names")
    if set(names) != set(PATCH_TYPES):
        issues.append("missing/unexpected patch names")
    for entry in assignment:
        if entry["name"] in PATCH_TYPES and entry["type"] != PATCH_TYPES[entry["name"]]:
            issues.append(
                f"patch {entry['name']} has type {entry['type']}, "
                f"expected {PATCH_TYPES[entry['name']]}"
            )
        if not entry["face_ids"]:
            issues.append(f"patch {entry['name']} is empty")
    invalid_extrusion_patch_faces = count_invalid_extrusion_patch_faces(mesh)
    if invalid_extrusion_patch_faces:
        issues.append(
            f"{invalid_extrusion_patch_faces} faces have incompatible extrusion patch geometry"
        )
    listed = [face_id for entry in assignment for face_id in entry["face_ids"]]
    if (
        len(listed) != len(boundary)
        or len(set(listed)) != len(boundary)
        or set(listed) != set(map(int, boundary))
    ):
        issues.append("boundary patch face coverage is incomplete/duplicated")
    coordinates_min = points.min(axis=0) / H
    coordinates_max = points.max(axis=0) / H
    if not np.allclose(coordinates_min, [-130, 0, 0], atol=1e-8) or not np.allclose(
        coordinates_max, [50, 9, 1], atol=1e-8
    ):
        issues.append("unexpected domain extents in step heights")
    result = {
        "status": "PASS_GEOMETRY_ONLY" if not issues else "FAIL_GEOMETRY",
        "qualification": "NOT_QUALIFIED",
        "issues": issues,
        "n_cells": nc,
        "n_faces": nf,
        "n_internal_faces": len(interior),
        "min_cell_area_m2": float(np.min(areas)),
        "max_cell_area_m2": float(np.max(areas)),
        "max_nonorthogonality_deg": float(np.max(angles)),
        "p99_nonorthogonality_deg": float(np.percentile(angles, 99)),
        "max_relative_face_skew": float(np.max(skew_rel)),
        "p99_relative_face_skew": float(np.percentile(skew_rel, 99)),
        "flipped_internal_faces": flipped,
        "flipped_boundary_faces": bad_boundary,
        "invalid_extrusion_patch_faces": invalid_extrusion_patch_faces,
        "extent_over_step_height": {
            "min": coordinates_min.tolist(),
            "max": coordinates_max.tolist(),
        },
        "boundary_face_counts": {
            entry["name"]: len(entry["face_ids"]) for entry in assignment
        },
    }
    stats = (
        result["min_cell_area_m2"],
        result["max_cell_area_m2"],
        result["max_nonorthogonality_deg"],
        result["p99_nonorthogonality_deg"],
        result["max_relative_face_skew"],
        result["p99_relative_face_skew"],
        *result["extent_over_step_height"]["min"],
        *result["extent_over_step_height"]["max"],
    )
    if not all(np.isfinite(stats)):
        raise ValueError("non-finite mesh quality metrics")
    return result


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
    """Read one bounded dataset, checking dtype/shape before materialising."""
    if name not in handle or not isinstance(handle[name], h5py.Dataset):
        raise ValueError(f"HDF5 case is missing dataset {name}")
    dataset = handle[name]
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


def _parse_patch_metadata(
    raw: object, patch_offsets: np.ndarray, patch_face_ids: np.ndarray
) -> list[dict]:
    """Parse ``name:first_face_id:count:type_code`` descriptors strictly.

    The previous parser read the first face id as the patch ``type`` and
    ignored start/count/code, so lying metadata passed as long as the CSR
    datasets happened to cover the boundary.
    """
    text = _attr_text(raw, "boundary_patches")
    if not text or len(text) > MAX_PATCH_METADATA_CHARS:
        raise ValueError("invalid HDF5 boundary_patches")
    descriptors = text.split(";")
    if not 1 <= len(descriptors) <= MAX_PATCHES or any(
        not descriptor for descriptor in descriptors
    ):
        raise ValueError("invalid HDF5 boundary_patches")
    if (
        len(patch_offsets) != len(descriptors) + 1
        or int(patch_offsets[0]) != 0
        or int(patch_offsets[-1]) != len(patch_face_ids)
        or np.any(np.diff(patch_offsets) < 0)
    ):
        raise ValueError("invalid HDF5 patch_face_offsets")
    assignment = []
    seen: set[str] = set()
    for index, descriptor in enumerate(descriptors):
        fields = descriptor.split(":")
        if len(fields) != 4:
            raise ValueError("invalid HDF5 boundary_patches")
        name, start_text, count_text, code_text = fields
        if (
            not _is_clean_text(name, 256)
            or name in seen
            or _COUNT_RE.fullmatch(start_text) is None
            or _COUNT_RE.fullmatch(count_text) is None
            or _COUNT_RE.fullmatch(code_text) is None
        ):
            raise ValueError("invalid HDF5 boundary_patches")
        seen.add(name)
        start, count, code = int(start_text), int(count_text), int(code_text)
        begin, end = int(patch_offsets[index]), int(patch_offsets[index + 1])
        face_ids = patch_face_ids[begin:end]
        if (
            code not in _PATCH_TYPE_BY_CODE
            or count != end - begin
            or (count > 0 and start != int(face_ids[0]))
            or (count == 0 and start != 0)
        ):
            raise ValueError("HDF5 boundary_patches disagree with patch CSR")
        assignment.append(
            {
                "name": name,
                "type": _PATCH_TYPE_BY_CODE[code],
                "face_ids": face_ids.tolist(),
            }
        )
    return assignment


def read_hdf5(path: Path) -> dict:
    """Read a bounded regular HDF5 case; never block on a FIFO or coerce."""
    text = _path_text(path, "case")
    try:
        descriptor = os.open(text, os.O_RDONLY | os.O_NONBLOCK)
    except OSError as exc:
        raise ValueError("case: missing or unreadable file") from exc
    try:
        before = os.fstat(descriptor)
        if not stat.S_ISREG(before.st_mode) or before.st_size > MAX_CASE_BYTES:
            raise ValueError("case: not a bounded regular file")
        stream = os.fdopen(descriptor, "rb")
        descriptor = -1
        with stream, h5py.File(stream, "r") as handle:
            mesh = {key: _dataset(handle, key) for key in ("points", *_INDEX_KEYS)}
            patch_offsets = _checked_index_array(
                {"patch_face_offsets": _dataset(handle, "patch_face_offsets")},
                "patch_face_offsets",
            )
            patch_face_ids = _checked_index_array(
                {"patch_face_ids": _dataset(handle, "patch_face_ids")},
                "patch_face_ids",
            )
            if "boundary_patches" not in handle.attrs:
                raise ValueError("HDF5 case is missing boundary_patches")
            assignment = _parse_patch_metadata(
                handle.attrs["boundary_patches"], patch_offsets, patch_face_ids
            )
            n_cells = _attr_count(handle.attrs, "n_cells")
            n_faces = _attr_count(handle.attrs, "n_faces")
            if "n_points" in handle.attrs and _attr_count(
                handle.attrs, "n_points"
            ) != len(mesh["points"]):
                raise ValueError("invalid HDF5 n_points")
        after = os.stat(text)
        if (before.st_dev, before.st_ino, before.st_size, before.st_mtime_ns) != (
            after.st_dev,
            after.st_ino,
            after.st_size,
            after.st_mtime_ns,
        ):
            raise ValueError("case: file changed while being read")
    except ValueError:
        raise
    except (OSError, KeyError, TypeError, RuntimeError) as exc:
        raise ValueError("case: unreadable or corrupt HDF5 file") from exc
    finally:
        if descriptor >= 0:
            os.close(descriptor)
    mesh.update(
        n_points=len(mesh["points"]),
        n_cells=n_cells,
        n_faces=n_faces,
        boundary_patch_assignment=assignment,
    )
    return mesh


def _write_report(path: Path, payload: str) -> None:
    """Create the report exclusively; existing evidence is never truncated."""
    text = _path_text(path, "output")
    parent = os.path.dirname(text)
    if parent:
        try:
            os.makedirs(parent, exist_ok=True)
        except OSError as exc:
            raise ValueError("output directory cannot be created") from exc
    try:
        descriptor = os.open(
            text, os.O_WRONLY | os.O_CREAT | os.O_EXCL | os.O_NONBLOCK, 0o644
        )
    except FileExistsError as exc:
        raise ValueError(
            "output already exists; refusing to overwrite audit evidence"
        ) from exc
    except OSError as exc:
        raise ValueError("output cannot be created") from exc
    created = os.fstat(descriptor)
    try:
        with os.fdopen(descriptor, "w", encoding="utf-8") as stream:
            stream.write(payload)
            stream.flush()
            os.fsync(stream.fileno())
    except BaseException:
        # Remove only the partial report we just created, if it is still ours.
        try:
            current = os.stat(text)
            if (created.st_dev, created.st_ino) == (
                current.st_dev,
                current.st_ino,
            ):
                os.unlink(text)
        except OSError:
            pass
        raise


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case", type=Path)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    try:
        result = audit(read_hdf5(args.case))
        payload = json.dumps(result, indent=2, allow_nan=False) + "\n"
        if args.output:
            _write_report(args.output, payload)
    except (OSError, ValueError) as exc:
        print(f"TH-03 OpenFOAM mesh audit ERROR: {exc}", file=sys.stderr)
        return 2
    print(payload, end="")
    return 0 if result["status"] == "PASS_GEOMETRY_ONLY" else 2


if __name__ == "__main__":
    raise SystemExit(main())
