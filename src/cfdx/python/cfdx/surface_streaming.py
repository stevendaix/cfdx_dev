"""Bounded, sampled surface preview for CFDX HDF5 mesh metadata.

No volume/cell topology is materialized. This is a geometric LOD preview,
NOT a full-volume streaming VTK pipeline nor a conservative sampled field.
The sampled-face fraction and original face IDs remain explicit.
"""

from __future__ import annotations

import math
import operator
import os
import stat
import unicodedata
from dataclasses import dataclass
from pathlib import Path

import h5py
import numpy as np

_MAX_PATH_CHARS = 4096
_MAX_COUNT = 2**63 - 1
# Producer caps (read_surface_preview budgets): a snapshot claiming more
# sampled geometry than the reader can ever emit is not a preview.
_MAX_SAMPLED_FACES = 20000
_MAX_SAMPLED_POINTS = 100000
_MAX_PATCH_INDEX = 4095
_UNCLEAN_CATEGORIES = frozenset({"Cc", "Cf", "Cs", "Zl", "Zp"})


def _clean_text(value: object) -> str | None:
    """Exact clean bounded text, or None; subclass hooks never run."""
    if not isinstance(value, str):
        return None
    try:
        # Judge and store the decoded exact str, not subclass hooks.
        text = str.encode(value, "utf-8").decode("utf-8")
    except UnicodeEncodeError:
        return None
    if (
        not text.strip()
        or len(text) > _MAX_PATH_CHARS
        or any(unicodedata.category(char) in _UNCLEAN_CATEGORIES for char in text)
    ):
        return None
    return text


def _checked_count(value: object) -> int | None:
    if type(value) is not int or not 0 <= value <= _MAX_COUNT:
        return None
    return value


def _checked_array(value: object, kind: str, dtype: type) -> np.ndarray | None:
    if type(value) is not np.ndarray or value.dtype.kind != kind:
        return None
    if value.dtype.itemsize > 8:
        return None
    try:
        return np.array(value, dtype=dtype, copy=True, order="C")
    except (OverflowError, ValueError):
        return None


def _checked_index_array(value: object) -> np.ndarray | None:
    if type(value) is not np.ndarray or value.dtype.kind not in "iu":
        return None
    if value.dtype.itemsize > 8 or value.ndim != 1:
        return None
    if value.size and int(value.max()) > _MAX_COUNT:
        return None
    return np.array(value, dtype=np.int64, copy=True, order="C")


@dataclass(frozen=True)
class SurfacePreview:
    points: np.ndarray
    faces: np.ndarray
    patch_indices: np.ndarray
    original_face_ids: np.ndarray
    n_boundary_faces: int
    n_total_mesh_points: int
    source: str

    def __post_init__(self) -> None:
        # Validate and normalize at construction, storing copies: direct
        # construction previously accepted any object (coverage > 1, a
        # hostile int subclass raising raw from coverage, NaN points,
        # face indices past the point table) and aliased caller arrays
        # that could be mutated into the snapshot afterwards.
        points = _checked_array(self.points, "f", np.float64)
        faces = _checked_index_array(self.faces)
        patch_indices = _checked_index_array(self.patch_indices)
        original_face_ids = _checked_index_array(self.original_face_ids)
        n_boundary_faces = _checked_count(self.n_boundary_faces)
        n_total_mesh_points = _checked_count(self.n_total_mesh_points)
        source = _clean_text(self.source)
        if (
            points is None
            or points.ndim != 2
            or points.shape[1] != 3
            or not 1 <= len(points) <= _MAX_SAMPLED_POINTS
            or not np.isfinite(points).all()
            or faces is None
            or patch_indices is None
            or original_face_ids is None
            or not 1 <= len(original_face_ids) <= _MAX_SAMPLED_FACES
            or len(patch_indices) != len(original_face_ids)
            or np.any(patch_indices < 0)
            or np.any(patch_indices > _MAX_PATCH_INDEX)
            or np.any(original_face_ids < 0)
            or n_boundary_faces is None
            or n_boundary_faces < len(original_face_ids)
            or n_total_mesh_points is None
            or n_total_mesh_points < len(points)
            or source is None
        ):
            raise ValueError("invalid surface preview snapshot")
        # The face buffer must be exactly len(original_face_ids) polygons
        # of 3..16 in-range point indices, consuming the whole buffer.
        pos = 0
        for _ in range(len(original_face_ids)):
            if pos >= len(faces):
                raise ValueError("invalid surface preview snapshot")
            length = int(faces[pos])
            polygon = faces[pos + 1 : pos + 1 + length]
            if (
                not 3 <= length <= 16
                or len(polygon) != length
                or np.any(polygon < 0)
                or np.any(polygon >= len(points))
                or len(np.unique(polygon)) != length
            ):
                raise ValueError("invalid surface preview snapshot")
            pos += length + 1
        if pos != len(faces):
            raise ValueError("invalid surface preview snapshot")
        object.__setattr__(self, "points", points)
        object.__setattr__(self, "faces", faces)
        object.__setattr__(self, "patch_indices", patch_indices)
        object.__setattr__(self, "original_face_ids", original_face_ids)
        object.__setattr__(self, "n_boundary_faces", n_boundary_faces)
        object.__setattr__(self, "n_total_mesh_points", n_total_mesh_points)
        object.__setattr__(self, "source", source)

    @property
    def coverage(self) -> float:
        # Re-judge the stored values: a frozen snapshot can still be
        # tampered with through object.__setattr__ after construction.
        n_boundary_faces = _checked_count(self.n_boundary_faces)
        if (
            n_boundary_faces is None
            or type(self.original_face_ids) is not np.ndarray
            or self.original_face_ids.ndim != 1
            or not 1 <= len(self.original_face_ids) <= n_boundary_faces
        ):
            raise ValueError("invalid surface preview snapshot")
        return float(len(self.original_face_ids)) / n_boundary_faces


def _safe_dataset(h5, name, rank, kind, max_chunk_bytes=4 * 1024 * 1024):
    if not isinstance(h5.get(name, getlink=True), h5py.HardLink):
        raise ValueError(f"missing or untrusted HDF5 dataset {name}")  # noqa: TRY004
    ds = h5.get(name)
    if (
        not isinstance(ds, h5py.Dataset)
        or ds.is_virtual
        or ds.external
        or ds.ndim != rank
        or ds.dtype.kind not in kind
        or ds.dtype.itemsize > 8
    ):
        raise ValueError(f"unsupported or unsafe HDF5 dataset {name}")
    if ds.chunks and math.prod(ds.chunks) * ds.dtype.itemsize > max_chunk_bytes:
        raise ValueError(f"HDF5 chunk exceeds safe preview memory budget: {name}")
    return ds


def read_surface_preview(
    path: str | Path, *, max_faces: int = 5000, max_vertices: int = 30000
) -> SurfacePreview:
    """Read an evenly decimated subset of real boundary faces, not generated cells.

    Face/point indices are checked against the original datasets and all reads
    are bounded by max_faces/max_vertices. Never use the returned face order
    as a CFDX cell index; only original_face_ids are stable.
    """
    # Normalize through __index__ before applying the caps: comparing or
    # int()-converting the raw object would let a registered Integral with
    # lying comparisons / a divergent __int__ widen the documented budgets.
    budgets = []
    for value, low, high in ((max_faces, 1, 20000), (max_vertices, 3, 100000)):
        if isinstance(value, bool):
            raise ValueError("unsafe surface preview budget")  # noqa: TRY004
        try:
            normalized = operator.index(value)
        except Exception as exc:
            raise ValueError("unsafe surface preview budget") from exc
        if type(normalized) is not int or not low <= normalized <= high:
            raise ValueError("unsafe surface preview budget")
        budgets.append(normalized)
    max_faces, max_vertices = budgets
    # Resolve the path exactly once, as clean bounded text: calling
    # os.fspath separately for validation and for Path(...) let a hostile
    # __fspath__ escape as a raw RuntimeError and a flip-flopping one
    # validate one value and open another; unclean/over-long text reached
    # HDF5 and reported a raw OSError (and poisoned the snapshot source).
    if not isinstance(path, (str, os.PathLike)):
        raise ValueError("surface preview path must be a non-empty path")  # noqa: TRY004
    try:
        raw_path = os.fspath(path)
    except Exception:  # noqa: BLE001 - a hostile __fspath__ is invalid input
        raise ValueError("surface preview path must be a non-empty path") from None
    text_path = _clean_text(raw_path)
    if text_path is None:
        raise ValueError("surface preview path must be a non-empty clean path")
    path = Path(text_path)
    # Open through a descriptor that refuses symlinks and never blocks:
    # is_symlink()+open was a TOCTOU race, and a FIFO blocked forever.
    # The descriptor is then required to be a regular file, so HDF5 only
    # ever reads the exact file that was checked.
    flags = os.O_RDONLY | getattr(os, "O_NOFOLLOW", 0) | getattr(os, "O_NONBLOCK", 0)
    try:
        descriptor = os.open(path, flags)
    except OSError as exc:
        if path.is_symlink():
            raise ValueError("surface preview refuses a symbolic-link input") from exc
        raise
    try:
        if not stat.S_ISREG(os.fstat(descriptor).st_mode):
            raise ValueError("surface preview input must be a regular file")
        stream = os.fdopen(descriptor, "rb")
    except BaseException:
        os.close(descriptor)
        raise
    with stream, h5py.File(stream, "r") as h5:
        pts = _safe_dataset(h5, "points", 2, "fiu")
        offsets = _safe_dataset(h5, "face_offsets", 1, "iu")
        vertices = _safe_dataset(h5, "face_vertices", 1, "iu")
        bfaces = _safe_dataset(h5, "patch_face_ids", 1, "iu")
        po = _safe_dataset(h5, "patch_face_offsets", 1, "iu")
        if pts.shape[1] != 3 or pts.shape[0] == 0 or po.size < 2 or po.size > 4097:
            raise ValueError("invalid point/patch metadata")
        patch_offsets = np.asarray(po[:], dtype=np.int64)
        if (
            patch_offsets[0] != 0
            or patch_offsets[-1] != bfaces.size
            # Bound every interior offset before the diff: values such as
            # [0, 9e18, -9e18, count] overflow int64 diff into looking
            # monotonic and silently attribute faces to the wrong patch.
            or np.any(patch_offsets < 0)
            or np.any(patch_offsets > bfaces.size)
            or np.any(np.diff(patch_offsets) < 0)
            or offsets.size < 2
        ):
            raise ValueError("broken patch/face offsets")
        face_endpoints = np.asarray(offsets[[0, -1]], dtype=np.int64)
        if face_endpoints[0] != 0 or face_endpoints[1] != vertices.size:
            raise ValueError("broken patch/face offsets")
        count = int(bfaces.size)
        if count < 1:
            raise ValueError("no boundary faces available")
        indices = np.unique(
            np.linspace(0, count - 1, num=min(count, max_faces), dtype=np.int64)
        )
        patch_ix = np.searchsorted(patch_offsets, indices, side="right") - 1
        if np.any(patch_ix < 0) or np.any(patch_ix >= len(patch_offsets) - 1):
            raise ValueError("boundary face lies outside patch table")
        ids = np.asarray(bfaces[indices], dtype=np.int64)
        if np.any(ids < 0) or np.any(ids >= offsets.size - 1):
            raise ValueError("boundary face references an invalid face")
        face_ids_unique, inv = np.unique(ids, return_inverse=True)
        starts = np.asarray(offsets[face_ids_unique], dtype=np.int64)
        stops = np.asarray(offsets[face_ids_unique + 1], dtype=np.int64)
        sizes = stops - starts
        if (
            np.any(sizes < 3)
            or np.any(sizes > 16)
            or np.any(starts < 0)
            or np.any(stops > vertices.size)
        ):
            raise ValueError("boundary polygon has unsafe or invalid connectivity")
        if int(sizes[inv].sum()) > max_vertices:
            raise ValueError("surface face budget exceeds vertex-index budget")
        polys = [
            np.asarray(vertices[a:b], dtype=np.int64) for a, b in zip(starts, stops)
        ]
        if any(len(np.unique(polygon)) != len(polygon) for polygon in polys):
            raise ValueError("boundary polygon has repeated vertices")
        polygons = [polys[index] for index in inv]
        all_ids = np.concatenate(polygons)
        unique_ids, map_back = np.unique(all_ids, return_inverse=True)
        if (
            len(unique_ids) > max_vertices
            or np.any(unique_ids < 0)
            or np.any(unique_ids >= pts.shape[0])
        ):
            raise ValueError("surface preview point budget or indices invalid")
        point_coordinates = np.asarray(pts[unique_ids], dtype=np.float64)
        if (
            point_coordinates.shape != (len(unique_ids), 3)
            or not np.isfinite(point_coordinates).all()
        ):
            raise ValueError("surface preview contains nonfinite coordinates")
        face_buffer = np.empty(len(map_back) + len(polygons), dtype=np.int64)
        pos = 0
        cursor = 0
        for polygon in polygons:
            length = len(polygon)
            face_buffer[pos] = length
            face_buffer[pos + 1 : pos + 1 + length] = map_back[cursor : cursor + length]
            pos += length + 1
            cursor += length
        return SurfacePreview(
            point_coordinates,
            face_buffer,
            patch_ix,
            ids,
            count,
            int(pts.shape[0]),
            str(path.resolve()),
        )


def main(argv: list[str] | None = None) -> int:
    """Display counts of verified sampled boundary faces, not volume fields."""
    import argparse
    import json

    parser = argparse.ArgumentParser(
        description="Bounded CFDX HDF5 boundary surface preview"
    )
    parser.add_argument("file", type=Path)
    parser.add_argument("--max-faces", type=int, default=5000)
    args = parser.parse_args(argv)
    try:
        result = read_surface_preview(args.file, max_faces=args.max_faces)
    except (OSError, ValueError, KeyError) as exc:
        parser.exit(2, f"Surface preview refused: {exc}\n")
    print(
        json.dumps(
            {
                "source": result.source,
                "sampled_boundary_faces": len(result.original_face_ids),
                "total_boundary_faces": result.n_boundary_faces,
                "sample_fraction": result.coverage,
                "sampled_points": len(result.points),
                "full_volume_available": False,
                "convergence_certificate": False,
            },
            indent=2,
            allow_nan=False,
        )
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
