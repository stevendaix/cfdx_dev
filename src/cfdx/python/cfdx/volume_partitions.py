"""Bounded *actual polyhedral cell* tile reader for CFDX HDF5 volume meshes.

Unlike the boundary surface LOD, every cell in a requested contiguous range
is reconstructed from its original face connectivity. Only that range, the
faces it references, and its points are read. The caller may render one tile
at a time on CPU/GPU via VTK; no GPU-compute, global grid, streaming executive,
AMR or distributed rendering capability is implied by this reader.
"""

from __future__ import annotations

import math
import os
import stat
from dataclasses import dataclass
from pathlib import Path

import h5py
import numpy as np

from .progressive_fields import _exact_int, _exact_text, _exact_tuple, _field, _is_clean

MAX_TILE_CELLS = 512
MAX_TILE_BYTES = 16 * 1024 * 1024


def _validated_path(path: str | Path) -> str:
    """Resolve a volume mesh path exactly once, as clean exact text.

    A hostile ``__fspath__`` previously escaped as a raw ``RuntimeError``
    and blank/control/format/oversized text as a misleading raw
    ``OSError``. Mirrors progressive_fields.
    """
    if not isinstance(path, (str, os.PathLike)):
        raise TypeError("volume partition path must be a string or path-like")
    try:
        raw = os.fspath(path)
    except Exception:  # noqa: BLE001 - a hostile __fspath__ is invalid input
        raise TypeError("volume partition path must be a string or path-like") from None
    if not isinstance(raw, str):
        raise TypeError("volume partition path must be a string or path-like")
    text = _exact_text(raw)
    if text is not None and (not text or "\x00" in text):
        raise ValueError("volume partition path must not be empty or contain NUL")
    if text is None or not text.strip() or len(text) > 4096 or not _is_clean(text):
        raise ValueError(
            "volume partition path must not be blank or contain "
            "control/format characters or exceed 4096 characters"
        )
    return text


def _clean_field_name(value: object) -> str | None:
    """Exact ``/fields/...`` dataset path, or None (mirrors _field)."""
    text = _exact_text(value)
    components = text.split("/")[1:] if text is not None else []
    if (
        text is None
        or len(text) > 4096
        or not _is_clean(text)
        or len(components) < 2
        or components[0] != "fields"
        or any(component in ("", ".", "..") for component in components)
    ):
        return None
    return text


def _exact_array(value: object, label: str, kind: str, dtype) -> np.ndarray:
    if not isinstance(value, np.ndarray) or value.dtype.kind not in kind:
        raise ValueError(f"volume partition {label} must be a numeric array")
    if value.dtype.kind == "u" and value.size and int(value.max()) > 2**63 - 1:
        raise ValueError(f"volume partition {label} exceeds int64")
    # Copy through the base class: an ndarray subclass cannot smuggle
    # overridden behaviour into consumers, and later mutation of the
    # caller's array cannot rewrite a frozen tile.
    return np.array(value, dtype=dtype, copy=True, subok=False)


@dataclass(frozen=True, slots=True)
class VolumePartition:
    source: str
    source_identity: tuple[int, int, int, int]
    original_cell_ids: np.ndarray
    original_point_ids: np.ndarray
    points: np.ndarray
    polyhedron_stream: np.ndarray
    field_name: str | None
    field_values: np.ndarray | None
    total_cells: int
    max_bytes: int

    def __post_init__(self) -> None:
        # A directly constructed tile must satisfy the same invariants
        # the reader guarantees: hostile subclasses, format text,
        # inconsistent counts and malformed streams previously reached
        # fraction/as_pyvista/display consumers unchecked (total_cells=0
        # even divided by zero). Mirrors the report dataclasses.
        source = _exact_text(self.source)
        if (
            source is None
            or not source.strip()
            or len(source) > 4096
            or not _is_clean(source)
        ):
            raise ValueError("volume partition source must be clean text")
        object.__setattr__(self, "source", source)
        identity = _exact_tuple(self.source_identity)
        if identity is None or len(identity) != 4:
            raise ValueError("volume partition source identity is invalid")
        identity = tuple(
            _exact_int(item, "volume partition source identity") for item in identity
        )
        # Device, inode and size are nonnegative; timestamps before the Unix
        # epoch are valid signed nanosecond values.
        if any(item < 0 or item > 2**63 - 1 for item in identity[:3]) or not (
            -(2**63) <= identity[3] <= 2**63 - 1
        ):
            raise ValueError("volume partition source identity is invalid")
        object.__setattr__(self, "source_identity", identity)
        total = _exact_int(self.total_cells, "volume partition total_cells")
        max_bytes = _exact_int(self.max_bytes, "volume partition max_bytes")
        if total < 1 or total > 2**63 - 1:
            raise ValueError("volume partition total_cells must be positive")
        if not 1024 * 1024 <= max_bytes <= MAX_TILE_BYTES:
            raise ValueError("volume partition max_bytes is outside the tile budget")
        object.__setattr__(self, "total_cells", total)
        object.__setattr__(self, "max_bytes", max_bytes)
        cell_ids = _exact_array(
            self.original_cell_ids, "original_cell_ids", "iu", np.int64
        )
        point_ids = _exact_array(
            self.original_point_ids, "original_point_ids", "iu", np.int64
        )
        points = _exact_array(self.points, "points", "fiu", np.float64)
        stream = _exact_array(
            self.polyhedron_stream, "polyhedron_stream", "iu", np.int64
        )
        if (
            cell_ids.ndim != 1
            or not 1 <= len(cell_ids) <= MAX_TILE_CELLS
            or cell_ids[0] < 0
            or cell_ids[-1] >= total
            or np.any(np.diff(cell_ids) != 1)
        ):
            raise ValueError("volume partition cell ids are not a tile range")
        if (
            point_ids.ndim != 1
            or len(point_ids) < 4
            or len(point_ids) > 65536
            or point_ids[0] < 0
            or np.any(np.diff(point_ids) <= 0)
        ):
            raise ValueError("volume partition point ids are invalid")
        if points.shape != (len(point_ids), 3) or not np.isfinite(points).all():
            raise ValueError("volume partition points are invalid")
        if stream.ndim != 1 or not len(stream):
            raise ValueError("volume partition polyhedron stream is invalid")
        cursor = 0
        for _ in cell_ids:
            if cursor >= len(stream) or not 4 <= stream[cursor] <= 64:
                raise ValueError("volume partition polyhedron stream is invalid")
            face_count = int(stream[cursor])
            cursor += 1
            for _ in range(face_count):
                if cursor >= len(stream) or not 3 <= stream[cursor] <= 32:
                    raise ValueError("volume partition polyhedron stream is invalid")
                vertex_count = int(stream[cursor])
                cursor += 1
                vertices = stream[cursor : cursor + vertex_count]
                if len(vertices) != vertex_count or np.any(
                    (vertices < 0) | (vertices >= len(point_ids))
                ):
                    raise ValueError("volume partition polyhedron stream is invalid")
                cursor += vertex_count
        if cursor != len(stream):
            raise ValueError("volume partition polyhedron stream has trailing values")
        if (self.field_name is None) != (self.field_values is None):
            raise ValueError("volume partition field name/values are inconsistent")
        values = None
        if self.field_name is not None:
            field_name = _clean_field_name(self.field_name)
            if field_name is None:
                raise ValueError(
                    "volume partition field must be an absolute /fields/... path"
                )
            object.__setattr__(self, "field_name", field_name)
            values = _exact_array(self.field_values, "field_values", "fiu", np.float64)
            if values.shape != (len(cell_ids),) or not np.isfinite(values).all():
                raise ValueError("volume partition field values are invalid")
        stored = (
            cell_ids.nbytes
            + point_ids.nbytes
            + points.nbytes
            + stream.nbytes
            + (0 if values is None else values.nbytes)
        )
        if stored > max_bytes:
            raise ValueError("volume partition exceeds its memory budget")
        object.__setattr__(self, "original_cell_ids", cell_ids)
        object.__setattr__(self, "original_point_ids", point_ids)
        object.__setattr__(self, "points", points)
        object.__setattr__(self, "polyhedron_stream", stream)
        object.__setattr__(self, "field_values", values)

    @property
    def fraction(self) -> float:
        return len(self.original_cell_ids) / self.total_cells

    def as_pyvista(self, pv):
        """Build a native VTK polyhedron grid; renderer support is independent."""
        import vtk

        points = vtk.vtkPoints()
        points.SetNumberOfPoints(len(self.points))
        for index, point in enumerate(self.points):
            points.SetPoint(index, *map(float, point))

        stream = self.polyhedron_stream.tolist()
        cursor = 0
        grid = vtk.vtkUnstructuredGrid()
        grid.SetPoints(points)
        grid.Allocate(len(self.original_cell_ids))

        for _ in self.original_cell_ids:
            if cursor >= len(stream):
                raise ValueError("polyhedron face stream is truncated")
            face_count = int(stream[cursor])
            cursor += 1
            if face_count < 4:
                raise ValueError("polyhedron must contain at least four faces")
            faces = vtk.vtkCellArray()
            cell_point_ids = set()
            for _ in range(face_count):
                if cursor >= len(stream):
                    raise ValueError("polyhedron face stream is truncated")
                vertex_count = int(stream[cursor])
                cursor += 1
                if vertex_count < 3 or cursor + vertex_count > len(stream):
                    raise ValueError("polyhedron face has an invalid vertex count")
                vertices = [
                    int(value) for value in stream[cursor : cursor + vertex_count]
                ]
                cursor += vertex_count
                if any(vertex < 0 or vertex >= len(self.points) for vertex in vertices):
                    raise ValueError("polyhedron face references an invalid point")
                cell_point_ids.update(vertices)
                faces.InsertNextCell(vertex_count)
                for vertex in vertices:
                    faces.InsertCellPoint(vertex)
            point_ids = sorted(cell_point_ids)
            if len(point_ids) < 4:
                raise ValueError("polyhedron has fewer than four unique points")
            grid.InsertNextCell(vtk.VTK_POLYHEDRON, len(point_ids), point_ids, faces)

        if cursor != len(stream):
            raise ValueError("polyhedron face stream contains trailing values")
        result = pv.wrap(grid)
        result.cell_data["CFDX_original_cell_id"] = self.original_cell_ids
        result.point_data["CFDX_original_point_id"] = self.original_point_ids
        if self.field_name is not None:
            result.cell_data[self.field_name] = self.field_values
        return result


def _dataset(h5: h5py.File, name: str, rank: int, kind: str) -> h5py.Dataset:
    link = h5.get(name, getlink=True)
    data = h5.get(name)
    if (
        not isinstance(link, h5py.HardLink)
        or not isinstance(data, h5py.Dataset)
        or data.is_virtual
        or data.external
        or data.ndim != rank
        or data.dtype.kind not in kind
        or data.dtype.itemsize > 8
    ):
        raise ValueError(f"volume tile rejected unsafe HDF5 dataset: {name}")
    if data.chunks and math.prod(data.chunks) * data.dtype.itemsize > 8 * 1024 * 1024:
        raise ValueError(f"volume tile HDF5 compressed chunk exceeds budget: {name}")
    return data


def read_volume_partition(
    path: str | Path,
    start_cell: int,
    *,
    count: int = 128,
    field: str | None = None,
    max_bytes: int = MAX_TILE_BYTES,
) -> VolumePartition:
    try:
        start_cell = _exact_int(start_cell, "volume tile start")
        count = _exact_int(count, "volume tile count")
        max_bytes = _exact_int(max_bytes, "volume tile memory budget")
    except ValueError:
        raise ValueError(
            "invalid volume tile cell count/start or memory budget"
        ) from None
    if (
        start_cell < 0
        or not 1 <= count <= MAX_TILE_CELLS
        or not 1024 * 1024 <= max_bytes <= MAX_TILE_BYTES
    ):
        raise ValueError("invalid volume tile cell count/start or memory budget")
    if field is not None:
        # Exact clean text once: the stored field_name must be the same
        # value _field opens, not a hostile str subclass.
        field = _clean_field_name(field)
        if field is None:
            raise ValueError(
                "volume tile field must be an absolute /fields/... dataset path"
            )
    path = Path(_validated_path(path))
    if path.is_symlink():
        raise ValueError("volume partition cannot read symbolic-link input")

    def identity():
        s = path.stat()
        if not stat.S_ISREG(s.st_mode):
            raise ValueError("volume partition source is not a regular file")
        return (s.st_dev, s.st_ino, s.st_size, s.st_mtime_ns)

    before = identity()
    with h5py.File(path, "r") as h5:
        points = _dataset(h5, "points", 2, "fiu")
        fv = _dataset(h5, "face_vertices", 1, "iu")
        fo = _dataset(h5, "face_offsets", 1, "iu")
        cf = _dataset(h5, "cell_faces", 1, "iu")
        co = _dataset(h5, "cell_offsets", 1, "iu")
        total = co.size - 1
        if (
            total < 1
            or start_cell >= total
            or start_cell + count > total
            or points.shape[1:] != (3,)
            or points.shape[0] < 4
        ):
            raise ValueError("volume tile range does not fit original mesh")
        # Reading offsets is O(count), NOT O(total mesh size).
        offsets = np.asarray(co[start_cell : start_cell + count + 1], dtype=np.int64)
        if (
            offsets[0] < 0
            or offsets[-1] > cf.size
            or np.any(np.diff(offsets) < 4)
            or int(offsets[-1] - offsets[0]) > count * 64
        ):
            raise ValueError("volume tile cell offsets/face count invalid")
        cell_faces = np.asarray(cf[int(offsets[0]) : int(offsets[-1])], dtype=np.int64)
        unique_faces = np.unique(cell_faces)
        if (
            len(unique_faces) > count * 64
            or len(unique_faces) == 0
            or unique_faces[0] < 0
            or unique_faces[-1] >= fo.size - 1
        ):
            raise ValueError("volume tile references invalid faces")
        # The native CSR layout stores each internal face once, oriented
        # for its owner. A neighbour cell must use the reversed ring.
        # Older standalone polyhedral witnesses without ownership metadata
        # already supply a separate outward ring for each cell.
        has_owner = "owner" in h5
        has_neighbour = "neighbour" in h5
        topology = h5.attrs.get("mesh_topology", "")
        native_csr = isinstance(topology, (str, bytes)) and topology in (
            "cfdx-csr-v1",
            b"cfdx-csr-v1",
        )
        if has_owner != has_neighbour or (native_csr and not has_owner):
            raise ValueError("volume tile has incomplete face ownership")
        ownership = None
        owners = neighbours = np.empty(0, dtype=np.int64)
        if has_owner:
            owner_data = _dataset(h5, "owner", 1, "iu")
            neighbour_data = _dataset(h5, "neighbour", 1, "i")
            if owner_data.size != fo.size - 1 or neighbour_data.size != fo.size - 1:
                raise ValueError("volume tile face ownership size mismatch")
            owners = np.asarray(owner_data[unique_faces], dtype=np.int64)
            neighbours = np.asarray(neighbour_data[unique_faces], dtype=np.int64)
            if (
                np.any(owners < 0)
                or np.any(owners >= total)
                or np.any(neighbours < -1)
                or np.any(neighbours >= total)
                or np.any(owners == neighbours)
            ):
                raise ValueError("volume tile has invalid face ownership")
            ownership = dict(
                zip(map(int, unique_faces), zip(map(int, owners), map(int, neighbours)))
            )
        starts = np.asarray(fo[unique_faces], dtype=np.int64)
        stops = np.asarray(fo[unique_faces + 1], dtype=np.int64)
        sizes = stops - starts
        if (
            np.any(sizes < 3)
            or np.any(sizes > 32)
            or np.any(starts < 0)
            or np.any(stops > fv.size)
            or int(sizes.sum()) > 65536
        ):
            raise ValueError("volume tile has malformed or excessive face vertices")
        faces = {
            int(fid): np.asarray(fv[int(a) : int(b)], dtype=np.int64)
            for fid, a, b in zip(unique_faces, starts, stops)
        }
        all_ids = np.concatenate(list(faces.values()))
        unique_points = np.unique(all_ids)
        if (
            len(unique_points) > 65536
            or unique_points[0] < 0
            or unique_points[-1] >= points.shape[0]
        ):
            raise ValueError("volume tile has invalid original point IDs")
        coords = np.asarray(points[unique_points], dtype=np.float64)
        if not np.isfinite(coords).all():
            raise ValueError("volume tile has non-finite geometry")
        # np.searchsorted on sorted global IDs maps original face vertex IDs
        # to local VTK IDs without loading unrelated points.
        local_faces = {
            fid: np.searchsorted(unique_points, vertices)
            for fid, vertices in faces.items()
        }
        stream: list[int] = []
        for local_cell in range(count):
            begin = int(offsets[local_cell] - offsets[0])
            end = int(offsets[local_cell + 1] - offsets[0])
            face_ids = cell_faces[begin:end]
            if len(set(map(int, face_ids))) != len(face_ids):
                raise ValueError("volume tile contains duplicate cell face IDs")
            # Avoid handing VTK a surface with missing/duplicated edges: a
            # polyhedron must have two incident faces per undirected edge.
            edges: dict[tuple[int, int], list[int]] = {}
            directed: dict[tuple[int, int], int] = {}
            vertices_in_cell: set[int] = set()
            stream.append(len(face_ids))
            oriented_rings = []
            for face_index, fid in enumerate(face_ids):
                vertices = local_faces[int(fid)]
                if ownership is not None:
                    owner, neighbour = ownership[int(fid)]
                    cell_id = start_cell + local_cell
                    if cell_id == neighbour:
                        vertices = vertices[::-1]
                    elif cell_id != owner:
                        raise ValueError(
                            "volume tile cell is not incident to referenced face"
                        )
                oriented_rings.append(vertices)
                if len(set(map(int, vertices))) != len(vertices):
                    raise ValueError("volume tile polyhedral face repeats vertices")
                for k in range(len(vertices)):
                    a, b = int(vertices[k]), int(vertices[(k + 1) % len(vertices)])
                    key = (min(a, b), max(a, b))
                    edges.setdefault(key, []).append(face_index)
                    directed[(a, b)] = directed.get((a, b), 0) + 1
                    vertices_in_cell.add(a)
                stream.append(len(vertices))
                stream.extend(map(int, vertices))
            if (
                len(vertices_in_cell) < 4
                or not edges
                or any(len(v) != 2 for v in edges.values())
                or any(v != 1 for v in directed.values())
            ):
                raise ValueError("volume tile has open/nonmanifold polyhedral cell")
            # Edge pairing alone also accepts several closed shells (or
            # shells pinched at one vertex) claimed as a single cell.
            # The faces of one polyhedron form a single component when
            # joined across shared edges.
            adjacency: list[set[int]] = [set() for _ in face_ids]
            for first, second in edges.values():
                adjacency[first].add(second)
                adjacency[second].add(first)
            reached = {0}
            frontier = [0]
            while frontier:
                for neighbour in adjacency[frontier.pop()]:
                    if neighbour not in reached:
                        reached.add(neighbour)
                        frontier.append(neighbour)
            if len(reached) != len(face_ids):
                raise ValueError("volume tile has disconnected polyhedral cell shells")
            # A closed oriented surface can still be geometrically flat or
            # inverted (all faces flipped); VTK would receive a degenerate
            # polyhedron.  Signed volume in units of the largest coordinate
            # offset (exact power of two) is scale invariant.
            vertex_ids = sorted(vertices_in_cell)
            cell_coords = coords[vertex_ids]
            with np.errstate(over="ignore"):
                offsets_xyz = cell_coords - cell_coords[0]
            if not np.isfinite(offsets_xyz).all():
                # A finite pair of coordinates can have an overflowing
                # difference. Scale coordinates first only on this path.
                exponent = math.frexp(float(np.max(np.abs(cell_coords))))[1]
                scaled_coords = np.ldexp(cell_coords, -exponent)
                offsets_xyz = scaled_coords - scaled_coords[0]
            scale = float(np.max(np.abs(offsets_xyz)))
            if not math.isfinite(scale) or scale == 0.0:
                raise ValueError("volume tile has degenerate polyhedral cell")
            # Scale the array directly: 2**1024 need not be representable
            # even though its reciprocal and the scaled offsets are finite.
            normalized = np.ldexp(offsets_xyz, -math.frexp(scale)[1])
            local = dict(zip(vertex_ids, normalized))
            terms = []
            for vertices in oriented_rings:
                ring = [local[int(v)] for v in vertices]
                for k in range(1, len(ring) - 1):
                    terms.append(float(np.dot(ring[0], np.cross(ring[k], ring[k + 1]))))
            signed_volume = math.fsum(terms)
            if not math.isfinite(signed_volume) or signed_volume <= 0.0:
                raise ValueError("volume tile has degenerate/inverted polyhedral cell")
        values = None
        if field is not None:
            ds = _field(h5, field)
            if ds.size != total:
                raise ValueError(
                    "volume tile scalar does not correspond to CFDX cell count"
                )
            values = np.asarray(ds[start_cell : start_cell + count], dtype=np.float64)
            if not np.isfinite(values).all():
                raise ValueError("volume tile scalar contains non-finite data")
        cell_ids = np.arange(start_cell, start_cell + count, dtype=np.int64)
        stream_array = np.asarray(stream, dtype=np.int64)
        consumed = (
            offsets.nbytes
            + cell_faces.nbytes
            + starts.nbytes
            + stops.nbytes
            + owners.nbytes
            + neighbours.nbytes
            + all_ids.nbytes
            + unique_points.nbytes
            + coords.nbytes
            + stream_array.nbytes
            + sum(v.nbytes for v in faces.values())
            + (0 if values is None else values.nbytes)
        )
        if consumed > max_bytes:
            raise ValueError("volume tile exceeds memory budget")
    if before != identity():
        raise ValueError("volume tile source changed while reading")
    return VolumePartition(
        str(path.resolve()),
        before,
        cell_ids,
        unique_points,
        coords,
        stream_array,
        field,
        values,
        total,
        max_bytes,
    )


def main(argv: list[str] | None = None) -> int:
    import argparse
    import json

    p = argparse.ArgumentParser(description="Safely read CFDX polyhedral volume tiles")
    p.add_argument("mesh", type=Path)
    p.add_argument("--start", type=int, default=0)
    p.add_argument("--count", type=int, default=128)
    p.add_argument("--field")
    args = p.parse_args(argv)
    try:
        tile = read_volume_partition(
            args.mesh, args.start, count=args.count, field=args.field
        )
    except (ValueError, OSError) as exc:
        p.exit(2, f"Volume tile refused: {exc}\n")
    print(
        json.dumps(
            {
                "mesh": tile.source,
                "total_cells": tile.total_cells,
                "first_cell": int(tile.original_cell_ids[0]),
                "cells_in_tile": len(tile.original_cell_ids),
                "fraction": tile.fraction,
                "points_loaded": len(tile.points),
                "renderer": "external_vtk_cpu_or_opengl_not_device_certified",
                "scientific_convergence_certificate": False,
            },
            indent=2,
        )
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
