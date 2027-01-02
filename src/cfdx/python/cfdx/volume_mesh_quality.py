"""Bounded volumetric mesh skewness diagnostics for CFDX HDF5 meshes.

The metric follows CFDX core/geometry/mesh_quality.h: distance from the face
centre to the owner-neighbour cell-centre line, normalized by the centre
distance. Cell centres follow GeometryCache's face-area-weighted construction.
Boundary faces are excluded.
"""

from __future__ import annotations

import os
import unicodedata
from dataclasses import dataclass
from math import frexp, isfinite, prod
from numbers import Real
from pathlib import Path
from typing import Any

import numpy as np

MAX_VOLUME_CELLS = 100_000
MAX_VOLUME_FACES = 500_000
MAX_VOLUME_CONNECTIVITY = 2_000_000
MAX_VOLUME_SOURCE_BYTES = 64 * 1024 * 1024
# Logical element cap per input array, checked before any scan or
# conversion allocates in proportion to the size: a broadcast view is a
# tiny object whose logical size would otherwise drive the allocation,
# and raised caller limits must not reopen that hole. Same budget as
# mesh_quality/mesh_topology; the file reader's byte budget stays far
# below it.
_MAX_ELEMENTS = 100_000_000
_MAX_COUNT = 2**63 - 1
_CHUNK = 65_536


def _exact_int(value: Any) -> int | None:
    if isinstance(value, (bool, np.bool_)):
        return None
    try:
        # Direct call: operator.index would launder a bool result to 1.
        result = value.__index__()
    except Exception:  # noqa: BLE001 - a hostile __index__ is invalid input
        return None
    # A custom __index__ can return a bool or an int so large that
    # formatting it in a later message fails outright; limits and stat
    # fields are int64-bounded in the rest of the application.
    if type(result) is not int or not -(2**63) <= result <= _MAX_COUNT:
        return None
    return result


def _validated_limit(value: Any, label: str, *, minimum: int) -> int:
    limit = _exact_int(value)
    if limit is None:
        raise ValueError(f"{label} must be an integer")
    if limit < minimum:
        raise ValueError(f"{label} must be at least {minimum}")
    return limit


def _validated_threshold(value: Any) -> float:
    if isinstance(value, (bool, np.bool_)) or not isinstance(value, Real):
        raise ValueError(  # noqa: TRY004
            "skewness threshold must be finite and positive"
        )
    try:
        threshold = float(value)
    except Exception:  # noqa: BLE001 - hostile/overflowing Real is invalid
        raise ValueError("skewness threshold must be finite and positive") from None
    if not isfinite(threshold) or threshold <= 0:
        raise ValueError("skewness threshold must be finite and positive")
    return threshold


def _snapshot_sequence(
    values: list | tuple, *, message: str, name: str, depth: int, budget: list[int]
) -> list:
    """Copy a plain list/tuple once, rejecting coerced or hostile leaves.

    Traversing the input a second time (once to reject bools, once in
    ``np.asarray``) let a list subclass present clean values first and
    bools second. Only exact sequences of exact scalars are copied, so
    no user code runs during the later NumPy conversion either.
    Containers count against the budget too, so a breadth of empty
    nested lists cannot drive an unbounded copy.
    """
    if depth > 8:
        raise ValueError(message)
    budget[0] += 1
    if budget[0] > _MAX_ELEMENTS:
        raise ValueError(f"{name} exceeds the {_MAX_ELEMENTS}-element safety budget")
    snapshot = []
    for item in values:
        if type(item) in (list, tuple):
            snapshot.append(
                _snapshot_sequence(
                    item, message=message, name=name, depth=depth + 1, budget=budget
                )
            )
            continue
        if isinstance(item, (bool, np.bool_)) or not (
            type(item) in (int, float) or isinstance(item, (np.integer, np.floating))
        ):
            raise ValueError(message)
        budget[0] += 1
        if budget[0] > _MAX_ELEMENTS:
            raise ValueError(
                f"{name} exceeds the {_MAX_ELEMENTS}-element safety budget"
            )
        snapshot.append(item)
    return snapshot


def _as_array(values: Any, *, name: str, message: str) -> np.ndarray:
    """Return ``values`` as an ndarray without running user code.

    Exact ndarrays and memoryviews are used as views (their dtype is
    checked by the caller); plain lists/tuples are snapshot-copied once.
    Anything else -- array subclasses such as masked arrays (whose mask
    ``np.asarray`` silently drops), custom ``__array__`` objects, sets,
    generators, bytes -- is rejected instead of coerced.
    """
    if type(values) is np.ndarray:
        if values.size > _MAX_ELEMENTS:
            raise ValueError(
                f"{name} exceeds the {_MAX_ELEMENTS}-element safety budget"
            )
        return values
    if type(values) is memoryview:
        if values.format in (None, "B", "b", "c"):
            raise ValueError(message)
        if prod(values.shape) > _MAX_ELEMENTS:
            raise ValueError(
                f"{name} exceeds the {_MAX_ELEMENTS}-element safety budget"
            )
        try:
            return np.asarray(values)
        except Exception:  # noqa: BLE001 - malformed buffer
            raise ValueError(message) from None
    if type(values) in (list, tuple):
        snapshot = _snapshot_sequence(
            values, message=message, name=name, depth=0, budget=[0]
        )
        try:
            return np.asarray(snapshot)
        except Exception:  # noqa: BLE001 - malformed sequence
            raise ValueError(message) from None
    raise ValueError(message)


def _validated_signature(
    expected_signature: tuple[int, int, int, int],
) -> tuple[int, int, int, int]:
    # Exact container only: a subclass may lie about its length or
    # raise from iteration instead of yielding the four components.
    if type(expected_signature) not in (tuple, list) or len(expected_signature) != 4:
        raise ValueError("invalid expected signature")
    values = [_exact_int(value) for value in expected_signature]
    # st_mtime_ns (last component) is negative before the epoch; all
    # four are int64 stat fields (same bounds as the case-file panel
    # and mesh_health signature contracts).
    if (
        any(value is None for value in values)
        or any(not 0 <= value <= _MAX_COUNT for value in values[:3])  # type: ignore[operator]
        or not -(2**63) <= values[3] <= _MAX_COUNT  # type: ignore[operator]
    ):
        raise ValueError("invalid expected signature")
    return values[0], values[1], values[2], values[3]  # type: ignore[return-value]


def _validated_path(path: str | Path) -> Path:
    """Clean text path identity, as the mesh catalog requires.

    A hostile ``__fspath__`` must fail as invalid input rather than
    propagate, and control/format/surrogate characters would make the
    path unrenderable in the panel report that displays failures.
    """
    message = "path must be a non-empty string path"
    try:
        raw = os.fspath(path) if isinstance(path, (str, os.PathLike)) else None
    except Exception:  # noqa: BLE001 - a hostile __fspath__ is invalid input
        raise ValueError(message) from None
    if not isinstance(raw, str):
        raise ValueError(message)  # noqa: TRY004
    try:
        # Normalize to an exact str through the C encoder so a hostile
        # str subclass cannot override strip/encode/iteration below.
        text = str.encode(raw, "utf-8").decode("utf-8")
    except UnicodeEncodeError:
        raise ValueError(message) from None
    if not text.strip() or any(
        unicodedata.category(char) in {"Cc", "Cf", "Cs", "Zl", "Zp"} for char in text
    ):
        raise ValueError(message)
    return Path(text)


@dataclass(frozen=True)
class VolumeSkewnessReport:
    """Per-cell skewness, internal-face scores and cell adjacency."""

    cell_skewness: np.ndarray
    face_skewness: np.ndarray
    face_non_orthogonality_deg: np.ndarray
    cell_non_orthogonality_deg: np.ndarray
    cell_centres: np.ndarray
    cell_neighbours: tuple[tuple[int, ...], ...]
    worst_cell_ids: tuple[int, ...]
    bad_cell_ids: tuple[int, ...]
    threshold: float
    internal_face_count: int
    max_skewness: float
    p95_skewness: float


def analyze_volume_skewness(
    points: np.ndarray,
    face_vertices: np.ndarray,
    face_offsets: np.ndarray,
    owner: np.ndarray,
    neighbour: np.ndarray,
    cell_faces: np.ndarray,
    cell_offsets: np.ndarray,
    *,
    threshold: float = 0.5,
    max_cells: int = MAX_VOLUME_CELLS,
    max_faces: int = MAX_VOLUME_FACES,
    max_connectivity: int = MAX_VOLUME_CONNECTIVITY,
) -> VolumeSkewnessReport:
    """Compute a reproducible internal-face skewness indicator and adjacency."""
    threshold = _validated_threshold(threshold)
    max_cells = _validated_limit(max_cells, "max_cells", minimum=1)
    max_faces = _validated_limit(max_faces, "max_faces", minimum=1)
    max_connectivity = _validated_limit(max_connectivity, "max_connectivity", minimum=1)
    points_message = "points must be finite with shape (n_points, 3)"
    raw_points = _as_array(points, name="points", message=points_message)
    if (
        raw_points.ndim != 2
        or raw_points.shape[1] != 3
        or raw_points.dtype.kind not in "fiu"
    ):
        raise ValueError(points_message)
    # Chunked so the finiteness temporary stays bounded on large views.
    for start in range(0, raw_points.shape[0], _CHUNK):
        if not np.isfinite(raw_points[start : start + _CHUNK]).all():
            raise ValueError(points_message)
    if raw_points.dtype.kind == "f" and raw_points.dtype.itemsize > 8:
        # Wider floats (longdouble) are computed in float64 below: a
        # finite 1e4000 would overflow to inf and 1e-4000 would
        # silently collapse to zero instead of failing.
        for start in range(0, raw_points.shape[0], _CHUNK):
            chunk = raw_points[start : start + _CHUNK]
            with np.errstate(over="ignore", under="ignore"):
                converted = chunk.astype(np.float64)
            unrepresentable = (chunk != 0) & (
                (converted == 0) | ~np.isfinite(converted)
            )
            if np.any(unrepresentable):
                raise ValueError("points must be representable in float64")
    xyz = raw_points.astype(np.float64, copy=False)
    integer_arrays = {}
    for name, values in (
        ("face_vertices", face_vertices),
        ("face_offsets", face_offsets),
        ("owner", owner),
        ("neighbour", neighbour),
        ("cell_faces", cell_faces),
        ("cell_offsets", cell_offsets),
    ):
        message = f"{name} must be a one-dimensional integer array"
        array = _as_array(values, name=name, message=message)
        if array.ndim != 1 or array.dtype.kind not in "iu":
            raise ValueError(message)
        integer_arrays[name] = array
    fv = integer_arrays["face_vertices"]
    fo = integer_arrays["face_offsets"]
    own = integer_arrays["owner"]
    nei = integer_arrays["neighbour"]
    cf = integer_arrays["cell_faces"]
    co = integer_arrays["cell_offsets"]
    n_faces = int(own.size)
    n_cells = int(co.size - 1)
    if n_cells < 1 or n_cells > max_cells or n_faces > max_faces:
        raise ValueError("volume mesh exceeds configured entity limits")
    if fv.size + cf.size > max_connectivity:
        raise ValueError("volume connectivity exceeds configured entry limit")
    if fo.shape != (n_faces + 1,) or nei.shape != (n_faces,):
        raise ValueError("face arrays have inconsistent lengths")
    if co.shape != (n_cells + 1,) or int(fo[0]) != 0 or int(co[0]) != 0:
        raise ValueError("CSR offsets have invalid dimensions or origin")
    if (
        np.any(fo[1:] < fo[:-1])
        or int(fo[-1]) != fv.size
        or np.any(co[1:] < co[:-1])
        or int(co[-1]) != cf.size
    ):
        raise ValueError(
            "CSR offsets must be monotonic and terminate at connectivity size"
        )
    if np.any(np.diff(fo) < 3) or np.any(np.diff(co) < 4):
        raise ValueError("each face needs 3 vertices and each cell at least 4 faces")
    if fv.size and (int(fv.min()) < 0 or int(fv.max()) >= xyz.shape[0]):
        raise ValueError("face vertex index is out of range")
    if cf.size and (int(cf.min()) < 0 or int(cf.max()) >= n_faces):
        raise ValueError("cell face index is out of range")
    if np.any(own < 0) or np.any(own >= n_cells):
        raise ValueError("owner cell index is out of range")
    if nei.dtype.kind != "i":
        raise ValueError("neighbour indices must use a signed integer dtype")
    if np.any(nei < -1) or np.any(nei >= n_cells):
        raise ValueError("neighbour cell index is out of range")
    # Validate both directions of the cell-face incidence relation before
    # geometry is built; otherwise adjacency could silently be incomplete.
    expected_faces = [set() for _ in range(n_cells)]
    for face_id, (owner_id, neighbour_id) in enumerate(zip(own, nei, strict=True)):
        expected_faces[int(owner_id)].add(face_id)
        if int(neighbour_id) >= 0:
            expected_faces[int(neighbour_id)].add(face_id)
    for cell_id in range(n_cells):
        actual = cf[int(co[cell_id]) : int(co[cell_id + 1])]
        if len({int(value) for value in actual}) != actual.size:
            raise ValueError(f"cell {cell_id} contains duplicate face references")
        if {int(value) for value in actual} != expected_faces[cell_id]:
            raise ValueError(f"cell {cell_id} face list disagrees with owner/neighbour")
    internal = np.flatnonzero(nei >= 0)
    if np.any(own[internal] == nei[internal]):
        raise ValueError("internal face cannot have identical owner and neighbour")
    # Match CFDX GeometryCache: polygon face centres/areas first, then
    # area-weighted provisional cell centres, orient face area vectors from
    # owner to neighbour, and use the core mesh_quality.h skewness definition.
    # Skewness and non-orthogonality are dimensionless, so work in units of
    # a power of two near the largest coordinate magnitude: the rescaling is
    # exact and keeps centre arithmetic finite for very large or very small
    # (but finite) meshes.  Face areas are kept per face in units of that
    # face's own extent, with the remaining power of two carried separately,
    # so a face far smaller than the mesh extent neither overflows nor
    # underflows.  Only the reported cell centres are rescaled back.
    peak = float(np.max(np.abs(xyz))) if xyz.size else 0.0
    coordinate_exponent = frexp(peak)[1] if peak > 0.0 else 0
    if coordinate_exponent:
        xyz = np.ldexp(xyz, -coordinate_exponent)
    face_centres = np.empty((n_faces, 3), dtype=np.float64)
    # Area vector divided by the squared face extent; the true vector in
    # scaled coordinates is this times face_vector_factors, shifted by
    # face_area_exponents powers of two.
    face_area_vectors = np.empty((n_faces, 3), dtype=np.float64)
    face_areas = np.empty(n_faces, dtype=np.float64)
    face_area_mantissas = np.empty(n_faces, dtype=np.float64)
    face_area_exponents = np.empty(n_faces, dtype=np.int64)
    face_vector_factors = np.empty(n_faces, dtype=np.float64)
    for face_id in range(n_faces):
        polygon = xyz[fv[int(fo[face_id]) : int(fo[face_id + 1])]]
        centre = polygon.mean(axis=0)
        centred = polygon - centre
        extent = float(np.max(np.abs(centred)))
        if extent == 0.0:
            raise ValueError(f"face {face_id} is degenerate")
        unit = centred / extent
        area_vector = np.sum(np.cross(unit, np.roll(unit, -1, axis=0)), axis=0) * 0.5
        area = float(np.linalg.norm(area_vector))
        longest = float(
            np.max(np.linalg.norm(np.roll(unit, -1, axis=0) - unit, axis=1))
        )
        if not np.isfinite(area) or area <= 64.0 * np.finfo(float).eps * longest**2:
            raise ValueError(f"face {face_id} is degenerate")
        mantissa, exponent = frexp(extent)
        face_centres[face_id] = centre
        face_area_vectors[face_id] = area_vector
        face_areas[face_id] = area
        face_area_mantissas[face_id] = area * mantissa * mantissa
        face_area_exponents[face_id] = 2 * exponent
        face_vector_factors[face_id] = mantissa * mantissa

    cell_centres = np.empty((n_cells, 3), dtype=np.float64)
    for cell_id in range(n_cells):
        face_ids = cf[int(co[cell_id]) : int(co[cell_id + 1])]
        exponents = face_area_exponents[face_ids]
        weights = np.ldexp(
            face_area_mantissas[face_ids], exponents - int(np.max(exponents))
        )
        total_area = float(weights.sum())
        if not np.isfinite(total_area) or total_area <= 0.0:
            raise ValueError(f"cell {cell_id} has invalid total face area")
        cell_centres[cell_id] = np.average(
            face_centres[face_ids], axis=0, weights=weights
        )

    # Resolve the same canonical owner-oriented face vectors as
    # GeometryCache before checking cell closure/volume or internal metrics.
    oriented_face_vectors = face_area_vectors.copy()
    for face_id in range(n_faces):
        owner_id, neighbour_id = int(own[face_id]), int(nei[face_id])
        direction = (
            cell_centres[neighbour_id] - cell_centres[owner_id]
            if neighbour_id >= 0
            else face_centres[face_id] - cell_centres[owner_id]
        )
        if float(oriented_face_vectors[face_id] @ direction) < 0.0:
            oriented_face_vectors[face_id] *= -1.0

    # GeometryCache rejects zero-volume polyhedra. Apply the same geometric
    # sanity gate here so a flat/degenerate cell cannot receive a plausible
    # skewness score merely because its individual faces have nonzero area.
    for cell_id in range(n_cells):
        face_ids = cf[int(co[cell_id]) : int(co[cell_id + 1])]
        # Align each face term on the largest power of two before summing,
        # and judge the result against the summed term magnitudes so the
        # zero-volume gate is relative to the cell's own size.
        terms = []
        for face_id_value in face_ids:
            face_id = int(face_id_value)
            sign = 1.0 if int(own[face_id]) == cell_id else -1.0
            term = (
                float(
                    (face_centres[face_id] - cell_centres[cell_id])
                    @ (sign * oriented_face_vectors[face_id])
                )
                * float(face_vector_factors[face_id])
                / 3.0
            )
            terms.append((term, int(face_area_exponents[face_id])))
        peak_exponent = max(exponent for _, exponent in terms)
        signed_volume = sum(
            float(np.ldexp(term, exponent - peak_exponent)) for term, exponent in terms
        )
        term_scale = sum(
            abs(float(np.ldexp(term, exponent - peak_exponent)))
            for term, exponent in terms
        )
        if (
            not np.isfinite(signed_volume)
            or term_scale == 0.0
            or abs(signed_volume) <= 16.0 * np.finfo(float).eps * term_scale
        ):
            raise ValueError(f"cell {cell_id} has zero or non-finite volume")

    face_scores = np.full(n_faces, np.nan, dtype=np.float64)
    face_non_orthogonality = np.full(n_faces, np.nan, dtype=np.float64)
    # NaN means the cell has no internal face and therefore no value for
    # this internal-face-only diagnostic; do not silently report it as zero.
    cell_scores = np.full(n_cells, np.nan, dtype=np.float64)
    cell_non_orthogonality = np.full(n_cells, np.nan, dtype=np.float64)
    adjacency = [set() for _ in range(n_cells)]
    for face_id in internal:
        owner_id, neighbour_id = int(own[face_id]), int(nei[face_id])
        adjacency[owner_id].add(neighbour_id)
        adjacency[neighbour_id].add(owner_id)
        line = cell_centres[neighbour_id] - cell_centres[owner_id]
        line_scale = float(np.max(np.abs(line)))
        if line_scale == 0.0:
            raise ValueError(
                f"cells adjacent to face {face_id} have coincident centroids"
            )
        scaled_line = line / line_scale
        line_norm = float(np.linalg.norm(scaled_line))
        unit_line = scaled_line / line_norm
        unit_normal = oriented_face_vectors[face_id] / face_areas[face_id]
        cosine = float(np.clip(unit_line @ unit_normal, -1.0, 1.0))
        non_orthogonality = float(np.degrees(np.arccos(cosine)))
        face_non_orthogonality[face_id] = non_orthogonality
        for cell_id in (owner_id, neighbour_id):
            previous = cell_non_orthogonality[cell_id]
            cell_non_orthogonality[cell_id] = (
                non_orthogonality
                if not np.isfinite(previous)
                else max(previous, non_orthogonality)
            )
        owner_to_face = face_centres[face_id] - cell_centres[owner_id]
        projected = cell_centres[owner_id] + unit_line * float(
            owner_to_face @ unit_line
        )
        # Same convention as CFDX core/geometry/mesh_quality.h: distance
        # from the face centre to the centre line, over the centre
        # distance.  Divide by the line scale first so a very short centre
        # line cannot underflow the squared norm.
        with np.errstate(over="ignore", invalid="ignore"):
            score = float(
                np.linalg.norm((face_centres[face_id] - projected) / line_scale)
                / line_norm
            )
        face_scores[face_id] = score
        for cell_id in (owner_id, neighbour_id):
            previous = cell_scores[cell_id]
            cell_scores[cell_id] = (
                score if not np.isfinite(previous) else max(previous, score)
            )
    if internal.size == 0:
        raise ValueError("mesh has no internal faces; skewness cannot be assessed")
    bad = np.flatnonzero(cell_scores > threshold)
    assessed_cells = np.flatnonzero(np.isfinite(cell_scores))
    # Stable descending order: ties keep ascending cell ids, like
    # bad_cell_ids and mesh_health worst cells.
    ranked = assessed_cells[np.argsort(-cell_scores[assessed_cells], kind="stable")]
    problem_order = [int(i) for i in ranked if cell_scores[i] > threshold]
    if not problem_order:
        problem_order = [int(i) for i in ranked[:20]]
    return VolumeSkewnessReport(
        cell_skewness=cell_scores,
        face_skewness=face_scores,
        face_non_orthogonality_deg=face_non_orthogonality,
        cell_non_orthogonality_deg=cell_non_orthogonality,
        cell_centres=np.ldexp(cell_centres, coordinate_exponent),
        cell_neighbours=tuple(tuple(sorted(values)) for values in adjacency),
        worst_cell_ids=tuple(problem_order[:20]),
        bad_cell_ids=tuple(int(i) for i in bad),
        threshold=float(threshold),
        internal_face_count=int(internal.size),
        max_skewness=float(np.max(face_scores[internal])),
        p95_skewness=float(np.percentile(face_scores[internal], 95)),
    )


def analyze_cfdx_volume_skewness(
    path: str | Path,
    *,
    expected_signature: tuple[int, int, int, int] | None = None,
    threshold: float = 0.5,
) -> VolumeSkewnessReport:
    """Load and analyze root CFDX volume topology under strict HDF5 budgets."""
    import h5py

    threshold = _validated_threshold(threshold)
    source = _validated_path(path)
    expected = (
        _validated_signature(expected_signature)
        if expected_signature is not None
        else None
    )
    stat = source.stat()
    signature = (
        int(stat.st_dev),
        int(stat.st_ino),
        int(stat.st_size),
        int(stat.st_mtime_ns),
    )
    if expected is not None and signature != expected:
        raise RuntimeError("mesh file changed since metadata inspection")
    names = (
        "points",
        "face_vertices",
        "face_offsets",
        "owner",
        "neighbour",
        "cell_faces",
        "cell_offsets",
    )
    with h5py.File(source, "r") as h5:
        arrays = {}
        total_bytes = 0
        for name in names:
            link = h5.get(name, getlink=True)
            dataset = h5.get(name)
            if not isinstance(link, h5py.HardLink) or not isinstance(
                dataset, h5py.Dataset
            ):
                raise TypeError(f"volume quality requires internal hard-linked {name}")
            if dataset.is_virtual or dataset.external:
                raise ValueError(f"volume quality refuses external dataset {name}")
            if dataset.dtype.kind not in "fiu" or dataset.dtype.kind == "O":
                raise ValueError(f"volume quality requires numeric dataset {name}")
            if (
                dataset.chunks is not None
                and prod(dataset.chunks) * dataset.dtype.itemsize > 1024 * 1024
            ):
                raise ValueError(f"{name} chunk exceeds the 1 MiB read budget")
            total_bytes += int(dataset.size * dataset.dtype.itemsize)
            arrays[name] = dataset
        if total_bytes > MAX_VOLUME_SOURCE_BYTES:
            raise ValueError("volume topology exceeds the 64 MiB eager-read budget")
        if arrays["points"].ndim != 2 or arrays["points"].shape[1] != 3:
            raise ValueError("points must have shape (n_points, 3)")
        if arrays["points"].dtype.kind != "f":
            raise ValueError("points must use a floating-point dtype")
        integer_names = names[1:]
        for name in integer_names:
            if arrays[name].ndim != 1 or arrays[name].dtype.kind not in "iu":
                raise ValueError(f"{name} must be a one-dimensional integer dataset")
        if arrays["neighbour"].dtype.kind != "i":
            raise ValueError("neighbour indices must use a signed integer dtype")
        n_cells = int(arrays["cell_offsets"].size - 1)
        n_faces = int(arrays["owner"].size)
        if n_cells < 1 or n_cells > MAX_VOLUME_CELLS:
            raise ValueError("volume mesh exceeds the 100,000-cell eager-load limit")
        if n_faces > MAX_VOLUME_FACES:
            raise ValueError("volume mesh exceeds the 500,000-face eager-load limit")
        connectivity_entries = int(
            arrays["face_vertices"].size + arrays["cell_faces"].size
        )
        if connectivity_entries > MAX_VOLUME_CONNECTIVITY:
            raise ValueError(
                "volume mesh exceeds the 2,000,000-entry connectivity limit"
            )
        data = {name: dataset[...] for name, dataset in arrays.items()}
    stat_after = source.stat()
    after = (
        int(stat_after.st_dev),
        int(stat_after.st_ino),
        int(stat_after.st_size),
        int(stat_after.st_mtime_ns),
    )
    if after != signature:
        raise RuntimeError("mesh file changed during volume quality analysis")
    return analyze_volume_skewness(
        data["points"],
        data["face_vertices"],
        data["face_offsets"],
        data["owner"],
        data["neighbour"],
        data["cell_faces"],
        data["cell_offsets"],
        threshold=threshold,
    )
