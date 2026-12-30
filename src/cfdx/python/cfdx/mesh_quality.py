"""Bounded geometric quality diagnostics for explicitly selected mesh surfaces.

These diagnostics describe polygon geometry only. They are not substitutes for
volume-cell quality metrics such as non-orthogonality, skewness, Jacobian or
cell aspect ratio, which require complete cell geometry and adjacency.
"""

from __future__ import annotations

import operator
import os
from dataclasses import dataclass
from math import frexp, ldexp, prod
from pathlib import Path
from typing import Any

import numpy as np

SURFACE_QUALITY_MAX_FACES = 20_000
SURFACE_QUALITY_MAX_CONNECTIVITY = 2_000_000


def _validated_limit(value: Any, label: str, *, minimum: int) -> int:
    if isinstance(value, (bool, np.bool_)):
        raise ValueError(f"{label} must be an integer")  # noqa: TRY004
    try:
        limit = operator.index(value)
    except TypeError:
        raise ValueError(f"{label} must be an integer") from None
    if limit < minimum:
        raise ValueError(f"{label} must be at least {minimum}")
    return int(limit)


def _reject_coerced_values(values: Any, *, message: str, depth: int = 0) -> None:
    """Reject inputs NumPy would silently read as plausible numbers.

    A bool mixed into a list of numbers is coerced to 1/0 before any
    dtype exists, and bytearray/bytes-like memoryviews (including as
    point rows) are read as their octet values.
    """
    if isinstance(values, (bool, np.bool_, bytes, bytearray)) or (
        isinstance(values, memoryview) and values.format in (None, "B", "b", "c")
    ):
        raise ValueError(message)
    if depth > 8:
        raise ValueError(message)
    if isinstance(values, (list, tuple)):
        for item in values:
            _reject_coerced_values(item, message=message, depth=depth + 1)
    elif isinstance(values, np.ndarray) and values.dtype.kind in "bO":
        for item in values.flat:
            _reject_coerced_values(item, message=message, depth=depth + 1)


def _validated_points(values: Any) -> np.ndarray:
    _reject_coerced_values(
        values, message="point coordinates must be real numeric values"
    )
    coordinates = np.asarray(values)
    if coordinates.ndim != 2 or coordinates.shape[1] != 3:
        raise ValueError("points must have shape (n_points, 3)")
    if coordinates.dtype.kind not in "fiu":
        raise ValueError("point coordinates must be real numeric values")
    if not np.isfinite(coordinates).all():
        raise ValueError("point coordinates must all be finite")
    if coordinates.dtype.kind == "f" and coordinates.dtype.itemsize > 8:
        # Wider floats (longdouble) are computed in float64 below: a
        # finite 1e4000 would overflow to inf/NaN metrics and 1e-4000
        # would silently collapse the mesh to the origin.
        with np.errstate(over="ignore", under="ignore"):
            converted = coordinates.astype(np.float64)
        unrepresentable = (coordinates != 0) & (
            (converted == 0) | ~np.isfinite(converted)
        )
        if np.any(unrepresentable):
            raise ValueError("point coordinates must be representable in float64")
    return coordinates


def _validated_signature(
    expected_signature: tuple[int, int, int, int],
) -> tuple[int, int, int, int]:
    if (
        not isinstance(expected_signature, (tuple, list))
        or len(expected_signature) != 4
    ):
        raise ValueError("invalid expected signature")
    values: list[int] = []
    for value in expected_signature:
        if isinstance(value, bool):
            raise ValueError("invalid expected signature")  # noqa: TRY004
        try:
            values.append(operator.index(value))
        except TypeError:
            raise ValueError("invalid expected signature") from None
    # st_mtime_ns (last component) is negative before the epoch.
    if any(value < 0 for value in values[:3]):
        raise ValueError("invalid expected signature")
    return values[0], values[1], values[2], values[3]


def _file_signature(path: Path) -> tuple[int, int, int, int]:
    stat = path.stat()
    return (
        int(stat.st_dev),
        int(stat.st_ino),
        int(stat.st_size),
        int(stat.st_mtime_ns),
    )


def analyze_cfdx_surface_file(
    path: str | Path,
    *,
    expected_signature: tuple[int, int, int, int] | None = None,
    max_source_bytes: int = 32 * 1024 * 1024,
    max_block_bytes: int = 1024 * 1024,
) -> SurfaceQualityReport:
    """Read and analyze the supported root surface topology under strict budgets."""
    import h5py

    max_source_bytes = _validated_limit(max_source_bytes, "max_source_bytes", minimum=1)
    max_block_bytes = _validated_limit(max_block_bytes, "max_block_bytes", minimum=1)
    text = os.fspath(path) if isinstance(path, (str, os.PathLike)) else None
    if not isinstance(text, str) or not text:
        raise ValueError("path must be a non-empty string path")
    source = Path(text)
    expected = (
        _validated_signature(expected_signature)
        if expected_signature is not None
        else None
    )
    signature_before = _file_signature(source)
    if expected is not None and signature_before != expected:
        raise RuntimeError("mesh file changed since metadata inspection")
    with h5py.File(source, "r") as h5:
        datasets = {}
        for name in ("points", "face_vertices", "face_offsets"):
            link = h5.get(name, getlink=True)
            dataset = h5.get(name)
            if not isinstance(link, h5py.HardLink) or not isinstance(
                dataset, h5py.Dataset
            ):
                raise TypeError(
                    f"surface quality requires an internal hard-linked {name} dataset"
                )
            if dataset.is_virtual or dataset.external:
                raise ValueError(f"surface quality does not read external {name}")
            if dataset.chunks is not None:
                chunk_bytes = prod(dataset.chunks) * dataset.dtype.itemsize
                if chunk_bytes > max_block_bytes:
                    raise ValueError(
                        f"{name} chunk exceeds the {max_block_bytes:,}-byte block budget"
                    )
            datasets[name] = dataset

        points, vertices, offsets = (
            datasets["points"],
            datasets["face_vertices"],
            datasets["face_offsets"],
        )
        if points.ndim != 2 or points.shape[1] != 3 or points.dtype.kind != "f":
            raise ValueError("points must be a floating-point (n_points, 3) array")
        if vertices.ndim != 1 or vertices.dtype.kind not in "iu":
            raise ValueError("face_vertices must be a one-dimensional integer array")
        if offsets.ndim != 1 or offsets.dtype.kind not in "iu":
            raise ValueError("face_offsets must be a one-dimensional integer array")
        face_count = int(offsets.shape[0] - 1)
        if face_count < 0 or face_count > SURFACE_QUALITY_MAX_FACES:
            raise ValueError(
                f"surface face count exceeds the {SURFACE_QUALITY_MAX_FACES:,} quality limit"
            )
        if vertices.shape[0] > SURFACE_QUALITY_MAX_CONNECTIVITY:
            raise ValueError("surface connectivity exceeds the 2M-entry quality limit")
        source_bytes = sum(
            prod(dataset.shape) * dataset.dtype.itemsize
            for dataset in datasets.values()
        )
        if source_bytes > max_source_bytes:
            raise ValueError(
                f"surface topology requires {source_bytes:,} bytes; "
                f"budget is {max_source_bytes:,}"
            )
        point_values = points[...]
        face_values = vertices[...]
        face_offsets = offsets[...]
    if _file_signature(source) != signature_before:
        raise RuntimeError("mesh file changed during surface quality analysis")
    return analyze_surface_quality(
        point_values,
        face_values,
        face_offsets,
        max_faces=SURFACE_QUALITY_MAX_FACES,
        max_connectivity_entries=SURFACE_QUALITY_MAX_CONNECTIVITY,
    )


@dataclass(frozen=True)
class SurfaceQualityReport:
    """Summary of geometric quality indicators for polygonal surface faces."""

    face_count: int
    valid_face_count: int
    degenerate_face_ids: tuple[int, ...]
    zero_length_edge_face_ids: tuple[int, ...]
    face_area_min: float | None
    face_area_max: float | None
    edge_length_ratio_min: float | None
    edge_length_ratio_max: float | None
    edge_length_ratio_p95: float | None
    warpage_ratio_max: float | None
    warpage_ratio_p95: float | None
    worst_warpage_face_ids: tuple[int, ...]


def analyze_surface_quality(
    points: Any,
    face_vertices: Any,
    face_offsets: Any,
    *,
    max_faces: int = SURFACE_QUALITY_MAX_FACES,
    max_connectivity_entries: int = SURFACE_QUALITY_MAX_CONNECTIVITY,
    max_reported_faces: int = 20,
) -> SurfaceQualityReport:
    """Compute bounded face area, edge-ratio and plane-warpage diagnostics.

    The edge-length ratio is max(edge length) / min(edge length), and is
    intentionally not called a cell aspect ratio. Warpage is the maximum
    absolute distance from face vertices to the centroid plane normal to the
    polygon area vector,
    divided by the face's longest edge. Degeneracy uses a scale-relative
    floating-point threshold rather than a mesh-unit-specific tolerance.

    Arrays must already be in memory; callers own file-I/O byte budgets.
    """
    max_faces = _validated_limit(max_faces, "max_faces", minimum=1)
    max_connectivity_entries = _validated_limit(
        max_connectivity_entries, "max_connectivity_entries", minimum=1
    )
    max_reported_faces = _validated_limit(
        max_reported_faces, "max_reported_faces", minimum=0
    )
    coordinates = _validated_points(points)
    _reject_coerced_values(
        face_vertices,
        message="face_vertices must be a one-dimensional integer array",
    )
    _reject_coerced_values(
        face_offsets,
        message="face_offsets must be a one-dimensional integer array",
    )
    vertices = np.asarray(face_vertices)
    offsets = np.asarray(face_offsets)
    if vertices.ndim != 1 or vertices.dtype.kind not in "iu":
        raise ValueError("face_vertices must be a one-dimensional integer array")
    if offsets.ndim != 1 or offsets.dtype.kind not in "iu":
        raise ValueError("face_offsets must be a one-dimensional integer array")
    face_count = int(offsets.size - 1)
    if face_count < 0 or face_count > max_faces:
        raise ValueError("surface face count exceeds the configured quality limit")
    if vertices.size > max_connectivity_entries:
        raise ValueError("surface connectivity exceeds the configured quality limit")
    if offsets.size == 0 or int(offsets[0]) != 0:
        raise ValueError("face_offsets must start at zero")
    if np.any(offsets[1:] < offsets[:-1]) or int(offsets[-1]) != vertices.size:
        raise ValueError(
            "face_offsets must be monotonic and terminate at connectivity size"
        )
    if vertices.size and (
        int(vertices.min()) < 0 or int(vertices.max()) >= coordinates.shape[0]
    ):
        raise ValueError("face_vertices contains an out-of-range point index")
    if np.any(np.diff(offsets) < 3):
        raise ValueError("every surface face must contain at least three vertices")

    areas: list[float] = []
    edge_ratios: list[float] = []
    warpages: list[float] = []
    worst_ids: list[tuple[float, int]] = []
    degenerate: list[int] = []
    zero_edges: list[int] = []

    for face_id in range(face_count):
        start, end = int(offsets[face_id]), int(offsets[face_id + 1])
        polygon = coordinates[vertices[start:end]].astype(np.float64, copy=False)
        # Work in units of the largest coordinate magnitude so that edge,
        # area-vector and warpage arithmetic cannot overflow or underflow
        # for very large or very small (but finite) meshes.  Only the
        # reported area is rescaled, via frexp/ldexp to keep subnormal
        # areas as accurate as the format allows.
        scale = float(np.max(np.abs(polygon)))
        if scale == 0.0:
            zero_edges.append(face_id)
            degenerate.append(face_id)
            continue
        scaled = polygon / scale
        edges = np.roll(scaled, -1, axis=0) - scaled
        edge_lengths = np.linalg.norm(edges, axis=1)
        longest = float(np.max(edge_lengths))
        shortest = float(np.min(edge_lengths))
        has_zero_length_edge = (
            longest == 0.0 or shortest <= np.finfo(np.float64).eps * longest
        )
        if has_zero_length_edge:
            zero_edges.append(face_id)

        centered = scaled - np.mean(scaled, axis=0)
        area_vector = np.sum(np.cross(centered, np.roll(centered, -1, axis=0)), axis=0)
        scaled_area = 0.5 * float(np.linalg.norm(area_vector))
        area_tolerance = 64.0 * np.finfo(np.float64).eps * longest * longest
        if has_zero_length_edge or scaled_area <= area_tolerance:
            degenerate.append(face_id)
            continue

        mantissa, exponent = frexp(scale)
        try:
            area = ldexp(scaled_area * mantissa * mantissa, 2 * exponent)
        except OverflowError:
            area = float("inf")  # true area exceeds the float64 range
        areas.append(area)
        edge_ratios.append(longest / shortest)
        normal = area_vector / (2.0 * scaled_area)
        warpage = float(np.max(np.abs(centered @ normal)) / longest)
        warpages.append(warpage)
        worst_ids.append((warpage, face_id))

    if not areas:
        return SurfaceQualityReport(
            face_count=face_count,
            valid_face_count=0,
            degenerate_face_ids=tuple(degenerate),
            zero_length_edge_face_ids=tuple(zero_edges),
            face_area_min=None,
            face_area_max=None,
            edge_length_ratio_min=None,
            edge_length_ratio_max=None,
            edge_length_ratio_p95=None,
            warpage_ratio_max=None,
            warpage_ratio_p95=None,
            worst_warpage_face_ids=(),
        )

    # Stable descending order: equal warpages keep ascending face ids,
    # as in mesh_health's worst cells.
    worst_ids.sort(key=lambda item: (-item[0], item[1]))
    return SurfaceQualityReport(
        face_count=face_count,
        valid_face_count=len(areas),
        degenerate_face_ids=tuple(degenerate),
        zero_length_edge_face_ids=tuple(zero_edges),
        face_area_min=float(np.min(areas)),
        face_area_max=float(np.max(areas)),
        edge_length_ratio_min=float(np.min(edge_ratios)),
        edge_length_ratio_max=float(np.max(edge_ratios)),
        edge_length_ratio_p95=float(np.percentile(edge_ratios, 95)),
        warpage_ratio_max=float(np.max(warpages)),
        warpage_ratio_p95=float(np.percentile(warpages, 95)),
        worst_warpage_face_ids=tuple(
            face_id for _, face_id in worst_ids[:max_reported_faces]
        ),
    )
