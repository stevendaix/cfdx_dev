"""Validation helpers for bounded in-memory mesh preview topology."""

from __future__ import annotations

import itertools
import operator
from typing import Any

import numpy as np


def _validated_count(value: Any, *, name: str) -> int:
    if isinstance(value, (bool, np.bool_)):
        raise ValueError(f"{name} must be a non-negative integer")  # noqa: TRY004
    try:
        count = operator.index(value)
    except TypeError:
        raise ValueError(f"{name} must be a non-negative integer") from None
    if count < 0:
        raise ValueError(f"{name} must be a non-negative integer")
    return count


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


def _validated_index_array(values: Any, *, name: str) -> np.ndarray:
    _reject_coerced_values(values, message=f"{name} must contain integer indices")
    array = np.asarray(values)
    if array.ndim != 1:
        raise ValueError(f"{name} must be one-dimensional")
    if array.dtype.kind not in "iu":
        raise ValueError(f"{name} must contain integer indices")
    return array


def _validated_offsets(
    offsets: Any, *, name: str, expected_count: int, terminal: int
) -> np.ndarray:
    values = _validated_index_array(offsets, name=name)
    if values.size != expected_count + 1:
        raise ValueError(f"{name} must contain {expected_count + 1} offsets")
    if int(values[0]) != 0:
        raise ValueError(f"{name} must start at zero")
    if np.any(values[1:] < values[:-1]):
        raise ValueError(f"{name} must be monotonically non-decreasing")
    if int(values[-1]) != terminal:
        raise ValueError(f"{name} terminal offset must equal {terminal}")
    # Monotonic from zero to a terminal bounded by an in-memory array size,
    # so every offset fits in int64.
    return values.astype(np.int64, copy=False)


def _validated_face_offsets(face_offsets: Any, *, n_faces: int) -> list[int]:
    """Return exact Python-int face sizes for the cell budget check.

    Unlike the CSR offsets above, the terminal face offset is not bounded
    by an array validated here, so sizes are kept as Python ints: a huge
    or decreasing offset must not wrap or cancel out in the expanded-entry
    sum and bypass the safety budget.
    """
    values = _validated_index_array(face_offsets, name="face_offsets")
    if values.size != n_faces + 1:
        raise ValueError(f"face_offsets must contain {n_faces + 1} offsets")
    offsets = [int(value) for value in values]
    if offsets[0] != 0:
        raise ValueError("face_offsets must start at zero")
    sizes = []
    for start, stop in itertools.pairwise(offsets):
        if stop < start:
            raise ValueError("face_offsets must be monotonically non-decreasing")
        sizes.append(stop - start)
    return sizes


def validate_surface_topology(
    points: Any,
    face_vertices: Any,
    face_offsets: Any,
    patch_face_ids: Any,
    patch_offsets: Any,
    *,
    n_faces: int,
    n_patches: int,
) -> None:
    """Validate all CSR ranges before passing arrays to VTK/PyVista."""
    face_count = _validated_count(n_faces, name="n_faces")
    patch_count = _validated_count(n_patches, name="n_patches")
    _reject_coerced_values(points, message="point coordinates must be real numbers")
    coordinates = np.asarray(points)
    if coordinates.ndim != 2 or coordinates.shape[1] != 3:
        raise ValueError("points must have shape (n_points, 3)")
    if coordinates.dtype.kind not in "fiu":
        raise ValueError("point coordinates must be real numbers")
    if not np.isfinite(coordinates).all():
        raise ValueError("point coordinates must all be finite")
    if coordinates.dtype.kind == "f" and coordinates.dtype.itemsize > 8:
        # Wider floats (longdouble) reach VTK as float64: a finite
        # 1e4000 would overflow to inf and 1e-4000 collapse to zero.
        with np.errstate(over="ignore", under="ignore"):
            converted = coordinates.astype(np.float64)
        unrepresentable = (coordinates != 0) & (
            (converted == 0) | ~np.isfinite(converted)
        )
        if np.any(unrepresentable):
            raise ValueError("point coordinates must be representable in float64")
    vertices = _validated_index_array(face_vertices, name="face connectivity")
    if vertices.size and (
        int(vertices.min()) < 0 or int(vertices.max()) >= coordinates.shape[0]
    ):
        raise ValueError("face connectivity contains an out-of-range point index")

    offsets = _validated_offsets(
        face_offsets,
        name="face_offsets",
        expected_count=face_count,
        terminal=int(vertices.size),
    )
    if np.any(np.diff(offsets) < 3):
        raise ValueError("every surface face must contain at least three vertices")

    patch_ids = _validated_index_array(patch_face_ids, name="patch_face_ids")
    if patch_ids.size and (
        int(patch_ids.min()) < 0 or int(patch_ids.max()) >= face_count
    ):
        raise ValueError("patch_face_ids contains an out-of-range face index")
    _validated_offsets(
        patch_offsets,
        name="patch_face_offsets",
        expected_count=patch_count,
        terminal=int(patch_ids.size),
    )


def validate_cell_topology(
    cell_faces: Any,
    cell_offsets: Any,
    face_offsets: Any,
    *,
    n_cells: int,
    n_faces: int,
    max_vtk_entries: int = 2_000_000,
) -> None:
    """Validate cell-to-face CSR and bound the expanded VTK cell array."""
    cell_count = _validated_count(n_cells, name="n_cells")
    face_count = _validated_count(n_faces, name="n_faces")
    entry_budget = _validated_count(max_vtk_entries, name="max_vtk_entries")
    face_ids = _validated_index_array(cell_faces, name="cell_faces")
    if face_ids.size and (int(face_ids.min()) < 0 or int(face_ids.max()) >= face_count):
        raise ValueError("cell_faces contains an out-of-range face index")
    offsets = _validated_offsets(
        cell_offsets,
        name="cell_offsets",
        expected_count=cell_count,
        terminal=int(face_ids.size),
    )
    if np.any(np.diff(offsets) < 1):
        raise ValueError("every cell must reference at least one face")

    face_sizes = _validated_face_offsets(face_offsets, n_faces=face_count)
    expanded_entries = cell_count
    for start in range(0, face_ids.size, 65_536):
        referenced = face_ids[start : start + 65_536]
        expanded_entries += int(referenced.size) + sum(
            face_sizes[face_id] for face_id in referenced.tolist()
        )
        if expanded_entries > entry_budget:
            raise ValueError(
                "expanded VTK cell connectivity exceeds the "
                f"{entry_budget}-entry safety budget"
            )
