"""Validation helpers for bounded in-memory mesh preview topology."""

from __future__ import annotations

import itertools
from math import prod
from typing import Any

import numpy as np

_MAX_COUNT = 2**63 - 1
# Logical element cap per input array, checked before any scan or
# conversion allocates in proportion to the size: a broadcast view is a
# tiny object whose logical size would otherwise drive the allocation.
# The preview caller already bounds its eager load far below this.
_MAX_ELEMENTS = 100_000_000
_CHUNK = 65_536


def _validated_count(value: Any, *, name: str) -> int:
    if isinstance(value, (bool, np.bool_)):
        raise ValueError(f"{name} must be a non-negative integer")  # noqa: TRY004
    try:
        # Direct call: operator.index would launder a bool result to 1.
        count = value.__index__()
    except Exception:  # noqa: BLE001 - a hostile __index__ is invalid input
        raise ValueError(f"{name} must be a non-negative integer") from None
    # A custom __index__ can return a bool or an int so large that
    # formatting it in a later message fails outright; counts must match
    # in-memory array sizes, so int64 is a generous bound.
    if type(count) is not int or count < 0 or count > _MAX_COUNT:
        raise ValueError(f"{name} must be a non-negative integer")
    return int(count)


def _snapshot_sequence(
    values: list | tuple, *, message: str, name: str, depth: int, budget: list[int]
) -> list:
    """Copy a plain list/tuple once, rejecting coerced or hostile leaves.

    Traversing the input a second time (once to reject bools, once in
    ``np.asarray``) let a list subclass present clean values first and
    bools second. Only exact sequences of exact scalars are copied, so
    no user code runs during the later NumPy conversion either.
    """
    if depth > 8:
        raise ValueError(message)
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
        except Exception:  # noqa: BLE001 - malformed buffer/sequence
            raise ValueError(message) from None
    if type(values) in (list, tuple):
        snapshot = _snapshot_sequence(
            values, message=message, name=name, depth=0, budget=[0]
        )
        try:
            return np.asarray(snapshot)
        except Exception:  # noqa: BLE001 - malformed buffer/sequence
            raise ValueError(message) from None
    raise ValueError(message)


def _validated_index_array(values: Any, *, name: str) -> np.ndarray:
    message = f"{name} must contain integer indices"
    array = _as_array(values, name=name, message=message)
    if array.ndim != 1:
        raise ValueError(f"{name} must be one-dimensional")
    if array.dtype.kind not in "iu":
        raise ValueError(message)
    return array


def _is_monotonic(values: np.ndarray) -> bool:
    """Chunked monotonicity check, without a full-size bool temporary."""
    for start in range(1, values.size, _CHUNK):
        chunk = values[start - 1 : start + _CHUNK]
        if np.any(chunk[1:] < chunk[:-1]):
            return False
    return True


def _has_segment_below(values: np.ndarray, minimum: int) -> bool:
    """Whether any consecutive difference is below ``minimum`` (chunked).

    Callers validate monotonicity first, with offsets bounded by an
    in-memory terminal, so differences cannot overflow.
    """
    for start in range(1, values.size, _CHUNK):
        chunk = values[start - 1 : start + _CHUNK]
        differences = chunk[1:].astype(np.int64) - chunk[:-1].astype(np.int64)
        if np.any(differences < minimum):
            return True
    return False


def _validated_offsets(
    offsets: Any, *, name: str, expected_count: int, terminal: int
) -> np.ndarray:
    values = _validated_index_array(offsets, name=name)
    if values.size != expected_count + 1:
        raise ValueError(f"{name} must contain {expected_count + 1} offsets")
    if int(values[0]) != 0:
        raise ValueError(f"{name} must start at zero")
    if not _is_monotonic(values):
        raise ValueError(f"{name} must be monotonically non-decreasing")
    if int(values[-1]) != terminal:
        raise ValueError(f"{name} terminal offset must equal {terminal}")
    return values


def _validated_face_offsets(face_offsets: Any, *, n_faces: int) -> np.ndarray:
    """Validate face offsets whose terminal is not bounded here.

    Unlike the CSR offsets above, the terminal face offset is not bounded
    by an array validated here, so sizes are read back as Python ints by
    the caller: a huge or decreasing offset must not wrap or cancel out
    in the expanded-entry sum and bypass the safety budget. Every face
    must also hold at least three vertices, as the surface validator
    requires for the same offsets.
    """
    values = _validated_index_array(face_offsets, name="face_offsets")
    if values.size != n_faces + 1:
        raise ValueError(f"face_offsets must contain {n_faces + 1} offsets")
    if int(values[0]) != 0:
        raise ValueError("face_offsets must start at zero")
    if not _is_monotonic(values):
        raise ValueError("face_offsets must be monotonically non-decreasing")
    if int(values[-1]) <= _MAX_COUNT:
        if _has_segment_below(values, 3):
            raise ValueError("every surface face must contain at least three vertices")
    else:
        # Terminal beyond int64: compare as Python ints so segment sizes
        # cannot wrap. Such offsets only arise from malformed input, and
        # the first undersized segment rejects it.
        for start in range(1, values.size, _CHUNK):
            chunk = values[start - 1 : start + _CHUNK]
            for first, second in itertools.pairwise(chunk):
                if int(second) - int(first) < 3:
                    raise ValueError(
                        "every surface face must contain at least three vertices"
                    )
    return values


def _validated_points(points: Any) -> np.ndarray:
    message = "point coordinates must be real numbers"
    coordinates = _as_array(points, name="points", message=message)
    if coordinates.ndim != 2 or coordinates.shape[1] != 3:
        raise ValueError("points must have shape (n_points, 3)")
    if coordinates.dtype.kind not in "fiu":
        raise ValueError(message)
    # Chunked so the finiteness temporary stays bounded on large views.
    for start in range(0, coordinates.shape[0], _CHUNK):
        if not np.isfinite(coordinates[start : start + _CHUNK]).all():
            raise ValueError("point coordinates must all be finite")
    if coordinates.dtype.kind == "f" and coordinates.dtype.itemsize > 8:
        # Wider floats (longdouble) reach VTK as float64: a finite
        # 1e4000 would overflow to inf and 1e-4000 collapse to zero.
        for start in range(0, coordinates.shape[0], _CHUNK):
            chunk = coordinates[start : start + _CHUNK]
            with np.errstate(over="ignore", under="ignore"):
                converted = chunk.astype(np.float64)
            unrepresentable = (chunk != 0) & (
                (converted == 0) | ~np.isfinite(converted)
            )
            if np.any(unrepresentable):
                raise ValueError("point coordinates must be representable in float64")
    return coordinates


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
    coordinates = _validated_points(points)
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
    if _has_segment_below(offsets, 3):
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
    if _has_segment_below(offsets, 1):
        raise ValueError("every cell must reference at least one face")

    face_offset_values = _validated_face_offsets(face_offsets, n_faces=face_count)
    expanded_entries = cell_count
    for start in range(0, face_ids.size, _CHUNK):
        referenced = face_ids[start : start + _CHUNK]
        expanded_entries += int(referenced.size) + sum(
            int(face_offset_values[face_id + 1]) - int(face_offset_values[face_id])
            for face_id in referenced.tolist()
        )
        if expanded_entries > entry_budget:
            raise ValueError(
                "expanded VTK cell connectivity exceeds the "
                f"{entry_budget}-entry safety budget"
            )
