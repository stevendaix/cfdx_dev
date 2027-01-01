"""Malformed HDF5 connectivity must be rejected before VTK construction."""

from __future__ import annotations

import numpy as np
import pytest
from cfdx.mesh_topology import validate_cell_topology, validate_surface_topology


def _valid_surface():
    return (
        np.asarray([[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]]),
        np.asarray([0, 1, 2], dtype=np.int64),
        np.asarray([0, 3], dtype=np.int64),
        np.asarray([0], dtype=np.int64),
        np.asarray([0, 1], dtype=np.int64),
    )


def test_valid_surface_topology_is_accepted():
    validate_surface_topology(
        *_valid_surface(),
        n_faces=1,
        n_patches=1,
    )


@pytest.mark.parametrize(
    ("array_index", "replacement", "message"),
    [
        (1, np.asarray([0, 1, 2, 99]), "out-of-range point index"),
        (2, np.asarray([0, 2]), "terminal offset"),
        (2, np.asarray([0, 4]), "terminal offset"),
        (2, np.asarray([1, 3]), "start at zero"),
        (3, np.asarray([1]), "out-of-range face index"),
        (4, np.asarray([0, 2]), "terminal offset"),
    ],
)
def test_invalid_surface_connectivity_is_rejected(array_index, replacement, message):
    arrays = list(_valid_surface())
    arrays[array_index] = replacement
    with pytest.raises(ValueError, match=message):
        validate_surface_topology(*arrays, n_faces=1, n_patches=1)


def test_surface_rejects_non_finite_coordinates_and_degenerate_faces():
    points, vertices, face_offsets, patch_ids, patch_offsets = _valid_surface()
    points[0, 0] = np.nan
    with pytest.raises(ValueError, match="finite"):
        validate_surface_topology(
            points,
            vertices,
            face_offsets,
            patch_ids,
            patch_offsets,
            n_faces=1,
            n_patches=1,
        )

    with pytest.raises(ValueError, match="at least three"):
        validate_surface_topology(
            _valid_surface()[0],
            np.asarray([0, 1]),
            np.asarray([0, 2]),
            patch_ids,
            patch_offsets,
            n_faces=1,
            n_patches=1,
        )


def test_valid_cell_topology_is_accepted():
    validate_cell_topology(
        np.asarray([0, 1, 2, 3], dtype=np.int64),
        np.asarray([0, 4], dtype=np.int64),
        np.asarray([0, 3, 6, 9, 12], dtype=np.int64),
        n_cells=1,
        n_faces=4,
    )


@pytest.mark.parametrize(
    ("cell_faces", "cell_offsets", "message"),
    [
        ([0, 4], [0, 2], "out-of-range face index"),
        ([0, 1], [0, 1], "terminal offset"),
        ([0, 1], [1, 2], "start at zero"),
        ([0, 1], [0, 2, 1], "monotonically"),
        ([], [0, 0], "at least one face"),
    ],
)
def test_invalid_cell_connectivity_is_rejected(cell_faces, cell_offsets, message):
    with pytest.raises(ValueError, match=message):
        validate_cell_topology(
            np.asarray(cell_faces, dtype=np.int64),
            np.asarray(cell_offsets, dtype=np.int64),
            np.asarray([0, 3, 6, 9, 12], dtype=np.int64),
            n_cells=len(cell_offsets) - 1,
            n_faces=4,
        )


def test_cell_topology_bounds_expanded_vtk_connectivity():
    with pytest.raises(ValueError, match="expanded VTK cell connectivity"):
        validate_cell_topology(
            np.zeros(1000, dtype=np.int64),
            np.asarray([0, 1000], dtype=np.int64),
            np.asarray([0, 2000], dtype=np.int64),
            n_cells=1,
            n_faces=1,
            max_vtk_entries=1000,
        )


def test_surface_rejects_non_integer_connectivity_and_counts():
    points, vertices, face_offsets, patch_ids, patch_offsets = _valid_surface()
    for bad_vertices in (
        np.asarray([0.0, 1.0, 2.9]),
        np.asarray([False, True, True]),
        np.asarray([0, 1, "2"], dtype=object),
    ):
        with pytest.raises(ValueError, match="integer indices"):
            validate_surface_topology(
                points,
                bad_vertices,
                face_offsets,
                patch_ids,
                patch_offsets,
                n_faces=1,
                n_patches=1,
            )
    with pytest.raises(ValueError, match="integer indices"):
        validate_surface_topology(
            points,
            vertices,
            np.asarray([0.0, 3.0]),
            patch_ids,
            patch_offsets,
            n_faces=1,
            n_patches=1,
        )
    with pytest.raises(ValueError, match="real numbers"):
        validate_surface_topology(
            points + 2j,
            vertices,
            face_offsets,
            patch_ids,
            patch_offsets,
            n_faces=1,
            n_patches=1,
        )
    for bad_count in (True, 1.0, -1):
        with pytest.raises(ValueError, match="non-negative integer"):
            validate_surface_topology(
                points,
                vertices,
                face_offsets,
                patch_ids,
                patch_offsets,
                n_faces=bad_count,
                n_patches=1,
            )


def test_cell_rejects_malformed_face_offsets():
    cell_faces = np.asarray([0, 1, 2, 3], dtype=np.int64)
    cell_offsets = np.asarray([0, 4], dtype=np.int64)
    for face_offsets, message in (
        (np.asarray([0, 3]), "must contain 5 offsets"),
        (np.asarray([[0, 3, 6, 9, 12]]), "one-dimensional"),
        (np.asarray([5, 8, 11, 14, 17]), "start at zero"),
        (np.asarray([0, 3, 6, 9, 8]), "monotonically"),
        (np.asarray([0.0, 3, 6, 9, 12]), "integer indices"),
    ):
        with pytest.raises(ValueError, match=message):
            validate_cell_topology(
                cell_faces,
                cell_offsets,
                face_offsets,
                n_cells=1,
                n_faces=4,
            )


def test_cell_budget_cannot_be_bypassed_by_negative_face_sizes():
    # Face 1 has size -2000 in the malformed offsets; referencing it as
    # often as the 2000-vertex face 0 used to cancel the expanded-entry
    # sum and pass a 5000-entry budget while the caller would expand
    # 1000 faces of 2000 vertices.
    with pytest.raises(ValueError, match="monotonically"):
        validate_cell_topology(
            np.asarray([0] * 1000 + [1] * 1000, dtype=np.int64),
            np.asarray([0, 2000], dtype=np.int64),
            np.asarray([0, 2000, 0], dtype=np.int64),
            n_cells=1,
            n_faces=2,
            max_vtk_entries=5000,
        )


def test_cell_rejects_non_integer_faces_and_budget():
    with pytest.raises(ValueError, match="integer indices"):
        validate_cell_topology(
            np.asarray([0.0, 1, 2, 3]),
            np.asarray([0, 4], dtype=np.int64),
            np.asarray([0, 3, 6, 9, 12], dtype=np.int64),
            n_cells=1,
            n_faces=4,
        )
    for bad_budget in (True, 10.5, -1):
        with pytest.raises(ValueError, match="non-negative integer"):
            validate_cell_topology(
                np.asarray([0, 1, 2, 3], dtype=np.int64),
                np.asarray([0, 4], dtype=np.int64),
                np.asarray([0, 3, 6, 9, 12], dtype=np.int64),
                n_cells=1,
                n_faces=4,
                max_vtk_entries=bad_budget,
            )


def test_coerced_connectivity_and_points_are_rejected():
    # bytearray/memoryview octets and bools mixed into numeric lists used
    # to bypass the dtype checks before VTK construction.
    points, vertices, face_offsets, patch_ids, patch_offsets = _valid_surface()
    for bad_vertices in (bytearray(b"\x00\x01\x02"), [False, 1, 2]):
        with pytest.raises(ValueError, match="integer indices"):
            validate_surface_topology(
                points,
                bad_vertices,
                face_offsets,
                patch_ids,
                patch_offsets,
                n_faces=1,
                n_patches=1,
            )
    with pytest.raises(ValueError, match="integer indices"):
        validate_surface_topology(
            points,
            vertices,
            face_offsets,
            bytearray(b"\x00"),
            patch_offsets,
            n_faces=1,
            n_patches=1,
        )
    with pytest.raises(ValueError, match="integer indices"):
        validate_cell_topology(
            [False, 1],
            [0, 2],
            [0, 3, 6],
            n_cells=1,
            n_faces=2,
        )
    byte_rows = [
        bytearray(row) for row in (b"\x00\x00\x00", b"\x01\x00\x00", b"\x00\x01\x00")
    ]
    with pytest.raises(ValueError, match="real numbers"):
        validate_surface_topology(
            byte_rows,
            vertices,
            face_offsets,
            patch_ids,
            patch_offsets,
            n_faces=1,
            n_patches=1,
        )
    with pytest.raises(ValueError, match="real numbers"):
        validate_surface_topology(
            [[True, 0, 0], [1, 0, 0], [0, 1, 0]],
            vertices,
            face_offsets,
            patch_ids,
            patch_offsets,
            n_faces=1,
            n_patches=1,
        )


@pytest.mark.skipif(
    np.dtype(np.longdouble).itemsize <= 8, reason="longdouble is float64 here"
)
def test_unrepresentable_longdouble_points_are_rejected():
    # Finite longdouble coordinates outside the float64 range would reach
    # VTK as inf/zero despite passing the finiteness check.
    _, vertices, face_offsets, patch_ids, patch_offsets = _valid_surface()
    extent = np.longdouble("1e4000")
    points = np.array([[0, 0, 0], [extent, 0, 0], [0, extent, 0]], dtype=np.longdouble)
    with pytest.raises(ValueError, match="representable in float64"):
        validate_surface_topology(
            points,
            vertices,
            face_offsets,
            patch_ids,
            patch_offsets,
            n_faces=1,
            n_patches=1,
        )


def test_counts_contain_hostile_index_and_reject_unbounded_values():
    points, vertices, face_offsets, patch_ids, patch_offsets = _valid_surface()

    class HostileIndex:
        def __index__(self):
            raise RuntimeError("index boom")

    class BoolIndex:
        def __index__(self):
            return True  # noqa: PLE0305 - deliberately malformed __index__

    for bad_count in (HostileIndex(), BoolIndex(), 10**5000):
        with pytest.raises(ValueError, match="non-negative integer"):
            validate_surface_topology(
                points,
                vertices,
                face_offsets,
                patch_ids,
                patch_offsets,
                n_faces=bad_count,
                n_patches=1,
            )


def test_array_inputs_are_exact_and_snapshot_once():
    points, vertices, face_offsets, patch_ids, patch_offsets = _valid_surface()

    class FlipList(list):
        def __init__(self, clean, flipped):
            super().__init__(clean)
            self._clean = clean
            self._flipped = flipped
            self._calls = 0

        def __iter__(self):
            self._calls += 1
            return iter(self._clean if self._calls == 1 else self._flipped)

    class HostileArray:
        def __array__(self, *args, **kwargs):
            raise RuntimeError("array boom")

    with pytest.raises(ValueError, match="integer indices"):
        validate_surface_topology(
            points,
            FlipList([0, 1, 2], [False, 1, 2]),
            face_offsets,
            patch_ids,
            patch_offsets,
            n_faces=1,
            n_patches=1,
        )
    with pytest.raises(ValueError, match="real numbers"):
        validate_surface_topology(
            FlipList(
                [[0, 0, 0], [1, 0, 0], [0, 1, 0]],
                [[True, 0, 0], [1, 0, 0], [0, 1, 0]],
            ),
            vertices,
            face_offsets,
            patch_ids,
            patch_offsets,
            n_faces=1,
            n_patches=1,
        )
    with pytest.raises(ValueError, match="integer indices"):
        validate_surface_topology(
            points,
            HostileArray(),
            face_offsets,
            patch_ids,
            patch_offsets,
            n_faces=1,
            n_patches=1,
        )
    # Masked arrays silently dropped their mask in np.asarray: masked
    # coordinates were accepted as if present.
    with pytest.raises(ValueError, match="real numbers"):
        validate_surface_topology(
            np.ma.masked_array(points, mask=[[1, 0, 0]] * 3),
            vertices,
            face_offsets,
            patch_ids,
            patch_offsets,
            n_faces=1,
            n_patches=1,
        )
    with pytest.raises(ValueError, match="real numbers"):
        validate_surface_topology(
            [[0, 0, 0], [1, 0]],
            vertices,
            face_offsets,
            patch_ids,
            patch_offsets,
            n_faces=1,
            n_patches=1,
        )
    # Plain tuples and integer memoryviews remain accepted.
    validate_surface_topology(
        points,
        memoryview(np.asarray([0, 1, 2], dtype=np.int64)),
        (0, 3),
        (0,),
        (0, 1),
        n_faces=1,
        n_patches=1,
    )


def test_broadcast_points_exceeding_element_budget_are_rejected():
    # A broadcast view is a tiny object with a huge logical size; the
    # finiteness scan used to allocate a bool per logical coordinate.
    _, vertices, face_offsets, patch_ids, patch_offsets = _valid_surface()
    points = np.broadcast_to(np.asarray([0.0, 0.0, 0.0]), (40_000_000, 3))
    with pytest.raises(ValueError, match="safety budget"):
        validate_surface_topology(
            points,
            vertices,
            face_offsets,
            patch_ids,
            patch_offsets,
            n_faces=1,
            n_patches=1,
        )


def test_cell_topology_rejects_faces_below_three_vertices():
    # The surface validator already requires >= 3 vertices per face; the
    # cell validator accepted the same face_offsets with 2-vertex faces
    # and would expand them into an invalid VTK polyhedron.
    with pytest.raises(ValueError, match="at least three"):
        validate_cell_topology(
            np.asarray([0], dtype=np.int64),
            np.asarray([0, 1], dtype=np.int64),
            np.asarray([0, 2], dtype=np.int64),
            n_cells=1,
            n_faces=1,
        )
