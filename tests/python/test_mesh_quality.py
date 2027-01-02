"""Surface quality indicators are bounded and geometrically explicit."""

from __future__ import annotations

import h5py
import numpy as np
import pytest
from cfdx.mesh_quality import (
    analyze_cfdx_surface_file,
    analyze_surface_quality,
)


def test_planar_square_has_unit_area_zero_warpage_and_equal_edges():
    points = np.asarray(
        [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [0.0, 1.0, 0.0]]
    )
    report = analyze_surface_quality(
        points, np.asarray([0, 1, 2, 3]), np.asarray([0, 4])
    )

    assert report.face_count == 1
    assert report.valid_face_count == 1
    assert report.degenerate_face_ids == ()
    assert report.face_area_min == pytest.approx(1.0)
    assert report.face_area_max == pytest.approx(1.0)
    assert report.edge_length_ratio_min == pytest.approx(1.0)
    assert report.edge_length_ratio_max == pytest.approx(1.0)
    assert report.warpage_ratio_max == pytest.approx(0.0, abs=1e-14)
    assert report.worst_warpage_face_ids == (0,)


def test_warped_quad_reports_nonzero_plane_deviation():
    points = np.asarray(
        [
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [1.0, 1.0, 0.2],
            [0.0, 1.0, 0.0],
        ]
    )
    report = analyze_surface_quality(
        points, np.asarray([0, 1, 2, 3]), np.asarray([0, 4])
    )

    assert report.valid_face_count == 1
    assert report.warpage_ratio_max > 0.0
    assert report.warpage_ratio_p95 == pytest.approx(report.warpage_ratio_max)


def test_degenerate_faces_and_zero_length_edges_are_reported():
    points = np.asarray(
        [
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [2.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
        ]
    )
    vertices = np.asarray([0, 1, 2, 0, 0, 3])
    offsets = np.asarray([0, 3, 6])
    report = analyze_surface_quality(points, vertices, offsets)

    assert report.face_count == 2
    assert report.valid_face_count == 0
    assert report.degenerate_face_ids == (0, 1)
    assert report.zero_length_edge_face_ids == (1,)
    assert report.face_area_min is None
    assert report.warpage_ratio_max is None


def test_quality_metrics_are_scale_invariant_for_small_meshes():
    points = 1e-9 * np.asarray(
        [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [0.0, 1.0, 0.0]]
    )
    report = analyze_surface_quality(
        points, np.asarray([0, 1, 2, 3]), np.asarray([0, 4])
    )

    assert report.valid_face_count == 1
    assert report.face_area_min == pytest.approx(1e-18)
    assert report.edge_length_ratio_max == pytest.approx(1.0)


@pytest.mark.parametrize(
    ("points", "vertices", "offsets", "message"),
    [
        (np.zeros((3, 2)), [0, 1, 2], [0, 3], "shape"),
        (np.zeros((3, 3)), [0.0, 1.0, 2.0], [0, 3], "integer"),
        (np.zeros((3, 3)), [0, 1, 2], [1, 3], "start at zero"),
        (np.zeros((3, 3)), [0, 1], [0, 2], "at least three"),
        (np.zeros((3, 3)), [0, 1, 4], [0, 3], "out-of-range"),
    ],
)
def test_invalid_surface_arrays_fail_closed(points, vertices, offsets, message):
    with pytest.raises(ValueError, match=message):
        analyze_surface_quality(
            np.asarray(points), np.asarray(vertices), np.asarray(offsets)
        )


def test_surface_quality_limits_are_enforced():
    points = np.asarray([[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]])
    with pytest.raises(ValueError, match="max_faces must be at least 1"):
        analyze_surface_quality(
            points, np.asarray([0, 1, 2]), np.asarray([0, 3]), max_faces=0
        )
    with pytest.raises(ValueError, match="connectivity"):
        analyze_surface_quality(
            points,
            np.asarray([0, 1, 2]),
            np.asarray([0, 3]),
            max_connectivity_entries=2,
        )


def test_hdf5_surface_analysis_respects_inspected_file_identity(tmp_path):
    path = tmp_path / "surface.cfdx.h5"
    with h5py.File(path, "w") as h5:
        h5.create_dataset(
            "points",
            data=[[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [0.0, 1.0, 0.0]],
        )
        h5.create_dataset("face_vertices", data=[0, 1, 2, 3])
        h5.create_dataset("face_offsets", data=[0, 4])

    stat = path.stat()
    signature = (
        int(stat.st_dev),
        int(stat.st_ino),
        int(stat.st_size),
        int(stat.st_mtime_ns),
    )
    report = analyze_cfdx_surface_file(path, expected_signature=signature)
    assert report.valid_face_count == 1
    assert report.face_area_min == pytest.approx(1.0)

    with pytest.raises(RuntimeError, match="changed since metadata inspection"):
        analyze_cfdx_surface_file(path, expected_signature=(0, 0, 0, 0))


def test_hdf5_surface_analysis_refuses_oversized_chunks_and_payload(tmp_path):
    path = tmp_path / "surface-limits.h5"
    with h5py.File(path, "w") as h5:
        h5.create_dataset("points", shape=(10, 3), dtype="f8", chunks=(10, 3))
        h5.create_dataset("face_vertices", data=[0, 1, 2])
        h5.create_dataset("face_offsets", data=[0, 3])

    with pytest.raises(ValueError, match="chunk exceeds"):
        analyze_cfdx_surface_file(path, max_block_bytes=64)

    with pytest.raises(ValueError, match="budget"):
        analyze_cfdx_surface_file(path, max_source_bytes=32)


def test_hdf5_surface_analysis_rejects_soft_links(tmp_path):
    path = tmp_path / "surface-soft-link.h5"
    with h5py.File(path, "w") as h5:
        h5.create_dataset("real_points", data=[[0.0, 0.0, 0.0]])
        h5["points"] = h5py.SoftLink("/real_points")
        h5.create_dataset("face_vertices", data=[0, 0, 0])
        h5.create_dataset("face_offsets", data=[0, 3])

    with pytest.raises(TypeError, match="internal hard-linked points"):
        analyze_cfdx_surface_file(path)


def test_hdf5_surface_analysis_requires_positive_byte_budgets(tmp_path):
    path = tmp_path / "surface-empty.h5"
    with h5py.File(path, "w"):
        pass
    with pytest.raises(ValueError, match="max_block_bytes must be at least 1"):
        analyze_cfdx_surface_file(path, max_block_bytes=0)


def test_zero_length_edge_is_degenerate_even_when_polygon_area_is_nonzero():
    points = np.asarray(
        [
            [0.0, 0.0, 0.0],
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [1.0, 1.0, 0.0],
            [0.0, 1.0, 0.0],
        ]
    )
    report = analyze_surface_quality(
        points, np.asarray([0, 1, 2, 3, 4]), np.asarray([0, 5])
    )

    assert report.degenerate_face_ids == (0,)
    assert report.zero_length_edge_face_ids == (0,)
    assert report.valid_face_count == 0


@pytest.mark.parametrize("scale", [1e-150, 1e150])
def test_quality_metrics_are_scale_invariant_at_extreme_scales(scale):
    points = scale * np.asarray(
        [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [0.0, 1.0, 0.0]]
    )
    report = analyze_surface_quality(
        points, np.asarray([0, 1, 2, 3]), np.asarray([0, 4])
    )

    assert report.valid_face_count == 1
    assert report.degenerate_face_ids == ()
    assert report.face_area_min == pytest.approx(scale * scale, rel=1e-12)
    assert report.edge_length_ratio_max == pytest.approx(1.0)
    assert report.warpage_ratio_max == pytest.approx(0.0, abs=1e-14)


def test_unrepresentable_area_still_reports_finite_ratios():
    points = 1e200 * np.asarray(
        [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 1.0, 0.2], [0.0, 1.0, 0.0]]
    )
    report = analyze_surface_quality(
        points, np.asarray([0, 1, 2, 3]), np.asarray([0, 4])
    )

    assert report.valid_face_count == 1
    assert report.face_area_max == float("inf")
    assert report.edge_length_ratio_max == pytest.approx(1.0, rel=0.1)
    assert np.isfinite(report.warpage_ratio_max)


@pytest.mark.parametrize(
    "kwargs",
    [
        {"max_faces": True},
        {"max_faces": 2.5},
        {"max_faces": "3"},
        {"max_reported_faces": 1.5},
        {"max_connectivity_entries": None},
    ],
)
def test_quality_limits_must_be_integers(kwargs):
    points = np.asarray([[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]])
    with pytest.raises(ValueError, match="must be an integer"):
        analyze_surface_quality(
            points, np.asarray([0, 1, 2]), np.asarray([0, 3]), **kwargs
        )


def test_coerced_surface_arrays_are_not_silently_read_as_numbers():
    # bytearray/memoryview octets and bools mixed into numeric lists used
    # to bypass the dtype checks (vertices, offsets and point rows alike).
    points = np.asarray(
        [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [0.0, 1.0, 0.0]]
    )
    for vertices, offsets in [
        (bytearray(b"\x00\x01\x02\x03"), [0, 4]),
        ([0, 1, 2, 3], memoryview(b"\x00\x04")),
        ([False, 1, 2, 3], [0, 4]),
        ([0, 1, 2, 3], [False, 4]),
    ]:
        with pytest.raises(ValueError, match="integer array"):
            analyze_surface_quality(points, vertices, offsets)
    byte_rows = [
        bytearray(row)
        for row in (b"\x00\x00\x00", b"\x01\x00\x00", b"\x01\x01\x00", b"\x00\x01\x00")
    ]
    with pytest.raises(ValueError, match="real numeric"):
        analyze_surface_quality(byte_rows, [0, 1, 2, 3], [0, 4])
    with pytest.raises(ValueError, match="real numeric"):
        analyze_surface_quality(
            [[True, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0]], [0, 1, 2, 3], [0, 4]
        )


@pytest.mark.skipif(
    np.dtype(np.longdouble).itemsize <= 8, reason="longdouble is float64 here"
)
def test_unrepresentable_longdouble_points_are_rejected():
    # Finite longdouble coordinates outside the float64 range used to
    # overflow/underflow in the float64 computation and report NaN
    # metrics (or a silently degenerate face) instead of failing.
    for value in ["1e4000", "1e-4000"]:
        extent = np.longdouble(value)
        points = np.array(
            [[0, 0, 0], [extent, 0, 0], [extent, extent, 0], [0, extent, 0]],
            dtype=np.longdouble,
        )
        with pytest.raises(ValueError, match="representable in float64"):
            analyze_surface_quality(points, [0, 1, 2, 3], [0, 4])


def test_worst_warpage_ties_keep_ascending_face_ids():
    square = [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [0.0, 1.0, 0.0]]
    points = np.asarray(square + [[x + 2.0, y, z] for x, y, z in square])
    report = analyze_surface_quality(
        points, [0, 1, 2, 3, 4, 5, 6, 7], [0, 4, 8], max_reported_faces=2
    )
    assert report.worst_warpage_face_ids == (0, 1)


def test_surface_file_rejects_malformed_path_and_signature(tmp_path):
    path = tmp_path / "surface.cfdx.h5"
    with h5py.File(path, "w") as h5:
        h5.create_dataset(
            "points",
            data=[[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [0.0, 1.0, 0.0]],
        )
        h5.create_dataset("face_vertices", data=[0, 1, 2, 3])
        h5.create_dataset("face_offsets", data=[0, 4])
    stat = path.stat()
    signature = [stat.st_dev, stat.st_ino, stat.st_size, stat.st_mtime_ns]
    # A list signature is normalized like in mesh_health; malformed
    # identities fail cleanly instead of a raw TypeError or a misleading
    # "changed since inspection" RuntimeError.
    assert (
        analyze_cfdx_surface_file(path, expected_signature=signature).valid_face_count
        == 1
    )
    for bad_path in [123, b"surface.cfdx.h5", ""]:
        with pytest.raises(ValueError, match="string path"):
            analyze_cfdx_surface_file(bad_path)
    for bad_signature in ["1234", (True, 2, 3, 4), (1, 2, -3, 4), (1, 2, 3)]:
        with pytest.raises(ValueError, match="expected signature"):
            analyze_cfdx_surface_file(path, expected_signature=bad_signature)
    # A negative (pre-epoch) mtime is a well-formed signature that simply
    # does not match this file.
    with pytest.raises(RuntimeError, match="changed since metadata inspection"):
        analyze_cfdx_surface_file(
            path,
            expected_signature=(stat.st_dev, stat.st_ino, stat.st_size, -1),
        )


def test_surface_quality_snapshots_inputs_and_bounds_logical_size():
    # Same contract as mesh_topology: a list subclass must not present
    # clean values to the coercion scan and bools to np.asarray, a
    # masked array's mask must not be silently dropped, __array__
    # objects are not coerced, and a tiny broadcast view must not drive
    # scans/allocations proportional to its logical size.
    points = [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [0.0, 1.0, 0.0]]

    class FlipList(list):
        def __init__(self):
            super().__init__([0, 1, 2, 3])
            self.calls = 0

        def __iter__(self):
            self.calls += 1
            return iter([0, 1, 2, 3] if self.calls == 1 else [False, 1, 2, 3])

    with pytest.raises(ValueError, match="integer array"):
        analyze_surface_quality(points, FlipList(), [0, 4])

    masked = np.ma.masked_array(
        points, mask=[[0, 0, 0], [0, 0, 0], [0, 0, 1], [0, 0, 0]]
    )
    with pytest.raises(ValueError, match="real numeric"):
        analyze_surface_quality(masked, [0, 1, 2, 3], [0, 4])

    class ArrayLike:
        def __array__(self, dtype=None, copy=None):
            return np.asarray([0, 1, 2, 3])

    with pytest.raises(ValueError, match="integer array"):
        analyze_surface_quality(points, ArrayLike(), [0, 4])

    broadcast_points = np.broadcast_to(np.zeros((1, 3)), (40_000_000, 3))
    with pytest.raises(ValueError, match="safety budget"):
        analyze_surface_quality(broadcast_points, [0, 0, 0], [0, 3])
    # Raised caller limits must not re-open the logical-size hole for
    # connectivity/offsets either.
    broadcast_vertices = np.broadcast_to(np.asarray([0]), (100_000_001,))
    with pytest.raises(ValueError, match="safety budget"):
        analyze_surface_quality(
            points,
            broadcast_vertices,
            [0, 100_000_001],
            max_connectivity_entries=2**62,
        )


def test_surface_quality_limits_signature_and_path_are_exact_and_bounded(tmp_path):
    points = [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]]

    class BoolIndex:
        def __index__(self):
            return True  # noqa: PLE0305 - hostile bool result

    # operator.index would launder a bool __index__ result to 1, and an
    # unbounded limit can drive unbounded message formatting / scans.
    for bad_limit in [BoolIndex(), 10**5000]:
        with pytest.raises(ValueError, match="must be an integer"):
            analyze_surface_quality(points, [0, 1, 2], [0, 3], max_faces=bad_limit)

    path = tmp_path / "surface.cfdx.h5"
    with h5py.File(path, "w") as h5:
        h5.create_dataset("points", data=points)
        h5.create_dataset("face_vertices", data=[0, 1, 2])
        h5.create_dataset("face_offsets", data=[0, 3])
    # Signature components are int64 stat fields (panel/mesh_health
    # contract); a huge component is malformed, not merely "changed".
    with pytest.raises(ValueError, match="expected signature"):
        analyze_cfdx_surface_file(path, expected_signature=(10**5000, 0, 0, 0))

    import os

    class HostilePath(os.PathLike):
        def __fspath__(self):
            raise RuntimeError("boom")

    for bad_path in [HostilePath(), "a\nb.h5", "a\ud800b.h5", "   "]:
        with pytest.raises(ValueError, match="string path"):
            analyze_cfdx_surface_file(bad_path)
