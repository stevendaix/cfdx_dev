from dataclasses import replace

import numpy as np
import pytest
from cfdx.mesh_health import (
    analyze_mesh_health_file,
    mesh_health_text,
    summarize_mesh_health,
)
from cfdx.volume_mesh_quality import VolumeSkewnessReport


def _report():
    return VolumeSkewnessReport(
        cell_skewness=np.array([0.1, 0.6, np.nan, 1.2]),
        face_skewness=np.array([0.1, 0.6, 1.2]),
        face_non_orthogonality_deg=np.array([5.0, 79.0, 88.0]),
        cell_non_orthogonality_deg=np.array([5.0, 79.0, np.nan, 88.0]),
        cell_centres=np.zeros((4, 3)),
        cell_neighbours=((), (), (), ()),
        worst_cell_ids=(3, 1, 0),
        bad_cell_ids=(1, 3),
        threshold=0.5,
        internal_face_count=3,
        max_skewness=1.2,
        p95_skewness=1.14,
    )


def test_mesh_health_preserves_unassessed_cells_and_reports_histograms():
    snapshot = summarize_mesh_health(
        _report(), source_file="mesh.cfdx.h5", file_signature=(1, 2, 3, 4)
    )
    assert snapshot.cell_count == 4
    assert snapshot.skewness.assessed == 3
    assert snapshot.skewness.unavailable == 1
    assert snapshot.skewness.above_alert == 2
    assert snapshot.non_orthogonality.above_alert == 2
    assert snapshot.non_orthogonality.maximum == 88
    assert sum(count for _, count in snapshot.skewness.intervals) == 3
    assert snapshot.worst_cells[0][0] == 3
    assert snapshot.to_dict()["solver_mesh_acceptance"] == "not_evaluated"
    assert "not volume" not in mesh_health_text(snapshot)
    assert "NOT EVALUATED" in mesh_health_text(snapshot)


@pytest.mark.parametrize("limit", [0.0, float("nan"), float("inf"), -3])
def test_bad_user_quality_threshold_never_accepted(limit):
    with pytest.raises(ValueError, match="threshold"):
        summarize_mesh_health(
            _report(),
            source_file="mesh",
            file_signature=(0, 1, 2, 3),
            skewness_alert=limit,
        )


def test_negative_and_infinite_mesh_metrics_are_rejected():
    original = _report()
    original.cell_skewness[0] = float("inf")
    with pytest.raises(ValueError, match="infinite"):
        summarize_mesh_health(original, source_file="mesh", file_signature=(0, 1, 2, 3))
    original.cell_skewness[0] = -0.1
    with pytest.raises(ValueError, match="negative"):
        summarize_mesh_health(original, source_file="mesh", file_signature=(0, 1, 2, 3))


def test_malformed_identity_and_counts_are_rejected():
    # Bool/negative/list signatures and fractional/negative face counts
    # used to be stored verbatim (or truncated) in the exported summary.
    for signature in [(True, False, -1, 0), (1, 2, 3), None, "1234"]:
        with pytest.raises(ValueError, match="signature"):
            summarize_mesh_health(
                _report(), source_file="mesh", file_signature=signature
            )
    for face_count in [-3, 2.7, True, "3"]:
        report = replace(_report(), internal_face_count=face_count)
        with pytest.raises(ValueError, match="internal_face_count"):
            summarize_mesh_health(
                report, source_file="mesh", file_signature=(0, 1, 2, 3)
            )
    for source in [None, "", "   ", 42]:
        with pytest.raises(ValueError, match="source_file"):
            summarize_mesh_health(
                _report(), source_file=source, file_signature=(0, 1, 2, 3)
            )
    # A list signature is normalized to the declared tuple type.
    snapshot = summarize_mesh_health(
        _report(), source_file="mesh", file_signature=[1, 2, 3, 4]
    )
    assert snapshot.file_signature == (1, 2, 3, 4)


def test_non_real_metrics_are_not_silently_coerced():
    # True -> 1.0 skewness and 0.5+2j -> 0.5 (imaginary part dropped)
    # used to pass as plausible measurements.
    for values in [
        np.array([True, False, True, False]),
        np.array([0.5 + 2j, 0.1, 0.2, 0.3]),
        np.array(["0.5", "0.1", "0.2", "0.3"]),
    ]:
        report = replace(_report(), cell_skewness=values)
        with pytest.raises(ValueError, match="real numbers"):
            summarize_mesh_health(
                report, source_file="mesh", file_signature=(0, 1, 2, 3)
            )


def test_hdf5_health_snapshot_is_from_real_mesh(tmp_path):
    h5py = pytest.importorskip("h5py")
    from test_volume_mesh_quality import two_tetrahedra

    path = tmp_path / "two.cfdx.h5"
    names = (
        "points",
        "face_vertices",
        "face_offsets",
        "owner",
        "neighbour",
        "cell_faces",
        "cell_offsets",
    )
    with h5py.File(path, "w") as handle:
        for name, array in zip(names, two_tetrahedra(), strict=True):
            handle.create_dataset(name, data=array)
    result = analyze_mesh_health_file(path)
    assert result.cell_count == 2
    assert result.internal_face_count == 1
    assert result.skewness.assessed == 2
    assert result.skewness.maximum == pytest.approx(result.worst_cells[0][1])
    st = path.stat()
    with pytest.raises(RuntimeError, match="changed"):
        analyze_mesh_health_file(
            path, expected_signature=(st.st_dev, st.st_ino, st.st_size, 0)
        )


def test_mesh_health_rejects_unphysical_or_unrenderable_identity():
    # Angle above 180 deg, an empty cell range, a huge alert limit and a
    # surrogate/NUL source used to be stored verbatim in the summary.
    report = replace(
        _report(), cell_non_orthogonality_deg=np.array([5.0, 999.0, np.nan, 88.0])
    )
    with pytest.raises(ValueError, match="exceeds 180"):
        summarize_mesh_health(report, source_file="mesh", file_signature=(1, 2, 3, 4))
    empty = replace(
        _report(),
        cell_skewness=np.array([]),
        cell_non_orthogonality_deg=np.array([]),
    )
    with pytest.raises(ValueError, match="at least one cell"):
        summarize_mesh_health(empty, source_file="mesh", file_signature=(1, 2, 3, 4))
    with pytest.raises(ValueError, match="threshold"):
        summarize_mesh_health(
            _report(),
            source_file="mesh",
            file_signature=(1, 2, 3, 4),
            skewness_alert=10**400,
        )
    for source in ["\udcff", "a\x00b", b"mesh"]:
        with pytest.raises(ValueError, match="source_file"):
            summarize_mesh_health(
                _report(), source_file=source, file_signature=(1, 2, 3, 4)
            )
    with pytest.raises(ValueError, match="VolumeSkewnessReport"):
        summarize_mesh_health(None, source_file="mesh", file_signature=(1, 2, 3, 4))


def test_mesh_health_worst_cell_ties_keep_ascending_ids():
    report = replace(
        _report(),
        cell_skewness=np.array([0.6, 0.6, 0.6, 0.1]),
        cell_non_orthogonality_deg=np.array([5.0, 5.0, 5.0, 5.0]),
    )
    snapshot = summarize_mesh_health(
        report, source_file="mesh", file_signature=(1, 2, 3, 4), top_n=3
    )
    assert [cell for cell, _, _ in snapshot.worst_cells] == [0, 1, 2]


def test_coerced_metrics_are_not_silently_read_as_measurements():
    # bytearray/memoryview octets and a bool mixed into a float list used
    # to bypass the dtype check and be read as plausible skewness values.
    for values in [
        bytearray(b"\x01\x02\x03\x04"),
        memoryview(b"\x01\x02\x03\x04"),
        [True, 0.5, 0.2, 0.1],
        [np.bool_(True), 0.5, 0.2, 0.1],
    ]:
        report = replace(_report(), cell_skewness=values)
        with pytest.raises(ValueError, match="real numbers"):
            summarize_mesh_health(
                report, source_file="mesh", file_signature=(1, 2, 3, 4)
            )


def test_pre_epoch_mtime_signature_is_accepted():
    # st_mtime_ns is negative for a file timestamped before the epoch;
    # only dev/ino/size are inherently non-negative.
    snapshot = summarize_mesh_health(
        _report(), source_file="mesh", file_signature=(1, 2, 3, -1_000_000)
    )
    assert snapshot.file_signature == (1, 2, 3, -1_000_000)
    with pytest.raises(ValueError, match="signature"):
        summarize_mesh_health(
            _report(), source_file="mesh", file_signature=(1, 2, -3, -4)
        )


@pytest.mark.skipif(
    np.dtype(np.longdouble).itemsize <= 8, reason="longdouble is float64 here"
)
def test_unrepresentable_longdouble_metrics_are_rejected():
    for value in ["1e4000", "1e-4000"]:
        report = replace(
            _report(),
            cell_skewness=np.array([np.longdouble(value)] * 4),
        )
        with pytest.raises(ValueError, match="representable in float64"):
            summarize_mesh_health(
                report, source_file="mesh", file_signature=(1, 2, 3, 4)
            )


def test_hostile_boundary_inputs_fail_as_value_errors():
    # Hostile __index__/__float__/__fspath__/__array__ overrides used to
    # escape as raw RuntimeError, a bool __index__ result was laundered
    # to 1, and unbounded counts/signatures were stored verbatim.
    class HostileIndex:
        def __index__(self):
            raise RuntimeError("hostile index")

    class BoolIndex:
        def __index__(self):
            return True  # noqa: PLE0305 - bool result must be rejected

    class HostileFloat(float):
        def __float__(self):
            raise RuntimeError("hostile float")

    class HostilePath:
        def __fspath__(self):
            raise RuntimeError("hostile fspath")

    class HostileList(list):
        def __iter__(self):
            raise RuntimeError("hostile iter")

    class HostileArray:
        def __array__(self, *args, **kwargs):
            raise RuntimeError("hostile array")

    def summarize(**kwargs):
        kwargs.setdefault("source_file", "mesh")
        kwargs.setdefault("file_signature", (1, 2, 3, 4))
        return summarize_mesh_health(kwargs.pop("report", _report()), **kwargs)

    with pytest.raises(ValueError, match="top_n"):
        summarize(top_n=HostileIndex())
    with pytest.raises(ValueError, match="top_n"):
        summarize(top_n=BoolIndex())
    with pytest.raises(ValueError, match="internal_face_count"):
        summarize(report=replace(_report(), internal_face_count=10**30))
    for signature in [
        HostileList([1, 2, 3, 4]),
        (1, 2, 3, HostileIndex()),
        (2**63, 2, 3, 4),
        (1, 2, 3, 2**63),
    ]:
        with pytest.raises(ValueError, match="signature"):
            summarize(file_signature=signature)
    # A hostile float subclass keeps its underlying value; a hostile
    # path and format-character source are rejected cleanly.
    snapshot = summarize(skewness_alert=HostileFloat(0.5))
    assert snapshot.skewness.alert_limit == 0.5
    for source in [HostilePath(), "a\x85b", "a\u202eb"]:
        with pytest.raises(ValueError, match="source_file"):
            summarize(source_file=source)
    with pytest.raises(ValueError, match="real numbers"):
        summarize(report=replace(_report(), cell_skewness=HostileArray()))
    with pytest.raises(ValueError, match="representable in float64"):
        summarize(
            report=replace(
                _report(),
                cell_skewness=np.array([2**64 - 1, 0, 0, 0], dtype=np.uint64),
            )
        )
    # NumPy scalar counts/limits remain accepted.
    snapshot = summarize(top_n=np.int64(2), skewness_alert=np.float64(0.5))
    assert len(snapshot.worst_cells) == 2


def test_metric_inputs_are_snapshotted_once_and_bounded():
    # A list subclass presenting clean values to the rejection scan and
    # a bool to np.asarray, a masked array (mask silently dropped by
    # np.asarray), and a custom __array__ object all used to be read as
    # plausible measurements; a broadcast view's logical size was
    # unbounded and drove the float64 conversion allocation.
    class FlipList(list):
        def __iter__(self):
            yield from [True, 0.6, 0.2, 0.1]

    class ArrayObject:
        def __array__(self, *args, **kwargs):
            return np.array([0.1, 0.6, 0.2, 1.2])

    def summarize(values):
        return summarize_mesh_health(
            replace(_report(), cell_skewness=values),
            source_file="mesh",
            file_signature=(1, 2, 3, 4),
        )

    for values in [
        FlipList([0.1, 0.6, 0.2, 1.2]),
        np.ma.masked_array([0.1, 0.6, 0.2, 1.2], mask=[0, 0, 1, 0]),
        ArrayObject(),
    ]:
        with pytest.raises(ValueError, match="real numbers"):
            summarize(values)
    with pytest.raises(ValueError, match="safety budget"):
        summarize(np.broadcast_to(np.array([0.5]), (100_000_001,)))
    # Legitimate plain forms remain accepted.
    for values in [
        (0.1, 0.6, np.nan, 1.2),
        [np.float64(0.1), 0.6, np.nan, 1.2],
        memoryview(np.array([0.1, 0.6, np.nan, 1.2])),
    ]:
        assert summarize(values).cell_count == 4
