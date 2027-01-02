"""Regression tests for volumetric skewness and cell adjacency."""

import h5py
import numpy as np
import pytest
from cfdx.volume_mesh_quality import (
    analyze_cfdx_volume_skewness,
    analyze_volume_skewness,
)


def two_tetrahedra():
    points = np.asarray(
        [
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
            [0.0, 0.0, 1.0],
            [1.0, 1.0, 2.0],
        ]
    )
    # Shared face (1,2,3), plus three exterior faces per tetrahedron.
    faces = [
        [1, 2, 3],
        [0, 2, 1],
        [0, 1, 3],
        [0, 3, 2],
        [4, 2, 1],
        [4, 1, 3],
        [4, 3, 2],
    ]
    face_vertices = np.asarray([v for face in faces for v in face], dtype=np.int64)
    face_offsets = np.arange(0, 3 * (len(faces) + 1), 3, dtype=np.int64)
    owner = np.asarray([0, 0, 0, 0, 1, 1, 1], dtype=np.int64)
    neighbour = np.asarray([1, -1, -1, -1, -1, -1, -1], dtype=np.int64)
    cell_faces = np.asarray([0, 1, 2, 3, 0, 4, 5, 6], dtype=np.int64)
    cell_offsets = np.asarray([0, 4, 8], dtype=np.int64)
    return (
        points,
        face_vertices,
        face_offsets,
        owner,
        neighbour,
        cell_faces,
        cell_offsets,
    )


def test_volume_skewness_reports_internal_face_and_symmetric_neighbours():
    report = analyze_volume_skewness(*two_tetrahedra(), threshold=0.01)
    assert report.internal_face_count == 1
    assert report.cell_neighbours == ((1,), (0,))
    assert report.face_skewness.shape == (7,)
    assert report.face_non_orthogonality_deg.shape == (7,)
    assert np.isfinite(report.cell_centres).all()
    assert report.cell_non_orthogonality_deg.shape == (2,)
    assert np.isfinite(report.cell_non_orthogonality_deg).all()
    assert np.isnan(report.face_skewness[1:]).all()
    assert report.cell_skewness[0] == pytest.approx(report.cell_skewness[1])
    assert report.bad_cell_ids == (0, 1)


def test_cells_without_internal_faces_are_marked_unassessed():
    arrays = list(two_tetrahedra())
    points = arrays[0]
    face_vertices = arrays[1]
    owner = arrays[3]
    neighbour = arrays[4]
    cell_faces = arrays[5]
    extra_points = points[:4].copy()
    extra_points[:, 0] += 3.0
    extra_faces = np.asarray([6, 7, 8, 5, 7, 6, 5, 6, 8, 5, 8, 7], dtype=np.int64)
    arrays = [
        np.vstack((points, extra_points)),
        np.concatenate((face_vertices, extra_faces)),
        np.arange(0, 36, 3, dtype=np.int64),
        np.concatenate((owner, np.full(4, 2, dtype=np.int64))),
        np.concatenate((neighbour, np.full(4, -1, dtype=np.int64))),
        np.concatenate((cell_faces, np.asarray([7, 8, 9, 10], dtype=np.int64))),
        np.asarray([0, 4, 8, 12], dtype=np.int64),
    ]
    report = analyze_volume_skewness(*arrays)
    assert np.isnan(report.cell_skewness[2])
    assert np.isnan(report.cell_non_orthogonality_deg[2])
    assert 2 not in report.worst_cell_ids


@pytest.mark.parametrize("scale", [1e-300, 1e-170, 1e-100, 1e100, 1e160, 1e300])
def test_volume_skewness_is_scale_invariant(scale):
    base = analyze_volume_skewness(*two_tetrahedra())
    arrays = list(two_tetrahedra())
    arrays[0] = arrays[0] * scale
    report = analyze_volume_skewness(*arrays)
    assert report.face_skewness[0] == pytest.approx(base.face_skewness[0])
    assert report.face_non_orthogonality_deg[0] == pytest.approx(
        base.face_non_orthogonality_deg[0]
    )
    assert report.cell_centres / scale == pytest.approx(base.cell_centres)


def test_volume_skewness_rejects_malformed_threshold_limits_and_points():
    for kwargs in (
        {"threshold": True},
        {"threshold": "0.5"},
        {"threshold": 0.5 + 1j},
        {"max_cells": True},
        {"max_cells": 2.5},
        {"max_faces": "3"},
        {"max_connectivity": 0},
    ):
        with pytest.raises(ValueError):
            analyze_volume_skewness(*two_tetrahedra(), **kwargs)
    for points in (
        two_tetrahedra()[0].astype(complex) + 2j,
        two_tetrahedra()[0].astype(bool),
        two_tetrahedra()[0].astype(str),
    ):
        arrays = list(two_tetrahedra())
        arrays[0] = points
        with pytest.raises(ValueError, match="points must be finite"):
            analyze_volume_skewness(*arrays)


def test_volume_skewness_rejects_coerced_bytes_and_mixed_bools():
    # bytearray/bytes-like memoryviews were read as octet values and a
    # bool mixed into a numeric list was coerced to 1/0 before any
    # dtype check could see it.
    for index in (1, 2, 3, 4, 5, 6):
        arrays = list(two_tetrahedra())
        arrays[index] = bytearray(arrays[index].astype(np.uint8).tobytes())
        with pytest.raises(ValueError, match="one-dimensional integer"):
            analyze_volume_skewness(*arrays)
        arrays = list(two_tetrahedra())
        arrays[index] = memoryview(arrays[index].astype(np.uint8).tobytes())
        with pytest.raises(ValueError, match="one-dimensional integer"):
            analyze_volume_skewness(*arrays)
    arrays = list(two_tetrahedra())
    owner = arrays[3].tolist()
    owner[0] = False
    arrays[3] = owner
    with pytest.raises(ValueError, match="one-dimensional integer"):
        analyze_volume_skewness(*arrays)
    arrays = list(two_tetrahedra())
    points = arrays[0].tolist()
    points[1][0] = True
    arrays[0] = points
    with pytest.raises(ValueError, match="points must be finite"):
        analyze_volume_skewness(*arrays)
    arrays = list(two_tetrahedra())
    arrays[0] = [
        bytearray([0, 0, 0]),
        bytearray([1, 0, 0]),
        bytearray([0, 1, 0]),
        bytearray([0, 0, 1]),
        bytearray([1, 1, 2]),
    ]
    with pytest.raises(ValueError, match="points must be finite"):
        analyze_volume_skewness(*arrays)
    # A numeric memoryview stays accepted.
    arrays = list(two_tetrahedra())
    arrays[3] = memoryview(arrays[3].astype(np.int64).tobytes()).cast("q")
    assert analyze_volume_skewness(*arrays).internal_face_count == 1


@pytest.mark.skipif(
    np.finfo(np.longdouble).max <= np.finfo(np.float64).max,
    reason="longdouble is float64 on this platform",
)
def test_volume_skewness_rejects_unrepresentable_longdouble_points():
    for value in ("1e4000", "1e-4000"):
        arrays = list(two_tetrahedra())
        points = arrays[0].astype(np.longdouble)
        points[4, 2] = np.longdouble(value)
        arrays[0] = points
        with pytest.raises(ValueError, match="representable in float64"):
            analyze_volume_skewness(*arrays)


def test_volume_skewness_worst_ties_keep_ascending_cell_ids():
    # Both cells share the internal face score; bad_cell_ids is
    # ascending, so worst_cell_ids must not reverse the tie.
    report = analyze_volume_skewness(*two_tetrahedra(), threshold=0.01)
    assert report.worst_cell_ids == (0, 1)
    assert report.bad_cell_ids == (0, 1)


def test_volume_skewness_rejects_overflowing_threshold_and_bad_limit():
    from fractions import Fraction

    with pytest.raises(ValueError, match="threshold must be finite"):
        analyze_volume_skewness(*two_tetrahedra(), threshold=Fraction(10**400))
    with pytest.raises(ValueError, match="threshold must be finite"):
        analyze_volume_skewness(*two_tetrahedra(), threshold=10**400)

    class BadIndex:
        def __index__(self):
            raise TypeError("nope")

    with pytest.raises(ValueError, match="max_cells must be an integer"):
        analyze_volume_skewness(*two_tetrahedra(), max_cells=BadIndex())


def test_hdf5_volume_rejects_malformed_path_and_signature(tmp_path):
    path = tmp_path / "two-tets.cfdx.h5"
    names = (
        "points",
        "face_vertices",
        "face_offsets",
        "owner",
        "neighbour",
        "cell_faces",
        "cell_offsets",
    )
    with h5py.File(path, "w") as h5:
        for name, values in zip(names, two_tetrahedra(), strict=True):
            h5.create_dataset(name, data=values)
    for bad_path in (123, b"two-tets.cfdx.h5", None, ""):
        with pytest.raises(ValueError, match="non-empty string path"):
            analyze_cfdx_volume_skewness(bad_path)
    stat = path.stat()
    signature = (stat.st_dev, stat.st_ino, stat.st_size, stat.st_mtime_ns)
    # A list signature with the correct values is the same signature,
    # not a changed file.
    report = analyze_cfdx_volume_skewness(path, expected_signature=list(signature))
    assert report.internal_face_count == 1
    for bad_signature in ("abc", (True,) * 4, signature[:-1], (1, 2, 3, 4.5)):
        with pytest.raises(ValueError, match="invalid expected signature"):
            analyze_cfdx_volume_skewness(path, expected_signature=bad_signature)
    # A pre-epoch mtime is a valid signature component.
    with pytest.raises(RuntimeError, match="changed since metadata"):
        analyze_cfdx_volume_skewness(path, expected_signature=signature[:-1] + (-1000,))


def test_volume_skewness_rejects_invalid_owner_neighbour_indices():
    arrays = list(two_tetrahedra())
    arrays[3] = np.asarray([4, 0, 0, 0, 1, 1, 1])
    with pytest.raises(ValueError, match="owner cell index"):
        analyze_volume_skewness(*arrays)


def test_volume_skewness_rejects_inconsistent_cell_face_incidence():
    arrays = list(two_tetrahedra())
    arrays[5] = np.asarray([0, 1, 2, 3, 1, 4, 5, 6], dtype=np.int64)
    with pytest.raises(ValueError, match="face list disagrees"):
        analyze_volume_skewness(*arrays)


def test_volume_skewness_rejects_zero_volume_cells():
    arrays = list(two_tetrahedra())
    arrays[0] = arrays[0].copy()
    arrays[0][:, 2] = 0.0
    # Keep every triangular face non-degenerate while flattening the cell.
    # This reaches the cell-volume guard instead of failing the face-area guard.
    arrays[0][3] = [0.2, 0.3, 0.0]
    arrays[0][4] = [0.65, 0.45, 0.0]
    with pytest.raises(ValueError, match="cell 0 has zero or non-finite volume"):
        analyze_volume_skewness(*arrays)


def test_volume_skewness_rejects_boundary_only_mesh():
    arrays = list(two_tetrahedra())
    arrays[1] = arrays[1][:12]
    arrays[2] = np.asarray([0, 3, 6, 9, 12], dtype=np.int64)
    arrays[3] = np.zeros(4, dtype=np.int64)
    arrays[4] = np.full(4, -1, dtype=np.int64)
    arrays[5] = np.asarray([0, 1, 2, 3], dtype=np.int64)
    arrays[6] = np.asarray([0, 4], dtype=np.int64)
    with pytest.raises(ValueError, match="no internal faces"):
        analyze_volume_skewness(*arrays)


def test_hdf5_volume_skewness_preflights_and_rechecks_file(tmp_path):
    path = tmp_path / "two-tets.cfdx.h5"
    names = (
        "points",
        "face_vertices",
        "face_offsets",
        "owner",
        "neighbour",
        "cell_faces",
        "cell_offsets",
    )
    with h5py.File(path, "w") as h5:
        for name, values in zip(names, two_tetrahedra(), strict=True):
            h5.create_dataset(name, data=values)
    report = analyze_cfdx_volume_skewness(path)
    assert report.internal_face_count == 1
    stat = path.stat()
    signature = (stat.st_dev, stat.st_ino, stat.st_size, stat.st_mtime_ns)
    with pytest.raises(RuntimeError, match="changed since metadata"):
        analyze_cfdx_volume_skewness(path, expected_signature=signature[:-1] + (0,))


def test_volume_quality_uses_cfdx_core_skewness_normalization():
    report = analyze_volume_skewness(*two_tetrahedra(), threshold=0.01)
    owner, neighbour = report.cell_centres
    line = neighbour - owner
    face_centre = np.asarray([1.0 / 3.0, 1.0 / 3.0, 1.0 / 3.0])
    projection = np.dot(face_centre - owner, line) / np.dot(line, line)
    closest = owner + projection * line
    expected = np.linalg.norm(face_centre - closest) / np.linalg.norm(line)
    assert report.face_skewness[0] == pytest.approx(expected)


def test_hdf5_volume_limits_are_checked_before_payload_reads(tmp_path):
    path = tmp_path / "too-many-faces.h5"
    with h5py.File(path, "w") as h5:
        h5.create_dataset("points", data=np.zeros((4, 3), dtype=np.float64))
        h5.create_dataset("face_vertices", data=np.zeros(3, dtype=np.int64))
        h5.create_dataset("face_offsets", data=np.asarray([0, 3], dtype=np.int64))
        h5.create_dataset("owner", shape=(500_001,), dtype=np.int8, chunks=(1024,))
        h5.create_dataset("neighbour", shape=(500_001,), dtype=np.int8, chunks=(1024,))
        h5.create_dataset("cell_faces", data=np.asarray([0, 0, 0, 0]))
        h5.create_dataset("cell_offsets", data=np.asarray([0, 4]))
    with pytest.raises(ValueError, match="500,000-face eager-load limit"):
        analyze_cfdx_volume_skewness(path)


def test_hdf5_volume_rejects_non_integer_connectivity_before_read(tmp_path):
    path = tmp_path / "float-connectivity.h5"
    arrays = two_tetrahedra()
    names = (
        "points",
        "face_vertices",
        "face_offsets",
        "owner",
        "neighbour",
        "cell_faces",
        "cell_offsets",
    )
    with h5py.File(path, "w") as h5:
        for name, values in zip(names, arrays, strict=True):
            if name == "cell_faces":
                values = values.astype(np.float64)
            h5.create_dataset(name, data=values)
    with pytest.raises(
        ValueError, match="cell_faces must be a one-dimensional integer"
    ):
        analyze_cfdx_volume_skewness(path)


def test_volume_skewness_dialog_moves_cut_and_slices_local_neighbours(tmp_path):
    pytest.importorskip("PySide6")
    pytest.importorskip("pyvista")
    pytest.importorskip("pyvistaqt")
    from cfdx.gui import create_application
    from cfdx.volume_skewness_view import VolumeSkewnessDialog
    from PySide6.QtWidgets import QDoubleSpinBox, QSlider

    path = tmp_path / "two-tets.cfdx.h5"
    names = (
        "points",
        "face_vertices",
        "face_offsets",
        "owner",
        "neighbour",
        "cell_faces",
        "cell_offsets",
    )
    with h5py.File(path, "w") as h5:
        for name, values in zip(names, two_tetrahedra(), strict=True):
            h5.create_dataset(name, data=values)

    app = create_application(["cfdx-volume-skewness-dialog-test"])
    dialog = VolumeSkewnessDialog(path)
    dialog.show()
    app.processEvents()
    slider = dialog.findChild(QSlider, "volume_skewness.slice_position")
    assert slider is not None
    camera_before = np.asarray(dialog._plotter.camera_position.to_list())
    slider.setValue(250)
    assert np.allclose(
        np.asarray(dialog._plotter.camera_position.to_list()), camera_before
    )
    bounds = dialog._grid.bounds
    expected_z = bounds[4] + 0.25 * (bounds[5] - bounds[4])
    assert dialog._cut_axis == "z"
    assert dialog._cut_origin[2] == pytest.approx(expected_z)
    assert dialog._cell_selector.count() == 2
    threshold = dialog.findChild(QDoubleSpinBox, "volume_skewness.threshold")
    assert threshold is not None
    threshold.setValue(10.0)
    assert not np.any(dialog._grid.cell_data["bad"])
    threshold.setValue(0.001)
    assert np.all(dialog._grid.cell_data["bad"])
    dialog._cell_selector.setCurrentIndex(0)
    assert "above threshold" in dialog._details.text()
    dialog.close()
    app.processEvents()
    app.quit()


def _volume_skewness_view_doubles():
    """Fresh Qt/PyVista doubles so the view logic runs without a GUI stack."""
    import contextlib
    import importlib.util
    import sys
    import types
    from pathlib import Path

    class Signal:
        def connect(self, slot):
            self.slot = slot

    class Widget:
        def __init__(self, *args, **kwargs):
            self._text = ""
            self._items = []
            self._index = 0
            self._value = 0.0
            self._cells = {}
            self.clicked = Signal()
            self.valueChanged = Signal()
            self.currentIndexChanged = Signal()
            self.currentTextChanged = Signal()

        def __getattr__(self, name):
            if name.startswith("_"):
                raise AttributeError(name)
            return lambda *args, **kwargs: None

        def setText(self, text):
            self._text = text

        def text(self):
            return self._text

        def addItems(self, items):
            for item in items:
                self.addItem(item)

        def addItem(self, text, data=None):
            self._items.append((text, data))

        def clear(self):
            self._items.clear()
            self._index = 0

        def setCurrentIndex(self, index):
            self._index = index

        def currentData(self):
            return self._items[self._index][1] if self._items else None

        def setCurrentText(self, text):
            for index, (label, _data) in enumerate(self._items):
                if label == text:
                    self._index = index

        def currentText(self):
            return self._items[self._index][0] if self._items else ""

        def setValue(self, value):
            self._value = value

        def value(self):
            return self._value

        def blockSignals(self, _blocked):
            return False

        def horizontalHeader(self):
            return Widget()

        def setItem(self, row, col, item):
            self._cells[(row, col)] = item.text()

    class QDialog(Widget):
        def closeEvent(self, event):
            self._closed = True

    class QTableWidgetItem:
        def __init__(self, text):
            self._text = text

        def text(self):
            return self._text

    core = types.ModuleType("PySide6.QtCore")
    core.Qt = types.SimpleNamespace(Orientation=types.SimpleNamespace(Horizontal=1))
    widgets = types.ModuleType("PySide6.QtWidgets")
    for name in (
        "QComboBox",
        "QDoubleSpinBox",
        "QLabel",
        "QPushButton",
        "QSlider",
        "QTableWidget",
    ):
        setattr(widgets, name, type(name, (Widget,), {}))
    widgets.QDialog = QDialog
    widgets.QHBoxLayout = Widget
    widgets.QVBoxLayout = Widget
    widgets.QTableWidgetItem = QTableWidgetItem
    package = types.ModuleType("PySide6")
    package.QtCore = core
    package.QtWidgets = widgets

    pv = types.ModuleType("pyvista")

    class Grid:
        def __init__(self, cells=None, cell_types=None, points=None):
            self.cell_data = {}
            self.points = (
                np.asarray(points, dtype=float) if points is not None else None
            )
            self.n_cells = 0 if cell_types is None else len(cell_types)

        @property
        def center(self):
            return tuple(self.points.mean(axis=0))

        @property
        def bounds(self):
            low = self.points.min(axis=0)
            high = self.points.max(axis=0)
            return (low[0], high[0], low[1], high[1], low[2], high[2])

        def slice(self, normal=None, origin=None):
            cut = Grid()
            cut.n_cells = self.n_cells
            return cut

        def threshold(self, value, scalars=None, invert=False):
            cut = Grid()
            cut.n_cells = self.n_cells
            return cut

        def extract_cells(self, ids):
            sub = Grid()
            sub.n_cells = len(list(ids))
            return sub

    pv.UnstructuredGrid = Grid
    pv.CellType = types.SimpleNamespace(POLYHEDRON=42)
    pvqt = types.ModuleType("pyvistaqt")

    class QtInteractor(Widget):
        def __init__(self, *args, **kwargs):
            super().__init__(*args, **kwargs)
            self.camera_position = "camera"
            self.closed = False

        def close(self):
            self.closed = True

    pvqt.QtInteractor = QtInteractor
    fakes = {
        "PySide6": package,
        "PySide6.QtCore": core,
        "PySide6.QtWidgets": widgets,
        "pyvista": pv,
        "pyvistaqt": pvqt,
    }

    @contextlib.contextmanager
    def installed():
        saved = {key: sys.modules.get(key) for key in fakes}
        sys.modules.update(fakes)
        try:
            yield
        finally:
            for key, value in saved.items():
                if value is None:
                    sys.modules.pop(key, None)
                else:
                    sys.modules[key] = value

    source = (
        Path(__file__).resolve().parents[2]
        / "src/cfdx/python/cfdx/volume_skewness_view.py"
    )
    spec = importlib.util.spec_from_file_location(
        "cfdx.volume_skewness_view_validation_fresh", source
    )
    module = importlib.util.module_from_spec(spec)
    module.__package__ = "cfdx"
    with installed():
        spec.loader.exec_module(module)
    return module, installed


def _write_two_tetrahedra(path):
    names = (
        "points",
        "face_vertices",
        "face_offsets",
        "owner",
        "neighbour",
        "cell_faces",
        "cell_offsets",
    )
    with h5py.File(path, "w") as h5:
        for name, values in zip(names, two_tetrahedra(), strict=True):
            h5.create_dataset(name, data=values)
    stat = path.stat()
    return (stat.st_dev, stat.st_ino, stat.st_size, stat.st_mtime_ns)


def test_volume_skewness_view_normalizes_signature_and_validates_path(tmp_path):
    import os

    view, installed = _volume_skewness_view_doubles()
    path = tmp_path / "two-tets.cfdx.h5"
    signature = _write_two_tetrahedra(path)
    with installed():
        # A list (or NumPy-integer) signature with the correct values is
        # the same signature, not a changed file.
        dialog = view.VolumeSkewnessDialog(path, expected_signature=list(signature))
        assert [data for _text, data in dialog._cell_selector._items] == [0, 1]
        view.VolumeSkewnessDialog(
            path, expected_signature=[np.int64(value) for value in signature]
        )
        # A pre-epoch mtime is a legitimate negative signature component.
        os.utime(path, ns=(-1_000_000_000, -1_000_000_000))
        stat = path.stat()
        old_signature = (stat.st_dev, stat.st_ino, stat.st_size, stat.st_mtime_ns)
        assert old_signature[3] < 0
        view.VolumeSkewnessDialog(path, expected_signature=list(old_signature))
        for malformed in (
            (True, *signature[1:]),
            tuple(float(value) for value in signature),
            signature[:3],
            (-1, *signature[1:]),
            "signature",
        ):
            with pytest.raises(ValueError, match="invalid expected signature"):
                view.VolumeSkewnessDialog(path, expected_signature=malformed)

        class BytesPath(os.PathLike):
            def __fspath__(self):
                return b"mesh.h5"

        for malformed_path in (123, b"mesh.h5", "", BytesPath()):
            with pytest.raises(ValueError, match="non-empty string path"):
                view.VolumeSkewnessDialog(malformed_path)


def test_volume_skewness_view_rejects_change_after_analysis(tmp_path):
    view, installed = _volume_skewness_view_doubles()
    path = tmp_path / "race.cfdx.h5"
    _write_two_tetrahedra(path)
    real_analyze = view.analyze_cfdx_volume_skewness

    def analyze_then_modify(source, expected_signature=None):
        report = real_analyze(source, expected_signature=expected_signature)
        with open(source, "ab") as handle:
            handle.write(b"x")
        return report

    view.analyze_cfdx_volume_skewness = analyze_then_modify
    try:
        with installed(), pytest.raises(RuntimeError, match="changed before"):
            # Without a caller signature the view must still render the
            # exact file the report was computed from.
            view.VolumeSkewnessDialog(path)
    finally:
        view.analyze_cfdx_volume_skewness = real_analyze


def test_volume_skewness_view_ties_and_threshold_validation(tmp_path):
    view, installed = _volume_skewness_view_doubles()
    path = tmp_path / "two-tets.cfdx.h5"
    signature = _write_two_tetrahedra(path)
    with installed():
        dialog = view.VolumeSkewnessDialog(path, expected_signature=signature)
        # Equal scores keep ascending cell ids in selector and table.
        assert [data for _text, data in dialog._cell_selector._items] == [0, 1]
        assert dialog._worst_table._cells[(0, 0)] == "0"
        assert dialog._worst_table._cells[(1, 0)] == "1"
        threshold = dialog._threshold
        bad = dialog._grid.cell_data["bad"].copy()
        for invalid in (float("nan"), float("inf"), 0.0, True, "0.7"):
            with pytest.raises(ValueError, match="positive finite"):
                dialog._update_threshold(invalid)
            assert dialog._threshold == threshold
            assert np.array_equal(dialog._grid.cell_data["bad"], bad)
        with pytest.raises(ValueError, match="unsupported mesh quality metric"):
            dialog._switch_metric(["skewness"])
        assert dialog._quality_metric == "skewness"
        # A dialog whose construction failed before the plotter existed
        # must still close cleanly.
        bare = object.__new__(view.VolumeSkewnessDialog)
        bare.closeEvent(None)


def test_volume_skewness_view_fails_closed_on_hostile_inputs(tmp_path):
    # Same contract as volume_mesh_quality/mesh_health: the view kept
    # the older validation scheme, so hostile __fspath__/__index__/
    # __float__ leaked raw RuntimeErrors, a bool-returning __index__
    # was laundered to 1 by operator.index, signature components
    # outside int64 were accepted, and blank/control/surrogate paths
    # reached the file open.
    import os
    from fractions import Fraction

    view, installed = _volume_skewness_view_doubles()
    path = tmp_path / "two-tets.cfdx.h5"
    signature = _write_two_tetrahedra(path)

    class HostilePath(os.PathLike):
        def __fspath__(self):
            raise RuntimeError("boom")

    class BoolIndex:
        def __index__(self):
            return True  # noqa: PLE0305 - hostile bool result

    class HostileIndex:
        def __index__(self):
            raise RuntimeError("boom")

    class LyingTuple(tuple):
        def __iter__(self):
            raise RuntimeError("boom")

    class HostileFloat(Fraction):
        def __float__(self):
            raise RuntimeError("boom")

    class HostileStr(str):
        def __eq__(self, other):
            raise RuntimeError("boom")

        __hash__ = str.__hash__

    class HostileInt(int):
        def __int__(self):
            raise RuntimeError("boom")

    with installed():
        for malformed_path in (
            HostilePath(),
            "   ",
            "mesh\n.h5",
            "mesh\ud800.h5",
            "mesh\u2028.h5",
        ):
            with pytest.raises(ValueError, match="non-empty string path"):
                view.VolumeSkewnessDialog(malformed_path)
        for malformed in (
            (BoolIndex(), *signature[1:]),
            (HostileIndex(), *signature[1:]),
            (10**30, *signature[1:]),
            (*signature[:3], -(10**30)),
            LyingTuple(signature),
        ):
            with pytest.raises(ValueError, match="invalid expected signature"):
                view.VolumeSkewnessDialog(path, expected_signature=malformed)

        dialog = view.VolumeSkewnessDialog(path, expected_signature=signature)
        threshold = dialog._threshold
        with pytest.raises(ValueError, match="positive finite"):
            dialog._update_threshold(HostileFloat(1, 2))
        assert dialog._threshold == threshold
        # Legitimate exact forms still work: a Fraction threshold, a
        # metric name and a cell id whose subclasses lie in the
        # conversions the view must not use.
        dialog._update_threshold(Fraction(1, 2))
        assert dialog._threshold == 0.5
        dialog._switch_metric(HostileStr("non-orthogonality"))
        assert dialog._quality_metric == "non-orthogonality"
        assert type(dialog._quality_metric) is str
        dialog._switch_metric("skewness")
        text, _data = dialog._cell_selector._items[0]
        dialog._cell_selector._items[0] = (text, HostileInt(0))
        dialog._show_selected_cell()
        assert dialog._details.text().startswith("Cell 0 ")


def test_volume_skewness_snapshots_inputs_and_bounds_counts():
    # Same contract as mesh_quality/mesh_topology: traversing the input
    # twice let a list subclass present clean values first and bools
    # second, np.asarray silently dropped a masked array's mask, and a
    # broadcast view's logical size drove unbounded allocation (points
    # had no element bound at all, even with default entity limits).
    class LyingList(list):
        def __init__(self, clean, dirty):
            super().__init__(clean)
            self._dirty = dirty
            self._calls = 0

        def __iter__(self):
            self._calls += 1
            source = self._dirty if self._calls > 1 else list(super().__iter__())
            return iter(source)

    arrays = list(two_tetrahedra())
    clean = arrays[3].tolist()
    dirty = list(clean)
    dirty[0] = False  # coerces to the clean 0 if laundered
    arrays[3] = LyingList(clean, dirty)
    with pytest.raises(ValueError, match="one-dimensional integer"):
        analyze_volume_skewness(*arrays)
    for index in (0, 3):
        arrays = list(two_tetrahedra())
        arrays[index] = np.ma.masked_array(arrays[index])
        with pytest.raises(ValueError):
            analyze_volume_skewness(*arrays)

    class ArrayLike:
        def __init__(self, values):
            self._values = values

        def __array__(self, dtype=None):
            return np.asarray(self._values, dtype=dtype)

    arrays = list(two_tetrahedra())
    arrays[3] = ArrayLike(arrays[3])
    with pytest.raises(ValueError, match="one-dimensional integer"):
        analyze_volume_skewness(*arrays)
    arrays = list(two_tetrahedra())
    arrays[0] = np.broadcast_to(arrays[0][:1], (40_000_000, 3))
    with pytest.raises(ValueError, match="safety budget"):
        analyze_volume_skewness(*arrays)
    arrays = list(two_tetrahedra())
    arrays[3] = np.broadcast_to(arrays[3][:1], (100_000_001,))
    with pytest.raises(ValueError, match="safety budget"):
        analyze_volume_skewness(*arrays)
    # Legitimate forms stay accepted: tuples, numeric memoryviews and
    # NumPy scalars in plain sequences.
    arrays = list(two_tetrahedra())
    arrays[0] = tuple(tuple(row) for row in arrays[0].tolist())
    arrays[3] = [np.int64(value) for value in arrays[3]]
    assert analyze_volume_skewness(*arrays).internal_face_count == 1
    arrays = list(two_tetrahedra())
    arrays[0] = memoryview(arrays[0].tobytes()).cast("d", shape=arrays[0].shape)
    assert analyze_volume_skewness(*arrays).internal_face_count == 1


def test_volume_skewness_rejects_hostile_limits_signature_path_threshold(tmp_path):
    from fractions import Fraction

    class Index:
        def __init__(self, value):
            self._value = value

        def __index__(self):
            if isinstance(self._value, Exception):
                raise self._value
            return self._value

    # operator.index laundered a bool __index__ result to 1, accepted
    # counts beyond int64, and let a hostile __index__ raise raw.
    for bad_limit in (Index(True), Index(10**30), Index(RuntimeError("boom")), 10**30):
        with pytest.raises(ValueError, match="max_cells must be an integer"):
            analyze_volume_skewness(*two_tetrahedra(), max_cells=bad_limit)

    class BadFraction(Fraction):
        def __float__(self):
            raise RuntimeError("boom")

    with pytest.raises(ValueError, match="threshold must be finite"):
        analyze_volume_skewness(*two_tetrahedra(), threshold=BadFraction(1, 2))
    assert (
        analyze_volume_skewness(*two_tetrahedra(), threshold=Fraction(1, 2)).threshold
        == 0.5
    )

    path = tmp_path / "two-tets.cfdx.h5"
    _write_two_tetrahedra(path)

    class LyingTuple(tuple):
        def __iter__(self):
            raise RuntimeError("boom")

    for bad_signature in (
        (Index(True), 0, 0, 0),
        (10**30, 0, 0, 0),
        (0, 0, 0, -(10**30)),
        (Index(RuntimeError("boom")), 0, 0, 0),
        LyingTuple((0, 0, 0, 0)),
    ):
        with pytest.raises(ValueError, match="invalid expected signature"):
            analyze_cfdx_volume_skewness(path, expected_signature=bad_signature)

    import os

    class BadPath(os.PathLike):
        def __fspath__(self):
            raise RuntimeError("boom")

    for bad_path in (BadPath(), "   ", "a\nb.h5", "a\ud800.h5"):
        with pytest.raises(ValueError, match="non-empty string path"):
            analyze_cfdx_volume_skewness(bad_path)
