"""Case-file panel lifecycle/export guards, exercised with fresh Qt doubles.

Skipped when real PySide6 is present: the GUI CI covers the panel with real
widgets (test_case_inspector / test_workbench), and these doubles exist only
so the guard logic also runs in Qt-less environments.
"""

from __future__ import annotations

import contextlib
import importlib
import importlib.util
import json
import os
import sys
import types
from pathlib import Path
from types import SimpleNamespace

import pytest

pytestmark = pytest.mark.skipif(
    importlib.util.find_spec("PySide6") is not None,
    reason="Qt doubles only run without PySide6",
)


class _BoundSignal:
    def __init__(self):
        self._slots = []

    def connect(self, slot):
        self._slots.append(slot)

    def emit(self, *args):
        for slot in list(self._slots):
            slot(*args)


class _Signal:
    def __init__(self, *args):
        self._name = None

    def __set_name__(self, owner, name):
        self._name = name

    def __get__(self, instance, owner=None):
        if instance is None:
            return self
        bound = instance.__dict__.get(self._name)
        if bound is None:
            bound = _BoundSignal()
            instance.__dict__[self._name] = bound
        return bound


class _QObject:
    def __init__(self, parent=None):
        self.parent = parent


class _QRunnable:
    pass


class _Qt:
    class ItemDataRole:
        UserRole = 256

    class Orientation:
        Horizontal = 1


class _QThreadPool:
    _instance = None

    def __init__(self):
        self.started = []

    @classmethod
    def globalInstance(cls):
        if cls._instance is None:
            cls._instance = cls()
        return cls._instance

    def start(self, task):
        self.started.append(task)


class _Widget:
    def __init__(self, *args, **kwargs):
        self._text = args[0] if args and isinstance(args[0], str) else ""
        self._enabled = True
        self._object_name = ""
        self.visible = False
        self.closed = False
        for name in (
            "clicked",
            "textChanged",
            "itemClicked",
            "currentItemChanged",
            "itemSelectionChanged",
            "finished",
        ):
            setattr(self, name, _BoundSignal())

    def setObjectName(self, name):
        self._object_name = name

    def objectName(self):
        return self._object_name

    def setEnabled(self, enabled):
        self._enabled = bool(enabled)

    def isEnabled(self):
        return self._enabled

    def setText(self, text):
        self._text = text

    def text(self):
        return self._text

    def setPlaceholderText(self, text):
        self._placeholder = text

    def setClearButtonEnabled(self, enabled):
        self._clear_button = enabled

    def clear(self):
        self._text = ""

    def setReadOnly(self, readonly):
        self._readonly = readonly

    def setMaximumBlockCount(self, count):
        self._max_blocks = count

    def setPlainText(self, text):
        self._text = text

    def toPlainText(self):
        return self._text

    def setWindowTitle(self, title):
        self._title = title

    def resize(self, *args):
        self._size = args

    def show(self):
        self.visible = True
        self.closed = False

    def close(self):
        self.visible = False
        self.closed = True
        return True

    def closeEvent(self, event):
        self.closed = True


class _Layout:
    def __init__(self, *args):
        self.widgets = []

    def addWidget(self, widget, *args):
        self.widgets.append(widget)

    def addLayout(self, layout, *args):
        self.widgets.append(layout)

    def addStretch(self, *args):
        pass


class _TreeItem:
    def __init__(self, parent, texts):
        self._texts = list(texts)
        self._children = []
        self._data = {}
        self._hidden = False
        if isinstance(parent, _TreeWidget):
            parent._top.append(self)
        elif isinstance(parent, _TreeItem):
            parent._children.append(self)

    def text(self, column):
        return self._texts[column] if column < len(self._texts) else ""

    def childCount(self):
        return len(self._children)

    def child(self, index):
        return self._children[index]

    def setHidden(self, hidden):
        self._hidden = bool(hidden)

    def isHidden(self):
        return self._hidden

    def setToolTip(self, column, text):
        self._data[("tooltip", column)] = text

    def setData(self, column, role, value):
        self._data[(column, role)] = value

    def data(self, column, role):
        return self._data.get((column, role))


class _TreeWidget(_Widget):
    def __init__(self, *args, **kwargs):
        super().__init__(*args, **kwargs)
        self._top = []
        self._current = None

    def setHeaderLabels(self, labels):
        self._headers = labels

    def setColumnWidth(self, column, width):
        pass

    def clear(self):
        self._top = []
        self._current = None

    def topLevelItemCount(self):
        return len(self._top)

    def topLevelItem(self, index):
        return self._top[index]

    def currentItem(self):
        return self._current

    def setCurrentItem(self, item):
        self._current = item

    def expandAll(self):
        pass

    def collapseAll(self):
        pass

    def expandToDepth(self, depth):
        pass


class _Clipboard:
    def __init__(self):
        self.text_value = None

    def setText(self, text):
        self.text_value = text


_CLIPBOARD = _Clipboard()


class _QApplication(_Widget):
    @staticmethod
    def clipboard():
        return _CLIPBOARD

    @staticmethod
    def instance():
        return None


class _QFileDialog:
    next_path = ""
    callback = None

    @staticmethod
    def getSaveFileName(*args, **kwargs):
        if _QFileDialog.callback is not None:
            _QFileDialog.callback()
        return _QFileDialog.next_path, "JSON (*.json)"


def _install_fake_qt():
    core = types.ModuleType("PySide6.QtCore")
    core.QObject = _QObject
    core.QRunnable = _QRunnable
    core.Qt = _Qt
    core.QThreadPool = _QThreadPool
    core.Signal = _Signal
    widgets = types.ModuleType("PySide6.QtWidgets")
    widgets.QApplication = _QApplication
    widgets.QFileDialog = _QFileDialog
    widgets.QHBoxLayout = _Layout
    widgets.QVBoxLayout = _Layout
    widgets.QLabel = _Widget
    widgets.QLineEdit = _Widget
    widgets.QPlainTextEdit = _Widget
    widgets.QPushButton = _Widget
    widgets.QTreeWidget = _TreeWidget
    widgets.QTreeWidgetItem = _TreeItem
    widgets.QWidget = _Widget
    widgets.QComboBox = _Widget
    widgets.QDialog = _Widget
    widgets.QDoubleSpinBox = _Widget
    widgets.QSlider = _Widget
    widgets.QTableWidget = _Widget
    widgets.QTableWidgetItem = _TreeItem
    package = types.ModuleType("PySide6")
    package.QtCore = core
    package.QtWidgets = widgets
    return {
        "PySide6": package,
        "PySide6.QtCore": core,
        "PySide6.QtWidgets": widgets,
    }


@contextlib.contextmanager
def _panel_module():
    fakes = _install_fake_qt()
    names = [*fakes, "cfdx.case_file_panel", "cfdx.volume_skewness_view"]
    saved = {name: sys.modules.get(name) for name in names}
    sys.modules.update(fakes)
    for name in ("cfdx.case_file_panel", "cfdx.volume_skewness_view"):
        sys.modules.pop(name, None)
    _QThreadPool._instance = None
    _QFileDialog.next_path = ""
    _QFileDialog.callback = None
    _CLIPBOARD.text_value = None
    try:
        yield importlib.import_module("cfdx.case_file_panel")
    finally:
        for name, previous in saved.items():
            if previous is None:
                sys.modules.pop(name, None)
            else:
                sys.modules[name] = previous


def _summary(path: Path, *, signature=None):
    from cfdx.case_inspector import CaseFileSummary, Hdf5DatasetInfo

    if signature is None:
        stat = path.stat()
        signature = (stat.st_dev, stat.st_ino, stat.st_size, stat.st_mtime_ns)
    names = (
        "points",
        "cell_faces",
        "cell_offsets",
        "owner",
        "neighbour",
        "face_vertices",
        "face_offsets",
    )
    return CaseFileSummary(
        path=path,
        format="CFDX",
        schema_version="1",
        is_cfdx=True,
        has_case_config=False,
        has_project_config=False,
        has_mesh=True,
        mesh_counts_complete=True,
        preview_supported=True,
        preview_block_reason=None,
        n_points=4,
        n_faces=1,
        n_cells=1,
        regions=(),
        scalar_fields=(),
        vector_fields=(),
        case_name=None,
        physics=(),
        numerics=(),
        boundaries=(),
        attributes=(),
        datasets=tuple(
            Hdf5DatasetInfo(
                path=f"/{name}",
                shape=(1,),
                dtype="f8",
                size_bytes=8,
                storage_bytes=8,
                chunks=None,
                compression=None,
            )
            for name in names
        ),
        file_signature=signature,
    )


def _find_dataset_item(panel, dataset_path):
    stack = [panel.tree.topLevelItem(i) for i in range(panel.tree.topLevelItemCount())]
    while stack:
        item = stack.pop()
        if item.data(0, _Qt.ItemDataRole.UserRole) == dataset_path:
            return item
        stack.extend(item.child(i) for i in range(item.childCount()))
    raise AssertionError(f"dataset item {dataset_path} not found")


def test_volume_dialog_is_closed_on_reopen_clear_and_new_summary(tmp_path):
    path = tmp_path / "mesh.h5"
    path.write_bytes(b"mesh")
    with _panel_module() as module:
        created = []

        class FakeDialog(_Widget):
            def __init__(self, dialog_path, *, expected_signature=None, parent=None):
                super().__init__(parent)
                self.dialog_path = dialog_path
                created.append(self)

        module.VolumeSkewnessDialog = FakeDialog
        panel = module.CaseFilePanel()
        panel.set_summary(_summary(path))
        panel.open_volume_skewness()
        panel.open_volume_skewness()
        assert len(created) == 2
        assert created[0].closed
        assert created[1].visible

        panel.clear()
        assert created[1].closed
        assert panel._volume_quality_dialog is None

        panel.set_summary(_summary(path))
        panel.open_volume_skewness()
        panel.set_summary(_summary(path))
        assert created[2].closed
        assert panel._volume_quality_dialog is None


def test_volume_dialog_show_failure_leaves_no_stale_reference(tmp_path):
    path = tmp_path / "mesh.h5"
    path.write_bytes(b"mesh")
    with _panel_module() as module:
        created = []

        class FakeDialog(_Widget):
            def __init__(self, *args, **kwargs):
                super().__init__()
                created.append(self)

            def show(self):
                raise RuntimeError("no display")

        module.VolumeSkewnessDialog = FakeDialog
        panel = module.CaseFilePanel()
        panel.set_summary(_summary(path))
        panel.open_volume_skewness()
        assert "Unable to open volume skewness view" in panel.preview.toPlainText()
        assert created[0].closed
        assert panel._volume_quality_dialog is None


def test_export_refuses_to_overwrite_source_or_its_symlink(tmp_path):
    path = tmp_path / "mesh.h5"
    path.write_bytes(b"original mesh bytes")
    summary = _summary(path)
    link = tmp_path / "link.json"
    link.symlink_to(path)
    with _panel_module() as module:
        panel = module.CaseFilePanel()
        panel.set_summary(summary)
        panel._mesh_health_snapshot = SimpleNamespace(
            source_file=str(path),
            file_signature=summary.file_signature,
            to_dict=lambda: {"format": "CFDX-MESH-HEALTH"},
        )
        panel.mesh_health_export.setEnabled(True)
        for destination in (path, link):
            _QFileDialog.next_path = str(destination)
            panel.export_mesh_health()
            assert path.read_bytes() == b"original mesh bytes"
            assert "rejected" in panel.preview.toPlainText()
            assert panel.mesh_health_export.isEnabled()


def test_export_rechecks_source_after_dialog_and_writes_atomically(tmp_path):
    path = tmp_path / "mesh.h5"
    path.write_bytes(b"mesh")
    summary = _summary(path)
    destination = tmp_path / "audit.json"
    destination.write_text("previous\n", encoding="utf-8")
    with _panel_module() as module:
        panel = module.CaseFilePanel()
        panel.set_summary(summary)
        panel._mesh_health_snapshot = SimpleNamespace(
            source_file=str(path),
            file_signature=summary.file_signature,
            to_dict=lambda: {"format": "CFDX-MESH-HEALTH"},
        )
        panel.mesh_health_export.setEnabled(True)

        def mutate_source():
            path.write_bytes(b"mesh changed during dialog")

        _QFileDialog.next_path = str(destination)
        _QFileDialog.callback = mutate_source
        panel.export_mesh_health()
        assert destination.read_text(encoding="utf-8") == "previous\n"
        assert "rejected" in panel.preview.toPlainText()
        assert not panel.mesh_health_export.isEnabled()
        assert sorted(p.name for p in tmp_path.iterdir()) == [
            "audit.json",
            "mesh.h5",
        ]

        # Fresh snapshot for the changed source exports cleanly.
        summary = _summary(path)
        panel.set_summary(summary)
        panel._mesh_health_snapshot = SimpleNamespace(
            source_file=str(path),
            file_signature=summary.file_signature,
            to_dict=lambda: {"format": "CFDX-MESH-HEALTH"},
        )
        panel.mesh_health_export.setEnabled(True)
        _QFileDialog.callback = None
        panel.export_mesh_health()
        assert json.loads(destination.read_text(encoding="utf-8")) == {
            "format": "CFDX-MESH-HEALTH"
        }
        assert "exported" in panel.preview.toPlainText()
        assert sorted(p.name for p in tmp_path.iterdir()) == [
            "audit.json",
            "mesh.h5",
        ]


def test_quality_worker_reports_unexpected_analysis_errors():
    with _panel_module() as module:

        def explode(path, *, expected_signature=None):
            raise IndexError("topology index out of range")

        module.analyze_mesh_health_file = explode
        task = module._QualityTask(7, "mesh.h5", (1, 2, 3, 4))
        emitted = []
        task.signals.ready.connect(lambda *args: emitted.append(args))
        task.run()
        assert emitted == [(7, None, "topology index out of range")]


def test_volume_health_start_failure_restores_button(tmp_path):
    path = tmp_path / "mesh.h5"
    path.write_bytes(b"mesh")
    with _panel_module() as module:

        class FailingPool:
            @staticmethod
            def globalInstance():
                return FailingPool()

            def start(self, task):
                raise RuntimeError("pool unavailable")

        module.QThreadPool = FailingPool
        panel = module.CaseFilePanel()
        panel.set_summary(_summary(path))
        assert panel.volume_health_button.isEnabled()
        panel.compute_volume_health()
        assert panel.volume_health_button.isEnabled()
        assert panel._quality_tasks == {}
        assert "failed" in panel.preview.toPlainText()


def test_set_summary_rejects_non_summary_without_mutating_panel(tmp_path):
    path = tmp_path / "mesh.h5"
    path.write_bytes(b"mesh")
    summary = _summary(path)
    with _panel_module() as module:
        panel = module.CaseFilePanel()
        panel.set_summary(summary)
        status_before = panel.status.text()
        top_before = panel.tree.topLevelItemCount()
        for invalid in (None, object(), "mesh.h5"):
            with pytest.raises(TypeError):
                panel.set_summary(invalid)
            # The panel displays an exact snapshot, not the caller's object.
            assert panel.summary == summary
            assert panel.status.text() == status_before
            assert panel.tree.topLevelItemCount() == top_before


def test_preview_and_statistics_reject_file_changed_since_inspection(tmp_path):
    h5py = pytest.importorskip("h5py")
    from cfdx.case_inspector import inspect_cfdx_file

    path = tmp_path / "case.h5"
    with h5py.File(path, "w") as h5:
        h5.create_dataset("points", data=[1.0])
    summary = inspect_cfdx_file(path)
    with _panel_module() as module:
        panel = module.CaseFilePanel()
        panel.set_summary(summary)
        item = _find_dataset_item(panel, "/points")
        panel._preview_dataset(item, 0)
        assert "first values: 1" in panel.preview.toPlainText()

        with h5py.File(path, "w") as h5:
            h5.create_dataset("points", data=[999.0])
        stat = path.stat()
        os.utime(path, ns=(stat.st_atime_ns, stat.st_mtime_ns + 1_000_000_000))

        panel._preview_dataset(item, 0)
        assert "999" not in panel.preview.toPlainText()
        assert "changed" in panel.preview.toPlainText()

        panel.tree.setCurrentItem(item)
        panel.compute_selected_statistics()
        assert "999" not in panel.preview.toPlainText()
        assert "changed" in panel.preview.toPlainText()


def test_volume_health_ready_rejects_missing_snapshot(tmp_path):
    path = tmp_path / "mesh.h5"
    path.write_bytes(b"mesh")
    with _panel_module() as module:
        panel = module.CaseFilePanel()
        panel.set_summary(_summary(path))
        panel._quality_job_id += 1
        panel._volume_health_ready(panel._quality_job_id, None, None)
        assert "failed" in panel.preview.toPlainText()
        assert not panel.mesh_health_export.isEnabled()
        assert panel.volume_health_button.isEnabled()


def test_non_string_dataset_path_enables_no_actions(tmp_path):
    path = tmp_path / "mesh.h5"
    path.write_bytes(b"mesh")
    with _panel_module() as module:
        panel = module.CaseFilePanel()
        panel.set_summary(_summary(path))
        item = _find_dataset_item(panel, "/points")
        item.setData(0, _Qt.ItemDataRole.UserRole, 123)
        panel.tree.setCurrentItem(item)
        panel._update_selection_actions()
        assert not panel.copy_path_button.isEnabled()
        assert not panel.statistics_button.isEnabled()
        panel.copy_selected_dataset_path()
        assert _CLIPBOARD.text_value is None


def test_panel_fails_closed_on_hostile_summary_and_worker_results(tmp_path):
    import dataclasses

    path = tmp_path / "mesh.h5"
    path.write_bytes(b"mesh")
    summary = _summary(path)

    class LyingInt(int):
        def __le__(self, other):
            return True

        def __ge__(self, other):
            return True

        def __str__(self):
            raise RuntimeError("hostile int")

        __format__ = __str__

    class FlipTuple(tuple):
        def __new__(cls):
            return super().__new__(cls, ("region-a",))

        def __init__(self):
            self.calls = 0

        def __iter__(self):
            self.calls += 1
            if self.calls <= 2:
                return iter(("region-a",))
            raise RuntimeError("flip tuple")

    class RatioInt(int):
        def __truediv__(self, other):
            return 10**400

    class HostilePath(type(path)):
        @property
        def name(self):
            raise RuntimeError("hostile name")

    class HostileFilter(str):
        def strip(self, *args):
            raise RuntimeError("hostile strip")

    with _panel_module() as module:
        panel = module.CaseFilePanel()
        panel.set_summary(summary)
        status_before = panel.status.text()
        top_before = panel.tree.topLevelItemCount()

        invalid = [
            dataclasses.replace(summary, n_faces=LyingInt(10**30)),
            dataclasses.replace(
                summary, regions=tuple(f"region-{i}" for i in range(200_000))
            ),
            dataclasses.replace(
                summary,
                datasets=(
                    dataclasses.replace(
                        summary.datasets[0], shape=(1,) * 5000, dtype="f8" * 100_000
                    ),
                )
                + summary.datasets[1:],
            ),
        ]
        for bad in invalid:
            with pytest.raises(ValueError):
                panel.set_summary(bad)
            # The panel displays an exact snapshot, not the caller's object.
            assert panel.summary == summary
            assert panel.status.text() == status_before
            assert panel.tree.topLevelItemCount() == top_before

        # Lying-but-valid underlying values are snapshot-normalized to
        # exact types instead of poisoning the displayed summary.
        panel.set_summary(
            dataclasses.replace(
                summary,
                path=HostilePath(path),
                n_faces=LyingInt(1),
                regions=FlipTuple(),
            )
        )
        assert isinstance(panel.summary.path, Path)
        assert not isinstance(panel.summary.path, HostilePath)
        assert type(panel.summary.n_faces) is int
        assert panel.summary.regions == ("region-a",)
        assert type(panel.summary.regions) is tuple

        # A lying __truediv__ cannot reach the storage-ratio display:
        # counts are exact before the ratio is computed.
        panel.set_summary(
            dataclasses.replace(
                summary,
                datasets=(
                    dataclasses.replace(summary.datasets[0], storage_bytes=RatioInt(8)),
                )
                + summary.datasets[1:],
            )
        )
        assert panel.summary.datasets[0].storage_bytes == 8
        assert type(panel.summary.datasets[0].storage_bytes) is int

        panel._filter_tree(HostileFilter("points"))

        class HostileSnapshot:
            @property
            def source_file(self):
                raise RuntimeError("hostile source_file")

        class HostileError:
            def __format__(self, spec=""):
                raise RuntimeError("hostile error")

            __str__ = __format__

        panel._quality_job_id += 1
        panel._volume_health_ready(panel._quality_job_id, HostileSnapshot(), None)
        assert "failed" in panel.preview.toPlainText()
        assert not panel.mesh_health_export.isEnabled()

        panel._quality_job_id += 1
        panel._volume_health_ready(panel._quality_job_id, None, HostileError())
        assert "failed" in panel.preview.toPlainText()

        def explode(worker_path, *, expected_signature=None):
            class HostileFailure(Exception):
                def __str__(self):
                    raise RuntimeError("hostile failure text")

            raise HostileFailure()

        module.analyze_mesh_health_file = explode
        task = module._QualityTask(9, path, summary.file_signature)
        emitted = []
        task.signals.ready.connect(lambda *args: emitted.append(args))
        task.run()
        assert emitted[0][0] == 9
        assert emitted[0][1] is None
        assert isinstance(emitted[0][2], str) and emitted[0][2]
