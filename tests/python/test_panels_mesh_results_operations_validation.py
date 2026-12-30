"""Mesh/results/operations panels: honest state, validated before mutation.

The panels are loaded fresh against small Qt doubles so the tests run
without PySide6 (real Qt coverage stays in CI) and never disturb modules
other tests imported.
"""

from __future__ import annotations

import importlib.util
import json
import sys
import types
from pathlib import Path

import pytest
from cfdx.mesh_model import MeshCatalog, MeshPatch, MeshRegion
from cfdx.results_series import ResultFrame, ResultSeries


class _BoundSignal:
    def __init__(self):
        self.slots = []

    def connect(self, fn):
        self.slots.append(fn)

    def emit(self, *args):
        for fn in list(self.slots):
            fn(*args)


class _Signal:
    def __init__(self, *args):
        pass

    def __set_name__(self, owner, name):
        self.name = name

    def __get__(self, obj, objtype=None):
        if obj is None:
            return self
        return obj.__dict__.setdefault("_sig_" + self.name, _BoundSignal())


class _NS:
    def __init__(self, **kw):
        self.__dict__.update(kw)


_Qt = _NS(
    ItemDataRole=_NS(UserRole=256),
    Orientation=_NS(Horizontal=1),
    TextInteractionFlag=_NS(TextSelectableByMouse=1),
    ItemFlag=_NS(ItemIsSelectable=1, ItemIsEnabled=2),
)


class _Widget:
    def __init__(self, parent=None):
        self._enabled = True

    def setObjectName(self, name):
        self._object_name = name

    def setProperty(self, key, value):
        pass

    def setWordWrap(self, value):
        pass

    def setToolTip(self, text):
        self._tooltip = text

    def setEnabled(self, value):
        self._enabled = bool(value)

    def isEnabled(self):
        return self._enabled

    def setMinimumHeight(self, value):
        pass

    def setTextInteractionFlags(self, value):
        pass


class _Label(_Widget):
    def __init__(self, text="", parent=None):
        super().__init__(parent)
        self._text = text

    def setText(self, text):
        self._text = text

    def text(self):
        return self._text


class _Layout:
    def __init__(self, parent=None):
        pass

    def addWidget(self, widget, *args):
        pass

    def addLayout(self, layout, *args):
        pass

    def setContentsMargins(self, *args):
        pass

    def setSpacing(self, value):
        pass


class _Button(_Widget):
    clicked = _Signal()

    def __init__(self, text="", parent=None):
        super().__init__(parent)
        self._text = text

    def setText(self, text):
        self._text = text

    def text(self):
        return self._text


class _ComboBox(_Widget):
    currentTextChanged = _Signal()

    def __init__(self, parent=None):
        super().__init__(parent)
        self._items = []
        self._index = -1
        self._blocked = False

    def blockSignals(self, blocked):
        old, self._blocked = self._blocked, bool(blocked)
        return old

    def _emit(self):
        if not self._blocked:
            self.currentTextChanged.emit(self.currentText())

    def addItems(self, items):
        self._items.extend(items)
        if self._index < 0 and self._items:
            self._index = 0
            self._emit()

    def clear(self):
        self._items, self._index = [], -1
        self._emit()

    def count(self):
        return len(self._items)

    def currentText(self):
        return self._items[self._index] if 0 <= self._index < len(self._items) else ""

    def setCurrentIndex(self, index):
        if index != self._index and -1 <= index < len(self._items):
            self._index = index
            self._emit()

    def setCurrentText(self, text):
        if text in self._items:
            self.setCurrentIndex(self._items.index(text))


class _Slider(_Widget):
    valueChanged = _Signal()

    def __init__(self, parent=None):
        super().__init__(parent)
        self._min = self._max = self._value = 0
        self._blocked = False

    def setOrientation(self, orientation):
        pass

    def blockSignals(self, blocked):
        old, self._blocked = self._blocked, bool(blocked)
        return old

    def setRange(self, low, high):
        self._min, self._max = low, high
        self.setValue(self._value)

    def setValue(self, value):
        value = max(self._min, min(self._max, value))
        if value != self._value:
            self._value = value
            if not self._blocked:
                self.valueChanged.emit(value)

    def value(self):
        return self._value

    def maximum(self):
        return self._max


class _Timer:
    timeout = _Signal()

    def __init__(self, parent=None):
        self._active = False
        self.interval = None

    def start(self, ms):
        self._active, self.interval = True, ms

    def stop(self):
        self._active = False

    def isActive(self):
        return self._active


class _TreeItem:
    class ChildIndicatorPolicy:
        ShowIndicator = 1

    def __init__(self, parent, labels):
        self._labels = list(labels)
        self._data = {}
        self._children = []
        self._expanded = False
        self._parent = None
        self._tree = None
        if isinstance(parent, _TreeWidget):
            self._tree = parent
            parent._top.append(self)
        elif isinstance(parent, _TreeItem):
            self._parent, self._tree = parent, parent._tree
            parent._children.append(self)

    def setData(self, column, role, value):
        self._data[(column, role)] = value

    def data(self, column, role):
        return self._data.get((column, role))

    def text(self, column):
        return self._labels[column]

    def childCount(self):
        return len(self._children)

    def child(self, index):
        return self._children[index]

    def parent(self):
        return self._parent

    def removeChild(self, item):
        self._children.remove(item)
        item._parent = None

    def setChildIndicatorPolicy(self, policy):
        pass

    def setExpanded(self, value):
        if value and not self._expanded:
            self._expanded = True
            if self._tree is not None:
                self._tree.itemExpanded.emit(self)
        elif not value:
            self._expanded = False


class _TreeWidget(_Widget):
    itemSelectionChanged = _Signal()
    itemExpanded = _Signal()

    def __init__(self, parent=None):
        super().__init__(parent)
        self._top = []
        self._current = None
        self._blocked = False

    def setHeaderLabel(self, text):
        pass

    def clear(self):
        self._top, self._current = [], None

    def topLevelItemCount(self):
        return len(self._top)

    def topLevelItem(self, index):
        return self._top[index]

    def blockSignals(self, blocked):
        old, self._blocked = self._blocked, bool(blocked)
        return old

    def setCurrentItem(self, item):
        self._current = item
        if not self._blocked:
            self.itemSelectionChanged.emit()

    def currentItem(self):
        return self._current

    def selectedItems(self):
        return [self._current] if self._current is not None else []

    def scrollToItem(self, item):
        pass


class _ListItem:
    def __init__(self, text=""):
        self._text = text
        self._data = {}
        self._flags = 3

    def setToolTip(self, text):
        pass

    def setData(self, role, value):
        self._data[role] = value

    def data(self, role):
        return self._data.get(role)

    def setForeground(self, brush):
        pass

    def flags(self):
        return self._flags

    def setFlags(self, flags):
        self._flags = flags

    def text(self):
        return self._text


class _ListWidget(_Widget):
    itemDoubleClicked = _Signal()

    def __init__(self, parent=None):
        super().__init__(parent)
        self._items = []
        self._row = -1

    def setSelectionMode(self, mode):
        pass

    def clear(self):
        self._items, self._row = [], -1

    def addItem(self, item):
        self._items.append(item)

    def count(self):
        return len(self._items)

    def currentItem(self):
        return self._items[self._row] if 0 <= self._row < len(self._items) else None

    def currentRow(self):
        return self._row

    def setCurrentRow(self, row):
        self._row = row

    def setCurrentItem(self, item):
        self._row = self._items.index(item)


class _FileDialog:
    result = ("", "")

    @staticmethod
    def getSaveFileName(*args, **kwargs):
        return _FileDialog.result


def _load_panels():
    core = types.ModuleType("PySide6.QtCore")
    core.Qt, core.Signal, core.QTimer = _Qt, _Signal, _Timer
    widgets = types.ModuleType("PySide6.QtWidgets")
    for name, cls in {
        "QLabel": _Label,
        "QTreeWidget": _TreeWidget,
        "QTreeWidgetItem": _TreeItem,
        "QVBoxLayout": _Layout,
        "QHBoxLayout": _Layout,
        "QGridLayout": _Layout,
        "QWidget": _Widget,
        "QComboBox": _ComboBox,
        "QPushButton": _Button,
        "QSlider": _Slider,
        "QAbstractItemView": _NS(SelectionMode=_NS(SingleSelection=1)),
        "QFileDialog": _FileDialog,
        "QFrame": _Widget,
        "QListWidget": _ListWidget,
        "QListWidgetItem": _ListItem,
    }.items():
        setattr(widgets, name, cls)
    gui = types.ModuleType("PySide6.QtGui")
    gui.QBrush = lambda color: color
    gui.QColor = lambda color: color
    package = types.ModuleType("PySide6")
    fakes = {
        "PySide6": package,
        "PySide6.QtCore": core,
        "PySide6.QtWidgets": widgets,
        "PySide6.QtGui": gui,
    }
    saved = {name: sys.modules.get(name) for name in fakes}
    sys.modules.update(fakes)
    try:
        import cfdx

        root = Path(cfdx.__file__).parent
        loaded = {}
        for name in (
            "mesh_browser_panel",
            "results_series_panel",
            "operations_overview_panel",
        ):
            spec = importlib.util.spec_from_file_location(
                f"cfdx._panel_double_{name}", root / f"{name}.py"
            )
            module = importlib.util.module_from_spec(spec)
            spec.loader.exec_module(module)
            loaded[name] = module
        return loaded
    finally:
        for name, previous in saved.items():
            if previous is None:
                sys.modules.pop(name, None)
            else:
                sys.modules[name] = previous


@pytest.fixture(scope="module")
def panels():
    return _load_panels()


def _series():
    return ResultSeries(
        (
            ResultFrame(
                Path("step_0.vtu"),
                0,
                0.123456789012345,
                True,
                ("U", "p"),
                7,
                "metadata",
            ),
            ResultFrame(Path("step_1.vtu"), 1, 1.0, True, ("U", "p"), 8, "metadata"),
        )
    )


def test_mesh_catalog_validated_before_mutation(panels):
    panel = panels["mesh_browser_panel"].MeshBrowserPanel()
    good = MeshCatalog(16, 19, 5, (MeshPatch(0, "inlet", "inlet", 2),))
    panel.set_catalog(good)
    ghost = MeshRegion(
        "fluid", 8, 19, 3, (MeshPatch(0, "ghost", "wall", 1, "fluid"),), ()
    )
    bad_catalogs = [
        None,
        MeshCatalog(-1, 19, 5, ()),
        MeshCatalog(16, 19, 5, (MeshPatch(0, "inlet", "inlet", -1),)),
        MeshCatalog(16, 19, 5, (MeshPatch(0, "a/b", "wall", 1),)),
        MeshCatalog(
            16,
            19,
            5,
            (MeshPatch(0, "inlet", "inlet", 2), MeshPatch(1, "inlet", "wall", 1)),
        ),
        MeshCatalog(16, 19, 5, (MeshPatch(0, "inlet", "inlet", 2),), (ghost,)),
    ]
    for bad in bad_catalogs:
        with pytest.raises((TypeError, ValueError)):
            panel.set_catalog(bad)
        assert panel.catalog is good
        assert panel.patches.topLevelItemCount() == 1
        assert panel.status.text() == "5 cells / 19 faces / 16 points"


def test_mesh_paging_placeholder_selection_and_tampered_cursor(panels):
    panel = panels["mesh_browser_panel"].MeshBrowserPanel()
    patch = MeshPatch(0, "wall", "wall", 600)
    panel.set_catalog(MeshCatalog(1, 600, 1, (patch,)))
    item = panel.patches.topLevelItem(0)
    item.setExpanded(True)
    assert item.childCount() == 251
    more = item.child(250)
    panel.patches.setCurrentItem(more)
    more.setExpanded(True)
    assert item.childCount() == 501
    assert panel.patches.currentItem() is item
    # A tampered paging cursor must not delete the placeholder row.
    more = item.child(500)
    more.setData(0, 258, True)
    more.setExpanded(True)
    assert item.childCount() == 501
    assert item.child(500) is more


def test_results_series_honest_state_and_no_load_emission(panels):
    panel = panels["results_series_panel"].ResultsSeriesPanel()
    frames, fields = [], []
    panel.frame_changed.connect(frames.append)
    panel.field_changed.connect(fields.append)
    panel.set_series(_series())
    assert "t=0.123456789012345" in panel.status.text()
    panel.field.setCurrentText("p")
    panel.slider.setValue(1)
    assert fields == ["p"] and len(frames) == 1
    # Reloading emits neither frame nor field, and keeps the chosen field.
    panel.set_series(_series())
    assert len(frames) == 1 and fields == ["p"]
    assert panel.field.currentText() == "p"
    assert panel.slider.value() == 0
    panel.set_series(ResultSeries(()))
    assert panel.status.text() == "No result frames loaded"
    assert not panel.play.isEnabled() and not panel.slider.isEnabled()


def test_results_invalid_series_and_checkpoint_preserve_state(panels):
    panel = panels["results_series_panel"].ResultsSeriesPanel()
    panel.set_series(_series())
    status = panel.status.text()
    # An infinite time is rejected at ResultFrame construction, so tamper
    # past the frozen contract to keep exercising the panel's own guard.
    bad_frame = ResultFrame(Path("x.vtu"), 0, 1.0, True, ("U",), None, "metadata")
    object.__setattr__(bad_frame, "time", float("inf"))
    bad = ResultSeries((bad_frame,))
    for invalid in (None, bad):
        with pytest.raises((TypeError, ValueError)):
            panel.set_series(invalid)
        assert panel.status.text() == status
    panel._toggle()
    assert panel.timer.isActive()
    panel.set_checkpoint_fields(["U", "p"], 3, 0.5, "ckpt.dat")
    assert not panel.timer.isActive() and panel.play.text() == "Play"
    assert not panel.play.isEnabled() and not panel.slider.isEnabled()
    panel.field.setCurrentText("p")
    assert panel.status.text() == "Checkpoint — iteration=3, t=0.5 — ckpt.dat"
    with pytest.raises((TypeError, ValueError)):
        panel.set_checkpoint_fields(["U", "U"], -1, float("nan"), "a\nb")
    assert panel.status.text() == "Checkpoint — iteration=3, t=0.5 — ckpt.dat"
    assert panel.field.currentText() == "p"


def test_results_single_frame_series_stops_playback(panels):
    panel = panels["results_series_panel"].ResultsSeriesPanel()
    panel.set_series(_series())
    panel._toggle()
    assert panel.timer.isActive() and panel.play.text() == "Pause"
    # A single frame is not playable (same invariant as a checkpoint):
    # loading one must stop playback instead of leaving a live timer
    # behind a disabled Pause button.
    single = ResultSeries((_series().frames[0],))
    panel.set_series(single)
    assert not panel.timer.isActive()
    assert panel.play.text() == "Play"
    assert not panel.play.isEnabled()
    # Toggling directly must not start playback on a single frame either.
    panel._toggle()
    assert not panel.timer.isActive()
    assert panel.play.text() == "Play"


def test_results_speed_change_restarts_playback_timer(panels):
    panel = panels["results_series_panel"].ResultsSeriesPanel()
    panel.set_series(_series())
    panel._toggle()
    assert panel.timer.interval == 1000  # 0.5x default shown by the combo
    panel.speed.setCurrentText("4x")
    assert panel.timer.interval == 125


def test_operations_theme_validated_before_storing(panels):
    panel = panels["operations_overview_panel"].OperationsOverviewPanel()
    assert not panel.navigate_button.isEnabled()
    with pytest.raises(ValueError, match="unsupported CFDX theme"):
        panel.apply_theme("bogus")
    assert panel._theme == "black"
    from cfdx import CFDXSession
    from cfdx.application import Application

    panel.update_state(Application(CFDXSession()).state)
    assert panel.snapshot is not None
    assert panel.findings.count() > 0
    assert panel.navigate_button.isEnabled()
    assert "time 0.0" in panel.detail.text()
    with pytest.raises(ValueError, match="unsupported CFDX theme"):
        panel.apply_theme(None)
    assert panel._theme == "black"
    assert panel.findings.count() > 0


def test_operations_export_rejects_directory_and_missing_folder(panels, tmp_path):
    panel = panels["operations_overview_panel"].OperationsOverviewPanel()
    from cfdx import CFDXSession
    from cfdx.application import Application

    panel.update_state(Application(CFDXSession()).state)
    _FileDialog.result = (str(tmp_path), "")
    panel._export_snapshot()
    assert "is a directory" in panel.info_label.text()
    _FileDialog.result = (str(tmp_path / "missing" / "out.json"), "")
    panel._export_snapshot()
    assert "folder does not exist" in panel.info_label.text()
    dest = tmp_path / "overview.json"
    _FileDialog.result = (str(dest), "")
    panel._export_snapshot()
    assert json.loads(dest.read_text(encoding="utf-8"))["schema_version"] == 1
    assert "Snapshot exported" in panel.info_label.text()


def test_operations_tampered_snapshot_never_rendered_or_exported(panels, tmp_path):
    panel = panels["operations_overview_panel"].OperationsOverviewPanel()
    from cfdx.operations_overview import OverviewFinding

    from cfdx import CFDXSession
    from cfdx.application import Application

    panel.update_state(Application(CFDXSession()).state)
    rows = panel.findings.count()
    assert rows > 0

    class _EvilRepr:
        def __repr__(self):
            raise RuntimeError("repr boom")

    finding = panel.snapshot.findings[0]
    original_level = finding.level
    for level in (["error"], _EvilRepr()):
        object.__setattr__(finding, "level", level)
        with pytest.raises(ValueError, match="invalid operations overview snapshot"):
            panel.apply_theme("light")
        # Neither the theme nor the rendered rows moved.
        assert panel._theme == "black"
        assert panel.findings.count() == rows
    object.__setattr__(finding, "level", original_level)

    # A generator of findings must not render as "no pending actions".
    object.__setattr__(
        panel.snapshot, "findings", (item for item in panel.snapshot.findings)
    )
    with pytest.raises(ValueError, match="invalid operations overview snapshot"):
        panel.apply_theme("light")
    assert panel.findings.count() == rows

    # Findings route only to workspaces the overview model accepts.
    routed = OverviewFinding("k", "t", "d", "action", "setup")
    object.__setattr__(routed, "workspace", "analyze")
    object.__setattr__(panel.snapshot, "findings", (routed,))
    with pytest.raises(ValueError, match="invalid operations overview snapshot"):
        panel.apply_theme("light")
    assert panel.findings.count() == rows

    # A forged converged verdict without signatures is not exportable
    # evidence, and no file is created for it.
    panel.update_state(Application(CFDXSession()).state)
    object.__setattr__(panel.snapshot, "solver_evidence", "converged")
    object.__setattr__(panel.snapshot, "solver_evidence_sha256", None)
    dest = tmp_path / "forged.json"
    _FileDialog.result = (str(dest), "")
    panel._export_snapshot()
    assert not dest.exists()
    assert "invalid operations overview snapshot" in panel.info_label.text()


def test_operations_navigation_and_export_display_fail_closed(panels, tmp_path):
    panel = panels["operations_overview_panel"].OperationsOverviewPanel()
    from cfdx import CFDXSession
    from cfdx.application import Application

    panel.update_state(Application(CFDXSession()).state)
    emitted = []
    panel.workspace_requested.connect(emitted.append)

    class _EvilHash(str):
        def __hash__(self):
            raise RuntimeError("hash boom")

    item = panel.findings.currentItem()
    for data in (["setup"], _EvilHash("setup"), "analyze", None):
        item.setData(256, data)
        panel._navigate_item(item)  # ignored, never a raw slot crash
    assert emitted == []
    item.setData(256, "setup")
    panel._navigate_item(item)
    assert emitted == ["setup"]

    # A filename carrying a newline/bidi control cannot forge a second
    # status line in the info label.
    dest = tmp_path / "x\nConverged (solver) \u202eevil.json"
    _FileDialog.result = (str(dest), "")
    panel._export_snapshot()
    assert dest.exists()
    assert "\n" not in panel.info_label.text()
    assert "\u202e" not in panel.info_label.text()
    assert "Snapshot exported" in panel.info_label.text()
