"""Hotspots/industrial/qualification panels: honest state, no stale evidence.

The panels are loaded fresh against small Qt doubles so the tests run
without PySide6 (real Qt coverage stays in CI) and never disturb modules
other tests imported. Worker jobs are queued, never auto-run, so ordering
and stale completions can be exercised deterministically.
"""

from __future__ import annotations

import importlib.util
import inspect
import json
import os
import sys
import types
from pathlib import Path

import pytest
from cfdx.cell_convergence import CellFrame, CellSample, CellTrace
from cfdx.qualification_center import STATUSES


class _BoundSignal:
    def __init__(self, owner):
        self.owner = owner
        self.slots = []

    def connect(self, fn):
        self.slots.append(fn)

    def emit(self, *args):
        if getattr(self.owner, "_blocked", False):
            return
        for fn in list(self.slots):
            parameters = inspect.signature(fn).parameters.values()
            if any(p.kind is inspect.Parameter.VAR_POSITIONAL for p in parameters):
                fn(*args)
            else:
                count = sum(
                    p.kind
                    in (
                        inspect.Parameter.POSITIONAL_ONLY,
                        inspect.Parameter.POSITIONAL_OR_KEYWORD,
                    )
                    for p in parameters
                )
                fn(*args[:count])


class _Signal:
    def __init__(self, *args):
        pass

    def __set_name__(self, owner, name):
        self.name = name

    def __get__(self, obj, objtype=None):
        if obj is None:
            return self
        return obj.__dict__.setdefault("_sig_" + self.name, _BoundSignal(obj))


class _NS:
    def __init__(self, **kw):
        self.__dict__.update(kw)


class _Widget:
    destroyed = _Signal()

    def __init__(self, parent=None):
        self._enabled = True
        self._blocked = False
        self._tooltip = ""

    def setObjectName(self, name):
        self._object_name = name

    def setWordWrap(self, value):
        pass

    def setMaximumHeight(self, value):
        pass

    def setToolTip(self, text):
        self._tooltip = text

    def setEnabled(self, value):
        self._enabled = bool(value)

    def isEnabled(self):
        return self._enabled

    def blockSignals(self, blocked):
        old = self._blocked
        self._blocked = bool(blocked)
        return old

    def signalsBlocked(self):
        return self._blocked


class _Label(_Widget):
    def __init__(self, text="", parent=None):
        super().__init__(parent)
        self._text = text

    def setText(self, text):
        self._text = text

    def text(self):
        return self._text

    def clear(self):
        self._text = ""


class _Button(_Widget):
    clicked = _Signal()

    def __init__(self, text="", parent=None):
        super().__init__(parent)
        self._text = text

    def click(self):
        if self._enabled:
            self.clicked.emit(False)


class _ComboBox(_Widget):
    currentIndexChanged = _Signal()
    currentTextChanged = _Signal()

    def __init__(self, parent=None):
        super().__init__(parent)
        self._items = []
        self._index = -1

    def _set_index(self, index):
        if index != self._index:
            self._index = index
            self.currentIndexChanged.emit(index)

    def addItem(self, text, data=None):
        self._items.append((text, data))
        if self._index < 0:
            self._set_index(0)

    def clear(self):
        self._items = []
        self._set_index(-1)

    def count(self):
        return len(self._items)

    def currentIndex(self):
        return self._index

    def setCurrentIndex(self, index):
        self._set_index(index)

    def currentData(self):
        return self._items[self._index][1] if self._index >= 0 else None

    def findData(self, data):
        return next(
            (i for i, (_text, value) in enumerate(self._items) if value == data), -1
        )


class _TableItem:
    def __init__(self, text=""):
        self._text = text
        self._data = {}
        self._tooltip = ""

    def text(self):
        return self._text

    def setData(self, role, value):
        self._data[role] = value

    def data(self, role):
        return self._data.get(role)

    def setToolTip(self, text):
        self._tooltip = text


class _Header:
    def setStretchLastSection(self, value):
        pass


class _Table(_Widget):
    itemSelectionChanged = _Signal()

    def __init__(self, rows=0, cols=0, parent=None):
        super().__init__(parent)
        self._cols = cols
        self._items = {}
        self._rows = rows
        self._current = -1
        self._sorting = False

    def setHorizontalHeaderLabels(self, labels):
        self._labels = labels

    def setEditTriggers(self, value):
        pass

    def setSelectionBehavior(self, value):
        pass

    def setSelectionMode(self, value):
        pass

    def horizontalHeader(self):
        return _Header()

    def setSortingEnabled(self, value):
        self._sorting = bool(value)

    def isSortingEnabled(self):
        return self._sorting

    def rowCount(self):
        return self._rows

    def setRowCount(self, rows):
        self._rows = rows
        self._items = {k: v for k, v in self._items.items() if k[0] < rows}
        if self._current >= rows:
            self._current = -1
            self.itemSelectionChanged.emit()

    def setItem(self, row, col, item):
        self._items[(row, col)] = item

    def item(self, row, col):
        return self._items.get((row, col))

    def currentRow(self):
        return self._current

    def setCurrentCell(self, row, col):
        self._current = row

    def selectRow(self, row):
        self._current = row
        self.itemSelectionChanged.emit()


class _LineEdit(_Widget):
    textChanged = _Signal()

    def __init__(self, text="", parent=None):
        super().__init__(parent)
        self._text = text

    def text(self):
        return self._text

    def setText(self, text):
        if text != self._text:
            self._text = text
            self.textChanged.emit(text)

    def setPlaceholderText(self, text):
        self._placeholder = text


class _PlainText(_Widget):
    def __init__(self, parent=None):
        super().__init__(parent)
        self._text = ""

    def setReadOnly(self, value):
        pass

    def setPlaceholderText(self, text):
        self._placeholder = text

    def setPlainText(self, text):
        self._text = text

    def toPlainText(self):
        return self._text

    def clear(self):
        self._text = ""


class _SpinBox(_Widget):
    def __init__(self, parent=None):
        super().__init__(parent)
        self._min, self._max, self._value = 0, 99, 0

    def setRange(self, low, high):
        self._min, self._max = low, high
        self.setValue(self._value)

    def setValue(self, value):
        self._value = max(self._min, min(self._max, int(value)))

    def value(self):
        return self._value


class _Layout:
    def __init__(self, parent=None):
        self.rows = []

    def addWidget(self, widget, *args):
        self.rows.append(widget)

    def addLayout(self, layout):
        self.rows.append(layout)

    def addRow(self, *args):
        self.rows.append(args)


class _TabWidget(_Widget):
    def addTab(self, widget, title):
        pass


class _FileDialog:
    next_open = ("", "")
    next_save = ("", "")

    @staticmethod
    def getOpenFileName(*args):
        return _FileDialog.next_open

    @staticmethod
    def getSaveFileName(*args):
        return _FileDialog.next_save


class _Timer(_Widget):
    timeout = _Signal()

    def __init__(self, parent=None):
        super().__init__(parent)
        self.active = False

    def setInterval(self, value):
        self.interval = value

    def start(self):
        self.active = True

    def stop(self):
        self.active = False


class _Pool:
    instance = None

    def __init__(self):
        self.jobs = []

    @classmethod
    def globalInstance(cls):
        if cls.instance is None:
            cls.instance = cls()
        return cls.instance

    def start(self, job):
        self.jobs.append(job)


class _QObject:
    pass


class _QRunnable:
    def setAutoDelete(self, value):
        pass


def _load_panel(name: str):
    """Load a panel module fresh against Qt doubles, restoring sys.modules."""
    _Pool.instance = None
    _FileDialog.next_open = ("", "")
    _FileDialog.next_save = ("", "")
    core = types.ModuleType("PySide6.QtCore")
    core.QObject = _QObject
    core.QRunnable = _QRunnable
    core.QThreadPool = _Pool
    core.QTimer = _Timer
    core.Signal = _Signal
    core.Qt = _NS(ItemDataRole=_NS(UserRole=256))
    widgets = types.ModuleType("PySide6.QtWidgets")
    widgets.QAbstractItemView = _NS(
        EditTrigger=_NS(NoEditTriggers=0),
        SelectionBehavior=_NS(SelectRows=1),
        SelectionMode=_NS(SingleSelection=1),
    )
    widgets.QComboBox = _ComboBox
    widgets.QFileDialog = _FileDialog
    widgets.QFormLayout = _Layout
    widgets.QHBoxLayout = _Layout
    widgets.QLabel = _Label
    widgets.QLineEdit = _LineEdit
    widgets.QPlainTextEdit = _PlainText
    widgets.QPushButton = _Button
    widgets.QSpinBox = _SpinBox
    widgets.QTabWidget = _TabWidget
    widgets.QTableWidget = _Table
    widgets.QTableWidgetItem = _TableItem
    widgets.QVBoxLayout = _Layout
    widgets.QWidget = _Widget
    package = types.ModuleType("PySide6")
    saved = {
        key: sys.modules.get(key)
        for key in ("PySide6", "PySide6.QtCore", "PySide6.QtWidgets")
    }
    sys.modules["PySide6"] = package
    sys.modules["PySide6.QtCore"] = core
    sys.modules["PySide6.QtWidgets"] = widgets
    try:
        path = (
            Path(__file__).resolve().parents[2] / "src/cfdx/python/cfdx" / f"{name}.py"
        )
        spec = importlib.util.spec_from_file_location(
            f"cfdx.{name}_validation_fresh", path
        )
        module = importlib.util.module_from_spec(spec)
        module.__package__ = "cfdx"
        spec.loader.exec_module(module)
    finally:
        for key, value in saved.items():
            if value is None:
                sys.modules.pop(key, None)
            else:
                sys.modules[key] = value
    return module


def _trace(momentum=0.123456789012345, cell_id=3, n_cells=10):
    sample = CellSample(
        cell_id=cell_id,
        center=(momentum, 0.5, -0.25),
        momentum_abs=(momentum, 0.0, 0.0),
        momentum_scaled=momentum,
        mass_imbalance_abs=momentum / 3,
        nondecrease_streak=2,
    )
    frame = CellFrame(
        iteration=7,
        assessed=n_cells,
        nonfinite=0,
        momentum_above_reference=1,
        persistent_momentum_cells=0,
        operator_comparable=True,
        rhs_scale=(1.0, 1.0, 1.0),
        cells=(sample,),
    )
    return CellTrace(
        mesh_source="mesh.h5",
        n_cells=n_cells,
        n_faces=20,
        every=1,
        top_k=1,
        frames=(frame,),
        complete=True,
        accepted_iterations=7,
        sha256="0" * 64,
        file_path="trace.jsonl",
    )


def _hotspots_with_trace(tmp_path):
    module = _load_panel("cell_hotspots_panel")
    panel = module.CellHotspotsPanel()
    source = tmp_path / "cell_convergence.jsonl"
    source.write_text("original trace\n", encoding="utf-8")
    module.read_cell_trace = lambda path: _trace()
    panel.set_source(source)
    _Pool.instance.jobs.pop(0).run()
    return module, panel, source


# ---------------------------------------------------------------- hotspots


def test_hotspots_set_source_validates_before_mutation(tmp_path):
    _module, panel, source = _hotspots_with_trace(tmp_path)
    trace, status = panel.trace, panel.status.text()
    for bad, error in (
        (123, TypeError),
        (b"trace.jsonl", TypeError),
        ("", ValueError),
        ("bad\x00name", ValueError),
        (tmp_path, ValueError),  # existing directory
    ):
        with pytest.raises(error):
            panel.set_source(bad)
        assert panel.source == source
        assert panel.trace is trace
        assert panel.status.text() == status
    with pytest.raises(TypeError):
        panel.set_source(tmp_path / "other.jsonl", automatic="yes")
    assert panel.source == source


def test_hotspots_workers_always_report_and_close_map(tmp_path):
    module = _load_panel("cell_hotspots_panel")
    panel = module.CellHotspotsPanel()
    source = tmp_path / "trace.jsonl"
    source.write_text("x", encoding="utf-8")

    def explode(path):
        raise RuntimeError("reader exploded")

    module.read_cell_trace = explode
    panel.set_source(source)
    _Pool.instance.jobs.pop(0).run()  # must not raise / leave _busy stuck
    assert panel._busy is False
    assert "reader exploded" in panel.status.text()

    closed = []

    class _Diagnostic:
        mesh_source = "mesh.h5"
        n_cells = 10

        def scalar(self, metric, iteration):
            raise KeyError("no such metric")

        def close(self):
            closed.append(True)

    module.CellFieldMap = lambda path: _Diagnostic()
    job = module._MapJob(1, tmp_path / "map.bin", 7, "momentum", "mesh.h5", 10)
    seen = []
    job.events.finished.connect(lambda *args: seen.append(args))
    job.run()
    assert closed == [True]
    assert seen and "no such metric" in seen[0][2]


def test_hotspots_signature_is_captured_before_read(tmp_path):
    module = _load_panel("cell_hotspots_panel")
    panel = module.CellHotspotsPanel()
    source = tmp_path / "trace.jsonl"
    source.write_text("v1", encoding="utf-8")

    def read_and_change(path):
        Path(path).write_text("v2-longer", encoding="utf-8")
        return _trace()

    module.read_cell_trace = read_and_change
    panel.set_source(source)
    _Pool.instance.jobs.pop(0).run()
    assert panel.trace is not None
    panel.refresh()  # file changed during the read: must be re-read
    assert len(_Pool.instance.jobs) == 1


def test_hotspots_rejected_trace_is_not_reparsed_until_it_changes(tmp_path):
    module = _load_panel("cell_hotspots_panel")
    panel = module.CellHotspotsPanel()
    source = tmp_path / "trace.jsonl"
    source.write_text("bad", encoding="utf-8")
    module.read_cell_trace = lambda path: (_ for _ in ()).throw(
        ValueError("invalid record")
    )
    panel.set_source(source)
    _Pool.instance.jobs.pop(0).run()
    assert "invalid record" in panel.status.text()
    panel.refresh()  # unchanged file: no busy reparse loop
    assert _Pool.instance.jobs == []
    panel.refresh(force=True)  # explicit Refresh still retries
    assert len(_Pool.instance.jobs) == 1


def test_hotspots_oversize_and_non_regular_sources_are_honest(tmp_path):
    module = _load_panel("cell_hotspots_panel")
    panel = module.CellHotspotsPanel()
    big = tmp_path / "big.jsonl"
    with big.open("wb") as handle:
        handle.truncate(33 * 1024 * 1024)
    panel.set_source(big)
    assert "exceeds 32 MiB" in panel.status.text()
    panel.status.setText("sentinel")
    panel.refresh()
    # Unchanged oversize trace: no re-read/re-clear, but the honest status
    # is restored instead of leaving a stale transient message.
    assert "exceeds 32 MiB" in panel.status.text()
    assert _Pool.instance.jobs == []

    fifo = tmp_path / "trace.fifo"
    os.mkfifo(fifo)
    panel.set_source(fifo)
    assert _Pool.instance.jobs == []  # never block a worker opening a FIFO
    assert "regular" in panel.status.text()


def test_hotspots_exact_values_and_unknown_metric(tmp_path):
    _module, panel, _source = _hotspots_with_trace(tmp_path)
    assert panel.table.item(0, 1).text() == repr(0.123456789012345)
    assert panel.table.item(0, 4).text() == repr(0.123456789012345)
    emitted = []
    panel.frame_selected.connect(lambda *args: emitted.append(args))
    panel.metric_choice._items[0] = ("Bogus", "bogus")
    panel._show_frame()  # no raw ValueError, no silent fallback to momentum
    assert emitted == []
    assert panel.table.rowCount() == 0
    assert "metric" in panel.status.text().lower()


def test_hotspots_export_refuses_source_and_writes_atomically(tmp_path):
    _module, panel, source = _hotspots_with_trace(tmp_path)
    _FileDialog.next_save = (str(source), "")
    panel._export()
    assert source.read_text(encoding="utf-8") == "original trace\n"
    assert "source" in panel.status.text().lower()

    destination = tmp_path / "report.json"
    destination.write_text("previous", encoding="utf-8")
    _FileDialog.next_save = (str(destination), "")
    panel._export()
    assert json.loads(destination.read_text(encoding="utf-8"))["format"] == (
        "CFDX-CELL-CONVERGENCE"
    )
    assert list(tmp_path.glob("*.tmp")) == []


def test_hotspots_stale_cell_and_map_error_keep_summary(tmp_path):
    _module, panel, _source = _hotspots_with_trace(tmp_path)
    summary = panel.status.text()
    panel._map_finished(panel._map_revision, None, "map corrupt")
    assert summary in panel.status.text()
    assert "map corrupt" in panel.status.text()

    # CellTrace now rejects cell ids outside the mesh at construction;
    # mutate a valid sample to keep testing the panel's stale-cell guard.
    stale = _trace().frames[0].cells[0]
    object.__setattr__(stale, "cell_id", 999)
    panel.table.item(0, 0).setData(0x0100, stale)
    panel.table._current = 0
    panel._select_cell()  # no raw ValueError from observed_history
    assert "999" in panel.history_note.text()


def test_hotspots_stale_read_completion_refreshes_new_source(tmp_path):
    module = _load_panel("cell_hotspots_panel")
    panel = module.CellHotspotsPanel()
    first = tmp_path / "a.jsonl"
    second = tmp_path / "b.jsonl"
    first.write_text("a", encoding="utf-8")
    second.write_text("b", encoding="utf-8")
    module.read_cell_trace = lambda path: _trace()
    panel.set_source(first)
    panel.set_source(second)  # refresh dropped while busy
    _Pool.instance.jobs.pop(0).run()  # stale completion for a.jsonl
    assert [job.path for job in _Pool.instance.jobs] == [second]


def test_hotspots_read_completion_restores_signal_blocking(tmp_path):
    module = _load_panel("cell_hotspots_panel")
    panel = module.CellHotspotsPanel()
    source = tmp_path / "trace.jsonl"
    source.write_text("x", encoding="utf-8")
    module.read_cell_trace = lambda path: _trace()
    panel.frame_choice.blockSignals(True)
    panel.set_source(source)
    _Pool.instance.jobs.pop(0).run()
    assert panel.frame_choice.signalsBlocked() is True


# -------------------------------------------------------------- industrial


def _industrial_compared(tmp_path, cells=10):
    module = _load_panel("industrial_tools_panel")
    panel = module.IndustrialToolsPanel()
    panel.left_file.setText("left.h5")
    panel.right_file.setText("right.h5")
    panel.compare_field.setText("/fields/scalar/p")
    module.compare_scalar_fields = lambda left, right, field: types.SimpleNamespace(
        to_dict=lambda: {"cells": cells}
    )
    panel.compare()
    _Pool.instance.jobs.pop(0).run()
    assert panel.difference_button.isEnabled() is True
    return module, panel


def test_industrial_difference_tracks_compared_inputs(tmp_path):
    _module, panel = _industrial_compared(tmp_path)
    panel.right_file.setText("other.h5")  # uncompared edit
    assert panel.difference_button.isEnabled() is False
    panel.right_file.setText("right.h5")  # back to the compared inputs
    assert panel.difference_button.isEnabled() is True
    emitted = []
    panel.show_difference.connect(lambda *args: emitted.append(args))
    panel.difference_button.click()
    assert emitted == [("left.h5", "right.h5", "/fields/scalar/p")]


def test_industrial_out_of_order_jobs_do_not_overwrite(tmp_path):
    module = _load_panel("industrial_tools_panel")
    panel = module.IndustrialToolsPanel()
    panel.left_file.setText("left.h5")
    panel.right_file.setText("right.h5")
    panel.compare_field.setText("/fields/scalar/p")

    def compare(left, right, field):
        cells = 10 if field.endswith("/p") else 999_999
        return types.SimpleNamespace(to_dict=lambda: {"cells": cells})

    module.compare_scalar_fields = compare
    panel.compare()
    panel.compare_field.setText("/fields/scalar/T")
    panel.compare()
    first, second = _Pool.instance.jobs
    second.run()
    first.run()  # stale completion must be ignored
    assert "999999" in panel.compare_text.toPlainText()
    assert panel.difference_button.isEnabled() is False


def test_industrial_unrelated_work_keeps_difference(tmp_path):
    module, panel = _industrial_compared(tmp_path)
    module.stream_field_statistics = lambda path, field: (_ for _ in ()).throw(
        RuntimeError()
    )
    panel.source_file.setText("field.h5")
    panel.inspect()
    _Pool.instance.jobs.pop(0).run()
    assert "RuntimeError" in panel.stats_text.toPlainText()
    assert panel.difference_button.isEnabled() is True
    _FileDialog.next_open = ("chosen.h5", "")
    panel._choose(panel.source_file)
    assert panel.source_file.text() == "chosen.h5"
    assert panel.difference_button.isEnabled() is True


def test_industrial_malformed_results_are_rejected_not_crashing(tmp_path):
    for payload in ({"cells": "10"}, {"cells": 10, "value": float("nan")}, None):
        module = _load_panel("industrial_tools_panel")
        panel = module.IndustrialToolsPanel()
        panel.left_file.setText("left.h5")
        panel.right_file.setText("right.h5")
        panel.compare_field.setText("/fields/scalar/p")
        module.compare_scalar_fields = lambda left, right, field, payload=payload: (
            types.SimpleNamespace(to_dict=lambda: payload)
        )
        panel.compare()
        job = _Pool.instance.jobs.pop(0)
        # Invoke the GUI-thread completion slot directly: in real Qt it is
        # queued, so an exception there is not caught by the worker job.
        job.events.done.slots[0](payload, None)
        assert "rejected" in panel.compare_text.toPlainText().lower()
        assert panel.difference_button.isEnabled() is False


def test_industrial_empty_inputs_launch_no_job(tmp_path):
    module = _load_panel("industrial_tools_panel")
    panel = module.IndustrialToolsPanel()
    panel.inspect()
    assert "required" in panel.stats_text.toPlainText().lower()
    panel.compare()
    assert "required" in panel.compare_text.toPlainText().lower()
    panel.compare_telemetry()
    assert "required" in panel.telemetry_text.toPlainText().lower()
    panel.left_file.setText("left.h5")
    panel.right_file.setText("right.h5")
    panel.compare_field.setText("relative/field")
    panel.compare()
    assert "/fields/" in panel.compare_text.toPlainText()
    assert _Pool.instance.jobs == []


def test_industrial_volume_partition_validates_before_emitting(tmp_path):
    module = _load_panel("industrial_tools_panel")
    panel = module.IndustrialToolsPanel()
    emitted = []
    panel.volume_partition_requested.connect(lambda *args: emitted.append(args))
    panel.volume_file.setText(str(tmp_path / "missing.h5"))
    panel.request_volume_partition()
    assert emitted == []
    assert "existing" in panel.volume_note.text().lower()

    mesh = tmp_path / "mesh.h5"
    mesh.write_bytes(b"hdf5")
    panel.volume_file.setText(str(mesh))
    panel.volume_scalar.setText("relative")
    panel.request_volume_partition()
    assert emitted == []
    assert "/fields/" in panel.volume_note.text()

    panel.volume_scalar.setText("/fields/scalar/T")
    panel.request_volume_partition()
    assert emitted == [(str(mesh), 0, 128, "/fields/scalar/T")]
    assert panel.volume_note.text().startswith("Requested")


def test_industrial_hostile_inputs_results_and_state_fail_closed(tmp_path):
    class EvilInt(int):
        def __le__(self, other):
            raise RuntimeError("evil comparison")

    class HostileError(Exception):
        def __str__(self):
            raise RuntimeError("evil stringification")

    # Bidi/format or oversized inputs and degenerate field paths launch
    # no job, matching the downstream path/field validators.
    for left, field in (
        ("left\u202e.h5", "/fields/scalar/p"),
        ("x" * 100_000, "/fields/scalar/p"),
        ("left.h5", "/fields//"),
        ("left.h5", "/fields/./p/"),
        ("left.h5", "/fields/scalar/p\u2028evil"),
    ):
        module = _load_panel("industrial_tools_panel")
        panel = module.IndustrialToolsPanel()
        panel.left_file.setText(left)
        panel.right_file.setText("right.h5")
        panel.compare_field.setText(field)
        panel.compare()
        assert _Pool.instance.jobs == []

    # A worker failure whose __str__ raises still completes the job and
    # clears the in-flight state instead of leaking both.
    module = _load_panel("industrial_tools_panel")
    panel = module.IndustrialToolsPanel()
    panel.left_file.setText("left.h5")
    panel.right_file.setText("right.h5")
    panel.compare_field.setText("/fields/scalar/p")

    def boom(left, right, field):
        raise HostileError()

    module.compare_scalar_fields = boom
    panel.compare()
    _Pool.instance.jobs.pop(0).run()
    assert "rejected" in panel.compare_text.toPlainText().lower()
    assert panel._comparison_in_flight is False
    assert panel._jobs == []

    # Error and result display text is bounded and format-free.
    module = _load_panel("industrial_tools_panel")
    panel = module.IndustrialToolsPanel()
    panel.source_file.setText("field.h5")
    module.stream_field_statistics = lambda path, field: (_ for _ in ()).throw(
        RuntimeError("x" * 200_000 + "\u202e")
    )
    panel.inspect()
    _Pool.instance.jobs.pop(0).run()
    shown = panel.stats_text.toPlainText()
    assert len(shown) <= 4_200
    assert "\u202e" not in shown

    module, panel = _industrial_compared(tmp_path)
    module.compare_scalar_fields = lambda left, right, field: types.SimpleNamespace(
        to_dict=lambda: {"cells": 1, "blob": "y" * 200_000}
    )
    panel.compare()
    _Pool.instance.jobs.pop(0).run()
    shown = panel.compare_text.toPlainText()
    assert len(shown) <= 65_700
    assert "truncated" in shown.lower()

    # A deeply nested result is a rejection, not a GUI-slot crash that
    # leaves the comparison marked in flight forever.
    nested = current = {}
    for _ in range(5_000):
        current["a"] = {}
        current = current["a"]
    nested["cells"] = 1
    module.compare_scalar_fields = lambda left, right, field: types.SimpleNamespace(
        to_dict=lambda: nested
    )
    panel.compare()
    _Pool.instance.jobs.pop(0).run()
    assert "rejected" in panel.compare_text.toPlainText().lower()
    assert panel._comparison_in_flight is False

    # Mutated compared state is revalidated with exact types; the
    # difference slot itself enforces the cell bound and in-flight gate.
    module, panel = _industrial_compared(tmp_path)
    emitted = []
    panel.show_difference.connect(lambda *args: emitted.append(args))
    for cells in (True, -5, 999_999):
        panel._compared_cells = cells
        panel._update_difference_button()
        assert panel.difference_button.isEnabled() is False
        panel._emit_difference()
    assert emitted == []
    panel._compared_cells = EvilInt(10)
    panel._update_difference_button()
    assert panel.difference_button.isEnabled() is True
    panel._comparison_in_flight = True
    panel._update_difference_button()
    assert panel.difference_button.isEnabled() is False
    panel._emit_difference()
    assert emitted == []

    # Volume requests reject bidi paths and degenerate fields before
    # emitting; a hostile int subclass spin value is exact-copied.
    module = _load_panel("industrial_tools_panel")
    panel = module.IndustrialToolsPanel()
    emitted = []
    panel.volume_partition_requested.connect(lambda *args: emitted.append(args))
    bidi_mesh = tmp_path / "mesh\u202e.h5"
    bidi_mesh.write_bytes(b"hdf5")
    panel.volume_file.setText(str(bidi_mesh))
    panel.request_volume_partition()
    assert emitted == []
    mesh = tmp_path / "mesh.h5"
    mesh.write_bytes(b"hdf5")
    panel.volume_file.setText(str(mesh))
    panel.volume_scalar.setText("/fields//")
    panel.request_volume_partition()
    assert emitted == []
    panel.volume_scalar.setText("")
    panel.volume_start._value = EvilInt(0)
    panel.request_volume_partition()
    assert emitted == [(str(mesh), 0, 128, None)]
    assert type(emitted[0][1]) is int


# ----------------------------------------------------------- qualification


def _registry_file(path: Path, case_name="NACA0012") -> Path:
    data = {
        "schema_version": "1.0",
        "campaign": "Fixture campaign",
        "status_policy": {status: f"Meaning of {status}" for status in STATUSES},
        "cases": [
            {
                "id": "EXT-NACA0012",
                "domain": "External flow",
                "case": case_name,
                "status": "DIAGNOSTIC",
            },
            {
                "id": "TUR-CHANNEL",
                "domain": "Turbulence",
                "case": "Channel",
                "status": "BLOCKED",
            },
        ],
    }
    path.write_text(json.dumps(data), encoding="utf-8")
    return path


def _evidence_file(path: Path, payload) -> Path:
    text = payload if isinstance(payload, str) else json.dumps(payload)
    path.write_text(text, encoding="utf-8")
    return path


def _valid_evidence():
    return {
        "format": "CFDX-CI-QUALIFICATION-EVIDENCE",
        "schema_version": 1,
        "commit_sha": "a" * 40,
        "cases": [{"case_id": "EXT-NACA0012", "proof_status": "PASS_EVIDENCED"}],
        "physically_evidenced": 1,
        "total": 1,
    }


def _qualification_panel(tmp_path):
    module = _load_panel("qualification_panel")
    module.discover_qualification_registry = lambda: None
    panel = module.QualificationCenterPanel()
    return module, panel


def _proof_for(panel, case_id):
    for row in range(panel.table.rowCount()):
        if panel.table.item(row, 0).text() == case_id:
            return panel.table.item(row, 4).text()
    raise AssertionError(case_id)


def test_qualification_proofs_do_not_carry_to_another_registry(tmp_path):
    _module, panel = _qualification_panel(tmp_path)
    panel.load_registry(_registry_file(tmp_path / "a.json"))
    panel.load_evidence_manifest(
        _evidence_file(tmp_path / "evidence.json", _valid_evidence())
    )
    assert _proof_for(panel, "EXT-NACA0012") == "PASS_EVIDENCED"

    panel.load_registry(_registry_file(tmp_path / "b.json", case_name="Other case"))
    assert _proof_for(panel, "EXT-NACA0012") == "UNVERIFIED"
    assert "cleared" in panel.message.text().lower()

    # Reloading the unchanged registry keeps freshly loaded evidence.
    panel.load_evidence_manifest(
        _evidence_file(tmp_path / "evidence2.json", _valid_evidence())
    )
    panel.reload()
    assert _proof_for(panel, "EXT-NACA0012") == "PASS_EVIDENCED"


def test_qualification_domain_filter_survives_reload(tmp_path):
    _module, panel = _qualification_panel(tmp_path)
    panel.load_registry(_registry_file(tmp_path / "a.json"))
    index = panel.domain_filter.findData("Turbulence")
    panel.domain_filter.setCurrentIndex(index)
    assert panel.table.rowCount() == 1
    panel.reload()
    assert panel.domain_filter.currentData() == "Turbulence"
    assert panel.table.rowCount() == 1
    assert panel.table.item(0, 0).text() == "TUR-CHANNEL"


def test_qualification_malformed_evidence_is_rejected_cleanly(tmp_path):
    _module, panel = _qualification_panel(tmp_path)
    panel.load_registry(_registry_file(tmp_path / "a.json"))
    panel.load_evidence_manifest(
        _evidence_file(tmp_path / "good.json", _valid_evidence())
    )
    bad_payloads = [
        ["not", "an", "object"],
        {**_valid_evidence(), "schema_version": True},
        {
            **_valid_evidence(),
            "cases": [{"case_id": ["EXT-NACA0012"], "proof_status": "PASS_EVIDENCED"}],
        },
        '{"format": "CFDX-CI-QUALIFICATION-EVIDENCE", "format": "x"}',
        '{"format": NaN}',
    ]
    for index, payload in enumerate(bad_payloads):
        with pytest.raises(ValueError):
            panel.load_evidence_manifest(
                _evidence_file(tmp_path / f"bad{index}.json", payload)
            )
        assert _proof_for(panel, "EXT-NACA0012") == "PASS_EVIDENCED"
    with pytest.raises((TypeError, ValueError)):
        panel.load_evidence_manifest(123)
    with pytest.raises((TypeError, ValueError)):
        panel.load_evidence_manifest("")


def test_qualification_refresh_failure_keeps_displayed_state(tmp_path):
    _module, panel = _qualification_panel(tmp_path)
    panel.load_registry(_registry_file(tmp_path / "a.json"))
    assert panel.table.rowCount() == 2
    panel.domain_filter._items[0] = ("All domains", 123)  # tampered filter data
    panel.refresh()  # no raw TypeError, previous rows retained
    assert panel.table.rowCount() == 2
    assert panel.table.isSortingEnabled() is True
    assert panel.message.text() != ""


def test_qualification_empty_panel_and_load_messages_are_honest(tmp_path):
    _module, panel = _qualification_panel(tmp_path)
    panel.search.setText("naca")
    assert panel.table.isSortingEnabled() is True
    assert "0 cases" in panel.summary.text()
    panel._try_load(tmp_path / "missing.json")
    assert "previous" not in panel.message.text().lower()
    panel.table.setRowCount(1)
    item = _TableItem("EXT-NACA0012")
    item.setData(256, 123)
    panel.table.setItem(0, 0, item)
    panel.table._current = 0
    assert panel.selected_case_id() is None


def test_qualification_panel_rejects_forged_evidence_and_tampered_state(tmp_path):
    _module, panel = _qualification_panel(tmp_path)
    panel.load_registry(_registry_file(tmp_path / "a.json"))
    panel.load_evidence_manifest(
        _evidence_file(tmp_path / "good.json", _valid_evidence())
    )
    assert _proof_for(panel, "EXT-NACA0012") == "PASS_EVIDENCED"

    # The producer emits exact counts and a fixed schema: a manifest whose
    # counters, keys or declared status disagree with its own cases (or
    # with the registry) must not be displayed as CI proof.
    forged = [
        {**_valid_evidence(), "physically_evidenced": 99, "total": 99},
        {**_valid_evidence(), "physically_evidenced": 0},
        {
            key: value
            for key, value in _valid_evidence().items()
            if key not in ("physically_evidenced", "total")
        },
        {**_valid_evidence(), "surprise": 1},
        {
            **_valid_evidence(),
            "cases": [
                {
                    "case_id": "EXT-NACA0012",
                    "proof_status": "PASS_EVIDENCED",
                    "surprise": 1,
                }
            ],
        },
        {
            **_valid_evidence(),
            "cases": [
                {
                    "case_id": "EXT-NACA0012",
                    "declared_status": "PASS",
                    "proof_status": "PASS_EVIDENCED",
                }
            ],
        },
        {
            **_valid_evidence(),
            "cases": [
                {
                    "case_id": "EXT-NACA0012",
                    "proof_status": "PASS_EVIDENCED",
                    "evidence_sha256": "not-a-hash",
                }
            ],
        },
        "[" * 20000 + "]" * 20000,
    ]
    for index, payload in enumerate(forged):
        with pytest.raises(ValueError):
            panel.load_evidence_manifest(
                _evidence_file(tmp_path / f"forged{index}.json", payload)
            )
        assert _proof_for(panel, "EXT-NACA0012") == "PASS_EVIDENCED"

    class _EvilStr(str):
        def strip(self):
            raise RuntimeError("boom strip")

        def __contains__(self, item):
            raise RuntimeError("boom contains")

    class _EvilPath(os.PathLike):
        def __fspath__(self):
            raise RuntimeError("boom fspath")

    with pytest.raises((TypeError, ValueError)):
        panel.load_evidence_manifest(_EvilPath())
    # A hostile str subclass is judged by its exact text, never its methods.
    panel.load_evidence_manifest(_EvilStr(str(tmp_path / "good.json")))
    assert _proof_for(panel, "EXT-NACA0012") == "PASS_EVIDENCED"

    # Tampered proof state must not be rendered as evidence, nor crash the
    # refresh slot: previous rows stay, with an explanatory message.
    for proofs, commit in [
        ({"EXT-NACA0012": "PASS_EVIDENCED\nFORGED"}, "a" * 40),
        ({"EXT-NACA0012": 123}, "a" * 40),
        ("not-a-dict", "a" * 40),
        ({"EXT-NACA0012": "PASS_EVIDENCED"}, "abc\nFORGED"),
        ({"UNKNOWN-CASE": "PASS_EVIDENCED"}, "a" * 40),
    ]:
        panel._proofs = proofs
        panel._proof_commit = commit
        panel.refresh()
        assert panel.table.rowCount() == 2
        assert _proof_for(panel, "EXT-NACA0012") == "PASS_EVIDENCED"
        assert panel.table.isSortingEnabled() is True
        assert panel.message.text() != ""

    # A tampered registry object likewise fails closed on refresh/reload.
    panel._proofs = {"EXT-NACA0012": "PASS_EVIDENCED"}
    panel._proof_commit = "a" * 40
    panel.registry = object()
    panel.refresh()
    assert panel.table.rowCount() == 2
    assert panel.message.text() != ""
    panel.reload()  # no raw AttributeError
    assert panel.message.text() != ""

    # Details come from the validated registry, not the visible-case cache.
    _module2, panel2 = _qualification_panel(tmp_path)
    panel2.load_registry(_registry_file(tmp_path / "b.json"))
    panel2._visible_cases = {"EXT-NACA0012": object()}
    panel2.table.setCurrentCell(0, 0)
    panel2._show_details()
    assert "EXT-NACA0012" in panel2.details.toPlainText()
    assert "NOT CURRENT-HEAD CERTIFIED" in panel2.details.toPlainText()

    # A registry filename with a newline must not forge a second label line,
    # and a hostile str subclass in the table data is exactified.
    panel2.load_registry(_registry_file(tmp_path / "a\nFORGED.json"))
    assert "\n" not in panel2.path_label.text()
    item = panel2.table.item(0, 0)
    item.setData(256, _EvilStr(item.text()))
    panel2.table.setCurrentCell(0, 0)
    selected = panel2.selected_case_id()
    assert type(selected) is str
