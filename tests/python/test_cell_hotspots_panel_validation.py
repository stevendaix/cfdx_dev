"""Deterministic contracts for the cell-hotspots panel (fresh Qt doubles).

The real Qt signal/worker handoff is covered by test_cell_hotspots_gui.py
when PySide6 is installed. Here a manual thread pool and synchronous signal
doubles make refresh races, worker failures and export aliasing observable
without a display.
"""

from __future__ import annotations

import importlib
import os
import sys
import types
from pathlib import Path

import pytest
from cfdx.cell_convergence import CellConvergenceError


class _BoundSignal:
    def __init__(self):
        self._slots = []

    def connect(self, slot):
        self._slots.append(slot)

    def emit(self, *args):
        for slot in list(self._slots):
            slot(*args)


class _Signal:
    def __init__(self, *types_):
        self._types = types_

    def __get__(self, obj, objtype=None):
        if obj is None:
            return self
        bound = obj.__dict__.setdefault("_bound_signals", {})
        return bound.setdefault(id(self), _BoundSignal())


class _Widget:
    def __init__(self, parent=None):
        self._parent = parent
        self._enabled = True
        self._object_name = ""

    def setObjectName(self, name):
        self._object_name = name

    def setWordWrap(self, _flag):
        pass

    def setMaximumHeight(self, _height):
        pass

    def setEnabled(self, flag):
        self._enabled = bool(flag)

    def isEnabled(self):
        return self._enabled

    def close(self):
        pass


class _Label(_Widget):
    def __init__(self, text="", parent=None):
        super().__init__(parent)
        self._text = text

    def setText(self, text):
        self._text = text

    def text(self):
        return self._text


class _PushButton(_Widget):
    clicked = _Signal(bool)

    def __init__(self, text="", parent=None):
        super().__init__(parent)
        self._text = text


class _ComboBox(_Widget):
    currentIndexChanged = _Signal(int)

    def __init__(self, parent=None):
        super().__init__(parent)
        self._items = []
        self._index = -1
        self._blocked = False

    def addItem(self, text, data=None):
        self._items.append((text, data))
        self._index = max(self._index, 0)

    def clear(self):
        was = self._index
        self._items = []
        self._index = -1
        if was != -1 and not self._blocked:
            self.currentIndexChanged.emit(-1)

    def count(self):
        return len(self._items)

    def currentIndex(self):
        return self._index

    def currentData(self):
        if 0 <= self._index < len(self._items):
            return self._items[self._index][1]
        return None

    def setCurrentIndex(self, index):
        if index != self._index:
            self._index = index
            if not self._blocked:
                self.currentIndexChanged.emit(index)

    def findData(self, data):
        for index, (_text, value) in enumerate(self._items):
            if value == data:
                return index
        return -1

    def blockSignals(self, flag):
        was = self._blocked
        self._blocked = bool(flag)
        return was


class _Header:
    def setStretchLastSection(self, _flag):
        pass


class _TableItem:
    def __init__(self, text=""):
        self._text = text
        self._data = {}

    def text(self):
        return self._text

    def setData(self, role, value):
        self._data[role] = value

    def data(self, role):
        return self._data.get(role)


class _TableWidget(_Widget):
    itemSelectionChanged = _Signal()

    def __init__(self, rows=0, cols=0, parent=None):
        super().__init__(parent)
        self._cols = cols
        self._rows = [[None] * cols for _ in range(rows)]
        self._current_row = -1

    def setHorizontalHeaderLabels(self, _labels):
        pass

    def setEditTriggers(self, _triggers):
        pass

    def setSelectionBehavior(self, _behavior):
        pass

    def horizontalHeader(self):
        return _Header()

    def setRowCount(self, count):
        if count < len(self._rows):
            self._rows = self._rows[:count]
        else:
            self._rows.extend(
                [None] * self._cols for _ in range(count - len(self._rows))
            )
        if self._current_row >= count:
            self._current_row = -1
            self.itemSelectionChanged.emit()

    def rowCount(self):
        return len(self._rows)

    def setItem(self, row, col, item):
        self._rows[row][col] = item

    def item(self, row, col):
        if 0 <= row < len(self._rows):
            return self._rows[row][col]
        return None

    def currentRow(self):
        return self._current_row

    def selectRow(self, row):
        self._current_row = row
        self.itemSelectionChanged.emit()

    def clearSelection(self):
        self._current_row = -1
        self.itemSelectionChanged.emit()


class _Layout:
    def __init__(self, parent=None):
        self.widgets = []

    def addWidget(self, widget):
        self.widgets.append(widget)

    def addLayout(self, layout):
        self.widgets.append(layout)


class _FileDialog:
    open_result = ("", "")
    save_result = ("", "")

    @staticmethod
    def getOpenFileName(*_args):
        return _FileDialog.open_result

    @staticmethod
    def getSaveFileName(*_args):
        return _FileDialog.save_result


class _AbstractItemView:
    class EditTrigger:
        NoEditTriggers = 0

    class SelectionBehavior:
        SelectRows = 1


class _Timer(_Widget):
    timeout = _Signal()

    def __init__(self, parent=None):
        super().__init__(parent)
        self._active = False

    def setInterval(self, _ms):
        pass

    def start(self):
        self._active = True

    def stop(self):
        self._active = False

    def isActive(self):
        return self._active


class _ThreadPool:
    _instance = None

    def __init__(self):
        self.jobs = []

    @classmethod
    def globalInstance(cls):
        if cls._instance is None:
            cls._instance = cls()
        return cls._instance

    def start(self, job):
        self.jobs.append(job)


class _QObject:
    pass


class _QRunnable:
    pass


@pytest.fixture(scope="module")
def panel_module():
    core = types.ModuleType("PySide6.QtCore")
    core.QObject = _QObject
    core.QRunnable = _QRunnable
    core.QThreadPool = _ThreadPool
    core.QTimer = _Timer
    core.Signal = _Signal
    widgets = types.ModuleType("PySide6.QtWidgets")
    widgets.QAbstractItemView = _AbstractItemView
    widgets.QComboBox = _ComboBox
    widgets.QFileDialog = _FileDialog
    widgets.QHBoxLayout = _Layout
    widgets.QLabel = _Label
    widgets.QPushButton = _PushButton
    widgets.QTableWidget = _TableWidget
    widgets.QTableWidgetItem = _TableItem
    widgets.QVBoxLayout = _Layout
    widgets.QWidget = _Widget
    package = types.ModuleType("PySide6")
    package.QtCore = core
    package.QtWidgets = widgets
    keys = (
        "PySide6",
        "PySide6.QtCore",
        "PySide6.QtWidgets",
        "cfdx.cell_hotspots_panel",
    )
    saved = {key: sys.modules.get(key) for key in keys}
    sys.modules.update(
        {"PySide6": package, "PySide6.QtCore": core, "PySide6.QtWidgets": widgets}
    )
    sys.modules.pop("cfdx.cell_hotspots_panel", None)
    try:
        module = importlib.import_module("cfdx.cell_hotspots_panel")
        yield module
    finally:
        for key, value in saved.items():
            if value is None:
                sys.modules.pop(key, None)
            else:
                sys.modules[key] = value


def _cell(cell_id=2):
    return types.SimpleNamespace(
        cell_id=cell_id,
        momentum_scaled=0.5,
        mass_imbalance_abs=0.25,
        nondecrease_streak=3,
        center=(1.0, 2.0, 3.0),
    )


def _trace(cell_id=2, iteration=4):
    cell = _cell(cell_id)
    frame = types.SimpleNamespace(
        iteration=iteration,
        cells=(cell,),
        ranked=lambda metric, limit: (cell,),
    )
    return types.SimpleNamespace(
        n_cells=10,
        frames=(frame,),
        complete=True,
        mesh_source="/mesh/native.h5",
        to_dict=lambda: {"frames": [iteration]},
        observed_history=lambda cid: (
            ((iteration, cell),)
            if cid == cell_id
            else (_ for _ in ()).throw(
                ValueError("cell ID outside the originating mesh")
            )
        ),
    )


@pytest.fixture()
def panel(panel_module, monkeypatch):
    pool = _ThreadPool.globalInstance()
    pool.jobs.clear()
    _FileDialog.open_result = ("", "")
    _FileDialog.save_result = ("", "")
    monkeypatch.setattr(panel_module, "read_cell_trace", lambda path: _trace())
    widget = panel_module.CellHotspotsPanel()
    yield widget
    pool.jobs.clear()


def _jobs():
    return _ThreadPool.globalInstance().jobs


def _run_next_job():
    job = _jobs().pop(0)
    job.run()
    return job


def _load(panel, tmp_path, name="cell_convergence.jsonl"):
    source = tmp_path / name
    source.write_text("{}\n", encoding="utf-8")
    panel.set_source(source)
    _run_next_job()
    assert panel.trace is not None
    return source


def test_invalid_source_rejected_before_mutation(panel, tmp_path):
    source = _load(panel, tmp_path)
    status = panel.status.text()
    for bad in ("", 123, True, b"trace.jsonl", "a\x00b"):
        with pytest.raises((TypeError, ValueError)):
            panel.set_source(bad)
        assert panel.source == source
        assert panel.trace is not None
        assert panel.status.text() == status
    with pytest.raises(TypeError):
        panel.set_source(tmp_path / "other.jsonl", automatic="yes")
    assert panel.source == source
    with pytest.raises(TypeError):
        panel.refresh(force="yes")
    assert _jobs() == []


def test_signature_captured_before_read_so_growth_reloads(panel, tmp_path):
    source = tmp_path / "cell_convergence.jsonl"
    source.write_text("{}\n", encoding="utf-8")
    panel.set_source(source)
    assert len(_jobs()) == 1
    # Solver appends the final record while the worker is reading.
    source.write_text("{}\n{}\n", encoding="utf-8")
    _run_next_job()
    assert panel.trace is not None
    panel.refresh()  # timer tick: file differs from what was read
    assert len(_jobs()) == 1


def test_rejected_trace_not_reread_until_it_changes(
    panel, panel_module, monkeypatch, tmp_path
):
    source = tmp_path / "cell_convergence.jsonl"
    source.write_text("garbage\n", encoding="utf-8")

    def reject(_path):
        raise CellConvergenceError("bad header")

    monkeypatch.setattr(panel_module, "read_cell_trace", reject)
    panel.set_source(source)
    _run_next_job()
    assert panel.trace is None
    assert "rejected" in panel.status.text()
    panel.refresh()
    assert _jobs() == []  # unchanged corrupt file: no 2.5 s retry loop
    panel.refresh(force=True)
    assert len(_jobs()) == 1


def test_worker_unexpected_exception_releases_panel(
    panel, panel_module, monkeypatch, tmp_path
):
    source = tmp_path / "cell_convergence.jsonl"
    source.write_text("{}\n", encoding="utf-8")

    def boom(_path):
        raise RuntimeError("unexpected parser failure")

    monkeypatch.setattr(panel_module, "read_cell_trace", boom)
    panel.set_source(source)
    _run_next_job()  # must emit an error, not die inside the worker
    assert panel.trace is None
    assert "unexpected parser failure" in panel.status.text()
    monkeypatch.setattr(panel_module, "read_cell_trace", lambda path: _trace())
    panel.refresh(force=True)
    assert len(_jobs()) == 1
    _run_next_job()
    assert panel.trace is not None


def test_source_switch_while_busy_loads_new_source(panel, tmp_path):
    first = tmp_path / "a" / "cell_convergence.jsonl"
    second = tmp_path / "b" / "cell_convergence.jsonl"
    first.parent.mkdir()
    second.parent.mkdir()
    first.write_text("{}\n", encoding="utf-8")
    second.write_text("{}\n", encoding="utf-8")
    panel.set_source(first)
    assert len(_jobs()) == 1
    panel.set_source(second)  # refresh is blocked by the in-flight read
    _run_next_job()  # stale result for the first source is discarded
    assert len(_jobs()) == 1  # ...and the new source is read immediately
    _run_next_job()
    assert panel.source == second
    assert panel.trace is not None


def test_missing_trace_status_only_after_something_was_shown(
    panel, panel_module, monkeypatch, tmp_path
):
    source = tmp_path / "cell_convergence.jsonl"
    panel.set_source(source, automatic=True)
    panel.refresh()
    assert "waiting for the first committed record" in panel.status.text()

    source.write_text("garbage\n", encoding="utf-8")

    def reject(_path):
        raise CellConvergenceError("bad header")

    monkeypatch.setattr(panel_module, "read_cell_trace", reject)
    panel.refresh(force=True)
    _run_next_job()
    assert "rejected" in panel.status.text()
    source.unlink()
    panel.refresh()
    assert "no longer exists" in panel.status.text()


def test_transient_stat_error_status_restored(panel, monkeypatch, tmp_path):
    _load(panel, tmp_path)
    summary = panel.status.text()
    real_stat = Path.stat
    failing = {"on": True}

    def flaky_stat(self, *args, **kwargs):
        if failing["on"] and self.name == "cell_convergence.jsonl":
            raise PermissionError("denied")
        return real_stat(self, *args, **kwargs)

    monkeypatch.setattr(Path, "stat", flaky_stat)
    panel.refresh()
    assert "Cannot inspect" in panel.status.text()
    failing["on"] = False
    panel.refresh()  # unchanged file, readable again
    assert panel.status.text() == summary


def test_full_map_arriving_after_trace_is_picked_up(
    panel, panel_module, monkeypatch, tmp_path
):
    source = _load(panel, tmp_path)
    summary = panel.status.text()
    assert _jobs() == []  # no map file yet
    native_map = source.with_name("cell_convergence_map.bin")
    native_map.write_bytes(b"map-v1")
    panel.refresh()  # timer tick must notice the map, not only the trace
    assert len(_jobs()) == 1

    class FailingMap:
        mesh_source = "/mesh/native.h5"
        n_cells = 10
        closed = False

        def __init__(self, _path):
            pass

        def scalar(self, _metric, _iteration):
            raise panel_module.CellMapError("frame not committed yet")

        def close(self):
            FailingMap.closed = True

    monkeypatch.setattr(panel_module, "CellFieldMap", FailingMap)
    _run_next_job()
    assert FailingMap.closed  # mapping released even when scalar() fails
    assert summary in panel.status.text()
    assert "Full-cell map unavailable" in panel.status.text()
    panel.refresh()
    assert _jobs() == []  # unchanged map: no retry loop

    native_map.write_bytes(b"map-v2-longer")
    panel.refresh()
    assert len(_jobs()) == 1

    class GoodMap(FailingMap):
        def scalar(self, _metric, _iteration):
            return [0.0] * 10, (-2.0, 4.0), "title"

    monkeypatch.setattr(panel_module, "CellFieldMap", GoodMap)
    payloads = []
    panel.full_map_selected.connect(payloads.append)
    _run_next_job()
    assert len(payloads) == 1
    assert payloads[0]["iteration"] == 4
    assert panel.status.text() == summary  # stale map error cleared


def test_map_worker_unexpected_exception_emits_error(
    panel, panel_module, monkeypatch, tmp_path
):
    source = tmp_path / "cell_convergence.jsonl"
    source.write_text("{}\n", encoding="utf-8")
    source.with_name("cell_convergence_map.bin").write_bytes(b"map")
    panel.set_source(source)
    _run_next_job()  # trace read; map job queued by _show_frame
    assert len(_jobs()) == 1

    class ExplodingMap:
        mesh_source = "/mesh/native.h5"
        n_cells = 10
        closed = False

        def __init__(self, _path):
            pass

        def scalar(self, _metric, _iteration):
            raise TypeError("unexpected map failure")

        def close(self):
            ExplodingMap.closed = True

    monkeypatch.setattr(panel_module, "CellFieldMap", ExplodingMap)
    _run_next_job()  # must emit an error, not die inside the worker
    assert ExplodingMap.closed
    assert "unexpected map failure" in panel.status.text()


def test_export_never_overwrites_source_or_through_symlink(panel, tmp_path):
    source = _load(panel, tmp_path)
    original = source.read_text(encoding="utf-8")
    _FileDialog.save_result = (str(source), "JSON (*.json)")
    panel._export()
    assert source.read_text(encoding="utf-8") == original
    assert "Cannot export" in panel.status.text()

    native_map = source.with_name("cell_convergence_map.bin")
    native_map.write_bytes(b"map")
    _FileDialog.save_result = (str(native_map), "JSON (*.json)")
    panel._export()
    assert native_map.read_bytes() == b"map"

    victim = tmp_path / "victim.json"
    victim.write_text("keep me", encoding="utf-8")
    link = tmp_path / "report.json"
    link.symlink_to(victim)
    _FileDialog.save_result = (str(link), "JSON (*.json)")
    panel._export()
    assert victim.read_text(encoding="utf-8") == "keep me"
    assert not link.is_symlink()
    assert '"frames"' in link.read_text(encoding="utf-8")
    assert list(tmp_path.glob(".cfdx-hotspots-*")) == []


def test_deselect_and_stale_cell_clear_history(panel, tmp_path):
    _load(panel, tmp_path)
    panel.table.selectRow(0)
    assert panel.history_table.rowCount() == 1
    panel.table.clearSelection()
    assert panel.history_table.rowCount() == 0
    assert "Select a cell" in panel.history_note.text()

    panel.table.item(0, 0).setData(0x0100, _cell(cell_id=999))
    panel.table.selectRow(0)  # stale ID vs current trace: no raw ValueError
    assert panel.history_table.rowCount() == 0


class _FailingPool:
    def start(self, _job):
        raise RuntimeError("thread pool unavailable")


def test_pool_start_failure_releases_panel_and_retries(panel, tmp_path):
    source = tmp_path / "cell_convergence.jsonl"
    source.write_text("{}\n", encoding="utf-8")
    panel._pool = _FailingPool()
    panel.set_source(source)  # must not raise or wedge _busy
    assert panel._busy is False
    assert panel._read_jobs == {}
    assert "Cannot start" in panel.status.text()
    panel._pool = _ThreadPool.globalInstance()
    panel.refresh()  # signature was not recorded: the read is retried
    assert len(_jobs()) == 1
    _run_next_job()
    assert panel.trace is not None


def test_map_pool_start_failure_clears_attempt_and_retries(panel, tmp_path):
    source = _load(panel, tmp_path)
    source.with_name("cell_convergence_map.bin").write_bytes(b"map")
    panel._pool = _FailingPool()
    panel.refresh()  # map job cannot start: report, do not record the attempt
    assert "Full-cell map unavailable" in panel.status.text()
    panel._pool = _ThreadPool.globalInstance()
    panel.refresh()
    assert len(_jobs()) == 1  # retried on the next tick


def test_replaced_trace_same_size_and_mtime_is_reloaded(panel, tmp_path):
    source = _load(panel, tmp_path)
    info = source.stat()
    replacement = tmp_path / "replacement.jsonl"
    replacement.write_text("{}\n", encoding="utf-8")  # same size, new inode
    replacement.replace(source)
    os.utime(source, ns=(info.st_atime_ns, info.st_mtime_ns))
    panel.refresh()
    assert len(_jobs()) == 1  # dev/ino changed: not the file that was read


def test_map_payload_cross_validated_against_trace(panel, tmp_path):
    _load(panel, tmp_path)
    payloads = []
    cleared = []
    panel.full_map_selected.connect(payloads.append)
    panel.full_map_cleared.connect(lambda: cleared.append(True))
    valid = {
        "mesh_source": "/mesh/native.h5",
        "n_cells": 10,
        "iteration": 4,
        "values": [0.0] * 10,
        "clim": (-2.0, 4.0),
        "title": "title",
    }
    for mutation in (
        {"n_cells": 9},
        {"iteration": 5},
        {"mesh_source": "/mesh/other.h5"},
        {"values": [0.0] * 3},
        {"values": None},
    ):
        panel._map_finished(panel._map_revision, {**valid, **mutation}, None)
        assert payloads == []
        assert "Full-cell map unavailable" in panel.status.text()
    assert len(cleared) == 5
    panel._map_finished(panel._map_revision, valid, None)
    assert payloads == [valid]


def test_rejected_status_restored_after_transient_stat_error(
    panel, panel_module, monkeypatch, tmp_path
):
    source = tmp_path / "cell_convergence.jsonl"
    source.write_text("garbage\n", encoding="utf-8")

    def reject(_path):
        raise CellConvergenceError("bad header")

    monkeypatch.setattr(panel_module, "read_cell_trace", reject)
    panel.set_source(source)
    _run_next_job()
    rejected = panel.status.text()
    assert "rejected" in rejected and "bad header" in rejected

    real_stat = Path.stat
    failing = {"on": True}

    def flaky_stat(self, *args, **kwargs):
        if failing["on"] and self.name == "cell_convergence.jsonl":
            raise PermissionError("denied")
        return real_stat(self, *args, **kwargs)

    monkeypatch.setattr(Path, "stat", flaky_stat)
    panel.refresh()
    assert "Cannot inspect" in panel.status.text()
    failing["on"] = False
    panel.refresh()  # unchanged rejected file, readable again
    assert panel.status.text() == rejected


def test_export_type_error_is_reported_not_raised(panel, tmp_path):
    _load(panel, tmp_path)
    destination = tmp_path / "report.json"
    _FileDialog.save_result = (str(destination), "JSON (*.json)")
    panel.trace = types.SimpleNamespace(to_dict=lambda: {"x": object()})
    panel._export()  # json.dumps raises TypeError: must be reported
    assert "Cannot export" in panel.status.text()
    assert not destination.exists()

    def boom():
        raise TypeError("trace cannot be serialised")

    panel.trace = types.SimpleNamespace(to_dict=boom)
    panel._export()
    assert "Cannot export" in panel.status.text()
    assert not destination.exists()


def test_relative_source_is_anchored_at_selection(panel, monkeypatch, tmp_path):
    source = tmp_path / "cell_convergence.jsonl"
    source.write_text("{}\n", encoding="utf-8")
    monkeypatch.chdir(tmp_path)
    panel.set_source("cell_convergence.jsonl")
    assert panel.source is not None and panel.source.is_absolute()
    _run_next_job()
    assert panel.trace is not None
    elsewhere = tmp_path / "elsewhere"
    elsewhere.mkdir()
    monkeypatch.chdir(elsewhere)
    source.write_text("{}\n{}\n", encoding="utf-8")
    panel.refresh()  # still watches the originally selected file
    assert len(_jobs()) == 1
