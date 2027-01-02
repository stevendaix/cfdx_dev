"""Run/probes panels: validated before mutation, honest dirty state.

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
from cfdx.convergence_evidence import ConvergenceEvidence
from cfdx.execution import ExecutionController
from cfdx.metrics import SolverMetrics
from cfdx.probe import Probe
from cfdx.probe_validation import ProbeSample, ProbeSeries
from cfdx.runner import SolverRunner
from cfdx.session import CFDXSession, SimulationState

from cfdx.application import Application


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
    CheckState=_NS(Checked=2, Unchecked=0),
    ItemFlag=_NS(ItemIsUserCheckable=16),
)


class _Widget:
    destroyed = _Signal()

    def __init__(self, parent=None):
        self._enabled = True

    def setObjectName(self, name):
        self._object_name = name

    def setProperty(self, key, value):
        pass

    def setWordWrap(self, value):
        pass

    def setToolTip(self, text):
        pass

    def setEnabled(self, value):
        self._enabled = bool(value)

    def isEnabled(self):
        return self._enabled

    def setMaximumHeight(self, value):
        pass

    def window(self):
        return self

    def blockSignals(self, blocked):
        old = getattr(self, "_blocked", False)
        self._blocked = bool(blocked)
        return old


class _Label(_Widget):
    def __init__(self, text="", parent=None):
        super().__init__(parent)
        self._text = text

    def setText(self, text):
        self._text = text

    def text(self):
        return self._text


class _Button(_Widget):
    clicked = _Signal()

    def __init__(self, text="", parent=None):
        super().__init__(parent)
        self._text = text

    def click(self):
        self.clicked.emit(False)


class _CheckBox(_Button):
    toggled = _Signal()

    def __init__(self, text="", parent=None):
        super().__init__(text, parent)
        self._checked = False

    def isChecked(self):
        return self._checked

    def setChecked(self, value):
        if bool(value) != self._checked:
            self._checked = bool(value)
            self.toggled.emit(self._checked)


class _ComboBox(_Widget):
    currentTextChanged = _Signal()
    currentIndexChanged = _Signal()

    def __init__(self, parent=None):
        super().__init__(parent)
        self._items = []
        self._data = []
        self._index = -1
        self._blocked = False

    def _emit(self):
        if not self._blocked:
            self.currentIndexChanged.emit(self._index)
            self.currentTextChanged.emit(self.currentText())

    def addItems(self, items):
        for item in items:
            self.addItem(item)

    def addItem(self, text, data=None):
        self._items.append(text)
        self._data.append(data)
        if self._index < 0:
            self._index = 0
            self._emit()

    def clear(self):
        self._items, self._data, self._index = [], [], -1
        self._emit()

    def count(self):
        return len(self._items)

    def currentText(self):
        if 0 <= self._index < len(self._items):
            return self._items[self._index]
        return ""

    def currentData(self):
        if 0 <= self._index < len(self._data):
            return self._data[self._index]
        return None

    def itemData(self, index):
        return self._data[index]

    def findData(self, data):
        return self._data.index(data) if data in self._data else -1

    def setCurrentIndex(self, index):
        if index != self._index and -1 <= index < len(self._items):
            self._index = index
            self._emit()

    def setCurrentText(self, text):
        if text in self._items:
            self.setCurrentIndex(self._items.index(text))


class _Item:
    def __init__(self, text=""):
        self._text = text
        self._data = {}
        self._flags = 0
        self._check = 0

    def text(self):
        return self._text

    def setText(self, text):
        self._text = text

    def setData(self, role, value):
        self._data[role] = value

    def data(self, role):
        return self._data.get(role)

    def flags(self):
        return self._flags

    def setFlags(self, flags):
        self._flags = flags

    def setCheckState(self, state):
        self._check = state

    def checkState(self):
        return self._check


class _Header(_Widget):
    def setStretchLastSection(self, value):
        pass

    def setSectionResizeMode(self, mode):
        pass


class _SelectionModel:
    selectionChanged = _Signal()

    def __init__(self, table):
        self._table = table

    def selectedRows(self):
        return [_NS(row=lambda r=row: r) for row in self._table._selected]


class _Table(_Widget):
    itemChanged = _Signal()
    itemSelectionChanged = _Signal()

    def __init__(self, rows=0, cols=0, parent=None):
        super().__init__(parent)
        self._cols = cols
        self._rows = [[None] * cols for _ in range(rows)]
        self._widgets = {}
        self._selected = []
        self._blocked = False
        self._selection = _SelectionModel(self)

    def setHorizontalHeaderLabels(self, labels):
        pass

    def horizontalHeader(self):
        return _Header()

    def setEditTriggers(self, triggers):
        pass

    def setSelectionBehavior(self, behavior):
        pass

    def setSortingEnabled(self, value):
        pass

    def rowCount(self):
        return len(self._rows)

    def setRowCount(self, count):
        self._rows = self._rows[:count]
        while len(self._rows) < count:
            self._rows.append([None] * self._cols)
        self._widgets = {
            key: widget for key, widget in self._widgets.items() if key[0] < count
        }

    def insertRow(self, row):
        self._rows.insert(row, [None] * self._cols)

    def removeRow(self, row):
        del self._rows[row]

    def setItem(self, row, col, item):
        self._rows[row][col] = item

    def item(self, row, col):
        return self._rows[row][col]

    def setCellWidget(self, row, col, widget):
        self._widgets[(row, col)] = widget

    def cellWidget(self, row, col):
        return self._widgets.get((row, col))

    def selectionModel(self):
        return self._selection


class _ListWidget(_Widget):
    itemChanged = _Signal()

    def __init__(self, parent=None):
        super().__init__(parent)
        self._items = []
        self._blocked = False

    def clear(self):
        self._items = []

    def addItem(self, item):
        self._items.append(item)

    def count(self):
        return len(self._items)

    def item(self, row):
        return self._items[row]


class _TextEdit(_Widget):
    def __init__(self, parent=None):
        super().__init__(parent)
        self._lines = []

    def setReadOnly(self, value):
        pass

    def setPlaceholderText(self, text):
        pass

    def clear(self):
        self._lines = []

    def append(self, line):
        self._lines.append(line)

    def setPlainText(self, text):
        self._lines = text.split("\n") if text else []

    def verticalScrollBar(self):
        return _NS(value=lambda: 0, maximum=lambda: 0, setValue=lambda value: None)


class _Layout:
    def __init__(self, parent=None):
        pass

    def addWidget(self, widget, *args):
        pass

    def addLayout(self, layout, *args):
        pass


class _TabWidget(_Widget):
    def addTab(self, widget, label):
        pass


class _GroupBox(_Widget):
    def __init__(self, title="", parent=None):
        super().__init__(parent)


class _FileDialog:
    result = ("", "")
    results = ([], "")

    @staticmethod
    def getOpenFileName(*args):
        return _FileDialog.result

    @staticmethod
    def getOpenFileNames(*args):
        return _FileDialog.results

    @staticmethod
    def getSaveFileName(*args):
        return _FileDialog.result


class _Timer(_Widget):
    timeout = _Signal()

    def __init__(self, parent=None):
        super().__init__(parent)
        self._active = False

    def setSingleShot(self, value):
        pass

    def setInterval(self, value):
        self._interval = value

    def start(self):
        self._active = True

    def stop(self):
        self._active = False

    def isActive(self):
        return self._active


def _load_panels():
    core = types.ModuleType("PySide6.QtCore")
    core.QTimer = _Timer
    core.Signal = _Signal
    core.Qt = _Qt
    core.QObject = _Widget
    core.QRunnable = object
    core.QThreadPool = _NS(
        globalInstance=staticmethod(lambda: _NS(start=lambda job: None))
    )
    widgets = types.ModuleType("PySide6.QtWidgets")
    for name, obj in {
        "QAbstractItemView": _NS(
            EditTrigger=_NS(NoEditTriggers=0),
            SelectionBehavior=_NS(SelectRows=1),
        ),
        "QCheckBox": _CheckBox,
        "QComboBox": _ComboBox,
        "QFileDialog": _FileDialog,
        "QGroupBox": _GroupBox,
        "QHBoxLayout": _Layout,
        "QHeaderView": _NS(Stretch=1),
        "QLabel": _Label,
        "QListWidget": _ListWidget,
        "QListWidgetItem": _Item,
        "QPushButton": _Button,
        "QTableWidget": _Table,
        "QTableWidgetItem": _Item,
        "QTabWidget": _TabWidget,
        "QTextEdit": _TextEdit,
        "QVBoxLayout": _Layout,
        "QWidget": _Widget,
    }.items():
        setattr(widgets, name, obj)
    hotspots = types.ModuleType("cfdx.cell_hotspots_panel")

    class _Hotspots(_Widget):
        frame_selected = _Signal()
        full_map_selected = _Signal()
        cell_selected = _Signal()
        overlay_cleared = _Signal()
        full_map_cleared = _Signal()
        cell_selection_cleared = _Signal()

        def __init__(self, parent=None):
            super().__init__(parent)
            self.source = None

        def set_source(self, source, automatic=False):
            self.source = source

    hotspots.CellHotspotsPanel = _Hotspots
    probe_plot = types.ModuleType("cfdx.probe_plot")

    def _no_plot():
        raise RuntimeError("pyqtgraph unavailable in doubles")

    probe_plot.create_probe_plot = _no_plot
    probe_plot.update_probe_plot = lambda *args, **kwargs: None
    fakes = {
        "PySide6": types.ModuleType("PySide6"),
        "PySide6.QtCore": core,
        "PySide6.QtWidgets": widgets,
        "cfdx.cell_hotspots_panel": hotspots,
        "cfdx.probe_plot": probe_plot,
    }
    saved = {name: sys.modules.get(name) for name in fakes}
    sys.modules.update(fakes)
    try:
        package = Path(__file__).resolve().parents[2] / "src/cfdx/python/cfdx"
        loaded = {}
        for key, filename in (
            ("probes", "probes_panel.py"),
            ("run", "run_center_panel.py"),
        ):
            name = f"cfdx.{filename[:-3]}_validation_doubles"
            spec = importlib.util.spec_from_file_location(name, package / filename)
            module = importlib.util.module_from_spec(spec)
            module.__package__ = "cfdx"
            sys.modules[name] = module
            spec.loader.exec_module(module)
            loaded[key] = module
        return loaded
    finally:
        for name, previous in saved.items():
            if previous is None:
                sys.modules.pop(name, None)
            else:
                sys.modules[name] = previous


_PANELS = _load_panels()


class _Events:
    def __init__(self):
        self.subscriptions = []

    def subscribe(self, event_type, fn):
        self.subscriptions.append((event_type, fn))

    def unsubscribe(self, event_type, fn):
        pass


class _FakeApplication:
    def __init__(self, probes=()):
        self.events = _Events()
        self.run_center = None
        self.state = _NS()
        self.session = _NS(case=_NS(probes=list(probes)), state=SimulationState.READY)
        self.executed = []
        self.fail_execute = False
        self.series = ()

    def execute(self, command):
        if self.fail_execute:
            raise ValueError("commit refused")
        self.executed.append(command)
        self.session.case.probes = list(command.catalog.probes)

    def read_probe_results(self, source):
        return self.series


def _probes_panel(probes=()):
    application = _FakeApplication(probes)
    return application, _PANELS["probes"].ProbesPanel(application)


def _run_panel(command):
    session = CFDXSession()
    if (
        type(command) is tuple
        and command
        and all(type(arg) is str and arg for arg in command)
    ):
        runner = SolverRunner(command)
    else:
        # An invalid command can only reach the panel by mutation after
        # construction; SolverRunner itself rejects it up front.
        runner = SolverRunner(("cfdx_production_solver",))
        runner.command = command
    application = Application(session, controller=ExecutionController(session, runner))
    panel = _PANELS["run"].RunCenterPanel(application)
    invoked = []
    panel._invoke = invoked.append
    return application, panel, runner, invoked


def _evidence():
    return ConvergenceEvidence(
        overall_converged=True,
        flow_converged=True,
        iterations=20,
        reason="criteria met",
        convergence_status=0,
        final_metrics=(("mass", 0.0),),
        flow_history_count=20,
        execution_sha256="a" * 64,
        convergence_sha256="b" * 64,
        output_directory="/test/run",
    )


def test_probe_editor_dirty_state_tracks_every_edit_kind():
    _application, panel = _probes_panel([Probe("p1", 0, 0, 0)])
    assert not panel._dirty
    panel._table.cellWidget(0, 4).setCurrentText("u_x")
    assert panel._dirty and panel._apply_button.isEnabled()

    _application, panel = _probes_panel([Probe("p1", 0, 0, 0)])
    panel._add_button.click()
    assert panel._dirty and panel._table.rowCount() == 2

    _application, panel = _probes_panel([Probe("p1", 0, 0, 0)])
    panel._remove_selected()
    assert not panel._dirty and panel._table.rowCount() == 1


@pytest.mark.parametrize(
    ("column", "text"),
    [
        (1, "not-a-number"),
        (1, "nan"),
        (1, "inf"),
        (1, "1_0"),
        (1, "1e999"),
        (1, ""),
        (0, " p1 "),
        (0, "a,b"),
        (0, ""),
    ],
)
def test_probe_apply_rejects_invalid_row_without_partial_commit(column, text):
    application, panel = _probes_panel([Probe("p1", 0, 0, 0), Probe("p2", 1, 0, 0)])
    panel._table.item(1, column).setText(text)
    panel._set_dirty(True)
    panel._apply()
    assert application.executed == []
    assert panel._dirty and panel._apply_button.isEnabled()
    assert "nothing applied" in panel._results_summary.text()


def test_probe_apply_duplicate_names_and_commit_failure_keep_edits():
    application, panel = _probes_panel([Probe("p1", 0, 0, 0), Probe("p2", 1, 0, 0)])
    panel._table.item(1, 0).setText("p1")
    panel._set_dirty(True)
    panel._apply()
    assert application.executed == [] and panel._dirty

    application, panel = _probes_panel([Probe("p1", 0, 0, 0)])
    application.fail_execute = True
    panel._set_dirty(True)
    panel._apply()
    assert panel._dirty and "nothing applied" in panel._results_summary.text()


def test_probe_apply_valid_catalogue_commits_exact_values():
    application, panel = _probes_panel([Probe("p1", 0, 0, 0)])
    panel._table.item(0, 1).setText(" +.5 ")
    panel._table.item(0, 2).setText("-1.25e-3")
    panel._table.cellWidget(0, 4).setCurrentText("u_mag")
    panel._apply()
    assert not panel._dirty
    (probe,) = application.executed[0].catalog.probes
    assert (probe.x, probe.y, probe.field.cli) == (0.5, -0.00125, "u_mag")


def test_probe_refresh_keeps_unsaved_edits_on_external_change():
    application, panel = _probes_panel([Probe("p1", 0, 0, 0)])
    panel._table.item(0, 1).setText("9")
    panel._set_dirty(True)
    application.session.case.probes = [Probe("other", 2, 0, 0)]
    panel._refresh()
    assert panel._table.item(0, 0).text() == "p1"
    assert panel._table.item(0, 1).text() == "9"
    assert panel._dirty


def test_live_run_clears_previously_loaded_results_export():
    _application, panel = _probes_panel([Probe("p1", 0, 0, 0)])
    panel._loaded_probe_series = (
        ProbeSeries("p1", (0, 0, 0), (ProbeSample(1, 0.1, 1.0),), field="p", unit="Pa"),
    )
    panel._export_results_button.setEnabled(True)
    panel._begin_live_run()
    assert panel._loaded_probe_series == ()
    assert not panel._export_results_button.isEnabled()


def test_compare_makes_duplicate_series_names_unique():
    application, panel = _probes_panel()
    application.series = (
        ProbeSeries("p1", (0, 0, 0), (ProbeSample(1, 0.1, 1.0),), field="p", unit="Pa"),
        ProbeSeries("p1", (1, 0, 0), (ProbeSample(1, 0.1, 2.0),), field="p", unit="Pa"),
    )
    _FileDialog.results = (["/tmp/run.csv"], "")
    panel._compare_results()
    assert [series.name for series in panel._display_probe_series] == [
        "run / p1",
        "run / p1 (2)",
    ]


def test_run_flags_preconfigured_are_neither_claimed_nor_removed():
    _application, panel, runner, invoked = _run_panel(
        ("cfdx_production_solver", "--cell-hotspots", "--cell-map-full")
    )
    panel.spatial_diagnostics.setChecked(True)
    panel._run_with_cell_diagnostics()
    assert runner.command == (
        "cfdx_production_solver",
        "--cell-hotspots",
        "--cell-map-full",
    )
    panel.spatial_diagnostics.setChecked(False)
    panel._run_with_cell_diagnostics()
    assert "--cell-map-full" in runner.command
    assert invoked == ["run", "run"]


def test_run_flags_added_by_panel_follow_checkboxes():
    _application, panel, runner, invoked = _run_panel(
        ("cfdx_production_solver", "--mesh", "native.h5")
    )
    panel.full_cell_map.setChecked(True)
    panel._run_with_cell_diagnostics()
    assert runner.command[-2:] == ("--cell-hotspots", "--cell-map-full")
    panel.full_cell_map.setChecked(False)
    panel._run_with_cell_diagnostics()
    assert "--cell-map-full" not in runner.command
    assert "--cell-hotspots" in runner.command
    panel.spatial_diagnostics.setChecked(False)
    panel._run_with_cell_diagnostics()
    assert runner.command == ("cfdx_production_solver", "--mesh", "native.h5")
    assert invoked == ["run", "run", "run"]


@pytest.mark.parametrize(
    "command", [(), "cfdx_production_solver", ("cfdx_production_solver", None)]
)
def test_run_rejects_invalid_command_without_mutation(command):
    _application, panel, runner, invoked = _run_panel(command)
    panel.spatial_diagnostics.setChecked(True)
    panel._run_with_cell_diagnostics()
    assert runner.command is command
    assert invoked == []
    assert "No valid solver command" in panel.status.text()


def test_evidence_export_is_atomic_and_preserves_existing_on_failure(tmp_path):
    _application, panel, _runner, _invoked = _run_panel(("cfdx_production_solver",))
    destination = tmp_path / "evidence.json"
    destination.write_text("ORIGINAL\n", encoding="utf-8")
    evidence = _evidence()
    object.__setattr__(evidence, "final_metrics", (("mass", float("nan")),))
    panel._last_evidence = evidence
    _FileDialog.result = (str(destination), "")
    panel._export_evidence()
    assert destination.read_text(encoding="utf-8") == "ORIGINAL\n"
    assert "Evidence export failed" in panel.evidence_summary.text()
    assert list(tmp_path.iterdir()) == [destination]

    panel._last_evidence = _evidence()
    panel._export_evidence()
    exported = json.loads(destination.read_text(encoding="utf-8"))
    assert exported["overall_converged"] is True
    assert exported["final_metrics"] == {"mass": 0.0}
    assert list(tmp_path.iterdir()) == [destination]


def test_run_metrics_render_exact_time_and_cfl():
    application, panel, runner, _invoked = _run_panel(("cfdx_production_solver",))
    application.session.state = SimulationState.RUNNING
    application.session.iteration = 3
    application.session.time = 0.123456789012345
    application.run_center._latest_metrics = SolverMetrics(cfl=0.987654321098765)
    panel._refresh(application.state)
    assert "Time: 0.123456789012345" in panel.metrics.text()
    assert "CFL: 0.987654321098765" in panel.metrics.text()
    assert runner.command == ("cfdx_production_solver",)


def test_run_panel_tampered_state_slots_and_widgets_fail_closed():
    # A tampered application/center/evidence/trend, a hostile slot
    # argument, or a replaced widget must fail with a clean
    # TypeError/ValueError (or a status message) before any widget
    # changes, not leak a raw AttributeError halfway through a refresh
    # or poison the evidence cache so a retry never renders.
    with pytest.raises(TypeError):
        _PANELS["run"].RunCenterPanel(object())

    class _SubApplication(Application):
        pass

    with pytest.raises(TypeError):
        _PANELS["run"].RunCenterPanel(_SubApplication())
    application, panel, runner, invoked = _run_panel(("cfdx_production_solver",))
    with pytest.raises(TypeError):
        _PANELS["run"].RunCenterPanel(application, parent=object())
    with pytest.raises(ValueError):
        panel.apply_theme("bogus")

    status = panel.status.text()
    center = application.run_center
    application.run_center = object()
    try:
        with pytest.raises(TypeError):
            panel._refresh(application.state)
    finally:
        application.run_center = center
    assert panel.status.text() == status

    real_status = panel.status
    panel.status = object()
    try:
        with pytest.raises(TypeError):
            panel._refresh(application.state)
    finally:
        panel.status = real_status
    assert panel.status.text() == status

    summary = panel.evidence_summary.text()
    evidence = _evidence()
    object.__setattr__(evidence, "final_metrics", (("mass", "bad"),))
    with pytest.raises(ValueError):
        panel._refresh_evidence(evidence, None)
    assert panel.evidence_summary.text() == summary
    assert panel.evidence_table.rowCount() == 0
    assert not panel.export_evidence.isEnabled()
    object.__setattr__(evidence, "final_metrics", (("mass", 1.0),))
    panel._refresh_evidence(evidence, None)
    assert panel.evidence_table.rowCount() == 1
    assert panel.evidence_table.item(0, 1).text() == "mass"
    assert panel.export_evidence.isEnabled()

    panel._trends = (object(),)
    with pytest.raises(TypeError):
        panel._refresh_monitor_details()
    assert panel.table.rowCount() == 0
    panel._trends = ()

    with pytest.raises(TypeError):
        panel._state_changed(object())

    del panel._invoke
    panel.application = object()
    try:
        with pytest.raises(TypeError):
            panel._invoke("run")
    finally:
        panel.application = application
    with pytest.raises(ValueError):
        panel._invoke("bogus")
    assert invoked == []

    # Flags the panel added must not be forgotten when writing the
    # command back fails: unchecking afterwards still removes them.
    application, panel, runner, invoked = _run_panel(
        ("cfdx_production_solver", "--mesh", "native.h5")
    )
    panel.full_cell_map.setChecked(True)
    panel._run_with_cell_diagnostics()
    assert panel._spatial_flags_added == {"--cell-hotspots", "--cell-map-full"}

    class _BoomRunner:
        supports_pause = False

        def __init__(self, command):
            self._command = command

        @property
        def command(self):
            return self._command

        @command.setter
        def command(self, _value):
            raise RuntimeError("setter boom")

    application.controller.runner = _BoomRunner(runner.command)
    panel.full_cell_map.setChecked(False)
    panel._run_with_cell_diagnostics()
    assert "unavailable" in panel.status.text()
    assert panel._spatial_flags_added == {"--cell-hotspots", "--cell-map-full"}
    assert invoked == ["run"]
    application.controller.runner = runner
    panel.spatial_diagnostics.setChecked(False)
    panel._run_with_cell_diagnostics()
    assert runner.command == ("cfdx_production_solver", "--mesh", "native.h5")
    assert panel._spatial_flags_added == set()
    assert invoked == ["run", "run"]
