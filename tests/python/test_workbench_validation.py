"""Workbench validation contracts, exercised through Qt doubles.

PySide6 is optional locally, so the module under test is loaded in isolation
with faithful widget doubles (spin clamping/rounding, combo selection, list
selection signals) and fake panel modules. The doubles are removed from
sys.modules afterwards so other tests still see the real import state.
When PySide6 is installed the real-Qt workbench tests cover this surface
and this file skips.
"""

from __future__ import annotations

import enum
import importlib.util
import sys
import types
from pathlib import Path
from typing import ClassVar

import pytest
from cfdx.visualization_pipeline import VisualizationOperation as Op
from cfdx.visualization_pipeline import VisualizationPipeline

pytestmark = pytest.mark.skipif(
    importlib.util.find_spec("PySide6") is not None,
    reason="Qt doubles only stand in when PySide6 is absent",
)


class _Emitter:
    def __init__(self):
        self.callbacks = []

    def connect(self, cb):
        self.callbacks.append(cb)

    def emit(self, *args):
        for cb in list(self.callbacks):
            cb(*args)


class _Signal:
    def __init__(self, *a):
        self._name = None

    def __set_name__(self, owner, name):
        self._name = name

    def __get__(self, obj, objtype=None):
        if obj is None:
            return self
        store = obj.__dict__.setdefault("_signals", {})
        if self._name not in store:
            store[self._name] = _Emitter()
        return store[self._name]


class _Widget:
    def __init__(self, *args, **kwargs):
        self._object_name = ""
        self._enabled = True
        self._visible = True
        self.accepted = False
        for sig in (
            "clicked",
            "triggered",
            "textChanged",
            "returnPressed",
            "itemActivated",
            "currentRowChanged",
            "aboutToShow",
        ):
            setattr(self, sig, _Emitter())
        self._text = args[0] if args and isinstance(args[0], str) else ""

    def setObjectName(self, name):
        self._object_name = name

    def objectName(self):
        return self._object_name

    def setWindowTitle(self, t):
        self._title = t

    def setModal(self, m):
        pass

    def setEnabled(self, e):
        self._enabled = bool(e)

    def isEnabled(self):
        return self._enabled

    def setVisible(self, v):
        self._visible = bool(v)

    def isHidden(self):
        return not self._visible

    def setText(self, t):
        self._text = t

    def text(self):
        return self._text

    def clear(self):
        self._text = ""

    def show(self):
        self._visible = True

    def close(self):
        self._visible = False
        return True

    def closeEvent(self, event):
        # QMainWindow.closeEvent accepts the event by default.
        self._super_closed = True

    def accept(self):
        self.accepted = True

    def setFocus(self):
        pass

    def __getattr__(self, name):
        if name.startswith("_"):
            raise AttributeError(name)
        return lambda *a, **k: None


class _ComboBox(_Widget):
    def __init__(self, *a, **k):
        super().__init__(*a, **k)
        self._items = []
        self._index = -1

    def addItems(self, items):
        for it in items:
            self.addItem(it)

    def addItem(self, text, data=None):
        self._items.append((str(text), data))
        self._index = max(self._index, 0)

    def count(self):
        return len(self._items)

    def itemText(self, i):
        return self._items[i][0]

    def itemData(self, i):
        return self._items[i][1]

    def currentIndex(self):
        return self._index

    def setCurrentIndex(self, i):
        self._index = i

    def currentText(self):
        return (
            self._items[self._index][0] if 0 <= self._index < len(self._items) else ""
        )

    def currentData(self):
        return (
            self._items[self._index][1] if 0 <= self._index < len(self._items) else None
        )

    def findText(self, text):
        for i, (t, _) in enumerate(self._items):
            if t == text:
                return i
        return -1

    def setCurrentText(self, text):
        i = self.findText(text)
        if i >= 0:
            self._index = i


class _SpinBox(_Widget):
    _is_double = False

    def __init__(self, *a, **k):
        super().__init__(*a, **k)
        self._min, self._max = 0, 99
        self._decimals = 0
        self._value = 0

    def setRange(self, lo, hi):
        self._min, self._max = lo, hi
        self.setValue(self._value)

    def setDecimals(self, d):
        self._decimals = d

    def setValue(self, v):
        v = min(max(v, self._min), self._max)
        if self._is_double:
            v = round(float(v), self._decimals)
            v = min(max(v, self._min), self._max)
        else:
            v = round(v)
        self._value = v

    def value(self):
        return self._value


class _DoubleSpinBox(_SpinBox):
    _is_double = True


class _CheckBox(_Widget):
    def __init__(self, *a, **k):
        super().__init__(*a, **k)
        self._checked = False

    def setChecked(self, c):
        self._checked = bool(c)

    def isChecked(self):
        return self._checked


class _ListItem:
    def __init__(self, text=""):
        self._text = text
        self._data = {}
        self._tooltip = ""

    def setData(self, role, value):
        self._data[role] = value

    def data(self, role):
        return self._data.get(role)

    def setToolTip(self, t):
        self._tooltip = t

    def text(self):
        return self._text


class _ListWidget(_Widget):
    def __init__(self, *a, **k):
        super().__init__(*a, **k)
        self._items = []
        self._row = -1

    def addItem(self, item):
        if isinstance(item, str):
            item = _ListItem(item)
        self._items.append(item)

    def count(self):
        return len(self._items)

    def clear(self):
        self._items = []
        if self._row != -1:
            self._row = -1
            self.currentRowChanged.emit(-1)
        self._text = ""

    def currentRow(self):
        return self._row

    def setCurrentRow(self, row):
        if row != self._row:
            self._row = row
            self.currentRowChanged.emit(row)

    def currentItem(self):
        return self._items[self._row] if 0 <= self._row < len(self._items) else None

    def item(self, row):
        return self._items[row]


class _Action(_Widget):
    def __init__(self, *a, **k):
        super().__init__(*a, **k)
        self._checked = False
        self._data = None

    def setCheckable(self, c):
        pass

    def setChecked(self, c):
        self._checked = bool(c)

    def isChecked(self):
        return self._checked

    def setData(self, d):
        self._data = d

    def data(self):
        return self._data

    def setStatusTip(self, tip):
        self._status_tip = tip

    def statusTip(self):
        return getattr(self, "_status_tip", "")

    def trigger(self):
        if self._enabled:
            self.triggered.emit(False)


class _MessageBox(_Widget):
    class StandardButton(enum.Flag):
        Save = enum.auto()
        Discard = enum.auto()
        Cancel = enum.auto()
        Yes = enum.auto()
        No = enum.auto()

    answer = None  # tests set the button question() returns (or a list queue)
    questions: ClassVar[list] = []  # (title, text) of every question() call

    @staticmethod
    def question(*args, **kwargs):
        _MessageBox.questions.append(args[1:3])
        if isinstance(_MessageBox.answer, list):
            return _MessageBox.answer.pop(0)
        if _MessageBox.answer is not None:
            return _MessageBox.answer
        return _MessageBox.StandardButton.Discard


class _Layout:
    def __init__(self, *a, **k):
        self.rows = []

    def addRow(self, *a):
        self.rows.append(a)

    def addWidget(self, *a, **k):
        pass

    def addLayout(self, *a, **k):
        pass

    def addStretch(self, *a):
        pass

    def setContentsMargins(self, *a):
        pass

    def setSpacing(self, *a):
        pass

    def setHorizontalSpacing(self, *a):
        pass


class _Enum:
    def __getattr__(self, name):
        return _Enum()


class _Qt:
    ItemDataRole = types.SimpleNamespace(UserRole=256)

    def __getattr__(self, name):
        return _Enum()


class _ByteArray(bytes):
    """QByteArray double: distinct exact type, bytes content."""


class _Settings:
    def __init__(self, *a):
        self._values = {}

    def value(self, key, default=None):
        return self._values.get(key, default)

    def setValue(self, key, value):
        self._values[key] = value

    def remove(self, key):
        self._values.pop(key, None)


def load_workbench():
    saved = {}

    def put(name, mod):
        saved[name] = sys.modules.get(name)
        sys.modules[name] = mod

    core = types.ModuleType("PySide6.QtCore")
    core.QByteArray = _ByteArray
    core.QSettings = _Settings
    core.Qt = _Qt()
    core.Signal = _Signal
    gui = types.ModuleType("PySide6.QtGui")
    gui.QAction = _Action
    gui.QActionGroup = _Widget
    gui.QBrush = object
    gui.QColor = object
    widgets = types.ModuleType("PySide6.QtWidgets")
    for n, c in {
        "QCheckBox": _CheckBox,
        "QComboBox": _ComboBox,
        "QDialog": _Widget,
        "QDockWidget": _Widget,
        "QDoubleSpinBox": _DoubleSpinBox,
        "QFileDialog": _Widget,
        "QFormLayout": _Layout,
        "QFrame": _Widget,
        "QGridLayout": _Layout,
        "QHBoxLayout": _Layout,
        "QLabel": _Widget,
        "QLineEdit": _Widget,
        "QListWidget": _ListWidget,
        "QListWidgetItem": _ListItem,
        "QMainWindow": _Widget,
        "QMessageBox": _MessageBox,
        "QPushButton": _Widget,
        "QSpinBox": _SpinBox,
        "QStackedLayout": _Layout,
        "QStatusBar": _Widget,
        "QToolBar": _Widget,
        "QToolButton": _Widget,
        "QTreeWidget": _Widget,
        "QTreeWidgetItem": _ListItem,
        "QVBoxLayout": _Layout,
        "QWidget": _Widget,
    }.items():
        setattr(widgets, n, c)
    put("PySide6", types.ModuleType("PySide6"))
    put("PySide6.QtCore", core)
    put("PySide6.QtGui", gui)
    put("PySide6.QtWidgets", widgets)
    for mod_name, cls_name in {
        "case_file_panel": "CaseFilePanel",
        "gui_3d": "PyVistaQtView",
        "industrial_tools_panel": "IndustrialToolsPanel",
        "mesh_browser_panel": "MeshBrowserPanel",
        "methods_panel": "MethodsPanel",
        "operations_overview_panel": "OperationsOverviewPanel",
        "probes_panel": "ProbesPanel",
        "properties_panel": "PropertiesPanel",
        "qualification_panel": "QualificationCenterPanel",
        "results_panel": "ResultsPanel",
        "run_center_panel": "RunCenterPanel",
        "setup_panel": "CaseSetupPanel",
    }.items():
        m = types.ModuleType(f"cfdx.{mod_name}")
        setattr(m, cls_name, type(cls_name, (_Widget,), {}))
        put(f"cfdx.{mod_name}", m)
    try:
        spec = importlib.util.spec_from_file_location(
            "cfdx._workbench_double",
            Path(__file__).resolve().parents[2] / "src/cfdx/python/cfdx/workbench.py",
        )
        mod = importlib.util.module_from_spec(spec)
        sys.modules["cfdx._workbench_double"] = mod
        spec.loader.exec_module(mod)
        return mod
    finally:
        for name, old in saved.items():
            if old is None:
                sys.modules.pop(name, None)
            else:
                sys.modules[name] = old
        sys.modules.pop("cfdx._workbench_double", None)


@pytest.fixture(scope="module")
def wb():
    return load_workbench()


class _Status:
    def __init__(self):
        self.messages = []

    def showMessage(self, message):
        self.messages.append(message)

    def currentMessage(self):
        return self.messages[-1] if self.messages else ""


class _View:
    """Renderer double with a real pipeline, mirroring gui_3d resets."""

    def __init__(self, operations=()):
        self._visualization_pipeline = VisualizationPipeline(tuple(operations))
        self._dat_dataset = None
        self._current_result = None
        self.calls = []

    def clear(self):
        self.calls.append("clear")
        self._visualization_pipeline = VisualizationPipeline()

    def remove_visualization_operation(self, index):
        self._visualization_pipeline = self._visualization_pipeline.remove(index)

    def replace_visualization_operation(self, index, operation):
        self._visualization_pipeline = self._visualization_pipeline.replace(
            index, operation
        )

    def move_visualization_operation(self, from_index, to_index):
        self._visualization_pipeline = self._visualization_pipeline.move(
            from_index, to_index
        )


def _window(wb):
    window = object.__new__(wb.CFDXWorkbenchWindow)
    window._status = _Status()
    window.statusBar = lambda: window._status
    window.setWindowTitle = lambda title: setattr(window, "_title", title)
    window._theme = "black"
    window._workspace = "setup"
    window.view3d = None
    window.viewport_placeholder = object()
    window.viewport_stack = types.SimpleNamespace(
        setCurrentWidget=lambda w: setattr(window, "_viewport_widget", w)
    )
    window.visualization_operations = _ListWidget()
    for name in (
        "remove_visualization_operation_button",
        "edit_visualization_button",
        "move_up_visualization_button",
        "move_down_visualization_button",
        "reset_visualization_button",
    ):
        setattr(window, name, _Widget())
    window.visualization_operations.currentRowChanged.connect(
        window._visualization_operation_selection_changed
    )
    return window


def _emit(dialog):
    emitted = []
    dialog.applied.connect(emitted.append)
    dialog._emit_operation()
    assert len(emitted) == 1, dialog.error_label.text()
    return emitted[0]


# --- VisualizationOperationDialog: no silent rewriting on Apply -------------


@pytest.mark.parametrize(
    "operation",
    [
        Op.slice((0.0, 0.0, -1.0)),
        Op.slice((1.0, 1.0, 0.0)),
        Op.clip((0.0, -2.0, 0.5), (1e-7, -3e12, 0.0)),
        Op.contour("p", 1),
        Op.contour("p", 500),
        Op.glyph("U", 0.0004),
        Op.glyph("U", 5000.0),
        Op.threshold("p", -2e12, 3e12),
    ],
)
def test_dialog_apply_without_edits_preserves_operation(wb, operation):
    fields = [operation.scalars] if operation.scalars else []
    dialog = wb.VisualizationOperationDialog(
        operation.kind, fields=fields, operation=operation
    )
    assert _emit(dialog) == operation


def test_dialog_preserves_field_absent_from_current_dataset(wb):
    dialog = wb.VisualizationOperationDialog(
        "contour", fields=["rho", "T"], operation=Op.contour("p", 5)
    )
    assert _emit(dialog).scalars == "p"


def test_dialog_edited_values_win_over_original(wb):
    dialog = wb.VisualizationOperationDialog(
        "glyph", fields=["U"], operation=Op.glyph("U", 0.0004)
    )
    dialog.factor_spin.setValue(2.5)
    assert _emit(dialog).factor == 2.5
    dialog = wb.VisualizationOperationDialog(
        "slice", operation=Op.slice((0.0, 0.0, -1.0))
    )
    dialog.normal_combo.setCurrentText("Y")
    assert _emit(dialog).normal == (0.0, 1.0, 0.0)


@pytest.mark.parametrize(
    "kwargs",
    [
        {"kind": None},
        {"kind": "bogus"},
        {"kind": "contour", "fields": "pressure"},
        {"kind": "contour", "fields": ["p", 3]},
        {"kind": "contour", "fields": ["p", "  "]},
        {"kind": "contour", "operation": Op.slice()},
        {"kind": "contour", "operation": "p"},
    ],
)
def test_dialog_rejects_invalid_arguments_before_building(wb, kwargs):
    with pytest.raises(ValueError):
        wb.VisualizationOperationDialog(**kwargs)


def test_dialog_deduplicates_fields(wb):
    dialog = wb.VisualizationOperationDialog("contour", fields=["p", "T", "p"])
    items = [dialog.field_combo.itemText(i) for i in range(dialog.field_combo.count())]
    assert items == ["p", "T"]


# --- Window construction ----------------------------------------------------


def test_window_rejects_session_from_another_application(wb):
    from cfdx.session import CFDXSession

    from cfdx.application import Application

    with pytest.raises(ValueError, match="does not belong"):
        wb.CFDXWorkbenchWindow(CFDXSession(), application=Application())


def test_window_subscribes_only_after_successful_build(wb, monkeypatch):
    from cfdx.application import Application

    application = Application()
    subscribed = []
    monkeypatch.setattr(
        application.events,
        "subscribe",
        lambda *args: subscribed.append(args),
    )

    def fail_build(self):
        raise RuntimeError("panel construction failed")

    monkeypatch.setattr(wb.CFDXWorkbenchWindow, "_build_toolbar", fail_build)
    with pytest.raises(RuntimeError, match="panel construction"):
        wb.CFDXWorkbenchWindow(application=application)
    assert subscribed == []


# --- Unsaved-changes guard ---------------------------------------------------


def _dirty_window(wb, answer):
    window = _window(wb)
    window.application = types.SimpleNamespace(
        dirty=True,
        session=types.SimpleNamespace(case=types.SimpleNamespace(name="new")),
        state=object(),
        properties=lambda: (),
    )
    window.properties_panel = types.SimpleNamespace(
        set_properties=lambda properties: None
    )
    wb.QMessageBox.answer = answer
    return window


def test_new_project_cancel_keeps_dirty_case(wb):
    window = _dirty_window(wb, wb.QMessageBox.StandardButton.Cancel)
    window.application.new_project = lambda: pytest.fail("must not discard")
    window._new_project()
    assert window.application.dirty


def test_new_project_save_failure_keeps_dirty_case(wb):
    window = _dirty_window(wb, wb.QMessageBox.StandardButton.Save)
    window.application.project_path = "/tmp/case.cfdx.h5"
    window.application.restart_dat = None

    def fail_save(path):
        raise OSError("disk full")

    window.application.save_project = fail_save
    window.application.new_project = lambda: pytest.fail("must not discard")
    window._new_project()
    assert "Save failed" in window._status.currentMessage()


def test_close_event_ignored_when_discard_cancelled(wb):
    window = _dirty_window(wb, wb.QMessageBox.StandardButton.Cancel)
    event = types.SimpleNamespace(
        ignored=False, ignore=lambda: setattr(event, "ignored", True)
    )
    window.closeEvent(event)
    assert event.ignored


def test_new_project_discard_proceeds_and_clears_pipeline_list(wb):
    window = _dirty_window(wb, wb.QMessageBox.StandardButton.Discard)
    window.view3d = _View([Op.slice(), Op.clip()])
    window._refresh_visualization_operations()
    window.application.new_project = lambda: None
    window.session = window.application.session
    window.case_file_panel = types.SimpleNamespace(clear=lambda: None)
    window.mesh_browser = types.SimpleNamespace(clear=lambda: None)
    window.industrial_tools = types.SimpleNamespace(
        volume_file=types.SimpleNamespace(setText=lambda text: None)
    )
    window.viewport_stack = types.SimpleNamespace(setCurrentWidget=lambda w: None)
    window.viewport_placeholder = object()
    window._refresh_setup_case = lambda: None
    window._refresh_action_availability = lambda: None
    window._refresh_operations_overview = lambda state: None
    window._new_project()
    assert window.visualization_operations.count() == 0
    wb.QMessageBox.answer = None


def test_new_project_while_running_reports_instead_of_crashing(wb):
    window = _window(wb)

    def refuse():
        raise RuntimeError("cannot replace an active session")

    window.application = types.SimpleNamespace(dirty=False, new_project=refuse)
    window._new_project()
    assert "New project failed" in window._status.currentMessage()


def _running_state():
    return types.SimpleNamespace(
        simulation_state=types.SimpleNamespace(value="RUNNING")
    )


def test_save_refused_while_running_even_via_discard_prompt(wb):
    # The Save capability is idle-only, but the unsaved-changes prompt and
    # closeEvent call _save_case directly; that path must not write the
    # case file underneath a running solver either.
    window = _window(wb)
    window._application_state = _running_state()
    window.application = types.SimpleNamespace(
        project_path="/tmp/case.cfdx.h5",
        restart_dat=None,
        save_project=lambda path: pytest.fail("must not save while running"),
    )
    assert window._save_case() is False
    assert "while a simulation is running" in window._status.currentMessage()


def test_recent_projects_disabled_while_running(wb):
    # Open is idle-only in the capability registry; the Recent menu and the
    # command palette rebuild their own actions and must not bypass it.
    window = _window(wb)
    window._application_state = _running_state()
    window._recent_project_paths = lambda: ("/tmp/a.cfdx.h5",)

    class _Menu:
        def __init__(self):
            self.items = []

        def clear(self):
            self.items = []

        def addAction(self, label):
            action = _Action(label)
            self.items.append(action)
            return action

        def addSeparator(self):
            pass

        def actions(self):
            return self.items

    window.recent_menu = _Menu()
    window._settings = _Settings()
    window._refresh_recent_menu()
    recent = window.recent_menu.items[0]
    assert not recent.isEnabled()
    assert "no simulation" in recent.statusTip()

    from cfdx.capabilities import CapabilityContext

    window._capability_actions = {}
    window._capability_context = lambda: CapabilityContext(simulation_active=True)
    window.theme_actions = {}
    window.reset_layout_action = _Action("Reset")
    window._show_command_palette()
    results = window.command_palette_results
    items = [results.item(row) for row in range(results.count())]
    recent_item = next(i for i in items if i.text().startswith("Recent project:"))
    assert "Requires:" in recent_item.text()
    assert not recent_item.data(256).isEnabled()


def test_recent_menu_escapes_ampersand_in_project_name(wb):
    # QAction text treats "&" as a mnemonic marker, so a project named
    # "R&D.cfdx.h5" would display as "RD.cfdx.h5" with a stray shortcut.
    # The menu label must double the ampersand; the stored path is raw.
    window = _window(wb)
    window._recent_project_paths = lambda: ("/tmp/R&D.cfdx.h5",)

    class _Menu:
        def __init__(self):
            self.items = []

        def clear(self):
            self.items = []

        def addAction(self, label):
            action = _Action(label)
            self.items.append(action)
            return action

        def addSeparator(self):
            pass

        def actions(self):
            return self.items

    window.recent_menu = _Menu()
    window._settings = _Settings()
    window._refresh_recent_menu()
    recent = window.recent_menu.items[0]
    assert recent.text() == "R&&D.cfdx.h5"
    assert recent.data() == "/tmp/R&D.cfdx.h5"


# --- Closing while a simulation is active -----------------------------------
#
# The solver runs in its own process group/session (SolverRunner uses
# start_new_session) with daemon monitor threads and no atexit hook, so
# closing the window without stopping it orphans the solver. The legacy
# GUI asks "Stop it before closing?" first; the workbench must too, and
# before the unsaved-changes prompt (Save is refused while running).


def _active_window(wb, answers, *, state="RUNNING", dirty=False, stop=None):
    window = _window(wb)
    window._application_state = types.SimpleNamespace(
        simulation_state=types.SimpleNamespace(value=state)
    )
    stopped = []

    def _stop():
        stopped.append(True)
        # Application.stop() publishes the STOPPED state, which the
        # window's state slot stores before closeEvent continues.
        window._application_state = types.SimpleNamespace(
            simulation_state=types.SimpleNamespace(value="STOPPED")
        )

    window.application = types.SimpleNamespace(
        dirty=dirty,
        stop=stop or _stop,
        events=types.SimpleNamespace(unsubscribe=lambda *args: None),
        project_path="/tmp/case.cfdx.h5",
        restart_dat=None,
    )
    window._event_subscriptions = ()
    window._settings = _Settings()
    wb.QMessageBox.answer = list(answers)
    wb.QMessageBox.questions = []
    return window, stopped


def _close(wb, window):
    event = types.SimpleNamespace(ignored=False)
    event.ignore = lambda: setattr(event, "ignored", True)
    try:
        window.closeEvent(event)
    finally:
        wb.QMessageBox.answer = None
    return event


@pytest.mark.parametrize("state", ["RUNNING", "PAUSED"])
def test_close_while_active_no_keeps_window_open(wb, state):
    window, stopped = _active_window(
        wb, [wb.QMessageBox.StandardButton.No], state=state
    )
    event = _close(wb, window)
    assert event.ignored
    assert stopped == []
    assert not getattr(window, "_super_closed", False)
    assert wb.QMessageBox.questions[0][0] == "Solver still running"


def test_close_while_paused_yes_stops_then_closes(wb):
    window, stopped = _active_window(
        wb, [wb.QMessageBox.StandardButton.Yes], state="PAUSED"
    )
    event = _close(wb, window)
    assert not event.ignored
    assert stopped == [True]
    assert window._super_closed


def test_close_while_running_stop_failure_keeps_window_open(wb):
    def fail_stop():
        raise RuntimeError("cannot signal solver")

    window, _ = _active_window(
        wb, [wb.QMessageBox.StandardButton.Yes], dirty=True, stop=fail_stop
    )
    event = _close(wb, window)
    assert event.ignored
    assert not getattr(window, "_super_closed", False)
    assert "Stop failed" in window._status.currentMessage()
    # The unsaved-changes prompt must not follow a failed stop.
    assert len(wb.QMessageBox.questions) == 1


def test_close_while_running_yes_then_save(wb):
    # Stop first, then the unsaved-changes prompt: Save is refused while
    # the solver runs, so prompting first would trap the close.
    window, stopped = _active_window(
        wb,
        [wb.QMessageBox.StandardButton.Yes, wb.QMessageBox.StandardButton.Save],
        dirty=True,
    )
    saved = []

    def save_project(path):
        saved.append(path)
        window.application.dirty = False

    window.application.save_project = save_project
    event = _close(wb, window)
    assert not event.ignored
    assert stopped == [True]
    assert len(saved) == 1
    assert [title for title, _ in wb.QMessageBox.questions] == [
        "Solver still running",
        "Unsaved changes",
    ]


def test_close_while_idle_asks_nothing(wb):
    window, stopped = _active_window(wb, [], state="STOPPED")
    event = _close(wb, window)
    assert not event.ignored
    assert stopped == []
    assert wb.QMessageBox.questions == []
    assert window._super_closed


# --- RuntimeError from the application layer is reported, not raised -------


@pytest.mark.parametrize(
    "invoke",
    [
        lambda w: w._undo(),
        lambda w: w._redo(),
        lambda w: w._apply_property("key", 1),
        lambda w: w._check_case(),
        lambda w: w._save_case(),
    ],
)
def test_application_runtime_errors_are_reported(wb, invoke):
    window = _window(wb)

    def boom(*args, **kwargs):
        raise RuntimeError("session is active")

    window.application = types.SimpleNamespace(
        undo=boom,
        redo=boom,
        set_property=boom,
        validate_case=boom,
        project_path="/tmp/case.cfdx.h5",
        save_project=boom,
        restart_dat=None,
    )
    invoke(window)
    assert "session is active" in window._status.currentMessage()


# --- Partial failures keep an accurate state and message --------------------


def test_open_dat_viewport_failure_reports_loaded_restart(wb, monkeypatch):
    window = _window(wb)
    window.view3d = _View([Op.slice()])
    window._refresh_visualization_operations()

    def fail_render(*args, **kwargs):
        window.view3d.clear()
        raise RuntimeError("vtk boom")

    window.view3d.load_cfdx_dat = fail_render
    loaded = types.SimpleNamespace(iteration=7, time=1.5, fields=("p",))
    window.application = types.SimpleNamespace(
        project_path="/tmp/case.cfdx.h5",
        inspect_case_file=lambda path: types.SimpleNamespace(preview_supported=True),
        load_dat=lambda path, use_for_restart=False: loaded,
        state=object(),
    )
    window._refresh_action_availability = lambda: None
    window._refresh_operations_overview = lambda state: None
    monkeypatch.setattr(
        wb.QFileDialog,
        "getOpenFileName",
        staticmethod(lambda *a, **k: ("/tmp/restart.dat", "")),
        raising=False,
    )
    window._open_dat(use_for_restart=True)
    message = window._status.currentMessage()
    assert message.startswith("DAT loaded (restart enabled), but viewport failed")
    assert window.visualization_operations.count() == 0


def test_open_case_preview_failure_reports_opened_project(wb):
    window = _window(wb)
    window.view3d = _View([Op.slice()])
    window._refresh_visualization_operations()
    summary = types.SimpleNamespace(
        is_cfdx=True,
        has_project_config=True,
        has_mesh=True,
        preview_supported=True,
        n_cells=10,
        n_faces=20,
        total_field_count=1,
        path=Path("/tmp/new.cfdx.h5"),
    )
    session = types.SimpleNamespace(case=types.SimpleNamespace(name="newcase"))
    cleared = []

    def fail_mesh(path):
        raise OSError("mesh unreadable")

    window.application = types.SimpleNamespace(
        dirty=False,
        inspect_case_file=lambda path: summary,
        open_project=lambda path: None,
        session=session,
        load_mesh=fail_mesh,
        state=object(),
    )
    window.case_file_panel = types.SimpleNamespace(set_summary=lambda s: None)
    window.mesh_browser = types.SimpleNamespace(
        set_catalog=lambda c: None, clear=lambda: cleared.append("browser")
    )
    window.industrial_tools = types.SimpleNamespace(
        volume_file=types.SimpleNamespace(setText=lambda text: None)
    )
    window.viewport_stack = types.SimpleNamespace(setCurrentWidget=lambda w: None)
    window.viewport_placeholder = object()
    window._remember_project = lambda path: None
    window._refresh_setup_case = lambda: None
    window._refresh_action_availability = lambda: None
    window._open_case_path("/tmp/new.cfdx.h5")
    assert window._status.currentMessage().startswith(
        "Project opened, but mesh preview failed"
    )
    assert cleared == ["browser"]
    assert window.view3d.calls == ["clear"]
    assert window.visualization_operations.count() == 0


def test_open_dat_renderer_type_error_is_reported_and_clears_viewport(wb, monkeypatch):
    # gui_3d raises TypeError when cell_faces/cell_offsets are not internal
    # HDF5 datasets; preview_supported does not require those datasets, so a
    # previewable case can still hit it after the DAT (and restart) loaded.
    window = _window(wb)
    window.view3d = _View([Op.slice()])
    window._refresh_visualization_operations()

    def fail_render(*args, **kwargs):
        raise TypeError("DAT preview requires an internal HDF5 cell_faces dataset")

    window.view3d.load_cfdx_dat = fail_render
    loaded = types.SimpleNamespace(iteration=7, time=1.5, fields=("p",))
    window.application = types.SimpleNamespace(
        project_path="/tmp/case.cfdx.h5",
        inspect_case_file=lambda path: types.SimpleNamespace(preview_supported=True),
        load_dat=lambda path, use_for_restart=False: loaded,
        state=object(),
    )
    window.viewport_stack = types.SimpleNamespace(
        setCurrentWidget=lambda w: setattr(window, "_viewport_widget", w)
    )
    window.viewport_placeholder = object()
    window._refresh_action_availability = lambda: None
    window._refresh_operations_overview = lambda state: None
    monkeypatch.setattr(
        wb.QFileDialog,
        "getOpenFileName",
        staticmethod(lambda *a, **k: ("/tmp/restart.dat", "")),
        raising=False,
    )
    window._open_dat(use_for_restart=True)
    message = window._status.currentMessage()
    assert message.startswith("DAT loaded (restart enabled), but viewport failed")
    assert "cell_faces" in message
    # The previous dataset must not stay on screen as if it were the new DAT.
    assert window.view3d.calls == ["clear"]
    assert window._viewport_widget is window.viewport_placeholder
    assert window.visualization_operations.count() == 0


def test_open_mesh_preview_failure_keeps_catalog_and_clears_viewport(wb, monkeypatch):
    window = _window(wb)
    window.view3d = _View([Op.slice()])
    window._refresh_visualization_operations()

    def fail_render(path):
        raise KeyError("points")

    window.view3d.load_cfdx_mesh = fail_render
    summary = types.SimpleNamespace(
        is_cfdx=True, has_mesh=True, preview_supported=True, n_cells=10
    )
    catalog = object()
    browser = []
    window.application = types.SimpleNamespace(
        inspect_case_file=lambda path: summary,
        load_mesh=lambda path: catalog,
        state=object(),
    )
    window.case_file_panel = types.SimpleNamespace(set_summary=lambda s: None)
    window.industrial_tools = types.SimpleNamespace(
        volume_file=types.SimpleNamespace(setText=lambda text: None)
    )
    window.mesh_browser = types.SimpleNamespace(
        set_catalog=browser.append, clear=lambda: browser.append("clear")
    )
    window.viewport_stack = types.SimpleNamespace(
        setCurrentWidget=lambda w: setattr(window, "_viewport_widget", w)
    )
    window.viewport_placeholder = object()
    window._refresh_action_availability = lambda: None
    window._refresh_operations_overview = lambda state: None
    monkeypatch.setattr(
        wb.QFileDialog,
        "getOpenFileName",
        staticmethod(lambda *a, **k: ("/tmp/mesh.h5", "")),
        raising=False,
    )
    window._open_mesh()
    message = window._status.currentMessage()
    assert message.startswith("Mesh catalog loaded, but 3D preview failed")
    assert browser == [catalog]
    assert window.view3d.calls == ["clear"]
    assert window._viewport_widget is window.viewport_placeholder
    assert window.visualization_operations.count() == 0


def test_open_dat_case_inspection_failure_still_loads_restart(wb, monkeypatch):
    # The case summary only feeds the viewport; a case file moved or
    # deleted after opening must not stop the DAT itself (and its
    # restart arming) from loading.
    window = _window(wb)
    window.view3d = _View([Op.slice()])
    window._refresh_visualization_operations()
    loaded = types.SimpleNamespace(iteration=7, time=1.5, fields=("p",))
    calls = []

    def fail_inspect(path):
        raise OSError("case file moved")

    def load_dat(path, use_for_restart=False):
        calls.append((path, use_for_restart))
        return loaded

    window.application = types.SimpleNamespace(
        project_path="/tmp/case.cfdx.h5",
        inspect_case_file=fail_inspect,
        load_dat=load_dat,
        state=object(),
    )
    window.viewport_stack = types.SimpleNamespace(
        setCurrentWidget=lambda w: setattr(window, "_viewport_widget", w)
    )
    window.viewport_placeholder = object()
    window._refresh_action_availability = lambda: None
    window._refresh_operations_overview = lambda state: None
    monkeypatch.setattr(
        wb.QFileDialog,
        "getOpenFileName",
        staticmethod(lambda *a, **k: ("/tmp/restart.dat", "")),
        raising=False,
    )
    window._open_dat(use_for_restart=True)
    assert calls == [("/tmp/restart.dat", True)]
    message = window._status.currentMessage()
    assert message.startswith("DAT loaded (restart enabled), but viewport failed")
    assert "case file moved" in message
    assert window.view3d.calls == ["clear"]
    assert window._viewport_widget is window.viewport_placeholder


def test_open_mesh_load_failure_keeps_previous_panel_and_volume_file(wb, monkeypatch):
    # The summary panel and volume-tile source must not describe the
    # new mesh while the catalog/browser/viewport still show the old
    # one when load_mesh rejects the file.
    window = _window(wb)
    summary = types.SimpleNamespace(
        is_cfdx=True, has_mesh=True, preview_supported=True, n_cells=10
    )

    def fail_load(path):
        raise OSError("mesh catalog unreadable")

    window.application = types.SimpleNamespace(
        inspect_case_file=lambda path: summary,
        load_mesh=fail_load,
        state=object(),
    )
    summaries = []
    volume_texts = []
    window.case_file_panel = types.SimpleNamespace(set_summary=summaries.append)
    window.industrial_tools = types.SimpleNamespace(
        volume_file=types.SimpleNamespace(setText=volume_texts.append)
    )
    window._refresh_action_availability = lambda: None
    window._refresh_operations_overview = lambda state: None
    monkeypatch.setattr(
        wb.QFileDialog,
        "getOpenFileName",
        staticmethod(lambda *a, **k: ("/tmp/mesh.h5", "")),
        raising=False,
    )
    window._open_mesh()
    assert window._status.currentMessage().startswith("Mesh error")
    assert summaries == []
    assert volume_texts == []


def test_open_case_type_error_is_reported_not_raised(wb):
    window = _window(wb)
    summary = types.SimpleNamespace(
        is_cfdx=True, has_project_config=True, has_mesh=False
    )

    def fail_open(path):
        raise TypeError("case config entry is not a mapping")

    window.application = types.SimpleNamespace(
        dirty=False,
        inspect_case_file=lambda path: summary,
        open_project=fail_open,
    )
    window._open_case_path("/tmp/bad.cfdx.h5")
    assert window._status.currentMessage().startswith("Open failed")


def _open_case_window(wb, summary, *, load_mesh=None, set_catalog=None):
    window = _window(wb)
    session = types.SimpleNamespace(case=types.SimpleNamespace(name="newcase"))
    catalog = object()
    browser = []
    volume_texts = []

    def default_load_mesh(path):
        window.application.mesh_catalog = catalog
        return catalog

    def clear_mesh_catalog():
        window.application.mesh_catalog = None
        browser.append("catalog-cleared")

    window.application = types.SimpleNamespace(
        dirty=False,
        mesh_catalog=None,
        inspect_case_file=lambda path: summary,
        open_project=lambda path: None,
        session=session,
        load_mesh=load_mesh or default_load_mesh,
        clear_mesh_catalog=clear_mesh_catalog,
        state=object(),
    )
    window.case_file_panel = types.SimpleNamespace(set_summary=lambda s: None)
    window.mesh_browser = types.SimpleNamespace(
        set_catalog=set_catalog or (lambda c: browser.append(("catalog", c))),
        clear=lambda: browser.append("clear"),
    )
    window.industrial_tools = types.SimpleNamespace(
        volume_file=types.SimpleNamespace(setText=volume_texts.append)
    )
    window._remember_project = lambda path: None
    window._refresh_setup_case = lambda: None
    window._refresh_action_availability = lambda: None
    window._refresh_operations_overview = lambda state: None
    return window, catalog, browser, volume_texts


def _project_summary(**overrides):
    values = {
        "is_cfdx": True,
        "has_project_config": True,
        "has_mesh": True,
        "preview_supported": True,
        "n_cells": 10,
        "n_faces": 20,
        "total_field_count": 1,
        "path": Path("/tmp/new.cfdx.h5"),
    }
    values.update(overrides)
    return types.SimpleNamespace(**values)


def test_open_case_rejected_interchange_keeps_previous_panel(wb):
    # A recognised CFDX file with neither a project configuration nor a
    # mesh is rejected; the case-file panel must keep describing the
    # active project, not the rejected file (same rule as _open_mesh).
    window = _window(wb)
    summaries = []
    window.case_file_panel = types.SimpleNamespace(set_summary=summaries.append)
    window.application = types.SimpleNamespace(
        dirty=False,
        inspect_case_file=lambda path: types.SimpleNamespace(
            is_cfdx=True, has_project_config=False, has_mesh=False
        ),
    )
    window._open_case_path("/tmp/empty.cfdx.h5")
    assert window._status.currentMessage().startswith("Open failed")
    assert summaries == []


def test_open_case_preview_failure_keeps_loaded_catalog_and_volume(wb):
    # The catalog loaded and is browsable; only the 3D preview failed.
    # Clearing the browser (while application.mesh_catalog stays loaded)
    # would lose the patch browser for the opened project, unlike
    # _open_mesh, which keeps catalog and browser on preview failure.
    window, catalog, browser, volume_texts = _open_case_window(wb, _project_summary())
    window.view3d = _View()

    def fail_render(path, summary=None):
        raise OSError("topology unreadable")

    window.view3d.load_cfdx_mesh = fail_render
    window._open_case_path("/tmp/new.cfdx.h5")
    assert window._status.currentMessage().startswith(
        "Project opened, but mesh preview failed"
    )
    assert browser == [("catalog", catalog)]
    assert window.application.mesh_catalog is catalog
    assert volume_texts == ["/tmp/new.cfdx.h5"]
    assert window.view3d.calls == ["clear"]


def test_open_case_preview_refreshes_overview_with_loaded_catalog(wb):
    # open_project publishes state before load_mesh runs, so the
    # overview snapshot taken then says no catalog is loaded; without a
    # refresh after load_mesh (as _open_mesh does) the overview mesh
    # provenance stays wrong for the opened project.
    window, _catalog, _browser, _volume_texts = _open_case_window(
        wb, _project_summary()
    )
    window.view3d = _View()
    window.view3d.load_cfdx_mesh = lambda path, summary=None: None
    overview_catalog_loaded = []
    window._refresh_operations_overview = lambda state: overview_catalog_loaded.append(
        window.application.mesh_catalog is not None
    )
    window._open_case_path("/tmp/new.cfdx.h5")
    assert overview_catalog_loaded == [True]


def test_open_case_catalog_display_failure_clears_catalog_and_volume(wb):
    # load_mesh stored the catalog on the application before the browser
    # rejected it; the handler must not leave application.mesh_catalog
    # (and the volume-tile source) describing a mesh no panel shows.
    def fail_catalog(catalog):
        raise ValueError("duplicate patch id")

    window, _catalog, browser, volume_texts = _open_case_window(
        wb, _project_summary(), set_catalog=fail_catalog
    )
    window.view3d = _View()
    window._open_case_path("/tmp/new.cfdx.h5")
    assert window._status.currentMessage().startswith(
        "Project opened, but mesh preview failed"
    )
    assert browser == ["clear", "catalog-cleared"]
    assert window.application.mesh_catalog is None
    assert volume_texts == [""]


def test_open_case_without_mesh_clears_volume_source(wb):
    window, _catalog, browser, volume_texts = _open_case_window(
        wb, _project_summary(has_mesh=False, preview_supported=False)
    )
    window._open_case_path("/tmp/new.cfdx.h5")
    assert "no embedded mesh topology" in window._status.currentMessage()
    assert browser == ["clear"]
    assert volume_texts == [""]


def test_open_case_progressive_mesh_sets_volume_source(wb):
    # Mirrors _open_mesh's metadata-only branch: the volume-tile source
    # follows the opened project's mesh even without a full preview.
    window, _catalog, browser, volume_texts = _open_case_window(
        wb, _project_summary(preview_supported=False)
    )
    window.view3d = _View()
    queued = []
    window.view3d.load_progressive_surface = lambda path, summary=None: queued.append(
        path
    )
    window._open_case_path("/tmp/new.cfdx.h5")
    assert "surface-only preview queued" in window._status.currentMessage()
    assert browser == ["clear"]
    assert volume_texts == ["/tmp/new.cfdx.h5"]
    assert queued == ["/tmp/new.cfdx.h5"]


def test_new_project_clears_volume_source(wb):
    # The volume-tile source follows the loaded mesh (_open_mesh sets
    # it); a new empty project must not keep pointing at the old mesh.
    window = _window(wb)
    volume_texts = []
    window.application = types.SimpleNamespace(
        dirty=False,
        new_project=lambda: None,
        session=types.SimpleNamespace(case=types.SimpleNamespace(name="untitled")),
        state=object(),
        properties=lambda: (),
    )
    window.case_file_panel = types.SimpleNamespace(clear=lambda: None)
    window.mesh_browser = types.SimpleNamespace(clear=lambda: None)
    window.industrial_tools = types.SimpleNamespace(
        volume_file=types.SimpleNamespace(setText=volume_texts.append)
    )
    window.properties_panel = types.SimpleNamespace(
        set_properties=lambda properties: None
    )
    window._refresh_setup_case = lambda: None
    window._refresh_action_availability = lambda: None
    window._refresh_operations_overview = lambda state: None
    window._new_project()
    assert volume_texts == [""]


def test_results_changed_updates_state_without_complete_frame(wb):
    window = _window(wb)
    window.view3d = _View([Op.slice()])
    window._refresh_visualization_operations()
    window.view3d._visualization_pipeline = VisualizationPipeline()
    window._application_state = object()
    refreshed = []
    window._refresh_operations_overview = lambda state: None
    window._refresh_action_availability = lambda: refreshed.append(True)
    state = types.SimpleNamespace(
        results=types.SimpleNamespace(selected_frame=None, selected_field=None)
    )
    window._results_changed(types.SimpleNamespace(state=state))
    assert window._application_state is state
    assert refreshed == [True]
    assert window.visualization_operations.count() == 0


# --- Visualization pipeline list --------------------------------------------


def test_refresh_preserves_selected_operation_row(wb):
    window = _window(wb)
    window.view3d = _View([Op.slice(), Op.clip()])
    window._refresh_visualization_operations()
    window.visualization_operations.setCurrentRow(1)
    window._refresh_visualization_operations()
    assert window.visualization_operations.currentRow() == 1
    assert window.remove_visualization_operation_button.isEnabled()


@pytest.mark.parametrize("invoke", ["remove", "move", "edit"])
def test_stale_operation_index_is_reported_not_raised(wb, invoke):
    window = _window(wb)
    window.view3d = _View([Op.slice()])
    window.visualization_operations.addItem(_ListItem("1. slice"))  # no index data
    window.visualization_operations._row = 0
    {
        "remove": window._remove_visualization_operation,
        "move": lambda: window._move_visualization_operation(1),
        "edit": window._edit_visualization_operation,
    }[invoke]()
    assert "stale operation selection" in window._status.currentMessage()


def test_modeless_edit_refuses_when_pipeline_moved(wb):
    window = _window(wb)
    window.view3d = _View([Op.contour("p", 3), Op.slice(), Op.clip()])
    window._refresh_visualization_operations()
    window.visualization_operations.setCurrentRow(1)
    window._postprocess_fields = lambda *, vector: []
    window._edit_visualization_operation()
    dialog = window.visualization_operation_dialog
    # Another operation is removed while the modeless editor is open; the
    # captured index now points at the clip operation.
    window.view3d.remove_visualization_operation(0)
    dialog._emit_operation()
    assert window.view3d._visualization_pipeline.operations == (
        Op.slice(),
        Op.clip(),
    )
    assert "pipeline changed while editing" in window._status.currentMessage()


def test_apply_rejects_mode_kind_mismatch(wb):
    window = _window(wb)
    calls = []
    window.view3d = types.SimpleNamespace(
        contour=lambda scalars, isosurfaces: calls.append(scalars)
    )
    window._apply_visualization_operation("contour", Op.threshold("p", 0, 1))
    assert calls == []
    assert "does not match" in window._status.currentMessage()


# --- Command palette ----------------------------------------------------------


def test_command_palette_keeps_open_for_unavailable_command(wb):
    from cfdx.capabilities import CapabilityContext

    window = _window(wb)
    action = _Action("Run")
    action.setObjectName("workbench.action.run")
    action.setEnabled(False)
    window._capability_actions = {"workbench.action.run": action}
    window._capability_context = lambda: CapabilityContext(simulation_active=True)
    window.theme_actions = {}
    window._recent_project_paths = lambda: ()
    window.reset_layout_action = _Action("Reset")
    window._show_command_palette()
    results = window.command_palette_results
    assert "Requires:" in results.item(0).text()
    results.setCurrentRow(0)
    results.itemActivated.emit(results.item(0))
    assert not window.command_palette_dialog.accepted


# --- Saved layout restore: corrupt QSettings must not block startup ---------


def _layout_window(wb, values, fail_geometry=False):
    window = _window(wb)
    settings = _Settings()
    settings._values.update(values)
    window._settings = settings
    calls = []

    def restore_geometry(blob):
        calls.append(("geometry", blob))
        if fail_geometry:
            raise TypeError("restoreGeometry(): unexpected type")
        return True

    window.restoreGeometry = restore_geometry
    window.restoreState = lambda blob: calls.append(("dock_state", blob)) or True
    return window, settings, calls


@pytest.mark.parametrize(
    "corrupt", ["corrupt", 42, 1.5, True, ["x"], {"a": 1}, (b"x",)]
)
def test_corrupt_geometry_type_ignored_valid_dock_still_restored(wb, corrupt):
    dock = _ByteArray(b"dock")
    window, settings, calls = _layout_window(
        wb, {"geometry": corrupt, "dock_state": dock}
    )
    window._restore_layout()  # must not raise TypeError in the constructor
    assert calls == [("dock_state", dock)]
    assert "geometry" not in settings._values
    assert settings._values["dock_state"] is dock
    assert "invalid saved panel layout" in window._status.currentMessage()


@pytest.mark.parametrize("corrupt", ["corrupt", 42, ["x"], {"a": 1}])
def test_corrupt_dock_state_type_ignored_valid_geometry_still_restored(wb, corrupt):
    geometry = _ByteArray(b"geo")
    window, settings, calls = _layout_window(
        wb, {"geometry": geometry, "dock_state": corrupt}
    )
    window._restore_layout()
    assert calls == [("geometry", geometry)]
    assert "dock_state" not in settings._values
    assert settings._values["geometry"] is geometry


def test_valid_layout_blobs_passed_through_unchanged(wb):
    geometry, dock = _ByteArray(b"geo"), _ByteArray(b"dock")
    window, settings, calls = _layout_window(
        wb, {"geometry": geometry, "dock_state": dock}
    )
    window._restore_layout()
    assert calls == [("geometry", geometry), ("dock_state", dock)]
    assert calls[0][1] is geometry and calls[1][1] is dock
    assert settings._values == {"geometry": geometry, "dock_state": dock}
    assert window._status.messages == []


def test_bytes_layout_blobs_are_converted_to_qbytearray(wb):
    window, _settings, calls = _layout_window(
        wb, {"geometry": b"geo", "dock_state": bytearray(b"dock")}
    )
    window._restore_layout()
    assert calls == [
        ("geometry", _ByteArray(b"geo")),
        ("dock_state", _ByteArray(b"dock")),
    ]
    assert all(type(blob) is _ByteArray for _key, blob in calls)


def test_layout_blob_subclasses_are_not_trusted(wb):
    class HostileBlob(_ByteArray):
        pass

    class HostileBytes(bytes):
        pass

    window, settings, calls = _layout_window(
        wb, {"geometry": HostileBlob(b"geo"), "dock_state": HostileBytes(b"dock")}
    )
    window._restore_layout()
    assert calls == []
    assert settings._values == {}


@pytest.mark.parametrize(
    "values",
    [
        {},
        {"geometry": None, "dock_state": None},
        {"geometry": b"", "dock_state": _ByteArray(b"")},
    ],
)
def test_absent_or_empty_layout_is_a_no_op(wb, values):
    window, settings, calls = _layout_window(wb, values)
    window._restore_layout()
    assert calls == []
    assert settings._values == values
    assert window._status.messages == []


def test_restore_failure_does_not_block_the_other_key(wb):
    dock = _ByteArray(b"dock")
    window, settings, calls = _layout_window(
        wb,
        {"geometry": _ByteArray(b"geo"), "dock_state": dock},
        fail_geometry=True,
    )
    window._restore_layout()
    assert calls == [("geometry", _ByteArray(b"geo")), ("dock_state", dock)]
    assert "geometry" not in settings._values
    assert settings._values["dock_state"] is dock


# --- Theme switch: one failing panel must not block the others -------------


class _ThemePanel:
    def __init__(self, name, calls, failure=None):
        self._name = name
        self._calls = calls
        self._failure = failure

    def apply_theme(self, theme):
        self._calls.append((self._name, theme))
        if self._failure is not None:
            raise self._failure


def _theme_window(wb, monkeypatch, failures=None):
    failures = failures or {}
    window = _window(wb)
    window._settings = _Settings()
    window.theme_switcher = _Widget()
    window.theme_actions = {key: _Action(key) for key in ("black", "graphite", "light")}
    calls = []
    monkeypatch.setattr(
        wb,
        "apply_workbench_theme",
        lambda _window, theme: calls.append(("shell", theme)),
    )

    def set_background(color):
        calls.append(("view3d", color))
        if "view3d" in failures:
            raise failures["view3d"]

    window.view3d = types.SimpleNamespace(set_workbench_background=set_background)
    for name in ("run_panel", "probes_panel", "overview_panel"):
        setattr(window, name, _ThemePanel(name, calls, failures.get(name)))
    window.workflow_tree = object()
    window._application_state = object()
    window._refresh_workflow = lambda _state: calls.append(("refresh_workflow",))
    window._refresh_operations_overview = lambda _state: calls.append(
        ("refresh_overview",)
    )
    return window, calls


def test_theme_switch_nominal_order_and_no_message(wb, monkeypatch):
    window, calls = _theme_window(wb, monkeypatch)
    window._apply_theme("light")
    assert calls == [
        ("shell", "light"),
        ("view3d", "#F5F7FA"),
        ("run_panel", "light"),
        ("probes_panel", "light"),
        ("overview_panel", "light"),
        ("refresh_workflow",),
        ("refresh_overview",),
    ]
    assert window._theme == "light"
    assert window._settings._values == {"appearance/theme": "light"}
    assert window.theme_switcher.text() == "Theme: Light"
    assert window._status.messages == []


def test_theme_panel_failure_does_not_block_later_panels(wb, monkeypatch):
    window, calls = _theme_window(
        wb, monkeypatch, {"run_panel": RuntimeError("plot styling exploded")}
    )
    window._apply_theme("light")  # must not raise out of the Qt slot
    assert ("probes_panel", "light") in calls
    assert ("overview_panel", "light") in calls
    assert ("refresh_workflow",) in calls
    assert ("refresh_overview",) in calls
    # The shell theme was applied and the user's choice stays persisted;
    # the failure is reported instead of leaving a half-themed window
    # behind a raw exception.
    assert window._theme == "light"
    assert window._settings._values == {"appearance/theme": "light"}
    assert window.theme_actions["light"].isChecked()
    message = window._status.currentMessage()
    assert "run panel" in message
    assert "plot styling exploded" in message


def test_theme_all_surfaces_failing_still_refreshes_and_reports(wb, monkeypatch):
    window, calls = _theme_window(
        wb,
        monkeypatch,
        {
            "view3d": RuntimeError("vtk background refused"),
            "run_panel": TypeError("plot must provide callable setBackground"),
            "probes_panel": KeyError("missing series"),
            "overview_panel": ValueError("unsupported CFDX theme"),
        },
    )
    window._apply_theme("graphite")
    assert ("refresh_workflow",) in calls
    assert ("refresh_overview",) in calls
    assert window._theme == "graphite"
    assert window._settings._values == {"appearance/theme": "graphite"}
    message = window._status.currentMessage()
    for label in ("3D view", "run panel", "probes panel", "overview panel"):
        assert label in message


def test_theme_panel_failure_without_persist_or_status_bar(wb, monkeypatch):
    # Constructor path: persist=False, and reporting must never become
    # the startup failure if the status bar is unavailable.
    window, calls = _theme_window(
        wb, monkeypatch, {"probes_panel": RuntimeError("redraw failed")}
    )
    window.statusBar = lambda: None
    window._apply_theme("light", persist=False)
    assert window._settings._values == {}
    assert ("overview_panel", "light") in calls


# --- State refresh: diagnostics the setup panel rejects must not crash it --
#
# The application/workflow layer accepts diagnostics in looser forms than
# the setup panel (mapping entries, unknown-path entries kept in state,
# "critical" severity): build_workflow_state paints them and
# Application.set_diagnostics commits them.  CaseSetupPanel.set_diagnostics
# requires severity/code/message/path attributes and raises ValueError
# otherwise, so an unguarded call in _state_changed escaped the Qt slot on
# every publish and skipped the action-availability refresh after it.


class _SetupPanelDouble:
    """Faithful to CaseSetupPanel.set_diagnostics validation-before-mutation."""

    def __init__(self):
        self.shown = None

    def set_diagnostics(self, diagnostics):
        diagnostics = tuple(diagnostics)
        for item in diagnostics:
            if (
                getattr(item, "severity", None) not in {"info", "warning", "error"}
                or not isinstance(getattr(item, "code", None), str)
                or not isinstance(getattr(item, "message", None), str)
                or not isinstance(getattr(item, "path", None), str)
            ):
                raise ValueError(
                    "each diagnostic needs severity, code, message and path"
                )
        self.shown = diagnostics


def _state_window(wb, diagnostics):
    from cfdx.application import Application, ApplicationStateChanged

    window = _window(wb)
    calls = []
    window._refresh_operations_overview = lambda _state: calls.append("overview")
    window._refresh_workflow = lambda _state: calls.append("workflow")
    window._refresh_properties = lambda: calls.append("properties")
    window._refresh_action_availability = lambda: calls.append("actions")
    window.setup_panel = _SetupPanelDouble()
    # Real producer: set_diagnostics commits and publishes; capture the
    # exact state the slot would receive, without a subscriber attached.
    state = Application().set_diagnostics(diagnostics)
    return window, calls, ApplicationStateChanged(state)


@pytest.mark.parametrize(
    "diagnostics",
    [
        [{"path": "mesh.x", "severity": "error", "message": "e"}],
        [object()],
        [
            types.SimpleNamespace(
                severity="critical", code="C", message="m", path="mesh.x"
            )
        ],
    ],
)
def test_state_changed_survives_panel_rejected_diagnostics(wb, diagnostics):
    window, calls, event = _state_window(wb, diagnostics)
    window._state_changed(event)  # must not raise out of the Qt slot
    assert calls == ["overview", "workflow", "properties", "actions"]
    assert window.setup_panel.shown is None  # previous feedback untouched
    assert "diagnostic" in window._status.currentMessage().lower()


def test_state_changed_forwards_valid_diagnostics(wb):
    from cfdx.setup_model import SetupDiagnostic

    diagnostic = SetupDiagnostic("error", "X", "density is invalid", "materials.air")
    window, calls, event = _state_window(wb, [diagnostic])
    window._state_changed(event)
    assert calls == ["overview", "workflow", "properties", "actions"]
    assert window.setup_panel.shown == (diagnostic,)
    assert window._status.currentMessage().startswith("State: ")


# --- Workspace selection and operations overview must fail closed ----------
#
# _set_workspace already fell back to "setup" for an unknown name, but an
# unhashable value (list/dict) or a hostile str subclass raised out of the
# navigation slot instead.  Every real producer emits an exact str
# (toolbar/quickstart constants, str(settings value), the overview panel's
# validated navigation), so anything else is the same invalid input.
#
# The overview model is stricter than the layers feeding it: a case file
# may legally carry a blank name (case_io accepts clean blank text,
# ProjectState allows an empty name), yet OperationsOverview requires
# clean non-empty project text.  _refresh_operations_overview let that
# rejection escape, so the constructor never opened the window and the
# state slot skipped workflow/properties/action refreshes on every
# publish.  The panel validates before mutating, so isolating the
# refresh keeps the previous snapshot and indicators untouched.


class _HostileWorkspaceStr(str):
    def __hash__(self):
        raise RuntimeError("hostile hash")


def _workspace_window(wb):
    window = _window(wb)
    window._docks = {
        name: _Widget()
        for name in (
            "workbench.dock.workflow",
            "workbench.dock.overview",
            "workbench.dock.setup",
            "workbench.dock.monitor",
            "workbench.dock.results",
        )
    }
    window.workspace_actions = {
        key: _Action()
        for key in ("overview", "setup", "mesh", "run", "analyze", "validate")
    }
    return window


@pytest.mark.parametrize(
    "workspace",
    [
        ["run"],
        {"workspace": "run"},
        None,
        42,
        b"run",
        "bogus",
        _HostileWorkspaceStr("run"),
        type("WorkspaceStr", (str,), {})("run"),
    ],
)
def test_set_workspace_invalid_value_falls_back_to_setup(wb, workspace):
    window = _workspace_window(wb)
    window._set_workspace("run")
    assert window._workspace == "run"
    window._set_workspace(workspace)  # must not raise out of the slot
    assert window._workspace == "setup"
    assert type(window._workspace) is str
    assert window._docks["workbench.dock.setup"].isHidden() is False
    assert window._docks["workbench.dock.overview"].isHidden() is True
    assert window.workspace_actions["setup"].isChecked() is True
    assert window.workspace_actions["run"].isChecked() is False


def test_set_workspace_valid_names_still_apply(wb):
    window = _workspace_window(wb)
    window._set_workspace("overview")
    assert window._workspace == "overview"
    assert window._docks["workbench.dock.overview"].isHidden() is False
    assert window._docks["workbench.dock.results"].isHidden() is True
    assert window.workspace_actions["overview"].isChecked() is True


class _OverviewPanelDouble:
    """Faithful to OperationsOverviewPanel.update_state validation order."""

    def __init__(self):
        self.snapshot = None

    def update_state(self, state, *, run=None, mesh_catalog_loaded=False):
        from cfdx.operations_overview import build_operations_overview

        # The real panel builds and validates the snapshot before
        # mutating any widget; a rejection leaves the old snapshot.
        self.snapshot = build_operations_overview(
            state, run=run, mesh_catalog_loaded=mesh_catalog_loaded
        )


def _overview_window(wb, application):
    window = _window(wb)
    window.application = application
    window.overview_panel = _OverviewPanelDouble()
    window.setup_indicator = _Widget("Setup: previous")
    window.solver_indicator = _Widget("Solver: previous")
    return window


def test_refresh_operations_overview_nominal(wb):
    from cfdx.application import Application

    application = Application()
    window = _overview_window(wb, application)
    window._refresh_operations_overview(application.state)
    assert window.overview_panel.snapshot is not None
    assert window.setup_indicator.text() == "Setup: unchecked"
    assert window.solver_indicator.text() == "Solver: unverified"


@pytest.mark.parametrize("name", ["", "   ", " \n"])
def test_refresh_operations_overview_blank_project_name_is_isolated(wb, name):
    from cfdx.case import Case
    from cfdx.session import CFDXSession

    from cfdx.application import Application

    window = _overview_window(wb, Application())
    window._refresh_operations_overview(window.application.state)
    previous_snapshot = window.overview_panel.snapshot
    assert previous_snapshot is not None
    # Real producer: a loaded case may carry a blank name; the state is
    # valid for the application layer but rejected by the overview model.
    application = Application(CFDXSession(case=Case(name=name)))
    window.application = application
    window._refresh_operations_overview(application.state)  # must not raise
    assert window.overview_panel.snapshot is previous_snapshot
    assert window.setup_indicator.text() == "Setup: unchecked"
    assert window.solver_indicator.text() == "Solver: unverified"
    assert "overview" in window._status.currentMessage().lower()


def test_state_changed_survives_overview_rejected_state(wb):
    from cfdx.case import Case
    from cfdx.session import CFDXSession

    from cfdx.application import Application, ApplicationStateChanged

    application = Application(CFDXSession(case=Case(name="")))
    window = _overview_window(wb, application)
    calls = []
    window._refresh_workflow = lambda _state: calls.append("workflow")
    window._refresh_properties = lambda: calls.append("properties")
    window._refresh_action_availability = lambda: calls.append("actions")
    window.setup_panel = _SetupPanelDouble()
    window._state_changed(ApplicationStateChanged(application.state))
    assert calls == ["workflow", "properties", "actions"]
    assert window.overview_panel.snapshot is None
    assert window._status.currentMessage().startswith("State: ")


# --- Entry points and slots must fail closed, never leak or half-apply ------
#
# The workbench is the composition root: every QAction/signal slot below is
# reached from Qt, where a leaked exception aborts the refresh sequence that
# follows it and can leave panels describing different projects.  The
# constructor likewise silently replaced a falsy session/application with a
# fresh one (``session or CFDXSession()``), opening a different case than
# the caller asked for.


def _hostile_fields():
    yield "p"
    raise RuntimeError("boom")


@pytest.mark.parametrize(
    "kwargs",
    [
        {"kind": ["contour"]},
        {"kind": "contour", "fields": ["p\u202e"]},
        {"kind": "contour", "fields": ["p" * 5000]},
        {"kind": "contour", "fields": _hostile_fields()},
    ],
)
def test_dialog_rejects_hostile_kind_and_fields(wb, kwargs):
    with pytest.raises(ValueError):
        wb.VisualizationOperationDialog(**kwargs)


def test_dialog_rejects_subclass_and_tampered_operation(wb):
    class SubOperation(Op):
        pass

    with pytest.raises(ValueError):
        wb.VisualizationOperationDialog(
            "contour", fields=["p"], operation=SubOperation("contour", scalars="p")
        )
    operation = Op.glyph("U", 2.0)
    object.__setattr__(operation, "factor", "bad")
    with pytest.raises(ValueError):
        wb.VisualizationOperationDialog("glyph", fields=["U"], operation=operation)


def test_dialog_apply_subscriber_failure_is_contained(wb):
    dialog = wb.VisualizationOperationDialog("slice")
    dialog.applied.connect(
        lambda operation: (_ for _ in ()).throw(RuntimeError("renderer boom"))
    )
    dialog._emit_operation()  # must not raise out of the Apply slot
    assert "renderer boom" in dialog.error_label.text()


@pytest.mark.parametrize(
    "kwargs",
    [
        {"session": 0},
        {"session": ""},
        {"session": object()},
        {"application": 0},
        {"application": object()},
    ],
)
def test_window_rejects_falsy_or_wrong_session_application(wb, kwargs):
    with pytest.raises((TypeError, ValueError), match="session|application"):
        wb.CFDXWorkbenchWindow(**kwargs)


def test_new_project_refresh_failure_does_not_block_other_resets(wb):
    window = _window(wb)
    calls = []
    window.application = types.SimpleNamespace(
        dirty=False,
        new_project=lambda: calls.append("new"),
        session=types.SimpleNamespace(
            case=types.SimpleNamespace(name="fresh\u202e" + "x" * 500)
        ),
        state=object(),
        properties=lambda: (),
    )
    window.session = window.application.session
    window._refresh_setup_case = lambda: (_ for _ in ()).throw(
        RuntimeError("setup boom")
    )
    window.case_file_panel = types.SimpleNamespace(
        clear=lambda: calls.append("case_file")
    )
    window.mesh_browser = types.SimpleNamespace(clear=lambda: calls.append("mesh"))
    window.industrial_tools = types.SimpleNamespace(
        volume_file=types.SimpleNamespace(
            setText=lambda text: calls.append(("volume", text))
        )
    )
    window._refresh_action_availability = lambda: calls.append("actions")
    window._refresh_operations_overview = lambda state: calls.append("overview")
    window._refresh_visualization_operations = lambda: calls.append("viz")
    window._refresh_properties = lambda: calls.append("properties")
    window._new_project()  # must not raise out of the slot
    assert calls[0] == "new"
    for expected in ("case_file", "mesh", "actions", "overview", "viz", "properties"):
        assert expected in calls
    assert ("volume", "") in calls
    assert "setup boom" in window._status.currentMessage()
    assert "\u202e" not in window._title
    assert len(window._title) <= 300


def test_save_recent_failure_still_reports_saved(wb):
    window = _window(wb)
    window._simulation_active = lambda: False
    window.application = types.SimpleNamespace(
        project_path="/tmp/case.cfdx.h5",
        save_project=lambda path: None,
        restart_dat=None,
    )
    window.session = types.SimpleNamespace(case=types.SimpleNamespace(name="case"))
    window._settings = types.SimpleNamespace(
        value=lambda *a: (_ for _ in ()).throw(OSError("settings unreadable")),
        setValue=lambda *a: (_ for _ in ()).throw(OSError("settings unwritable")),
    )
    assert window._save_case() is True
    assert window._status.currentMessage().startswith("Case saved")


def test_simple_slots_report_wider_error_family(wb, monkeypatch):
    window = _window(wb)
    window.application = types.SimpleNamespace(
        run=lambda: (_ for _ in ()).throw(TypeError("bad command")),
        stop=lambda: (_ for _ in ()).throw(ImportError("h5py missing")),
        validate_case=lambda: (_ for _ in ()).throw(KeyError("missing")),
        open_results=lambda directory: (_ for _ in ()).throw(
            TypeError("bad directory")
        ),
    )
    window._run()
    assert "bad command" in window._status.currentMessage()
    window._stop()
    assert "h5py missing" in window._status.currentMessage()
    window._check_case()
    assert "missing" in window._status.currentMessage()
    monkeypatch.setattr(
        wb.QFileDialog,
        "getExistingDirectory",
        staticmethod(lambda *a, **k: "/tmp/results"),
        raising=False,
    )
    window._open_results_directory()
    assert "bad directory" in window._status.currentMessage()
    window.view3d = types.SimpleNamespace(
        load_progressive_volume=lambda *a, **k: (_ for _ in ()).throw(
            TypeError("bad tile")
        )
    )
    window._show_volume_partition("mesh.h5", "0", 10, None)
    assert "bad tile" in window._status.currentMessage() or "refused" in (
        window._status.currentMessage()
    )


@pytest.mark.parametrize(
    "selection",
    [
        None,
        types.SimpleNamespace(kind=["patch"], stable_id="patch:0", index=0, name="x"),
        types.SimpleNamespace(kind="patch", stable_id="patch:0", index=0, name="x"),
    ],
)
def test_mesh_selection_failures_are_contained(wb, selection):
    window = _window(wb)
    window.application = types.SimpleNamespace(
        select=lambda *a: (_ for _ in ()).throw(ValueError("label rejected"))
    )
    window._mesh_selection_changed(selection)  # must not raise
    if selection is not None and selection.kind == "patch":
        assert "label rejected" in window._status.currentMessage()


def test_workflow_selection_failure_is_contained(wb):
    window = _window(wb)
    item = _ListItem("Setup  [ ]")
    item.setData(256, ["not", "text"])
    item.setData(257, "setup")
    window.workflow_tree = types.SimpleNamespace(selectedItems=lambda: [item])
    window.application = types.SimpleNamespace(
        select=lambda *a: (_ for _ in ()).throw(TypeError("bad selection"))
    )
    window._selection_changed()  # must not raise
    assert window._status.messages


def test_state_changed_surface_failures_do_not_skip_later_refreshes(wb):
    window, calls, event = _state_window(wb, [])
    window._refresh_workflow = lambda _state: (_ for _ in ()).throw(
        RuntimeError("workflow boom")
    )
    window._refresh_properties = lambda: (_ for _ in ()).throw(
        RuntimeError("properties boom")
    )
    window._state_changed(event)  # must not raise
    assert "actions" in calls
    assert "boom" in window._status.currentMessage()


def test_results_changed_renderer_and_refresh_failures_are_contained(wb):
    from cfdx.application import Application, ResultsChanged

    window = _window(wb)
    application = Application()
    calls = []
    window._refresh_operations_overview = lambda state: calls.append("overview")
    window._refresh_action_availability = lambda: (_ for _ in ()).throw(
        RuntimeError("actions boom")
    )
    window._refresh_visualization_operations = lambda: calls.append("viz")
    window.view3d = types.SimpleNamespace(
        load=lambda path: (_ for _ in ()).throw(ImportError("h5py missing")),
        set_field=lambda field: None,
    )
    # No complete frame: only the refresh isolation is exercised here; the
    # renderer ImportError path is covered by the frame case below.
    window._results_changed(ResultsChanged(application.state))
    assert calls == ["overview", "viz"]


def test_visualization_refresh_tampered_operation_keeps_previous_list(wb):
    window = _window(wb)
    window.view3d = _View([Op.glyph("U", 2.0)])
    window._refresh_visualization_operations()
    assert window.visualization_operations.count() == 1
    object.__setattr__(
        window.view3d._visualization_pipeline.operations[0], "factor", "bad"
    )
    window._refresh_visualization_operations()  # must not raise or clear first
    assert window.visualization_operations.count() == 1
    assert window._status.messages


def test_apply_visualization_rejects_subclass_and_bad_mode(wb):
    class SubOperation(Op):
        pass

    window = _window(wb)
    applied = []
    window.view3d = types.SimpleNamespace(
        contour=lambda *a, **k: applied.append(a),
        _visualization_pipeline=VisualizationPipeline(),
    )
    window._apply_visualization_operation(
        "contour", SubOperation("contour", scalars="p")
    )
    window._apply_visualization_operation(["contour"], Op.contour("p"))
    assert applied == []
    assert window._status.messages


def test_postprocess_fields_skip_hostile_entries_and_bad_mode(wb):
    window = _window(wb)

    class BadShape:
        @property
        def shape(self):
            raise RuntimeError("shape boom")

    window.view3d = types.SimpleNamespace(
        _dataset=lambda: types.SimpleNamespace(
            point_data={
                "p": types.SimpleNamespace(shape=(10,)),
                "bad\u202e": types.SimpleNamespace(shape=(10,)),
                "broken": BadShape(),
                "vector": types.SimpleNamespace(shape=(10, 3)),
            },
            cell_data={},
        )
    )
    assert window._postprocess_fields(vector=False) == ["p"]
    assert window._postprocess_fields(vector=True) == ["vector"]
    window._postprocess(["contour"])  # must not raise
    assert window._status.messages


def test_theme_invalid_shell_and_persist_failures_are_contained(wb, monkeypatch):
    window, calls = _theme_window(wb, monkeypatch)
    window._apply_theme("bogus")
    assert window._theme == "black"
    assert calls == []
    assert window._status.messages

    window, calls = _theme_window(wb, monkeypatch)
    monkeypatch.setattr(
        wb,
        "apply_workbench_theme",
        lambda _window, theme: (_ for _ in ()).throw(RuntimeError("shell boom")),
    )
    window._apply_theme("light")
    assert window._theme == "black"
    assert window._settings._values == {}
    assert "shell boom" in window._status.currentMessage()

    window, calls = _theme_window(wb, monkeypatch)
    window._settings = types.SimpleNamespace(
        setValue=lambda *a: (_ for _ in ()).throw(OSError("disk full"))
    )
    window._refresh_workflow = lambda _state: (_ for _ in ()).throw(
        RuntimeError("workflow boom")
    )
    window._apply_theme("light")
    assert window._theme == "light"
    assert ("probes_panel", "light") in calls
    assert ("refresh_overview",) in calls
    assert "disk full" in window._status.currentMessage()


def test_reset_layout_failures_are_contained(wb):
    window = _window(wb)
    window._default_dock_state = object()
    window.restoreState = lambda state: False
    window.resize = lambda *a: None
    window._set_workspace = lambda workspace: None
    window._settings = types.SimpleNamespace(
        remove=lambda key: (_ for _ in ()).throw(OSError("settings boom"))
    )
    window.statusBar = lambda: None
    window._reset_layout()  # must not raise


def test_confirm_discard_unknown_answer_fails_closed(wb):
    window = _dirty_window(wb, wb.QMessageBox.StandardButton.No)
    assert window._confirm_discard_changes() is False
    wb.QMessageBox.answer = None


def test_undo_refresh_failure_still_reports_undone(wb):
    window = _window(wb)
    window.application = types.SimpleNamespace(undo=lambda: "edit label")
    window._refresh_properties = lambda: (_ for _ in ()).throw(
        RuntimeError("properties boom")
    )
    window._undo()  # must not raise; the undo itself succeeded
    assert "Undid: edit label" in window._status.currentMessage()


def test_setup_changed_and_properties_refresh_failures_are_contained(wb):
    window = _window(wb)
    window.application = types.SimpleNamespace(
        project_path=None,
        set_project_path=lambda *a, **k: (_ for _ in ()).throw(
            RuntimeError("state boom")
        ),
        properties=lambda: (),
    )
    window._setup_changed()  # must not raise
    window.properties_panel = types.SimpleNamespace(
        set_properties=lambda properties: (_ for _ in ()).throw(
            RuntimeError("panel boom")
        )
    )
    window._refresh_properties()  # must not raise
    assert window._status.messages


def test_cell_overlay_failures_are_contained(wb):
    window = _window(wb)
    window.view3d = types.SimpleNamespace(
        show_full_cell_map=lambda payload: None,
        clear_full_cell_map=lambda: (_ for _ in ()).throw(RuntimeError("clear boom")),
        show_cell_hotspots=lambda *a: None,
        clear_cell_hotspots=lambda: None,
    )
    window._show_full_cell_map([])  # payload formatting must not leak
    frame = types.SimpleNamespace(iteration=1, cells=None)
    window._show_cell_hotspot_frame(object(), frame, "metric")
    assert window._status.messages


def test_close_event_cleanup_failures_still_close(wb):
    window, _stopped = _active_window(wb, [], state="STOPPED")
    window._event_subscriptions = ((object, lambda event: None),)
    window.application.events = types.SimpleNamespace(
        unsubscribe=lambda *a: (_ for _ in ()).throw(RuntimeError("unsub boom"))
    )
    window._settings = types.SimpleNamespace(
        setValue=lambda *a: (_ for _ in ()).throw(OSError("settings boom"))
    )
    window.saveGeometry = lambda: b"geo"
    window.saveState = lambda: b"dock"
    event = _close(wb, window)
    assert not event.ignored
    assert window._super_closed


def test_command_palette_activation_failure_is_contained(wb):
    window = _window(wb)
    window._capability_actions = {}
    window.theme_actions = {}
    window._recent_project_paths = lambda: ()
    window.reset_layout_action = _Action("Reset")
    window._capability_context = lambda: types.SimpleNamespace(simulation_active=False)
    window._show_command_palette()
    item = _ListItem("Boom")
    action = _Action("Boom")
    action.triggered.connect(
        lambda _checked=False: (_ for _ in ()).throw(RuntimeError("command boom"))
    )
    item.setData(256, action)
    window.command_palette_results.addItem(item)
    window.command_palette_results.setCurrentRow(
        window.command_palette_results.count() - 1
    )
    window.command_palette_query.returnPressed.emit()  # must not raise
    assert "command boom" in window._status.currentMessage()


def test_action_availability_context_failure_disables_actions(wb):
    window = _window(wb)
    action = _Action("Run")
    window._capability_actions = {"workbench.action.run": action}
    window._application_state = types.SimpleNamespace(
        results=types.SimpleNamespace(selected_frame=None),
        simulation_state=types.SimpleNamespace(value="STOPPED"),
    )
    window.application = types.SimpleNamespace(
        can_undo=lambda: (_ for _ in ()).throw(RuntimeError("history boom")),
        can_redo=lambda: False,
    )
    window._refresh_action_availability()  # must not raise
    assert not action.isEnabled()
    assert window._status.messages
