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

    def trigger(self):
        if self._enabled:
            self.triggered.emit(False)


class _MessageBox(_Widget):
    class StandardButton(enum.Flag):
        Save = enum.auto()
        Discard = enum.auto()
        Cancel = enum.auto()

    answer = None  # tests set the button question() returns

    @staticmethod
    def question(*args, **kwargs):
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
    application = types.SimpleNamespace(session=object())
    with pytest.raises(ValueError, match="does not belong"):
        wb.CFDXWorkbenchWindow(object(), application=application)


def test_window_subscribes_only_after_successful_build(wb, monkeypatch):
    subscribed = []
    session = types.SimpleNamespace(case=types.SimpleNamespace(name="case"))
    application = types.SimpleNamespace(
        session=session,
        state=object(),
        events=types.SimpleNamespace(
            subscribe=lambda *args: subscribed.append(args),
            unsubscribe=lambda *args: None,
        ),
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
