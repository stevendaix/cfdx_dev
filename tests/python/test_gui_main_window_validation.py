"""Main-window (cfdx.gui) validation regressions.

The window is loaded fresh against small Qt doubles so the tests run
without PySide6 (real Qt coverage stays in CI) and never disturb modules
other tests imported.  The doubles reproduce only what ``gui.py`` relies
on: signals with argument trimming and blocking, spin-box values, modal
answers and file-dialog results.
"""

from __future__ import annotations

import enum
import importlib
import inspect
import sys
import types
from types import SimpleNamespace
from typing import ClassVar

import pytest
from cfdx.case_io import save_case

from cfdx import CFDXSession


class _BoundSignal:
    def __init__(self, owner):
        self.owner = owner
        self.slots = []

    def connect(self, fn):
        self.slots.append(fn)

    def disconnect(self, fn=None):
        if fn in self.slots:
            self.slots.remove(fn)
        else:
            raise RuntimeError("not connected")

    def emit(self, *args):
        if getattr(self.owner, "_blocked", False):
            return
        for fn in list(self.slots):
            parameters = list(inspect.signature(fn).parameters.values())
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


_Qt = _NS(ItemDataRole=_NS(UserRole=256))


class _QObject:
    def __init__(self, parent=None):
        self._blocked = False

    def blockSignals(self, blocked):
        old = self._blocked
        self._blocked = bool(blocked)
        return old


class _QTimer(_QObject):
    timeout = _Signal()

    def setInterval(self, value):
        self.interval = value

    def start(self):
        self.started = True

    def stop(self):
        self.started = False


class _Event:
    def __init__(self):
        self.ignored = False

    def ignore(self):
        self.ignored = True


class _Action(_QObject):
    triggered = _Signal()

    def __init__(self, text):
        super().__init__()
        self._text = text
        self._enabled = True

    def setEnabled(self, value):
        self._enabled = bool(value)


class _Menu:
    def addMenu(self, text):
        return _Menu()

    def addAction(self, text):
        return _Action(text)

    def addSeparator(self):
        pass


class _Widget(_QObject):
    def __init__(self, parent=None):
        super().__init__()
        self._enabled = True
        self._text = ""
        self._value = 0.0
        self.items = []

    def setWindowTitle(self, title):
        self.title = title

    def resize(self, *args):
        pass

    def setCentralWidget(self, widget):
        self.central = widget

    def menuBar(self):
        if not hasattr(self, "_menu"):
            self._menu = _Menu()
        return self._menu

    def setHeaderLabels(self, labels):
        pass

    def clear(self):
        self.items = []

    def addTopLevelItem(self, item):
        self.items.append(item)

    def setReadOnly(self, value):
        pass

    def appendPlainText(self, text):
        self._text += text + "\n"

    def setText(self, text):
        self._text = text

    def text(self):
        return self._text

    def setToolTip(self, text):
        self._tooltip = text

    def setEnabled(self, value):
        self._enabled = bool(value)

    def setRange(self, low, high):
        self._range = (low, high)

    def setDecimals(self, decimals):
        pass

    def setValue(self, value):
        self._value = float(value)
        signal = self.__dict__.get("_sig_valueChanged")
        if signal is not None:
            signal.emit(self._value)

    def value(self):
        return self._value

    def show(self):
        pass

    def close(self):
        event = _Event()
        self.closeEvent(event)
        return not event.ignored

    def closeEvent(self, event):
        event.accepted = True


class _Layout:
    def __init__(self, parent=None):
        pass

    def addWidget(self, *args):
        pass

    def addLayout(self, *args):
        pass

    def addRow(self, *args):
        pass


class _TreeItem:
    def __init__(self, labels):
        self.labels = labels

    def setData(self, *args):
        pass


class _Spin(_Widget):
    valueChanged = _Signal()


class _Button(_Widget):
    clicked = _Signal()


class _Tab(_Widget):
    def addTab(self, widget, text):
        pass


class _FileDialog:
    save_result = ("", "")
    open_result = ("", "")
    open_results: ClassVar[list] = []
    dir_result = ""
    calls: ClassVar[list] = []

    @classmethod
    def reset(cls):
        cls.save_result = ("", "")
        cls.open_result = ("", "")
        cls.open_results = []
        cls.dir_result = ""
        cls.calls = []

    @staticmethod
    def getSaveFileName(*args, **kwargs):
        _FileDialog.calls.append("save")
        return _FileDialog.save_result

    @staticmethod
    def getOpenFileName(*args, **kwargs):
        _FileDialog.calls.append("open")
        if _FileDialog.open_results:
            return _FileDialog.open_results.pop(0)
        return _FileDialog.open_result

    @staticmethod
    def getExistingDirectory(*args, **kwargs):
        _FileDialog.calls.append("dir")
        return _FileDialog.dir_result


class _MessageBox:
    class StandardButton(enum.IntFlag):
        Save = enum.auto()
        Discard = enum.auto()
        Cancel = enum.auto()
        Yes = enum.auto()
        No = enum.auto()

    question_result = StandardButton.Save
    calls: ClassVar[list] = []

    @classmethod
    def reset(cls):
        cls.question_result = cls.StandardButton.Save
        cls.calls = []

    @staticmethod
    def question(*args, **kwargs):
        _MessageBox.calls.append(("question", args))
        return _MessageBox.question_result

    @staticmethod
    def critical(*args, **kwargs):
        _MessageBox.calls.append(("critical", args))

    @staticmethod
    def information(*args, **kwargs):
        _MessageBox.calls.append(("information", args))


class _Application:
    _instance = None

    def __init__(self, argv=None):
        _Application._instance = self
        self.argv = argv

    @staticmethod
    def instance():
        return _Application._instance

    def exec(self):
        return 0

    def quit(self):
        pass


class _View(_Widget):
    def load(self, path):
        self.loaded = path

    def load_cfdx_mesh(self, path):
        self.loaded = path

    def load_cfdx_dat(self, case, dat):
        return ["p"]

    def select(self, target):
        self.selected = target

    def set_field(self, field):
        self.field = field


class _MeshPanel(_Widget):
    selection_changed = _Signal(object)

    def __init__(self):
        super().__init__()
        self.catalog = None

    def set_catalog(self, catalog):
        self.catalog = catalog


class _Slider(_Widget):
    def setValue(self, value):
        self._value = value


class _ResultsPanel(_Widget):
    frame_changed = _Signal(object)
    field_changed = _Signal(str)

    def __init__(self):
        super().__init__()
        self.slider = _Slider()
        self.series = None

    def set_series(self, series):
        self.series = series

    def set_checkpoint_fields(self, *args):
        self.checkpoint = args

    def _update_status(self):
        pass


class _SetupPanel(_Widget):
    changed = _Signal()

    def __init__(self, case):
        super().__init__()
        self.case = case

    def set_case(self, case):
        self.case = case

    def select_mesh_patch(self, name):
        self.patch = name


def _load_gui():
    """Import cfdx.gui against the doubles, restoring sys.modules after."""
    stubs = {}

    def stub(name, **attrs):
        module = types.ModuleType(name)
        for key, value in attrs.items():
            setattr(module, key, value)
        stubs[name] = module

    class _KeySequence:
        class StandardKey:
            Save = "save"

        def __init__(self, *args):
            pass

    class _Shortcut:
        def __init__(self, *args, **kwargs):
            pass

    stub("PySide6")
    stub(
        "PySide6.QtCore",
        QObject=_QObject,
        Qt=_Qt,
        QTimer=_QTimer,
        Signal=_Signal,
    )
    stub(
        "PySide6.QtWidgets",
        QApplication=_Application,
        QDoubleSpinBox=_Spin,
        QFileDialog=_FileDialog,
        QFormLayout=_Layout,
        QHBoxLayout=_Layout,
        QLabel=_Widget,
        QMainWindow=_Widget,
        QMessageBox=_MessageBox,
        QPlainTextEdit=_Widget,
        QPushButton=_Button,
        QTabWidget=_Tab,
        QTreeWidget=_Widget,
        QTreeWidgetItem=_TreeItem,
        QVBoxLayout=_Layout,
        QWidget=_Widget,
    )
    stub("PySide6.QtGui", QKeySequence=_KeySequence, QShortcut=_Shortcut)
    stub("cfdx.gui_3d", PyVistaQtView=_View)
    stub("cfdx.mesh_browser_panel", MeshBrowserPanel=_MeshPanel)
    stub("cfdx.results_series_panel", ResultsSeriesPanel=_ResultsPanel)
    stub("cfdx.setup_panel", CaseSetupPanel=_SetupPanel)
    stub("cfdx.theme", apply_workbench_theme=lambda window: None)

    missing = object()
    saved = {name: sys.modules.get(name, missing) for name in stubs}
    saved["cfdx.gui"] = sys.modules.get("cfdx.gui", missing)
    sys.modules.update(stubs)
    sys.modules.pop("cfdx.gui", None)
    try:
        module = importlib.import_module("cfdx.gui")
    finally:
        for name, previous in saved.items():
            if previous is missing:
                sys.modules.pop(name, None)
            else:
                sys.modules[name] = previous
    return module, stubs


gui, _STUBS = _load_gui()


@pytest.fixture(autouse=True)
def _reset_doubles():
    # gui.py imports PySide6.QtGui and cfdx.theme lazily inside the
    # constructor, so the doubles stay installed for the test duration
    # and are removed afterwards to leave other tests untouched.
    missing = object()
    saved = {name: sys.modules.get(name, missing) for name in _STUBS}
    sys.modules.update(_STUBS)
    _FileDialog.reset()
    _MessageBox.reset()
    _Application._instance = None
    yield
    _Application._instance = None
    for name, previous in saved.items():
        if previous is missing:
            sys.modules.pop(name, None)
        else:
            sys.modules[name] = previous


def _window(session=None):
    window = gui.CFDXMainWindow(session if session is not None else CFDXSession())
    window.errors = []
    window._show_error = lambda title, message: window.errors.append((title, message))
    return window


def test_constructor_preserves_falsy_session_and_rejects_wrong_types():
    class FalsySession(CFDXSession):
        def __bool__(self):
            return False

    session = FalsySession()
    session.case.name = "falsy"
    window = _window(session)
    assert window.session is session
    assert window.title == "CFDX — falsy"

    with pytest.raises(TypeError, match="session"):
        gui.CFDXMainWindow("not a session")  # type: ignore[arg-type]
    with pytest.raises(TypeError, match="execution_controller"):
        gui.CFDXMainWindow(CFDXSession(), execution_controller=object())  # type: ignore[arg-type]


def test_create_application_validates_argv():
    with pytest.raises(TypeError, match="argv"):
        gui.create_application("cfdx")  # type: ignore[arg-type]
    with pytest.raises(TypeError, match="argv"):
        gui.create_application(["cfdx", 123])  # type: ignore[list-item]
    app = gui.create_application(("cfdx-test",))
    assert app.argv == ["cfdx-test"]


def test_replace_session_rolls_back_on_panel_failure(tmp_path):
    session = CFDXSession()
    session.case.name = "orig"
    session.case.numerics["cfl"] = 2.0
    window = _window(session)
    window._case_path = tmp_path / "orig.cfdx.h5"
    controller = SimpleNamespace(
        runner=SimpleNamespace(running=False),
        on_output="out",
        on_metrics="metrics",
        on_complete="complete",
    )
    window.controller = controller

    def boom(case):
        raise RuntimeError("set_case boom")

    window.setup_panel.set_case = boom
    loaded = CFDXSession()
    loaded.case.name = "new"
    with pytest.raises(RuntimeError, match="set_case boom"):
        window._replace_session(loaded)
    # Nothing may claim the new session: it, the title, the panel case,
    # the CFL display and the controller all stay with the old case,
    # whose path the window still holds.
    assert window.session is session
    assert window.title == "CFDX — orig"
    assert window.setup_panel.case is session.case
    assert window.cfl.value() == pytest.approx(2.0)
    assert window.controller is controller
    assert window._case_path == tmp_path / "orig.cfdx.h5"


def test_mesh_selection_failures_do_not_escape_the_slot():
    window = _window()

    def view_boom(target):
        raise RuntimeError("view boom")

    window.view3d.select = view_boom
    window._mesh_selection_changed(
        SimpleNamespace(kind="patch", name="inlet", index=0, stable_id="patch:0")
    )
    # The setup routing still happens when the 3D highlight fails.
    assert window.setup_panel.patch == "inlet"
    assert "inlet" in window.result_status.text()

    def panel_boom(name):
        raise ValueError("mesh patch name must be text")

    window.view3d.select = lambda target: None
    window.setup_panel.select_mesh_patch = panel_boom
    window._mesh_selection_changed(
        SimpleNamespace(kind="patch", name="   ", index=1, stable_id="patch:1")
    )
    assert window.errors and window.errors[0][0] == "Select mesh patch failed"
    assert "mesh patch name must be text" in window.errors[0][1]
    assert "patch 1" in window.result_status.text()


def test_solver_command_validates_execution_tokens(tmp_path):
    window = _window()
    window._case_path = tmp_path / "case.cfdx.h5"

    window.session.case.execution.solver = 123  # type: ignore[assignment]
    with pytest.raises(ValueError, match="solver"):
        window._solver_command()

    window.session.case.execution.solver = "/bin/true"
    window._restart_dat = tmp_path / "restart.dat"
    window.session.case.execution.restart_option = 123  # type: ignore[assignment]
    with pytest.raises(ValueError, match="restart_option"):
        window._solver_command()

    window.session.case.execution.restart_option = "--restart"
    window.session.case.execution.solver = "cfdx_production_solver"
    window.session.case.numerics = "hostile"  # type: ignore[assignment]
    with pytest.raises(ValueError, match="numerics"):
        window._solver_command()

    window.session.case.numerics = {"max_iterations": 10}
    window.session.case.execution.output_dir = 123  # type: ignore[assignment]
    with pytest.raises(ValueError, match="output_dir"):
        window._solver_command()


def test_dat_result_without_3d_view_clears_stale_source(tmp_path):
    window = _window()
    case_path = tmp_path / "case.cfdx.h5"
    save_case(window.session, case_path)
    window._case_path = case_path
    dat_path = tmp_path / "solution.dat"
    dat_path.write_text(
        "CFDX-DAT 3\ncells 1\niteration 1\ntime 0\n"
        "identity 8 6 1 42\nfield p 1\n4\noptional_fields\n",
        encoding="utf-8",
    )
    window.view3d = None
    window._result_source = tmp_path / "old.vtu"
    assert window._load_dat_result(dat_path, use_for_restart=False) is True
    assert window._result_source is None
    assert "3D view unavailable" in window.result_status.text()


def test_dat_load_without_h5py_reports_instead_of_raising(tmp_path, monkeypatch):
    window = _window()
    case_path = tmp_path / "case.cfdx.h5"
    save_case(window.session, case_path)
    window._case_path = case_path
    dat_path = tmp_path / "solution.dat"
    dat_path.write_text(
        "CFDX-DAT 3\ncells 1\niteration 1\ntime 0\n"
        "identity 8 6 1 42\nfield p 1\n4\noptional_fields\n",
        encoding="utf-8",
    )
    monkeypatch.setitem(sys.modules, "h5py", None)
    assert window._load_dat_result(dat_path, use_for_restart=True) is False
    assert window._restart_dat is None
    assert window.errors and window.errors[0][0] == "Read DAT failed"


def test_results_directory_failures_do_not_escape_the_slot(tmp_path, monkeypatch):
    window = _window()
    _FileDialog.dir_result = str(tmp_path)

    def boom(*args, **kwargs):
        raise RuntimeError("discover boom")

    monkeypatch.setattr(gui, "discover_result_series", boom)
    assert window._open_results_directory() is False
    assert window.errors and window.errors[0][0] == "Open Results failed"

    window._result_watcher = SimpleNamespace(directory=tmp_path)
    window._refresh_results()
    assert "Results refresh failed" in window.result_status.text()


def test_cfl_edit_rejects_non_finite_and_contains_type_errors():
    session = CFDXSession()
    session.case.numerics["cfl"] = 1.0
    window = _window(session)
    for invalid in (float("inf"), float("nan"), True, "fast"):
        window._set_cfl(invalid)  # type: ignore[arg-type]
        assert session.case.numerics["cfl"] == 1.0
        assert window.cfl.value() == pytest.approx(1.0)
    assert window.errors

    def edit_boom(*args, **kwargs):
        raise TypeError("edit boom")

    window.session.edit = edit_boom
    window._set_cfl(2.5)
    assert window.cfl.value() == pytest.approx(1.0)
    assert window.errors[-1][0] == "CFL edit failed"


def test_check_case_contains_native_runtime_errors(tmp_path, monkeypatch):
    window = _window()
    window._case_path = tmp_path / "case.cfdx.h5"
    window.session.case.execution.solver = "cfdx_production_solver"
    monkeypatch.setattr(
        gui,
        "validate_case",
        lambda case, mesh: SimpleNamespace(ok=True, warnings=[], errors=[]),
    )
    monkeypatch.setattr(gui, "is_native_production_solver", lambda solver: True)

    def boom(path):
        raise RuntimeError("native boom")

    monkeypatch.setattr(gui, "check_native_production_case", boom)
    assert window._check_case() is False
    assert window.errors and window.errors[0][0] == "Check Case failed"


def test_run_never_offers_discard_for_unsaved_changes(tmp_path):
    window = _window()
    window._case_path = tmp_path / "case.cfdx.h5"
    window._dirty = True
    started = []
    window.controller = SimpleNamespace(
        runner=SimpleNamespace(running=False),
        start=lambda: started.append(True),
        on_output=None,
        on_metrics=None,
        on_complete=None,
    )
    window._check_case = lambda: True
    # Even if a Discard answer somehow arrives, the solver reads the
    # saved file while the session holds the discarded edits, so the
    # run must not start.
    _MessageBox.question_result = _MessageBox.StandardButton.Discard
    window._run()
    assert started == []
    question = next(args for kind, args in _MessageBox.calls if kind == "question")
    buttons = question[3]
    assert not buttons & _MessageBox.StandardButton.Discard


def test_close_is_ignored_when_stop_fails():
    window = _window()
    window._dirty = False

    def stop_boom():
        raise RuntimeError("stop boom")

    window.controller = SimpleNamespace(
        runner=SimpleNamespace(running=True),
        stop=stop_boom,
        on_output=None,
        on_metrics=None,
        on_complete=None,
    )
    _MessageBox.question_result = _MessageBox.StandardButton.Yes
    event = _Event()
    window.closeEvent(event)
    assert event.ignored is True
    assert window._flush_timer.started is True
    assert window.errors and window.errors[0][0] == "Stop failed"


def test_save_case_with_dat_cancel_leaves_no_side_effect(tmp_path):
    window = _window()
    window._dirty = True
    case_path = tmp_path / "case.cfdx.h5"
    _FileDialog.save_result = (str(case_path), "")
    _FileDialog.open_result = ("", "")
    assert window._save_case_with_dat() is False
    # Cancelling the DAT pick must not first save the case (clearing the
    # dirty flag) as a side effect.
    assert not case_path.exists()
    assert window._case_path is None
    assert window._dirty is True


def test_save_case_as_keeps_restart_selection(tmp_path):
    window = _window()
    restart = tmp_path / "restart.dat"
    window._restart_dat = restart
    _FileDialog.save_result = (str(tmp_path / "case.cfdx.h5"), "")
    assert window._save_case_as() is True
    assert window._restart_dat == restart


def test_refresh_status_tolerates_invalid_state_and_counters():
    window = _window()

    class Hostile:
        def __format__(self, spec):
            raise RuntimeError("format boom")

    window.session.iteration = Hostile()  # type: ignore[assignment]
    window._refresh_status("running")  # type: ignore[arg-type]
    assert "State:" in window.status.text()
    assert window.run_button._enabled is True


def test_result_frame_and_field_slots_validate_inputs(tmp_path):
    window = _window()
    window._result_frame_changed(SimpleNamespace(complete=True, path="not a path"))
    assert window._result_source is None
    assert "Result load failed" in window.result_status.text()

    window._result_source = tmp_path / "frame.vtu"
    window._result_field_changed(123)  # type: ignore[arg-type]
    assert window.errors and window.errors[-1][0] == "Select result field failed"


def test_case_with_dat_checkpoint_failure_keeps_current_session(tmp_path, monkeypatch):
    session = CFDXSession()
    session.case.name = "orig"
    window = _window(session)
    loaded = CFDXSession()
    loaded.case.name = "loaded"
    case_path = tmp_path / "new.cfdx.h5"
    dat_path = tmp_path / "new.dat"
    _FileDialog.open_results = [(str(case_path), ""), (str(dat_path), "")]
    monkeypatch.setattr(gui, "read_case_with_dat", lambda case, dat: (loaded, dat_path))
    monkeypatch.setattr(
        gui,
        "read_dat_restart",
        lambda path: SimpleNamespace(iteration=1, time=0.0, fields={"p": object()}),
    )

    def boom(*args):
        raise ValueError("checkpoint fields boom")

    window.results_series.set_checkpoint_fields = boom
    assert window._open_case_with_dat() is False
    assert window.session is session
    assert window._case_path is None
    assert window._restart_dat is None
    assert window.errors and window.errors[0][0] == "Read Case + DAT failed"


def test_ensure_controller_refuses_stale_command_while_running(tmp_path):
    window = _window()
    window._case_path = tmp_path / "case.cfdx.h5"
    window.session.case.execution.solver = "/bin/true"
    old = SimpleNamespace(
        runner=SimpleNamespace(running=True),
        on_output=None,
        on_metrics=None,
        on_complete=None,
    )
    window.controller = old
    window._controller_command = (("old-solver",), tmp_path)
    with pytest.raises(RuntimeError, match="already running"):
        window._ensure_controller()
    assert window.controller is old
