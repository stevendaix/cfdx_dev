"""Properties/Methods/Results panels must not rewrite or lose state.

Qt is not available in every environment, so the panels are loaded
against small Qt doubles. The doubles reproduce the Qt behaviours the
panels rely on: spin boxes clamp to their range and round to their
decimals, disabled buttons do not fire, and blocked signals do not emit.
"""

from __future__ import annotations

import importlib.util
import sys
import types
from pathlib import Path

import pytest
from cfdx.application.properties import PropertyState
from cfdx.application.results import ResultFrameState, ResultsState
from cfdx.setup_model import ChangeImpact, ParameterType

from cfdx.application import Application, ResultsChanged

_PACKAGE = Path(__file__).resolve().parents[2] / "src" / "cfdx" / "python" / "cfdx"


class _Signal:
    def __init__(self):
        self.slots = []

    def connect(self, slot):
        self.slots.append(slot)

    def emit(self, *args):
        for slot in list(self.slots):
            slot(*args)


class _Widget:
    def __init__(self, parent=None):
        self._name = ""
        self._enabled = True
        self._visible = True
        self._tooltip = ""
        self._blocked = False
        self._readonly = False
        self.destroyed = _Signal()
        self.deleted = False

    def setObjectName(self, name):
        self._name = name

    def objectName(self):
        return self._name

    def setEnabled(self, value):
        self._enabled = bool(value)

    def isEnabled(self):
        return self._enabled

    def setVisible(self, value):
        self._visible = bool(value)

    def isVisible(self):
        return self._visible

    def setToolTip(self, text):
        self._tooltip = text

    def toolTip(self):
        return self._tooltip

    def setReadOnly(self, value):
        self._readonly = bool(value)

    def isReadOnly(self):
        return self._readonly

    def setWordWrap(self, value):
        pass

    def deleteLater(self):
        self.deleted = True

    def blockSignals(self, value):
        previous, self._blocked = self._blocked, bool(value)
        return previous

    def signalsBlocked(self):
        return self._blocked


class _Layout:
    def __init__(self, parent=None):
        self.items = []

    def addWidget(self, widget, *args):
        self.items.append(widget)

    def addLayout(self, layout, *args):
        self.items.append(layout)

    def addRow(self, *args):
        for arg in args:
            self.items.append(_Label(arg) if isinstance(arg, str) else arg)

    def count(self):
        return len(self.items)

    def takeAt(self, index):
        item = self.items.pop(index)
        return types.SimpleNamespace(
            widget=lambda: item if isinstance(item, _Widget) else None,
            layout=lambda: item if isinstance(item, _Layout) else None,
        )


class _Label(_Widget):
    def __init__(self, text="", parent=None):
        super().__init__(parent)
        self._text = text

    def setText(self, text):
        self._text = text

    def text(self):
        return self._text


class _LineEdit(_Widget):
    def __init__(self, text="", parent=None):
        super().__init__(parent)
        self._text = text
        self.textChanged = _Signal()

    def setText(self, text):
        self._text = text
        if not self._blocked:
            self.textChanged.emit(text)

    def text(self):
        return self._text

    def setPlaceholderText(self, text):
        pass


class _PushButton(_Widget):
    def __init__(self, text="", parent=None):
        super().__init__(parent)
        self._text = text
        self.clicked = _Signal()

    def click(self):
        if self._enabled:
            self.clicked.emit()


class _CheckBox(_Widget):
    def __init__(self, parent=None):
        super().__init__(parent)
        self._checked = False

    def setChecked(self, value):
        self._checked = bool(value)

    def isChecked(self):
        return self._checked


class _SpinBox(_Widget):
    def __init__(self, parent=None):
        super().__init__(parent)
        self._min, self._max, self._value = 0, 99, 0

    def setRange(self, low, high):
        self._min, self._max = low, high

    def setValue(self, value):
        self._value = max(self._min, min(self._max, int(value)))

    def value(self):
        return self._value


class _DoubleSpinBox(_Widget):
    def __init__(self, parent=None):
        super().__init__(parent)
        self._min, self._max, self._value, self._decimals = 0.0, 99.0, 0.0, 2

    def setRange(self, low, high):
        self._min, self._max = low, high

    def setDecimals(self, decimals):
        self._decimals = decimals

    def setValue(self, value):
        clamped = max(self._min, min(self._max, float(value)))
        self._value = round(clamped, self._decimals)

    def value(self):
        return self._value


class _ComboBox(_Widget):
    def __init__(self, parent=None):
        super().__init__(parent)
        self._items = []
        self._index = -1
        self.currentIndexChanged = _Signal()
        self.currentTextChanged = _Signal()

    def addItem(self, text, data=None):
        self._items.append((text, data))
        self._index = max(self._index, 0)

    def addItems(self, texts):
        for text in texts:
            self.addItem(text)

    def clear(self):
        self._items = []
        self._index = -1

    def count(self):
        return len(self._items)

    def currentData(self):
        return self._items[self._index][1] if self._index >= 0 else None

    def currentText(self):
        return self._items[self._index][0] if self._index >= 0 else ""

    def findData(self, data):
        return next(
            (i for i, (_, value) in enumerate(self._items) if value == data), -1
        )

    def setCurrentIndex(self, index):
        if index != self._index:
            self._index = index
            if not self._blocked:
                self.currentIndexChanged.emit(index)
                self.currentTextChanged.emit(self.currentText())

    def setCurrentText(self, text):
        index = next(
            (i for i, (value, _) in enumerate(self._items) if value == text), -1
        )
        if index >= 0:
            self.setCurrentIndex(index)


class _PlainTextEdit(_Widget):
    def __init__(self, parent=None):
        super().__init__(parent)
        self._text = ""

    def setPlainText(self, text):
        self._text = text

    def toPlainText(self):
        return self._text

    def clear(self):
        self._text = ""


class _ListItem:
    def __init__(self, text):
        self._text = text
        self._data = {}

    def text(self):
        return self._text

    def setData(self, role, value):
        self._data[role] = value

    def data(self, role):
        return self._data.get(role)


class _ListWidget(_Widget):
    def __init__(self, parent=None):
        super().__init__(parent)
        self._items = []
        self._row = -1
        self.currentItemChanged = _Signal()

    def clear(self):
        self._items = []
        self._row = -1

    def addItem(self, text):
        self._items.append(_ListItem(text))

    def item(self, row):
        return self._items[row]

    def count(self):
        return len(self._items)

    def setCurrentRow(self, row):
        previous = self._items[self._row] if self._row >= 0 else None
        self._row = row
        if not self._blocked:
            self.currentItemChanged.emit(self._items[row], previous)


def _load_panel(filename: str):
    widgets = types.ModuleType("PySide6.QtWidgets")
    for name, obj in {
        "QWidget": _Widget,
        "QFormLayout": _Layout,
        "QVBoxLayout": _Layout,
        "QHBoxLayout": _Layout,
        "QLabel": _Label,
        "QLineEdit": _LineEdit,
        "QPushButton": _PushButton,
        "QCheckBox": _CheckBox,
        "QSpinBox": _SpinBox,
        "QDoubleSpinBox": _DoubleSpinBox,
        "QComboBox": _ComboBox,
        "QPlainTextEdit": _PlainTextEdit,
        "QListWidget": _ListWidget,
    }.items():
        setattr(widgets, name, obj)
    core = types.ModuleType("PySide6.QtCore")
    core.Qt = types.SimpleNamespace(ItemDataRole=types.SimpleNamespace(UserRole=256))
    saved = {
        name: sys.modules.get(name)
        for name in ("PySide6", "PySide6.QtWidgets", "PySide6.QtCore")
    }
    sys.modules.update(
        {
            "PySide6": types.ModuleType("PySide6"),
            "PySide6.QtWidgets": widgets,
            "PySide6.QtCore": core,
        }
    )
    try:
        module_name = f"cfdx._fake_qt_{Path(filename).stem}"
        spec = importlib.util.spec_from_file_location(module_name, _PACKAGE / filename)
        module = importlib.util.module_from_spec(spec)
        sys.modules[module_name] = module
        try:
            spec.loader.exec_module(module)
        finally:
            del sys.modules[module_name]
        return module
    finally:
        for name, previous in saved.items():
            if previous is None:
                sys.modules.pop(name, None)
            else:
                sys.modules[name] = previous


@pytest.fixture(scope="module")
def panels():
    return types.SimpleNamespace(
        properties=_load_panel("properties_panel.py"),
        methods=_load_panel("methods_panel.py"),
        results=_load_panel("results_panel.py"),
    )


def _widgets(root):
    found = []

    def walk(obj):
        if isinstance(obj, _Widget):
            found.append(obj)
        if isinstance(obj, _Layout):
            for item in obj.items:
                walk(item)
        for value in vars(obj).values() if hasattr(obj, "__dict__") else []:
            if isinstance(value, (_Widget, _Layout)):
                walk(value)

    walk(root)
    return found


def _by_name(root, name):
    return next(w for w in _widgets(root) if w.objectName() == name)


def _names(root):
    return [w.objectName() for w in _widgets(root) if w.objectName()]


# --- PropertiesPanel -------------------------------------------------------


def test_tiny_real_applies_exactly_and_invalid_text_disables_apply(panels):
    panel = panels.properties.PropertiesPanel()
    applied = []
    panel.on_apply = lambda key, value: applied.append((key, value))
    panel.set_properties(
        (PropertyState("numerics.cfl", "CFL", 1e-12, ParameterType.REAL),)
    )
    editor = _by_name(panel, "workbench.property.numerics.cfl")
    button = _by_name(panel, "workbench.property.apply.numerics.cfl")
    button.click()
    assert applied == [("numerics.cfl", 1e-12)]
    editor.setText("not-a-number")
    assert not button.isEnabled()
    button.click()
    assert applied == [("numerics.cfl", 1e-12)]
    editor.setText("2.5e-12")
    assert button.isEnabled()
    button.click()
    assert applied[-1] == ("numerics.cfl", 2.5e-12)
    editor.setText("inf")
    assert not button.isEnabled()


def test_huge_integer_is_displayed_exactly_not_clamped(panels):
    panel = panels.properties.PropertiesPanel()
    applied = []
    panel.on_apply = lambda key, value: applied.append((key, value))
    panel.set_properties(
        (
            PropertyState(
                "mesh.cells",
                "Cells",
                3_000_000_000,
                ParameterType.INTEGER,
                editable=False,
            ),
            PropertyState("mesh.faces", "Faces", 3_000_000_001, ParameterType.INTEGER),
        )
    )
    cells = _by_name(panel, "workbench.property.mesh.cells")
    assert cells.text() == "3000000000"
    assert "workbench.property.apply.mesh.cells" not in _names(panel)
    _by_name(panel, "workbench.property.apply.mesh.faces").click()
    assert applied == [("mesh.faces", 3_000_000_001)]


def test_choice_row_offers_no_apply_and_tooltip_keeps_every_note(panels):
    panel = panels.properties.PropertiesPanel()
    panel.set_properties(
        (
            PropertyState(
                "physics.model",
                "Model",
                "SST",
                ParameterType.CHOICE,
                impact=ChangeImpact.REQUIRES_REBUILD,
                message="careful",
            ),
        )
    )
    editor = _by_name(panel, "workbench.property.physics.model")
    assert editor.isReadOnly()
    assert "workbench.property.apply.physics.model" not in _names(panel)
    tooltip = editor.toolTip()
    assert "rebuild" in tooltip
    assert "read-only" in tooltip
    assert "careful" in tooltip


def test_invalid_properties_leave_previous_rows_untouched(panels):
    panel = panels.properties.PropertiesPanel()
    panel.set_properties(
        (PropertyState("numerics.cfl", "CFL", 0.5, ParameterType.REAL),)
    )
    before = _names(panel)
    mutated = PropertyState("x", "X", 1.0, ParameterType.REAL)
    object.__setattr__(mutated, "value", "garbage")
    for bad in (
        None,
        [PropertyState("a", "A", 1.0, ParameterType.REAL)],
        (PropertyState("a", "A", 1.0, ParameterType.REAL), "garbage"),
        (
            PropertyState("a", "A", 1.0, ParameterType.REAL),
            PropertyState("a", "A again", 2.0, ParameterType.REAL),
        ),
        (mutated,),
    ):
        with pytest.raises((TypeError, ValueError)):
            panel.set_properties(bad)
        assert _names(panel) == before


def test_on_apply_must_be_callable(panels):
    panel = panels.properties.PropertiesPanel()
    panel.set_properties(
        (PropertyState("numerics.cfl", "CFL", 0.5, ParameterType.REAL),)
    )
    button = _by_name(panel, "workbench.property.apply.numerics.cfl")
    button.click()  # on_apply is None: no-op
    panel.on_apply = "not-callable"
    with pytest.raises(TypeError):
        button.click()


# --- MethodsPanel ----------------------------------------------------------


def test_comparison_is_cleared_when_selection_moves_on(panels):
    panel = panels.methods.MethodsPanel()
    panel.compare_with.setCurrentIndex(panel.compare_with.findData("NGMRES"))
    panel.compare_button.click()
    assert panel.comparison.isVisible()
    panel.search.setText("zzz-no-match")
    assert not panel.comparison.isVisible()
    assert panel.comparison.toPlainText() == ""
    panel.search.setText("")
    panel.compare_button.click()
    assert panel.comparison.isVisible()
    panel.compare_with.setCurrentIndex(panel.compare_with.findData("ANDERSON"))
    assert not panel.comparison.isVisible()


def test_invalid_search_keeps_list_and_signals(panels):
    panel = panels.methods.MethodsPanel()
    before = panel.method.count()
    panel.search.setText("bad\x01query")
    assert "Invalid method filter" in panel.details.toPlainText()
    assert panel.method.count() == before
    assert not panel.method.signalsBlocked()
    panel.search.setText("Anderson")
    assert panel.method.count() == 1
    assert panel.method.currentData() == "ANDERSON"


def test_unknown_method_key_does_not_crash(panels):
    panel = panels.methods.MethodsPanel()
    panel.method._items[0] = ("Ghost", "NOPE")
    panel.method._index = 0
    panel._update()
    assert "no longer available" in panel.details.toPlainText()
    assert not panel.compare_button.isEnabled()


# --- ResultsPanel ----------------------------------------------------------


def _application_with_frames():
    application = Application()
    application.results = ResultsState(
        frames=(
            ResultFrameState(
                "result:0", "a.vtu", 0, 1.234567890123, 0, True, ("pressure",)
            ),
            ResultFrameState("result:1", "b.vtu", 1, None, 1, False, ()),
        ),
        selected_frame_id="result:0",
        selected_field="pressure",
    )
    return application


def test_results_status_and_frame_time_are_exact(panels):
    application = Application()
    application.results = ResultsState(
        frames=(ResultFrameState("result:0", "a.vtu", 0, 1.234567890123, 0, True, ()),),
        selected_frame_id="result:0",
        selected_field=None,
    )
    panel = panels.results.ResultsPanel(application)
    assert panel.status.text() == "1 frame(s) | result:0"
    assert panel.frame_list.item(0).text() == "1: t=1.234567890123 — a.vtu"


def test_results_panel_unsubscribes_when_destroyed(panels):
    application = _application_with_frames()
    panel = panels.results.ResultsPanel(application)
    subscribers = application.events._subscribers[ResultsChanged]
    assert len(subscribers) == 1
    panel.destroyed.emit()
    assert subscribers == []


def test_stale_result_selection_resyncs_instead_of_crashing(panels):
    application = _application_with_frames()
    panel = panels.results.ResultsPanel(application)
    panel._field_changed("temperature")
    assert application.results.selected_field == "pressure"
    stale = types.SimpleNamespace(data=lambda role: "result:gone")
    panel._frame_changed(stale, None)
    assert application.results.selected_frame_id == "result:0"
    panel.frame_list.setCurrentRow(1)
    assert application.results.selected_frame_id == "result:1"


def test_mutated_results_fail_before_widgets_change(panels):
    application = _application_with_frames()
    panel = panels.results.ResultsPanel(application)
    before = panel.frame_list.item(0).text()
    object.__setattr__(application.results.frames[0], "time", float("inf"))
    with pytest.raises(ValueError):
        panel._refresh(application.state)
    assert panel.frame_list.item(0).text() == before
    assert not panel.frame_list.signalsBlocked()
    assert not panel.field.signalsBlocked()


def test_results_panel_validates_application_and_on_open(panels):
    with pytest.raises(TypeError):
        panels.results.ResultsPanel(object())
    panel = panels.results.ResultsPanel(_application_with_frames())
    panel.open_button.click()  # on_open is None: no-op
    panel.on_open = "not-callable"
    with pytest.raises(TypeError):
        panel.open_button.click()


def test_results_panel_tampered_state_slots_and_widgets_fail_closed(panels):
    # A state/results/frame mutated past its frozen contract, a hostile
    # slot argument, or a replaced widget must fail with a clean
    # TypeError/ValueError (or resync) before any widget changes, not
    # leak a raw AttributeError/RuntimeError halfway through a refresh
    # that leaves the frame list and the status describing different
    # results.
    application = _application_with_frames()
    panel = panels.results.ResultsPanel(application)
    before = panel.frame_list.item(0).text()
    status = panel.status.text()

    good_frames = application.results.frames
    for bad_frames in ("abc", {"a": 1}, (object(),)):
        state = application.state
        object.__setattr__(state.results, "frames", bad_frames)
        try:
            with pytest.raises((TypeError, ValueError)):
                panel._refresh(state)
        finally:
            # The snapshot shares the results object with the
            # application; restore it for the next case.
            object.__setattr__(application.results, "frames", good_frames)
        assert panel.frame_list.item(0).text() == before
        assert panel.status.text() == status

    class _BadResults(ResultsState):
        @property
        def frames(self):  # type: ignore[override]
            raise RuntimeError("boom")

    state = application.state
    object.__setattr__(state, "results", object.__new__(_BadResults))
    with pytest.raises((TypeError, ValueError)):
        panel._refresh(state)
    assert panel.frame_list.item(0).text() == before

    with pytest.raises(TypeError):
        panel._results_changed(object())

    class _HostileStr(str):
        def __hash__(self):
            raise RuntimeError("boom")

        def __eq__(self, other):
            raise RuntimeError("boom")

    stale = types.SimpleNamespace(data=lambda role: _HostileStr("result:0"))
    panel._frame_changed(stale, None)
    panel._frame_changed(object(), None)
    panel._field_changed(_HostileStr("pressure"))
    assert application.results.selected_frame_id == "result:0"
    assert application.results.selected_field == "pressure"
    assert panel.frame_list.item(0).text() == before

    good_field = panel.field
    panel.field = object()
    with pytest.raises(TypeError):
        panel._refresh(application.state)
    assert panel.frame_list.item(0).text() == before
    assert panel.status.text() == status
    panel.field = good_field

    panel.application = object()
    with pytest.raises(TypeError):
        panel._field_changed("pressure")
