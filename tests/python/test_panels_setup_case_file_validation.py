"""Setup/case-file panels: validated before mutation, lossless round-trips.

The panels are loaded fresh against small Qt doubles so the tests run
without PySide6 (real Qt coverage stays in CI) and never disturb modules
other tests imported. The doubles reproduce the Qt behaviours the panels
rely on: spin boxes rounding to their decimals and clamping to their
range, combo boxes ignoring unknown text, and signal blocking.
"""

from __future__ import annotations

import importlib.util
import inspect
import json
import sys
import types
from pathlib import Path
from typing import ClassVar

import pytest
from cfdx.case import Case
from cfdx.case_inspector import CaseFileSummary, Hdf5DatasetInfo
from cfdx.setup_model import SetupDiagnostic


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
            # Qt slots may accept fewer arguments than the signal provides.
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


_Qt = _NS(
    ItemDataRole=_NS(UserRole=256),
    MatchFlag=_NS(MatchExactly=0),
)


class _Style:
    def unpolish(self, widget):
        pass

    def polish(self, widget):
        pass


class _Widget:
    destroyed = _Signal()

    def __init__(self, parent=None):
        self._enabled = True
        self._visible = True
        self._blocked = False
        self._tooltip = ""
        self._properties = {}
        self.deleted = False

    def setObjectName(self, name):
        self._object_name = name

    def setProperty(self, key, value):
        self._properties[key] = value

    def property(self, key):
        return self._properties.get(key)

    def style(self):
        return _Style()

    def update(self):
        pass

    def setWordWrap(self, value):
        pass

    def setToolTip(self, text):
        self._tooltip = text

    def toolTip(self):
        return self._tooltip

    def setEnabled(self, value):
        self._enabled = bool(value)

    def isEnabled(self):
        return self._enabled

    def setVisible(self, value):
        self._visible = bool(value)

    def isVisible(self):
        return self._visible

    def deleteLater(self):
        self.deleted = True

    def blockSignals(self, blocked):
        old = self._blocked
        self._blocked = bool(blocked)
        return old

    def signalsBlocked(self):
        return self._blocked

    def close(self):
        pass

    def show(self):
        pass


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
        if self._enabled:
            self.clicked.emit(False)


class _CheckBox(_Button):
    toggled = _Signal()

    def isChecked(self):
        return getattr(self, "_checked", False)

    def setChecked(self, value):
        value = bool(value)
        if value != self.isChecked():
            self._checked = value
            self.toggled.emit(value)


class _ComboBox(_Widget):
    currentTextChanged = _Signal()
    currentIndexChanged = _Signal()

    def __init__(self, parent=None):
        super().__init__(parent)
        self._items = []  # list of (text, data)
        self._index = -1

    def addItem(self, text, data=None):
        self._items.append((text, data))
        self._index = max(self._index, 0)

    def addItems(self, texts):
        for text in texts:
            self.addItem(text)

    def clear(self):
        self._items = []
        self._set_index(-1)

    def count(self):
        return len(self._items)

    def itemText(self, index):
        return self._items[index][0]

    def currentIndex(self):
        return self._index

    def currentText(self):
        return self._items[self._index][0] if self._index >= 0 else ""

    def currentData(self):
        return self._items[self._index][1] if self._index >= 0 else None

    def findText(self, text):
        for index, (item, _data) in enumerate(self._items):
            if item == text:
                return index
        return -1

    def _set_index(self, index):
        if index != self._index:
            self._index = index
            self.currentIndexChanged.emit(index)
            self.currentTextChanged.emit(self.currentText())

    def setCurrentIndex(self, index):
        if -1 <= index < len(self._items):
            self._set_index(index)

    def setCurrentText(self, text):
        index = self.findText(text)
        if index >= 0:  # unknown text leaves a non-editable combo unchanged
            self._set_index(index)


class _DoubleSpinBox(_Widget):
    valueChanged = _Signal()

    def __init__(self, parent=None):
        super().__init__(parent)
        self._minimum = 0.0
        self._maximum = 99.99
        self._decimals = 2
        self._value = 0.0

    def setRange(self, minimum, maximum):
        self._minimum = float(minimum)
        self._maximum = float(maximum)

    def setDecimals(self, decimals):
        self._decimals = int(decimals)

    def decimals(self):
        return self._decimals

    def setSingleStep(self, step):
        self._step = float(step)

    def setValue(self, value):
        value = round(float(value), self._decimals)
        value = min(max(value, self._minimum), self._maximum)
        if value != self._value:
            self._value = value
            self.valueChanged.emit(value)

    def value(self):
        return self._value


class _LineEdit(_Widget):
    textChanged = _Signal()

    def __init__(self, text="", parent=None):
        super().__init__(parent)
        self._text = text

    def setText(self, text):
        if text != self._text:
            self._text = text
            self.textChanged.emit(text)

    def text(self):
        return self._text

    def setPlaceholderText(self, text):
        pass

    def setClearButtonEnabled(self, value):
        pass

    def clear(self):
        self.setText("")


class _ListItem:
    def __init__(self, text):
        self._text = text
        self._hidden = False

    def text(self):
        return self._text

    def setHidden(self, hidden):
        self._hidden = bool(hidden)

    def isHidden(self):
        return self._hidden


class _ListWidget(_Widget):
    currentTextChanged = _Signal()
    currentItemChanged = _Signal()

    def __init__(self, parent=None):
        super().__init__(parent)
        self._items = []
        self._current = None

    def addItems(self, texts):
        for text in texts:
            if not isinstance(text, str):
                raise TypeError("QListWidget items must be text")
            self._items.append(_ListItem(text))

    def clear(self):
        self._items = []
        self._set_current(None)

    def count(self):
        return len(self._items)

    def item(self, row):
        return self._items[row]

    def currentItem(self):
        return self._current

    def _set_current(self, item):
        if item is not self._current:
            previous = self._current
            self._current = item
            self.currentItemChanged.emit(item, previous)
            self.currentTextChanged.emit(item.text() if item else "")

    def setCurrentItem(self, item):
        self._set_current(item)

    def findItems(self, text, _flag=None):
        return [item for item in self._items if item.text() == text]

    def clearSelection(self):
        pass

    def setCurrentRow(self, row):
        self._set_current(self._items[row] if 0 <= row < len(self._items) else None)


class _TableItem:
    def __init__(self, text=""):
        self._text = text

    def text(self):
        return self._text


class _Header:
    def setStretchLastSection(self, value):
        pass


class _TableWidget(_Widget):
    itemSelectionChanged = _Signal()

    def __init__(self, rows=0, columns=0, parent=None):
        super().__init__(parent)
        self._rows = rows
        self._columns = columns
        self._items = {}
        self._current_row = -1

    def setHorizontalHeaderLabels(self, labels):
        self._labels = list(labels)

    def setSelectionBehavior(self, value):
        pass

    def setEditTriggers(self, value):
        pass

    def horizontalHeader(self):
        return _Header()

    def setRowCount(self, rows):
        self._rows = rows
        self._items = {
            key: value for key, value in self._items.items() if key[0] < rows
        }
        if self._current_row >= rows:
            self._current_row = -1

    def rowCount(self):
        return self._rows

    def setItem(self, row, column, item):
        self._items[(row, column)] = item

    def item(self, row, column):
        return self._items.get((row, column))

    def currentRow(self):
        return self._current_row

    def setCurrentCell(self, row, column):
        self._current_row = row
        self.itemSelectionChanged.emit()


class _TabWidget(_Widget):
    def __init__(self, parent=None):
        super().__init__(parent)
        self._tabs = []
        self._index = -1

    def addTab(self, widget, label):
        self._tabs.append((widget, label))
        self._index = max(self._index, 0)

    def setCurrentIndex(self, index):
        if 0 <= index < len(self._tabs):
            self._index = index

    def currentIndex(self):
        return self._index

    def count(self):
        return len(self._tabs)


class _LayoutItem:
    def __init__(self, widget):
        self._widget = widget

    def widget(self):
        return self._widget


class _Layout:
    def __init__(self, parent=None):
        self._items = []

    def addWidget(self, widget, *args):
        self._items.append(_LayoutItem(widget))

    def addLayout(self, layout):
        self._items.append(_LayoutItem(None))

    def addStretch(self, *args):
        self._items.append(_LayoutItem(None))

    def addRow(self, *args):
        for arg in args:
            if isinstance(arg, _Widget):
                self._items.append(_LayoutItem(arg))
            elif isinstance(arg, _Layout):
                self._items.append(_LayoutItem(None))

    def count(self):
        return len(self._items)

    def takeAt(self, index):
        return self._items.pop(index)


class _MessageBox:
    StandardButton = _NS(Yes=1, No=2)
    warnings: ClassVar[list] = []
    questions: ClassVar[list] = []
    answer = 2  # No by default

    @staticmethod
    def warning(parent, title, text):
        _MessageBox.warnings.append((title, text))

    @staticmethod
    def question(parent, title, text, buttons=None, default=None):
        _MessageBox.questions.append((title, text))
        return _MessageBox.answer


class _PlainTextEdit(_Widget):
    def __init__(self, parent=None):
        super().__init__(parent)
        self._text = ""

    def setReadOnly(self, value):
        pass

    def setMaximumBlockCount(self, value):
        pass

    def setPlainText(self, text):
        self._text = text

    def toPlainText(self):
        return self._text


class _TreeItem:
    def __init__(self, parent, texts):
        self._texts = list(texts)
        self._children = []
        self._data = {}
        self._hidden = False
        self._tooltips = {}
        if isinstance(parent, _TreeWidget):
            parent._top.append(self)
        elif parent is not None:
            parent._children.append(self)

    def text(self, column):
        return self._texts[column] if column < len(self._texts) else ""

    def setToolTip(self, column, text):
        self._tooltips[column] = text

    def setData(self, column, role, value):
        self._data[(column, role)] = value

    def data(self, column, role):
        return self._data.get((column, role))

    def setHidden(self, hidden):
        self._hidden = bool(hidden)

    def isHidden(self):
        return self._hidden

    def childCount(self):
        return len(self._children)

    def child(self, index):
        return self._children[index]


class _TreeWidget(_Widget):
    itemClicked = _Signal()
    currentItemChanged = _Signal()
    itemSelectionChanged = _Signal()

    def __init__(self, parent=None):
        super().__init__(parent)
        self._top = []
        self._current = None

    def setHeaderLabels(self, labels):
        pass

    def setColumnWidth(self, column, width):
        pass

    def clear(self):
        self._top = []
        if self._current is not None:
            previous = self._current
            self._current = None
            self.currentItemChanged.emit(None, previous)
            self.itemSelectionChanged.emit()

    def topLevelItemCount(self):
        return len(self._top)

    def topLevelItem(self, index):
        return self._top[index]

    def expandAll(self):
        pass

    def collapseAll(self):
        pass

    def expandToDepth(self, depth):
        pass

    def currentItem(self):
        return self._current

    def setCurrentItem(self, item):
        if item is not self._current:
            previous = self._current
            self._current = item
            self.currentItemChanged.emit(item, previous)
            self.itemSelectionChanged.emit()


class _Clipboard:
    def __init__(self):
        self.text_value = None

    def setText(self, text):
        self.text_value = text


class _Application:
    clipboard_value = _Clipboard()

    @staticmethod
    def clipboard():
        return _Application.clipboard_value


class _FileDialog:
    next_path = ""

    @staticmethod
    def getSaveFileName(parent, title, default, filter_text):
        return _FileDialog.next_path, filter_text


class _ThreadPool:
    started: ClassVar[list] = []

    @staticmethod
    def globalInstance():
        return _NS(start=lambda task: _ThreadPool.started.append(task))


class _VolumeDialog:
    instances: ClassVar[list] = []

    def __init__(self, path, *, expected_signature=None, parent=None):
        self.path = path
        self.expected_signature = expected_signature
        self.shown = False
        self.closed = False
        _VolumeDialog.instances.append(self)

    def show(self):
        self.shown = True

    def close(self):
        self.closed = True


def _load_panels():
    core = types.ModuleType("PySide6.QtCore")
    core.Signal = _Signal
    core.Qt = _Qt
    core.QObject = _Widget
    core.QRunnable = object
    core.QThreadPool = _ThreadPool
    widgets = types.ModuleType("PySide6.QtWidgets")
    for name, obj in {
        "QAbstractItemView": _NS(
            EditTrigger=_NS(NoEditTriggers=0),
            SelectionBehavior=_NS(SelectRows=1),
        ),
        "QApplication": _Application,
        "QCheckBox": _CheckBox,
        "QComboBox": _ComboBox,
        "QDoubleSpinBox": _DoubleSpinBox,
        "QFileDialog": _FileDialog,
        "QFormLayout": _Layout,
        "QHBoxLayout": _Layout,
        "QLabel": _Label,
        "QLineEdit": _LineEdit,
        "QListWidget": _ListWidget,
        "QMessageBox": _MessageBox,
        "QPlainTextEdit": _PlainTextEdit,
        "QPushButton": _Button,
        "QTableWidget": _TableWidget,
        "QTableWidgetItem": _TableItem,
        "QTabWidget": _TabWidget,
        "QTreeWidget": _TreeWidget,
        "QTreeWidgetItem": _TreeItem,
        "QVBoxLayout": _Layout,
        "QWidget": _Widget,
    }.items():
        setattr(widgets, name, obj)
    volume_view = types.ModuleType("cfdx.volume_skewness_view")
    volume_view.VolumeSkewnessDialog = _VolumeDialog
    fakes = {
        "PySide6.QtCore": core,
        "PySide6.QtWidgets": widgets,
        "cfdx.volume_skewness_view": volume_view,
    }
    saved = {name: sys.modules.get(name) for name in fakes}
    sys.modules.update(fakes)
    try:
        package = Path(__file__).resolve().parents[2] / "src/cfdx/python/cfdx"
        loaded = {}
        for key, filename in (
            ("setup", "setup_panel.py"),
            ("case_file", "case_file_panel.py"),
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


@pytest.fixture(autouse=True)
def _reset_doubles():
    _MessageBox.warnings = []
    _MessageBox.questions = []
    _MessageBox.answer = _MessageBox.StandardButton.No
    _FileDialog.next_path = ""
    _Application.clipboard_value = _Clipboard()
    _ThreadPool.started = []
    _VolumeDialog.instances = []
    yield


def _setup_panel(case=None):
    return _PANELS["setup"].CaseSetupPanel(case if case is not None else Case())


def _summary(tmp_path, **overrides):
    values = {
        "path": tmp_path / "case.cfdx.h5",
        "format": "CFDX",
        "schema_version": "1",
        "is_cfdx": True,
        "has_case_config": False,
        "has_project_config": True,
        "has_mesh": True,
        "mesh_counts_complete": True,
        "preview_supported": True,
        "preview_block_reason": None,
        "n_points": 4,
        "n_faces": 1,
        "n_cells": 1,
        "regions": ("fluid",),
        "scalar_fields": ("p",),
        "vector_fields": ("U",),
        "case_name": "demo",
        "physics": ("incompressible",),
        "numerics": (),
        "boundaries": ("inlet",),
        "attributes": (("format", "CFDX"),),
        "datasets": (
            Hdf5DatasetInfo("/points", (4, 3), "float64", 96, 96, None, None),
            Hdf5DatasetInfo("/cell_faces", (4,), "int64", 32, 32, None, None),
            Hdf5DatasetInfo("/cell_offsets", (2,), "int64", 16, 16, None, None),
            Hdf5DatasetInfo("/owner", (1,), "int64", 8, 8, None, None),
            Hdf5DatasetInfo("/neighbour", (1,), "int64", 8, 8, None, None),
            Hdf5DatasetInfo("/face_vertices", (4,), "int64", 32, 32, None, None),
            Hdf5DatasetInfo("/face_offsets", (2,), "int64", 16, 16, None, None),
        ),
    }
    values.update(overrides)
    return CaseFileSummary(**values)


# ---------------------------------------------------------------- setup panel


def test_physics_enabled_state_is_loaded_and_switching_models_reloads_it():
    case = Case()
    case.physics["incompressible"] = {"enabled": True, "density": 1.225}
    case.physics["energy"] = {"enabled": False, "cp": 1005.0}
    panel = _setup_panel(case)
    assert panel.physics_enabled.isChecked() is True
    panel.physics_model.setCurrentText("energy")
    assert panel.physics_enabled.isChecked() is False
    assert panel.physics_fields["cp"].value() == 1005.0
    panel.physics_model.setCurrentText("incompressible")
    assert panel.physics_enabled.isChecked() is True
    # Applying without touching the checkbox must not disable the model.
    panel._apply_physics()
    assert case.physics["incompressible"]["enabled"] is True


def test_physics_apply_preserves_staged_keys_and_exact_small_values():
    case = Case()
    case.physics["incompressible"] = {"enabled": True}
    case.physics["turbulence"] = {
        "enabled": True,
        "model": "LAMINAR",
        "wall_treatment": "all_y_plus",
        "k_min": 1e-12,
        "corrections": {"rotation_curvature": True},
        "transition": {"model": "gamma"},
        "solver_type": "transient",
        "staged_note": "keep me",
    }
    panel = _setup_panel(case)
    panel.physics_model.setCurrentText("turbulence")
    # The spin box cannot display 1e-12 with 10 decimals, but the stored
    # value must survive an untouched apply, as must the wall treatment
    # chosen in the combo and every staged key the editor does not show.
    panel._apply_physics()
    stored = case.physics["turbulence"]
    assert stored["k_min"] == 1e-12
    assert stored["wall_treatment"] == "all_y_plus"
    assert stored["corrections"] == {"rotation_curvature": True}
    assert stored["transition"] == {"model": "gamma"}
    assert stored["solver_type"] == "transient"
    assert stored["staged_note"] == "keep me"


def test_physics_unknown_choice_is_preserved_not_silently_replaced():
    case = Case()
    case.physics["incompressible"] = {"enabled": True, "algorithm": "PISO"}
    panel = _setup_panel(case)
    assert panel.physics_fields["algorithm"].currentText() == "PISO"
    panel._apply_physics()
    assert case.physics["incompressible"]["algorithm"] == "PISO"


def test_physics_stored_non_solver_ready_model_is_not_silently_swapped():
    case = Case()
    case.physics["incompressible"] = {"enabled": True}
    case.physics["turbulence"] = {"enabled": True, "model": "KEPSILON"}
    panel = _setup_panel(case)
    panel.physics_model.setCurrentText("turbulence")
    assert panel.physics_fields["model"].currentText() == "KEPSILON"
    panel._apply_physics()  # rejected by the turbulence contract, with a warning
    assert case.physics["turbulence"]["model"] == "KEPSILON"
    assert _MessageBox.warnings


def test_physics_invalid_stored_settings_do_not_crash_or_half_rebuild():
    case = Case()
    case.physics["incompressible"] = {"enabled": True, "density": 1.225}
    case.physics["turbulence"] = {"enabled": True, "model": "NO_SUCH_MODEL"}
    case.physics["energy"] = "not-a-mapping"
    panel = _setup_panel(case)
    panel.physics_model.setCurrentText("turbulence")
    assert _MessageBox.warnings or "turbulence" in panel.validation_summary.text()
    # Apply must not write the previous model's fields into turbulence.
    panel._apply_physics()
    assert case.physics["turbulence"] == {"enabled": True, "model": "NO_SUCH_MODEL"}
    panel.physics_model.setCurrentText("energy")
    panel._apply_physics()
    assert case.physics["energy"] == "not-a-mapping"
    # Recovering to a valid model works again.
    panel.physics_model.setCurrentText("incompressible")
    panel._apply_physics()
    assert case.physics["incompressible"]["density"] == 1.225


def test_physics_dependency_gate_uses_strict_enabled_and_allows_disabling():
    case = Case()
    case.physics["incompressible"] = {"enabled": "false"}  # truthy string
    case.physics["energy"] = {"enabled": True}
    panel = _setup_panel(case)
    panel.physics_model.setCurrentText("energy")
    # Dependency is not strictly enabled: the tooltip names the missing
    # model, but the user can still uncheck energy itself.
    assert "incompressible" in panel.physics_enabled.toolTip()
    assert panel.physics_enabled.isEnabled()
    panel.physics_enabled.setChecked(False)
    panel._apply_physics()
    assert case.physics["energy"]["enabled"] is False
    # Re-enabling without the dependency is refused, not silently stored.
    panel.physics_enabled.setChecked(True)
    panel._apply_physics()
    assert case.physics["energy"]["enabled"] is False
    assert _MessageBox.warnings


def test_material_and_initialization_are_loaded_from_case_and_set_case():
    case = Case()
    case.materials["air"] = {
        "density": 1.225,
        "dynamic_viscosity": 1.8e-5,
        "cp": 1005.0,
        "conductivity": 0.026,
        "staged": "keep",
    }
    case.physics["initialization"] = {
        "mode": "uniform",
        "field": "p",
        "value": 101325.0,
        "staged": "keep",
    }
    panel = _setup_panel(case)
    assert panel.material_name.text() == "air"
    assert panel.material_density.value() == 1.225
    assert panel.initialization_field.text() == "p"
    assert panel.initialization_value.value() == 101325.0
    panel._apply_material()
    assert case.materials["air"]["staged"] == "keep"
    panel._apply_initialization()
    assert case.physics["initialization"]["staged"] == "keep"

    other = Case()
    other.materials["water"] = {"density": 998.0, "dynamic_viscosity": 1e-3}
    other.physics["initialization"] = {"mode": "field", "field": "U"}
    panel.set_case(other)
    assert panel.material_name.text() == "water"
    assert panel.material_density.value() == 998.0
    assert panel.initialization_mode.currentText() == "field"
    assert panel.initialization_value.isEnabled() is False


def test_set_case_rejects_invalid_case_without_losing_current_one():
    case = Case()
    panel = _setup_panel(case)
    with pytest.raises((TypeError, ValueError)):
        panel.set_case(None)
    assert panel.case is case
    broken = Case()
    broken.boundaries = {"inlet": {"type": "inlet"}, 42: {"type": "wall"}}
    with pytest.raises((TypeError, ValueError)):
        panel.set_case(broken)
    assert panel.case is case
    assert not panel.boundary_list.signalsBlocked()


def test_diagnostics_validated_before_mutation_and_info_is_not_a_warning():
    panel = _setup_panel()
    panel.set_diagnostics(
        [
            SetupDiagnostic(
                "error", "X", "density is invalid", "physics.incompressible.density"
            )
        ]
    )
    assert panel.physics_fields["density"].toolTip() != ""
    with pytest.raises((TypeError, ValueError)):
        panel.set_diagnostics([object()])
    # Previous diagnostics stay on screen instead of a half-cleared panel.
    assert "density is invalid" in panel.validation_summary.text()
    assert panel.physics_fields["density"].toolTip() != ""

    panel.set_diagnostics([SetupDiagnostic("info", "I", "for your information", "")])
    assert "0 warning(s)" in panel.validation_summary.text()
    assert panel.validation_summary.property("validationState") == ""


def test_diagnostics_unknown_physics_model_does_not_highlight_wrong_field():
    panel = _setup_panel()
    panel.set_diagnostics(
        [
            SetupDiagnostic("warning", "W", "material note", "materials.air.density"),
            SetupDiagnostic("error", "E", "unknown model", "physics.nope.density"),
        ]
    )
    # First error wins the tab selection; the unknown model must not mark
    # the incompressible density editor, nor switch the model combo.
    assert panel.physics_model.currentText() == "incompressible"
    assert panel.physics_fields["density"].toolTip() == ""
    assert panel.tabs.currentIndex() == 1


def test_boundary_load_invalid_stored_patch_keeps_previous_editor_state():
    case = Case()
    case.boundaries["inlet"] = {
        "type": "inlet",
        "fields": ["pressure"],
        "scalar_type": "FIXED_VALUE",
        "value": 2.5,
        "gradient": 0.0,
    }
    case.boundaries["broken"] = {
        "type": "inlet",
        "fields": ["pressure"],
        "scalar_type": "FIXED_VALUE",
        "value": "not-a-number",
        "gradient": 0.0,
    }
    case.boundaries["junk"] = "not-a-mapping"
    panel = _setup_panel(case)
    panel._load_boundary("inlet")
    assert panel.boundary_value.value() == 2.5
    panel._load_boundary("broken")
    assert panel.boundary_name.text() == "inlet"
    assert panel.boundary_value.value() == 2.5
    assert _MessageBox.warnings or panel.boundary_note.text()
    panel._load_boundary("junk")
    assert panel.boundary_name.text() == "inlet"


def test_boundary_string_fields_and_unknown_type_round_trip_honestly():
    case = Case()
    case.boundaries["odd"] = {
        "type": "custom_kind",
        "fields": "pressure",
        "scalar_type": "FIXED_VALUE",
        "value": 1e-13,
        "gradient": 0.0,
    }
    panel = _setup_panel(case)
    panel._load_boundary("odd")
    assert panel.boundary_type.currentText() == "custom_kind"
    assert panel.boundary_field.currentText() == "pressure"
    # Applying an unknown kind is rejected by the boundary contract with a
    # warning; the stored patch is untouched (exact value included).
    panel._apply_boundary()
    assert case.boundaries["odd"]["value"] == 1e-13
    assert case.boundaries["odd"]["type"] == "custom_kind"
    assert _MessageBox.warnings


def test_boundary_exact_small_value_survives_apply():
    case = Case()
    case.boundaries["inlet"] = {
        "type": "inlet",
        "fields": ["k"],
        "scalar_type": "FIXED_VALUE",
        "value": 1e-13,
        "gradient": 0.0,
    }
    panel = _setup_panel(case)
    panel._load_boundary("inlet")
    panel._apply_boundary()
    stored = case.boundaries["inlet"]
    value = stored.get("value")
    if value is None:
        value = stored["field_conditions"]["k"]["value"]
    assert value == 1e-13


def test_remove_boundary_field_uses_matrix_patch_not_edited_name():
    case = Case()
    case.boundaries["inlet"] = {
        "type": "inlet",
        "fields": ["pressure", "temperature"],
        "field_conditions": {
            "pressure": {"scalar_type": "FIXED_VALUE", "value": 1.0, "gradient": 0.0},
            "temperature": {
                "scalar_type": "FIXED_VALUE",
                "value": 300.0,
                "gradient": 0.0,
            },
        },
    }
    case.boundaries["outlet"] = {
        "type": "outlet",
        "fields": ["pressure"],
        "scalar_type": "FIXED_VALUE",
        "value": 0.0,
        "gradient": 0.0,
    }
    panel = _setup_panel(case)
    panel._load_boundary("inlet")
    assert panel.boundary_matrix.rowCount() == 2
    panel.boundary_matrix.setCurrentCell(0, 0)
    field = panel.boundary_matrix.item(0, 0).text()
    # The user edits the name box after selecting the row; removal must
    # still target the patch the matrix shows, not the edited name.
    panel.boundary_name.setText("outlet")
    _MessageBox.answer = _MessageBox.StandardButton.Yes
    panel._remove_boundary_field()
    assert "pressure" in str(case.boundaries["outlet"])
    remaining = str(case.boundaries["inlet"])
    assert field not in remaining or "temperature" in remaining


def test_apply_boundary_preserves_name_and_non_text_metadata_keys():
    # Stored patch metadata is preserved losslessly by the boundary
    # editors; committing it via set_boundary(name, **values) crashed
    # with TypeError ("multiple values for 'name'" / "keywords must be
    # strings") before anything was written.
    case = Case()
    case.boundaries["inlet"] = {
        "type": "inlet",
        "name": "vendor-name",
        7: "meta",
        "fields": ["pressure"],
        "scalar_type": "FIXED_VALUE",
        "value": 1.0,
        "gradient": 0.0,
    }
    panel = _setup_panel(case)
    panel._load_boundary("inlet")
    panel._apply_boundary()
    stored = case.boundaries["inlet"]
    assert stored["name"] == "vendor-name"
    assert stored[7] == "meta"
    assert stored["value"] == 1.0
    assert not _MessageBox.warnings


def test_remove_boundary_field_preserves_name_and_non_text_metadata_keys():
    case = Case()
    case.boundaries["inlet"] = {
        "type": "inlet",
        "name": "vendor-name",
        7: "meta",
        "fields": ["pressure", "temperature"],
        "field_conditions": {
            "pressure": {"scalar_type": "FIXED_VALUE", "value": 1.0, "gradient": 0.0},
            "temperature": {
                "scalar_type": "FIXED_VALUE",
                "value": 300.0,
                "gradient": 0.0,
            },
        },
    }
    panel = _setup_panel(case)
    panel._load_boundary("inlet")
    assert panel.boundary_matrix.rowCount() == 2
    panel.boundary_matrix.setCurrentCell(1, 0)
    assert panel.boundary_matrix.item(1, 0).text() == "temperature"
    _MessageBox.answer = _MessageBox.StandardButton.Yes
    panel._remove_boundary_field()
    stored = case.boundaries["inlet"]
    assert stored["name"] == "vendor-name"
    assert stored[7] == "meta"
    assert stored["fields"] == ["pressure"]
    assert stored["value"] == 1.0
    assert not _MessageBox.warnings


def test_boundary_preset_index_guard_and_signal_blocking_restored():
    panel = _setup_panel()
    panel.boundary_preset.addItem("bogus", 999)
    panel.boundary_preset.setCurrentText("bogus")
    panel._select_boundary_preset()  # must not raise IndexError
    panel.boundary_preset.addItem("bool", True)
    panel.boundary_preset.setCurrentText("bool")
    panel._select_boundary_preset()  # bool is not a preset index


def test_select_mesh_patch_loads_configured_and_names_unconfigured():
    # gui.py calls this on every mesh patch pick; it must exist and route
    # the pick into the Boundaries tab instead of raising AttributeError.
    case = Case()
    case.boundaries["inlet"] = {
        "type": "inlet",
        "fields": ["pressure"],
        "scalar_type": "FIXED_VALUE",
        "value": 2.5,
        "gradient": 0.0,
    }
    panel = _setup_panel(case)
    panel.tabs.setCurrentIndex(0)
    panel.select_mesh_patch("inlet")
    assert panel.tabs.currentIndex() == 2
    assert panel.boundary_name.text() == "inlet"
    assert panel.boundary_value.value() == 2.5
    assert panel.boundary_list.currentItem().text() == "inlet"

    panel.select_mesh_patch("wall-2")  # not configured yet: name it, no commit
    assert panel.tabs.currentIndex() == 2
    assert panel.boundary_name.text() == "wall-2"
    assert panel.boundary_list.currentItem() is None
    assert "wall-2" not in case.boundaries

    for bad in (None, 42, "   ", ["inlet"]):
        with pytest.raises((TypeError, ValueError)):
            panel.select_mesh_patch(bad)
        assert panel.boundary_name.text() == "wall-2"


def test_construction_loads_first_boundary_like_set_case():
    case = Case()
    case.boundaries["inlet"] = {
        "type": "inlet",
        "fields": ["pressure"],
        "scalar_type": "FIXED_VALUE",
        "value": 2.5,
        "gradient": 0.0,
    }
    panel = _setup_panel(case)
    assert panel.boundary_name.text() == "inlet"
    assert panel.boundary_value.value() == 2.5
    assert panel.boundary_list.currentItem().text() == "inlet"


def test_initialization_field_mode_round_trips_and_invalid_resets_editors():
    case = Case()
    panel = _setup_panel(case)
    panel.initialization_mode.setCurrentText("field")
    panel.initialization_field.setText("Usrc")
    panel._apply_initialization()
    # Field mode declares no value; storing value=None made the panel
    # unable to reload its own apply ("value must be a finite number").
    assert case.physics["initialization"] == {"mode": "field", "field": "Usrc"}
    reloaded = _setup_panel(case)
    assert reloaded.initialization_mode.currentText() == "field"
    assert reloaded.initialization_field.text() == "Usrc"
    assert "could not be loaded" not in reloaded.validation_summary.text()

    # Legacy stored value=None (written by older panels) still loads.
    legacy = Case()
    legacy.physics["initialization"] = {"mode": "field", "field": "U", "value": None}
    assert _setup_panel(legacy).initialization_mode.currentText() == "field"

    # An invalid stored initialization must not leave the previous case's
    # editors live: applying them would write stale values into the new case.
    good = Case()
    good.physics["initialization"] = {"mode": "uniform", "field": "p", "value": 5.0}
    panel = _setup_panel(good)
    for stored in (
        {"mode": "bogus", "field": "q", "value": 9.0},
        {"mode": "uniform"},  # missing field/value must not be invented
        {"mode": "field", "field": "U", "value": 5.0},  # ignored value
        {"mode": "uniform", "field": "U V", "value": 1.0},
    ):
        broken = Case()
        broken.physics["initialization"] = stored
        panel.set_case(broken)
        assert panel.initialization_mode.currentText() == "uniform"
        assert panel.initialization_field.text() == "U"
        assert panel.initialization_value.value() == 0.0
        assert "Initialization could not be loaded" in panel.validation_summary.text()


def test_load_errors_combine_and_survive_diagnostics_clear():
    case = Case()
    case.physics["incompressible"] = {"enabled": True, "density": "bad"}
    case.materials["air"] = {"density": "bad"}
    case.physics["initialization"] = {"mode": "bogus"}
    panel = _setup_panel(case)
    summary = panel.validation_summary.text()
    assert "Physics settings" in summary
    assert "Material" in summary
    assert "Initialization" in summary
    assert not panel.physics_button.isEnabled()
    # Clearing diagnostics must not claim "no diagnostics" while the
    # physics apply is still blocked by an unloadable stored model.
    panel.set_diagnostics([])
    assert "Physics settings" in panel.validation_summary.text()
    assert not panel.physics_button.isEnabled()
    # A diagnostic that switches to an unloadable model keeps both messages.
    case.physics["energy"] = "not-a-mapping"
    panel.set_diagnostics(
        [SetupDiagnostic("error", "E", "energy is broken", "physics.energy.cp")]
    )
    assert "energy is broken" in panel.validation_summary.text()
    assert "Physics settings" in panel.validation_summary.text()
    # Recovering physics clears only the physics load error.
    panel.physics_model.setCurrentText("turbulence")
    assert "Physics settings" not in panel.validation_summary.text()
    assert "Material" in panel.validation_summary.text()


def test_diagnostics_hostile_entries_rejected_before_mutation():
    panel = _setup_panel()
    panel.set_diagnostics(
        [
            SetupDiagnostic(
                "error", "X", "density is invalid", "physics.incompressible.density"
            )
        ]
    )
    summary = panel.validation_summary.text()
    tooltip = panel.physics_fields["density"].toolTip()
    assert tooltip

    class _UnhashableSeverity:
        severity: ClassVar = ["error"]
        code = "X"
        message = "m"
        path = ""

    class _HostileProperty:
        @property
        def severity(self):
            raise RuntimeError("boom")

        code = "X"
        message = "m"
        path = ""

    def _raising_generator():
        yield SetupDiagnostic("error", "X", "m", "")
        raise RuntimeError("boom-generator")

    for bad in (
        [_UnhashableSeverity()],
        [_HostileProperty()],
        _raising_generator(),
        "abc",
        None,
        [SetupDiagnostic("error", "X", "m", "")] * 4097,
    ):
        with pytest.raises((TypeError, ValueError)):
            panel.set_diagnostics(bad)
        assert panel.validation_summary.text() == summary
        assert panel.physics_fields["density"].toolTip() == tooltip

    # A replaced widget is rejected before any feedback is cleared.
    panel.material_name = object()
    with pytest.raises(TypeError):
        panel.set_diagnostics([])
    assert panel.validation_summary.text() == summary
    assert panel.physics_fields["density"].toolTip() == tooltip


def test_diagnostics_do_not_highlight_wrong_model_material_or_patch():
    case = Case()
    case.materials["air"] = {"density": 1.0}
    case.boundaries["inlet"] = {"type": "inlet", "fields": ["pressure"]}
    panel = _setup_panel(case)
    panel.set_diagnostics(
        [
            SetupDiagnostic("error", "E", "missing field", "physics.energy.nope"),
            SetupDiagnostic("error", "E", "other material", "materials.water.density"),
            SetupDiagnostic("error", "E", "ghost patch", "boundaries.ghost.type"),
        ]
    )
    # None of these targets is on screen; the displayed editors must not
    # be marked, and the physics model must not switch for a missing field.
    assert panel.physics_model.currentText() == "incompressible"
    assert panel.material_density.toolTip() == ""
    assert panel.boundary_type.toolTip() == ""
    assert "missing field" in panel.validation_summary.text()


def test_hostile_subclasses_do_not_leak_raw_errors():
    class _BadFloat(float):
        def __float__(self):
            raise RuntimeError("boom-float")

    class _BadStr(str):
        def strip(self, *args):
            raise RuntimeError("boom-strip")

    class _BadDict(dict):
        def get(self, *args, **kwargs):
            raise RuntimeError("boom-get")

        def items(self):
            raise RuntimeError("boom-items")

    case = Case()
    case.physics["incompressible"] = {"enabled": True, "density": _BadFloat(1.225)}
    case.materials["air"] = {"density": _BadFloat(1.225)}
    case.physics["initialization"] = {
        "mode": "uniform",
        "field": _BadStr("U"),
        "value": 1.0,
    }
    panel = _setup_panel(case)  # stored values read through the C slots
    assert panel.physics_fields["density"].value() == 1.225
    assert panel.material_density.value() == 1.225
    assert panel.initialization_field.text() == "U"

    # Dict-subclass sections are snapshotted; applies still land in the case.
    case = Case()
    case.physics = _BadDict(incompressible={"enabled": True})
    case.materials = _BadDict()
    case.boundaries = _BadDict()
    panel = _setup_panel(case)
    panel._apply_physics()
    assert case.physics["incompressible"]["enabled"] is True
    panel.material_name.setText("air")
    panel._apply_material()
    assert case.materials["air"]["density"] == 1.0
    panel.boundary_name.setText("inlet")
    panel._apply_boundary()
    assert "inlet" in case.boundaries

    # A hostile Case subclass property is a clean rejection, and the
    # current case survives a failed set_case.
    class _HostileCase(Case):
        @property
        def physics(self):
            raise RuntimeError("boom-physics")

    panel = _setup_panel(case)
    with pytest.raises((TypeError, ValueError)):
        panel.set_case(object.__new__(_HostileCase))
    assert panel.case is case


def test_apply_slots_validate_widgets_case_and_exact_values_before_mutation():
    case = Case()
    case.physics["incompressible"] = {"enabled": True, "density": 1.0}
    panel = _setup_panel(case)
    changed = []
    panel.changed.connect(lambda: changed.append(True))
    panel.physics_fields["density"] = _Label("not an editor")
    with pytest.raises(TypeError):
        panel._apply_physics()
    assert case.physics["incompressible"]["density"] == 1.0
    assert changed == []

    # A tampered exact-value property must not store inf/nan.
    panel = _setup_panel(case)
    panel.changed.connect(lambda: changed.append(True))
    panel.physics_fields["density"].setProperty("cfdxExactValue", float("inf"))
    panel._apply_physics()
    assert case.physics["incompressible"]["density"] == 1.0
    assert _MessageBox.warnings
    panel.physics_fields["algorithm"].addItem("")
    panel.physics_fields["algorithm"].setCurrentText("")
    panel.physics_fields["density"].setProperty("cfdxExactValue", None)
    panel._apply_physics()  # empty choice is not a storable algorithm
    assert case.physics["incompressible"].get("algorithm") != ""

    # Sections replaced after construction: warn, do not crash or mutate.
    case = Case()
    panel = _setup_panel(case)
    panel.changed.connect(lambda: changed.append(True))
    case.physics = []
    panel._apply_physics()
    case.materials = []
    panel.material_name.setText("air")
    panel._apply_material()
    case.boundaries = []
    panel.boundary_name.setText("inlet")
    panel._apply_boundary()
    assert _MessageBox.warnings
    assert changed == []


def test_boundary_name_clean_bounded_and_commit_errors_warn_not_raise():
    case = Case()
    panel = _setup_panel(case)
    changed = []
    panel.changed.connect(lambda: changed.append(True))
    for bad_name in ("a\nb", "a" * 257, "a\u200bb"):
        panel.boundary_name.setText(bad_name)
        panel._apply_boundary()  # warning, not a raw ValueError from the slot
        assert case.boundaries == {}
        assert _MessageBox.warnings
    assert changed == []

    # Another patch with a non-text name (tampered after construction)
    # blocks the apply before anything is written or announced.
    case.boundaries[42] = {"type": "wall"}
    panel.boundary_name.setText("inlet")
    panel._apply_boundary()
    assert "inlet" not in case.boundaries
    assert changed == []

    # Removing a field from a stored patch whose name cannot be committed
    # back warns and leaves the stored patch untouched.
    case = Case()
    case.boundaries["a\nb"] = {
        "type": "inlet",
        "fields": ["pressure", "temperature"],
        "field_conditions": {
            "pressure": {"scalar_type": "FIXED_VALUE", "value": 1.0, "gradient": 0.0},
            "temperature": {
                "scalar_type": "FIXED_VALUE",
                "value": 300.0,
                "gradient": 0.0,
            },
        },
    }
    panel = _setup_panel(case)
    panel._load_boundary("a\nb")
    panel.boundary_matrix.setCurrentCell(0, 0)
    _MessageBox.answer = _MessageBox.StandardButton.Yes
    panel._remove_boundary_field()
    assert case.boundaries["a\nb"]["fields"] == ["pressure", "temperature"]
    assert _MessageBox.warnings


def test_remove_boundary_clears_stale_matrix_and_slots_guard_types():
    case = Case()
    case.boundaries["inlet"] = {
        "type": "inlet",
        "fields": ["pressure"],
        "scalar_type": "FIXED_VALUE",
        "value": 1.0,
        "gradient": 0.0,
    }
    panel = _setup_panel(case)
    assert panel.boundary_matrix.rowCount() == 1
    del case.boundaries["inlet"]  # removed behind the panel's back
    panel._remove_boundary()
    assert panel.boundary_list.count() == 0
    assert panel.boundary_matrix.rowCount() == 0
    assert panel._boundary_matrix_name is None

    with pytest.raises(TypeError):
        panel._load_boundary(["inlet"])
    with pytest.raises(TypeError):
        panel._update_boundary_field_controls(["velocity"])
    summary = panel.validation_summary.text()
    with pytest.raises(TypeError):
        panel._rebuild_physics_fields(["incompressible"])
    assert panel.validation_summary.text() == summary
    assert panel.physics_button.isEnabled()


# ------------------------------------------------------------ case-file panel


def test_set_summary_rejects_invalid_summary_before_mutation(tmp_path):
    panel = _PANELS["case_file"].CaseFilePanel()
    panel.set_summary(_summary(tmp_path))
    status = panel.status.text()
    rows = panel.tree.topLevelItemCount()
    for bad in (
        None,
        object(),
        _summary(tmp_path, n_faces=-5),
        _summary(tmp_path, preview_supported="yes"),
        _summary(tmp_path, regions=("fluid", 42)),
        _summary(
            tmp_path,
            datasets=(
                Hdf5DatasetInfo("/points", (4, 3), "float64", 96, 96, None, None),
                Hdf5DatasetInfo("/points", (4, 3), "float64", 96, 96, None, None),
            ),
        ),
        _summary(tmp_path, path="not-a-path"),
        _summary(tmp_path, file_signature=(1, 2, -3, -4)),
    ):
        with pytest.raises((TypeError, ValueError)):
            panel.set_summary(bad)
        assert panel.status.text() == status
        assert panel.tree.topLevelItemCount() == rows
        assert panel.summary is not None
    # A pre-epoch st_mtime_ns is a legitimate negative signature part.
    panel.set_summary(_summary(tmp_path, file_signature=(1, 2, 3, -1_000_000)))
    assert panel.summary.file_signature == (1, 2, 3, -1_000_000)


def test_case_file_empty_regions_not_invented_and_filter_disables_hidden(tmp_path):
    panel = _PANELS["case_file"].CaseFilePanel()
    panel.set_summary(_summary(tmp_path, regions=()))
    mesh = panel.tree.topLevelItem(1)
    labels = {
        mesh.child(i).text(0): mesh.child(i).text(1) for i in range(mesh.childCount())
    }
    assert labels["Regions"] != "1"

    datasets = panel.tree.topLevelItem(panel.tree.topLevelItemCount() - 2)
    # Find the /points dataset row and select it.
    points = None
    for i in range(datasets.childCount()):
        if datasets.child(i).text(0) == "/points":
            points = datasets.child(i)
    assert points is not None
    panel.tree.setCurrentItem(points)
    assert panel.copy_path_button.isEnabled()
    panel.filter_input.setText("no-such-dataset")
    assert points.isHidden()
    assert not panel.copy_path_button.isEnabled()
    assert not panel.statistics_button.isEnabled()
    panel.copy_selected_dataset_path()
    assert _Application.clipboard_value.text_value is None


def test_case_file_actions_respect_bounds_and_selection_types(tmp_path):
    panel = _PANELS["case_file"].CaseFilePanel()
    # Surface quality is bounded by face count; a disabled action must not
    # run when invoked directly.
    panel.set_summary(_summary(tmp_path, n_faces=10**9))
    assert not panel.mesh_quality_button.isEnabled()
    before = panel.preview.toPlainText()
    panel.compute_surface_quality()
    assert panel.preview.toPlainText() == before
    # Without volume topology datasets the volume action stays disabled
    # and must not open a dialog when invoked directly.
    panel.set_summary(
        _summary(
            tmp_path,
            datasets=(
                Hdf5DatasetInfo("/points", (4, 3), "float64", 96, 96, None, None),
            ),
        )
    )
    assert not panel.volume_quality_button.isEnabled()
    panel.open_volume_skewness()
    assert _VolumeDialog.instances == []

    panel.set_summary(_summary(tmp_path))
    panel._preview_dataset(None, 0)  # must not raise
    _Application.clipboard_value = None
    datasets = panel.tree.topLevelItem(panel.tree.topLevelItemCount() - 2)
    panel.tree.setCurrentItem(datasets.child(0))
    panel.copy_selected_dataset_path()  # clipboard unavailable: no crash


def test_volume_dialog_closed_on_clear_and_replaced_on_reopen(tmp_path):
    panel = _PANELS["case_file"].CaseFilePanel()
    panel.set_summary(_summary(tmp_path))
    assert panel.volume_quality_button.isEnabled()
    panel.open_volume_skewness()
    first = _VolumeDialog.instances[-1]
    assert first.shown
    panel.open_volume_skewness()
    second = _VolumeDialog.instances[-1]
    assert first.closed
    panel.clear()
    assert second.closed
    assert panel.summary is None


def test_quality_task_always_reports_and_ready_validates_snapshot(tmp_path):
    module = _PANELS["case_file"]
    panel = module.CaseFilePanel()
    panel.set_summary(_summary(tmp_path))

    def boom(path, expected_signature=None):
        raise AttributeError("unexpected internal failure")

    original = module.analyze_mesh_health_file
    module.analyze_mesh_health_file = boom
    try:
        panel.compute_volume_health()
        task = _ThreadPool.started[-1]
        task.run()  # must emit ready instead of dying silently
    finally:
        module.analyze_mesh_health_file = original
    assert "failed" in panel.preview.toPlainText()
    assert panel.volume_health_button.isEnabled()

    # A malformed snapshot must not crash the slot or enable export.
    panel.compute_volume_health()
    job_id = panel._quality_job_id
    panel._volume_health_ready(job_id, None, None)
    assert not panel.mesh_health_export.isEnabled()
    assert (
        "failed" in panel.preview.toPlainText()
        or "ignored" in panel.preview.toPlainText()
    )


def test_export_mesh_health_never_overwrites_source_and_is_atomic(tmp_path):
    panel = _PANELS["case_file"].CaseFilePanel()
    source = tmp_path / "case.cfdx.h5"
    source.write_bytes(b"original mesh bytes")
    stat = source.stat()
    signature = (stat.st_dev, stat.st_ino, stat.st_size, stat.st_mtime_ns)
    panel.set_summary(_summary(tmp_path, file_signature=signature))
    panel._mesh_health_snapshot = _NS(
        source_file=str(source),
        file_signature=signature,
        to_dict=lambda: {"ok": True},
    )
    panel.mesh_health_export.setEnabled(True)

    _FileDialog.next_path = str(source)
    panel.export_mesh_health()
    assert source.read_bytes() == b"original mesh bytes"
    assert (
        "rejected" in panel.preview.toPlainText()
        or "failed" in panel.preview.toPlainText()
    )

    destination = tmp_path / "audit.json"
    destination.write_text("previous export", encoding="utf-8")
    panel._mesh_health_snapshot = _NS(
        source_file=str(source),
        file_signature=signature,
        to_dict=lambda: {"bad": float("nan")},
    )
    _FileDialog.next_path = str(destination)
    panel.export_mesh_health()
    assert destination.read_text(encoding="utf-8") == "previous export"

    panel._mesh_health_snapshot = _NS(
        source_file=str(source),
        file_signature=signature,
        to_dict=lambda: {"ok": True},
    )
    panel.export_mesh_health()
    assert json.loads(destination.read_text(encoding="utf-8")) == {"ok": True}
    # No temporary files left behind.
    assert sorted(p.name for p in tmp_path.iterdir()) == ["audit.json", "case.cfdx.h5"]
