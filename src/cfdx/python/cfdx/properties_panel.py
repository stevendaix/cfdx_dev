"""Typed contextual property inspector for the Workbench.

The panel is a thin Qt adapter over the shared PropertyState contracts:
each row's declared type picks its editor widget (real, integer, boolean
or string), the label carries the unit when the contract provides one,
and read-only rows can never offer an edit the domain does not support.

Editors must never silently rewrite the value they display: a spin box
clamps to its range and rounds to its decimals, so a real or integer the
spin box cannot represent exactly (a CFL of 1e-12, a mesh of 3e9 cells)
falls back to a line edit carrying the exact text, and Apply stays
disabled while that text does not parse back to the declared type.
"""

from __future__ import annotations

import math
import re
from collections.abc import Callable

from PySide6.QtWidgets import (
    QCheckBox,
    QDoubleSpinBox,
    QFormLayout,
    QLabel,
    QLineEdit,
    QPushButton,
    QSpinBox,
    QVBoxLayout,
    QWidget,
)

from .application.properties import PropertyState
from .setup_model import ChangeImpact, ParameterType

_REAL_MIN = -1e300
_REAL_MAX = 1e300
_REAL_DECIMALS = 10
_INTEGER_MIN = -2_000_000_000
_INTEGER_MAX = 2_000_000_000
_INTEGER_TEXT = re.compile(r"[+-]?[0-9]+")
# An editable integer row is routed to a native field downstream; text
# beyond int64 cannot be applied honestly, so Apply stays disabled.
_INT64_MIN = -(2**63)
_INT64_MAX = 2**63 - 1

# editor, reader of its typed value, validity probe (None = always valid)
_Editor = tuple[QWidget, Callable[[], object], Callable[[], bool] | None]


def _validated_properties(
    properties: tuple[PropertyState, ...],
) -> tuple[PropertyState, ...]:
    """Snapshot the rows, revalidating each before the form is touched.

    A malformed row (wrong container, non-property entry, a row mutated
    past its frozen contract, a duplicated key) must fail here, while
    the previous rows are still on screen, not halfway through a rebuild
    that leaves a partial, misleading form behind.
    """
    if not isinstance(properties, tuple):
        raise TypeError("properties must be a tuple of PropertyState")
    rows: list[PropertyState] = []
    seen: set[str] = set()
    for prop in properties:
        if not isinstance(prop, PropertyState):
            raise TypeError("properties must be a tuple of PropertyState")
        row = PropertyState(
            prop.key,
            prop.label,
            prop.value,
            prop.kind,
            unit=prop.unit,
            editable=prop.editable,
            impact=prop.impact,
            message=prop.message,
        )
        if row.key in seen:
            raise ValueError(f"duplicate property key: {row.key}")
        seen.add(row.key)
        rows.append(row)
    return tuple(rows)


def _parse_real(text: str) -> float | None:
    try:
        value = float(text.strip())
    except ValueError:
        return None
    return value if math.isfinite(value) else None


def _parse_integer(text: str) -> int | None:
    stripped = text.strip()
    if _INTEGER_TEXT.fullmatch(stripped) is None:
        return None
    value = int(stripped)
    return value if _INT64_MIN <= value <= _INT64_MAX else None


class PropertiesPanel(QWidget):
    """Typed editors for the properties of the current selection."""

    def __init__(self, parent: QWidget | None = None) -> None:
        super().__init__(parent)
        self.setObjectName("workbench.properties")
        self.on_apply: Callable[[str, object], None] | None = None
        self._form = QFormLayout()
        layout = QVBoxLayout(self)
        layout.addLayout(self._form)
        self._form.addRow(QLabel("Select a workflow item"))

    def set_properties(self, properties: tuple[PropertyState, ...]) -> None:
        """Rebuild one typed editor row per declared property."""
        rows = _validated_properties(properties)
        self._clear_form()
        if not rows:
            self._form.addRow(QLabel("No editable properties for this selection"))
            return
        for prop in rows:
            self._add_property(prop)

    def _clear_form(self) -> None:
        while self._form.count():
            item = self._form.takeAt(0)
            if item.widget() is not None:
                item.widget().deleteLater()
            elif item.layout() is not None:
                layout = item.layout()
                while layout.count():
                    child = layout.takeAt(0)
                    if child.widget() is not None:
                        child.widget().deleteLater()

    def _add_property(self, prop: PropertyState) -> None:
        """Add the typed editor, unit label and Apply button of one row."""
        editor, read_value, is_valid = self._editor_for(prop)
        editor.setObjectName(f"workbench.property.{prop.key}")
        self._form.addRow(self._label_for(prop), editor)
        self._describe(prop, editor)
        # A CHOICE row carries no choice list in PropertyState, so the
        # panel cannot offer an honest edit for it: display only.
        if not prop.editable or prop.kind is ParameterType.CHOICE:
            editor.setEnabled(False)
            return
        button = QPushButton("Apply")
        button.setObjectName(f"workbench.property.apply.{prop.key}")
        button.clicked.connect(self._make_apply_handler(prop.key, read_value))
        if is_valid is not None and isinstance(editor, QLineEdit):
            button.setEnabled(is_valid())
            editor.textChanged.connect(lambda _text: button.setEnabled(is_valid()))
        self._form.addRow("", button)

    def _make_apply_handler(
        self, key: str, read_value: Callable[[], object]
    ) -> Callable[[], None]:
        """Bind one property's typed reader to its Apply button."""

        def apply_current() -> None:
            if self.on_apply is None:
                return
            if not callable(self.on_apply):
                raise TypeError("on_apply must be callable or None")
            self.on_apply(key, read_value())

        return apply_current

    def _editor_for(self, prop: PropertyState) -> _Editor:
        """Build the typed editor for one declared property."""
        if prop.kind is ParameterType.REAL:
            value = float(prop.value)
            if (
                prop.editable
                and _REAL_MIN <= value <= _REAL_MAX
                and round(value, _REAL_DECIMALS) == value
            ):
                editor = QDoubleSpinBox()
                editor.setRange(_REAL_MIN, _REAL_MAX)
                editor.setDecimals(_REAL_DECIMALS)
                editor.setValue(value)
                return editor, editor.value, None
            line = QLineEdit(repr(value))
            line.setReadOnly(not prop.editable)
            return (
                line,
                lambda: _parse_real(line.text()),
                lambda: _parse_real(line.text()) is not None,
            )
        if prop.kind is ParameterType.INTEGER:
            value = int(prop.value)
            if _INTEGER_MIN <= value <= _INTEGER_MAX:
                editor = QSpinBox()
                editor.setRange(_INTEGER_MIN, _INTEGER_MAX)
                editor.setValue(value)
                return editor, editor.value, None
            line = QLineEdit(str(value))
            line.setReadOnly(not prop.editable)
            return (
                line,
                lambda: _parse_integer(line.text()),
                lambda: _parse_integer(line.text()) is not None,
            )
        if prop.kind is ParameterType.BOOL:
            editor = QCheckBox()
            editor.setChecked(bool(prop.value))
            return editor, editor.isChecked, None
        line = QLineEdit(str(prop.value))
        if prop.kind is not ParameterType.STRING:
            line.setReadOnly(True)
        return line, line.text, None

    def _describe(self, prop: PropertyState, editor: QWidget) -> None:
        """Surface the declared impact and message as the editor tooltip."""
        notes: list[str] = []
        if prop.impact is ChangeImpact.REQUIRES_RESTART:
            notes.append("Applying this change requires a solver restart")
        elif prop.impact is ChangeImpact.REQUIRES_REBUILD:
            notes.append("Applying this change requires a solver rebuild")
        if prop.kind is ParameterType.CHOICE:
            notes.append("Choice properties are read-only in this panel")
        if prop.message is not None:
            notes.append(prop.message)
        if notes:
            editor.setToolTip("\n".join(notes))

    @staticmethod
    def _label_for(prop: PropertyState) -> str:
        if prop.unit is None:
            return prop.label
        return f"{prop.label} [{prop.unit}]"
