"""Optional Qt controls for a ResultSeries."""

from __future__ import annotations

import math
import operator
import unicodedata
from pathlib import Path

from PySide6.QtCore import Qt, QTimer, Signal
from PySide6.QtWidgets import (
    QComboBox,
    QHBoxLayout,
    QLabel,
    QPushButton,
    QSlider,
    QVBoxLayout,
    QWidget,
)

from .results_series import ResultFrame, ResultSeries

# Same clean/bounded name contract as results_series: field names are
# shown in the combo and status label, so format characters (bidi
# overrides, zero-width) are rejected like control characters, and the
# count/length caps keep a crafted file from flooding the combo box.
_MAX_FIELD_NAME_CHARS = 1024
_MAX_FIELDS = 4096
_MAX_SOURCE_NAME_CHARS = 4096
_MAX_ITERATION = 2**64 - 1
_UNCLEAN_CATEGORIES = frozenset({"Cc", "Cf", "Cs", "Zl", "Zp"})


def _clean_field(value: object, max_chars: int = _MAX_FIELD_NAME_CHARS) -> str:
    if (
        type(value) is not str
        or not value.strip()
        or len(value) > max_chars
        or any(unicodedata.category(char) in _UNCLEAN_CATEGORIES for char in value)
    ):
        raise ValueError("invalid result field name")
    return value


def _fields(values: object) -> tuple[str, ...]:
    if type(values) not in (list, tuple):
        raise TypeError("result fields must be a list or tuple of names")
    if len(values) > _MAX_FIELDS:
        raise ValueError("too many result field names")
    fields = tuple(_clean_field(value) for value in values)
    if len(fields) != len(set(fields)):
        raise ValueError("result field names must be unique")
    return fields


def _non_negative_int(value: object, what: str, maximum: int | None = None) -> int:
    if isinstance(value, bool):
        raise TypeError(f"{what} must be an integer, not bool")
    try:
        result = operator.index(value)  # type: ignore[arg-type]
    except Exception as exc:
        raise TypeError(f"{what} must be an integer") from exc
    if type(result) is bool:
        raise TypeError(f"{what} must be an integer, not bool")
    result = int(result)
    if result < 0:
        raise ValueError(f"{what} must not be negative")
    if maximum is not None and result > maximum:
        raise ValueError(f"{what} is too large")
    return result


def _physical_time(value: object, what: str = "result time") -> float:
    if type(value) not in (int, float):
        raise TypeError(f"{what} must be a finite non-negative number")
    try:
        result = float(value)
    except OverflowError as exc:
        raise ValueError(f"{what} must be a finite non-negative number") from exc
    if not math.isfinite(result) or result < 0:
        raise ValueError(f"{what} must be a finite non-negative number")
    return 0.0 if result == 0 else result


def _validate_series(series: object) -> tuple[ResultSeries, tuple[str, ...]]:
    """Reject a malformed series before any widget or timer is mutated.

    Returns the series with its field-name union, computed here from the
    validated frames so loading never calls back into the series object
    after the panel state has been swapped.
    """
    if not isinstance(series, ResultSeries):
        raise TypeError("result series must be a ResultSeries")
    if type(series.frames) is not tuple:
        raise TypeError("result series frames must be a tuple")
    paths: set[Path] = set()
    names: set[str] = set()
    for position, frame in enumerate(series.frames):
        if not isinstance(frame, ResultFrame):
            raise TypeError("result series frames must be ResultFrame values")
        if not isinstance(frame.path, Path) or not frame.path.name:
            raise TypeError("result frame path must be a Path with a file name")
        _clean_field(frame.path.name, _MAX_SOURCE_NAME_CHARS)
        if frame.path in paths:
            raise ValueError("result series frames must not contain duplicate paths")
        paths.add(frame.path)
        # Exact int, as ResultFrame construction enforces: a subclass
        # stored past that contract could crash the status label format
        # after the panel state has been swapped.
        if type(frame.sequence) is not int or frame.sequence != position:
            raise ValueError("result frame sequence must match its position")
        if frame.time is not None:
            _physical_time(frame.time)
        if not isinstance(frame.complete, bool):
            raise TypeError("result frame complete flag must be a bool")
        names.update(_fields(frame.fields))
        if len(names) > _MAX_FIELDS:
            raise ValueError("too many result field names")
        if frame.iteration is not None:
            if type(frame.iteration) is not int:
                raise TypeError("result frame iteration must be an integer")
            _non_negative_int(frame.iteration, "result frame iteration", _MAX_ITERATION)
        if frame.time_source is not None and (
            type(frame.time_source) is not str
            or frame.time_source not in ("metadata", "filename")
        ):
            raise ValueError("unsupported result time source")
        if frame.time_source is not None and frame.time is None:
            raise ValueError("result time source requires a time value")
    return series, tuple(sorted(names))


class ResultsSeriesPanel(QWidget):
    frame_changed = Signal(object)
    field_changed = Signal(str)

    def __init__(self, parent: QWidget | None = None) -> None:
        super().__init__(parent)
        self.series: ResultSeries | None = None
        self._checkpoint_status: str | None = None
        self.play = QPushButton("Play")
        self.speed = QComboBox()
        self.field = QComboBox()
        self.speed.addItems(["0.5x", "1x", "2x", "4x"])
        self.field.currentTextChanged.connect(self._field_changed)
        self.slider = QSlider()
        self.slider.setOrientation(Qt.Orientation.Horizontal)
        self.slider.valueChanged.connect(self._select)
        self.status = QLabel("No result series loaded")
        row = QHBoxLayout()
        row.addWidget(self.play)
        row.addWidget(self.speed)
        row.addWidget(self.field)
        layout = QVBoxLayout(self)
        layout.addWidget(self.status)
        layout.addLayout(row)
        layout.addWidget(self.slider)
        self.timer = QTimer(self)
        self.timer.timeout.connect(self._advance)
        self.play.clicked.connect(self._toggle)
        self.speed.currentTextChanged.connect(self._speed_changed)
        self._sync_controls()

    def set_series(self, series: ResultSeries) -> None:
        series, names = _validate_series(series)
        previous_field = self.field.currentText()
        self.series = series
        self._checkpoint_status = None
        self.field.blockSignals(True)
        try:
            self.field.clear()
            self.field.addItems(names)
            # A live refresh must not silently drop the field the parent
            # is still displaying; keep it when it still exists.
            if previous_field in names:
                self.field.setCurrentIndex(names.index(previous_field))
            elif names:
                self.field.setCurrentIndex(0)
        finally:
            self.field.blockSignals(False)
        # Resetting the slider must not emit frame_changed for the new
        # series only when the old position was non-zero: loading a
        # series emits neither frame nor field, the caller selects.
        blocked = self.slider.blockSignals(True)
        try:
            self.slider.setRange(0, max(0, len(series.frames) - 1))
            self.slider.setValue(0)
        finally:
            self.slider.blockSignals(blocked)
        if len(series.frames) <= 1:
            # Empty and single-frame series are not playable: playback of
            # the previous series must not keep running over them (same
            # invariant as a standalone checkpoint).
            self._stop_playback()
        self._sync_controls()
        self._update_status()

    def set_checkpoint_fields(
        self, fields: list[str], iteration: int, time: float, source_name: str
    ) -> None:
        """Expose fields from a standalone CFDX DAT checkpoint."""
        names = _fields(fields)
        iteration = _non_negative_int(iteration, "checkpoint iteration", _MAX_ITERATION)
        moment = _physical_time(time, "checkpoint time")
        source = _clean_field(source_name, _MAX_SOURCE_NAME_CHARS)
        # Resolve the status text before mutating any widget, so a
        # rejected checkpoint leaves the previous state intact.
        checkpoint_status = (
            f"Checkpoint — iteration={iteration}, t={moment!r} — {source}"
        )
        # A checkpoint is a single frame: playback of the previous
        # series must not keep running over it.
        self._stop_playback()
        self.series = None
        self.field.blockSignals(True)
        try:
            self.field.clear()
            self.field.addItems(names)
            if names:
                self.field.setCurrentIndex(0)
        finally:
            self.field.blockSignals(False)
        blocked = self.slider.blockSignals(True)
        try:
            self.slider.setRange(0, 0)
            self.slider.setValue(0)
        finally:
            self.slider.blockSignals(blocked)
        self._checkpoint_status = checkpoint_status
        self.status.setText(self._checkpoint_status)
        self._sync_controls()

    def _select(self, index: int) -> None:
        if (
            self.series is not None
            and isinstance(index, int)
            and not isinstance(index, bool)
            and 0 <= index < len(self.series.frames)
        ):
            self.status.setText(self._label(index))
            self.frame_changed.emit(self.series.frames[index])

    def _label(self, index: int) -> str:
        frame = self.series.frames[index]
        time = (
            f"t={_physical_time(frame.time)!r}"
            if frame.time is not None
            else "time=unknown"
        )
        if frame.time_source == "filename":
            time += " (filename fallback)"
        if frame.iteration is not None:
            time += f" | iteration={frame.iteration}"
        state = "" if frame.complete else " [incomplete]"
        field = f" — {self.field.currentText()}" if self.field.currentText() else ""
        return f"{index + 1}/{len(self.series.frames)} — {time}{state} — {frame.path.name}{field}"

    def _update_status(self) -> None:
        if self._checkpoint_status is not None:
            self.status.setText(self._checkpoint_status)
        elif self.series is None:
            self.status.setText("No result series loaded")
        elif self.series.frames:
            self.status.setText(self._label(self.slider.value()))
        else:
            # An empty series must not keep showing the previous frame.
            self.status.setText("No result frames loaded")

    def _stop_playback(self) -> None:
        self.timer.stop()
        self.play.setText("Play")

    def _sync_controls(self) -> None:
        playable = self.series is not None and len(self.series.frames) > 1
        self.play.setEnabled(playable)
        self.speed.setEnabled(playable)
        self.slider.setEnabled(self.series is not None and bool(self.series.frames))
        self.field.setEnabled(self.field.count() > 0)

    def _speed_changed(self, _text: str) -> None:
        if self.timer.isActive():
            self.timer.start(self._interval())

    def _toggle(self) -> None:
        if self.timer.isActive():
            self._stop_playback()
        else:
            if self.series is None or len(self.series.frames) <= 1:
                return
            self.timer.start(self._interval())
            self.play.setText("Pause")

    def _interval(self) -> int:
        try:
            speed = float(self.speed.currentText()[:-1])
        except ValueError:
            speed = 1.0
        if not math.isfinite(speed) or speed <= 0:
            speed = 1.0
        try:
            interval = int(500 / speed)
        except OverflowError:
            interval = 3_600_000
        return max(25, min(3_600_000, interval))

    def _advance(self) -> None:
        if self.series is None or not self.series.frames:
            self._stop_playback()
            return
        nxt = self.slider.value() + 1
        if nxt >= len(self.series.frames):
            self._stop_playback()
            return
        self.slider.setValue(nxt)

    def _field_changed(self, field: str) -> None:
        self._update_status()
        if field:
            self.field_changed.emit(field)
