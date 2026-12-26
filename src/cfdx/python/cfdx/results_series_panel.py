"""Optional Qt controls for a ResultSeries."""

from __future__ import annotations

import math
import operator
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


def _clean_field(value: object) -> str:
    if (
        not isinstance(value, str)
        or not value.strip()
        or any(ord(char) < 0x20 or ord(char) == 0x7F for char in value)
    ):
        raise ValueError(f"invalid result field name: {value!r}")
    try:
        value.encode("utf-8")
    except UnicodeEncodeError as exc:
        raise ValueError(f"invalid result field name: {value!r}") from exc
    return value


def _fields(values: object) -> tuple[str, ...]:
    if isinstance(values, (str, bytes)) or not isinstance(values, (list, tuple)):
        raise TypeError("result fields must be a list or tuple of names")
    fields = tuple(_clean_field(value) for value in values)
    if len(fields) != len(set(fields)):
        raise ValueError("result field names must be unique")
    return fields


def _non_negative_int(value: object, what: str) -> int:
    if isinstance(value, bool):
        raise TypeError(f"{what} must be an integer, not bool")
    try:
        result = operator.index(value)  # type: ignore[arg-type]
    except TypeError as exc:
        raise TypeError(f"{what} must be an integer") from exc
    if result < 0:
        raise ValueError(f"{what} must not be negative")
    return result


def _physical_time(value: object, what: str = "result time") -> float:
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        raise TypeError(f"{what} must be a finite non-negative number")
    try:
        result = float(value)
    except OverflowError as exc:
        raise ValueError(f"{what} must be a finite non-negative number") from exc
    if not math.isfinite(result) or result < 0:
        raise ValueError(f"{what} must be a finite non-negative number")
    return result


def _validate_series(series: object) -> ResultSeries:
    """Reject a malformed series before any widget or timer is mutated."""
    if not isinstance(series, ResultSeries):
        raise TypeError("result series must be a ResultSeries")
    if not isinstance(series.frames, tuple):
        raise TypeError("result series frames must be a tuple")
    for position, frame in enumerate(series.frames):
        if not isinstance(frame, ResultFrame):
            raise TypeError("result series frames must be ResultFrame values")
        if not isinstance(frame.path, Path) or not frame.path.name:
            raise TypeError("result frame path must be a Path with a file name")
        _clean_field(frame.path.name)
        if _non_negative_int(frame.sequence, "result frame sequence") != position:
            raise ValueError("result frame sequence must match its position")
        if frame.time is not None:
            _physical_time(frame.time)
        if not isinstance(frame.complete, bool):
            raise TypeError("result frame complete flag must be a bool")
        _fields(frame.fields)
        if frame.iteration is not None:
            _non_negative_int(frame.iteration, "result frame iteration")
        if frame.time_source not in (None, "metadata", "filename"):
            raise ValueError(f"unsupported result time source: {frame.time_source!r}")
        if frame.time_source is not None and frame.time is None:
            raise ValueError("result time source requires a time value")
    return series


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
        series = _validate_series(series)
        previous_field = self.field.currentText()
        self.series = series
        self._checkpoint_status = None
        names = series.field_names()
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
        iteration = _non_negative_int(iteration, "checkpoint iteration")
        moment = _physical_time(time, "checkpoint time")
        source = _clean_field(source_name)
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
        self._checkpoint_status = (
            f"Checkpoint — iteration={iteration}, t={moment!r} — {source}"
        )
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
            self.frame_changed.emit(self.series.frame(index))

    def _label(self, index: int) -> str:
        frame = self.series.frame(index)
        time = f"t={float(frame.time)!r}" if frame.time is not None else "time=unknown"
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
        return max(25, int(500 / speed))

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
