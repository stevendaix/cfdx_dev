"""Qt results browser backed by Application.results state."""

from __future__ import annotations

from collections.abc import Callable

from PySide6.QtCore import Qt
from PySide6.QtWidgets import (
    QComboBox,
    QLabel,
    QListWidget,
    QPushButton,
    QVBoxLayout,
    QWidget,
)

from .application import Application, ResultsChanged
from .application.results import ResultFrameState, ResultsState
from .application.state import ApplicationState


def _validated_results(state: ApplicationState) -> ResultsState:
    """Snapshot the results, revalidating before any widget is touched.

    A state mutated past its frozen contract must fail here, while the
    previous frames are still on screen and no widget has its signals
    blocked, not halfway through a refresh. Exact types only: a
    subclass can override a field with a hostile property, and a
    tampered frames container (string, dict, generator) must be
    rejected as a whole instead of leaking a raw AttributeError or
    being consumed entry by entry.
    """
    if type(state) is not ApplicationState:
        raise TypeError("results state must be an ApplicationState")
    try:
        results = state.results
    except AttributeError:
        raise TypeError("results state must be an ApplicationState") from None
    if type(results) is not ResultsState:
        raise TypeError("results must be a ResultsState")
    try:
        raw_frames = results.frames
        directory = results.directory
        selected_frame_id = results.selected_frame_id
        selected_field = results.selected_field
    except AttributeError:
        raise ValueError("results state is corrupt") from None
    if type(raw_frames) not in (tuple, list):
        raise ValueError("results frames must be a tuple of ResultFrameState")
    frames: list[ResultFrameState] = []
    for frame in raw_frames:
        if type(frame) is not ResultFrameState:
            raise ValueError("results frames must be a tuple of ResultFrameState")
        try:
            values = (
                frame.stable_id,
                frame.path,
                frame.sequence,
                frame.time,
                frame.iteration,
                frame.complete,
                frame.fields,
            )
        except AttributeError:
            raise ValueError("result frame state is corrupt") from None
        frames.append(ResultFrameState(*values))
    return ResultsState(
        directory=directory,
        frames=tuple(frames),
        selected_frame_id=selected_frame_id,
        selected_field=selected_field,
    )


class ResultsPanel(QWidget):
    """Browse result frames and fields without owning result data."""

    def __init__(self, application: Application, parent: QWidget | None = None) -> None:
        # Exact Application: a subclass can override state/events with
        # hostile properties that crash construction after subscribing.
        if type(application) is not Application:
            raise TypeError("application must be an Application")
        if parent is not None and not isinstance(parent, QWidget):
            raise TypeError("parent must be a QWidget or None")
        super().__init__(parent)
        self.application = application
        self.on_open: Callable[[], None] | None = None
        self.setObjectName("workbench.results_panel")
        self.open_button = QPushButton("Open Results Directory…")
        self.frame_list = QListWidget()
        self.field = QComboBox()
        self.status = QLabel("No results loaded")
        layout = QVBoxLayout(self)
        layout.addWidget(self.open_button)
        layout.addWidget(QLabel("Frames"))
        layout.addWidget(self.frame_list, 1)
        layout.addWidget(QLabel("Field"))
        layout.addWidget(self.field)
        layout.addWidget(self.status)
        self.open_button.clicked.connect(self._open_requested)
        self.frame_list.currentItemChanged.connect(self._frame_changed)
        self.field.currentTextChanged.connect(self._field_changed)
        # Refresh before subscribing: a panel whose first refresh fails
        # must not stay subscribed and crash later publications. The
        # destroyed hook unsubscribes, like the other panels, so a
        # deleted panel never receives another ResultsChanged. Hook
        # destroyed first so a failed subscribe cannot leak a
        # subscription with no unsubscribe path.
        self._refresh(application.state)
        event_bus = application.events
        callback = self._results_changed
        self.destroyed.connect(
            lambda *_args: event_bus.unsubscribe(ResultsChanged, callback)
        )
        event_bus.subscribe(ResultsChanged, callback)

    def _open_requested(self) -> None:
        on_open = self.on_open
        if on_open is None:
            return
        if not callable(on_open):
            raise TypeError("on_open must be callable or None")
        on_open()

    def _results_changed(self, event) -> None:
        if type(event) is not ResultsChanged:
            raise TypeError("event must be a ResultsChanged")
        self._refresh(event.state)

    def _validated_application_results(self) -> ResultsState:
        application = self.application
        if type(application) is not Application:
            raise TypeError("application must be an Application")
        return _validated_results(application.state)

    def _refresh(self, state) -> None:
        results = _validated_results(state)
        # Validate the widgets before touching any of them: a replaced
        # field/status widget otherwise failed after the frame list
        # had already been swapped, leaving list and status describing
        # different results.
        if type(self.frame_list) is not QListWidget:
            raise TypeError("frame_list must be a QListWidget")
        if type(self.field) is not QComboBox:
            raise TypeError("field must be a QComboBox")
        if type(self.status) is not QLabel:
            raise TypeError("status must be a QLabel")
        rows: list[tuple[str, str]] = []
        selected_row = -1
        for row, frame in enumerate(results.frames):
            time = f"t={frame.time!r}" if frame.time is not None else "time=?"
            suffix = " [incomplete]" if not frame.complete else ""
            rows.append((f"{row + 1}: {time}{suffix} — {frame.path}", frame.stable_id))
            if frame.stable_id == results.selected_frame_id:
                selected_row = row
        status_parts = [f"{len(results.frames)} frame(s)"]
        if results.selected_frame_id:
            status_parts.append(results.selected_frame_id)
        if results.selected_field:
            status_parts.append(results.selected_field)
        field_names = results.field_names
        status_text = " | ".join(status_parts)

        was_blocked = self.frame_list.blockSignals(True)
        try:
            self.frame_list.clear()
            for text, stable_id in rows:
                self.frame_list.addItem(text)
                list_item = self.frame_list.item(self.frame_list.count() - 1)
                list_item.setData(Qt.ItemDataRole.UserRole, stable_id)
            if selected_row >= 0:
                self.frame_list.setCurrentRow(selected_row)
        finally:
            self.frame_list.blockSignals(was_blocked)
        was_blocked = self.field.blockSignals(True)
        try:
            self.field.clear()
            self.field.addItems(field_names)
            if results.selected_field:
                self.field.setCurrentText(results.selected_field)
        finally:
            self.field.blockSignals(was_blocked)
        self.status.setText(status_text)

    def _frame_changed(self, current, _previous) -> None:
        if current is None:
            return
        # A stale or corrupt row resyncs instead of crashing the slot:
        # the item may have no data() or data() may raise, and the
        # stored id may be a hostile str subclass whose hash/eq raise.
        try:
            stable_id = current.data(Qt.ItemDataRole.UserRole)
        except Exception:  # noqa: BLE001 - corrupt row, resync below
            stable_id = None
        results = self._validated_application_results()
        known = {frame.stable_id for frame in results.frames}
        if type(stable_id) is not str or stable_id not in known:
            self._refresh(self.application.state)
            return
        self.application.select_result_frame(stable_id)

    def _field_changed(self, field: str) -> None:
        if type(field) is str and not field:
            return
        results = self._validated_application_results()
        if type(field) is not str or field not in results.field_names:
            self._refresh(self.application.state)
            return
        self.application.select_result_field(field)
