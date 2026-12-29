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
    blocked, not halfway through a refresh.
    """
    if not isinstance(state, ApplicationState):
        raise TypeError("results state must be an ApplicationState")
    results = state.results
    if not isinstance(results, ResultsState):
        raise TypeError("results must be a ResultsState")
    frames = tuple(
        ResultFrameState(
            frame.stable_id,
            frame.path,
            frame.sequence,
            frame.time,
            frame.iteration,
            frame.complete,
            frame.fields,
        )
        for frame in results.frames
    )
    return ResultsState(
        directory=results.directory,
        frames=frames,
        selected_frame_id=results.selected_frame_id,
        selected_field=results.selected_field,
    )


class ResultsPanel(QWidget):
    """Browse result frames and fields without owning result data."""

    def __init__(self, application: Application, parent: QWidget | None = None) -> None:
        if not isinstance(application, Application):
            raise TypeError("application must be an Application")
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
        # deleted panel never receives another ResultsChanged.
        self._refresh(application.state)
        event_bus = application.events
        callback = self._results_changed
        event_bus.subscribe(ResultsChanged, callback)
        self.destroyed.connect(
            lambda *_args: event_bus.unsubscribe(ResultsChanged, callback)
        )

    def _open_requested(self) -> None:
        if self.on_open is None:
            return
        if not callable(self.on_open):
            raise TypeError("on_open must be callable or None")
        self.on_open()

    def _results_changed(self, event) -> None:
        self._refresh(event.state)

    def _refresh(self, state) -> None:
        results = _validated_results(state)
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
            self.field.addItems(results.field_names)
            if results.selected_field:
                self.field.setCurrentText(results.selected_field)
        finally:
            self.field.blockSignals(was_blocked)
        self.status.setText(" | ".join(status_parts))

    def _frame_changed(self, current, _previous) -> None:
        if current is None:
            return
        stable_id = current.data(Qt.ItemDataRole.UserRole)
        known = {frame.stable_id for frame in self.application.results.frames}
        if not isinstance(stable_id, str) or stable_id not in known:
            # Stale row (results replaced under the panel): resync
            # instead of crashing the slot with KeyError.
            self._refresh(self.application.state)
            return
        self.application.select_result_frame(stable_id)

    def _field_changed(self, field: str) -> None:
        if not field:
            return
        if field not in self.application.results.field_names:
            self._refresh(self.application.state)
            return
        self.application.select_result_field(field)
