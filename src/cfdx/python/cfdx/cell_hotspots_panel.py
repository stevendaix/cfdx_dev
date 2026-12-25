"""Optional Qt viewer for native accepted-iteration per-cell diagnostics.

The sparse top-K overlay is never presented as a full-cell heatmap or a
physical convergence certificate. A bounded trace is parsed on a worker thread.
"""

from __future__ import annotations

import json
import os
import stat
import tempfile
from pathlib import Path

from PySide6.QtCore import QObject, QRunnable, QThreadPool, QTimer, Signal
from PySide6.QtWidgets import (
    QAbstractItemView,
    QComboBox,
    QFileDialog,
    QHBoxLayout,
    QLabel,
    QPushButton,
    QTableWidget,
    QTableWidgetItem,
    QVBoxLayout,
    QWidget,
)

from .cell_convergence import read_cell_trace
from .cell_field_map import CellFieldMap, CellMapError


class _ReadSignals(QObject):
    finished = Signal(int, object, object)


def _error_text(exc: BaseException) -> str:
    return str(exc) or type(exc).__name__


class _ReadJob(QRunnable):
    def __init__(
        self, revision: int, path: Path, signature: tuple[int, int] | None = None
    ) -> None:
        super().__init__()
        self.revision = revision
        self.path = path
        # Signature captured before the read: changes landing during the
        # read must not be marked as already seen.
        self.signature = signature
        self.events = _ReadSignals()

    def run(self) -> None:
        try:
            trace = read_cell_trace(self.path)
            error = None
        except Exception as exc:  # noqa: BLE001 - always report, never wedge _busy
            trace = None
            error = _error_text(exc)
        self.events.finished.emit(self.revision, trace, error)


class _MapJob(QRunnable):
    def __init__(self, revision, source, iteration, metric, mesh, n_cells):
        super().__init__()
        self.revision, self.source = revision, source
        self.iteration, self.metric = iteration, metric
        self.mesh, self.n_cells = mesh, n_cells
        self.events = _ReadSignals()

    def run(self):
        diagnostic = None
        try:
            diagnostic = CellFieldMap(self.source)
            if (
                Path(diagnostic.mesh_source).resolve() != Path(self.mesh).resolve()
                or diagnostic.n_cells != self.n_cells
            ):
                raise CellMapError(
                    "full map mesh is incompatible with selected top-K trace"
                )
            values, clim, title = diagnostic.scalar(self.metric, self.iteration)
            payload = {
                "mesh_source": diagnostic.mesh_source,
                "n_cells": diagnostic.n_cells,
                "iteration": self.iteration,
                "values": values,
                "clim": clim,
                "title": title,
            }
            self.events.finished.emit(self.revision, payload, None)
        except Exception as exc:  # noqa: BLE001 - always report to the panel
            self.events.finished.emit(self.revision, None, _error_text(exc))
        finally:
            if diagnostic is not None:
                diagnostic.close()


class CellHotspotsPanel(QWidget):
    """Progressive spatial diagnosis: inspect, compare and locate actual cell IDs."""

    frame_selected = Signal(object, object, str)  # trace, frame, metric
    full_map_selected = Signal(object)  # values + scale, on originating mesh
    cell_selected = Signal(object, object)  # trace, sample

    def __init__(self, parent: QWidget | None = None) -> None:
        super().__init__(parent)
        self.setObjectName("workbench.cell_hotspots")
        self._source: Path | None = None
        self._signature: tuple[int, int] | None = None
        self._revision = 0
        self._busy = False
        self._refresh_pending = False
        self._summary = ""
        self._map_revision = 0
        self._map_jobs = {}
        self._read_jobs: dict[int, _ReadJob] = {}
        self.trace = None
        self.status = QLabel(
            "Enable spatial diagnostics before Run, or open a real cell_convergence.jsonl. "
            "Only sampled hotspots are shown; no full-field convergence claim."
        )
        self.status.setWordWrap(True)
        self.status.setObjectName("workbench.cell_hotspots.status")
        self.open_button = QPushButton("Open trace…", self)
        self.open_button.setObjectName("workbench.cell_hotspots.open")
        self.open_button.clicked.connect(self._choose_file)
        self.reload_button = QPushButton("Refresh", self)
        self.reload_button.setObjectName("workbench.cell_hotspots.refresh")
        self.reload_button.clicked.connect(lambda: self.refresh(force=True))
        self.export_button = QPushButton("Export report", self)
        self.export_button.setEnabled(False)
        self.export_button.clicked.connect(self._export)
        buttons = QHBoxLayout()
        buttons.addWidget(self.open_button)
        buttons.addWidget(self.reload_button)
        buttons.addWidget(self.export_button)
        self.frame_choice = QComboBox(self)
        self.frame_choice.setObjectName("workbench.cell_hotspots.iteration")
        self.frame_choice.currentIndexChanged.connect(self._show_frame)
        self.metric_choice = QComboBox(self)
        self.metric_choice.setObjectName("workbench.cell_hotspots.metric")
        self.metric_choice.addItem("Momentum row defect / RHS", "momentum")
        self.metric_choice.addItem("Mass imbalance (absolute)", "mass")
        self.metric_choice.addItem("Non-decrease streak", "persistence")
        self.metric_choice.currentIndexChanged.connect(self._show_frame)
        choices = QHBoxLayout()
        choices.addWidget(self.frame_choice)
        choices.addWidget(self.metric_choice)
        self.table = QTableWidget(0, 7, self)
        self.table.setObjectName("workbench.cell_hotspots.table")
        self.table.setHorizontalHeaderLabels(
            ("Cell", "Momentum / RHS", "|mass defect|", "Non-decrease", "X", "Y", "Z")
        )
        self.table.setEditTriggers(QAbstractItemView.EditTrigger.NoEditTriggers)
        self.table.setSelectionBehavior(QAbstractItemView.SelectionBehavior.SelectRows)
        self.table.horizontalHeader().setStretchLastSection(True)
        self.table.itemSelectionChanged.connect(self._select_cell)
        self.history_note = QLabel(
            "Select a cell to see only its recorded top-K snapshots."
        )
        self.history_note.setWordWrap(True)
        self.history_table = QTableWidget(0, 4, self)
        self.history_table.setObjectName("workbench.cell_hotspots.history")
        self.history_table.setHorizontalHeaderLabels(
            ("Accepted iter", "Momentum / RHS", "|mass defect|", "Non-decrease")
        )
        self.history_table.setEditTriggers(QAbstractItemView.EditTrigger.NoEditTriggers)
        self.history_table.horizontalHeader().setStretchLastSection(True)
        self.history_table.setMaximumHeight(150)
        self.notice = QLabel(
            "Residual is A(U,p)U − b(U,p) reassembled at the accepted state. "
            "Momentum values use per-component global RHS scales. "
            "Three non-decreasing transitions are a diagnostic flag, not proof of stagnation. "
            "When a full cell-capable dataset is loaded, sampled cells are coloured on the mesh "
            "with a blue→red scale; unsampled cells remain neutral grey."
        )
        self.notice.setWordWrap(True)
        self.notice.setObjectName("workbench.cell_hotspots.disclaimer")
        layout = QVBoxLayout(self)
        layout.addWidget(self.status)
        layout.addLayout(buttons)
        layout.addLayout(choices)
        layout.addWidget(self.table)
        layout.addWidget(self.history_note)
        layout.addWidget(self.history_table)
        layout.addWidget(self.notice)
        self._pool = QThreadPool.globalInstance()
        self._watch = QTimer(self)
        self._watch.setInterval(2500)
        self._watch.timeout.connect(self.refresh)
        self._watch.start()

    @property
    def source(self) -> Path | None:
        return self._source

    def _clear_trace(self) -> None:
        self.trace = None
        self._summary = ""
        self.frame_choice.clear()
        self.table.setRowCount(0)
        self.history_table.setRowCount(0)
        self.history_note.setText(
            "Select a cell to see its actually recorded samples (gaps are unknown)."
        )
        self.export_button.setEnabled(False)

    def _status_with_summary(self, message: str) -> str:
        return f"{self._summary} | {message}" if self._summary else message

    def set_source(self, path: str | Path | None, *, automatic: bool = False) -> None:
        if not isinstance(automatic, bool):
            raise TypeError("automatic must be a boolean")
        if path is None:
            source = None
        elif isinstance(path, (str, os.PathLike)):
            text = os.fspath(path)
            if not isinstance(text, str) or not text.strip() or "\x00" in text:
                raise ValueError("cell trace source must be a non-empty text path")
            source = Path(text)
            if source.is_dir():
                raise ValueError("cell trace source must be a file, not a directory")
        else:
            raise TypeError("cell trace source must be a string, path or None")
        if source == self._source:
            return
        self._revision += 1
        self._map_revision += 1
        self._source = source
        self._signature = None
        self._clear_trace()
        if source is None:
            self.status.setText("No per-cell diagnostic is attached to this run.")
        else:
            self.status.setText(
                f"{'Observing native run' if automatic else 'Reading spatial diagnostic'}: "
                f"{source} (waiting for the first committed record)"
            )
            self.refresh(force=True)

    def _choose_file(self) -> None:
        path, _ = QFileDialog.getOpenFileName(
            self, "Open CFDX per-cell trace", "", "CFDX JSONL (*.jsonl);;All files (*)"
        )
        if path:
            self.set_source(path)

    def refresh(self, *, force: bool = False) -> None:
        source = self._source
        if source is None:
            return
        if self._busy:
            if force:
                self._refresh_pending = True
            return
        try:
            info = source.stat()
        except FileNotFoundError:
            # A previous trace at this path is not evidence for a new run.
            if self.trace is not None:
                self._signature = None
                self._map_revision += 1
                self._clear_trace()
                self.status.setText(
                    "Cell trace no longer exists; waiting for a new native write."
                )
            return  # Solver has not yet written its opt-in header.
        except OSError as exc:
            self.status.setText(f"Cannot inspect trace: {exc}")
            return
        signature = (info.st_size, info.st_mtime_ns)
        if not force and signature == self._signature:
            return
        if not stat.S_ISREG(info.st_mode):
            self._signature = signature
            self._map_revision += 1
            self._clear_trace()
            self.status.setText(f"Cell trace source is not a regular file: {source}")
            return
        if info.st_size > 32 * 1024 * 1024:
            self._signature = signature
            self._map_revision += 1
            self._clear_trace()
            self.status.setText(
                "Trace exceeds 32 MiB: increase --cell-hotspots-every or inspect via CLI."
            )
            return
        self._revision += 1
        revision = self._revision
        self._busy = True
        job = _ReadJob(revision, source, signature)
        self._read_jobs[revision] = job
        job.events.finished.connect(self._read_finished)
        self._pool.start(job)

    def _read_finished(self, revision: int, trace, error: str | None) -> None:
        job = self._read_jobs.pop(revision, None)
        self._busy = False
        if revision != self._revision or self._source is None:
            # The operator selected another file while this read ran; its
            # refresh was dropped, so start it now instead of waiting for
            # the watch timer.
            self._refresh_pending = False
            if self._source is not None:
                self.refresh(force=True)
            return
        # Record the signature captured before the read, on success and on
        # rejection alike: an unchanged rejected trace is not reparsed on
        # every watch tick, and a change during the read is picked up.
        self._signature = getattr(job, "signature", None)
        if not error:
            try:
                frames = tuple(trace.frames)
                iterations = [frame.iteration for frame in frames]
                if any(
                    isinstance(value, bool) or not isinstance(value, int)
                    for value in iterations
                ):
                    raise ValueError("trace frame iterations must be integers")
                if isinstance(trace.n_cells, bool) or not isinstance(
                    trace.n_cells, int
                ):
                    raise ValueError("trace cell count must be an integer")  # noqa: TRY004
                if not isinstance(trace.complete, bool) or not isinstance(
                    trace.mesh_source, str
                ):
                    raise ValueError("trace metadata is malformed")  # noqa: TRY004
                summary = (
                    f"{trace.n_cells:,} mesh cells | {len(frames)} snapshots | "
                    f"{'complete stream' if trace.complete else 'live / uncompleted stream'} | "
                    f"source: {trace.mesh_source}"
                )
            except (AttributeError, TypeError, ValueError) as exc:
                error = _error_text(exc)
        if error:
            self._map_revision += 1
            self._clear_trace()
            self.status.setText(
                f"Diagnostic rejected (no unverified data displayed): {error}"
            )
        else:
            self.trace = trace
            self._summary = summary
            self.export_button.setEnabled(True)
            self.status.setText(summary)
            selected = self.frame_choice.currentData()
            was_blocked = self.frame_choice.blockSignals(True)
            try:
                self.frame_choice.clear()
                for iteration in iterations:
                    self.frame_choice.addItem(
                        f"Accepted iteration {iteration}", iteration
                    )
                found = (
                    self.frame_choice.findData(selected) if selected is not None else -1
                )
                self.frame_choice.setCurrentIndex(
                    found if found >= 0 else self.frame_choice.count() - 1
                )
            finally:
                self.frame_choice.blockSignals(was_blocked)
            self._show_frame()
        if self._refresh_pending:
            self._refresh_pending = False
            self.refresh(force=True)

    def _current_frame(self):
        if self.trace is None:
            return None
        iteration = self.frame_choice.currentData()
        return next(
            (frame for frame in self.trace.frames if frame.iteration == iteration), None
        )

    def _show_frame(self, *_args) -> None:
        frame = self._current_frame()
        trace = self.trace
        if frame is None or trace is None:
            self.table.setRowCount(0)
            self.history_table.setRowCount(0)
            self.history_note.setText(
                "Select a cell to see its actually recorded samples (gaps are unknown)."
            )
            return
        metric = self.metric_choice.currentData()
        if metric not in ("momentum", "mass", "persistence"):
            self.table.setRowCount(0)
            self.history_table.setRowCount(0)
            self.status.setText(
                self._status_with_summary(f"Unknown hotspot metric: {metric!r}")
            )
            return
        try:
            ranked = frame.ranked(metric, 72)
            rows = [
                (
                    cell,
                    (
                        cell.cell_id,
                        repr(cell.momentum_scaled),
                        repr(cell.mass_imbalance_abs),
                        cell.nondecrease_streak,
                        *(repr(coord) for coord in cell.center),
                    ),
                )
                for cell in ranked
            ]
        except (AttributeError, TypeError, ValueError) as exc:
            self.table.setRowCount(0)
            self.history_table.setRowCount(0)
            self.status.setText(
                self._status_with_summary(
                    f"Hotspot frame rejected (nothing displayed): {_error_text(exc)}"
                )
            )
            return
        self.history_table.setRowCount(0)
        self.history_note.setText(
            "Select a cell to see its actually recorded samples (gaps are unknown)."
        )
        self.table.setRowCount(len(rows))
        for row, (cell, columns) in enumerate(rows):
            for col, value in enumerate(columns):
                item = QTableWidgetItem(str(value))
                if col == 0:
                    item.setData(0x0100, cell)  # Qt.UserRole
                self.table.setItem(row, col, item)
        self.frame_selected.emit(trace, frame, metric)
        self._map_revision += 1
        if self._source is not None:
            native_map = self._source.with_name("cell_convergence_map.bin")
            if native_map.is_file():
                revision = self._map_revision
                job = _MapJob(
                    revision,
                    native_map,
                    frame.iteration,
                    metric,
                    trace.mesh_source,
                    trace.n_cells,
                )
                self._map_jobs[revision] = job
                job.events.finished.connect(self._map_finished)
                self._pool.start(job)

    def _map_finished(self, revision, payload, error) -> None:
        self._map_jobs.pop(revision, None)
        if revision != self._map_revision or self.trace is None:
            return
        if error or not isinstance(payload, dict):
            detail = error or "malformed full-cell map payload"
            self.status.setText(
                self._status_with_summary(
                    f"Full-cell map unavailable; sparse hotspots remain: {detail}"
                )
            )
        else:
            self.full_map_selected.emit(payload)

    def _select_cell(self) -> None:
        row = self.table.currentRow()
        if row < 0 or self.trace is None:
            return
        item = self.table.item(row, 0)
        cell = item.data(0x0100) if item is not None else None
        if cell is None:
            return
        cell_id = getattr(cell, "cell_id", None)
        if isinstance(cell_id, bool) or not isinstance(cell_id, int):
            self.history_table.setRowCount(0)
            self.history_note.setText("Selected row does not identify a cell.")
            return
        try:
            history = self.trace.observed_history(cell_id)
            rows = [
                (
                    accepted_iter,
                    repr(sample.momentum_scaled),
                    repr(sample.mass_imbalance_abs),
                    sample.nondecrease_streak,
                )
                for accepted_iter, sample in history
            ]
        except (AttributeError, TypeError, ValueError):
            self.history_table.setRowCount(0)
            self.history_note.setText(
                f"Cell {cell_id} is not part of the loaded trace; "
                "select a cell from the current frame."
            )
            return
        self.history_table.setRowCount(len(rows))
        for line, values in enumerate(rows):
            for column, value in enumerate(values):
                self.history_table.setItem(line, column, QTableWidgetItem(str(value)))
        self.history_note.setText(
            f"Cell {cell_id} • {len(rows)} recorded snapshots. "
            "Missing snapshots are unknown; the streak itself was computed by the solver "
            "over every accepted nonlinear iteration."
        )
        self.cell_selected.emit(self.trace, cell)

    def _export(self) -> None:
        if self.trace is None:
            return
        path, _ = QFileDialog.getSaveFileName(
            self,
            "Export CFDX cell hotspot diagnostic",
            "cell_hotspots_report.json",
            "JSON (*.json)",
        )
        if not path:
            return
        destination = Path(path)
        try:
            if destination.is_dir():
                raise ValueError("export destination is a directory")
            if self._source is not None and (
                destination.resolve() == self._source.resolve()
                or (
                    destination.exists() and os.path.samefile(destination, self._source)
                )
            ):
                raise ValueError(
                    "export destination is the source trace itself; choose another file"
                )
            payload = (
                json.dumps(
                    self.trace.to_dict(), indent=2, sort_keys=True, allow_nan=False
                )
                + "\n"
            )
            # Serialize first, then replace atomically: a failed export
            # never truncates an existing report.
            handle, temporary = tempfile.mkstemp(
                dir=destination.parent,
                prefix=destination.name + ".",
                suffix=".tmp",
            )
            try:
                with os.fdopen(handle, "w", encoding="utf-8") as stream:
                    stream.write(payload)
                os.replace(temporary, destination)
            except BaseException:
                try:
                    os.unlink(temporary)
                except OSError:
                    pass
                raise
        except (OSError, ValueError) as exc:
            self.status.setText(
                self._status_with_summary(
                    f"Cannot export diagnostic report: {_error_text(exc)}"
                )
            )
        else:
            self.status.setText(
                self._status_with_summary(f"Exported diagnostic report: {destination}")
            )
