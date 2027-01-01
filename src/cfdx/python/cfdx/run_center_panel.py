"""Qt solver cockpit with bounded logs and evidence-first convergence plots."""

from __future__ import annotations

import json
import math
import os
import tempfile
from pathlib import Path
from weakref import ref

from PySide6.QtCore import QTimer, Signal
from PySide6.QtWidgets import (
    QAbstractItemView,
    QCheckBox,
    QComboBox,
    QFileDialog,
    QHBoxLayout,
    QLabel,
    QPushButton,
    QTableWidget,
    QTableWidgetItem,
    QTabWidget,
    QTextEdit,
    QVBoxLayout,
    QWidget,
)

from .application import (
    Application,
    ApplicationState,
    ApplicationStateChanged,
    EventBus,
    RunCenterModel,
    RunCenterState,
)
from .cell_hotspots_panel import CellHotspotsPanel
from .convergence_diagnostics import MetricTrend, analyze_monitor_series, metric_group
from .convergence_evidence import ConvergenceEvidence
from .monitors import MonitorSample, MonitorSeries
from .runner import validate_command
from .theme import DEFAULT_THEME, style_scientific_plot, theme_tokens

_SPATIAL_FLAGS = ("--cell-hotspots", "--cell-map-full")
_ACTIONS = ("run", "pause", "resume", "stop")


def _exact_number(value: object) -> str:
    """Render a reported quantity without ``:g`` precision loss."""
    if type(value) in (int, float):
        return repr(value)
    return "—"


def _read_optional(owner: object, name: str, what: str) -> object:
    """Read a duck-typed controller attribute without leaking raw errors.

    The application facade accepts duck-typed controllers, so a missing
    attribute is a legitimate ``None``; a hostile property is not.
    """
    try:
        return getattr(owner, name, None)
    except Exception:  # noqa: BLE001 - hostile property is invalid input
        raise TypeError(f"{what} must be readable") from None


def _bounded_error(exc: BaseException) -> str:
    try:
        message = str(exc)
    except Exception:  # noqa: BLE001 - hostile exception text
        return type(exc).__name__
    return message if len(message) <= 512 else message[:511] + "…"


class RunCenterPanel(QWidget):
    """Live diagnostics, never a surrogate for the solver convergence gate."""

    _state_event = Signal(object)
    cell_frame_selected = Signal(object, object, str)
    full_cell_map_selected = Signal(object)
    cell_hotspot_selected = Signal(object, object)
    cell_overlay_cleared = Signal()
    full_cell_map_cleared = Signal()
    cell_hotspot_selection_cleared = Signal()
    _GROUPS = (
        "All reported",
        "Nonlinear / equation",
        "Conservation",
        "Linear solve",
        "State updates",
        "Other reported",
    )

    def __init__(self, application: Application, parent: QWidget | None = None) -> None:
        # Exact Application: a subclass can override state/events with
        # hostile properties that crash construction after subscribing.
        if type(application) is not Application:
            raise TypeError("application must be an Application")
        if parent is not None and not isinstance(parent, QWidget):
            raise TypeError("parent must be a QWidget or None")
        super().__init__(parent)
        self.application = application
        self.setObjectName("workbench.run_center")
        self.status = QLabel("No execution attached")
        self.metrics = QLabel("Iteration: — | Time: — | CFL: —")
        self.verdict = QLabel("Solver convergence evidence: not available")
        self.verdict.setObjectName("workbench.run.verdict")
        self.verdict.setWordWrap(True)
        self.output = QTextEdit()
        self.output.setObjectName("workbench.run.logs")
        self.output.setReadOnly(True)
        self.output.setPlaceholderText("Solver output will appear here")
        self._visible_output: tuple[str, ...] = ()
        self.run_button = QPushButton("Run")
        self.pause_button = QPushButton("Pause")
        self.resume_button = QPushButton("Resume")
        self.stop_button = QPushButton("Stop")
        self.spatial_diagnostics = QCheckBox("Cell hotspots (opt-in)", self)
        self.full_cell_map = QCheckBox("Full per-cell map (opt-in, 512 MiB cap)", self)
        self.full_cell_map.setObjectName("workbench.run.full_cell_map_opt_in")
        self.full_cell_map.setToolTip(
            "Observational full-field map, no physics acceptance change; max 512 MiB"
        )
        self.full_cell_map.toggled.connect(self._full_cell_map_toggled)
        self.spatial_diagnostics.setObjectName("workbench.run.cell_hotspots_opt_in")
        self.spatial_diagnostics.setToolTip(
            "Add --cell-hotspots to the native CFDX solver command for the next run. "
            "Creates a bounded, live per-cell diagnostic without changing solver tolerances."
        )
        controls = QHBoxLayout()
        for button in (
            self.run_button,
            self.pause_button,
            self.resume_button,
            self.stop_button,
        ):
            controls.addWidget(button)
        layout = QVBoxLayout(self)
        layout.addWidget(self.status)
        layout.addWidget(self.metrics)
        layout.addWidget(self.verdict)
        layout.addLayout(controls)
        layout.addWidget(self.spatial_diagnostics)
        layout.addWidget(self.full_cell_map)

        self.tabs = QTabWidget(self)
        self.tabs.setObjectName("workbench.run.tabs")
        convergence = QWidget(self)
        convergence_layout = QVBoxLayout(convergence)
        self.convergence_notice = QLabel(
            "Diagnostic only: slope/oscillation and plots are computed from actual "
            "solver telemetry; they are not scientific convergence criteria."
        )
        self.convergence_notice.setWordWrap(True)
        convergence_layout.addWidget(self.convergence_notice)
        self.metric_filter = QComboBox(self)
        self.metric_filter.setObjectName("workbench.run.metric_filter")
        self.metric_filter.addItems(self._GROUPS)
        self.metric_filter.currentTextChanged.connect(self._refresh_monitor_details)
        convergence_layout.addWidget(self.metric_filter)
        self.table = QTableWidget(0, 6, self)
        self.table.setObjectName("workbench.run.metric_table")
        self.table.setHorizontalHeaderLabels(
            (
                "Group",
                "Quantity",
                "Latest",
                "Trend",
                "Decades / iteration",
                "History",
            )
        )
        self.table.setEditTriggers(QAbstractItemView.EditTrigger.NoEditTriggers)
        self.table.setSelectionBehavior(QAbstractItemView.SelectionBehavior.SelectRows)
        self.table.horizontalHeader().setStretchLastSection(True)
        convergence_layout.addWidget(self.table)
        self.plot = None
        self._plot_curves: dict[str, object] = {}
        try:
            import pyqtgraph as pg
        except ImportError:
            pg = None
        if pg is not None:
            plot = pg.PlotWidget(self)
            style_scientific_plot(plot, DEFAULT_THEME)
            plot.setObjectName("workbench.run.residual_plot")
            plot.setLogMode(x=False, y=True)
            plot.setLabel("bottom", "Iteration")
            plot.setLabel("left", "Reported magnitude (log scale)")
            plot.showGrid(x=True, y=True, alpha=0.18)
            plot.addLegend()
            convergence_layout.addWidget(plot)
            self.plot = plot
        self.tabs.addTab(convergence, "Convergence")
        # Native, persisted evidence is deliberately separate from transient
        # console telemetry. A filled Evidence tab requires *both* fresh
        # CFDX-EXECUTION and CFDX-CONVERGENCE v1 artifacts.
        evidence_tab = QWidget(self)
        evidence_layout = QVBoxLayout(evidence_tab)
        self.evidence_summary = QLabel(
            "No verified native execution artifacts for this run"
        )
        self.evidence_summary.setObjectName("workbench.run.evidence_summary")
        self.evidence_summary.setWordWrap(True)
        evidence_layout.addWidget(self.evidence_summary)
        self.evidence_table = QTableWidget(0, 3, self)
        self.evidence_table.setObjectName("workbench.run.evidence_table")
        self.evidence_table.setHorizontalHeaderLabels(
            ("Group", "Final metric", "Reported value")
        )
        self.evidence_table.setEditTriggers(
            QAbstractItemView.EditTrigger.NoEditTriggers
        )
        self.evidence_table.horizontalHeader().setStretchLastSection(True)
        evidence_layout.addWidget(self.evidence_table)
        self.export_evidence = QPushButton("Export verified evidence (JSON)")
        self.export_evidence.setObjectName("workbench.run.export_evidence")
        self.export_evidence.setEnabled(False)
        self.export_evidence.clicked.connect(self._export_evidence)
        evidence_layout.addWidget(self.export_evidence)
        self.tabs.addTab(evidence_tab, "Evidence")
        self.cell_hotspots = CellHotspotsPanel(self)
        self.tabs.addTab(self.cell_hotspots, "Cell hotspots")
        self.cell_hotspots.frame_selected.connect(self.cell_frame_selected.emit)
        self.cell_hotspots.full_map_selected.connect(self.full_cell_map_selected.emit)
        self.cell_hotspots.cell_selected.connect(self.cell_hotspot_selected.emit)
        self.cell_hotspots.overlay_cleared.connect(self.cell_overlay_cleared.emit)
        self.cell_hotspots.full_map_cleared.connect(self.full_cell_map_cleared.emit)
        self.cell_hotspots.cell_selection_cleared.connect(
            self.cell_hotspot_selection_cleared.emit
        )
        self.tabs.addTab(self.output, "Logs")
        layout.addWidget(self.tabs)
        self._trends = ()
        # Flags this panel appended to the runner command; preconfigured
        # flags are never claimed or removed by the checkboxes.
        self._spatial_flags_added: set[str] = set()
        self._last_series = None
        self._last_evidence = None
        self._last_evidence_error = None
        self.run_button.clicked.connect(self._run_with_cell_diagnostics)
        self.pause_button.clicked.connect(lambda: self._invoke("pause"))
        self.resume_button.clicked.connect(lambda: self._invoke("resume"))
        self.stop_button.clicked.connect(lambda: self._invoke("stop"))
        self._state_event.connect(self._state_changed)
        self._refresh_timer = QTimer(self)
        self._refresh_timer.setSingleShot(True)
        self._refresh_timer.setInterval(120)
        self._refresh_timer.timeout.connect(self._flush_state)
        self._pending_state = None
        panel_ref = ref(self)

        def queue_state_event(event: object) -> None:
            panel = panel_ref()
            if panel is not None:
                panel._state_event.emit(event)

        # Refresh before subscribing: a panel whose first refresh fails
        # must not stay subscribed and crash later publications. Hook
        # destroyed first so a failed subscribe cannot leak a
        # subscription with no unsubscribe path.
        self._refresh(application.state)
        event_bus = application.events
        if type(event_bus) is not EventBus:
            raise TypeError("application events must be an EventBus")
        self.destroyed.connect(
            lambda *_args: event_bus.unsubscribe(
                ApplicationStateChanged, queue_state_event
            )
        )
        event_bus.subscribe(ApplicationStateChanged, queue_state_event)

    def _full_cell_map_toggled(self, enabled: bool) -> None:
        if enabled is True and type(self.spatial_diagnostics) is QCheckBox:
            self.spatial_diagnostics.setChecked(True)

    def apply_theme(self, theme: str) -> None:
        """Refresh only the plot chrome; solver records remain unchanged."""
        # Validate even without a plot: an unsupported theme must never
        # be silently accepted just because pyqtgraph is absent.
        theme_tokens(theme)
        if self.plot is not None:
            style_scientific_plot(self.plot, theme)

    def _validated_application(self) -> Application:
        application = self.application
        if type(application) is not Application:
            raise TypeError("application must be an Application")
        return application

    def _validate_widgets(self, names: tuple[str, ...] | None = None) -> None:
        # Validate the widgets before touching any of them: a replaced
        # widget otherwise failed halfway through a refresh, leaving
        # status, evidence, logs and buttons describing different runs.
        widget_types = {
            "status": QLabel,
            "metrics": QLabel,
            "verdict": QLabel,
            "convergence_notice": QLabel,
            "evidence_summary": QLabel,
            "output": QTextEdit,
            "run_button": QPushButton,
            "pause_button": QPushButton,
            "resume_button": QPushButton,
            "stop_button": QPushButton,
            "export_evidence": QPushButton,
            "spatial_diagnostics": QCheckBox,
            "full_cell_map": QCheckBox,
            "metric_filter": QComboBox,
            "table": QTableWidget,
            "evidence_table": QTableWidget,
            "cell_hotspots": CellHotspotsPanel,
        }
        for name, widget_type in widget_types.items():
            if names is not None and name not in names:
                continue
            if type(getattr(self, name, None)) is not widget_type:
                raise TypeError(f"{name} must be a {widget_type.__name__}")

    def _validated_spatial_flags(self) -> set[str]:
        flags = self._spatial_flags_added
        if type(flags) is not set or not flags.issubset(_SPATIAL_FLAGS):
            raise TypeError("spatial diagnostic flags are corrupt")
        return set(flags)

    def _run_with_cell_diagnostics(self, *_args: object) -> None:
        """Never enable an unsupported telemetry flag on an unrelated runner."""
        self._validate_widgets(("status", "spatial_diagnostics", "full_cell_map"))
        application = self._validated_application()
        try:
            flags_added = self._validated_spatial_flags()
        except TypeError as exc:
            self.status.setText(f"Run unavailable: {_bounded_error(exc)}")
            return
        center = application.run_center
        if center is None:
            self.status.setText("No execution controller attached")
            return
        if type(center) is not RunCenterModel:
            self.status.setText("Run unavailable: invalid run center")
            return
        try:
            controller = _read_optional(center, "controller", "run center controller")
            runner = (
                None
                if controller is None
                else _read_optional(controller, "runner", "controller runner")
            )
            raw_command = (
                None
                if runner is None
                else _read_optional(runner, "command", "runner command")
            )
        except TypeError as exc:
            self.status.setText(f"Run unavailable: {_bounded_error(exc)}")
            return
        if runner is None:
            self.status.setText("Run unavailable: no runner attached")
            return
        try:
            command = validate_command(raw_command)
        except (TypeError, ValueError) as exc:
            self.status.setText(
                f"No valid solver command configured: {_bounded_error(exc)}"
            )
            return
        spatial_checked = self.spatial_diagnostics.isChecked() is True
        full_checked = self.full_cell_map.isChecked() is True
        if spatial_checked or full_checked:
            executable = Path(command[0]).name.casefold()
            if executable not in (
                "cfdx_production_solver",
                "cfdx_production_solver.exe",
            ):
                self.status.setText(
                    "Cell hotspot opt-in requires the native cfdx_production_solver CLI. "
                    "Configure that executable or turn off the checkbox."
                )
                return
            desired = {"--cell-hotspots"}
            if full_checked:
                desired.add("--cell-map-full")
            # Drop only flags this panel added and no longer wants;
            # preconfigured flags stay untouched either way.
            remove = flags_added - desired
            new_command = tuple(arg for arg in command if arg not in remove)
            extra = tuple(
                flag
                for flag in _SPATIAL_FLAGS
                if flag in desired and flag not in new_command
            )
            new_command += extra
            new_flags = (flags_added - remove) | set(extra)
        elif flags_added:
            new_command = tuple(arg for arg in command if arg not in flags_added)
            new_flags = set()
        else:
            new_command = command
            new_flags = flags_added
        if new_command != command:
            try:
                runner.command = new_command
            except Exception as exc:  # noqa: BLE001 - duck-typed runner setter
                # The command still carries the old flags, so the panel
                # must keep claiming them: forgetting them here would
                # leave them in the command after unchecking.
                self.status.setText(f"Run unavailable: {_bounded_error(exc)}")
                return
        # The command already reflects the desired flags (or was just
        # updated to), so the panel claim can follow it.
        self._spatial_flags_added = new_flags
        self._invoke("run")

    def _invoke(self, action: str) -> None:
        if type(action) is not str or action not in _ACTIONS:
            raise ValueError("unknown run action")
        self._validate_widgets(("status",))
        application = self._validated_application()
        try:
            getattr(application, action)()
        except (
            ValueError,
            RuntimeError,
            OSError,
            NotImplementedError,
            TypeError,
            KeyError,
            AttributeError,
        ) as exc:
            self.status.setText(f"{action.title()} unavailable: {_bounded_error(exc)}")

    def _state_changed(self, event) -> None:
        # Batch high-frequency stdout/stderr events; never update Qt widgets
        # directly from a solver thread.
        if type(event) is not ApplicationStateChanged:
            raise TypeError("event must be an ApplicationStateChanged")
        if type(event.state) is not ApplicationState:
            raise TypeError("event state must be an ApplicationState")
        if type(self._refresh_timer) is not QTimer:
            raise TypeError("_refresh_timer must be a QTimer")
        self._pending_state = event.state
        if not self._refresh_timer.isActive():
            self._refresh_timer.start()

    def _flush_state(self) -> None:
        if self._pending_state is not None:
            pending_state = self._pending_state
            # Clear first: a failing refresh must not leave a stale
            # pending state to be retried by the next timer tick.
            self._pending_state = None
            self._refresh(pending_state)

    def _refresh(self, _state) -> None:
        # Snapshot and validate everything before touching a widget: a
        # tampered center/state/evidence/trend or a replaced widget
        # must fail here, while the previous run is still on screen,
        # not halfway through leaving status, evidence, logs and
        # buttons describing different runs.
        application = self._validated_application()
        self._validate_widgets()
        flags_added = self._validated_spatial_flags()
        center = application.run_center
        if center is None:
            # A different CFDX project must never inherit old spatial
            # samples; clear the source before any widget changes.
            self.cell_hotspots.set_source(None)
            self.status.setText("No execution controller attached")
            self.metrics.setText("Iteration: — | Time: — | CFL: —")
            self.verdict.setText("Solver convergence evidence: not available")
            self.convergence_notice.setText(
                "Diagnostic only: slope/oscillation and plots are computed from actual "
                "solver telemetry; they are not scientific convergence criteria."
            )
            self.output.clear()
            self._visible_output = ()
            self.table.setRowCount(0)
            self._trends = ()
            self._last_series = None
            self._refresh_evidence(None, "no execution controller attached")
            for button in (
                self.run_button,
                self.pause_button,
                self.resume_button,
                self.stop_button,
            ):
                button.setEnabled(False)
            return
        if type(center) is not RunCenterModel:
            raise TypeError("run_center must be a RunCenterModel")
        controller = _read_optional(center, "controller", "run center controller")
        if controller is None:
            raise TypeError("run center controller must be readable")
        runner = _read_optional(controller, "runner", "controller runner")
        state = center.state
        if type(state) is not RunCenterState:
            raise TypeError("run center state must be a RunCenterState")
        # Revalidate: a state mutated past its frozen contract must
        # not be rendered verbatim.
        state.__post_init__()
        status_text = f"Process state: {state.simulation_state.value}"
        cfl = state.latest_metrics.cfl if state.latest_metrics else None
        cfl_text = _exact_number(cfl) if cfl is not None else "—"
        metrics_text = (
            f"Iteration: {state.iteration} | Time: {_exact_number(state.time)} "
            f"| CFL: {cfl_text}"
        )
        if state.convergence_verdict is True:
            verdict_text = "Native execution verdict: converged (two fresh artifacts). Independent physical qualification remains required."
        elif state.convergence_verdict is False:
            verdict_text = "Native execution verdict: NOT converged (overall model including requested physics)."
        else:
            verdict_text = "NOT VERIFIED — no fresh compatible execution.json + convergence.json. A zero process exit is not convergence."
        # Validate the evidence now; rendering happens below, after
        # the spatial source, so a bad certificate changes nothing.
        self._prepare_evidence(
            state.convergence_evidence, state.convergence_evidence_error
        )
        # Link the spatial trace only to runs launched with the native
        # opt-in. Never auto-load an old file from a directory used by
        # another run, and never follow a non-Path output directory.
        raw_command = (
            None
            if runner is None
            else _read_optional(runner, "command", "runner command")
        )
        try:
            command = validate_command(raw_command)
        except (TypeError, ValueError):
            command = ()
        output_dir = _read_optional(
            controller, "_run_output_dir", "controller output directory"
        )
        hotspot_source: Path | None = None
        clear_hotspots = False
        if "--cell-hotspots" in command and type(output_dir) is Path:
            hotspot_source = output_dir / "cell_convergence.jsonl"
        elif flags_added:
            source = _read_optional(
                self.cell_hotspots, "source", "cell hotspots source"
            )
            clear_hotspots = source is not None
        output = state.output
        visible = self._visible_output
        if type(visible) is not tuple or any(type(line) is not str for line in visible):
            visible = ()
        if output[: len(visible)] == visible:
            append_lines: tuple[str, ...] | None = output[len(visible) :]
            full_text = None
        else:
            # A new run or bounded rolling history invalidates the prior view.
            append_lines = None
            full_text = "\n".join(output)
        try:
            scroll = self.output.verticalScrollBar()
            follow = scroll.value() >= scroll.maximum() - 10
        except Exception:  # noqa: BLE001 - unreadable scrollbar, do not follow
            scroll = None
            follow = False
        series = _read_optional(
            controller, "monitor_series", "controller monitor series"
        )
        try:
            trends = analyze_monitor_series(series)
        except ValueError as exc:
            trends = ()
            series_for_plot = None
            notice_text = f"Invalid solver telemetry: {_bounded_error(exc)}"
        else:
            series_for_plot = series
            notice_text = (
                "Reported solver measurements only. Trend is a diagnostic, "
                "not a convergence certificate."
            )
        group = self.metric_filter.currentText()
        rows, filtered = self._prepare_monitor(trends, group)
        plot_data = self._prepare_plot(series_for_plot, filtered)
        running = state.simulation_state.value == "RUNNING"
        paused = state.simulation_state.value == "PAUSED"
        supports_pause = (
            _read_optional(runner, "supports_pause", "runner supports_pause")
            if runner is not None
            else False
        )
        if type(supports_pause) is not bool:
            supports_pause = False

        # Everything is prepared; mutate now, spatial source first.
        if hotspot_source is not None:
            self.cell_hotspots.set_source(hotspot_source, automatic=True)
        elif clear_hotspots:
            self.cell_hotspots.set_source(None)
        self.status.setText(status_text)
        self.metrics.setText(metrics_text)
        self.verdict.setText(verdict_text)
        self._refresh_evidence(
            state.convergence_evidence, state.convergence_evidence_error
        )
        if append_lines is not None:
            for line in append_lines:
                self.output.append(line)
        else:
            self.output.setPlainText(full_text)
        self._visible_output = output
        if follow and scroll is not None:
            try:
                scroll.setValue(scroll.maximum())
            except Exception:  # noqa: BLE001, S110 - scrollbar vanished mid-refresh
                pass
        self.convergence_notice.setText(notice_text)
        self._last_series = series_for_plot
        self._trends = trends
        self._render_monitor(rows, plot_data)
        self.run_button.setEnabled(not running and not paused)
        self.pause_button.setEnabled(running and supports_pause)
        self.resume_button.setEnabled(paused and supports_pause)
        self.stop_button.setEnabled(running or paused)

    @staticmethod
    def _prepare_evidence(
        evidence, error: str | None
    ) -> tuple[str, tuple[tuple[str, str, str], ...], bool]:
        """Validate and render evidence text/rows before any widget changes."""
        if error is not None and (type(error) is not str or len(error) > 16384):
            raise ValueError("convergence evidence error must be bounded text")
        if evidence is None:
            message = "No fresh, native execution certificate available."
            if error:
                message += f" Details: {error}"
            return message, (), False
        if type(evidence) is not ConvergenceEvidence:
            raise TypeError("convergence evidence must be a ConvergenceEvidence")
        # Revalidate: a certificate mutated past its frozen contract
        # (NaN metric, duplicate name) is not solver evidence.
        evidence.__post_init__()
        summary = (
            f"Native solver verdict: {'CONVERGED' if evidence.overall_converged else 'NOT CONVERGED'}"
            f" | flow={evidence.flow_converged} | iterations={evidence.iterations}"
            f" | flow history={evidence.flow_history_count} | reason: {evidence.reason}\n"
            "SHA-256 integrity recorded for execution.json and convergence.json. "
            "This is a solver verdict, NOT independent verification/validation."
        )
        rows = tuple(
            (metric_group(name), name, f"{value:.9g}")
            for name, value in evidence.final_metrics
        )
        return summary, rows, True

    def _refresh_evidence(self, evidence, error: str | None) -> None:
        self._validate_widgets(
            ("evidence_summary", "evidence_table", "export_evidence")
        )
        summary, rows, export_enabled = self._prepare_evidence(evidence, error)
        if evidence is self._last_evidence and error == self._last_evidence_error:
            return
        self.evidence_table.setRowCount(len(rows))
        for row, labels in enumerate(rows):
            for col, label in enumerate(labels):
                self.evidence_table.setItem(row, col, QTableWidgetItem(label))
        self.evidence_summary.setText(summary)
        self.export_evidence.setEnabled(export_enabled)
        # Cache only after a successful render: caching first meant a
        # failed render poisoned the cache and a retry with the same
        # evidence returned early, leaving the stale table on screen.
        self._last_evidence = evidence
        self._last_evidence_error = error

    def _export_evidence(self, *_args: object) -> None:
        self._validate_widgets(("evidence_summary",))
        evidence = self._last_evidence
        if evidence is None:
            return
        try:
            # Never offer a file dialog for a certificate that no
            # longer validates; it must not be exported as evidence.
            self._prepare_evidence(evidence, None)
        except (TypeError, ValueError) as exc:
            self.evidence_summary.setText(
                f"Evidence export failed: {_bounded_error(exc)}"
            )
            return
        path, _ = QFileDialog.getSaveFileName(
            self,
            "Export verified run evidence",
            "cfdx-run-evidence.json",
            "JSON (*.json)",
        )
        if not path:
            return
        if type(path) is not str:
            self.evidence_summary.setText("Evidence export failed: invalid path")
            return
        destination = Path(path)
        try:
            # Serialize fully, fsync, then replace atomically: a failed
            # or interrupted export must never truncate or half-write
            # an evidence file already on disk.
            payload = (
                json.dumps(
                    evidence.to_dict(), indent=2, sort_keys=True, allow_nan=False
                )
                + "\n"
            ).encode("utf-8")
            if destination.is_dir():
                raise IsADirectoryError(f"{destination} is a directory")
            handle, temporary = tempfile.mkstemp(
                dir=destination.parent,
                prefix=destination.name + ".",
                suffix=".tmp",
            )
            try:
                with os.fdopen(handle, "wb") as stream:
                    stream.write(payload)
                    stream.flush()
                    os.fsync(stream.fileno())
                os.replace(temporary, destination)
            except BaseException:
                try:
                    Path(temporary).unlink(missing_ok=True)
                except OSError:
                    pass
                raise
        except (OSError, TypeError, ValueError, RecursionError) as exc:
            self.evidence_summary.setText(
                f"Evidence export failed: {_bounded_error(exc)}"
            )

    def _prepare_monitor(
        self, trends, group: object
    ) -> tuple[tuple[tuple[str, ...], ...], tuple[MetricTrend, ...]]:
        """Validate trends and render rows before the table is touched."""
        if type(group) is not str or group not in self._GROUPS:
            # A tampered filter item resyncs to the full list instead
            # of crashing the slot or hiding every metric.
            group = "All reported"
        if type(trends) not in (tuple, list):
            raise TypeError("trends must be a tuple of MetricTrend")
        rows: list[tuple[str, ...]] = []
        filtered: list[MetricTrend] = []
        for trend in trends:
            if type(trend) is not MetricTrend:
                raise TypeError("trends must be a tuple of MetricTrend")
            trend.__post_init__()
            if group != "All reported" and trend.group != group:
                continue
            filtered.append(trend)
            rows.append(
                (
                    trend.group,
                    trend.name,
                    f"{trend.last:.5g}",
                    trend.trend,
                    f"{trend.decades_per_iteration:+.3g}"
                    if trend.decades_per_iteration is not None
                    else "—",
                    trend.sparkline,
                )
            )
        return tuple(rows), tuple(filtered)

    def _prepare_plot(
        self, series, filtered: tuple[MetricTrend, ...]
    ) -> tuple[tuple[str, tuple[int, ...], tuple[float, ...]], ...] | None:
        """Snapshot plot points before old curves are removed."""
        if self.plot is None:
            return None
        for name in ("removeItem", "plot"):
            if not callable(_read_optional(self.plot, name, f"plot {name}")):
                raise TypeError("plot must provide removeItem and plot")
        if type(self._plot_curves) is not dict:
            raise TypeError("plot curves are corrupt")
        if series is None:
            return ()
        if type(series) is not MonitorSeries:
            raise ValueError("invalid monitor series")
        try:
            samples = series.samples
        except Exception:  # noqa: BLE001 - hostile attribute is invalid input
            raise ValueError("invalid monitor samples") from None
        if type(samples) not in (list, tuple):
            raise ValueError("invalid monitor samples")
        snapshot: list[tuple[int, dict]] = []
        for sample in samples[-512:]:
            if type(sample) is not MonitorSample:
                raise ValueError("invalid monitor sample")
            if type(sample.iteration) is not int or sample.iteration < 0:
                raise ValueError("invalid monitor iteration")
            if type(sample.values) is not dict:
                raise ValueError("invalid monitor values")
            snapshot.append((sample.iteration, sample.values))
        curves = []
        for trend in filtered[:8]:
            x: list[int] = []
            y: list[float] = []
            for iteration, values in snapshot:
                if trend.name not in values:
                    continue
                value = values[trend.name]
                if type(value) not in (int, float) or not math.isfinite(value):
                    raise ValueError("invalid monitor value")
                x.append(iteration)
                y.append(max(abs(float(value)), 1e-300))
            curves.append((trend.name, tuple(x), tuple(y)))
        return tuple(curves)

    def _render_monitor(self, rows, plot_data) -> None:
        self.table.setSortingEnabled(False)
        try:
            self.table.setRowCount(len(rows))
            for row, columns in enumerate(rows):
                for col, value in enumerate(columns):
                    self.table.setItem(row, col, QTableWidgetItem(value))
            if plot_data is not None:
                for curve in list(self._plot_curves.values()):
                    self.plot.removeItem(curve)
                self._plot_curves = {}
                if plot_data:
                    import pyqtgraph as pg

                    for index, (name, x, y) in enumerate(plot_data):
                        curve = self.plot.plot(
                            list(x),
                            list(y),
                            name=name,
                            pen=pg.mkPen(pg.intColor(index, hues=8), width=1.5),
                        )
                        self._plot_curves[name] = curve
        finally:
            # Sorting must be restored even if rendering fails, or the
            # table stays silently unsortable for the rest of the run.
            self.table.setSortingEnabled(True)

    def _refresh_monitor_details(self, *_args: object) -> None:
        self._validate_widgets(("metric_filter", "table"))
        group = self.metric_filter.currentText()
        rows, filtered = self._prepare_monitor(self._trends, group)
        plot_data = self._prepare_plot(self._last_series, filtered)
        self._render_monitor(rows, plot_data)
