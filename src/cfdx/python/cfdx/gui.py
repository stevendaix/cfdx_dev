"""Optional PySide6 GUI for CFDX case setup and solver execution."""

from __future__ import annotations

from math import isfinite
from numbers import Real
from pathlib import Path

from .case import validated_mpi_ranks
from .case_io import read_case, read_case_with_dat, save_case, save_case_with_dat
from .dat_io import read_dat_restart
from .execution import ExecutionController
from .mesh_model import read_mesh_catalog
from .native_solver_preflight import (
    check_native_production_case,
    is_native_production_solver,
    native_production_command,
)
from .output import OutputThrottle
from .results_series import discover_result_series
from .runner import SolverRunner
from .session import CFDXSession, ChangeImpact, SimulationState
from .tui import TuiRenderer
from .validation import validate_case
from .watcher import ResultWatcher

_CFL_DISPLAY_MIN = 0.0
_CFL_DISPLAY_MAX = 1.0e6
_CFL_DEFAULT = 1.0


def _cfl_display_value(numerics: object) -> float:
    """Return a spin-box-safe CFL display value without touching the case.

    A loaded case may carry an invalid ``numerics.cfl`` (None, text, a
    boolean, a non-finite or hostile number): ``validate_case`` reports it,
    but the window must still open so the user can see and fix it.  The
    previous ``float(numerics.get("cfl", 1.0))`` raised in the constructor,
    and in ``_replace_session`` it raised after the session had already
    been swapped, so a failed open left the new case in place behind a
    stale case path.  Invalid values display as the default, finite values
    are clamped to the spin-box range, and the case value itself is never
    rewritten here.
    """
    if not isinstance(numerics, dict):
        return _CFL_DEFAULT
    try:
        value = numerics.get("cfl", _CFL_DEFAULT)
    except Exception:  # noqa: BLE001 - a hostile mapping is invalid input
        return _CFL_DEFAULT
    if isinstance(value, bool) or not isinstance(value, Real):
        return _CFL_DEFAULT
    try:
        number = float(value)
    except (OverflowError, RuntimeError, TypeError, ValueError):
        return _CFL_DEFAULT
    if not isfinite(number):
        return _CFL_DEFAULT
    return min(max(number, _CFL_DISPLAY_MIN), _CFL_DISPLAY_MAX)


try:
    from PySide6.QtCore import QObject, Qt, QTimer, Signal
    from PySide6.QtWidgets import (
        QApplication,
        QDoubleSpinBox,
        QFileDialog,
        QFormLayout,
        QHBoxLayout,
        QLabel,
        QMainWindow,
        QMessageBox,
        QPlainTextEdit,
        QPushButton,
        QTabWidget,
        QTreeWidget,
        QTreeWidgetItem,
        QVBoxLayout,
        QWidget,
    )
except ImportError:  # pragma: no cover
    QApplication = None
    QObject = object
    Signal = None


if QApplication is not None:
    from .gui_3d import PyVistaQtView
    from .mesh_browser_panel import MeshBrowserPanel
    from .results_series_panel import ResultsSeriesPanel
    from .setup_panel import CaseSetupPanel

    class SessionSignals(QObject):
        state_changed = Signal(object)
        output = Signal(str, bool)
        metrics_changed = Signal(object)
        results_changed = Signal()

    class CFDXMainWindow(QMainWindow):
        """Fluent-like shell with one session, controller and explicit case files."""

        def __init__(
            self,
            session: CFDXSession | None = None,
            results_dir: Path | None = None,
            execution_controller: ExecutionController | None = None,
        ) -> None:
            super().__init__()
            self.session = session or CFDXSession()
            self.controller = execution_controller
            # Command/cwd of a controller this window created itself; an
            # injected controller (None here) is never rebuilt implicitly.
            self._controller_command: tuple[tuple[str, ...], Path] | None = None
            self._case_path: Path | None = None
            self._restart_dat: Path | None = None
            self._result_source: Path | None = None
            # Why the 3D view could not be built, kept aside because the
            # status label is overwritten by later result selections and
            # must not become the body of the "3D view unavailable" modal.
            self._view3d_unavailable_reason: str | None = None
            # (frame path, message) of the load error last shown modally,
            # so a watcher refresh does not re-open the same modal for a
            # frame that keeps failing while other files change.
            self._reported_result_error: tuple[Path, str] | None = None
            self._dirty = False
            self.signals = SessionSignals()

            self.setWindowTitle(f"CFDX — {self.session.case.name}")
            self.resize(1200, 760)

            self._output_throttle = OutputThrottle(self._append_output_now)
            self._flush_timer = QTimer(self)
            self._flush_timer.setInterval(50)
            self._flush_timer.timeout.connect(self._output_throttle.flush)
            self._flush_timer.start()
            self._result_watcher = (
                ResultWatcher(results_dir, self.signals.results_changed.emit)
                if results_dir is not None
                else None
            )

            self._build_actions()
            self._build_ui()
            self._connect_controller()
            self._install_shortcuts()
            self.refresh()
            from .theme import apply_workbench_theme

            apply_workbench_theme(self)
            if self._result_watcher is not None:
                self._result_watcher.start()

        def _build_actions(self) -> None:
            file_menu = self.menuBar().addMenu("File")
            self.open_case_action = file_menu.addAction("Read Case…")
            self.open_case_dat_action = file_menu.addAction("Read Case + DAT…")
            self.open_dat_action = file_menu.addAction("Read DAT Checkpoint…")
            self.open_dat_result_action = file_menu.addAction("Read DAT Result…")
            file_menu.addSeparator()
            self.save_case_action = file_menu.addAction("Save Case")
            self.save_case_as_action = file_menu.addAction("Save Case As…")
            self.save_case_dat_action = file_menu.addAction("Save Case + DAT…")
            file_menu.addSeparator()
            self.open_mesh_action = file_menu.addAction("Open Mesh…")
            self.open_results_action = file_menu.addAction("Open Results Directory…")
            file_menu.addSeparator()
            self.exit_action = file_menu.addAction("Exit")

            run_menu = self.menuBar().addMenu("Run")
            self.run_action = run_menu.addAction("Run")
            self.pause_action = run_menu.addAction("Pause")
            self.resume_action = run_menu.addAction("Resume")
            self.stop_action = run_menu.addAction("Stop")
            run_menu.addSeparator()
            self.check_case_action = run_menu.addAction("Check Case")

            self.open_case_action.triggered.connect(self._open_case)
            self.open_case_dat_action.triggered.connect(self._open_case_with_dat)
            self.open_dat_action.triggered.connect(self._open_dat_checkpoint)
            self.open_dat_result_action.triggered.connect(self._open_dat_result)
            self.save_case_action.triggered.connect(self._save_case)
            self.save_case_as_action.triggered.connect(self._save_case_as)
            self.save_case_dat_action.triggered.connect(self._save_case_with_dat)
            self.open_mesh_action.triggered.connect(self._open_mesh)
            self.open_results_action.triggered.connect(self._open_results_directory)
            self.exit_action.triggered.connect(self.close)
            self.run_action.triggered.connect(self._run)
            self.pause_action.triggered.connect(self._pause)
            self.resume_action.triggered.connect(self._resume)
            self.stop_action.triggered.connect(self._stop)
            self.check_case_action.triggered.connect(self._check_case)

        def _build_ui(self) -> None:
            central = QWidget()
            layout = QHBoxLayout(central)
            self.tree = QTreeWidget()
            self.tree.setHeaderLabels(["Case"])
            self.log = QPlainTextEdit()
            self.log.setReadOnly(True)
            self.status = QLabel()
            self.file_status = QLabel("Unsaved case")
            self.file_status.setToolTip("Persistent case and restart artifacts")

            self.run_button = QPushButton("Run")
            self.pause_button = QPushButton("Pause")
            self.resume_button = QPushButton("Resume")
            self.stop_button = QPushButton("Stop")
            self.check_case_button = QPushButton("Check Case")
            controls = QHBoxLayout()
            for button in (
                self.run_button,
                self.pause_button,
                self.resume_button,
                self.stop_button,
                self.check_case_button,
            ):
                controls.addWidget(button)

            self.parameters = QFormLayout()
            self.cfl = QDoubleSpinBox()
            self.cfl.setRange(_CFL_DISPLAY_MIN, _CFL_DISPLAY_MAX)
            self.cfl.setDecimals(6)
            self.cfl.setValue(_cfl_display_value(self.session.case.numerics))
            self.cfl.valueChanged.connect(self._set_cfl)
            self.parameters.addRow("CFL", self.cfl)

            self.mesh_browser = MeshBrowserPanel()
            self.mesh_browser.selection_changed.connect(self._mesh_selection_changed)
            self.results_series = ResultsSeriesPanel()
            self.results_series.frame_changed.connect(self._result_frame_changed)
            self.results_series.field_changed.connect(self._result_field_changed)
            self.setup_panel = CaseSetupPanel(self.session.case)
            self.setup_panel.changed.connect(self._mark_dirty)

            setup_container = QWidget()
            setup_layout = QVBoxLayout(setup_container)
            setup_layout.addWidget(QLabel("Mesh and case definition"))
            setup_layout.addWidget(self.mesh_browser)
            setup_layout.addWidget(self.setup_panel, 1)

            run_container = QWidget()
            run_layout = QVBoxLayout(run_container)
            run_layout.addWidget(self.status)
            run_layout.addWidget(self.file_status)
            run_layout.addLayout(controls)
            run_layout.addLayout(self.parameters)
            run_layout.addWidget(self.log, 1)

            visualization = QWidget()
            visualization_layout = QVBoxLayout(visualization)
            result_controls = QHBoxLayout()
            self.open_result_button = QPushButton("Open VTU / VTK…")
            self.result_status = QLabel("No result loaded")
            result_controls.addWidget(self.open_result_button)
            result_controls.addWidget(self.result_status, 1)
            visualization_layout.addLayout(result_controls)
            visualization_layout.addWidget(self.results_series)
            try:
                self.view3d = PyVistaQtView()
                visualization_layout.addWidget(self.view3d, 1)
            except RuntimeError as exc:
                self.view3d = None
                self._view3d_unavailable_reason = str(exc)
                self.result_status.setText(str(exc))

            tabs = QTabWidget()
            tabs.addTab(setup_container, "Setup")
            tabs.addTab(run_container, "Run")
            tabs.addTab(visualization, "Results")

            layout.addWidget(self.tree, 1)
            layout.addWidget(tabs, 3)
            self.setCentralWidget(central)
            self.open_result_button.clicked.connect(self._open_result)

            self.run_button.clicked.connect(self._run)
            self.pause_button.clicked.connect(self._pause)
            self.resume_button.clicked.connect(self._resume)
            self.stop_button.clicked.connect(self._stop)
            self.check_case_button.clicked.connect(self._check_case)
            self.signals.state_changed.connect(self._refresh_status)
            self.signals.output.connect(self._queue_output)
            self.signals.metrics_changed.connect(self._refresh_metrics)
            self.signals.results_changed.connect(self._refresh_results)

        def _open_mesh(self) -> bool:
            path, _ = QFileDialog.getOpenFileName(
                self,
                "Open CFDX Mesh",
                str(self._case_path.parent if self._case_path else ""),
                "CFDX mesh (*.h5);;All files (*)",
            )
            if not path:
                return False
            try:
                catalog = read_mesh_catalog(path)
                # Load the 3D view before publishing the catalog: a failed
                # preview must not leave the browser describing a mesh the
                # view never loaded.
                if self.view3d is not None:
                    self.view3d.load_cfdx_mesh(path)
                self.mesh_browser.set_catalog(catalog)
                return True
            except (OSError, RuntimeError, TypeError, ValueError, KeyError) as exc:
                self._show_error("Open Mesh failed", str(exc))
                return False

        def _refresh_results(self) -> None:
            """Refresh the live result series after a watched file change."""
            watcher = self._result_watcher
            if watcher is None or not watcher.directory.is_dir():
                return
            try:
                current_index = self.results_series.slider.value()
                series = discover_result_series(watcher.directory, inspect_fields=True)
                self.results_series.set_series(series)
                if series.frames:
                    index = min(current_index, len(series.frames) - 1)
                    # set_series reset the slider to 0 with signals
                    # blocked; restoring a non-zero index unblocked would
                    # emit frame_changed and load the frame (error modal
                    # included) before the explicit load below does it a
                    # second time on every watcher refresh.
                    slider = self.results_series.slider
                    blocked = slider.blockSignals(True)
                    try:
                        slider.setValue(index)
                    finally:
                        slider.blockSignals(blocked)
                    self.results_series._update_status()
                    self._result_frame_changed(
                        series.frames[index], deduplicate_error=True
                    )
                else:
                    self._result_source = None
                    self._reported_result_error = None
                    self.result_status.setText("No VTK result files found")
            except (OSError, ValueError) as exc:
                self.result_status.setText(f"Results refresh failed: {exc}")

        def _open_results_directory(self) -> bool:
            directory = QFileDialog.getExistingDirectory(
                self,
                "Open CFDX Results Directory",
                str(self._case_path.parent if self._case_path else ""),
            )
            if not directory:
                return False
            try:
                series = discover_result_series(directory, inspect_fields=True)
                self.results_series.set_series(series)
                if series.frames:
                    self._result_frame_changed(series.frames[0])
                else:
                    # The empty series replaced the previous one, so the
                    # source must not keep claiming the previous file
                    # (a field change would resurrect it in the status),
                    # mirroring the empty branch of _refresh_results.
                    self._result_source = None
                    self._reported_result_error = None
                    self.result_status.setText("No VTK result files found")
                return True
            except (OSError, ValueError) as exc:
                self._show_error("Open Results failed", str(exc))
                return False

        def _result_frame_changed(
            self, frame, *, deduplicate_error: bool = False
        ) -> None:
            if not frame.complete:
                self._result_source = None
                self._reported_result_error = None
                self.result_status.setText(f"Incomplete result: {frame.path.name}")
                return
            if self.view3d is None:
                # Nothing was rendered, so the status must not read like
                # a successful load (the bare frame path) and no source
                # may be claimed, mirroring the incomplete branch above.
                self._result_source = None
                self._reported_result_error = None
                self.result_status.setText(f"{frame.path} (3D view unavailable)")
                return
            try:
                self.view3d.load(str(frame.path))
            except (OSError, RuntimeError, TypeError, ValueError, KeyError) as exc:
                # The selected frame did not load: the status and source
                # must not keep claiming the previous frame.  A watcher
                # refresh retries the load (so a repaired frame recovers)
                # but must not re-open the modal for the same error on
                # every unrelated file change; the status line keeps
                # showing it.  Explicit selections always report.
                self._result_source = None
                self.result_status.setText(
                    f"Result load failed: {frame.path.name}: {exc}"
                )
                error = (frame.path, str(exc))
                if not deduplicate_error or error != self._reported_result_error:
                    self._show_error("Open 3D result failed", str(exc))
                self._reported_result_error = error
                return
            self._result_source = frame.path
            self._reported_result_error = None
            self.result_status.setText(str(frame.path))

        def _result_field_changed(self, field: str) -> None:
            if self.view3d is None or self._result_source is None:
                return
            try:
                self.view3d.set_field(field)
                self.result_status.setText(f"{self._result_source} | field={field}")
            except (KeyError, RuntimeError, OSError, ValueError) as exc:
                self._show_error("Select result field failed", str(exc))

        def _mesh_selection_changed(self, selection) -> None:
            if self.view3d is not None and selection.kind == "patch":
                try:
                    self.view3d.select(
                        selection.stable_id or f"patch:{selection.index}"
                    )
                except KeyError:
                    pass
            if selection.kind == "patch" and selection.name:
                self.setup_panel.select_mesh_patch(selection.name)
            self.result_status.setText(
                f"Selected {selection.kind} {selection.index}"
                + (f" ({selection.name})" if selection.name else "")
            )

        def _open_result(self) -> bool:
            if self.view3d is None:
                reason = self._view3d_unavailable_reason
                self._show_error(
                    "3D view unavailable",
                    reason if reason is not None else self.result_status.text(),
                )
                return False
            path, _ = QFileDialog.getOpenFileName(
                self,
                "Open CFDX Result",
                str(self._case_path.parent if self._case_path else ""),
                "VTK results (*.vtu *.vtk *.vtp *.pvtu);;All files (*)",
            )
            if not path:
                return False
            try:
                self.view3d.load(path)
                self._result_source = Path(path)
                self._reported_result_error = None
                self.result_status.setText(str(self._result_source))
                return True
            except (OSError, RuntimeError, TypeError, ValueError, KeyError) as exc:
                # Same contract as a failed series-frame load: the file
                # the user just picked did not load, so the source and
                # status must not keep claiming the previous result.
                # This explicit selection always reports, and re-arms
                # the watcher-refresh deduplication for the same error.
                self._result_source = None
                self.result_status.setText(
                    f"Result load failed: {Path(path).name}: {exc}"
                )
                self._show_error("Open 3D result failed", str(exc))
                self._reported_result_error = (Path(path), str(exc))
                return False

        def _connect_controller(self) -> None:
            if self.controller is None:
                return
            self.controller.on_output = lambda line, stderr: self.signals.output.emit(
                line, stderr
            )
            self.controller.on_metrics = lambda metrics: (
                self.signals.metrics_changed.emit(metrics)
            )
            self.controller.on_complete = lambda _result: (
                self.signals.state_changed.emit(self.session.state)
            )

        def _solver_command(self) -> list[str]:
            solver = self.session.case.execution.solver
            if not solver:
                raise ValueError("execution.solver must be configured before Run")
            if self._case_path is None:
                raise ValueError("Save the case before Run")
            if is_native_production_solver(solver):
                output_dir = (
                    self.session.case.execution.output_dir
                    or self._case_path.parent / "results"
                )
                iterations = self.session.case.numerics.get("max_iterations", 500)
                command = native_production_command(
                    solver,
                    self._case_path,
                    output_dir=output_dir,
                    max_iterations=iterations,
                )
            else:
                command = [solver, str(self._case_path)]
            if self._restart_dat is not None:
                restart_option = self.session.case.execution.restart_option
                if not restart_option:
                    raise ValueError(
                        "A DAT restart is loaded but no solver restart option is configured"
                    )
                command.extend([restart_option, str(self._restart_dat)])
            mpi_ranks = validated_mpi_ranks(self.session.case.execution)
            if mpi_ranks > 1:
                command = ["mpiexec", "-n", str(mpi_ranks), *command]
            return command

        def _ensure_controller(self) -> ExecutionController:
            if self.controller is not None and self._controller_command is None:
                # Injected controller: its command is the caller's contract.
                return self.controller
            # The runner command is frozen at construction, so a controller
            # this window built must be rebuilt when the case path, solver,
            # restart or MPI settings changed since (Save As, DAT load, ...),
            # otherwise Run silently executes the previous command.
            command = tuple(self._solver_command())
            cwd = self._case_path.parent
            if self.controller is None or (
                not self.controller.runner.running
                and self._controller_command != (command, cwd)
            ):
                self.controller = ExecutionController(
                    self.session,
                    SolverRunner(list(command), cwd=cwd),
                )
                self._controller_command = (command, cwd)
                self._connect_controller()
            return self.controller

        def _ensure_case_path(self) -> bool:
            if self._case_path is not None:
                return True
            return self._save_case_as()

        def _mark_dirty(self) -> None:
            self._dirty = True
            self._refresh_file_status()

        def _save_blocked(self) -> bool:
            """Refuse saves while active, including via the Ctrl+S shortcut.

            The menu actions are disabled in these states, but the shortcut
            and close path call the save methods directly.
            """
            if self.session.state in {
                SimulationState.RUNNING,
                SimulationState.VALIDATING,
            }:
                self._show_error(
                    "Save Case failed",
                    "Cannot save the case while the solver is active.",
                )
                return True
            return False

        def _save_case_as(self) -> bool:
            if self._save_blocked():
                return False
            path, _ = QFileDialog.getSaveFileName(
                self,
                "Save CFDX Case",
                self.session.case.name + ".cfdx.h5",
                "CFDX Case (*.cfdx.h5);;All files (*)",
            )
            if not path:
                return False
            try:
                self._case_path = save_case(self.session, Path(path))
                self._restart_dat = None
                self._dirty = False
                self._refresh_file_status()
                return True
            except (OSError, ValueError) as exc:
                self._show_error("Save Case failed", str(exc))
                return False

        def _save_case(self) -> bool:
            if self._save_blocked():
                return False
            if self._case_path is None:
                return self._save_case_as()
            try:
                save_case(self.session, self._case_path)
                self._dirty = False
                self._refresh_file_status()
                return True
            except (OSError, ValueError) as exc:
                self._show_error("Save Case failed", str(exc))
                return False

        def _save_case_with_dat(self) -> bool:
            if self._save_blocked():
                return False
            if not self._ensure_case_path():
                return False
            dat_path, _ = QFileDialog.getOpenFileName(
                self,
                "Select solver DAT restart",
                str(self._case_path.parent),
                "CFDX DAT checkpoint (*.dat.h5 *.dat);;CFDX DAT HDF5 (*.dat.h5);;CFDX DAT text (*.dat);;All files (*)",
            )
            if not dat_path:
                return False
            try:
                self._case_path, self._restart_dat = save_case_with_dat(
                    self.session, self._case_path, Path(dat_path)
                )
                self._dirty = False
                self._refresh_file_status()
                return True
            except (OSError, ValueError) as exc:
                self._show_error("Save Case + DAT failed", str(exc))
                return False

        def _open_case(self) -> bool:
            path, _ = QFileDialog.getOpenFileName(
                self, "Read CFDX Case", "", "CFDX Case (*.cfdx.h5 *.h5)"
            )
            if not path:
                return False
            try:
                loaded = read_case(Path(path))
                self._replace_session(loaded)
                self._case_path = Path(path)
                self._restart_dat = None
                self._dirty = False
                self._refresh_file_status()
                return True
            except (OSError, RuntimeError, TypeError, ValueError, KeyError) as exc:
                self._show_error("Read Case failed", str(exc))
                return False

        def _select_dat_result(self, title: str) -> Path | None:
            if self._case_path is None:
                self._show_error(
                    "Read DAT failed",
                    "Load a CFDX case before loading a DAT result.",
                )
                return None
            dat_path, _ = QFileDialog.getOpenFileName(
                self,
                title,
                str(self._case_path.parent),
                "CFDX DAT (*.dat *.h5);;CFDX DAT text (*.dat);;CFDX DAT HDF5 (*.h5);;All files (*)",
            )
            return Path(dat_path) if dat_path else None

        def _load_dat_result(self, dat_path: Path, *, use_for_restart: bool) -> bool:
            if self._case_path is None:
                self._show_error(
                    "Read DAT failed",
                    "Load a CFDX case before loading a DAT result.",
                )
                return False
            try:
                loaded = read_dat_restart(dat_path)
                with __import__("h5py").File(self._case_path, "r") as h5:
                    if "points" in h5:
                        if "cell_offsets" not in h5:
                            raise ValueError(
                                "loaded case mesh has points but no cell_offsets"
                            )
                        mesh_cells = len(h5["cell_offsets"]) - 1
                        if loaded.cells != mesh_cells:
                            raise ValueError(
                                f"DAT cell count {loaded.cells} does not match loaded case mesh cell count {mesh_cells}"
                            )
                # Validate/render first: only a DAT that loaded successfully
                # may become the restart checkpoint or the result source.
                fields = None
                if self.view3d is not None:
                    fields = self.view3d.load_cfdx_dat(
                        str(self._case_path), str(dat_path)
                    )
                    self.results_series.set_checkpoint_fields(
                        fields, loaded.iteration, loaded.time, dat_path.name
                    )
                if use_for_restart:
                    self._restart_dat = dat_path
                if self.view3d is not None:
                    self._result_source = dat_path
                self.result_status.setText(
                    f"DAT result: {dat_path.name} | iteration={loaded.iteration} | "
                    f"time={loaded.time:g} | fields={len(loaded.fields)}"
                    + (" | restart=enabled" if use_for_restart else "")
                )
                self._refresh_file_status()
                return True
            except (OSError, RuntimeError, TypeError, ValueError, KeyError) as exc:
                self._show_error("Read DAT failed", str(exc))
                return False

        def _open_dat_result(self) -> bool:
            """Load DAT numerical state for visualization without selecting a restart."""
            dat_path = self._select_dat_result("Read DAT Result")
            return (
                self._load_dat_result(dat_path, use_for_restart=False)
                if dat_path
                else False
            )

        def _open_dat_checkpoint(self) -> bool:
            """Load DAT numerical state and also select it for solver continuation."""
            dat_path = self._select_dat_result("Read DAT Checkpoint")
            return (
                self._load_dat_result(dat_path, use_for_restart=True)
                if dat_path
                else False
            )

        def _open_case_with_dat(self) -> bool:
            path, _ = QFileDialog.getOpenFileName(
                self, "Read CFDX Case + DAT", "", "CFDX Case (*.cfdx.h5 *.h5)"
            )
            if not path:
                return False
            dat_path, _ = QFileDialog.getOpenFileName(
                self,
                "Select paired solver DAT",
                str(Path(path).parent),
                "CFDX DAT checkpoint (*.dat *.h5);;CFDX DAT text (*.dat);;CFDX DAT HDF5 (*.h5);;All files (*)",
            )
            if not dat_path:
                return False
            try:
                loaded, restart = read_case_with_dat(Path(path), Path(dat_path))
                checkpoint = read_dat_restart(restart)
                if self.controller is not None and self.controller.runner.running:
                    raise RuntimeError("Cannot replace an active session")
                # Render/validate the DAT before replacing the session: a
                # failure here must leave the current case untouched rather
                # than silently swapping it while reporting failure.
                fields = None
                if self.view3d is not None:
                    fields = self.view3d.load_cfdx_dat(str(path), str(restart))
                self._replace_session(loaded)
                self._case_path = Path(path)
                self._restart_dat = restart
                if self.view3d is not None:
                    self._result_source = restart
                    self.results_series.set_checkpoint_fields(
                        fields, checkpoint.iteration, checkpoint.time, restart.name
                    )
                self._dirty = False
                self._refresh_file_status()
                self.result_status.setText(
                    f"DAT checkpoint: {restart.name} | iteration={checkpoint.iteration} | "
                    f"time={checkpoint.time:g} | fields={len(checkpoint.fields)}"
                )
                return True
            except (OSError, RuntimeError, TypeError, ValueError, KeyError) as exc:
                self._show_error("Read Case + DAT failed", str(exc))
                return False

        def _replace_session(self, session: CFDXSession) -> None:
            if self.controller is not None and self.controller.runner.running:
                raise RuntimeError("Cannot replace an active session")
            # Resolve display values before swapping: a failure here must
            # leave the current session (and its case path) untouched.
            title = f"CFDX — {session.case.name}"
            cfl_value = _cfl_display_value(session.case.numerics)
            self.session = session
            self.setWindowTitle(title)
            self.setup_panel.set_case(self.session.case)
            try:
                self.setup_panel.changed.disconnect(self._mark_dirty)
            except (RuntimeError, TypeError):
                pass
            self.setup_panel.changed.connect(self._mark_dirty)
            self.cfl.blockSignals(True)
            try:
                self.cfl.setValue(cfl_value)
            finally:
                self.cfl.blockSignals(False)
            if self.controller is not None:
                # The dropped controller must not keep emitting into this
                # window on behalf of the previous session.
                for callback in ("on_output", "on_metrics", "on_complete"):
                    if hasattr(self.controller, callback):
                        setattr(self.controller, callback, None)
            self.controller = None
            self._controller_command = None
            self._connect_controller()
            self.refresh()

        def refresh(self) -> None:
            self.tree.clear()
            for node in self.session.case_tree():
                item = QTreeWidgetItem([node.label])
                item.setData(0, Qt.ItemDataRole.UserRole, node.id)
                self.tree.addTopLevelItem(item)
            self._refresh_file_status()
            self._refresh_status(self.session.state)

        def _install_shortcuts(self) -> None:
            # Standard application actions remain accessible without mouse-only navigation.
            from PySide6.QtGui import QKeySequence, QShortcut

            QShortcut(QKeySequence.StandardKey.Save, self, activated=self._save_case)
            QShortcut(QKeySequence("F5"), self, activated=self._run)
            QShortcut(QKeySequence("F6"), self, activated=self._check_case)
            QShortcut(QKeySequence("Space"), self, activated=self._pause_or_resume)
            self._shortcuts_installed = True

        def _pause_or_resume(self) -> None:
            if self.session.state is SimulationState.RUNNING:
                self._pause()
            elif self.session.state is SimulationState.PAUSED:
                self._resume()

        def _refresh_metrics(self, _metrics) -> None:
            self._refresh_status(self.session.state)

        def _refresh_file_status(self) -> None:
            if self._case_path is None:
                self.file_status.setText(
                    "Unsaved case" + (" • Modified" if self._dirty else "")
                )
                return
            restart = f" | DAT: {self._restart_dat.name}" if self._restart_dat else ""
            self.file_status.setText(
                f"Case: {self._case_path}{restart}"
                + (" • Modified" if self._dirty else "")
            )

        def _refresh_status(self, state: SimulationState, *_args) -> None:
            self.status.setText(
                f"State: {state.value} | Iteration: {self.session.iteration} | "
                f"Time: {self.session.time:g}"
            )
            run_enabled = state in {
                SimulationState.CREATED,
                SimulationState.READY,
                SimulationState.PAUSED,
                SimulationState.STOPPED,
            }
            self.run_button.setEnabled(run_enabled)
            self.run_action.setEnabled(run_enabled)
            self.pause_button.setEnabled(state is SimulationState.RUNNING)
            self.pause_action.setEnabled(state is SimulationState.RUNNING)
            self.resume_button.setEnabled(state is SimulationState.PAUSED)
            self.resume_action.setEnabled(state is SimulationState.PAUSED)
            self.stop_button.setEnabled(
                state in {SimulationState.RUNNING, SimulationState.PAUSED}
            )
            self.stop_action.setEnabled(
                state in {SimulationState.RUNNING, SimulationState.PAUSED}
            )
            self.save_case_action.setEnabled(
                state not in {SimulationState.RUNNING, SimulationState.VALIDATING}
            )
            self.save_case_as_action.setEnabled(
                state not in {SimulationState.RUNNING, SimulationState.VALIDATING}
            )
            self.save_case_dat_action.setEnabled(
                state not in {SimulationState.RUNNING, SimulationState.VALIDATING}
                and self._case_path is not None
            )
            self.open_dat_action.setEnabled(
                self._case_path is not None
                and state not in {SimulationState.RUNNING, SimulationState.VALIDATING}
            )

        def _reset_cfl_display(self) -> None:
            self.cfl.blockSignals(True)
            try:
                self.cfl.setValue(_cfl_display_value(self.session.case.numerics))
            finally:
                self.cfl.blockSignals(False)

        def _set_cfl(self, value: float) -> None:
            if self.session.state in {
                SimulationState.RUNNING,
                SimulationState.VALIDATING,
            }:
                # Reject the edit visibly: leaving the spin box on the new
                # value would claim a CFL the case does not contain.
                self._reset_cfl_display()
                return
            try:
                self.session.edit("cfl", value, ChangeImpact.HOT)
            except (RuntimeError, ValueError) as exc:
                self._reset_cfl_display()
                self._show_error("CFL edit failed", str(exc))
                return
            self._mark_dirty()

        def _check_case(self) -> bool:
            try:
                mesh = self.mesh_browser.catalog
                report = validate_case(self.session.case, mesh)
                if report.ok:
                    solver = self.session.case.execution.solver
                    if (
                        is_native_production_solver(solver)
                        and self._case_path is not None
                    ):
                        check_native_production_case(self._case_path)
                    message = "Case is valid."
                    if report.warnings:
                        message += "\n\nWarnings:\n" + "\n".join(
                            f"- {d.message}" for d in report.warnings
                        )
                    QMessageBox.information(self, "Check Case", message)
                    return True
                details = "\n".join(f"- [{d.code}] {d.message}" for d in report.errors)
                if report.warnings:
                    details += "\n\nWarnings:\n" + "\n".join(
                        f"- {d.message}" for d in report.warnings
                    )
                QMessageBox.critical(self, "Check Case failed", details)
                return False
            except (TypeError, ValueError, OSError) as exc:
                self._show_error("Check Case failed", str(exc))
                return False

        def _run(self) -> None:
            try:
                if self._dirty:
                    choice = QMessageBox.question(
                        self,
                        "Unsaved changes",
                        "Save the case before starting the solver?",
                        QMessageBox.StandardButton.Save
                        | QMessageBox.StandardButton.Discard
                        | QMessageBox.StandardButton.Cancel,
                        QMessageBox.StandardButton.Save,
                    )
                    if choice is QMessageBox.StandardButton.Cancel:
                        return
                    if (
                        choice is QMessageBox.StandardButton.Save
                        and not self._save_case()
                    ):
                        return
                if not self._ensure_case_path():
                    return
                if not self._check_case():
                    return
                controller = self._ensure_controller()
                controller.start()
                self.signals.state_changed.emit(self.session.state)
            except (OSError, RuntimeError, ValueError, NotImplementedError) as exc:
                self._show_error("Run failed", str(exc))
                self.signals.state_changed.emit(self.session.state)

        def _pause(self) -> None:
            # Never create a controller here: building one needs a solver and
            # a saved case, and pausing a run that does not exist is an error
            # to report, not a reason to construct execution state.
            if self.controller is None:
                self._show_error("Pause failed", "No solver run to pause.")
                return
            try:
                self.controller.pause()
                self.signals.state_changed.emit(self.session.state)
            except (RuntimeError, NotImplementedError, ValueError) as exc:
                self._show_error("Pause failed", str(exc))

        def _resume(self) -> None:
            if self.controller is None:
                self._show_error("Resume failed", "No solver run to resume.")
                return
            try:
                self.controller.resume()
                self.signals.state_changed.emit(self.session.state)
            except (RuntimeError, NotImplementedError, ValueError) as exc:
                self._show_error("Resume failed", str(exc))

        def _stop(self) -> None:
            if self.controller is None:
                self._show_error("Stop failed", "No solver run to stop.")
                return
            try:
                self.controller.stop()
                self.signals.state_changed.emit(self.session.state)
            except (RuntimeError, NotImplementedError, ValueError) as exc:
                self._show_error("Stop failed", str(exc))

        def _show_error(self, title: str, message: str) -> None:
            QMessageBox.critical(self, title, message)

        def _queue_output(self, line: str, is_stderr: bool = False) -> None:
            self._output_throttle.push(line, is_stderr)

        def append_output(self, line: str, is_stderr: bool = False) -> None:
            self._queue_output(line, is_stderr)

        def _append_output_now(self, line: str, is_stderr: bool) -> None:
            self.log.appendPlainText(("[stderr] " if is_stderr else "") + line)

        def render_tui(self) -> str:
            return TuiRenderer.render(self.session)

        def closeEvent(self, event) -> None:
            if self.controller is not None and self.controller.runner.running:
                choice = QMessageBox.question(
                    self,
                    "Solver still running",
                    "The solver is still running. Stop it before closing?",
                    QMessageBox.StandardButton.Yes | QMessageBox.StandardButton.No,
                    QMessageBox.StandardButton.Yes,
                )
                if choice is QMessageBox.StandardButton.No:
                    event.ignore()
                    return
                self._stop()
            # Ask about unsaved changes even when a run had to be stopped
            # first; previously that combination dropped them silently.
            if self._dirty:
                choice = QMessageBox.question(
                    self,
                    "Unsaved changes",
                    "Save changes before closing?",
                    QMessageBox.StandardButton.Save
                    | QMessageBox.StandardButton.Discard
                    | QMessageBox.StandardButton.Cancel,
                    QMessageBox.StandardButton.Save,
                )
                if choice is QMessageBox.StandardButton.Cancel:
                    event.ignore()
                    return
                if choice is QMessageBox.StandardButton.Save and not self._save_case():
                    event.ignore()
                    return
            self._flush_timer.stop()
            if self._result_watcher is not None:
                self._result_watcher.stop()
            if self.view3d is not None:
                self.view3d.close()
            super().closeEvent(event)

    def create_application(argv: list[str] | None = None) -> QApplication:
        return QApplication.instance() or QApplication(argv or [])

    def launch(
        session: CFDXSession | None = None, argv: list[str] | None = None
    ) -> int:
        from .workbench import CFDXWorkbenchWindow

        app = create_application(argv)
        window = CFDXWorkbenchWindow(session)
        window.show()
        return app.exec()
else:
    """Fallback API when optional Qt dependencies are unavailable."""

    class CFDXMainWindow:
        def __init__(self, *args, **kwargs):
            raise RuntimeError("PySide6 is required for the CFDX GUI")

    def create_application(argv=None):
        raise RuntimeError("PySide6 is required for the CFDX GUI")

    def launch(session=None, argv=None):
        raise RuntimeError("PySide6 is required for the CFDX GUI")
