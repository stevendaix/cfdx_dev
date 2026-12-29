"""Dockable CFDX Workbench composition root.

Domain actions remain owned by the application/session layer; Qt wires those
contracts to the optional mesh and result renderer adapters.
"""

from __future__ import annotations

import math
import unicodedata
from pathlib import Path

from .application import (
    Application,
    ApplicationStateChanged,
    ResultsChanged,
    SelectionChanged,
    WorkflowStatus,
    workflow_children,
)
from .capabilities import (
    Capability,
    CapabilityContext,
    evaluate_capability,
    get_capability,
)
from .recent_projects import normalize_recent_projects, remember_recent_project
from .selection import parse_selection_id, selection_label
from .session import CFDXSession
from .solver_states import session_state_view
from .theme import (
    DEFAULT_THEME,
    THEME_LABELS,
    apply_workbench_theme,
    theme_tokens,
)
from .visualization_pipeline import VisualizationOperation

try:
    from PySide6.QtCore import QByteArray, QSettings, Qt, Signal
    from PySide6.QtGui import QAction, QActionGroup, QBrush, QColor
    from PySide6.QtWidgets import (
        QCheckBox,
        QComboBox,
        QDialog,
        QDockWidget,
        QDoubleSpinBox,
        QFileDialog,
        QFormLayout,
        QFrame,
        QGridLayout,
        QHBoxLayout,
        QLabel,
        QLineEdit,
        QListWidget,
        QListWidgetItem,
        QMainWindow,
        QMessageBox,
        QPushButton,
        QSpinBox,
        QStackedLayout,
        QStatusBar,
        QToolBar,
        QToolButton,
        QTreeWidget,
        QTreeWidgetItem,
        QVBoxLayout,
        QWidget,
    )
except ImportError:  # pragma: no cover
    QMainWindow = object


if QMainWindow is not object:
    from .case_file_panel import CaseFilePanel
    from .gui_3d import PyVistaQtView
    from .industrial_tools_panel import IndustrialToolsPanel
    from .mesh_browser_panel import MeshBrowserPanel
    from .methods_panel import MethodsPanel
    from .operations_overview_panel import OperationsOverviewPanel
    from .probes_panel import ProbesPanel
    from .properties_panel import PropertiesPanel
    from .qualification_panel import QualificationCenterPanel
    from .results_panel import ResultsPanel
    from .run_center_panel import RunCenterPanel
    from .setup_panel import CaseSetupPanel

    _SLICE_AXES: dict[str, tuple[float, float, float]] = {
        "X": (1.0, 0.0, 0.0),
        "Y": (0.0, 1.0, 0.0),
        "Z": (0.0, 0.0, 1.0),
    }

    # Errors a Qt slot reports instead of propagating: a leaked exception
    # aborts the refresh sequence after it and can leave panels describing
    # different projects.  AttributeError is included because several
    # surfaces are reached through attributes a replaced panel/view may not
    # provide; ImportError covers the optional h5py/PyVista stack.
    _SLOT_ERRORS = (
        OSError,
        RuntimeError,
        TypeError,
        ValueError,
        KeyError,
        IndexError,
        ImportError,
        AttributeError,
    )
    _UNCLEAN_CATEGORIES = frozenset({"Cc", "Cf", "Cs", "Zl", "Zp"})
    _MAX_MESSAGE_CHARS = 2048
    _MAX_FIELD_CHARS = 4096

    def _exact_text(value: object) -> str | None:
        """Exact ``str`` copy of a string, read through the C slot."""
        if not isinstance(value, str):
            return None
        return str.__str__(value)

    def _is_clean_text(value: object, *, max_chars: int = _MAX_FIELD_CHARS) -> bool:
        exact = _exact_text(value)
        return (
            exact is not None
            and 0 < len(exact) <= max_chars
            and exact == exact.strip()
            and not any(
                unicodedata.category(char) in _UNCLEAN_CATEGORIES for char in exact
            )
        )

    def _clean_display(value: object, fallback: str = "") -> str:
        """Bounded, display-safe text; never echoes control/bidi characters."""
        exact = _exact_text(value)
        if exact is None:
            return fallback
        cleaned = "".join(
            char
            for char in exact
            if unicodedata.category(char) not in _UNCLEAN_CATEGORIES
        ).strip()
        return cleaned[:_MAX_MESSAGE_CHARS] or fallback

    def _error_text(exc: BaseException) -> str:
        """Bounded message from an error whose ``__str__`` may itself fail."""
        try:
            message = _clean_display(str(exc))
        except Exception:  # noqa: BLE001 - a hostile error is invalid input
            message = ""
        return message or type(exc).__name__

    def _window_title(session: object) -> str:
        """Title that still opens when a loaded case name is invalid."""
        try:
            name = _clean_display(session.case.name)  # type: ignore[attr-defined]
        except Exception:  # noqa: BLE001 - a hostile case is invalid input
            name = ""
        return f"CFDX Workbench — {(name or 'untitled')[:256]}"

    def _checked_operation(
        operation: object,
    ) -> VisualizationOperation | None:
        """Exact, untampered operation or None (subclasses are rejected)."""
        if type(operation) is not VisualizationOperation:
            return None
        try:
            operation._revalidate()  # same validation contract as the pipeline
        except Exception:  # noqa: BLE001 - tampered state is invalid input
            return None
        return operation

    def _slice_axis(normal: tuple[float, float, float]) -> str | None:
        """Return the canonical axis name matching a slice normal, if any."""
        for axis, candidate in _SLICE_AXES.items():
            if tuple(normal) == candidate:
                return axis
        return None

    def _slice_normal(axis: str) -> tuple[float, float, float]:
        """Return the canonical normal of a slice axis, fail-closed."""
        normal = _SLICE_AXES.get(axis)
        if normal is None:
            raise ValueError(f"unsupported slice axis: {axis!r}")
        return normal

    def _layout_blob(value: object) -> QByteArray | None:
        """Return a saved layout blob only in the form Qt wrote it.

        ``closeEvent`` stores the ``QByteArray`` returned by
        ``saveGeometry``/``saveState``, and that is what ``QSettings``
        hands back.  A corrupted or hand-edited settings file can instead
        yield a string, number, list or mapping, and passing that to
        ``restoreGeometry``/``restoreState`` raises ``TypeError`` inside
        the window constructor, so the workbench never opens.  Exact
        ``bytes``/``bytearray`` are converted (a settings backend may
        surface the blob that way); every other type, subclasses
        included, is not a layout blob.  Content validity stays Qt's
        call: a well-typed but corrupt blob makes restore return False.
        """
        if type(value) is QByteArray:
            return value if len(value) else None
        if type(value) in (bytes, bytearray):
            return QByteArray(bytes(value)) if value else None
        return None

    class VisualizationOperationDialog(QDialog):
        """Modeless editor building one visualization operation at a time.

        The pipeline stays visible while parameters are tuned: Apply emits
        the built operation through the applied signal without closing the
        dialog, and the Workbench applies it to the renderer pipeline.
        """

        applied = Signal(object)

        def __init__(
            self,
            kind: str,
            *,
            fields: list[str] | None = None,
            operation: VisualizationOperation | None = None,
            parent: QWidget | None = None,
        ) -> None:
            # Validate before constructing any widget: an unsupported kind, a
            # bare field-name string (which would iterate into characters) or
            # an operation of another kind must fail closed, not silently
            # build an editor that rewrites the operation on Apply.
            # Exact str first: an unhashable kind raised TypeError from the
            # set lookup instead of the documented ValueError.
            if type(kind) is not str or kind not in {
                "contour",
                "glyph",
                "slice",
                "clip",
                "threshold",
            }:
                shown = f": {kind!r}" if type(kind) is str and len(kind) <= 64 else ""
                raise ValueError(f"unsupported visualization operation{shown}")
            if fields is None:
                field_names: list[str] = []
            elif isinstance(fields, (str, bytes)):
                raise ValueError("fields must be a sequence of field names")
            else:
                field_names = []
                try:
                    for field in fields:
                        # Same clean-name contract the operation itself
                        # enforces: a bidi/control or oversized name could
                        # only spoof the combo or fail later on Apply.
                        if not _is_clean_text(field):
                            raise ValueError(
                                "fields must be clean non-empty field names"
                            )
                        exact = str.__str__(field)
                        if exact not in field_names:
                            field_names.append(exact)
                        if len(field_names) > _MAX_FIELD_CHARS:
                            raise ValueError("too many field names")
                except ValueError:
                    raise
                except Exception as exc:
                    raise ValueError(
                        "fields must be a sequence of field names"
                    ) from exc
            if operation is not None:
                # Exact type, revalidated: a subclass or an operation
                # tampered after creation must not be mirrored into the
                # editors and re-emitted as if it were validated state.
                if _checked_operation(operation) is None:
                    raise ValueError("operation must be a VisualizationOperation")
                if operation.kind != kind:
                    raise ValueError(
                        f"operation kind {operation.kind!r} does not match "
                        f"dialog kind {kind!r}"
                    )
            super().__init__(parent)
            self._kind = kind
            self._original_operation = operation
            self._shown_values: dict[str, object] = {}
            self.setObjectName(f"workbench.visualization.dialog.{kind}")
            self.setWindowTitle(f"{kind.title()} settings")
            self.setModal(False)
            layout = QFormLayout(self)
            self.field_combo = QComboBox(self)
            self.field_combo.setObjectName("workbench.visualization.dialog.field")
            self.field_combo.addItems(field_names)
            self.isosurfaces_spin = QSpinBox(self)
            self.isosurfaces_spin.setObjectName(
                "workbench.visualization.dialog.isosurfaces"
            )
            self.isosurfaces_spin.setRange(1, 1000)
            self.isosurfaces_spin.setValue(10)
            self.factor_spin = QDoubleSpinBox(self)
            self.factor_spin.setObjectName("workbench.visualization.dialog.factor")
            self.factor_spin.setRange(0.001, 1000.0)
            self.factor_spin.setDecimals(3)
            self.factor_spin.setValue(1.0)
            self.normal_combo = QComboBox(self)
            self.normal_combo.setObjectName("workbench.visualization.dialog.normal")
            self.normal_combo.addItems(list(_SLICE_AXES))
            self.origin_spins: list[QDoubleSpinBox] = []
            for axis in ("x", "y", "z"):
                spin = QDoubleSpinBox(self)
                spin.setObjectName(f"workbench.visualization.dialog.origin_{axis}")
                spin.setRange(-1e12, 1e12)
                spin.setDecimals(6)
                self.origin_spins.append(spin)
            self.min_spin = QDoubleSpinBox(self)
            self.min_spin.setObjectName("workbench.visualization.dialog.minimum")
            self.min_spin.setRange(-1e12, 1e12)
            self.min_spin.setDecimals(6)
            self.max_spin = QDoubleSpinBox(self)
            self.max_spin.setObjectName("workbench.visualization.dialog.maximum")
            self.max_spin.setRange(-1e12, 1e12)
            self.max_spin.setDecimals(6)
            self.max_spin.setValue(1.0)
            self.invert_check = QCheckBox("Invert selection", self)
            self.invert_check.setObjectName("workbench.visualization.dialog.invert")
            self.error_label = QLabel("", self)
            self.error_label.setObjectName("workbench.visualization.dialog.error")
            if kind == "contour":
                layout.addRow("Field", self.field_combo)
                layout.addRow("Isosurfaces", self.isosurfaces_spin)
            elif kind == "glyph":
                layout.addRow("Field", self.field_combo)
                layout.addRow("Scale factor", self.factor_spin)
            elif kind == "slice":
                layout.addRow("Normal axis", self.normal_combo)
            elif kind == "clip":
                layout.addRow("Normal axis", self.normal_combo)
                for axis, spin in zip(("X", "Y", "Z"), self.origin_spins):
                    layout.addRow(f"Plane origin {axis}", spin)
                self.invert_check.setChecked(True)
                layout.addRow(self.invert_check)
            elif kind == "threshold":
                layout.addRow("Scalar field", self.field_combo)
                layout.addRow("Minimum", self.min_spin)
                layout.addRow("Maximum", self.max_spin)
                layout.addRow(self.invert_check)
            else:
                raise ValueError(f"unsupported visualization operation: {kind!r}")
            layout.addRow(self.error_label)
            buttons = QHBoxLayout()
            apply_button = QPushButton("Apply", self)
            apply_button.setObjectName("workbench.visualization.dialog.apply")
            apply_button.clicked.connect(self._emit_operation)
            close_button = QPushButton("Close", self)
            close_button.setObjectName("workbench.visualization.dialog.close")
            close_button.clicked.connect(self.close)
            buttons.addWidget(apply_button)
            buttons.addWidget(close_button)
            layout.addRow(buttons)
            if operation is not None:
                self._prefill(operation)

        def _prefill(self, operation: VisualizationOperation) -> None:
            """Mirror an existing operation into the editors.

            Values the editors cannot represent exactly (a non-axis normal,
            a field absent from the current dataset, numbers outside the
            spin ranges or below their decimal resolution) are preserved:
            Apply without touching an editor must emit the original value,
            never a silently clamped, rounded or substituted one.
            """
            if operation.scalars is not None:
                index = self.field_combo.findText(operation.scalars)
                if index < 0:
                    self.field_combo.addItem(operation.scalars)
                    index = self.field_combo.count() - 1
                self.field_combo.setCurrentIndex(index)
            self.isosurfaces_spin.setValue(operation.isosurfaces)
            self.factor_spin.setValue(operation.factor)
            axis = _slice_axis(operation.normal)
            if axis is not None:
                self.normal_combo.setCurrentText(axis)
            else:
                x, y, z = operation.normal
                self.normal_combo.addItem(
                    f"Custom ({x:g}, {y:g}, {z:g})", operation.normal
                )
                self.normal_combo.setCurrentIndex(self.normal_combo.count() - 1)
            for spin, value in zip(self.origin_spins, operation.origin):
                spin.setValue(value)
            self.min_spin.setValue(operation.minimum)
            self.max_spin.setValue(operation.maximum)
            self.invert_check.setChecked(operation.invert)
            # What the editors actually show after clamping/rounding; an
            # untouched editor still showing this value means "keep exact".
            self._shown_values = {
                "isosurfaces": self.isosurfaces_spin.value(),
                "factor": self.factor_spin.value(),
                "origin": tuple(spin.value() for spin in self.origin_spins),
                "minimum": self.min_spin.value(),
                "maximum": self.max_spin.value(),
            }

        def _exact(self, name: str, shown: object, original: object) -> object:
            """Return the original value while its editor is untouched."""
            if (
                self._original_operation is not None
                and self._shown_values.get(name) == shown
            ):
                return original
            return shown

        def _selected_normal(self) -> tuple[float, float, float]:
            custom = self.normal_combo.currentData()
            if custom is not None:
                # The custom entry is written by _prefill from a validated
                # operation; anything else in the combo data is corruption
                # and must fail as ValueError, not leak a TypeError.
                if type(custom) is not tuple or len(custom) != 3:
                    raise ValueError("custom slice normal is invalid")
                values = []
                for component in custom:
                    if (
                        isinstance(component, bool)
                        or not isinstance(component, (int, float))
                        or not math.isfinite(float(component))
                    ):
                        raise ValueError("custom slice normal is invalid")
                    values.append(float(component))
                return (values[0], values[1], values[2])
            return _slice_normal(self.normal_combo.currentText())

        def _emit_operation(self) -> None:
            """Validate input before publishing an immutable operation."""
            try:
                original = self._original_operation
                if self._kind == "contour":
                    operation = VisualizationOperation.contour(
                        self.field_combo.currentText(),
                        self._exact(
                            "isosurfaces",
                            self.isosurfaces_spin.value(),
                            original.isosurfaces if original else None,
                        ),
                    )
                elif self._kind == "glyph":
                    operation = VisualizationOperation.glyph(
                        self.field_combo.currentText(),
                        self._exact(
                            "factor",
                            self.factor_spin.value(),
                            original.factor if original else None,
                        ),
                    )
                elif self._kind == "slice":
                    operation = VisualizationOperation.slice(self._selected_normal())
                elif self._kind == "clip":
                    shown_origin = tuple(spin.value() for spin in self.origin_spins)
                    origin = self._exact(
                        "origin",
                        shown_origin,
                        original.origin if original else shown_origin,
                    )
                    operation = VisualizationOperation.clip(
                        self._selected_normal(),
                        origin,
                        invert=self.invert_check.isChecked(),
                    )
                elif self._kind == "threshold":
                    operation = VisualizationOperation.threshold(
                        self.field_combo.currentText(),
                        self._exact(
                            "minimum",
                            self.min_spin.value(),
                            original.minimum if original else None,
                        ),
                        self._exact(
                            "maximum",
                            self.max_spin.value(),
                            original.maximum if original else None,
                        ),
                        invert=self.invert_check.isChecked(),
                    )
                else:
                    raise ValueError(
                        f"unsupported visualization operation: {self._kind}"
                    )
            except _SLOT_ERRORS as exc:
                self.error_label.setText(_error_text(exc))
                return
            self.error_label.clear()
            try:
                self.applied.emit(operation)
            except _SLOT_ERRORS as exc:
                # The subscriber (renderer) refused the operation; report
                # it in the dialog instead of leaking out of the Apply slot.
                self.error_label.setText(_error_text(exc))

    class CFDXWorkbenchWindow(QMainWindow):
        """Initial Workbench composition root with stable dock object names."""

        # Execution callbacks originate from SolverRunner worker threads. Qt
        # widgets must only be touched on the GUI thread, so application events
        # cross this boundary through queued Qt signal delivery.
        _state_event = Signal(object)
        _results_event = Signal(object)
        _selection_event = Signal(object)

        SETTINGS_ORGANIZATION = "CFDX"
        SETTINGS_APPLICATION = "Workbench"

        def __init__(
            self,
            session: CFDXSession | None = None,
            *,
            application: Application | None = None,
        ) -> None:
            # Exact types before any widget exists: ``application or ...``
            # silently replaced a falsy application/session with a fresh
            # one, opening a different case than the caller asked for, and
            # a wrong-typed application died on ``.session`` mid-build.
            if application is not None and type(application) is not Application:
                raise TypeError("application must be an Application")
            if session is not None and type(session) is not CFDXSession:
                raise TypeError("session must be a CFDXSession")
            if (
                application is not None
                and session is not None
                and application.session is not session
            ):
                raise ValueError("session does not belong to the supplied application")
            super().__init__()
            self.application = (
                application
                if application is not None
                else Application(session if session is not None else CFDXSession())
            )
            self.session = self.application.session
            self._application_state = self.application.state
            self._state_event.connect(self._state_changed)
            self._results_event.connect(self._results_changed)
            self._selection_event.connect(self._selection_state_changed)
            # Retain the exact callback objects for deterministic unsubscription.
            # Old windows must not receive telemetry after they have closed.
            self._event_subscriptions = (
                (ApplicationStateChanged, self._state_event.emit),
                (ResultsChanged, self._results_event.emit),
                (SelectionChanged, self._selection_event.emit),
            )
            self.setWindowTitle(_window_title(self.session))
            self.resize(1440, 900)
            self.setDockNestingEnabled(True)
            self._settings = QSettings(
                self.SETTINGS_ORGANIZATION, self.SETTINGS_APPLICATION
            )
            self._docks: dict[str, QDockWidget] = {}
            self._workspace = "setup"
            self._theme = DEFAULT_THEME
            self._build_toolbar()
            self._build_appearance_controls()
            self._build_docks()
            self._build_status_bar()
            # Snapshot deterministic initial layout before restoring user preferences.
            self._default_dock_state = self.saveState()
            # No str() coercion: a corrupt settings value must fall back,
            # not run a hostile __str__ or be persisted as a theme name.
            selected = self._settings.value("appearance/theme", DEFAULT_THEME)
            self._apply_theme(
                selected
                if type(selected) is str and selected in THEME_LABELS
                else DEFAULT_THEME,
                persist=False,
            )
            self._restore_layout()
            self._set_workspace(self._settings.value("workspace", "setup"))
            # Subscribe only once every widget the handlers touch exists:
            # an event delivered mid-build would hit half-built panels, and
            # a failed build must not leak subscriptions on the application.
            self._application_state = self.application.state
            self._refresh_workflow(self._application_state)
            self._refresh_action_availability()
            self._refresh_operations_overview(self._application_state)
            for event_type, callback in self._event_subscriptions:
                self.application.events.subscribe(event_type, callback)

        def _show_status(self, message: str) -> None:
            """Report in the status bar; reporting must never be the failure."""
            try:
                status_bar = self.statusBar()
                if status_bar is not None:
                    status_bar.showMessage(_clean_display(message, "Error"))
            except Exception:  # noqa: BLE001, S110 - isolate the reporting surface
                pass

        def _isolated(self, label: str, action, failures: list[str]) -> bool:
            """Run one refresh surface, collecting its failure for one report."""
            try:
                action()
            except Exception as exc:  # noqa: BLE001 - isolate the surface
                failures.append(f"{label} ({_error_text(exc)})")
                return False
            return True

        def _build_toolbar(self) -> None:
            toolbar = QToolBar("Workbench", self)
            toolbar.setObjectName("workbench.toolbar")
            toolbar.setMovable(False)
            self.addToolBar(Qt.ToolBarArea.TopToolBarArea, toolbar)
            brand = QLabel("CFDX  /  WORKBENCH", toolbar)
            brand.setObjectName("workbench.brand")
            brand.setProperty("role", "eyebrow")
            brand.setContentsMargins(8, 0, 16, 0)
            toolbar.addWidget(brand)
            toolbar.addSeparator()
            file_menu = self.menuBar().addMenu("&File")
            file_menu.setObjectName("workbench.file_menu")
            self.file_menu = file_menu
            self.recent_menu = file_menu.addMenu("Open Recent")
            self.recent_menu.setObjectName("workbench.file.recent")
            self.recent_menu.aboutToShow.connect(self._refresh_recent_menu)
            for label in (
                "New Project",
                "Open",
                "Save",
                "Open Mesh",
                "Open DAT Result",
                "Open DAT Checkpoint",
            ):
                action = QAction(label, self)
                action.setObjectName(
                    f"workbench.action.{label.lower().replace(' ', '_')}"
                )
                file_menu.addAction(action)
                if label in {"Open", "Save", "Open Mesh"}:
                    toolbar.addAction(action)
                if label == "New Project":
                    action.triggered.connect(self._new_project)
                    self.new_project_action = action
                elif label == "Open":
                    action.triggered.connect(self._open_case)
                    self.open_case_action = action
                elif label == "Open Mesh":
                    action.triggered.connect(self._open_mesh)
                    self.open_mesh_action = action
                elif label == "Open DAT Result":
                    action.triggered.connect(
                        lambda _checked=False: self._open_dat(use_for_restart=False)
                    )
                    self.open_dat_result_action = action
                elif label == "Open DAT Checkpoint":
                    action.triggered.connect(
                        lambda _checked=False: self._open_dat(use_for_restart=True)
                    )
                    self.open_dat_checkpoint_action = action
                else:
                    action.triggered.connect(self._save_case)
                    self.save_case_action = action
            export_bcs = QAction("Export native solver boundaries…", self)
            export_bcs.setObjectName("workbench.action.export_native_boundary_case")
            export_bcs.triggered.connect(self._export_native_boundary_case)
            file_menu.addAction(export_bcs)
            toolbar.addSeparator()
            for label in ("Check", "Run", "Stop"):
                action = QAction(label, self)
                action.setObjectName(f"workbench.action.{label.lower()}")
                toolbar.addAction(action)
                if label == "Check":
                    action.triggered.connect(self._check_case)
                    self.check_action = action
                elif label == "Run":
                    action.triggered.connect(self._run)
                    self.run_action = action
                else:
                    action.triggered.connect(self._stop)
                    self.stop_action = action
            toolbar.addSeparator()
            edit_menu = self.menuBar().addMenu("&Edit")
            edit_menu.setObjectName("workbench.edit_menu")
            for label in ("Undo", "Redo"):
                action = QAction(label, self)
                action.setObjectName(f"workbench.action.{label.lower()}")
                action.setEnabled(False)
                capability = get_capability(action.objectName())
                if capability is not None:
                    action.setStatusTip(capability.prerequisites_tip)
                edit_menu.addAction(action)
                if label == "Undo":
                    action.setShortcut("Ctrl+Z")
                    action.triggered.connect(self._undo)
                    self.undo_action = action
                else:
                    action.setShortcuts(["Ctrl+Shift+Z", "Ctrl+Y"])
                    action.triggered.connect(self._redo)
                    self.redo_action = action
            toolbar.addSeparator()
            visualization_menu = self.menuBar().addMenu("&Visualization")
            visualization_menu.setObjectName("workbench.visualization_menu")
            for label in ("Contour", "Slice", "Glyph", "Clip", "Threshold"):
                action = QAction(label, self)
                action.setObjectName(f"workbench.action.{label.lower()}")
                action.setEnabled(False)
                capability = get_capability(action.objectName())
                if capability is not None:
                    action.setStatusTip(capability.prerequisites_tip)
                mode = label.lower()
                action.triggered.connect(
                    lambda _checked=False, mode=mode: self._postprocess(mode)
                )
                visualization_menu.addAction(action)
                if label in {"Slice", "Clip"}:
                    toolbar.addAction(action)
                setattr(self, f"{label.lower()}_action", action)
            toolbar.addSeparator()
            search = QAction("Search", self)
            search.setObjectName("workbench.action.search")
            search.setShortcut("Ctrl+K")
            search.setToolTip("Search commands and workspaces (Ctrl+K)")
            search.triggered.connect(self._show_command_palette)
            toolbar.addAction(search)
            self.search_action = search
            self.toolbar = toolbar
            run_control = toolbar.widgetForAction(self.run_action)
            if run_control is not None:
                run_control.setProperty("workbenchRun", True)
            self._build_workspace_toolbar()
            self._register_capability_actions()

        def _build_workspace_toolbar(self) -> None:
            """Expose task-oriented layouts without duplicating domain actions."""
            self.addToolBarBreak(Qt.ToolBarArea.TopToolBarArea)
            toolbar = QToolBar("Workspace", self)
            toolbar.setObjectName("workbench.workspace_toolbar")
            toolbar.setMovable(False)
            group = QActionGroup(self)
            group.setExclusive(True)
            self.workspace_actions: dict[str, QAction] = {}
            for index, (workspace, label) in enumerate(
                (
                    ("overview", "Overview"),
                    ("setup", "Setup"),
                    ("mesh", "Mesh"),
                    ("run", "Run"),
                    ("analyze", "Analyze"),
                    ("validate", "Validate"),
                )
            ):
                action = QAction(label, self)
                action.setObjectName(f"workbench.workspace.{workspace}")
                action.setCheckable(True)
                action.setShortcut(
                    "Ctrl+0" if workspace == "overview" else f"Ctrl+{index}"
                )
                group.addAction(action)
                toolbar.addAction(action)
                control = toolbar.widgetForAction(action)
                if control is not None:
                    control.setProperty("workbenchNav", True)
                action.setToolTip(f"Open the {label} workspace")
                action.triggered.connect(
                    lambda _checked=False, key=workspace: self._set_workspace(key)
                )
                self.workspace_actions[workspace] = action
            self.addToolBar(Qt.ToolBarArea.TopToolBarArea, toolbar)
            self.workspace_toolbar = toolbar

        def _build_appearance_controls(self) -> None:
            """Expose a reversible theme preference without changing CFD state."""
            view_menu = self.menuBar().addMenu("&View")
            view_menu.setObjectName("workbench.view_menu")
            self.appearance_menu = view_menu.addMenu("Appearance")
            self.appearance_menu.setObjectName("workbench.appearance_menu")
            theme_group = QActionGroup(self)
            theme_group.setExclusive(True)
            self.theme_actions: dict[str, QAction] = {}
            for key, label in THEME_LABELS.items():
                action = QAction(label, self)
                action.setCheckable(True)
                action.setObjectName(f"workbench.appearance.{key}")
                action.triggered.connect(
                    lambda _checked=False, value=key: self._apply_theme(value)
                )
                theme_group.addAction(action)
                self.appearance_menu.addAction(action)
                self.theme_actions[key] = action
            view_menu.addSeparator()
            reset = QAction("Reset panel layout", self)
            reset.setObjectName("workbench.appearance.reset_layout")
            reset.triggered.connect(self._reset_layout)
            view_menu.addAction(reset)
            self.reset_layout_action = reset
            switch = QToolButton(self)
            switch.setObjectName("workbench.theme_switcher")
            switch.setProperty("workbenchTheme", True)
            switch.setToolButtonStyle(Qt.ToolButtonStyle.ToolButtonTextOnly)
            switch.setMinimumWidth(150)
            switch.setPopupMode(QToolButton.ToolButtonPopupMode.InstantPopup)
            switch.setMenu(self.appearance_menu)
            switch.setToolTip("Choose appearance (black is the default)")
            self.toolbar.addSeparator()
            self.toolbar.addWidget(switch)
            self.theme_switcher = switch

        def _apply_theme(self, theme: str, *, persist: bool = True) -> None:
            """Update dock shell and plots, retaining the current data and layout."""
            # Fail closed before any mutation: an unknown theme or a shell
            # styling failure must leave the previous theme, actions and
            # persisted preference exactly as they were, reported in the
            # status bar instead of leaking out of the theme slot (in the
            # constructor that would stop the window opening at all).
            if type(theme) is not str or theme not in THEME_LABELS:
                self._show_status("Theme not applied: unsupported theme")
                return
            try:
                tokens = theme_tokens(theme)
                apply_workbench_theme(self, theme)
            except Exception as exc:  # noqa: BLE001 - isolate the shell surface
                self._show_status(f"Theme not applied: {_error_text(exc)}")
                return
            self._theme = theme
            failures: list[str] = []
            self._isolated(
                "theme switcher",
                lambda: self.theme_switcher.setText(f"Theme: {THEME_LABELS[theme]}"),
                failures,
            )
            for key, action in list(getattr(self, "theme_actions", {}).items()):
                self._isolated(
                    "theme actions",
                    lambda action=action, key=key: action.setChecked(key == theme),
                    failures,
                )
            if persist:
                # A settings failure must not leave the panels on the old
                # theme behind a half-applied shell.
                self._isolated(
                    "theme preference",
                    lambda: self._settings.setValue("appearance/theme", theme),
                    failures,
                )
            # Secondary surfaces are isolated from each other: a panel whose
            # plot styling raises must neither propagate out of the theme
            # slot nor leave the later panels and the workflow refresh on
            # the old theme.  Failures are collected and reported once,
            # after every surface was attempted.
            view3d = getattr(self, "view3d", None)
            if view3d is not None:
                self._isolated(
                    "3D view",
                    lambda: view3d.set_workbench_background(tokens["surface.canvas"]),
                    failures,
                )
            for panel_name, label in (
                ("run_panel", "run panel"),
                ("probes_panel", "probes panel"),
                ("overview_panel", "overview panel"),
            ):
                panel = getattr(self, panel_name, None)
                if panel is None:
                    continue
                self._isolated(
                    label, lambda panel=panel: panel.apply_theme(theme), failures
                )
            if hasattr(self, "workflow_tree") and hasattr(self, "_application_state"):
                self._isolated(
                    "workflow refresh",
                    lambda: self._refresh_workflow(self._application_state),
                    failures,
                )
                self._isolated(
                    "overview refresh",
                    lambda: self._refresh_operations_overview(self._application_state),
                    failures,
                )
            if failures:
                self._show_status(
                    "Theme applied, but some panels could not be "
                    f"updated: {'; '.join(failures)}"
                )

        def _reset_layout(self) -> None:
            """Restore initial dock geometry without discarding the case or theme."""
            failures: list[str] = []
            self._isolated(
                "dock state",
                lambda: self.restoreState(self._default_dock_state),
                failures,
            )
            self._isolated("window size", lambda: self.resize(1440, 900), failures)
            self._isolated("workspace", lambda: self._set_workspace("setup"), failures)
            for key in ("geometry", "dock_state"):
                self._isolated(
                    "saved layout",
                    lambda key=key: self._settings.remove(key),
                    failures,
                )
            if failures:
                self._show_status(
                    f"Panel layout reset incomplete: {'; '.join(failures)}"
                )
            else:
                self._show_status("Panel layout reset to defaults")

        def _register_capability_actions(self) -> None:
            """Bind every registered capability id to its Qt action.

            The stable capability id equals the Qt action objectName, so the
            registry binding stays declarative: actions outside the capability
            registry enter the palette only via the explicit appearance section.
            """
            self._capability_actions = {
                action.objectName(): action
                for action in self.findChildren(QAction)
                if get_capability(action.objectName()) is not None
            }

        def _show_command_palette(self) -> None:
            """Open a keyboard-first palette over the capability registry."""
            dialog = QDialog(self)
            dialog.setObjectName("workbench.command_palette")
            dialog.setWindowTitle("Command Palette")
            dialog.setMinimumWidth(520)
            layout = QVBoxLayout(dialog)
            query = QLineEdit(dialog)
            query.setObjectName("workbench.command_palette.query")
            query.setPlaceholderText("Search commands and workspaces...")
            results = QListWidget(dialog)
            results.setObjectName("workbench.command_palette.results")
            layout.addWidget(query)
            layout.addWidget(results)

            commands: list[tuple[Capability, QAction]] = []
            for capability_id, action in self._capability_actions.items():
                capability = get_capability(capability_id)
                if capability is not None:
                    commands.append((capability, action))
            commands.sort(key=lambda item: item[0].label.casefold())

            def refresh_results(text: str = "") -> None:
                try:
                    _refresh_results(text)
                except Exception as exc:  # noqa: BLE001 - isolate the slot
                    # A capability/context failure must not leak out of the
                    # textChanged slot on every keystroke.
                    self._show_status(
                        f"Command palette unavailable: {_error_text(exc)}"
                    )

            def _refresh_results(text: str = "") -> None:
                results.clear()
                needle = text.casefold().strip() if type(text) is str else ""
                context = self._capability_context()
                for capability, action in commands:
                    if needle and needle not in capability.label.casefold():
                        continue
                    status = evaluate_capability(capability.id, context)
                    if status.available:
                        item = QListWidgetItem(capability.label)
                    else:
                        # Never hide a disabled command; explain why it is unavailable.
                        reason = status.tip or "not available in the current state"
                        item = QListWidgetItem(f"{capability.label} — {reason}")
                        item.setToolTip(reason)
                    item.setData(Qt.ItemDataRole.UserRole, action)
                    results.addItem(item)
                # Appearance actions are UI-only, separate from CFD capabilities.
                for theme, action in self.theme_actions.items():
                    label = f"Appearance: {THEME_LABELS[theme]}"
                    if needle and needle not in label.casefold():
                        continue
                    item = QListWidgetItem(label)
                    item.setData(Qt.ItemDataRole.UserRole, action)
                    results.addItem(item)
                # Recent projects are loaded through the same guarded HDF5
                # lifecycle as File/Open; never execute arbitrary files.
                # Open requires an idle simulation, so these rebuilt
                # actions must not bypass that prerequisite either.
                for file_path in self._recent_project_paths():
                    label = f"Recent project: {Path(file_path).name}"
                    if (
                        needle
                        and needle not in label.casefold()
                        and needle not in file_path.casefold()
                    ):
                        continue
                    # Unparented: refresh rebuilds these on every keystroke,
                    # so parenting them to the dialog would accumulate them.
                    action = QAction(label)
                    action.triggered.connect(
                        lambda _checked=False, path=file_path: self._open_case_path(
                            path
                        )
                    )
                    if context.simulation_active:
                        reason = "Requires: no simulation currently running or paused"
                        action.setEnabled(False)
                        action.setStatusTip(reason)
                        label = f"{label} — {reason}"
                    item = QListWidgetItem(label)
                    item.setToolTip(file_path)
                    item.setData(Qt.ItemDataRole.UserRole, action)
                    results.addItem(item)
                if not needle or needle in "reset panel layout":
                    item = QListWidgetItem("Reset panel layout")
                    item.setData(Qt.ItemDataRole.UserRole, self.reset_layout_action)
                    results.addItem(item)
                if results.count():
                    results.setCurrentRow(0)

            def activate_current() -> None:
                item = results.currentItem()
                if item is None:
                    return
                action = item.data(Qt.ItemDataRole.UserRole)
                if not isinstance(action, QAction) or not action.isEnabled():
                    # Keep the palette open: the item already explains why
                    # the command is unavailable; closing silently would
                    # look like the command ran.
                    return
                dialog.accept()
                try:
                    action.trigger()
                except _SLOT_ERRORS as exc:
                    self._show_status(f"Command failed: {_error_text(exc)}")

            query.textChanged.connect(refresh_results)
            results.itemActivated.connect(lambda _item: activate_current())
            query.returnPressed.connect(activate_current)
            refresh_results()
            dialog.show()
            query.setFocus()
            self.command_palette_dialog = dialog
            self.command_palette_query = query
            self.command_palette_results = results

        def _set_workspace(self, workspace: str) -> None:
            """Apply a named dock layout while preserving all panel instances."""
            layouts = {
                "overview": {
                    "workbench.dock.workflow",
                    "workbench.dock.overview",
                    "workbench.dock.monitor",
                },
                "setup": {
                    "workbench.dock.workflow",
                    "workbench.dock.mesh",
                    "workbench.dock.case_file",
                    "workbench.dock.setup",
                    "workbench.dock.methods",
                    "workbench.dock.properties",
                },
                "mesh": {
                    "workbench.dock.workflow",
                    "workbench.dock.mesh",
                    "workbench.dock.case_file",
                    "workbench.dock.properties",
                },
                "run": {
                    "workbench.dock.workflow",
                    "workbench.dock.overview",
                    "workbench.dock.setup",
                    "workbench.dock.properties",
                    "workbench.dock.monitor",
                },
                "analyze": {
                    "workbench.dock.results",
                    "workbench.dock.industrial",
                    "workbench.dock.probes",
                    "workbench.dock.visualization_pipeline",
                    "workbench.dock.properties",
                    "workbench.dock.monitor",
                },
                "validate": {
                    "workbench.dock.workflow",
                    "workbench.dock.overview",
                    "workbench.dock.qualification",
                    "workbench.dock.methods",
                    "workbench.dock.monitor",
                },
            }
            # Exact str only: every producer emits one (toolbar and
            # quickstart constants, str(settings value), the overview
            # panel's validated navigation), and an unhashable value or
            # hostile str subclass must fall back like an unknown name,
            # never raise out of the navigation slot or be persisted.
            if type(workspace) is not str or workspace not in layouts:
                workspace = "setup"
            visible_docks = layouts[workspace]
            for object_name, dock in self._docks.items():
                dock.setVisible(object_name in visible_docks)
            self._workspace = workspace
            for key, action in self.workspace_actions.items():
                action.setChecked(key == workspace)

        def _confirm_discard_changes(self) -> bool:
            """Ask before discarding unsaved case edits; True means proceed."""
            application = getattr(self, "application", None)
            if application is None:
                return True
            try:
                dirty = getattr(application, "dirty", False)
            except Exception:  # noqa: BLE001 - unreadable state fails closed
                self._show_status("Unsaved-changes state unreadable; keeping case")
                return False
            if dirty is False:
                return True
            choice = QMessageBox.question(
                self,
                "Unsaved changes",
                "Save changes to the current case before continuing?",
                QMessageBox.StandardButton.Save
                | QMessageBox.StandardButton.Discard
                | QMessageBox.StandardButton.Cancel,
                QMessageBox.StandardButton.Save,
            )
            if choice == QMessageBox.StandardButton.Save:
                # A cancelled save dialog or a failed save keeps the case
                # dirty; abort rather than discard the edits anyway.
                return self._save_case() and not application.dirty
            # Only an explicit Discard proceeds: Cancel, No, or any other
            # answer must never silently drop the edits.
            return choice == QMessageBox.StandardButton.Discard

        def _new_project(self) -> None:
            if not self._confirm_discard_changes():
                return
            try:
                self.application.new_project()
            except _SLOT_ERRORS as exc:
                # e.g. a simulation is still running: nothing was replaced,
                # so keep showing the current project.
                self._show_status(f"New project failed: {_error_text(exc)}")
                return
            self.session = self.application.session
            # Reset all view-specific context, rather than painting the last
            # project's patches or fields over a newly created case.  Each
            # surface is isolated: one failing panel must neither leak out
            # of the slot nor leave the remaining panels describing the
            # previous project behind the new session.
            failures: list[str] = []
            self._isolated("setup panel", self._refresh_setup_case, failures)
            self._isolated(
                "case file panel", lambda: self.case_file_panel.clear(), failures
            )
            self._isolated("mesh browser", lambda: self.mesh_browser.clear(), failures)
            # The volume-tile source follows the loaded mesh (Open Mesh
            # sets it); a new empty project must not keep pointing at
            # the previous project's mesh file.
            self._isolated(
                "volume source",
                lambda: self.industrial_tools.volume_file.setText(""),
                failures,
            )
            if getattr(self, "view3d", None) is not None:
                self._isolated("3D view", lambda: self.view3d.clear(), failures)
                self._isolated(
                    "viewport",
                    lambda: self.viewport_stack.setCurrentWidget(
                        self.viewport_placeholder
                    ),
                    failures,
                )
            self._isolated(
                "action availability", self._refresh_action_availability, failures
            )
            self._isolated(
                "operations overview",
                lambda: self._refresh_operations_overview(self.application.state),
                failures,
            )
            self._isolated(
                "visualization operations",
                self._refresh_visualization_operations,
                failures,
            )
            self._isolated("properties", self._refresh_properties, failures)
            self._isolated(
                "window title",
                lambda: self.setWindowTitle(_window_title(self.session)),
                failures,
            )
            if failures:
                self._show_status(
                    "New project opened, but some panels could not be "
                    f"reset: {'; '.join(failures)}"
                )

        def _open_case(self) -> None:
            path, _ = QFileDialog.getOpenFileName(
                self, "Open CFDX File", "", "CFDX/HDF5 files (*.cfdx.h5 *.h5)"
            )
            if path:
                self._open_case_path(path)

        def _recent_project_paths(self) -> tuple[str, ...]:
            try:
                return normalize_recent_projects(
                    self._settings.value("recent/projects", [])
                )
            except Exception:  # noqa: BLE001 - corrupt settings, no recents
                return ()

        def _remember_project(self, path: str | Path) -> None:
            # Best-effort preference only: a settings failure must never
            # turn a successful save/open into a reported failure.
            try:
                recent = remember_recent_project(
                    path, self._settings.value("recent/projects", [])
                )
                self._settings.setValue("recent/projects", list(recent))
            except Exception:  # noqa: BLE001, S110 - isolate the preference surface
                pass

        def _simulation_active(self) -> bool:
            """True while a solver run is running or paused."""
            state = getattr(self, "_application_state", None)
            try:
                value = getattr(getattr(state, "simulation_state", None), "value", None)
            except Exception:  # noqa: BLE001 - unreadable state is not active
                return False
            return type(value) is str and value in ("RUNNING", "PAUSED")

        def _refresh_recent_menu(self) -> None:
            """Recheck entries on opening the menu; never create fake projects."""
            self.recent_menu.clear()
            # Open requires an idle simulation; the rebuilt Recent actions
            # must not bypass that prerequisite.
            active = self._simulation_active()
            for project_path in self._recent_project_paths():
                # QAction text treats "&" as a mnemonic marker; double it
                # so names like "R&D.cfdx.h5" display literally.
                label = Path(project_path).name.replace("&", "&&")
                action = self.recent_menu.addAction(label)
                action.setToolTip(project_path)
                action.setData(project_path)
                if active:
                    action.setEnabled(False)
                    action.setStatusTip(
                        "Requires: no simulation currently running or paused"
                    )
                action.triggered.connect(
                    lambda _checked=False, path=project_path: self._open_case_path(path)
                )
            if not self.recent_menu.actions():
                disabled = self.recent_menu.addAction("No recent projects")
                disabled.setEnabled(False)
            else:
                self.recent_menu.addSeparator()
                clear = self.recent_menu.addAction("Clear recent projects")
                clear.triggered.connect(
                    lambda: self._settings.remove("recent/projects")
                )

        def _open_case_path(self, path: str | Path) -> None:
            """Guarded shared loader for both Open and Open Recent actions."""
            project_opened = False
            catalog_displayed = False
            volume_source_current = False
            try:
                summary = self.application.inspect_case_file(path)
                if not summary.is_cfdx:
                    raise ValueError("file does not contain a recognised CFDX layout")
                if not summary.has_project_config:
                    if not summary.has_mesh:
                        # Rejected before any panel update: the case-file
                        # panel must keep describing the active project,
                        # not a file that was just refused.
                        raise ValueError(
                            "CFDX HDF5 file has neither a project configuration "
                            "nor readable mesh topology"
                        )
                    # Mesh-interchange inspection is non-destructive: it does
                    # not swap the active case or its existing result viewport.
                    self.case_file_panel.set_summary(summary)
                    self._show_status(
                        "Mesh interchange file inspected; active project unchanged. "
                        "Viewport remains on the active project; use Open Mesh "
                        "to preview this imported mesh."
                    )
                    return
                if not self._confirm_discard_changes():
                    return
                self.application.open_project(path)
                project_opened = True
                # Display the metadata only after the project switch succeeds.
                self.case_file_panel.set_summary(summary)
                failures: list[str] = []
                self._isolated(
                    "recent projects",
                    lambda: self._remember_project(path),
                    failures,
                )
                self.session = self.application.session
                self._refresh_setup_case()
                self.setWindowTitle(_window_title(self.session))
                if summary.preview_supported:
                    catalog = self.application.load_mesh(path)
                    self.mesh_browser.set_catalog(catalog)
                    catalog_displayed = True
                    # The volume-tile source follows the loaded mesh, as
                    # in _open_mesh; set it once the catalog is displayed
                    # so a preview failure keeps a consistent source.
                    self.industrial_tools.volume_file.setText(str(path))
                    volume_source_current = True
                    # open_project published state before load_mesh, so
                    # the overview snapshot still says no catalog is
                    # loaded; refresh it now, as _open_mesh does.
                    self._refresh_operations_overview(self.application.state)
                    if self.view3d is not None:
                        self.view3d.load_cfdx_mesh(path, summary=summary)
                        self._show_viewport()
                    self._refresh_action_availability()
                    self._show_status(
                        f"CFDX file inspected: {summary.n_cells:,} cells · "
                        f"{summary.n_faces:,} faces · "
                        f"{summary.total_field_count} fields · "
                        "right-click a boundary patch to select it"
                    )
                elif summary.has_mesh:
                    self.mesh_browser.clear()
                    # Metadata-only mesh, mirroring _open_mesh: the
                    # volume-tile source still follows this project's
                    # mesh even though no catalog is displayed.
                    self.industrial_tools.volume_file.setText(str(path))
                    volume_source_current = True
                    if self.view3d is not None:
                        self.view3d.clear()
                        self.viewport_stack.setCurrentWidget(self.viewport_placeholder)
                    self._refresh_action_availability()
                    if self.view3d is not None:
                        self.view3d.load_progressive_surface(path, summary=summary)
                    self._show_status(
                        "CFDX metadata opened; safe bounded surface-only preview queued "
                        f"({summary.n_cells or 'unknown'} cells in source mesh)"
                    )
                else:
                    self.mesh_browser.clear()
                    self.industrial_tools.volume_file.setText("")
                    volume_source_current = True
                    if self.view3d is not None:
                        self.view3d.clear()
                        self.viewport_stack.setCurrentWidget(self.viewport_placeholder)
                    self._refresh_action_availability()
                    self._show_status(
                        f"CFDX project opened: {_clean_display(getattr(summary.path, 'name', ''), 'project')} · "
                        "no embedded mesh topology"
                    )
            except _SLOT_ERRORS as exc:
                if project_opened:
                    # The project switch already happened; saying "Open
                    # failed" while the new case is active (and the old mesh
                    # still on screen) would misrepresent the state.  The
                    # cleanup itself is isolated so reporting the preview
                    # failure can never become a second failure.
                    failures: list[str] = []
                    if not catalog_displayed:
                        self._isolated(
                            "mesh browser", self.mesh_browser.clear, failures
                        )
                        # load_mesh stores the catalog on the application
                        # before the browser displays it; if displaying
                        # (or loading) failed, no panel shows that mesh,
                        # so the application must not keep it either.
                        if getattr(self.application, "mesh_catalog", None) is not None:
                            self._isolated(
                                "mesh catalog",
                                self.application.clear_mesh_catalog,
                                failures,
                            )
                    # Otherwise the catalog is loaded and browsable and
                    # only the 3D preview failed: keep browser, catalog
                    # and volume source, like _open_mesh does.
                    if not volume_source_current:
                        self._isolated(
                            "volume source",
                            lambda: self.industrial_tools.volume_file.setText(""),
                            failures,
                        )
                    if getattr(self, "view3d", None) is not None:
                        self._isolated("3D view", lambda: self.view3d.clear(), failures)
                        self._isolated(
                            "viewport",
                            lambda: self.viewport_stack.setCurrentWidget(
                                self.viewport_placeholder
                            ),
                            failures,
                        )
                    self._isolated(
                        "action availability",
                        self._refresh_action_availability,
                        failures,
                    )
                    self._show_status(
                        f"Project opened, but mesh preview failed: {_error_text(exc)}"
                    )
                else:
                    self._show_status(f"Open failed: {_error_text(exc)}")
            finally:
                if project_opened:
                    self._refresh_visualization_operations()

        def _export_native_boundary_case(self) -> None:
            """Explicit native bridge. Never silently rewrite the editor case."""
            try:
                from .native_boundary_bridge import write_native_boundary_case

                project = self.application.project_path
                if not project:
                    self._show_status("Save/open a native CFDX case first")
                    return
                target, _ = QFileDialog.getSaveFileName(
                    self,
                    "Export separate native solver case",
                    "exported.native.cfdx.h5",
                    "Native CFDX Case (*.cfdx.h5)",
                )
                if not target:
                    return
                result = write_native_boundary_case(
                    project, target, self.session.case.boundaries
                )
            except _SLOT_ERRORS as exc:
                self._show_status(f"Native BC export rejected: {_error_text(exc)}")
            else:
                self._show_status(
                    "Native boundary case exported: "
                    f"{_clean_display(str(result))}; "
                    "select it explicitly for a solver run"
                )

        def _show_volume_partition(
            self, source: str, start: int, count: int, field: str | None
        ) -> None:
            if getattr(self, "view3d", None) is None:
                self._show_status("3D backend unavailable (VTK/Qt required)")
                return
            # Exact ints before the tile arithmetic in the success message:
            # a non-int start/count otherwise raised TypeError after the
            # load, reporting a crash for a tile that was actually read.
            if (
                type(start) is not int
                or type(count) is not int
                or start < 0
                or count <= 0
            ):
                self._show_status("Volume tile refused: invalid tile range")
                return
            try:
                self.view3d.load_progressive_volume(
                    source, start_cell=start, count=count, field=field
                )
            except _SLOT_ERRORS as exc:
                self._show_status(f"Volume tile refused: {_error_text(exc)}")
            else:
                self._show_status(
                    f"Reading actual CFDX volume tile {start}-{start + count - 1}"
                )

        def _show_simulation_difference(
            self, left: str, right: str, field: str
        ) -> None:
            if getattr(self, "view3d", None) is None:
                self._show_status("3D backend unavailable")
                return
            try:
                self.view3d.show_simulation_difference(left, right, field)
            except _SLOT_ERRORS as exc:
                self._show_status(f"3D comparison rejected: {_error_text(exc)}")
            else:
                self._show_status(
                    f"Displaying signed difference for {_clean_display(field)}"
                )

        def _save_case(self) -> bool:
            """Save the case; return True only when it is actually saved."""
            if self._simulation_active():
                # The Save capability is idle-only, but the
                # unsaved-changes prompt and closeEvent call this
                # directly; never write the case under a running solver.
                self._show_status(
                    "Save failed: cannot save while a simulation is running"
                )
                return False
            try:
                project_path = self.application.project_path
                path = Path(project_path) if project_path else None
                if path is None:
                    selected, _ = QFileDialog.getSaveFileName(
                        self,
                        "Save CFDX Case",
                        f"{_clean_display(getattr(self.session.case, 'name', ''), 'untitled')}.cfdx.h5",
                        "CFDX Case (*.cfdx.h5)",
                    )
                    if not selected:
                        return False
                    path = Path(selected)
                self.application.save_project(path)
            except _SLOT_ERRORS as exc:
                self._show_status(f"Save failed: {_error_text(exc)}")
                return False
            # Saved from here on: the recent-projects preference and the
            # status wording must never turn this into a reported failure
            # (the unsaved-changes guard would then abort on a saved case).
            failures: list[str] = []
            self._isolated(
                "recent projects", lambda: self._remember_project(path), failures
            )
            restart = getattr(self.application, "restart_dat", None) is not None
            name = _clean_display(path.name, "case")
            self._show_status(
                f"Case and restart checkpoint saved: {name}"
                if restart
                else f"Case saved: {name}"
            )
            return True

        def _check_case(self) -> None:
            try:
                state = self.application.validate_case()
                diagnostics = state.diagnostics
                count = len(diagnostics) if diagnostics else 0
            except _SLOT_ERRORS as exc:
                self._show_status(f"Validation failed: {_error_text(exc)}")
                return
            if count:
                self._show_status(f"Validation: {count} diagnostic(s)")
            else:
                self._show_status("Validation: case is valid")

        def _run(self) -> None:
            try:
                self.application.run()
            except _SLOT_ERRORS as exc:
                self._show_status(f"Run failed: {_error_text(exc)}")

        def _stop(self) -> None:
            try:
                self.application.stop()
            except _SLOT_ERRORS as exc:
                self._show_status(f"Stop failed: {_error_text(exc)}")

        def _build_docks(self) -> None:
            self.overview_panel = OperationsOverviewPanel(self)
            self.overview_panel.workspace_requested.connect(self._set_workspace)
            self.overview_panel.check_requested.connect(self._check_case)
            self.overview_panel.open_mesh_requested.connect(self._open_mesh)
            self._add_dock(
                "Mission Control",
                "workbench.dock.overview",
                self.overview_panel,
                Qt.DockWidgetArea.RightDockWidgetArea,
            )
            self.workflow_tree = QTreeWidget()
            self.workflow_tree.setObjectName("workbench.workflow_tree")
            self.workflow_tree.setHeaderLabel("Workflow")
            self.workflow_tree.itemSelectionChanged.connect(self._selection_changed)
            self._add_dock(
                "Workflow",
                "workbench.dock.workflow",
                self.workflow_tree,
                Qt.DockWidgetArea.LeftDockWidgetArea,
            )
            self._refresh_workflow(self._application_state)
            self.mesh_browser = MeshBrowserPanel()
            self.mesh_browser.selection_changed.connect(self._mesh_selection_changed)
            self._add_dock(
                "Mesh",
                "workbench.dock.mesh",
                self.mesh_browser,
                Qt.DockWidgetArea.LeftDockWidgetArea,
            )
            self.case_file_panel = CaseFilePanel()
            self.case_file_panel.setObjectName("workbench.case_file_panel")
            self._add_dock(
                "Case File",
                "workbench.dock.case_file",
                self.case_file_panel,
                Qt.DockWidgetArea.LeftDockWidgetArea,
            )
            self.results_panel = ResultsPanel(self.application)
            self.results_panel.on_open = self._open_results_directory
            self._add_dock(
                "Results",
                "workbench.dock.results",
                self.results_panel,
                Qt.DockWidgetArea.LeftDockWidgetArea,
            )

            self.industrial_tools = IndustrialToolsPanel(self)
            self.industrial_tools.show_difference.connect(
                self._show_simulation_difference
            )
            self.industrial_tools.volume_partition_requested.connect(
                self._show_volume_partition
            )
            self._add_dock(
                "Industrial data / Compare",
                "workbench.dock.industrial",
                self.industrial_tools,
                Qt.DockWidgetArea.RightDockWidgetArea,
            )

            self.visualization_operations = QListWidget()
            self.visualization_operations.setObjectName(
                "workbench.visualization.operations"
            )
            self.remove_visualization_operation_button = QPushButton("Remove selected")
            self.remove_visualization_operation_button.setObjectName(
                "workbench.visualization.remove"
            )
            self.remove_visualization_operation_button.setEnabled(False)
            self.remove_visualization_operation_button.clicked.connect(
                self._remove_visualization_operation
            )
            self.reset_visualization_button = QPushButton("Reset pipeline")
            self.reset_visualization_button.setObjectName(
                "workbench.visualization.reset"
            )
            self.reset_visualization_button.setEnabled(False)
            self.reset_visualization_button.clicked.connect(
                self._reset_visualization_pipeline
            )
            self.move_up_visualization_button = QPushButton("Move up")
            self.move_up_visualization_button.setObjectName(
                "workbench.visualization.move_up"
            )
            self.move_up_visualization_button.setEnabled(False)
            self.move_up_visualization_button.clicked.connect(
                lambda _checked=False: self._move_visualization_operation(-1)
            )
            self.move_down_visualization_button = QPushButton("Move down")
            self.move_down_visualization_button.setObjectName(
                "workbench.visualization.move_down"
            )
            self.move_down_visualization_button.setEnabled(False)
            self.move_down_visualization_button.clicked.connect(
                lambda _checked=False: self._move_visualization_operation(1)
            )
            self.edit_visualization_button = QPushButton("Edit selected")
            self.edit_visualization_button.setObjectName("workbench.visualization.edit")
            self.edit_visualization_button.setEnabled(False)
            self.edit_visualization_button.clicked.connect(
                self._edit_visualization_operation
            )
            visualization_panel = QWidget()
            visualization_layout = QVBoxLayout(visualization_panel)
            visualization_layout.addWidget(self.visualization_operations)
            visualization_layout.addWidget(self.move_up_visualization_button)
            visualization_layout.addWidget(self.move_down_visualization_button)
            visualization_layout.addWidget(self.edit_visualization_button)
            visualization_layout.addWidget(self.remove_visualization_operation_button)
            visualization_layout.addWidget(self.reset_visualization_button)
            self.visualization_operations.currentRowChanged.connect(
                self._visualization_operation_selection_changed
            )
            self._add_dock(
                "Visualization Pipeline",
                "workbench.dock.visualization_pipeline",
                visualization_panel,
                Qt.DockWidgetArea.RightDockWidgetArea,
            )
            self._refresh_visualization_operations()

            self.probes_panel = ProbesPanel(self.application)
            self.probes_panel.setObjectName("workbench.probes_panel")
            self._add_dock(
                "Probes",
                "workbench.dock.probes",
                self.probes_panel,
                Qt.DockWidgetArea.LeftDockWidgetArea,
            )

            self.setup_panel = CaseSetupPanel(self.session.case)
            self.setup_panel.setObjectName("workbench.setup_panel")
            self.setup_panel.changed.connect(self._setup_changed)
            self._add_dock(
                "Case Setup",
                "workbench.dock.setup",
                self.setup_panel,
                Qt.DockWidgetArea.RightDockWidgetArea,
            )

            self.methods_panel = MethodsPanel()
            self._add_dock(
                "Numerical Methods Explorer",
                "workbench.dock.methods",
                self.methods_panel,
                Qt.DockWidgetArea.RightDockWidgetArea,
            )

            try:
                renderer = PyVistaQtView()
                self.view3d = renderer
                self.view3d.selection_changed.connect(self._mesh_view_selection_changed)
                self.view3d.progressive_preview_ready.connect(
                    self._on_progressive_preview_ready
                )
                self.view3d.volume_partition_ready.connect(
                    self._on_volume_partition_ready
                )
                self.view3d.volume_partition_failed.connect(
                    self._on_volume_partition_failed
                )
                self.view3d.progressive_preview_failed.connect(
                    lambda error: self._show_status(
                        "Surface preview unavailable: "
                        f"{_clean_display(error, 'unknown error')}"
                    )
                )
            except RuntimeError as exc:
                renderer = QLabel(f"3D renderer unavailable\n\n{exc}")
                self.view3d = None
            renderer.setObjectName("workbench.renderer")
            renderer.setMinimumSize(480, 320)

            self.viewport_placeholder = QWidget()
            self.viewport_placeholder.setObjectName("workbench.viewport.empty_state")
            empty_layout = QVBoxLayout(self.viewport_placeholder)
            empty_layout.setContentsMargins(32, 32, 32, 32)
            empty_layout.addStretch(1)
            eyebrow = QLabel("CFDX  /  SIMULATION WORKSPACE")
            eyebrow.setObjectName("workbench.viewport.eyebrow")
            eyebrow.setProperty("role", "eyebrow")
            eyebrow.setAlignment(Qt.AlignmentFlag.AlignCenter)
            empty_layout.addWidget(eyebrow)
            empty_title_text = (
                "3D renderer unavailable"
                if self.view3d is None
                else "Your simulation workspace"
            )
            empty_title = QLabel(empty_title_text)
            empty_title.setObjectName("workbench.viewport.empty_title")
            empty_title.setAlignment(Qt.AlignmentFlag.AlignCenter)
            title_font = empty_title.font()
            title_font.setPointSize(18)
            title_font.setBold(True)
            empty_title.setFont(title_font)
            empty_title.setAutoFillBackground(False)
            empty_layout.addWidget(empty_title)
            empty_message_text = (
                str(renderer.text())
                if self.view3d is None
                else "Open a mesh or load a result to explore your CFD case in 3D."
            )
            empty_message = QLabel(empty_message_text)
            empty_message.setObjectName("workbench.viewport.empty_message")
            empty_message.setWordWrap(True)
            empty_message.setAlignment(Qt.AlignmentFlag.AlignCenter)
            empty_message.setProperty("role", "secondary")
            empty_message.setAutoFillBackground(False)
            empty_layout.addWidget(empty_message)
            empty_actions = QWidget()
            empty_actions.setObjectName("workbench.viewport.empty_actions")
            actions_layout = QHBoxLayout(empty_actions)
            actions_layout.setContentsMargins(0, 12, 0, 0)
            actions_layout.setSpacing(12)
            for label, object_name, callback, primary in (
                ("Open Mesh", "open_mesh", self._open_mesh, True),
                (
                    "Load DAT Result",
                    "open_dat_result",
                    lambda: self._open_dat(use_for_restart=False),
                    False,
                ),
                (
                    "Open Results Folder",
                    "open_results",
                    self._open_results_directory,
                    False,
                ),
            ):
                button = QPushButton(label)
                button.setObjectName(f"workbench.empty_state.{object_name}")
                button.setMinimumHeight(38)
                button.setCursor(Qt.CursorShape.PointingHandCursor)
                button.setProperty("emphasis", "primary" if primary else "secondary")
                button.clicked.connect(callback)
                actions_layout.addWidget(button)
            empty_layout.addWidget(empty_actions)
            # Actual navigation shortcuts; these cards do not invent simulation data.
            cards = QWidget(self.viewport_placeholder)
            cards.setObjectName("workbench.viewport.quickstart")
            cards_layout = QGridLayout(cards)
            cards_layout.setContentsMargins(0, 14, 0, 0)
            cards_layout.setHorizontalSpacing(12)
            for index, (heading, description, label, target) in enumerate(
                (
                    (
                        "01  Configure",
                        "Set models and boundary conditions",
                        "Open setup",
                        "setup",
                    ),
                    ("02  Inspect", "Explore mesh and patches", "Open mesh", "mesh"),
                    ("03  Solve", "Monitor real solver evidence", "Open run", "run"),
                    (
                        "04  Qualify",
                        "Review cross-domain qualification",
                        "Open validation",
                        "validate",
                    ),
                )
            ):
                card = QFrame(cards)
                card.setProperty("role", "dashboardCard")
                card.setObjectName(f"workbench.viewport.card.{target}")
                card_layout = QVBoxLayout(card)
                title = QLabel(heading, card)
                title.setProperty("role", "dashboardValue")
                card_layout.addWidget(title)
                description_label = QLabel(description, card)
                description_label.setWordWrap(True)
                description_label.setProperty("role", "secondary")
                card_layout.addWidget(description_label)
                button = QPushButton(label, card)
                button.setObjectName(f"workbench.viewport.go.{target}")
                button.clicked.connect(
                    lambda _checked=False, workspace=target: self._set_workspace(
                        workspace
                    )
                )
                card_layout.addWidget(button)
                cards_layout.addWidget(card, index // 2, index % 2)
            empty_layout.addWidget(cards)
            empty_layout.addStretch(1)

            self.viewport_stack = QStackedLayout()
            self.viewport_stack.addWidget(self.viewport_placeholder)
            self.viewport_stack.addWidget(renderer)
            viewport = QWidget()
            viewport.setObjectName("workbench.viewport")
            viewport.setLayout(self.viewport_stack)
            self.setCentralWidget(viewport)

            properties = self._build_properties_panel()
            self._add_dock(
                "Properties",
                "workbench.dock.properties",
                properties,
                Qt.DockWidgetArea.RightDockWidgetArea,
            )

            self.qualification_panel = QualificationCenterPanel()
            self._add_dock(
                "Qualification Center",
                "workbench.dock.qualification",
                self.qualification_panel,
                Qt.DockWidgetArea.RightDockWidgetArea,
            )

            monitor = RunCenterPanel(self.application)
            monitor.setObjectName("workbench.monitor")
            self.run_panel = monitor
            monitor.cell_frame_selected.connect(self._show_cell_hotspot_frame)
            monitor.full_cell_map_selected.connect(self._show_full_cell_map)
            monitor.cell_hotspot_selected.connect(self._show_cell_hotspot)
            monitor.cell_overlay_cleared.connect(self._clear_cell_hotspot_overlay)
            monitor.full_cell_map_cleared.connect(self._clear_full_cell_map)
            monitor.cell_hotspot_selection_cleared.connect(
                self._clear_cell_hotspot_selection
            )
            self._add_dock(
                "Monitors / Console",
                "workbench.dock.monitor",
                monitor,
                Qt.DockWidgetArea.BottomDockWidgetArea,
            )

        def _clear_view_overlay(self, method: str) -> None:
            """Clear one renderer overlay; clearing must never mask a failure."""
            view3d = getattr(self, "view3d", None)
            if view3d is None:
                return
            try:
                getattr(view3d, method)()
            except Exception:  # noqa: BLE001, S110 - isolate the renderer surface
                pass

        def _show_cell_hotspot_frame(self, trace, frame, metric: str) -> None:
            """Keep spatial evidence tied to its actual source mesh."""
            if getattr(self, "view3d", None) is None:
                return
            try:
                self.view3d.show_cell_hotspots(trace, frame, metric)
                self._show_viewport()
                iteration = frame.iteration
                cells = frame.cells
                count = len(cells) if type(cells) in (tuple, list) else "?"
                self._show_status(
                    f"Cell hotspots: accepted iteration {iteration}, "
                    f"{count} sampled cells (not a full-cell heatmap)"
                )
            except _SLOT_ERRORS as exc:
                # The rejected frame is not displayed; the previous overlay
                # must not remain as if it described the current trace.
                self._clear_view_overlay("clear_cell_hotspots")
                self._show_status(f"Hotspot overlay unavailable: {_error_text(exc)}")

        def _show_full_cell_map(self, payload) -> None:
            if getattr(self, "view3d", None) is None:
                return
            try:
                self.view3d.show_full_cell_map(payload)
                self._show_viewport()
                iteration = payload.get("iteration") if type(payload) is dict else None
                self._show_status(
                    "Full per-cell diagnostics: accepted iteration "
                    f"{iteration if type(iteration) is int else '?'} "
                    "(not qualification)"
                )
            except _SLOT_ERRORS as exc:
                self._clear_view_overlay("clear_full_cell_map")
                self._show_status(f"Full cell map rejected: {_error_text(exc)}")

        def _show_cell_hotspot(self, trace, cell) -> None:
            if getattr(self, "view3d", None) is None:
                return
            try:
                self.view3d.highlight_cell_hotspot(trace, cell)
                self._show_viewport()
                self._show_status(
                    f"CFDX cell {cell.cell_id}: "
                    f"momentum / RHS={float(cell.momentum_scaled):.5g}, "
                    f"|mass defect|={float(cell.mass_imbalance_abs):.5g}, "
                    f"non-decrease streak={cell.nondecrease_streak}"
                )
            except _SLOT_ERRORS as exc:
                self._clear_view_overlay("clear_cell_hotspot_selection")
                self._show_status(f"Cannot locate cell: {_error_text(exc)}")

        def _clear_cell_hotspot_overlay(self) -> None:
            self._clear_view_overlay("clear_cell_hotspots")

        def _clear_full_cell_map(self) -> None:
            self._clear_view_overlay("clear_full_cell_map")

        def _clear_cell_hotspot_selection(self) -> None:
            self._clear_view_overlay("clear_cell_hotspot_selection")

        def _build_properties_panel(self) -> QWidget:
            """Compose the typed contextual inspector over the selection."""
            self.properties_panel = PropertiesPanel()
            self.properties_panel.on_apply = self._apply_property
            return self.properties_panel

        def _open_results_directory(self) -> None:
            directory = QFileDialog.getExistingDirectory(
                self, "Open CFDX Results Directory"
            )
            if not directory:
                return
            try:
                self.application.open_results(directory)
            except _SLOT_ERRORS as exc:
                self._show_status(f"Results error: {_error_text(exc)}")

        def _on_volume_partition_ready(self, message: str) -> None:
            failures: list[str] = []
            self._isolated(
                "volume note",
                lambda: self.industrial_tools.volume_note.setText(
                    _clean_display(message)
                ),
                failures,
            )
            self._on_progressive_preview_ready(message)

        def _on_volume_partition_failed(self, error: str) -> None:
            message = f"Volume tile refused: {_clean_display(error, 'unknown error')}"
            failures: list[str] = []
            self._isolated(
                "volume note",
                lambda: self.industrial_tools.volume_note.setText(message),
                failures,
            )
            self._show_status(message)

        def _on_progressive_preview_ready(self, message: str) -> None:
            if getattr(self, "view3d", None) is not None:
                failures: list[str] = []
                self._isolated("viewport", self._show_viewport, failures)
            self._show_status(_clean_display(message, "Preview ready"))

        def _open_mesh(self) -> None:
            path, _ = QFileDialog.getOpenFileName(
                self, "Open CFDX Mesh", "", "CFDX/HDF5 mesh (*.h5);;All files (*)"
            )
            if not path:
                return
            preview_attempted = False
            metadata_loaded = False
            try:
                summary = self.application.inspect_case_file(path)
                if not summary.is_cfdx or not summary.has_mesh:
                    raise ValueError("file does not contain a recognised CFDX mesh")
                if not summary.preview_supported:
                    self.case_file_panel.set_summary(summary)
                    self.industrial_tools.volume_file.setText(str(path))
                    self.application.clear_mesh_catalog()
                    self.mesh_browser.clear()
                    if self.view3d is not None:
                        self.view3d.clear()
                        self.viewport_stack.setCurrentWidget(self.viewport_placeholder)
                    self._refresh_action_availability()
                    metadata_loaded = True
                    if self.view3d is not None:
                        self.view3d.load_progressive_surface(path, summary=summary)
                    self._refresh_operations_overview(self.application.state)
                    self._show_status(
                        f"Mesh metadata loaded ({summary.n_cells or 'unknown'} cells); "
                        "bounded boundary-surface preview requested (not full volume)"
                    )
                    return
                catalog = self.application.load_mesh(path)
                # Only now do the summary panel and volume-tile source
                # describe the new mesh: updating them before load_mesh
                # left them pointing at a rejected file while the
                # catalog, browser and viewport still showed the old one.
                self.case_file_panel.set_summary(summary)
                self.industrial_tools.volume_file.setText(str(path))
                self.mesh_browser.set_catalog(catalog)
                if self.view3d is not None:
                    preview_attempted = True
                    self.view3d.load_cfdx_mesh(path)
                    self._show_viewport()
                self._refresh_action_availability()
                self._refresh_operations_overview(self.application.state)
                self._show_status(f"Mesh loaded: {path}")
            except _SLOT_ERRORS as exc:
                if preview_attempted and getattr(self, "view3d", None) is not None:
                    # The catalog and browser already describe the new mesh;
                    # the previous scene must not remain as if it were it.
                    failures: list[str] = []
                    self._isolated("3D view", lambda: self.view3d.clear(), failures)
                    self._isolated(
                        "viewport",
                        lambda: self.viewport_stack.setCurrentWidget(
                            self.viewport_placeholder
                        ),
                        failures,
                    )
                    self._show_status(
                        "Mesh catalog loaded, but 3D preview failed: "
                        f"{_error_text(exc)}"
                    )
                elif metadata_loaded:
                    # Catalog cleared and metadata shown already; a plain
                    # "Mesh error" would claim nothing changed.
                    self._show_status(
                        "Mesh metadata loaded, but surface preview failed: "
                        f"{_error_text(exc)}"
                    )
                else:
                    self._show_status(f"Mesh error: {_error_text(exc)}")
            finally:
                # Loading or clearing the mesh resets the renderer pipeline;
                # the operation list must not keep showing the old one.
                self._refresh_visualization_operations()
                self._refresh_action_availability()

        def _open_dat(self, *, use_for_restart: bool) -> None:
            if self.application.project_path is None:
                self._show_status("Save or open a CFDX case before loading a DAT file")
                return
            path, _ = QFileDialog.getOpenFileName(
                self,
                "Open DAT Checkpoint" if use_for_restart else "Open DAT Result",
                str(Path(self.application.project_path).parent),
                "CFDX DAT (*.dat *.dat.h5 *.h5);;All files (*)",
            )
            if not path:
                return
            dat_loaded = False
            viewport_attempted = False
            try:
                case_path = Path(self.application.project_path)
                # Load the DAT (and arm the restart) first: the case
                # summary only feeds the viewport, so a case file moved
                # or deleted after opening must not stop the DAT itself
                # from loading. An inspection failure after this point
                # is a viewport failure, reported as such below.
                loaded = self.application.load_dat(
                    path, use_for_restart=use_for_restart
                )
                dat_loaded = True
                fields = []
                viewport_note = ""
                if self.view3d is not None:
                    viewport_attempted = True
                    summary = self.application.inspect_case_file(case_path)
                    if summary.preview_supported:
                        fields = self.view3d.load_cfdx_dat(
                            str(case_path), path, summary=summary
                        )
                        self._show_viewport()
                    else:
                        self.application.clear_mesh_catalog()
                        self.mesh_browser.clear()
                        self.view3d.clear()
                        self.viewport_stack.setCurrentWidget(self.viewport_placeholder)
                        viewport_note = (
                            " | viewport deferred: "
                            f"{summary.preview_block_reason or 'mesh is not previewable'}"
                        )
                self._refresh_action_availability()
                self._refresh_operations_overview(self.application.state)
                self._show_status(
                    f"DAT loaded: {Path(path).name} | iteration={loaded.iteration} | "
                    f"time={loaded.time:g} | fields={len(fields or loaded.fields)}"
                    + (" | restart enabled" if use_for_restart else "")
                    + viewport_note
                )
            except _SLOT_ERRORS as exc:
                if dat_loaded:
                    # The DAT is loaded (and armed as restart when asked);
                    # only the viewport failed. Reporting a plain DAT error
                    # would hide that the restart state already changed. The
                    # renderer raises TypeError for non-internal cell_faces /
                    # cell_offsets datasets, which preview_supported does not
                    # require, so that failure must be reported here too.
                    if viewport_attempted and getattr(self, "view3d", None) is not None:
                        # Do not leave the previous dataset on screen as if
                        # it were the DAT that just loaded.
                        failures: list[str] = []
                        self._isolated("3D view", lambda: self.view3d.clear(), failures)
                        self._isolated(
                            "viewport",
                            lambda: self.viewport_stack.setCurrentWidget(
                                self.viewport_placeholder
                            ),
                            failures,
                        )
                    restart_note = " (restart enabled)" if use_for_restart else ""
                    self._show_status(
                        f"DAT loaded{restart_note}, but viewport failed: "
                        f"{_error_text(exc)}"
                    )
                else:
                    self._show_status(f"DAT error: {_error_text(exc)}")
            finally:
                if dat_loaded:
                    failures = []
                    self._isolated(
                        "visualization operations",
                        self._refresh_visualization_operations,
                        failures,
                    )
                    self._isolated(
                        "action availability",
                        self._refresh_action_availability,
                        failures,
                    )
                    self._isolated(
                        "operations overview",
                        lambda: self._refresh_operations_overview(
                            self.application.state
                        ),
                        failures,
                    )

        def _results_changed(self, event) -> None:
            # Record the new state first: capability availability, the
            # selected field and the operation list must follow it even
            # when there is no complete frame to render.  Each surface is
            # isolated so one failure cannot skip the later refreshes.
            try:
                state = event.state
            except Exception as exc:  # noqa: BLE001 - malformed event
                self._show_status(f"Results update failed: {_error_text(exc)}")
                return
            self._application_state = state
            failures: list[str] = []
            self._isolated(
                "operations overview",
                lambda: self._refresh_operations_overview(state),
                failures,
            )
            try:
                result = state.results.selected_frame
                if (
                    getattr(self, "view3d", None) is not None
                    and result is not None
                    and result.complete
                ):
                    self.view3d.load(result.path)
                    if state.results.selected_field:
                        self.view3d.set_field(state.results.selected_field)
                    self._show_viewport()
            except _SLOT_ERRORS as exc:
                self._show_status(f"Renderer error: {_error_text(exc)}")
            self._isolated(
                "action availability", self._refresh_action_availability, failures
            )
            self._isolated(
                "visualization operations",
                self._refresh_visualization_operations,
                failures,
            )

        def _show_viewport(self) -> None:
            """Reveal the renderer after a dataset has loaded successfully."""
            if getattr(self, "view3d", None) is not None:
                self.viewport_stack.setCurrentWidget(self.view3d)

        def _capability_context(self) -> CapabilityContext:
            """Snapshot the facts capability availability is computed from."""
            state = getattr(self, "_application_state", None)
            view3d = getattr(self, "view3d", None)
            has_renderer = view3d is not None
            try:
                has_frame = state.results.selected_frame is not None
            except Exception:  # noqa: BLE001 - unreadable state, no frame
                has_frame = False
            if view3d is None:
                has_dataset = False
            else:
                has_dataset = (
                    getattr(view3d, "_dat_dataset", None) is not None
                    or getattr(view3d, "_current_result", None) is not None
                )
            return CapabilityContext(
                renderer_ready=has_renderer,
                dataset_loaded=bool(has_frame or has_dataset),
                simulation_active=self._simulation_active(),
                undo_available=self.application.can_undo() is True,
                redo_available=self.application.can_redo() is True,
            )

        def _refresh_action_availability(self) -> None:
            """Compute every registered action's availability from the registry.

            Fail closed: if the context cannot be built, every capability
            action is disabled rather than left at its previous enabled
            state (which could offer Run while a solver is active), and the
            failure is reported instead of leaking out of the many slots
            and finally blocks that call this.
            """
            actions = getattr(self, "_capability_actions", {})
            try:
                context = self._capability_context()
            except Exception as exc:  # noqa: BLE001 - isolate the surface
                for action in list(actions.values()):
                    try:
                        action.setEnabled(False)
                    except Exception:  # noqa: BLE001, S110 - isolate the action
                        pass
                self._show_status(
                    f"Action availability unavailable: {_error_text(exc)}"
                )
                return
            for capability_id, action in list(actions.items()):
                try:
                    status = evaluate_capability(capability_id, context)
                    action.setEnabled(status.available)
                    action.setStatusTip(status.tip)
                except Exception:  # noqa: BLE001 - isolate the action
                    try:
                        action.setEnabled(False)
                    except Exception:  # noqa: BLE001, S110 - isolate the action
                        pass

        def _postprocess_fields(self, *, vector: bool) -> list[str]:
            """Return fields compatible with the requested visualization operation."""
            if getattr(self, "view3d", None) is None:
                return []
            dataset = self.view3d._dataset()
            names: set[str] = set()
            for attributes in (dataset.point_data, dataset.cell_data):
                try:
                    keys = list(attributes)[:8192]
                except Exception:  # noqa: BLE001, S112 - unreadable attribute set
                    continue
                for name in keys:
                    # Only names the operation itself would accept are
                    # offered; one hostile dataset entry must not block
                    # the editor for every other field.
                    if not _is_clean_text(name):
                        continue
                    try:
                        values = attributes[name]
                        shape = getattr(values, "shape", ())
                    except Exception:  # noqa: BLE001, S112 - skip the entry
                        continue
                    if type(shape) not in (tuple, list) or any(
                        type(component) is not int for component in shape
                    ):
                        continue
                    is_vector = len(shape) == 2 and shape[1] == 3
                    # Do not offer multi-component arrays as scalar
                    # thresholds; PyVista requires explicit components there.
                    is_scalar = len(shape) <= 1 or (len(shape) == 2 and shape[1] == 1)
                    if is_vector if vector else is_scalar:
                        names.add(str.__str__(name))
            return sorted(names, key=str.casefold)

        def _postprocess(self, mode: str) -> None:
            """Open the modeless editor for a new visualization operation."""
            if getattr(self, "view3d", None) is None:
                return
            if type(mode) is not str or mode not in {
                "contour",
                "glyph",
                "slice",
                "clip",
                "threshold",
            }:
                self._show_status("Post-processing error: unsupported operation")
                return
            fields: list[str] = []
            try:
                if mode in {"contour", "glyph", "threshold"}:
                    fields = self._postprocess_fields(vector=mode == "glyph")
                    if not fields:
                        kind = "vector" if mode == "glyph" else "scalar"
                        self._show_status(
                            f"No compatible {kind} fields are available "
                            f"for {mode.title()}"
                        )
                        return
                dialog = VisualizationOperationDialog(mode, fields=fields, parent=self)
            except _SLOT_ERRORS as exc:
                self._show_status(f"Post-processing error: {_error_text(exc)}")
                return
            try:
                selected = self._application_state.results.selected_field
            except Exception:  # noqa: BLE001 - no preselection is fine
                selected = None
            if mode in {"contour", "glyph", "threshold"} and selected in fields:
                dialog.field_combo.setCurrentText(selected)
            dialog.applied.connect(
                lambda operation: self._apply_visualization_operation(mode, operation)
            )
            dialog.show()
            self.visualization_operation_dialog = dialog

        def _pipeline_operations(self) -> tuple | None:
            """Validated pipeline operations, or None when unreadable."""
            view3d = getattr(self, "view3d", None)
            if view3d is None:
                return ()
            try:
                operations = view3d._visualization_pipeline.operations
            except Exception:  # noqa: BLE001 - unreadable pipeline
                return None
            if type(operations) is not tuple or len(operations) > 4096:
                return None
            if any(_checked_operation(operation) is None for operation in operations):
                return None
            return operations

        def _apply_visualization_operation(
            self, mode: str, operation: VisualizationOperation
        ) -> None:
            """Apply one built operation and report the outcome in clear text."""
            if getattr(self, "view3d", None) is None:
                return
            if (
                type(mode) is not str
                or _checked_operation(operation) is None
                or operation.kind != mode
            ):
                self._show_status(
                    "Post-processing error: operation does not match the editor"
                )
                return
            try:
                if mode == "contour":
                    self.view3d.contour(
                        operation.scalars, isosurfaces=operation.isosurfaces
                    )
                elif mode == "glyph":
                    self.view3d.glyph(operation.scalars, factor=operation.factor)
                elif mode == "slice":
                    self.view3d.slice(normal=operation.normal)
                elif mode == "clip":
                    self.view3d.clip(
                        normal=operation.normal,
                        origin=operation.origin,
                        invert=operation.invert,
                    )
                elif mode == "threshold":
                    self.view3d.threshold(
                        operation.scalars,
                        operation.minimum,
                        operation.maximum,
                        invert=operation.invert,
                    )
                else:
                    raise ValueError("unsupported visualization operation")
            except _SLOT_ERRORS as exc:
                self._show_status(f"Post-processing error: {_error_text(exc)}")
                return
            self._refresh_visualization_operations()
            self._show_status(f"Post-processing: {operation.kind}")

        def _visualization_operation_selection_changed(self, row: int) -> None:
            view3d = getattr(self, "view3d", None)
            try:
                count = self.visualization_operations.count()
            except Exception:  # noqa: BLE001 - unreadable list, no selection
                count = 0
            valid_row = type(row) is int and type(count) is int
            has_selection = valid_row and 0 <= row < count and view3d is not None
            failures: list[str] = []
            for button, enabled in (
                ("remove_visualization_operation_button", has_selection),
                ("edit_visualization_button", has_selection),
                (
                    "move_up_visualization_button",
                    has_selection and row > 0,
                ),
                (
                    "move_down_visualization_button",
                    has_selection and row < count - 1,
                ),
            ):
                widget = getattr(self, button, None)
                if widget is not None:
                    self._isolated(
                        "visualization buttons",
                        lambda widget=widget, enabled=enabled: widget.setEnabled(
                            bool(enabled)
                        ),
                        failures,
                    )

        def _refresh_visualization_operations(self) -> None:
            """Reflect the renderer pipeline in the Workbench operation list.

            Items are built and validated before the list is cleared: a
            tampered operation previously raised mid-refresh (``:g`` on a
            string factor) after ``clear()``, leaving an empty list behind
            a pipeline that still held its operations, and leaking out of
            the finally blocks that call this.  On failure the previous
            list stays and the problem is reported.
            """
            if not hasattr(self, "visualization_operations"):
                return
            operations = self._pipeline_operations()
            if operations is None:
                self._show_status(
                    "Visualization operations unavailable; previous list kept"
                )
                return
            items = []
            for index, operation in enumerate(operations, start=1):
                details = operation.kind
                if operation.kind == "contour":
                    details += (
                        f" — {operation.scalars}, {operation.isosurfaces} isosurfaces"
                    )
                elif operation.kind == "glyph":
                    details += f" — {operation.scalars}, scale {operation.factor:g}"
                elif operation.kind == "slice":
                    details += f" — normal {operation.normal}"
                elif operation.kind == "clip":
                    details += (
                        f" — normal {operation.normal}, origin {operation.origin}"
                    )
                elif operation.kind == "threshold":
                    details += (
                        f" — {operation.scalars} in "
                        f"[{operation.minimum:g}, {operation.maximum:g}]"
                    )
                item = QListWidgetItem(f"{index}. {details}")
                item.setData(Qt.ItemDataRole.UserRole, index - 1)
                items.append(item)
            try:
                selected_row = self.visualization_operations.currentRow()
            except Exception:  # noqa: BLE001 - unreadable selection
                selected_row = -1
            failures: list[str] = []
            self._isolated(
                "visualization list", self.visualization_operations.clear, failures
            )
            for item in items:
                self._isolated(
                    "visualization list",
                    lambda item=item: self.visualization_operations.addItem(item),
                    failures,
                )
            for button in (
                "remove_visualization_operation_button",
                "edit_visualization_button",
                "move_up_visualization_button",
                "move_down_visualization_button",
            ):
                widget = getattr(self, button, None)
                if widget is not None:
                    self._isolated(
                        "visualization buttons",
                        lambda widget=widget: widget.setEnabled(False),
                        failures,
                    )
            reset = getattr(self, "reset_visualization_button", None)
            if reset is not None:
                self._isolated(
                    "visualization buttons",
                    lambda: reset.setEnabled(bool(operations)),
                    failures,
                )
            if operations and type(selected_row) is int and selected_row >= 0:
                # Keep the user's place across refreshes (results events,
                # mesh loads); the selection handler re-enables the buttons.
                self._isolated(
                    "visualization selection",
                    lambda: self.visualization_operations.setCurrentRow(
                        min(selected_row, len(operations) - 1)
                    ),
                    failures,
                )

        @staticmethod
        def _is_operation_index(index: object, count: int) -> bool:
            return type(index) is int and 0 <= index < count

        def _selected_operation_index(self, operations: tuple) -> int | None:
            try:
                item = self.visualization_operations.currentItem()
                if item is None:
                    return None
                index = item.data(Qt.ItemDataRole.UserRole)
            except Exception:  # noqa: BLE001 - unreadable selection
                return None
            return index if self._is_operation_index(index, len(operations)) else None

        def _remove_visualization_operation(self) -> None:
            """Remove the selected operation and replay the remaining pipeline."""
            if getattr(self, "view3d", None) is None:
                return
            operations = self._pipeline_operations()
            index = (
                self._selected_operation_index(operations)
                if operations is not None
                else None
            )
            if index is None:
                self._refresh_visualization_operations()
                self._show_status(
                    "Visualization update failed: stale operation selection"
                )
                return
            try:
                self.view3d.remove_visualization_operation(index)
            except _SLOT_ERRORS as exc:
                self._show_status(f"Visualization update failed: {_error_text(exc)}")
                return
            self._refresh_visualization_operations()
            self._show_status("Visualization operation removed")

        def _edit_visualization_operation(self) -> None:
            """Open the modeless editor prefilled with the selected operation."""
            if getattr(self, "view3d", None) is None:
                return
            operations = self._pipeline_operations()
            index = (
                self._selected_operation_index(operations)
                if operations is not None
                else None
            )
            if index is None or operations is None:
                self._refresh_visualization_operations()
                self._show_status(
                    "Visualization update failed: stale operation selection"
                )
                return
            operation = operations[index]
            fields: list[str] = []
            try:
                if operation.kind in {"contour", "glyph", "threshold"}:
                    fields = self._postprocess_fields(vector=operation.kind == "glyph")
                    if operation.scalars not in fields:
                        fields = [operation.scalars, *fields]
                dialog = VisualizationOperationDialog(
                    operation.kind,
                    fields=fields,
                    operation=operation,
                    parent=self,
                )
            except _SLOT_ERRORS as exc:
                self._show_status(f"Visualization update failed: {_error_text(exc)}")
                return
            # The editor is modeless: capture the edited operation itself so
            # Apply can refuse if the pipeline moved underneath it instead
            # of silently replacing whatever now sits at the index.
            dialog.applied.connect(
                lambda edited, index=index, expected=operation: (
                    self._replace_visualization_operation(index, edited, expected)
                )
            )
            dialog.show()
            self.visualization_operation_dialog = dialog

        def _replace_visualization_operation(
            self,
            index: int,
            operation: VisualizationOperation,
            expected: VisualizationOperation | None = None,
        ) -> None:
            """Replace the selected operation and replay the pipeline."""
            if getattr(self, "view3d", None) is None:
                return
            operations = self._pipeline_operations()
            if (
                operations is None
                or not self._is_operation_index(index, len(operations))
                or _checked_operation(operation) is None
                or (
                    expected is not None
                    and (
                        operations[index] != expected or operation.kind != expected.kind
                    )
                )
            ):
                self._refresh_visualization_operations()
                self._show_status(
                    "Visualization update failed: the pipeline changed while "
                    "editing; reopen the editor"
                )
                return
            try:
                self.view3d.replace_visualization_operation(index, operation)
            except _SLOT_ERRORS as exc:
                self._show_status(f"Visualization update failed: {_error_text(exc)}")
                return
            self._refresh_visualization_operations()
            self._show_status("Visualization operation updated")

        def _move_visualization_operation(self, offset: int) -> None:
            """Move the selected operation one position within the pipeline."""
            if getattr(self, "view3d", None) is None:
                return
            operations = self._pipeline_operations()
            index = (
                self._selected_operation_index(operations)
                if operations is not None
                else None
            )
            if index is None or operations is None or type(offset) is not int:
                self._refresh_visualization_operations()
                self._show_status(
                    "Visualization update failed: stale operation selection"
                )
                return
            target = index + offset
            if not 0 <= target < len(operations):
                return
            try:
                self.view3d.move_visualization_operation(index, target)
            except _SLOT_ERRORS as exc:
                self._show_status(f"Visualization update failed: {_error_text(exc)}")
                return
            self._refresh_visualization_operations()
            failures: list[str] = []
            self._isolated(
                "visualization selection",
                lambda: self.visualization_operations.setCurrentRow(target),
                failures,
            )
            self._show_status("Visualization operation moved")

        def _reset_visualization_pipeline(self) -> None:
            """Clear all derived operations and return to the original dataset."""
            if getattr(self, "view3d", None) is None:
                return
            try:
                self.view3d.reset_visualization()
            except _SLOT_ERRORS as exc:
                self._show_status(f"Visualization reset failed: {_error_text(exc)}")
                return
            self._refresh_visualization_operations()
            self._show_status("Visualization pipeline reset")

        def _mesh_selection_changed(self, selection) -> None:
            """Sync the 3D view, the inspector and the selection state."""
            try:
                kind = selection.kind
                stable_id = selection.stable_id
                name = selection.name
                index = selection.index
            except Exception:  # noqa: BLE001 - malformed selection signal
                return
            if type(kind) is not str or kind not in {"patch", "face", "region"}:
                return
            if stable_id is None and kind == "patch":
                if type(index) is not int or index < 0:
                    return
                stable_id = f"patch:{index}"
            if type(stable_id) is not str:
                return
            try:
                summary = selection_label(parse_selection_id(stable_id))
            except _SLOT_ERRORS:
                return
            try:
                self.application.select(stable_id, kind, name)
            except _SLOT_ERRORS as exc:
                self._show_status(f"Selection failed: {_error_text(exc)}")
                return
            if getattr(self, "view3d", None) is not None:
                try:
                    self.view3d.select(stable_id)
                    summary = self.view3d.selection_summary()
                except _SLOT_ERRORS:
                    pass
            self._show_status(f"Selected: {_clean_display(summary, stable_id)}")

        def _mesh_view_selection_changed(self, stable_id: str) -> None:
            """Route a renderer patch pick through the shared browser selection."""
            try:
                selection = self.mesh_browser.select_stable_id(stable_id)
            except _SLOT_ERRORS as exc:
                self._show_status(f"Selection failed: {_error_text(exc)}")
                return
            if selection is None:
                self._show_status(
                    "Picked mesh object is not in the current catalog: "
                    f"{_clean_display(stable_id)}"
                )
                return
            self._mesh_selection_changed(selection)

        def _refresh_properties(self) -> None:
            """Rebuild the typed inspector for the current selection context."""
            if not hasattr(self, "properties_panel"):
                return
            try:
                properties = self.application.properties()
            except _SLOT_ERRORS:
                properties = ()
            failures: list[str] = []
            self._isolated(
                "properties panel",
                lambda: self.properties_panel.set_properties(properties),
                failures,
            )
            if failures:
                self._show_status(f"Properties unavailable: {'; '.join(failures)}")

        def _setup_changed(self) -> None:
            """Propagate specialized setup edits through the application state."""
            try:
                self.application.set_project_path(
                    self.application.project_path, dirty=True
                )
            except _SLOT_ERRORS as exc:
                self._show_status(f"Setup update failed: {_error_text(exc)}")

        def _refresh_setup_case(self) -> None:
            if hasattr(self, "setup_panel"):
                self.setup_panel.set_case(self.session.case)

        def _apply_property(self, key: str, value: object) -> None:
            """Apply one typed property value and report failures in clear text."""
            try:
                self.application.set_property(key, value)
            except _SLOT_ERRORS as exc:
                self._show_status(f"Property error: {_error_text(exc)}")
            else:
                failures: list[str] = []
                self._isolated("properties", self._refresh_properties, failures)

        def _undo(self) -> None:
            """Revert the most recent reversible edit and report the label."""
            try:
                description = self.application.undo()
            except _SLOT_ERRORS as exc:
                self._show_status(f"Undo failed: {_error_text(exc)}")
            else:
                # The undo already happened; a properties refresh failure
                # must not turn it into a leaked exception.
                failures: list[str] = []
                self._isolated("properties", self._refresh_properties, failures)
                self._show_status(f"Undid: {_clean_display(description)}")

        def _redo(self) -> None:
            """Replay the most recent undone edit and report the label."""
            try:
                description = self.application.redo()
            except _SLOT_ERRORS as exc:
                self._show_status(f"Redo failed: {_error_text(exc)}")
            else:
                failures: list[str] = []
                self._isolated("properties", self._refresh_properties, failures)
                self._show_status(f"Redid: {_clean_display(description)}")

        def _add_dock(
            self, title: str, object_name: str, widget: QWidget, area: Qt.DockWidgetArea
        ) -> QDockWidget:
            dock = QDockWidget(title, self)
            dock.setObjectName(object_name)
            dock.setWidget(widget)
            dock.setAllowedAreas(Qt.DockWidgetArea.AllDockWidgetAreas)
            self.addDockWidget(area, dock)
            self._docks[object_name] = dock
            return dock

        def _state_status_line(self, state_value, iteration, time) -> str:
            try:
                view = session_state_view(state_value)
                marker, label = view.marker, view.label
            except Exception:  # noqa: BLE001 - unknown state still displays
                marker, label = "[ ]", "unknown"
            iteration_text = iteration if type(iteration) is int else "?"
            try:
                time_text = f"{float(time):g}"
            except Exception:  # noqa: BLE001 - unreadable time
                time_text = "?"
            return (
                f"State: {marker} {_clean_display(label, 'unknown')} | "
                f"Iteration: {iteration_text} | Time: {time_text}"
            )

        def _build_status_bar(self) -> None:
            status = QStatusBar(self)
            status.setObjectName("workbench.status_bar")
            try:
                line = self._state_status_line(
                    self.session.state.value,
                    self.session.iteration,
                    self.session.time,
                )
            except Exception:  # noqa: BLE001 - tampered session still opens
                line = "State: [ ] unknown | Iteration: ? | Time: ?"
            status.showMessage(line)
            self.setStatusBar(status)
            self.setup_indicator = QLabel("Setup: not checked", status)
            self.setup_indicator.setObjectName("workbench.status.setup")
            self.setup_indicator.setToolTip(
                "CFDX setup validator status; not a physical qualification"
            )
            self.solver_indicator = QLabel("Solver: no certificate", status)
            self.solver_indicator.setObjectName("workbench.status.solver")
            self.solver_indicator.setToolTip(
                "Verified native CFDX execution + convergence evidence only"
            )
            status.addPermanentWidget(self.setup_indicator)
            status.addPermanentWidget(self.solver_indicator)

        def _theme_tokens(self):
            try:
                return theme_tokens(self._theme)
            except Exception:  # noqa: BLE001 - corrupt theme falls back
                return theme_tokens(DEFAULT_THEME)

        def _status_color(self, status: WorkflowStatus) -> str:
            tokens = self._theme_tokens()
            return {
                WorkflowStatus.COMPLETE: tokens["status.success"],
                WorkflowStatus.WARNING: tokens["status.warning"],
                WorkflowStatus.ERROR: tokens["status.error"],
                WorkflowStatus.NOT_CONFIGURED: tokens["text.muted"],
                WorkflowStatus.CONDITIONAL: tokens["status.info"],
            }.get(status, tokens["text.muted"])

        @staticmethod
        def _status_marker(status: WorkflowStatus) -> str:
            return {
                WorkflowStatus.COMPLETE: "[OK]",
                WorkflowStatus.WARNING: "[!]",
                WorkflowStatus.ERROR: "[X]",
                WorkflowStatus.NOT_CONFIGURED: "[ ]",
                # Conditional means declared but not currently producible; never
                # render it as complete or silently omit the workflow capability.
                WorkflowStatus.CONDITIONAL: "[~]",
            }.get(status, "[ ]")

        def _refresh_workflow(self, state) -> None:
            """Rebuild the workflow tree; keep the previous one on failure.

            Items are built before the tree is cleared, and a failure is
            reported instead of leaking into the constructor or the state
            slot (which would skip the refreshes after it).
            """
            if not hasattr(self, "workflow_tree"):
                return
            try:
                roots = []
                for step in workflow_children(state.workflow, None):
                    root = QTreeWidgetItem(
                        [f"{step.label}  {self._status_marker(step.status)}"]
                    )
                    root.setData(0, Qt.ItemDataRole.UserRole, step.id)
                    root.setData(0, Qt.ItemDataRole.UserRole + 1, step.kind)
                    root.setToolTip(
                        0,
                        step.message or getattr(step.status, "value", "unknown"),
                    )
                    root.setForeground(
                        0, QBrush(QColor(self._status_color(step.status)))
                    )
                    root_font = root.font(0)
                    root_font.setBold(True)
                    root.setFont(0, root_font)
                    for child in workflow_children(state.workflow, step.id):
                        item = QTreeWidgetItem(
                            [f"{child.label}  {self._status_marker(child.status)}"]
                        )
                        item.setData(0, Qt.ItemDataRole.UserRole, child.id)
                        item.setData(0, Qt.ItemDataRole.UserRole + 1, child.kind)
                        item.setToolTip(
                            0,
                            child.message or getattr(child.status, "value", "unknown"),
                        )
                        item.setForeground(
                            0, QBrush(QColor(self._status_color(child.status)))
                        )
                        root.addChild(item)
                    roots.append(root)
            except Exception as exc:  # noqa: BLE001 - isolate the surface
                self._show_status(f"Workflow unavailable: {_error_text(exc)}")
                return
            failures: list[str] = []
            self._isolated(
                "workflow tree", lambda: self.workflow_tree.clear(), failures
            )
            for root in roots:
                if self._isolated(
                    "workflow tree",
                    lambda root=root: self.workflow_tree.addTopLevelItem(root),
                    failures,
                ):
                    # Qt applies expansion only after the item belongs to a tree.
                    self._isolated(
                        "workflow tree",
                        lambda root=root: root.setExpanded(True),
                        failures,
                    )

        def _refresh_operations_overview(self, state) -> None:
            """Project, run and mesh provenance from the shared application."""
            if not hasattr(self, "overview_panel"):
                return
            try:
                run_center = getattr(self.application, "run_center", None)
                run = run_center.state if run_center else None
                self.overview_panel.update_state(
                    state,
                    run=run,
                    mesh_catalog_loaded=getattr(self.application, "mesh_catalog", None)
                    is not None,
                )
            except Exception:  # noqa: BLE001 - isolate the overview surface
                # The overview model is stricter than the layers feeding
                # it (a loaded case may carry a blank name, which the
                # application accepts and the overview rejects), and the
                # panel validates before mutating, so the previous
                # snapshot and indicators stay consistent.  Reporting
                # must not become the failure, and the rejected text is
                # never echoed: a fixed message only.  Letting this
                # escape would abort the constructor and skip the
                # workflow/properties/action refreshes after the state
                # slot on every publish.
                self._show_status(
                    "Operations overview unavailable for the current "
                    "state; previous snapshot kept"
                )
                return
            snapshot = getattr(self.overview_panel, "snapshot", None)
            if snapshot is None or not hasattr(self, "setup_indicator"):
                return
            check_labels = {
                "passed": "Setup: checked",
                "warnings": "Setup: warnings",
                "errors": "Setup: errors",
                "stale": "Setup: outdated",
                "not_checked": "Setup: unchecked",
            }
            solver_labels = {
                "converged": "Solver: converged",
                "not_converged": "Solver: not converged",
                "missing_or_unverified": "Solver: unverified",
            }
            if (
                getattr(snapshot, "check_state", None) not in check_labels
                or getattr(snapshot, "solver_evidence", None) not in solver_labels
            ):
                return
            failures: list[str] = []
            self._isolated(
                "setup indicator",
                lambda: self.setup_indicator.setText(
                    check_labels[snapshot.check_state]
                ),
                failures,
            )
            self._isolated(
                "solver indicator",
                lambda: self.solver_indicator.setText(
                    solver_labels[snapshot.solver_evidence]
                ),
                failures,
            )
            tokens = self._theme_tokens()
            check_color = {
                "passed": tokens["status.success"],
                "warnings": tokens["status.warning"],
                "errors": tokens["status.error"],
                "stale": tokens["status.warning"],
                "not_checked": tokens["text.muted"],
            }[snapshot.check_state]
            solver_color = (
                tokens["status.success"]
                if snapshot.solver_evidence == "converged"
                else tokens["status.error"]
                if snapshot.solver_evidence == "not_converged"
                else tokens["text.muted"]
            )
            self._isolated(
                "setup indicator",
                lambda: self.setup_indicator.setStyleSheet(
                    f"color: {check_color}; padding: 0 8px;"
                ),
                failures,
            )
            self._isolated(
                "solver indicator",
                lambda: self.solver_indicator.setStyleSheet(
                    f"color: {solver_color}; padding: 0 8px;"
                ),
                failures,
            )

        def _state_changed(self, event) -> None:
            try:
                state = event.state
            except Exception as exc:  # noqa: BLE001 - malformed event
                self._show_status(f"State update failed: {_error_text(exc)}")
                return
            self._application_state = state
            failures: list[str] = []
            self._isolated(
                "operations overview",
                lambda: self._refresh_operations_overview(state),
                failures,
            )
            self._isolated("workflow", lambda: self._refresh_workflow(state), failures)
            try:
                line = self._state_status_line(
                    state.simulation_state.value,
                    state.execution.iteration,
                    state.execution.time,
                )
            except Exception:  # noqa: BLE001 - unreadable state fields
                line = "State: [ ] unknown | Iteration: ? | Time: ?"
            self._show_status(line)
            self._isolated("properties", self._refresh_properties, failures)
            diagnostics_message = None
            if hasattr(self, "setup_panel"):
                try:
                    self.setup_panel.set_diagnostics(state.diagnostics)
                except _SLOT_ERRORS as exc:
                    # The application/workflow layer accepts diagnostics in
                    # looser forms than the setup panel (mapping entries,
                    # unknown-path entries kept in state, "critical"
                    # severity) and commits them before publishing.  The
                    # panel requires severity/code/message/path attributes
                    # and validates before mutating, so its previous
                    # feedback stays on screen; report the rejection here
                    # instead of escaping the slot on every publish and
                    # skipping the action-availability refresh below.
                    diagnostics_message = (
                        f"Diagnostics not displayed in setup panel: {_error_text(exc)}"
                    )
            self._isolated(
                "action availability", self._refresh_action_availability, failures
            )
            if diagnostics_message is not None:
                self._show_status(diagnostics_message)
            elif failures:
                self._show_status(f"State refresh incomplete: {'; '.join(failures)}")

        def _selection_changed(self) -> None:
            try:
                items = self.workflow_tree.selectedItems()
                if not items:
                    return
                item = items[0]
                stable_id = item.data(0, Qt.ItemDataRole.UserRole)
                kind = item.data(0, Qt.ItemDataRole.UserRole + 1)
                label = item.text(0).rsplit("  [", 1)[0]
            except Exception as exc:  # noqa: BLE001 - unreadable selection
                self._show_status(f"Selection failed: {_error_text(exc)}")
                return
            if type(stable_id) is not str or type(kind) is not str:
                self._show_status("Selection failed: invalid workflow selection")
                return
            try:
                self.application.select(stable_id, kind, label)
            except _SLOT_ERRORS as exc:
                self._show_status(f"Selection failed: {_error_text(exc)}")

        def _selection_state_changed(self, event) -> None:
            """Keep the typed inspector in sync with the selection context."""
            self._refresh_properties()

        def _restore_layout(self) -> None:
            """Restore saved geometry/dock state, ignoring corrupt prefs.

            Each key is restored independently: a corrupted ``geometry``
            must neither block a valid ``dock_state`` nor abort the
            constructor (workspace selection and event subscriptions run
            after this).  A value that is not a layout blob is removed so
            it is not retried on every start; the default size/layout
            already in place is kept for that key.
            """
            ignored = False
            for key, restore in (
                ("geometry", self.restoreGeometry),
                ("dock_state", self.restoreState),
            ):
                try:
                    value = self._settings.value(key)
                except Exception:  # noqa: BLE001 - unreadable preference
                    ignored = True
                    continue
                if value is None:
                    continue
                blob = _layout_blob(value)
                if blob is None:
                    # An empty blob is just "nothing saved"; anything
                    # else non-blob is corruption worth clearing.  Avoid
                    # truthiness on arbitrary stored types.
                    if not (
                        type(value) in (QByteArray, bytes, bytearray)
                        and len(value) == 0
                    ):
                        failures: list[str] = []
                        self._isolated(
                            "saved layout",
                            lambda key=key: self._settings.remove(key),
                            failures,
                        )
                        ignored = True
                    continue
                try:
                    restore(blob)
                except _SLOT_ERRORS:
                    failures = []
                    self._isolated(
                        "saved layout",
                        lambda key=key: self._settings.remove(key),
                        failures,
                    )
                    ignored = True
            if ignored:
                self._show_status("Ignored invalid saved panel layout; using defaults")

        def closeEvent(self, event) -> None:
            if self._simulation_active():
                # The solver runs in its own process group/session with
                # daemon monitor threads and no exit hook, so closing
                # without stopping it would orphan it (paused: stopped
                # forever). Ask first, like the legacy GUI, and before
                # the unsaved-changes prompt: Save is refused while a
                # simulation runs, so prompting first would trap the
                # close on Save and orphan the solver on Discard.
                choice = QMessageBox.question(
                    self,
                    "Solver still running",
                    "The solver is still running. Stop it before closing?",
                    QMessageBox.StandardButton.Yes | QMessageBox.StandardButton.No,
                    QMessageBox.StandardButton.Yes,
                )
                if choice != QMessageBox.StandardButton.Yes:
                    event.ignore()
                    return
                self._stop()
                if self._simulation_active():
                    # The stop failed (reported by _stop) or did not
                    # take effect; keep the window open rather than
                    # orphan a solver nobody can stop from the GUI.
                    event.ignore()
                    return
            if not self._confirm_discard_changes():
                event.ignore()
                return
            # Cleanup is best-effort: an unsubscribe or settings failure
            # must not trap the window open after the user confirmed.
            failures: list[str] = []
            for event_type, callback in getattr(self, "_event_subscriptions", ()):
                self._isolated(
                    "event subscription",
                    lambda event_type=event_type, callback=callback: (
                        self.application.events.unsubscribe(event_type, callback)
                    ),
                    failures,
                )
            settings = getattr(self, "_settings", None)
            if settings is not None:
                for key, value in (
                    ("geometry", lambda: self.saveGeometry()),
                    ("dock_state", lambda: self.saveState()),
                    ("workspace", lambda: self._workspace),
                ):
                    self._isolated(
                        "saved layout",
                        lambda key=key, value=value: settings.setValue(key, value()),
                        failures,
                    )
            # Closing the parent does not dispatch closeEvent to a hidden
            # renderer. Release its Qt/VTK resources before application exit,
            # even when the viewport is still on the placeholder.
            renderer = self.findChild(PyVistaQtView, "workbench.renderer")
            if renderer is not None:
                self._isolated("3D renderer", renderer.close, failures)
            super().closeEvent(event)

else:

    class CFDXWorkbenchWindow:
        """Clear failure when optional GUI dependencies are unavailable."""

        def __init__(self, *args, **kwargs) -> None:
            raise RuntimeError("PySide6 is required for the CFDX GUI")
