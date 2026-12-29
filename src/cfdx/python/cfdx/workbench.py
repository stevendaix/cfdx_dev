"""Dockable CFDX Workbench composition root.

Domain actions remain owned by the application/session layer; Qt wires those
contracts to the optional mesh and result renderer adapters.
"""

from __future__ import annotations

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
            if kind not in {"contour", "glyph", "slice", "clip", "threshold"}:
                raise ValueError(f"unsupported visualization operation: {kind!r}")
            if fields is None:
                field_names: list[str] = []
            elif isinstance(fields, (str, bytes)):
                raise ValueError("fields must be a sequence of field names")
            else:
                field_names = []
                for field in fields:
                    if not isinstance(field, str) or not field.strip():
                        raise ValueError("fields must be non-empty field names")
                    if field not in field_names:
                        field_names.append(field)
            if operation is not None:
                if not isinstance(operation, VisualizationOperation):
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
                return tuple(custom)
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
            except ValueError as exc:
                self.error_label.setText(str(exc))
                return
            self.error_label.clear()
            self.applied.emit(operation)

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
            if (
                application is not None
                and session is not None
                and application.session is not session
            ):
                raise ValueError("session does not belong to the supplied application")
            super().__init__()
            self.application = application or Application(session or CFDXSession())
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
            self.setWindowTitle(f"CFDX Workbench — {self.session.case.name}")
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
            selected = str(self._settings.value("appearance/theme", DEFAULT_THEME))
            self._apply_theme(
                selected if selected in THEME_LABELS else DEFAULT_THEME, persist=False
            )
            self._restore_layout()
            self._set_workspace(str(self._settings.value("workspace", "setup")))
            # Subscribe only once every widget the handlers touch exists:
            # an event delivered mid-build would hit half-built panels, and
            # a failed build must not leak subscriptions on the application.
            self._application_state = self.application.state
            self._refresh_workflow(self._application_state)
            self._refresh_action_availability()
            self._refresh_operations_overview(self._application_state)
            for event_type, callback in self._event_subscriptions:
                self.application.events.subscribe(event_type, callback)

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
            tokens = theme_tokens(theme)
            apply_workbench_theme(self, theme)
            self._theme = theme
            self.theme_switcher.setText(f"Theme: {THEME_LABELS[theme]}")
            for key, action in self.theme_actions.items():
                action.setChecked(key == theme)
            if persist:
                self._settings.setValue("appearance/theme", theme)
            # Secondary surfaces are isolated from each other: the shell
            # theme above is already applied (and persisted), so a panel
            # whose plot styling raises must neither propagate out of the
            # theme slot -- in the constructor that would stop the window
            # opening at all -- nor leave the later panels and the
            # workflow refresh on the old theme.  Failures are collected
            # and reported once, after every surface was attempted.
            failures: list[str] = []
            view3d = getattr(self, "view3d", None)
            if view3d is not None:
                try:
                    view3d.set_workbench_background(tokens["surface.canvas"])
                except Exception as exc:  # noqa: BLE001 - isolate the surface
                    failures.append(f"3D view ({exc})")
            for panel_name, label in (
                ("run_panel", "run panel"),
                ("probes_panel", "probes panel"),
                ("overview_panel", "overview panel"),
            ):
                panel = getattr(self, panel_name, None)
                if panel is None:
                    continue
                try:
                    panel.apply_theme(theme)
                except Exception as exc:  # noqa: BLE001 - isolate the panel
                    failures.append(f"{label} ({exc})")
            if hasattr(self, "workflow_tree") and hasattr(self, "_application_state"):
                self._refresh_workflow(self._application_state)
                self._refresh_operations_overview(self._application_state)
            if failures:
                # Reporting a failed panel must never become the failure:
                # stay defensive about the status bar, as in
                # _restore_layout.
                status_bar = self.statusBar()
                if status_bar is not None:
                    status_bar.showMessage(
                        "Theme applied, but some panels could not be "
                        f"updated: {'; '.join(failures)}"
                    )

        def _reset_layout(self) -> None:
            """Restore initial dock geometry without discarding the case or theme."""
            self.restoreState(self._default_dock_state)
            self.resize(1440, 900)
            self._set_workspace("setup")
            self._settings.remove("geometry")
            self._settings.remove("dock_state")
            self.statusBar().showMessage("Panel layout reset to defaults")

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
                results.clear()
                needle = text.casefold().strip()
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
                action.trigger()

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
            if application is None or not getattr(application, "dirty", False):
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
            if choice == QMessageBox.StandardButton.Cancel:
                return False
            if choice == QMessageBox.StandardButton.Save:
                # A cancelled save dialog or a failed save keeps the case
                # dirty; abort rather than discard the edits anyway.
                return self._save_case() and not application.dirty
            return True

        def _new_project(self) -> None:
            if not self._confirm_discard_changes():
                return
            try:
                self.application.new_project()
            except RuntimeError as exc:
                # e.g. a simulation is still running: nothing was replaced,
                # so keep showing the current project.
                self.statusBar().showMessage(f"New project failed: {exc}")
                return
            self.session = self.application.session
            self._refresh_setup_case()
            # Reset all view-specific context, rather than painting the last
            # project's patches or fields over a newly created case.
            self.case_file_panel.clear()
            self.mesh_browser.clear()
            # The volume-tile source follows the loaded mesh (Open Mesh
            # sets it); a new empty project must not keep pointing at
            # the previous project's mesh file.
            self.industrial_tools.volume_file.setText("")
            if self.view3d is not None:
                self.view3d.clear()
                self.viewport_stack.setCurrentWidget(self.viewport_placeholder)
            self._refresh_action_availability()
            self._refresh_operations_overview(self.application.state)
            self._refresh_visualization_operations()
            self._refresh_properties()
            self.setWindowTitle(f"CFDX Workbench — {self.session.case.name}")

        def _open_case(self) -> None:
            path, _ = QFileDialog.getOpenFileName(
                self, "Open CFDX File", "", "CFDX/HDF5 files (*.cfdx.h5 *.h5)"
            )
            if path:
                self._open_case_path(path)

        def _recent_project_paths(self) -> tuple[str, ...]:
            return normalize_recent_projects(
                self._settings.value("recent/projects", [])
            )

        def _remember_project(self, path: str | Path) -> None:
            recent = remember_recent_project(
                path, self._settings.value("recent/projects", [])
            )
            self._settings.setValue("recent/projects", list(recent))

        def _simulation_active(self) -> bool:
            """True while a solver run is running or paused."""
            state = getattr(self, "_application_state", None)
            value = getattr(getattr(state, "simulation_state", None), "value", None)
            return value in ("RUNNING", "PAUSED")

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
                    self.statusBar().showMessage(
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
                self._remember_project(path)
                self.session = self.application.session
                self._refresh_setup_case()
                self.setWindowTitle(f"CFDX Workbench — {self.session.case.name}")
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
                    self.statusBar().showMessage(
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
                    self.statusBar().showMessage(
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
                    self.statusBar().showMessage(
                        f"CFDX project opened: {summary.path.name} · "
                        "no embedded mesh topology"
                    )
            except (KeyError, OSError, RuntimeError, TypeError, ValueError) as exc:
                if project_opened:
                    # The project switch already happened; saying "Open
                    # failed" while the new case is active (and the old mesh
                    # still on screen) would misrepresent the state.
                    if not catalog_displayed:
                        self.mesh_browser.clear()
                        # load_mesh stores the catalog on the application
                        # before the browser displays it; if displaying
                        # (or loading) failed, no panel shows that mesh,
                        # so the application must not keep it either.
                        if getattr(self.application, "mesh_catalog", None) is not None:
                            self.application.clear_mesh_catalog()
                    # Otherwise the catalog is loaded and browsable and
                    # only the 3D preview failed: keep browser, catalog
                    # and volume source, like _open_mesh does.
                    if not volume_source_current:
                        self.industrial_tools.volume_file.setText("")
                    if self.view3d is not None:
                        self.view3d.clear()
                        self.viewport_stack.setCurrentWidget(self.viewport_placeholder)
                    self._refresh_action_availability()
                    self.statusBar().showMessage(
                        f"Project opened, but mesh preview failed: {exc}"
                    )
                else:
                    self.statusBar().showMessage(f"Open failed: {exc}")
            finally:
                if project_opened:
                    self._refresh_visualization_operations()

        def _export_native_boundary_case(self) -> None:
            """Explicit native bridge. Never silently rewrite the editor case."""
            from .native_boundary_bridge import write_native_boundary_case

            project = self.application.project_path
            if not project:
                self.statusBar().showMessage("Save/open a native CFDX case first")
                return
            target, _ = QFileDialog.getSaveFileName(
                self,
                "Export separate native solver case",
                "exported.native.cfdx.h5",
                "Native CFDX Case (*.cfdx.h5)",
            )
            if not target:
                return
            try:
                result = write_native_boundary_case(
                    project, target, self.session.case.boundaries
                )
            except (ValueError, OSError, KeyError, TypeError) as exc:
                self.statusBar().showMessage(f"Native BC export rejected: {exc}")
            else:
                self.statusBar().showMessage(
                    f"Native boundary case exported: {result}; select it explicitly for a solver run"
                )

        def _show_volume_partition(
            self, source: str, start: int, count: int, field: str | None
        ) -> None:
            if self.view3d is None:
                self.statusBar().showMessage("3D backend unavailable (VTK/Qt required)")
                return
            try:
                self.view3d.load_progressive_volume(
                    source, start_cell=start, count=count, field=field
                )
            except (ValueError, OSError, RuntimeError) as exc:
                self.statusBar().showMessage(f"Volume tile refused: {exc}")
            else:
                self.statusBar().showMessage(
                    f"Reading actual CFDX volume tile {start}-{start + count - 1}"
                )

        def _show_simulation_difference(
            self, left: str, right: str, field: str
        ) -> None:
            if self.view3d is None:
                self.statusBar().showMessage("3D backend unavailable")
                return
            try:
                self.view3d.show_simulation_difference(left, right, field)
            except (OSError, ValueError, RuntimeError, KeyError, ImportError) as exc:
                self.statusBar().showMessage(f"3D comparison rejected: {exc}")
            else:
                self.statusBar().showMessage(
                    f"Displaying signed difference for {field}"
                )

        def _save_case(self) -> bool:
            """Save the case; return True only when it is actually saved."""
            if self._simulation_active():
                # The Save capability is idle-only, but the
                # unsaved-changes prompt and closeEvent call this
                # directly; never write the case under a running solver.
                self.statusBar().showMessage(
                    "Save failed: cannot save while a simulation is running"
                )
                return False
            path = (
                Path(self.application.project_path)
                if self.application.project_path
                else None
            )
            if path is None:
                selected, _ = QFileDialog.getSaveFileName(
                    self,
                    "Save CFDX Case",
                    f"{self.session.case.name}.cfdx.h5",
                    "CFDX Case (*.cfdx.h5)",
                )
                if not selected:
                    return False
                path = Path(selected)
            try:
                self.application.save_project(path)
                self._remember_project(path)
                if self.application.restart_dat is not None:
                    self.statusBar().showMessage(
                        f"Case and restart checkpoint saved: {path.name}"
                    )
                else:
                    self.statusBar().showMessage(f"Case saved: {path.name}")
            except (OSError, RuntimeError, ValueError) as exc:
                self.statusBar().showMessage(f"Save failed: {exc}")
                return False
            return True

        def _check_case(self) -> None:
            try:
                state = self.application.validate_case()
                if state.diagnostics:
                    self.statusBar().showMessage(
                        f"Validation: {len(state.diagnostics)} diagnostic(s)"
                    )
                else:
                    self.statusBar().showMessage("Validation: case is valid")
            except (OSError, RuntimeError, TypeError, ValueError) as exc:
                self.statusBar().showMessage(f"Validation failed: {exc}")

        def _run(self) -> None:
            try:
                self.application.run()
            except (OSError, RuntimeError, ValueError) as exc:
                self.statusBar().showMessage(f"Run failed: {exc}")

        def _stop(self) -> None:
            try:
                self.application.stop()
            except (RuntimeError, ValueError) as exc:
                self.statusBar().showMessage(f"Stop failed: {exc}")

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
                    lambda error: self.statusBar().showMessage(
                        f"Surface preview unavailable: {error}"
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

        def _show_cell_hotspot_frame(self, trace, frame, metric: str) -> None:
            """Keep spatial evidence tied to its actual source mesh."""
            if self.view3d is None:
                return
            try:
                self.view3d.show_cell_hotspots(trace, frame, metric)
                self._show_viewport()
                self.statusBar().showMessage(
                    f"Cell hotspots: accepted iteration {frame.iteration}, "
                    f"{len(frame.cells)} sampled cells (not a full-cell heatmap)"
                )
            except (RuntimeError, ValueError, OSError) as exc:
                # The rejected frame is not displayed; the previous overlay
                # must not remain as if it described the current trace.
                self.view3d.clear_cell_hotspots()
                self.statusBar().showMessage(f"Hotspot overlay unavailable: {exc}")

        def _show_full_cell_map(self, payload) -> None:
            if self.view3d is None:
                return
            try:
                self.view3d.show_full_cell_map(payload)
                self._show_viewport()
                self.statusBar().showMessage(
                    f"Full per-cell diagnostics: accepted iteration {payload['iteration']} (not qualification)"
                )
            except (OSError, RuntimeError, ValueError, KeyError) as exc:
                self.view3d.clear_full_cell_map()
                self.statusBar().showMessage(f"Full cell map rejected: {exc}")

        def _show_cell_hotspot(self, trace, cell) -> None:
            if self.view3d is None:
                return
            try:
                self.view3d.highlight_cell_hotspot(trace, cell)
                self._show_viewport()
                self.statusBar().showMessage(
                    f"CFDX cell {cell.cell_id}: momentum / RHS={cell.momentum_scaled:.5g}, "
                    f"|mass defect|={cell.mass_imbalance_abs:.5g}, "
                    f"non-decrease streak={cell.nondecrease_streak}"
                )
            except (RuntimeError, ValueError, OSError) as exc:
                self.view3d.clear_cell_hotspot_selection()
                self.statusBar().showMessage(f"Cannot locate cell: {exc}")

        def _clear_cell_hotspot_overlay(self) -> None:
            if self.view3d is not None:
                self.view3d.clear_cell_hotspots()

        def _clear_full_cell_map(self) -> None:
            if self.view3d is not None:
                self.view3d.clear_full_cell_map()

        def _clear_cell_hotspot_selection(self) -> None:
            if self.view3d is not None:
                self.view3d.clear_cell_hotspot_selection()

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
            except (OSError, RuntimeError, ValueError) as exc:
                self.statusBar().showMessage(f"Results error: {exc}")

        def _on_volume_partition_ready(self, message: str) -> None:
            self.industrial_tools.volume_note.setText(message)
            self._on_progressive_preview_ready(message)

        def _on_volume_partition_failed(self, error: str) -> None:
            message = f"Volume tile refused: {error}"
            self.industrial_tools.volume_note.setText(message)
            self.statusBar().showMessage(message)

        def _on_progressive_preview_ready(self, message: str) -> None:
            if self.view3d is not None:
                self._show_viewport()
            self.statusBar().showMessage(message)

        def _open_mesh(self) -> None:
            path, _ = QFileDialog.getOpenFileName(
                self, "Open CFDX Mesh", "", "CFDX/HDF5 mesh (*.h5);;All files (*)"
            )
            if not path:
                return
            preview_attempted = False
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
                    if self.view3d is not None:
                        self.view3d.load_progressive_surface(path, summary=summary)
                    self._refresh_operations_overview(self.application.state)
                    self.statusBar().showMessage(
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
                self.statusBar().showMessage(f"Mesh loaded: {path}")
            except (KeyError, OSError, RuntimeError, TypeError, ValueError) as exc:
                if preview_attempted and self.view3d is not None:
                    # The catalog and browser already describe the new mesh;
                    # the previous scene must not remain as if it were it.
                    self.view3d.clear()
                    self.viewport_stack.setCurrentWidget(self.viewport_placeholder)
                    self.statusBar().showMessage(
                        f"Mesh catalog loaded, but 3D preview failed: {exc}"
                    )
                else:
                    self.statusBar().showMessage(f"Mesh error: {exc}")
            finally:
                # Loading or clearing the mesh resets the renderer pipeline;
                # the operation list must not keep showing the old one.
                self._refresh_visualization_operations()
                self._refresh_action_availability()

        def _open_dat(self, *, use_for_restart: bool) -> None:
            if self.application.project_path is None:
                self.statusBar().showMessage(
                    "Save or open a CFDX case before loading a DAT file"
                )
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
                self.statusBar().showMessage(
                    f"DAT loaded: {Path(path).name} | iteration={loaded.iteration} | "
                    f"time={loaded.time:g} | fields={len(fields or loaded.fields)}"
                    + (" | restart enabled" if use_for_restart else "")
                    + viewport_note
                )
            except (KeyError, OSError, RuntimeError, TypeError, ValueError) as exc:
                if dat_loaded:
                    # The DAT is loaded (and armed as restart when asked);
                    # only the viewport failed. Reporting a plain DAT error
                    # would hide that the restart state already changed. The
                    # renderer raises TypeError for non-internal cell_faces /
                    # cell_offsets datasets, which preview_supported does not
                    # require, so that failure must be reported here too.
                    if viewport_attempted and self.view3d is not None:
                        # Do not leave the previous dataset on screen as if
                        # it were the DAT that just loaded.
                        self.view3d.clear()
                        self.viewport_stack.setCurrentWidget(self.viewport_placeholder)
                    restart_note = " (restart enabled)" if use_for_restart else ""
                    self.statusBar().showMessage(
                        f"DAT loaded{restart_note}, but viewport failed: {exc}"
                    )
                else:
                    self.statusBar().showMessage(f"DAT error: {exc}")
            finally:
                if dat_loaded:
                    self._refresh_visualization_operations()
                    self._refresh_action_availability()
                    self._refresh_operations_overview(self.application.state)

        def _results_changed(self, event) -> None:
            # Record the new state first: capability availability, the
            # selected field and the operation list must follow it even
            # when there is no complete frame to render.
            self._application_state = event.state
            self._refresh_operations_overview(event.state)
            result = event.state.results.selected_frame
            try:
                if self.view3d is not None and result is not None and result.complete:
                    self.view3d.load(result.path)
                    if event.state.results.selected_field:
                        self.view3d.set_field(event.state.results.selected_field)
                    self._show_viewport()
            except (OSError, RuntimeError, ValueError, KeyError) as exc:
                self.statusBar().showMessage(f"Renderer error: {exc}")
            finally:
                self._refresh_action_availability()
                self._refresh_visualization_operations()

        def _show_viewport(self) -> None:
            """Reveal the renderer after a dataset has loaded successfully."""
            if self.view3d is not None:
                self.viewport_stack.setCurrentWidget(self.view3d)

        def _capability_context(self) -> CapabilityContext:
            """Snapshot the facts capability availability is computed from."""
            state = self._application_state
            view3d = getattr(self, "view3d", None)
            has_renderer = view3d is not None
            has_frame = state.results.selected_frame is not None
            if view3d is None:
                has_dataset = False
            else:
                has_dataset = (
                    view3d._dat_dataset is not None
                    or view3d._current_result is not None
                )
            simulation_active = self._simulation_active()
            return CapabilityContext(
                renderer_ready=has_renderer,
                dataset_loaded=has_frame or has_dataset,
                simulation_active=simulation_active,
                undo_available=self.application.can_undo(),
                redo_available=self.application.can_redo(),
            )

        def _refresh_action_availability(self) -> None:
            """Compute every registered action's availability from the registry."""
            context = self._capability_context()
            for capability_id, action in self._capability_actions.items():
                status = evaluate_capability(capability_id, context)
                action.setEnabled(status.available)
                action.setStatusTip(status.tip)

        def _postprocess_fields(self, *, vector: bool) -> list[str]:
            """Return fields compatible with the requested visualization operation."""
            if self.view3d is None:
                return []
            dataset = self.view3d._dataset()
            names: set[str] = set()
            for attributes in (dataset.point_data, dataset.cell_data):
                for name in attributes:
                    values = attributes[name]
                    shape = getattr(values, "shape", ())
                    is_vector = len(shape) == 2 and shape[1] == 3
                    # Do not offer multi-component arrays as scalar
                    # thresholds; PyVista requires explicit components there.
                    is_scalar = len(shape) <= 1 or (len(shape) == 2 and shape[1] == 1)
                    if is_vector if vector else is_scalar:
                        names.add(str(name))
            return sorted(names, key=str.casefold)

        def _postprocess(self, mode: str) -> None:
            """Open the modeless editor for a new visualization operation."""
            if getattr(self, "view3d", None) is None:
                return
            fields: list[str] = []
            try:
                if mode in {"contour", "glyph", "threshold"}:
                    fields = self._postprocess_fields(vector=mode == "glyph")
                    if not fields:
                        kind = "vector" if mode == "glyph" else "scalar"
                        self.statusBar().showMessage(
                            f"No compatible {kind} fields are available for {mode.title()}"
                        )
                        return
                dialog = VisualizationOperationDialog(mode, fields=fields, parent=self)
            except (KeyError, RuntimeError, ValueError) as exc:
                self.statusBar().showMessage(f"Post-processing error: {exc}")
                return
            selected = self._application_state.results.selected_field
            if mode in {"contour", "glyph", "threshold"} and selected in fields:
                dialog.field_combo.setCurrentText(selected)
            dialog.applied.connect(
                lambda operation: self._apply_visualization_operation(mode, operation)
            )
            dialog.show()
            self.visualization_operation_dialog = dialog

        def _apply_visualization_operation(
            self, mode: str, operation: VisualizationOperation
        ) -> None:
            """Apply one built operation and report the outcome in clear text."""
            if getattr(self, "view3d", None) is None:
                return
            if (
                not isinstance(operation, VisualizationOperation)
                or operation.kind != mode
            ):
                self.statusBar().showMessage(
                    f"Post-processing error: operation does not match {mode!r}"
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
                    raise ValueError(f"unsupported visualization operation: {mode}")
            except (KeyError, RuntimeError, TypeError, ValueError) as exc:
                self.statusBar().showMessage(f"Post-processing error: {exc}")
                return
            self._refresh_visualization_operations()
            self.statusBar().showMessage(f"Post-processing: {operation.kind}")

        def _visualization_operation_selection_changed(self, row: int) -> None:
            view3d = getattr(self, "view3d", None)
            count = self.visualization_operations.count()
            has_selection = 0 <= row < count and view3d is not None
            self.remove_visualization_operation_button.setEnabled(has_selection)
            self.edit_visualization_button.setEnabled(has_selection)
            self.move_up_visualization_button.setEnabled(has_selection and row > 0)
            self.move_down_visualization_button.setEnabled(
                has_selection and row < count - 1
            )

        def _refresh_visualization_operations(self) -> None:
            """Reflect the renderer pipeline in the Workbench operation list."""
            if not hasattr(self, "visualization_operations"):
                return
            selected_row = self.visualization_operations.currentRow()
            self.visualization_operations.clear()
            view3d = getattr(self, "view3d", None)
            operations = (
                view3d._visualization_pipeline.operations if view3d is not None else ()
            )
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
                self.visualization_operations.addItem(item)
            self.remove_visualization_operation_button.setEnabled(False)
            self.edit_visualization_button.setEnabled(False)
            self.move_up_visualization_button.setEnabled(False)
            self.move_down_visualization_button.setEnabled(False)
            self.reset_visualization_button.setEnabled(bool(operations))
            if operations and selected_row >= 0:
                # Keep the user's place across refreshes (results events,
                # mesh loads); the selection handler re-enables the buttons.
                self.visualization_operations.setCurrentRow(
                    min(selected_row, len(operations) - 1)
                )

        @staticmethod
        def _is_operation_index(index: object, count: int) -> bool:
            return (
                isinstance(index, int)
                and not isinstance(index, bool)
                and 0 <= index < count
            )

        def _remove_visualization_operation(self) -> None:
            """Remove the selected operation and replay the remaining pipeline."""
            if self.view3d is None:
                return
            item = self.visualization_operations.currentItem()
            if item is None:
                return
            index = item.data(Qt.ItemDataRole.UserRole)
            if not self._is_operation_index(
                index, len(self.view3d._visualization_pipeline.operations)
            ):
                self._refresh_visualization_operations()
                self.statusBar().showMessage(
                    "Visualization update failed: stale operation selection"
                )
                return
            try:
                self.view3d.remove_visualization_operation(index)
            except (IndexError, RuntimeError, TypeError, ValueError) as exc:
                self.statusBar().showMessage(f"Visualization update failed: {exc}")
                return
            self._refresh_visualization_operations()
            self.statusBar().showMessage("Visualization operation removed")

        def _edit_visualization_operation(self) -> None:
            """Open the modeless editor prefilled with the selected operation."""
            if self.view3d is None:
                return
            item = self.visualization_operations.currentItem()
            if item is None:
                return
            index = item.data(Qt.ItemDataRole.UserRole)
            operations = self.view3d._visualization_pipeline.operations
            if not self._is_operation_index(index, len(operations)):
                self._refresh_visualization_operations()
                self.statusBar().showMessage(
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
            except (KeyError, RuntimeError, ValueError) as exc:
                self.statusBar().showMessage(f"Visualization update failed: {exc}")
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
            if self.view3d is None:
                return
            operations = self.view3d._visualization_pipeline.operations
            if not self._is_operation_index(index, len(operations)) or (
                expected is not None and operations[index] != expected
            ):
                self._refresh_visualization_operations()
                self.statusBar().showMessage(
                    "Visualization update failed: the pipeline changed while "
                    "editing; reopen the editor"
                )
                return
            try:
                self.view3d.replace_visualization_operation(index, operation)
            except (IndexError, KeyError, RuntimeError, TypeError, ValueError) as exc:
                self.statusBar().showMessage(f"Visualization update failed: {exc}")
                return
            self._refresh_visualization_operations()
            self.statusBar().showMessage("Visualization operation updated")

        def _move_visualization_operation(self, offset: int) -> None:
            """Move the selected operation one position within the pipeline."""
            if self.view3d is None:
                return
            item = self.visualization_operations.currentItem()
            if item is None:
                return
            index = item.data(Qt.ItemDataRole.UserRole)
            operations = self.view3d._visualization_pipeline.operations
            if (
                not self._is_operation_index(index, len(operations))
                or not isinstance(offset, int)
                or isinstance(offset, bool)
            ):
                self._refresh_visualization_operations()
                self.statusBar().showMessage(
                    "Visualization update failed: stale operation selection"
                )
                return
            target = index + offset
            if not 0 <= target < len(operations):
                return
            try:
                self.view3d.move_visualization_operation(index, target)
            except (IndexError, KeyError, RuntimeError, TypeError, ValueError) as exc:
                self.statusBar().showMessage(f"Visualization update failed: {exc}")
                return
            self._refresh_visualization_operations()
            self.visualization_operations.setCurrentRow(target)
            self.statusBar().showMessage("Visualization operation moved")

        def _reset_visualization_pipeline(self) -> None:
            """Clear all derived operations and return to the original dataset."""
            if self.view3d is None:
                return
            try:
                self.view3d.reset_visualization()
            except (RuntimeError, ValueError) as exc:
                self.statusBar().showMessage(f"Visualization reset failed: {exc}")
                return
            self._refresh_visualization_operations()
            self.statusBar().showMessage("Visualization pipeline reset")

        def _mesh_selection_changed(self, selection) -> None:
            """Sync the 3D view, the inspector and the selection state."""
            if selection.kind not in {"patch", "face", "region"}:
                return
            stable_id = selection.stable_id
            if stable_id is None and selection.kind == "patch":
                stable_id = f"patch:{selection.index}"
            if stable_id is None:
                return
            try:
                summary = selection_label(parse_selection_id(stable_id))
            except ValueError:
                return
            self.application.select(stable_id, selection.kind, selection.name)
            if self.view3d is not None:
                try:
                    self.view3d.select(stable_id)
                    summary = self.view3d.selection_summary()
                except (KeyError, ValueError):
                    pass
            self.statusBar().showMessage(f"Selected: {summary}")

        def _mesh_view_selection_changed(self, stable_id: str) -> None:
            """Route a renderer patch pick through the shared browser selection."""
            selection = self.mesh_browser.select_stable_id(stable_id)
            if selection is None:
                self.statusBar().showMessage(
                    f"Picked mesh object is not in the current catalog: {stable_id}"
                )
                return
            self._mesh_selection_changed(selection)

        def _refresh_properties(self) -> None:
            """Rebuild the typed inspector for the current selection context."""
            if not hasattr(self, "properties_panel"):
                return
            try:
                properties = self.application.properties()
            except (KeyError, ValueError):
                properties = ()
            self.properties_panel.set_properties(properties)

        def _setup_changed(self) -> None:
            """Propagate specialized setup edits through the application state."""
            self.application.set_project_path(self.application.project_path, dirty=True)

        def _refresh_setup_case(self) -> None:
            if hasattr(self, "setup_panel"):
                self.setup_panel.set_case(self.session.case)

        def _apply_property(self, key: str, value: object) -> None:
            """Apply one typed property value and report failures in clear text."""
            try:
                self.application.set_property(key, value)
            except (KeyError, RuntimeError, TypeError, ValueError) as exc:
                self.statusBar().showMessage(f"Property error: {exc}")
            else:
                self._refresh_properties()

        def _undo(self) -> None:
            """Revert the most recent reversible edit and report the label."""
            try:
                description = self.application.undo()
            except (IndexError, KeyError, RuntimeError, TypeError, ValueError) as exc:
                self.statusBar().showMessage(f"Undo failed: {exc}")
            else:
                self.statusBar().showMessage(f"Undid: {description}")
                self._refresh_properties()

        def _redo(self) -> None:
            """Replay the most recent undone edit and report the label."""
            try:
                description = self.application.redo()
            except (IndexError, KeyError, RuntimeError, TypeError, ValueError) as exc:
                self.statusBar().showMessage(f"Redo failed: {exc}")
            else:
                self.statusBar().showMessage(f"Redid: {description}")
                self._refresh_properties()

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

        def _build_status_bar(self) -> None:
            status = QStatusBar(self)
            status.setObjectName("workbench.status_bar")
            initial_view = session_state_view(self.session.state.value)
            status.showMessage(
                f"State: {initial_view.marker} {initial_view.label} | Iteration: {self.session.iteration} | Time: {self.session.time:g}"
            )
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

        def _status_color(self, status: WorkflowStatus) -> str:
            tokens = theme_tokens(self._theme)
            return {
                WorkflowStatus.COMPLETE: tokens["status.success"],
                WorkflowStatus.WARNING: tokens["status.warning"],
                WorkflowStatus.ERROR: tokens["status.error"],
                WorkflowStatus.NOT_CONFIGURED: tokens["text.muted"],
                WorkflowStatus.CONDITIONAL: tokens["status.info"],
            }[status]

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
            }[status]

        def _refresh_workflow(self, state) -> None:
            self.workflow_tree.clear()
            roots = workflow_children(state.workflow, None)
            for step in roots:
                root = QTreeWidgetItem(
                    [f"{step.label}  {self._status_marker(step.status)}"]
                )
                root.setData(0, Qt.ItemDataRole.UserRole, step.id)
                root.setData(0, Qt.ItemDataRole.UserRole + 1, step.kind)
                root.setToolTip(0, step.message or step.status.value)
                root.setForeground(0, QBrush(QColor(self._status_color(step.status))))
                root_font = root.font(0)
                root_font.setBold(True)
                root.setFont(0, root_font)
                self.workflow_tree.addTopLevelItem(root)
                for child in workflow_children(state.workflow, step.id):
                    item = QTreeWidgetItem(
                        [f"{child.label}  {self._status_marker(child.status)}"]
                    )
                    item.setData(0, Qt.ItemDataRole.UserRole, child.id)
                    item.setData(0, Qt.ItemDataRole.UserRole + 1, child.kind)
                    item.setToolTip(0, child.message or child.status.value)
                    item.setForeground(
                        0, QBrush(QColor(self._status_color(child.status)))
                    )
                    root.addChild(item)
                root.setExpanded(True)

        def _refresh_operations_overview(self, state) -> None:
            """Project, run and mesh provenance from the shared application."""
            if not hasattr(self, "overview_panel"):
                return
            run = (
                self.application.run_center.state
                if self.application.run_center
                else None
            )
            try:
                self.overview_panel.update_state(
                    state,
                    run=run,
                    mesh_catalog_loaded=self.application.mesh_catalog is not None,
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
                status_bar = self.statusBar()
                if status_bar is not None:
                    status_bar.showMessage(
                        "Operations overview unavailable for the current "
                        "state; previous snapshot kept"
                    )
                return
            snapshot = self.overview_panel.snapshot
            if snapshot is not None and hasattr(self, "setup_indicator"):
                self.setup_indicator.setText(
                    {
                        "passed": "Setup: checked",
                        "warnings": "Setup: warnings",
                        "errors": "Setup: errors",
                        "stale": "Setup: outdated",
                        "not_checked": "Setup: unchecked",
                    }[snapshot.check_state]
                )
                self.solver_indicator.setText(
                    {
                        "converged": "Solver: converged",
                        "not_converged": "Solver: not converged",
                        "missing_or_unverified": "Solver: unverified",
                    }[snapshot.solver_evidence]
                )
                tokens = theme_tokens(self._theme)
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
                self.setup_indicator.setStyleSheet(
                    f"color: {check_color}; padding: 0 8px;"
                )
                self.solver_indicator.setStyleSheet(
                    f"color: {solver_color}; padding: 0 8px;"
                )

        def _state_changed(self, event) -> None:
            state = event.state
            self._application_state = state
            self._refresh_operations_overview(state)
            self._refresh_workflow(state)
            view = session_state_view(state.simulation_state.value)
            self.statusBar().showMessage(
                f"State: {view.marker} {view.label} | Iteration: {state.execution.iteration} | Time: {state.execution.time:g}"
            )
            self._refresh_properties()
            if hasattr(self, "setup_panel"):
                try:
                    self.setup_panel.set_diagnostics(state.diagnostics)
                except (TypeError, ValueError) as exc:
                    # The application/workflow layer accepts diagnostics in
                    # looser forms than the setup panel (mapping entries,
                    # unknown-path entries kept in state, "critical"
                    # severity) and commits them before publishing.  The
                    # panel requires severity/code/message/path attributes
                    # and validates before mutating, so its previous
                    # feedback stays on screen; report the rejection here
                    # instead of escaping the slot on every publish and
                    # skipping the action-availability refresh below.
                    self.statusBar().showMessage(
                        f"Diagnostics not displayed in setup panel: {exc}"
                    )
            self._refresh_action_availability()

        def _selection_changed(self) -> None:
            items = self.workflow_tree.selectedItems()
            if not items:
                return
            item = items[0]
            stable_id = item.data(0, Qt.ItemDataRole.UserRole)
            kind = item.data(0, Qt.ItemDataRole.UserRole + 1)
            label = item.text(0).rsplit("  [", 1)[0]
            self.application.select(stable_id, kind, label)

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
                value = self._settings.value(key)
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
                        self._settings.remove(key)
                        ignored = True
                    continue
                try:
                    restore(blob)
                except (RuntimeError, TypeError, ValueError):
                    self._settings.remove(key)
                    ignored = True
            if ignored:
                # The status bar is built before this runs in the
                # constructor; stay defensive so reporting a corrupt
                # preference can never become the startup failure.
                status_bar = self.statusBar()
                if status_bar is not None:
                    status_bar.showMessage(
                        "Ignored invalid saved panel layout; using defaults"
                    )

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
            for event_type, callback in getattr(self, "_event_subscriptions", ()):
                self.application.events.unsubscribe(event_type, callback)
            settings = getattr(self, "_settings", None)
            if settings is not None:
                settings.setValue("geometry", self.saveGeometry())
                settings.setValue("dock_state", self.saveState())
                settings.setValue("workspace", self._workspace)
            super().closeEvent(event)

else:

    class CFDXWorkbenchWindow:
        """Clear failure when optional GUI dependencies are unavailable."""

        def __init__(self, *args, **kwargs) -> None:
            raise RuntimeError("PySide6 is required for the CFDX GUI")
