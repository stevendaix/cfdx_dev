"""Contract-driven Qt setup editor for CFDX cases."""

from __future__ import annotations

from math import isfinite

from PySide6.QtCore import Qt, Signal
from PySide6.QtWidgets import (
    QAbstractItemView,
    QCheckBox,
    QComboBox,
    QDoubleSpinBox,
    QFormLayout,
    QHBoxLayout,
    QLabel,
    QLineEdit,
    QListWidget,
    QMessageBox,
    QPushButton,
    QTableWidget,
    QTableWidgetItem,
    QTabWidget,
    QVBoxLayout,
    QWidget,
)

from .boundary_editor import (
    BOUNDARY_PRESETS,
    apply_boundary_condition,
    boundary_runtime_support,
    condition_for_field,
)
from .boundary_matrix import (
    FIELD_UNITS,
    field_rows,
    remove_field_condition,
    setup_advice,
)
from .boundary_setup import FIELD_SPECS, SCALAR_TYPES, VELOCITY_TYPES
from .case import Case
from .initialization import InitializationMode, InitializationSpec
from .materials import MaterialSpec
from .physics_setup import (
    PHYSICS_SPECS,
    TURBULENCE_CATALOG,
    turbulence_model_from_case,
    validate_turbulence_selection,
)
from .setup_model import ParameterType


class CaseSetupPanel(QWidget):
    """Thin Qt adapter over the shared headless setup contracts."""

    changed = Signal()

    def __init__(self, case: Case, parent: QWidget | None = None) -> None:
        super().__init__(parent)
        self._validate_case(case)
        self.case = case
        self._physics_fields_model: str | None = None
        self._physics_error_active = False
        self._boundary_matrix_name: str | None = None
        self._loading_boundary = False
        self.validation_summary = QLabel("No validation diagnostics")
        self.validation_summary.setWordWrap(True)
        self.tabs = QTabWidget(self)
        self.tabs.addTab(self._physics_tab(), "Physics")
        self.tabs.addTab(self._material_tab(), "Materials")
        self.tabs.addTab(self._boundary_tab(), "Boundaries")
        self.tabs.addTab(self._initialization_tab(), "Initialization")
        layout = QVBoxLayout(self)
        layout.addWidget(self.validation_summary)
        layout.addWidget(self.tabs)
        self._load_material()
        self._load_initialization()

    @staticmethod
    def _validate_case(case: Case) -> None:
        if not isinstance(case, Case):
            raise TypeError("case must be a Case")
        for attribute in ("physics", "materials", "boundaries"):
            mapping = getattr(case, attribute)
            if not isinstance(mapping, dict) or any(
                not isinstance(key, str) for key in mapping
            ):
                raise ValueError(f"case.{attribute} must be a mapping with text keys")

    @staticmethod
    def _finite_real(value: object, name: str) -> float:
        if isinstance(value, bool) or not isinstance(value, (int, float)):
            raise ValueError(f"{name} must be a finite number")  # noqa: TRY004
        try:
            number = float(value)
        except OverflowError:
            raise ValueError(f"{name} must be a finite number") from None
        if not isfinite(number):
            raise ValueError(f"{name} must be a finite number")
        return number

    @classmethod
    def _set_real(cls, box: QDoubleSpinBox, value: object, name: str = "value") -> None:
        """Load a value, remembering it exactly when the spin box cannot.

        A spin box rounds to its decimals and clamps to its range (the
        turbulence ``k_min`` default of 1e-12 displays as 0.0); an untouched
        editor must still apply the stored value, not the rounded display.
        Any user edit clears the remembered exact value.
        """
        exact = cls._finite_real(value, name)
        box.setProperty("cfdxLoading", True)
        try:
            box.setValue(exact)
        finally:
            box.setProperty("cfdxLoading", False)
        box.setProperty("cfdxExactValue", exact if box.value() != exact else None)

    @staticmethod
    def _real_value(box: QDoubleSpinBox) -> float:
        exact = box.property("cfdxExactValue")
        if isinstance(exact, (int, float)) and not isinstance(exact, bool):
            return float(exact)
        return box.value()

    @classmethod
    def _real(cls, value: float) -> QDoubleSpinBox:
        box = QDoubleSpinBox()
        box.setRange(-1e300, 1e300)
        box.setDecimals(10)
        box.setProperty("cfdxExactValue", None)
        box.setProperty("cfdxLoading", False)

        def _edited(_value: float, editor: QDoubleSpinBox = box) -> None:
            if not editor.property("cfdxLoading"):
                editor.setProperty("cfdxExactValue", None)

        box.valueChanged.connect(_edited)
        cls._set_real(box, value)
        return box

    @staticmethod
    def _set_combo_text(box: QComboBox, text: str) -> None:
        """Select ``text``, preserving a stored value the combo does not list.

        A non-editable combo silently keeps its previous item for unknown
        text, which would replace the stored value on the next apply.
        """
        if box.findText(text) < 0:
            box.addItem(text)
        box.setCurrentText(text)

    def _physics_tab(self) -> QWidget:
        w = QWidget()
        form = QFormLayout(w)
        self.physics_model = QComboBox()
        self.physics_model.addItems([spec.key for spec in PHYSICS_SPECS])
        self.physics_enabled = QCheckBox("Enabled")
        self.physics_button = QPushButton("Apply physics")
        self.physics_fields_form = QFormLayout()
        form.addRow("Model", self.physics_model)
        form.addRow("", self.physics_enabled)
        form.addRow(self.physics_fields_form)
        form.addRow("", self.physics_button)
        self.physics_fields: dict[str, QWidget] = {}

        self.physics_model.currentTextChanged.connect(self._rebuild_physics_fields)
        self.physics_enabled.toggled.connect(self._update_physics_dependencies)
        self.physics_button.clicked.connect(self._apply_physics)
        self._rebuild_physics_fields(self.physics_model.currentText())
        return w

    def _clear_form(self, form: QFormLayout) -> None:
        while form.count():
            item = form.takeAt(0)
            widget = item.widget()
            if widget is not None:
                widget.deleteLater()

    def _physics_load_error(self, model: str, message: str) -> None:
        # The previous model's editors stay on screen; applying them into
        # the selected model would corrupt it, so apply is blocked until a
        # model loads cleanly again.
        self._physics_fields_model = None
        self._physics_error_active = True
        self.physics_button.setEnabled(False)
        self.validation_summary.setText(
            f"Physics settings for {model!r} could not be loaded: {message}"
        )
        self._set_validation_state(self.validation_summary, "error")

    def _rebuild_physics_fields(self, model: str) -> None:
        spec = next((item for item in PHYSICS_SPECS if item.key == model), None)
        if spec is None:
            self._physics_load_error(model, "unknown physics model")
            return
        current = self.case.physics.get(model, {})
        try:
            if not isinstance(current, dict):
                raise ValueError("settings must be a mapping")  # noqa: TRY004
            # A model absent from the case is disabled; a stored mapping
            # without "enabled" follows the schema default (enabled).
            enabled = current.get("enabled", model in self.case.physics)
            if not isinstance(enabled, bool):
                raise ValueError("enabled must be true or false")  # noqa: TRY004
            normalized: dict[str, object] = {}
            if model == "turbulence":
                normalized = turbulence_model_from_case(current)
                for key in ("family", "wall_treatment", "model"):
                    if not isinstance(normalized.get(key), str):
                        raise ValueError(f"{key} must be text")  # noqa: TRY004
            field_values: dict[str, object] = {}
            for field in spec.fields:
                if model == "turbulence" and field.name == "model":
                    field_values[field.name] = normalized["model"]
                elif field.kind is ParameterType.REAL:
                    field_values[field.name] = self._finite_real(
                        current.get(field.name, field.default), field.name
                    )
                else:
                    value = current.get(field.name, field.default)
                    if not isinstance(value, str):
                        raise ValueError(f"{field.name} must be text")
                    field_values[field.name] = value
        except (ValueError, KeyError) as exc:
            self._physics_load_error(model, str(exc) or exc.__class__.__name__)
            return

        self._clear_form(self.physics_fields_form)
        self.physics_fields = {}
        if model == "turbulence":
            self.turbulence_family = QComboBox()
            families = sorted(
                {item.family.value.upper() for item in TURBULENCE_CATALOG}
            )
            self.turbulence_family.addItems(families)
            self._set_combo_text(self.turbulence_family, str(normalized["family"]))
            self.physics_fields["family"] = self.turbulence_family
            self.physics_fields_form.addRow("Turbulence family", self.turbulence_family)

            self.turbulence_wall = QComboBox()
            self.turbulence_wall.addItems(
                ["resolved", "wall_function", "all_y_plus", "none"]
            )
            self._set_combo_text(
                self.turbulence_wall, str(normalized["wall_treatment"])
            )
            self.physics_fields["wall_treatment"] = self.turbulence_wall
            self.physics_fields_form.addRow("Wall treatment", self.turbulence_wall)

            self.turbulence_family.currentTextChanged.connect(
                lambda _text: self._filter_turbulence_models()
            )
        for field in spec.fields:
            value = field_values[field.name]
            if field.name == "model" and model == "turbulence":
                box = QComboBox()
                self.physics_fields["model"] = box
                self._filter_turbulence_models(str(value), preserve=True)
                widget: QWidget = box
            elif field.kind is ParameterType.REAL:
                widget = self._real(float(value))  # type: ignore[arg-type]
            else:
                box = QComboBox()
                box.addItem(str(field.default))
                self._set_combo_text(box, str(value))
                widget = box
            self.physics_fields[field.name] = widget
            label = field.name.replace("_", " ").title()
            if field.unit:
                label += f" [{field.unit}]"
            self.physics_fields_form.addRow(label, widget)
        self._physics_fields_model = model
        self.physics_button.setEnabled(True)
        if self._physics_error_active:
            self._physics_error_active = False
            self.validation_summary.setText("No validation diagnostics")
            self._set_validation_state(self.validation_summary, "")
        self.physics_enabled.setChecked(enabled)
        self._update_physics_dependencies()

    def _filter_turbulence_models(
        self, preferred: str | None = None, *, preserve: bool = False
    ) -> None:
        box = self.physics_fields.get("model")
        family_box = self.physics_fields.get("family")
        if not isinstance(box, QComboBox) or not isinstance(family_box, QComboBox):
            return
        family = family_box.currentText().lower()
        choices = [
            item.key
            for item in TURBULENCE_CATALOG
            if item.status.value == "solver_ready" and item.family.value == family
        ]
        current = preferred if preferred is not None else box.currentText()
        blocked = box.blockSignals(True)
        try:
            box.clear()
            box.addItems(choices)
            if current in choices:
                box.setCurrentText(current)
            elif preserve and current:
                # A stored model that is not solver-ready yet stays visible
                # (and is rejected on apply) instead of being silently
                # swapped for another model.
                box.addItem(current)
                box.setCurrentText(current)
        finally:
            box.blockSignals(blocked)

    def _missing_physics_dependencies(self, model: str) -> tuple[str, ...]:
        enabled_models = {
            key
            for key, value in self.case.physics.items()
            if isinstance(value, dict) and value.get("enabled") is True
        }
        spec = next((item for item in PHYSICS_SPECS if item.key == model), None)
        if spec is None:
            return ()
        return tuple(
            dependency
            for dependency in spec.requires
            if dependency not in enabled_models and dependency != model
        )

    def _update_physics_dependencies(self) -> None:
        model = self.physics_model.currentText()
        missing = self._missing_physics_dependencies(model)
        # A model enabled without its dependencies can always be unchecked;
        # only checking it is gated.
        self.physics_enabled.setEnabled(not missing or self.physics_enabled.isChecked())
        self.physics_enabled.setToolTip(
            "Enable required models first: " + ", ".join(missing) if missing else ""
        )

    def _apply_physics(self) -> None:
        model = self.physics_model.currentText()
        if self._physics_fields_model != model:
            QMessageBox.warning(
                self,
                "Physics settings",
                f"Settings for {model!r} could not be loaded; "
                "fix the stored values before applying.",
            )
            return
        if self.physics_enabled.isChecked():
            missing = self._missing_physics_dependencies(model)
            if missing:
                QMessageBox.warning(
                    self,
                    "Physics dependencies",
                    "Enable required models first: " + ", ".join(missing),
                )
                return
        existing = self.case.physics.get(model, {})
        # Staged keys the editor does not show survive an apply.
        values: dict[str, object] = dict(existing) if isinstance(existing, dict) else {}
        values["enabled"] = self.physics_enabled.isChecked()
        spec = next(item for item in PHYSICS_SPECS if item.key == model)
        for field in spec.fields:
            widget = self.physics_fields.get(field.name)
            if widget is None:
                continue
            if isinstance(widget, QDoubleSpinBox):
                values[field.name] = self._real_value(widget)
            elif isinstance(widget, QComboBox):
                values[field.name] = widget.currentText()
        if model == "turbulence":
            family = self.physics_fields.get("family")
            wall = self.physics_fields.get("wall_treatment")
            if isinstance(family, QComboBox):
                values["family"] = family.currentText()
            if isinstance(wall, QComboBox):
                values["wall_treatment"] = wall.currentText()
            if not values.get("model"):
                QMessageBox.warning(
                    self,
                    "Turbulence selection",
                    "No solver-ready turbulence model is available "
                    "for the selected family.",
                )
                return
            try:
                values = validate_turbulence_selection(values)
            except (ValueError, KeyError) as exc:
                QMessageBox.warning(
                    self, "Turbulence selection", str(exc) or exc.__class__.__name__
                )
                return
        self.case.physics[model] = values
        self._update_physics_dependencies()
        self.changed.emit()

    def _material_tab(self) -> QWidget:
        w = QWidget()
        form = QFormLayout(w)
        self.material_name = QLineEdit()
        self.material_density = self._real(1.0)
        self.material_viscosity = self._real(1e-3)
        self.material_cp = self._real(1000.0)
        self.material_conductivity = self._real(0.0)
        self.material_button = QPushButton("Apply material")
        form.addRow("Name", self.material_name)
        form.addRow("Density [kg/m³]", self.material_density)
        form.addRow("Dynamic viscosity [Pa·s]", self.material_viscosity)
        form.addRow("Cp [J/(kg·K)]", self.material_cp)
        form.addRow("Conductivity [W/(m·K)]", self.material_conductivity)
        form.addRow("", self.material_button)
        self.material_button.clicked.connect(self._apply_material)
        return w

    def _boundary_tab(self) -> QWidget:
        w = QWidget()
        form = QFormLayout(w)
        self.boundary_list = QListWidget()
        self.boundary_search = QLineEdit()
        self.boundary_search.setObjectName("workbench.boundaries.search")
        self.boundary_search.setPlaceholderText("Filter boundary patches...")
        self.boundary_preset = QComboBox()
        self.boundary_preset.setObjectName("workbench.boundaries.preset")
        self.boundary_preset.addItem(
            "Choose a suggested setup (never auto-applied)", -1
        )
        for index, preset in enumerate(BOUNDARY_PRESETS):
            self.boundary_preset.addItem(preset.name, index)
        self.boundary_preset_button = QPushButton("Use suggested setup")
        self.boundary_preset_button.setObjectName("workbench.boundaries.use_preset")
        self.boundary_note = QLabel()
        self.boundary_note.setWordWrap(True)
        self.boundary_note.setObjectName("workbench.boundaries.note")
        self.boundary_name = QLineEdit()
        self.boundary_type = QComboBox()
        self.boundary_type.addItems(
            ["inlet", "outlet", "wall", "symmetry", "periodic", "interface", "empty"]
        )
        self.boundary_field = QComboBox()
        self.boundary_field.addItems(list(FIELD_SPECS))
        self.boundary_scalar_type = QComboBox()
        self.boundary_scalar_type.addItems(SCALAR_TYPES)
        self.boundary_value = self._real(0.0)
        self.boundary_gradient = self._real(0.0)
        self.boundary_x = self._real(0.0)
        self.boundary_y = self._real(0.0)
        self.boundary_z = self._real(0.0)
        self.boundary_button = QPushButton("Apply / Update")
        self.boundary_field_remove_button = QPushButton("Remove selected field")
        self.boundary_field_remove_button.setObjectName(
            "workbench.boundaries.remove_field"
        )
        self.boundary_matrix = QTableWidget(0, 4, w)
        self.boundary_matrix.setObjectName("workbench.boundaries.field_matrix")
        self.boundary_matrix.setHorizontalHeaderLabels(
            ("Field", "Condition", "Value", "Execution status")
        )
        self.boundary_matrix.setSelectionBehavior(
            QAbstractItemView.SelectionBehavior.SelectRows
        )
        self.boundary_matrix.setEditTriggers(
            QAbstractItemView.EditTrigger.NoEditTriggers
        )
        self.boundary_matrix.horizontalHeader().setStretchLastSection(True)
        self.boundary_advice = QLabel("Choose a patch to inspect its fields")
        self.boundary_advice.setObjectName("workbench.boundaries.advice")
        self.boundary_advice.setWordWrap(True)
        self.boundary_remove_button = QPushButton("Remove selected")
        form.addRow("Suggestions", self.boundary_preset)
        form.addRow("", self.boundary_preset_button)
        form.addRow("Find patch", self.boundary_search)
        form.addRow("Existing patches", self.boundary_list)
        form.addRow("Name", self.boundary_name)
        form.addRow("Patch type", self.boundary_type)
        form.addRow("Field", self.boundary_field)
        form.addRow("Scalar condition", self.boundary_scalar_type)
        self.boundary_value_label = QLabel("Value")
        self.boundary_gradient_label = QLabel("Gradient")
        form.addRow(self.boundary_value_label, self.boundary_value)
        form.addRow(self.boundary_gradient_label, self.boundary_gradient)
        form.addRow("Vector X [m/s]", self.boundary_x)
        form.addRow("Vector Y [m/s]", self.boundary_y)
        form.addRow("Vector Z [m/s]", self.boundary_z)
        form.addRow("Configured fields", self.boundary_matrix)
        form.addRow("", self.boundary_field_remove_button)
        form.addRow("Field / runtime support", self.boundary_note)
        form.addRow("Engineering checks", self.boundary_advice)
        row = QHBoxLayout()
        row.addWidget(self.boundary_button)
        row.addWidget(self.boundary_remove_button)
        form.addRow("", row)
        self.boundary_button.clicked.connect(self._apply_boundary)
        self.boundary_field_remove_button.clicked.connect(self._remove_boundary_field)
        self.boundary_matrix.itemSelectionChanged.connect(
            self._selected_field_in_matrix
        )
        self.boundary_remove_button.clicked.connect(self._remove_boundary)
        self.boundary_list.currentTextChanged.connect(self._load_boundary)
        self.boundary_search.textChanged.connect(self._filter_boundary_list)
        self.boundary_preset_button.clicked.connect(self._select_boundary_preset)
        self.boundary_type.currentTextChanged.connect(self._update_boundary_guidance)
        self.boundary_field.currentTextChanged.connect(
            self._update_boundary_field_controls
        )
        self._update_boundary_field_controls(self.boundary_field.currentText())
        self._update_boundary_guidance()
        self._refresh_boundaries()
        return w

    def _initialization_tab(self) -> QWidget:
        w = QWidget()
        form = QFormLayout(w)
        self.initialization_mode = QComboBox()
        self.initialization_mode.addItems([m.value for m in InitializationMode])
        self.initialization_field = QLineEdit("U")
        self.initialization_value = self._real(0.0)
        self.initialization_button = QPushButton("Apply initialization")
        form.addRow("Mode", self.initialization_mode)
        form.addRow("Field", self.initialization_field)
        form.addRow("Uniform value", self.initialization_value)
        form.addRow("", self.initialization_button)
        self.initialization_button.clicked.connect(self._apply_initialization)
        self.initialization_mode.currentTextChanged.connect(
            lambda mode: self.initialization_value.setEnabled(mode == "uniform")
        )
        return w

    def _load_material(self) -> None:
        """Show the first stored material instead of unrelated defaults."""
        defaults = {
            "density": 1.0,
            "dynamic_viscosity": 1e-3,
            "cp": 1000.0,
            "conductivity": 0.0,
        }
        editors = {
            "density": self.material_density,
            "dynamic_viscosity": self.material_viscosity,
            "cp": self.material_cp,
            "conductivity": self.material_conductivity,
        }
        if not self.case.materials:
            self.material_name.setText("")
            self.material_name.setToolTip("")
            for key, editor in editors.items():
                self._set_real(editor, defaults[key], key)
            return
        name = next(iter(self.case.materials))
        stored = self.case.materials[name]
        self.material_name.setText(name)
        self.material_name.setToolTip(
            f"Editing the first of {len(self.case.materials)} stored materials"
            if len(self.case.materials) > 1
            else ""
        )
        try:
            if not isinstance(stored, dict):
                raise ValueError("material settings must be a mapping")  # noqa: TRY004
            values = {
                key: self._finite_real(stored.get(key, default), key)
                for key, default in defaults.items()
            }
        except ValueError as exc:
            self.validation_summary.setText(
                f"Material {name!r} could not be loaded: {exc}"
            )
            self._set_validation_state(self.validation_summary, "error")
            values = defaults
        for key, editor in editors.items():
            self._set_real(editor, values[key], key)

    def _load_initialization(self) -> None:
        """Show the stored initialization instead of unrelated defaults."""
        stored = self.case.physics.get("initialization")
        if stored is None:
            self.initialization_mode.setCurrentText(InitializationMode.UNIFORM.value)
            self.initialization_field.setText("U")
            self._set_real(self.initialization_value, 0.0, "value")
            self.initialization_value.setEnabled(True)
            return
        try:
            if not isinstance(stored, dict):
                raise ValueError("initialization must be a mapping")  # noqa: TRY004
            mode = InitializationMode(stored.get("mode"))
            field = stored.get("field", "U")
            if not isinstance(field, str) or not field.strip():
                raise ValueError("initialization field must be text")
            value = self._finite_real(stored.get("value", 0.0), "value")
        except (ValueError, KeyError) as exc:
            self.validation_summary.setText(
                f"Initialization could not be loaded: {exc}"
            )
            self._set_validation_state(self.validation_summary, "error")
            return
        self.initialization_mode.setCurrentText(mode.value)
        self.initialization_field.setText(field)
        self._set_real(self.initialization_value, value, "value")
        self.initialization_value.setEnabled(mode is InitializationMode.UNIFORM)

    def set_case(self, case: Case) -> None:
        self._validate_case(case)  # reject before losing the current case
        self.case = case
        self.set_diagnostics([])  # diagnostics of the previous case are stale
        self._rebuild_physics_fields(self.physics_model.currentText())
        self._load_material()
        self._load_initialization()
        self._refresh_boundaries()
        if self.boundary_name.text().strip() in self.case.boundaries:
            self._load_boundary(self.boundary_name.text().strip())
        elif self.case.boundaries:
            first = next(iter(self.case.boundaries))
            rows = self.boundary_list.findItems(first, Qt.MatchFlag.MatchExactly)
            if rows:
                self.boundary_list.setCurrentItem(rows[0])
            else:
                self._load_boundary(first)
        else:
            self.boundary_name.setText("")
            self._refresh_boundary_matrix()
            self._update_boundary_guidance()

    @staticmethod
    def _set_validation_state(widget: QWidget, state: str) -> None:
        """Apply a semantic validation state through the shared Qt stylesheet."""
        widget.setProperty("validationState", state)
        style = widget.style()
        style.unpolish(widget)
        style.polish(widget)
        widget.update()

    def set_diagnostics(self, diagnostics) -> None:
        """Show feedback, select the relevant tab, and highlight its editor."""
        try:
            diagnostics = tuple(diagnostics)
        except TypeError:
            raise TypeError("diagnostics must be an iterable") from None
        # Validate everything before clearing the previous feedback, so a
        # malformed diagnostic cannot leave a half-cleared panel.
        for item in diagnostics:
            if (
                getattr(item, "severity", None) not in {"info", "warning", "error"}
                or not isinstance(getattr(item, "code", None), str)
                or not isinstance(getattr(item, "message", None), str)
                or not isinstance(getattr(item, "path", None), str)
            ):
                raise ValueError(
                    "each diagnostic needs severity, code, message and path"
                )
        widgets = (
            *self.physics_fields.values(),
            self.material_name,
            self.material_density,
            self.material_viscosity,
            self.material_cp,
            self.material_conductivity,
            self.boundary_name,
            self.boundary_type,
            self.boundary_field,
            self.boundary_scalar_type,
            self.boundary_value,
            self.boundary_gradient,
            self.boundary_x,
            self.boundary_y,
            self.boundary_z,
            self.initialization_mode,
            self.initialization_field,
            self.initialization_value,
        )
        self._set_validation_state(self.validation_summary, "")
        for widget in widgets:
            self._set_validation_state(widget, "")
            widget.setToolTip("")

        if not diagnostics:
            self.validation_summary.setText("No validation diagnostics")
            return

        errors = sum(item.severity == "error" for item in diagnostics)
        warnings = sum(item.severity == "warning" for item in diagnostics)
        infos = len(diagnostics) - errors - warnings
        counts = f"{errors} error(s), {warnings} warning(s)"
        if infos:
            counts += f", {infos} info"
        self.validation_summary.setText(
            f"Validation: {counts}"
            + " — "
            + "; ".join(item.message for item in diagnostics[:3])
        )
        self._set_validation_state(
            self.validation_summary,
            "error" if errors else "warning" if warnings else "",
        )
        rank = {"info": 0, "warning": 1, "error": 2}
        highlighted: dict[int, int] = {}
        first_target: tuple[QWidget, int] | None = None
        first_error_target: tuple[QWidget, int] | None = None
        for item in diagnostics:
            target, tab_index = self._diagnostic_target(item.path)
            if target is None:
                continue
            if first_target is None:
                first_target = (target, tab_index)
            if item.severity == "error" and first_error_target is None:
                first_error_target = (target, tab_index)
            previous = target.toolTip()
            line = f"{item.code}: {item.message}"
            target.setToolTip(f"{previous}\n{line}" if previous else line)
            if rank[item.severity] >= highlighted.get(id(target), -1):
                highlighted[id(target)] = rank[item.severity]
                self._set_validation_state(
                    target,
                    "error"
                    if item.severity == "error"
                    else "warning"
                    if item.severity == "warning"
                    else "",
                )
        chosen = first_error_target or first_target
        if chosen is not None:
            self.tabs.setCurrentIndex(chosen[1])

    def _diagnostic_target(self, path: str):
        """Resolve a validation path to a widget and its Setup tab."""
        parts = path.split(".")
        if parts[:1] == ["physics"]:
            if len(parts) == 2 and parts[1] == "initialization":
                return self.initialization_mode, 3
            if len(parts) >= 3:
                model, field = parts[1], parts[2]
                if model not in {spec.key for spec in PHYSICS_SPECS}:
                    # Never highlight the current model's editor for a
                    # diagnostic about a different, unknown model.
                    return None, 0
                if model != self.physics_model.currentText():
                    self.physics_model.setCurrentText(model)
                if self._physics_fields_model != model:
                    return None, 0
                return self.physics_fields.get(field), 0
            return None, 0
        if parts[:1] == ["materials"]:
            field = parts[2] if len(parts) >= 3 else None
            material_widgets = {
                "density": self.material_density,
                "dynamic_viscosity": self.material_viscosity,
                "cp": self.material_cp,
                "conductivity": self.material_conductivity,
            }
            return material_widgets.get(field, self.material_name), 1
        if parts[:1] == ["boundaries"]:
            # Patch names may contain dots: match the longest stored name.
            name = None
            field = None
            for end in range(len(parts), 1, -1):
                candidate = ".".join(parts[1:end])
                if candidate in self.case.boundaries:
                    name = candidate
                    field = parts[end] if end < len(parts) else None
                    break
            if name is None and len(parts) >= 2:
                name = parts[1]
                field = parts[2] if len(parts) >= 3 else None
            if name is not None:
                row = self.boundary_list.findItems(name, Qt.MatchFlag.MatchExactly)
                if row:
                    self.boundary_list.setCurrentItem(row[0])
            boundary_widgets = {
                "type": self.boundary_type,
                "fields": self.boundary_field,
                "scalar_type": self.boundary_scalar_type,
                "value": self.boundary_value,
                "gradient": self.boundary_gradient,
                "velocity_type": self.boundary_scalar_type,
            }
            return boundary_widgets.get(field, self.boundary_name), 2
        return None, 0

    def _apply_material(self) -> None:
        name = self.material_name.text().strip()
        if not name:
            QMessageBox.warning(self, "Material", "Material name is required")
            return
        material = MaterialSpec(
            name,
            self._real_value(self.material_density),
            self._real_value(self.material_viscosity),
            self._real_value(self.material_cp),
            self._real_value(self.material_conductivity),
        )
        try:
            material.validate()
        except ValueError as exc:
            QMessageBox.warning(self, "Material validation", str(exc))
            return
        existing = self.case.materials.get(name, {})
        values = dict(existing) if isinstance(existing, dict) else {}
        values.update(
            {
                "density": material.density,
                "dynamic_viscosity": material.dynamic_viscosity,
                "cp": material.cp,
                "conductivity": material.conductivity,
            }
        )
        self.case.materials[name] = values
        self.changed.emit()

    def _update_boundary_field_controls(self, field: str) -> None:
        vector = field == "velocity"
        for box in (self.boundary_x, self.boundary_y, self.boundary_z):
            box.setVisible(vector)
        self.boundary_value.setVisible(not vector)
        self.boundary_gradient.setVisible(not vector)
        blocked = self.boundary_scalar_type.blockSignals(True)
        try:
            previous = self.boundary_scalar_type.currentText()
            self.boundary_scalar_type.clear()
            choices = (
                VELOCITY_TYPES
                if vector
                else SCALAR_TYPES
                + (
                    ("WALL_K_ZERO",)
                    if field == "k"
                    else ("WALL_OMEGA_SST",)
                    if field == "omega"
                    else ()
                )
            )
            self.boundary_scalar_type.addItems(choices)
            if previous in choices:
                self.boundary_scalar_type.setCurrentText(previous)
        finally:
            self.boundary_scalar_type.blockSignals(blocked)
        unit = FIELD_UNITS.get(field, "")
        self.boundary_value_label.setText(f"Value [{unit}]")
        self.boundary_gradient_label.setText(f"Normal gradient [{unit}/m]")
        self._update_boundary_guidance()
        self._load_selected_field_condition()

    def _update_boundary_guidance(self, *_args) -> None:
        kind = self.boundary_type.currentText()
        is_geometric = kind in {"symmetry", "periodic", "interface", "empty"}
        self.boundary_field.setEnabled(not is_geometric)
        self.boundary_scalar_type.setEnabled(not is_geometric)
        for editor in (
            self.boundary_value,
            self.boundary_gradient,
            self.boundary_x,
            self.boundary_y,
            self.boundary_z,
        ):
            editor.setEnabled(not is_geometric)
        selected = self.boundary_name.text().strip()
        existing = self.case.boundaries.get(selected, {})
        if selected in self.case.boundaries and not isinstance(existing, dict):
            self.boundary_note.setText(
                f"Stored patch {selected!r} is invalid: not a mapping"
            )
            self._set_validation_state(self.boundary_note, "warning")
        elif existing:
            supported, message = boundary_runtime_support(existing)
            self.boundary_note.setText(
                (
                    "Editor schema accepted; native mapping unverified: "
                    if supported
                    else "Native execution blocked: "
                )
                + message
            )
            self._set_validation_state(
                self.boundary_note, "" if supported else "warning"
            )
        else:
            self.boundary_note.setText(
                "Geometry-only patch: no field conditions"
                if is_geometric
                else "Single-field CFDX solver contract. Additional fields can be staged "
                "without data loss, but will block execution until natively mapped."
            )
            self._set_validation_state(self.boundary_note, "")

    def _refresh_boundary_matrix(self) -> None:
        name = self.boundary_name.text().strip()
        self.boundary_matrix.setRowCount(0)
        self._boundary_matrix_name = None
        boundary = self.case.boundaries.get(name)
        if isinstance(boundary, dict):
            try:
                rows = field_rows(name, boundary)
            except ValueError as exc:
                self.boundary_advice.setText(f"Invalid stored boundary fields: {exc}")
                self.boundary_field_remove_button.setEnabled(False)
                return
            self._boundary_matrix_name = name
            self.boundary_matrix.setRowCount(len(rows))
            for row, item in enumerate(rows):
                for column, value in enumerate(
                    (
                        item.field,
                        item.mode,
                        f"{item.value} {item.units}",
                        "editor-valid / native unverified"
                        if item.native_supported
                        else "staged / BLOCKED",
                    )
                ):
                    self.boundary_matrix.setItem(row, column, QTableWidgetItem(value))
        self.boundary_field_remove_button.setEnabled(False)
        try:
            advice = setup_advice(self.case.boundaries)
        except ValueError as exc:
            self.boundary_advice.setText(f"Invalid stored boundaries: {exc}")
            return
        self.boundary_advice.setText(
            "; ".join(advice) if advice else "No additional editor warnings"
        )

    def _selected_field_in_matrix(self) -> None:
        row = self.boundary_matrix.currentRow()
        self.boundary_field_remove_button.setEnabled(
            row >= 0 and self._boundary_matrix_name is not None
        )
        if row >= 0 and self.boundary_matrix.item(row, 0) is not None:
            field = self.boundary_matrix.item(row, 0).text()
            if field != self.boundary_field.currentText():
                self.boundary_field.setCurrentText(field)

    def _remove_boundary_field(self) -> None:
        # The matrix row belongs to the patch it was built for, even if the
        # name editor has been edited since the row was selected.
        name = self._boundary_matrix_name
        if name is None or name not in self.case.boundaries:
            return
        row = self.boundary_matrix.currentRow()
        if row < 0 or self.boundary_matrix.item(row, 0) is None:
            return
        field = self.boundary_matrix.item(row, 0).text()
        response = QMessageBox.question(
            self,
            "Remove field condition",
            f"Remove {field!r} from patch {name!r}?",
            QMessageBox.StandardButton.Yes | QMessageBox.StandardButton.No,
            QMessageBox.StandardButton.No,
        )
        if response != QMessageBox.StandardButton.Yes:
            return
        try:
            new_boundary = remove_field_condition(self.case.boundaries[name], field)
        except (KeyError, ValueError) as exc:
            QMessageBox.warning(self, "Boundary validation", str(exc))
            return
        # Positional mapping: ** would crash on metadata keys such as
        # "name" or a non-text key preserved in the stored patch.
        self.case.set_boundary(name, new_boundary)
        self._load_boundary(name)
        self._refresh_boundary_matrix()
        self.changed.emit()

    def _filter_boundary_list(self, query: str) -> None:
        if not isinstance(query, str):
            return
        needle = query.casefold().strip()
        for row in range(self.boundary_list.count()):
            item = self.boundary_list.item(row)
            item.setHidden(needle not in item.text().casefold())

    def _select_boundary_preset(self) -> None:
        index = self.boundary_preset.currentData()
        if (
            isinstance(index, bool)
            or not isinstance(index, int)
            or not 0 <= index < len(BOUNDARY_PRESETS)
        ):
            return
        preset = BOUNDARY_PRESETS[index]
        self.boundary_type.setCurrentText(preset.patch_type)
        if preset.field is not None:
            self.boundary_field.setCurrentText(preset.field)
            self.boundary_scalar_type.setCurrentText(
                preset.condition or "ZERO_GRADIENT"
            )
        if preset.name == "No-slip wall":
            for box in (self.boundary_x, self.boundary_y, self.boundary_z):
                self._set_real(box, 0.0, "velocity")
        self.boundary_note.setText(
            preset.explanation + " Click Apply / Update to save."
        )

    def _apply_boundary(self) -> None:
        name = self.boundary_name.text().strip()
        if not name:
            QMessageBox.warning(self, "Boundary", "Boundary name is required")
            return
        existing = self.case.boundaries.get(name, {})
        if not isinstance(existing, dict):
            QMessageBox.warning(
                self,
                "Boundary validation",
                f"Stored patch {name!r} is invalid; remove it before recreating it.",
            )
            return
        kind = self.boundary_type.currentText()
        changed_type = bool(existing and existing.get("type") != kind)
        if changed_type:
            response = QMessageBox.question(
                self,
                "Change boundary kind",
                "Changing this patch kind will discard the previous field conditions. "
                "Continue?",
                QMessageBox.StandardButton.Yes | QMessageBox.StandardButton.No,
                QMessageBox.StandardButton.No,
            )
            if response != QMessageBox.StandardButton.Yes:
                return
        try:
            values = apply_boundary_condition(
                existing,
                patch_type=kind,
                field=self.boundary_field.currentText(),
                mode=self.boundary_scalar_type.currentText(),
                value=self._real_value(self.boundary_value),
                gradient=self._real_value(self.boundary_gradient),
                velocity=(
                    self._real_value(self.boundary_x),
                    self._real_value(self.boundary_y),
                    self._real_value(self.boundary_z),
                ),
                allow_type_change=changed_type,
            )
        except ValueError as exc:
            QMessageBox.warning(self, "Boundary validation", str(exc))
            return
        # No partial update: the validated copy is committed only once.
        # Positional mapping: see _remove_boundary_field.
        self.case.set_boundary(name, values)
        self._refresh_boundaries(select=name)
        self._update_boundary_guidance()
        self._refresh_boundary_matrix()
        self.changed.emit()

    def _remove_boundary(self) -> None:
        item = self.boundary_list.currentItem()
        if item is None or item.text() not in self.case.boundaries:
            self._refresh_boundaries()
            return
        response = QMessageBox.question(
            self,
            "Remove boundary",
            f"Remove patch configuration {item.text()!r}?",
            QMessageBox.StandardButton.Yes | QMessageBox.StandardButton.No,
            QMessageBox.StandardButton.No,
        )
        if response != QMessageBox.StandardButton.Yes:
            return
        self.case.boundaries.pop(item.text(), None)
        self._refresh_boundaries()
        self._refresh_boundary_matrix()
        self.changed.emit()

    def _refresh_boundaries(self, *, select: str | None = None) -> None:
        selected = select or (
            self.boundary_list.currentItem().text()
            if self.boundary_list.currentItem() is not None
            else None
        )
        names = list(self.case.boundaries)
        if any(not isinstance(name, str) for name in names):
            raise ValueError("boundary names must be text")
        blocked = self.boundary_list.blockSignals(True)
        try:
            self.boundary_list.clear()
            self.boundary_list.addItems(names)
        finally:
            self.boundary_list.blockSignals(blocked)
        self._filter_boundary_list(self.boundary_search.text())
        if selected is not None:
            rows = self.boundary_list.findItems(selected, Qt.MatchFlag.MatchExactly)
            if rows:
                self.boundary_list.setCurrentItem(rows[0])

    def _validated_condition(
        self, boundary: dict, field: str
    ) -> tuple[str, tuple[float, float, float], float, float]:
        condition = condition_for_field(boundary, field)
        # Switching to a not-yet-configured field must not inherit the last
        # field's mode. In particular, an inlet pressure preset must not leak
        # FIXED_VALUE into a newly selected temperature condition.
        mode = condition.get(
            "velocity_type" if field == "velocity" else "scalar_type", "ZERO_GRADIENT"
        )
        if not isinstance(mode, str) or not mode:
            raise ValueError(f"{field} condition type must be text")
        vector = condition.get("velocity_value", (0.0, 0.0, 0.0))
        if not isinstance(vector, (list, tuple)) or len(vector) != 3:
            raise ValueError("velocity_value must be an XYZ vector")
        components = tuple(
            self._finite_real(component, "velocity component") for component in vector
        )
        return (
            mode,
            components,  # type: ignore[return-value]
            self._finite_real(condition.get("value", 0.0), "value"),
            self._finite_real(condition.get("gradient", 0.0), "gradient"),
        )

    def _load_selected_field_condition(self) -> None:
        name = self.boundary_name.text().strip()
        boundary = self.case.boundaries.get(name)
        if not isinstance(boundary, dict):
            return
        field = self.boundary_field.currentText()
        try:
            mode, components, value, gradient = self._validated_condition(
                boundary, field
            )
        except ValueError as exc:
            self.boundary_note.setText(
                f"Stored {field} condition on {name!r} could not be loaded: {exc}"
            )
            self._set_validation_state(self.boundary_note, "warning")
            return
        self._set_combo_text(self.boundary_scalar_type, mode)
        for spin, component in zip(
            (self.boundary_x, self.boundary_y, self.boundary_z), components
        ):
            self._set_real(spin, component, "velocity component")
        self._set_real(self.boundary_value, value, "value")
        self._set_real(self.boundary_gradient, gradient, "gradient")

    def _load_boundary(self, name: str) -> None:
        if not name or self._loading_boundary:
            return
        boundary = self.case.boundaries.get(name)
        try:
            if not isinstance(boundary, dict):
                raise ValueError("patch definition must be a mapping")  # noqa: TRY004
            kind = boundary.get("type", "wall")
            if not isinstance(kind, str) or not kind:
                raise ValueError("patch type must be text")
            stored_fields = boundary.get("fields")
            if isinstance(stored_fields, str):
                fields = [stored_fields]
            elif isinstance(stored_fields, (list, tuple)):
                fields = list(stored_fields)
            elif stored_fields is None:
                fields = []
            else:
                raise ValueError("patch fields must be a list of field names")
            if any(not isinstance(field, str) for field in fields):
                raise ValueError("patch fields must be field names")
            field = fields[0] if fields else "pressure"
            if field not in FIELD_SPECS:
                raise ValueError(f"unsupported field: {field!r}")
            # Validate the condition before touching any editor, so a broken
            # stored patch cannot half-replace the previous patch's values.
            self._validated_condition(boundary, field)
        except ValueError as exc:
            previous = self.boundary_name.text().strip()
            if previous and previous != name and previous in self.case.boundaries:
                rows = self.boundary_list.findItems(previous, Qt.MatchFlag.MatchExactly)
                if rows:
                    self._loading_boundary = True
                    try:
                        self.boundary_list.setCurrentItem(rows[0])
                    finally:
                        self._loading_boundary = False
            self.boundary_note.setText(
                f"Stored patch {name!r} could not be loaded: {exc}"
            )
            self._set_validation_state(self.boundary_note, "warning")
            return
        self.boundary_name.setText(name)
        self._set_combo_text(self.boundary_type, kind)
        self.boundary_field.setCurrentText(field)
        self._load_selected_field_condition()
        self._update_boundary_guidance()
        self._refresh_boundary_matrix()

    def _apply_initialization(self) -> None:
        try:
            mode = InitializationMode(self.initialization_mode.currentText())
        except ValueError:
            QMessageBox.warning(
                self, "Initialization validation", "Unsupported initialization mode"
            )
            return
        field = self.initialization_field.text().strip()
        value = (
            self._real_value(self.initialization_value)
            if mode is InitializationMode.UNIFORM
            else None
        )
        spec = InitializationSpec(mode, field, value)
        try:
            spec.validate()
        except ValueError as exc:
            QMessageBox.warning(self, "Initialization validation", str(exc))
            return
        existing = self.case.physics.get("initialization", {})
        values = dict(existing) if isinstance(existing, dict) else {}
        values.update({"mode": mode.value, "field": spec.field, "value": spec.value})
        self.case.physics["initialization"] = values
        self.changed.emit()
