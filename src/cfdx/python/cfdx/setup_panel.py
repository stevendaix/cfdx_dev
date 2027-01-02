"""Contract-driven Qt setup editor for CFDX cases."""

from __future__ import annotations

import unicodedata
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

_MAX_DIAGNOSTICS = 4096
_MAX_PATCH_NAME_CHARS = 256
_MAX_CHOICE_CHARS = 4096
_UNCLEAN_CATEGORIES = frozenset({"Cc", "Cf", "Cs", "Zl", "Zp"})


def _exact_text(value: object) -> str | None:
    """Exact ``str`` copy of a string, read through the C slot.

    A subclass may carry hostile ``strip``/``__hash__``/``__eq__`` hooks;
    normalizing once at the boundary means every later check, lookup and
    stored field only sees an exact ``str`` (legitimate subclasses, str
    enums included, keep their text).
    """
    if not isinstance(value, str):
        return None
    return str.__str__(value)


def _is_clean_text(value: object, max_chars: int) -> bool:
    exact = _exact_text(value)
    return (
        exact is not None
        and bool(exact.strip())
        and len(exact) <= max_chars
        and not any(unicodedata.category(char) in _UNCLEAN_CATEGORIES for char in exact)
    )


def _bounded_message(exc: BaseException) -> str:
    """Bounded, non-blank message from a sub-validator or hostile error."""
    try:
        message = str(exc)
    except Exception:  # noqa: BLE001 - hostile __str__
        message = ""
    message = message.strip()
    if not message:
        return exc.__class__.__name__
    return message if len(message) <= 512 else message[:509] + "..."


def _snapshot_dict(value: object) -> dict | None:
    """Exact dict copy of a dict, read through the C slots.

    String keys are normalized to exact ``str`` so later lookups never run
    subclass hooks; a hostile key hash/eq is a clean rejection. Non-text
    keys are preserved (stored patch metadata may carry them).
    """
    if not isinstance(value, dict):
        return None
    try:
        snapshot: dict = {}
        for key in dict.__iter__(value):
            exact_key = _exact_text(key)
            snapshot[exact_key if exact_key is not None else key] = dict.__getitem__(
                value, key
            )
        return snapshot
    except Exception:  # noqa: BLE001 - hostile key hash/eq
        return None


def _snapshot_sequence(value: object) -> list | None:
    """Exact list copy of a list/tuple, read through the C slots."""
    if isinstance(value, list):
        getter, length = list.__getitem__, list.__len__(value)
    elif isinstance(value, tuple):
        getter, length = tuple.__getitem__, tuple.__len__(value)
    else:
        return None
    try:
        items = [getter(value, index) for index in range(length)]
    except Exception:  # noqa: BLE001 - hostile element access
        return None
    return [
        exact if (exact := _exact_text(item)) is not None else item for item in items
    ]


class CaseSetupPanel(QWidget):
    """Thin Qt adapter over the shared headless setup contracts."""

    changed = Signal()

    def __init__(self, case: Case, parent: QWidget | None = None) -> None:
        # Validate (and normalize the case sections) before constructing
        # any widget, so a rejected case leaves no half-built panel behind.
        snapshots = self._validate_case(case)
        self._normalize_sections(case, snapshots)
        super().__init__(parent)
        self.case = case
        self._physics_fields_model: str | None = None
        self._physics_error_active = False
        self._boundary_matrix_name: str | None = None
        self._loading_boundary = False
        # Load errors (physics/material/initialization) and validation
        # diagnostics share the summary label; tracking them separately
        # keeps one from silently overwriting the other.
        self._load_errors: dict[str, str] = {}
        self._diagnostics_summary: tuple[str, str] | None = None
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
        boundaries = self._sections_snapshot()["boundaries"]
        if boundaries:
            # Show the first stored patch, as set_case does, instead of
            # blank editors describing no patch at all.
            self._show_boundary_row(next(iter(boundaries)))

    @staticmethod
    def _validate_case(case: Case) -> dict[str, dict]:
        if not isinstance(case, Case):
            raise TypeError("case must be a Case")
        snapshots: dict[str, dict] = {}
        for attribute in ("physics", "materials", "boundaries"):
            try:
                mapping = getattr(case, attribute)
            except Exception:  # noqa: BLE001 - hostile property
                raise ValueError(
                    f"case.{attribute} must be a mapping with text keys"
                ) from None
            snapshot = _snapshot_dict(mapping)
            if snapshot is None or any(type(key) is not str for key in snapshot):
                raise ValueError(f"case.{attribute} must be a mapping with text keys")
            snapshots[attribute] = snapshot
        return snapshots

    @staticmethod
    def _normalize_sections(case: Case, snapshots: dict[str, dict]) -> None:
        """Replace dict-subclass sections by their exact snapshots.

        Same boundary rule as ``Case._section``: the stored contents are
        what gets read and mutated, subclass hooks never run, and a
        str-subclass key cannot shadow the exact key an apply writes.
        """
        for attribute, snapshot in snapshots.items():
            try:
                current = getattr(case, attribute)
            except Exception:  # noqa: BLE001 - hostile property
                raise ValueError(
                    f"case.{attribute} must be a mapping with text keys"
                ) from None
            if type(current) is dict and all(
                type(key) is str for key in dict.__iter__(current)
            ):
                continue
            try:
                setattr(case, attribute, snapshot)
            except Exception:  # noqa: BLE001 - hostile setter
                raise ValueError(
                    f"case.{attribute} must be a mapping with text keys"
                ) from None

    def _sections_snapshot(self) -> dict[str, dict]:
        return self._validate_case(self.case)

    def _sections_or_warn(self, title: str) -> dict[str, dict] | None:
        try:
            return self._sections_snapshot()
        except (TypeError, ValueError) as exc:
            QMessageBox.warning(self, title, _bounded_message(exc))
            return None

    def _live_section(self, attribute: str, snapshot: dict) -> dict:
        """Live exact-dict section to mutate, normalizing a subclass first."""
        self._normalize_sections(self.case, {attribute: snapshot})
        return getattr(self.case, attribute)

    def _refresh_summary(self) -> None:
        if type(self.validation_summary) is not QLabel:
            raise TypeError("validation_summary must be a QLabel")
        parts: list[str] = []
        state = ""
        if self._diagnostics_summary is not None:
            parts.append(self._diagnostics_summary[0])
            state = self._diagnostics_summary[1]
        for key in ("physics", "material", "initialization"):
            message = self._load_errors.get(key)
            if message:
                parts.append(message)
                state = "error"
        self.validation_summary.setText(
            "; ".join(parts) if parts else "No validation diagnostics"
        )
        self._set_validation_state(self.validation_summary, state)

    def _set_load_error(self, key: str, message: str | None) -> None:
        if message is None:
            self._load_errors.pop(key, None)
        else:
            self._load_errors[key] = message
        self._physics_error_active = "physics" in self._load_errors
        self._refresh_summary()

    def _validate_widgets(self, names: tuple[str, ...] | None = None) -> None:
        # Validate the widgets before touching any of them: a replaced
        # widget otherwise failed halfway through a refresh or apply,
        # leaving editors, case and feedback describing different states.
        widget_types = {
            "validation_summary": QLabel,
            "tabs": QTabWidget,
            "physics_model": QComboBox,
            "physics_enabled": QCheckBox,
            "physics_button": QPushButton,
            "physics_fields_form": QFormLayout,
            "material_name": QLineEdit,
            "material_density": QDoubleSpinBox,
            "material_viscosity": QDoubleSpinBox,
            "material_cp": QDoubleSpinBox,
            "material_conductivity": QDoubleSpinBox,
            "material_button": QPushButton,
            "boundary_list": QListWidget,
            "boundary_search": QLineEdit,
            "boundary_preset": QComboBox,
            "boundary_preset_button": QPushButton,
            "boundary_note": QLabel,
            "boundary_name": QLineEdit,
            "boundary_type": QComboBox,
            "boundary_field": QComboBox,
            "boundary_scalar_type": QComboBox,
            "boundary_value": QDoubleSpinBox,
            "boundary_gradient": QDoubleSpinBox,
            "boundary_x": QDoubleSpinBox,
            "boundary_y": QDoubleSpinBox,
            "boundary_z": QDoubleSpinBox,
            "boundary_button": QPushButton,
            "boundary_field_remove_button": QPushButton,
            "boundary_matrix": QTableWidget,
            "boundary_advice": QLabel,
            "boundary_value_label": QLabel,
            "boundary_gradient_label": QLabel,
            "boundary_remove_button": QPushButton,
            "initialization_mode": QComboBox,
            "initialization_field": QLineEdit,
            "initialization_value": QDoubleSpinBox,
            "initialization_button": QPushButton,
        }
        for name, widget_type in widget_types.items():
            if names is not None and name not in names:
                continue
            if type(getattr(self, name, None)) is not widget_type:
                raise TypeError(f"{name} must be a {widget_type.__name__}")
        if names is None or "physics_fields" in names:
            fields = getattr(self, "physics_fields", None)
            if type(fields) is not dict or any(
                type(key) is not str or type(widget) not in (QDoubleSpinBox, QComboBox)
                for key, widget in fields.items()
            ):
                raise TypeError("physics_fields must map names to editors")

    def _validate_state(self) -> None:
        model = getattr(self, "_physics_fields_model", None)
        if model is not None and (
            type(model) is not str or model not in {spec.key for spec in PHYSICS_SPECS}
        ):
            raise TypeError("physics fields model is corrupt")
        if type(getattr(self, "_loading_boundary", None)) is not bool:
            raise TypeError("boundary loading state is corrupt")
        matrix_name = getattr(self, "_boundary_matrix_name", None)
        if matrix_name is not None and type(matrix_name) is not str:
            raise TypeError("boundary matrix state is corrupt")
        load_errors = getattr(self, "_load_errors", None)
        if type(load_errors) is not dict or any(
            type(key) is not str or type(message) is not str
            for key, message in load_errors.items()
        ):
            raise TypeError("load error state is corrupt")
        summary = getattr(self, "_diagnostics_summary", None)
        if summary is not None and (
            type(summary) is not tuple
            or len(summary) != 2
            or any(type(part) is not str for part in summary)
        ):
            raise TypeError("diagnostics summary state is corrupt")

    @staticmethod
    def _finite_real(value: object, name: str) -> float:
        if isinstance(value, bool) or not isinstance(value, (int, float)):
            raise ValueError(f"{name} must be a finite number")  # noqa: TRY004
        try:
            # C slots: a hostile subclass __float__ must not leak a raw
            # RuntimeError; a legitimate subclass (numpy float64 included)
            # keeps its exact stored value.
            number = (
                float.__float__(value)
                if isinstance(value, float)
                else int.__float__(value)
            )
        except (OverflowError, ValueError):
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
        if type(box) is not QDoubleSpinBox:
            raise TypeError("editor must be a QDoubleSpinBox")
        exact = cls._finite_real(value, name)
        box.setProperty("cfdxLoading", True)
        try:
            box.setValue(exact)
        finally:
            box.setProperty("cfdxLoading", False)
        box.setProperty("cfdxExactValue", exact if box.value() != exact else None)

    @classmethod
    def _real_value(cls, box: QDoubleSpinBox) -> float:
        if type(box) is not QDoubleSpinBox:
            raise TypeError("editor must be a QDoubleSpinBox")
        exact = box.property("cfdxExactValue")
        if exact is not None:
            # A tampered exact-value property must not smuggle inf/nan or
            # text into the case; only _set_real writes it, finitely.
            return cls._finite_real(exact, "value")
        return cls._finite_real(box.value(), "value")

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
        if type(box) is not QComboBox:
            raise TypeError("editor must be a QComboBox")
        exact = _exact_text(text)
        if exact is None:
            raise TypeError("combo text must be text")
        if box.findText(exact) < 0:
            box.addItem(exact)
        box.setCurrentText(exact)

    @staticmethod
    def _combo_text(box: QComboBox) -> str:
        if type(box) is not QComboBox:
            raise TypeError("editor must be a QComboBox")
        exact = _exact_text(box.currentText())
        return exact if exact is not None else ""

    @staticmethod
    def _line_text(editor: QLineEdit) -> str:
        if type(editor) is not QLineEdit:
            raise TypeError("editor must be a QLineEdit")
        exact = _exact_text(editor.text())
        return exact if exact is not None else ""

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
        if type(form) is not QFormLayout:
            raise TypeError("physics_fields_form must be a QFormLayout")
        while form.count():
            item = form.takeAt(0)
            widget = item.widget()
            if widget is not None:
                widget.deleteLater()

    def _physics_load_error(self, model: str, message: str) -> None:
        # The previous model's editors stay on screen; applying them into
        # the selected model would corrupt it, so apply is blocked until a
        # model loads cleanly again.
        self._validate_widgets(("physics_button", "validation_summary"))
        self._physics_fields_model = None
        self.physics_button.setEnabled(False)
        label = model if len(model) <= 256 else model[:253] + "..."
        self._set_load_error(
            "physics",
            f"Physics settings for {label!r} could not be loaded: {message}",
        )

    def _rebuild_physics_fields(self, model: str) -> None:
        exact_model = _exact_text(model)
        if exact_model is None:
            raise TypeError("physics model must be text")
        model = exact_model
        self._validate_widgets(
            (
                "physics_model",
                "physics_enabled",
                "physics_button",
                "physics_fields_form",
                "validation_summary",
            )
        )
        spec = next((item for item in PHYSICS_SPECS if item.key == model), None)
        if spec is None:
            self._physics_load_error(model, "unknown physics model")
            return
        try:
            physics = self._sections_snapshot()["physics"]
        except (TypeError, ValueError) as exc:
            self._physics_load_error(model, _bounded_message(exc))
            return
        stored = physics.get(model, {})
        try:
            current = _snapshot_dict(stored)
            if current is None:
                raise ValueError("settings must be a mapping")
            # A model absent from the case is disabled; a stored mapping
            # without "enabled" follows the schema default (enabled).
            enabled = current.get("enabled", model in physics)
            if type(enabled) is not bool:
                raise ValueError("enabled must be true or false")
            normalized: dict[str, object] = {}
            if model == "turbulence":
                normalized = turbulence_model_from_case(current)
                for key in ("family", "wall_treatment", "model"):
                    if not _is_clean_text(normalized.get(key), _MAX_CHOICE_CHARS):
                        raise ValueError(f"{key} must be clean text")
                    normalized[key] = _exact_text(normalized[key])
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
                    if not _is_clean_text(value, _MAX_CHOICE_CHARS):
                        raise ValueError(f"{field.name} must be clean text")
                    field_values[field.name] = _exact_text(value)
        except (ValueError, KeyError, TypeError) as exc:
            self._physics_load_error(model, _bounded_message(exc))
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
        self._set_load_error("physics", None)
        self.physics_enabled.setChecked(enabled)
        self._update_physics_dependencies()

    def _filter_turbulence_models(
        self, preferred: str | None = None, *, preserve: bool = False
    ) -> None:
        if preferred is not None and _exact_text(preferred) is None:
            raise TypeError("preferred turbulence model must be text")
        self._validate_widgets(("physics_fields",))
        box = self.physics_fields.get("model")
        family_box = self.physics_fields.get("family")
        if type(box) is not QComboBox or type(family_box) is not QComboBox:
            return
        family = self._combo_text(family_box).lower()
        choices = [
            item.key
            for item in TURBULENCE_CATALOG
            if item.status.value == "solver_ready" and item.family.value == family
        ]
        current = (
            _exact_text(preferred) if preferred is not None else self._combo_text(box)
        )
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
        spec = next((item for item in PHYSICS_SPECS if item.key == model), None)
        if spec is None:
            return ()
        try:
            physics = self._sections_snapshot()["physics"]
        except (TypeError, ValueError):
            # Dependencies cannot be verified: gate enabling, while still
            # allowing an enabled model to be unchecked.
            return tuple(
                dependency for dependency in spec.requires if dependency != model
            )
        enabled_models = set()
        for key, value in physics.items():
            settings = _snapshot_dict(value)
            if settings is not None and settings.get("enabled") is True:
                enabled_models.add(key)
        return tuple(
            dependency
            for dependency in spec.requires
            if dependency not in enabled_models and dependency != model
        )

    def _update_physics_dependencies(self) -> None:
        self._validate_widgets(("physics_model", "physics_enabled"))
        model = self._combo_text(self.physics_model)
        missing = self._missing_physics_dependencies(model)
        # A model enabled without its dependencies can always be unchecked;
        # only checking it is gated.
        self.physics_enabled.setEnabled(not missing or self.physics_enabled.isChecked())
        self.physics_enabled.setToolTip(
            "Enable required models first: " + ", ".join(missing) if missing else ""
        )

    def _apply_physics(self) -> None:
        self._validate_widgets(
            (
                "physics_model",
                "physics_enabled",
                "physics_button",
                "physics_fields",
                "validation_summary",
            )
        )
        self._validate_state()
        model = self._combo_text(self.physics_model)
        if self._physics_fields_model != model:
            QMessageBox.warning(
                self,
                "Physics settings",
                f"Settings for {model!r} could not be loaded; "
                "fix the stored values before applying.",
            )
            return
        sections = self._sections_or_warn("Physics settings")
        if sections is None:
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
        existing = _snapshot_dict(sections["physics"].get(model, {}))
        if existing is None:
            QMessageBox.warning(
                self, "Physics settings", "Stored settings must be a mapping"
            )
            return
        # Staged keys the editor does not show survive an apply.
        values: dict[str, object] = dict(existing)
        values["enabled"] = self.physics_enabled.isChecked()
        spec = next(item for item in PHYSICS_SPECS if item.key == model)
        try:
            for field in spec.fields:
                widget = self.physics_fields.get(field.name)
                if field.kind is ParameterType.REAL:
                    if type(widget) is not QDoubleSpinBox:
                        raise TypeError(f"{field.name} editor is corrupt")
                    values[field.name] = self._real_value(widget)
                else:
                    if type(widget) is not QComboBox:
                        raise TypeError(f"{field.name} editor is corrupt")
                    choice = self._combo_text(widget)
                    if not _is_clean_text(choice, _MAX_CHOICE_CHARS):
                        raise ValueError(f"{field.name} must be clean text")
                    values[field.name] = choice
            if model == "turbulence":
                for key in ("family", "wall_treatment"):
                    widget = self.physics_fields.get(key)
                    if type(widget) is not QComboBox:
                        raise TypeError(f"{key} editor is corrupt")
                    choice = self._combo_text(widget)
                    if not _is_clean_text(choice, _MAX_CHOICE_CHARS):
                        raise ValueError(f"{key} must be clean text")
                    values[key] = choice
        except TypeError:
            raise
        except ValueError as exc:
            QMessageBox.warning(self, "Physics settings", _bounded_message(exc))
            return
        if model == "turbulence":
            if not values.get("model"):
                QMessageBox.warning(
                    self,
                    "Turbulence selection",
                    "No solver-ready turbulence model is available "
                    "for the selected family.",
                )
                return
            try:
                validated = validate_turbulence_selection(values)
            except (ValueError, KeyError, TypeError) as exc:
                QMessageBox.warning(self, "Turbulence selection", _bounded_message(exc))
                return
            snapshot = _snapshot_dict(validated)
            if snapshot is None:
                QMessageBox.warning(
                    self, "Turbulence selection", "Invalid turbulence selection"
                )
                return
            values = snapshot
        try:
            self._live_section("physics", sections["physics"])[model] = values
        except ValueError as exc:
            QMessageBox.warning(self, "Physics settings", _bounded_message(exc))
            return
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
        self._validate_widgets(
            (
                "material_name",
                "material_density",
                "material_viscosity",
                "material_cp",
                "material_conductivity",
                "validation_summary",
            )
        )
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
        try:
            materials = self._sections_snapshot()["materials"]
        except (TypeError, ValueError) as exc:
            self.material_name.setText("")
            self.material_name.setToolTip("")
            for key, editor in editors.items():
                self._set_real(editor, defaults[key], key)
            self._set_load_error(
                "material", f"Material could not be loaded: {_bounded_message(exc)}"
            )
            return
        if not materials:
            self.material_name.setText("")
            self.material_name.setToolTip("")
            for key, editor in editors.items():
                self._set_real(editor, defaults[key], key)
            self._set_load_error("material", None)
            return
        name = next(iter(materials))
        stored = _snapshot_dict(materials[name])
        error: str | None = None
        try:
            if not _is_clean_text(name, 1024) or name != name.strip():
                raise ValueError("material name must be clean bounded text")
            if stored is None:
                raise ValueError("material settings must be a mapping")
            values = {
                key: self._finite_real(stored.get(key, default), key)
                for key, default in defaults.items()
            }
        except ValueError as exc:
            error = f"Material {name!r} could not be loaded: {_bounded_message(exc)}"
            values = defaults
        self.material_name.setText(name)
        self.material_name.setToolTip(
            f"Editing the first of {len(materials)} stored materials"
            if len(materials) > 1
            else ""
        )
        for key, editor in editors.items():
            self._set_real(editor, values[key], key)
        self._set_load_error("material", error)

    def _reset_initialization_editors(self) -> None:
        self.initialization_mode.setCurrentText(InitializationMode.UNIFORM.value)
        self.initialization_field.setText("U")
        self._set_real(self.initialization_value, 0.0, "value")
        self.initialization_value.setEnabled(True)

    def _load_initialization(self) -> None:
        """Show the stored initialization instead of unrelated defaults."""
        self._validate_widgets(
            (
                "initialization_mode",
                "initialization_field",
                "initialization_value",
                "validation_summary",
            )
        )
        try:
            physics = self._sections_snapshot()["physics"]
        except (TypeError, ValueError) as exc:
            self._reset_initialization_editors()
            self._set_load_error(
                "initialization",
                f"Initialization could not be loaded: {_bounded_message(exc)}",
            )
            return
        stored = physics.get("initialization")
        if stored is None:
            self._reset_initialization_editors()
            self._set_load_error("initialization", None)
            return
        try:
            snapshot = _snapshot_dict(stored)
            if snapshot is None:
                raise ValueError("initialization must be a mapping")
            mode = InitializationMode(_exact_text(snapshot.get("mode")))
            field = _exact_text(snapshot.get("field"))
            raw_value = snapshot.get("value")
            # Older panels stored value=None for field mode; that is the
            # absence of a value, not a declared one. Any other declared
            # value in field mode, a missing field, or a missing uniform
            # value is judged by the shared spec instead of being
            # silently invented here.
            spec_value = (
                None
                if mode is InitializationMode.FIELD and raw_value is None
                else raw_value
            )
            spec = InitializationSpec(mode, field, spec_value)  # type: ignore[arg-type]
            spec.validate()
            value = (
                self._finite_real(spec.value, "value")
                if spec.value is not None
                else 0.0
            )
        except (ValueError, KeyError, TypeError) as exc:
            # Reset to defaults: leaving the previous case's editors live
            # would let an apply write stale values into this case.
            self._reset_initialization_editors()
            self._set_load_error(
                "initialization",
                f"Initialization could not be loaded: {_bounded_message(exc)}",
            )
            return
        self.initialization_mode.setCurrentText(mode.value)
        self.initialization_field.setText(spec.field)
        self._set_real(self.initialization_value, value, "value")
        self.initialization_value.setEnabled(mode is InitializationMode.UNIFORM)
        self._set_load_error("initialization", None)

    def set_case(self, case: Case) -> None:
        self._validate_widgets()
        self._validate_state()
        snapshots = self._validate_case(case)  # reject before losing the current case
        self._normalize_sections(case, snapshots)
        self.case = case
        # Diagnostics and load errors of the previous case are stale; the
        # reloads below re-report whatever the new case cannot load.
        self._diagnostics_summary = None
        self._load_errors = {}
        self._refresh_summary()
        self._rebuild_physics_fields(self._combo_text(self.physics_model))
        self._load_material()
        self._load_initialization()
        self._refresh_boundaries()
        boundaries = snapshots["boundaries"]
        current_name = self._line_text(self.boundary_name).strip()
        if current_name in boundaries:
            self._load_boundary(current_name)
            self._select_boundary_row(current_name)
        elif boundaries:
            self._show_boundary_row(next(iter(boundaries)))
        else:
            self.boundary_name.setText("")
            self._refresh_boundary_matrix()
            self._update_boundary_guidance()

    def _select_boundary_row(self, name: str) -> None:
        """Select the list row for ``name`` without reloading the patch."""
        rows = self.boundary_list.findItems(name, Qt.MatchFlag.MatchExactly)
        if not rows:
            return
        if rows[0].isHidden():
            self.boundary_search.setText("")
        blocked = self.boundary_list.blockSignals(True)
        try:
            self.boundary_list.setCurrentItem(rows[0])
        finally:
            self.boundary_list.blockSignals(blocked)

    def _show_boundary_row(self, name: str) -> None:
        rows = self.boundary_list.findItems(name, Qt.MatchFlag.MatchExactly)
        if rows and rows[0].isHidden():
            self.boundary_search.setText("")
        if rows:
            # Selecting the row loads the patch through the list signal;
            # a patch that fails to load keeps the previous editors and
            # explains itself in the boundary note.
            self.boundary_list.setCurrentItem(rows[0])
            if self._line_text(self.boundary_name).strip() == name:
                self._select_boundary_row(name)
        else:
            self._load_boundary(name)

    def select_mesh_patch(self, name: str) -> None:
        """Route a mesh patch pick into the Boundaries tab.

        ``gui.py`` calls this for every patch selection in the 3D view.
        A configured patch is loaded into the editors; an unconfigured
        one is named ready to apply, without committing anything.
        """
        exact = _exact_text(name)
        if exact is None or not exact.strip():
            raise ValueError("mesh patch name must be text")
        patch = exact.strip()
        self._validate_widgets()
        self._validate_state()
        boundaries = self._sections_snapshot()["boundaries"]
        self.tabs.setCurrentIndex(2)
        if patch in boundaries:
            self._show_boundary_row(patch)
            return
        self.boundary_name.setText(patch)
        self.boundary_list.clearSelection()
        self.boundary_list.setCurrentRow(-1)
        self._refresh_boundary_matrix()
        self._update_boundary_guidance()
        if not _is_clean_text(patch, _MAX_PATCH_NAME_CHARS):
            self.boundary_note.setText(
                f"Mesh patch {patch!r} cannot be stored as a boundary name: "
                "names must be clean text of at most "
                f"{_MAX_PATCH_NAME_CHARS} characters"
            )
            self._set_validation_state(self.boundary_note, "warning")

    @staticmethod
    def _set_validation_state(widget: QWidget, state: str) -> None:
        """Apply a semantic validation state through the shared Qt stylesheet."""
        if not isinstance(widget, QWidget):
            raise TypeError("widget must be a QWidget")
        if type(state) is not str:
            raise TypeError("validation state must be text")
        widget.setProperty("validationState", state)
        style = widget.style()
        style.unpolish(widget)
        style.polish(widget)
        widget.update()

    def set_diagnostics(self, diagnostics) -> None:
        """Show feedback, select the relevant tab, and highlight its editor."""
        self._validate_widgets()
        self._validate_state()
        if diagnostics is None or isinstance(diagnostics, (str, bytes, dict)):
            raise TypeError("diagnostics must be an iterable of entries")
        entries: list[tuple[str, str, str, str]] = []
        try:
            for item in diagnostics:
                entries.append(item)
                if len(entries) > _MAX_DIAGNOSTICS:
                    break
        except Exception:  # noqa: BLE001 - hostile iterator is invalid input
            raise TypeError("diagnostics must be an iterable of entries") from None
        if len(entries) > _MAX_DIAGNOSTICS:
            raise ValueError("diagnostics has too many entries")
        # Validate and snapshot everything before clearing the previous
        # feedback, so a malformed diagnostic cannot leave a half-cleared
        # panel or leak a raw error from a hostile attribute.
        snapshot: list[tuple[str, str, str, str]] = []
        for item in entries:
            try:
                severity = _exact_text(getattr(item, "severity", None))
                code = _exact_text(getattr(item, "code", None))
                message = _exact_text(getattr(item, "message", None))
                path = _exact_text(getattr(item, "path", None))
            except Exception:  # noqa: BLE001 - hostile property
                raise ValueError(
                    "each diagnostic needs severity, code, message and path"
                ) from None
            if (
                severity not in {"info", "warning", "error"}
                or code is None
                or not _is_clean_text(code, 256)
                or message is None
                or not message.strip()
                or len(message) > 16384
                or path is None
                or len(path) > 4096
                or any(
                    unicodedata.category(char) in _UNCLEAN_CATEGORIES for char in path
                )
            ):
                raise ValueError(
                    "each diagnostic needs severity, code, message and path"
                )
            snapshot.append((severity, code, message, path))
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
        for widget in widgets:
            self._set_validation_state(widget, "")
            widget.setToolTip("")

        if not snapshot:
            self._diagnostics_summary = None
            self._refresh_summary()
            return

        errors = sum(severity == "error" for severity, *_ in snapshot)
        warnings = sum(severity == "warning" for severity, *_ in snapshot)
        infos = len(snapshot) - errors - warnings
        counts = f"{errors} error(s), {warnings} warning(s)"
        if infos:
            counts += f", {infos} info"
        self._diagnostics_summary = (
            f"Validation: {counts}"
            + " — "
            + "; ".join(message for _severity, _code, message, _path in snapshot[:3]),
            "error" if errors else "warning" if warnings else "",
        )
        self._refresh_summary()
        rank = {"info": 0, "warning": 1, "error": 2}
        highlighted: dict[int, int] = {}
        first_target: tuple[QWidget, int] | None = None
        first_error_target: tuple[QWidget, int] | None = None
        for severity, code, message, path in snapshot:
            target, tab_index = self._diagnostic_target(path)
            if target is None:
                continue
            if first_target is None:
                first_target = (target, tab_index)
            if severity == "error" and first_error_target is None:
                first_error_target = (target, tab_index)
            previous = target.toolTip()
            line = f"{code}: {message}"
            target.setToolTip(f"{previous}\n{line}" if previous else line)
            if rank[severity] >= highlighted.get(id(target), -1):
                highlighted[id(target)] = rank[severity]
                self._set_validation_state(
                    target,
                    "error"
                    if severity == "error"
                    else "warning"
                    if severity == "warning"
                    else "",
                )
        # Resolving a target may switch the physics model or patch and
        # surface a load error; the summary must show both.
        self._refresh_summary()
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
                spec = next((item for item in PHYSICS_SPECS if item.key == model), None)
                if spec is None:
                    # Never highlight the current model's editor for a
                    # diagnostic about a different, unknown model.
                    return None, 0
                expected = {item.name for item in spec.fields}
                if model == "turbulence":
                    expected |= {"family", "wall_treatment"}
                if field not in expected:
                    # A missing field has no editor; do not switch models
                    # (or mark another field) for it.
                    return None, 0
                if model != self._combo_text(self.physics_model):
                    self.physics_model.setCurrentText(model)
                if self._physics_fields_model != model:
                    return None, 0
                return self.physics_fields.get(field), 0
            return None, 0
        if parts[:1] == ["materials"]:
            displayed = self._line_text(self.material_name).strip()
            name = None
            field = None
            # Material names may contain dots: match the longest stored
            # or displayed name.
            try:
                known = set(self._sections_snapshot()["materials"])
            except (TypeError, ValueError):
                known = set()
            if displayed:
                known.add(displayed)
            for end in range(len(parts), 1, -1):
                candidate = ".".join(parts[1:end])
                if candidate in known:
                    name = candidate
                    field = parts[end] if end < len(parts) else None
                    break
            if name is None and len(parts) >= 2:
                name = parts[1]
                field = parts[2] if len(parts) >= 3 else None
            if name is not None and displayed and name != displayed:
                # The editors show a different material; marking them for
                # this diagnostic would blame the wrong values. With no
                # material displayed, the editors are the creation target.
                return None, 1
            if name is not None and not displayed:
                return self.material_name, 1
            material_widgets = {
                "density": self.material_density,
                "dynamic_viscosity": self.material_viscosity,
                "cp": self.material_cp,
                "conductivity": self.material_conductivity,
            }
            return material_widgets.get(field, self.material_name), 1
        if parts[:1] == ["boundaries"]:
            # Patch names may contain dots: match the longest stored name.
            try:
                boundaries = self._sections_snapshot()["boundaries"]
            except (TypeError, ValueError):
                boundaries = {}
            name = None
            field = None
            for end in range(len(parts), 1, -1):
                candidate = ".".join(parts[1:end])
                if candidate in boundaries:
                    name = candidate
                    field = parts[end] if end < len(parts) else None
                    break
            if name is None and len(parts) >= 2:
                name = parts[1]
                field = parts[2] if len(parts) >= 3 else None
            if name is not None and name in boundaries:
                self._show_boundary_row(name)
                if self._line_text(self.boundary_name).strip() != name:
                    # The patch could not be loaded; the editors still
                    # show another patch and must not be marked for it.
                    return None, 2
            elif self._line_text(self.boundary_name).strip() not in ("", name):
                return None, 2
            elif (
                name not in boundaries
                and not self._line_text(self.boundary_name).strip()
            ):
                return self.boundary_name, 2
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
        self._validate_widgets(
            (
                "material_name",
                "material_density",
                "material_viscosity",
                "material_cp",
                "material_conductivity",
                "material_button",
                "validation_summary",
            )
        )
        self._validate_state()
        name = self._line_text(self.material_name).strip()
        if not name:
            QMessageBox.warning(self, "Material", "Material name is required")
            return
        sections = self._sections_or_warn("Material validation")
        if sections is None:
            return
        try:
            material = MaterialSpec(
                name,
                self._real_value(self.material_density),
                self._real_value(self.material_viscosity),
                self._real_value(self.material_cp),
                self._real_value(self.material_conductivity),
            )
            material.validate()
        except ValueError as exc:
            QMessageBox.warning(self, "Material validation", _bounded_message(exc))
            return
        existing = _snapshot_dict(sections["materials"].get(name, {}))
        if existing is None:
            QMessageBox.warning(
                self, "Material validation", "Stored material must be a mapping"
            )
            return
        values = dict(existing)
        values.update(
            {
                "density": material.density,
                "dynamic_viscosity": material.dynamic_viscosity,
                "cp": material.cp,
                "conductivity": material.conductivity,
            }
        )
        try:
            self._live_section("materials", sections["materials"])[name] = values
        except ValueError as exc:
            QMessageBox.warning(self, "Material validation", _bounded_message(exc))
            return
        self._set_load_error("material", None)
        self.changed.emit()

    _BOUNDARY_WIDGETS = (
        "boundary_list",
        "boundary_search",
        "boundary_preset",
        "boundary_preset_button",
        "boundary_note",
        "boundary_name",
        "boundary_type",
        "boundary_field",
        "boundary_scalar_type",
        "boundary_value",
        "boundary_gradient",
        "boundary_x",
        "boundary_y",
        "boundary_z",
        "boundary_button",
        "boundary_field_remove_button",
        "boundary_matrix",
        "boundary_advice",
        "boundary_value_label",
        "boundary_gradient_label",
        "boundary_remove_button",
    )

    def _update_boundary_field_controls(self, field: str) -> None:
        exact = _exact_text(field)
        if exact is None:
            raise TypeError("boundary field must be text")
        if exact not in FIELD_SPECS:
            raise ValueError(f"unsupported field: {exact!r}")
        field = exact
        self._validate_widgets(self._BOUNDARY_WIDGETS)
        vector = field == "velocity"
        for box in (self.boundary_x, self.boundary_y, self.boundary_z):
            box.setVisible(vector)
        self.boundary_value.setVisible(not vector)
        self.boundary_gradient.setVisible(not vector)
        blocked = self.boundary_scalar_type.blockSignals(True)
        try:
            previous = self._combo_text(self.boundary_scalar_type)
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
        self._validate_widgets(self._BOUNDARY_WIDGETS)
        kind = self._combo_text(self.boundary_type)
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
        selected = self._line_text(self.boundary_name).strip()
        try:
            boundaries = self._sections_snapshot()["boundaries"]
        except (TypeError, ValueError) as exc:
            self.boundary_note.setText(
                f"Stored boundaries could not be read: {_bounded_message(exc)}"
            )
            self._set_validation_state(self.boundary_note, "warning")
            return
        existing = _snapshot_dict(boundaries.get(selected, {}))
        if selected in boundaries and existing is None:
            self.boundary_note.setText(
                f"Stored patch {selected!r} is invalid: not a mapping"
            )
            self._set_validation_state(self.boundary_note, "warning")
        elif existing:
            try:
                supported, message = boundary_runtime_support(existing)
            except Exception as exc:  # noqa: BLE001 - hostile stored values
                supported, message = False, _bounded_message(exc)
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
        self._validate_widgets(self._BOUNDARY_WIDGETS)
        self._validate_state()
        name = self._line_text(self.boundary_name).strip()
        self.boundary_matrix.setRowCount(0)
        self._boundary_matrix_name = None
        self.boundary_field_remove_button.setEnabled(False)
        try:
            boundaries = self._sections_snapshot()["boundaries"]
        except (TypeError, ValueError) as exc:
            self.boundary_advice.setText(
                f"Invalid stored boundaries: {_bounded_message(exc)}"
            )
            return
        boundary = _snapshot_dict(boundaries.get(name))
        if boundary is not None:
            try:
                rows = field_rows(name, boundary)
            except Exception as exc:  # noqa: BLE001 - hostile stored values
                self.boundary_advice.setText(
                    f"Invalid stored boundary fields: {_bounded_message(exc)}"
                )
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
        try:
            advice = setup_advice(boundaries)
        except Exception as exc:  # noqa: BLE001 - hostile stored values
            self.boundary_advice.setText(
                f"Invalid stored boundaries: {_bounded_message(exc)}"
            )
            return
        self.boundary_advice.setText(
            "; ".join(advice) if advice else "No additional editor warnings"
        )

    def _selected_field_in_matrix(self) -> None:
        self._validate_widgets(self._BOUNDARY_WIDGETS)
        self._validate_state()
        row = self.boundary_matrix.currentRow()
        item = self.boundary_matrix.item(row, 0) if row >= 0 else None
        field = _exact_text(item.text()) if item is not None else None
        self.boundary_field_remove_button.setEnabled(
            field in FIELD_SPECS and self._boundary_matrix_name is not None
        )
        if field in FIELD_SPECS and field != self._combo_text(self.boundary_field):
            self.boundary_field.setCurrentText(field)

    def _boundary_names_or_warn(self, boundaries: dict) -> bool:
        if any(type(name) is not str for name in boundaries):
            QMessageBox.warning(
                self, "Boundary validation", "Boundary names must be text"
            )
            return False
        return True

    def _remove_boundary_field(self) -> None:
        self._validate_widgets(self._BOUNDARY_WIDGETS)
        self._validate_state()
        # The matrix row belongs to the patch it was built for, even if the
        # name editor has been edited since the row was selected.
        name = self._boundary_matrix_name
        if name is None:
            return
        sections = self._sections_or_warn("Boundary validation")
        if sections is None or not self._boundary_names_or_warn(sections["boundaries"]):
            return
        if name not in sections["boundaries"]:
            self._refresh_boundary_matrix()
            return
        if not _is_clean_text(name, _MAX_PATCH_NAME_CHARS) or name != name.strip():
            QMessageBox.warning(
                self,
                "Boundary validation",
                f"Stored patch {name!r} cannot be committed back: boundary "
                "names must be clean bounded text",
            )
            return
        row = self.boundary_matrix.currentRow()
        item = self.boundary_matrix.item(row, 0) if row >= 0 else None
        field = _exact_text(item.text()) if item is not None else None
        if field not in FIELD_SPECS:
            return
        response = QMessageBox.question(
            self,
            "Remove field condition",
            f"Remove {field!r} from patch {name!r}?",
            QMessageBox.StandardButton.Yes | QMessageBox.StandardButton.No,
            QMessageBox.StandardButton.No,
        )
        if response != QMessageBox.StandardButton.Yes:
            return
        stored = _snapshot_dict(sections["boundaries"][name])
        if stored is None:
            QMessageBox.warning(
                self, "Boundary validation", "Stored patch must be a mapping"
            )
            return
        try:
            new_boundary = remove_field_condition(stored, field)
        except Exception as exc:  # noqa: BLE001 - hostile stored values
            QMessageBox.warning(self, "Boundary validation", _bounded_message(exc))
            return
        try:
            # Positional mapping: ** would crash on metadata keys such as
            # "name" or a non-text key preserved in the stored patch.
            self.case.set_boundary(name, new_boundary)
        except (TypeError, ValueError) as exc:
            QMessageBox.warning(self, "Boundary validation", _bounded_message(exc))
            return
        self._load_boundary(name)
        self._refresh_boundary_matrix()
        self.changed.emit()

    def _filter_boundary_list(self, query: str) -> None:
        exact = _exact_text(query)
        if exact is None:
            return
        self._validate_widgets(("boundary_list",))
        needle = exact.casefold().strip()
        for row in range(self.boundary_list.count()):
            item = self.boundary_list.item(row)
            item.setHidden(needle not in item.text().casefold())

    def _select_boundary_preset(self) -> None:
        self._validate_widgets(self._BOUNDARY_WIDGETS)
        index = self.boundary_preset.currentData()
        if type(index) is not int or not 0 <= index < len(BOUNDARY_PRESETS):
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
        self._validate_widgets(self._BOUNDARY_WIDGETS)
        self._validate_state()
        name = self._line_text(self.boundary_name).strip()
        if not name:
            QMessageBox.warning(self, "Boundary", "Boundary name is required")
            return
        if not _is_clean_text(name, _MAX_PATCH_NAME_CHARS):
            # Judged here, before any confirmation or commit: the same
            # name would be rejected by set_boundary and by validation.
            QMessageBox.warning(
                self,
                "Boundary validation",
                "Boundary name must be clean text of at most "
                f"{_MAX_PATCH_NAME_CHARS} characters",
            )
            return
        sections = self._sections_or_warn("Boundary validation")
        if sections is None or not self._boundary_names_or_warn(sections["boundaries"]):
            return
        existing = _snapshot_dict(sections["boundaries"].get(name, {}))
        if existing is None:
            QMessageBox.warning(
                self,
                "Boundary validation",
                f"Stored patch {name!r} is invalid; remove it before recreating it.",
            )
            return
        kind = self._combo_text(self.boundary_type)
        changed_type = bool(existing and existing.get("type") != kind)
        try:
            values = apply_boundary_condition(
                existing,
                patch_type=kind,
                field=self._combo_text(self.boundary_field),
                mode=self._combo_text(self.boundary_scalar_type),
                value=self._real_value(self.boundary_value),
                gradient=self._real_value(self.boundary_gradient),
                velocity=(
                    self._real_value(self.boundary_x),
                    self._real_value(self.boundary_y),
                    self._real_value(self.boundary_z),
                ),
                allow_type_change=changed_type,
            )
        except Exception as exc:  # noqa: BLE001 - hostile stored values
            QMessageBox.warning(self, "Boundary validation", _bounded_message(exc))
            return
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
            # No partial update: the validated copy is committed only once.
            # Positional mapping: see _remove_boundary_field.
            self.case.set_boundary(name, values)
        except (TypeError, ValueError) as exc:
            QMessageBox.warning(self, "Boundary validation", _bounded_message(exc))
            return
        self._refresh_boundaries(select=name)
        self._update_boundary_guidance()
        self._refresh_boundary_matrix()
        self.changed.emit()

    def _remove_boundary(self) -> None:
        self._validate_widgets(self._BOUNDARY_WIDGETS)
        self._validate_state()
        item = self.boundary_list.currentItem()
        name = _exact_text(item.text()) if item is not None else None
        sections = self._sections_or_warn("Boundary validation")
        if sections is None:
            return
        if name is None or name not in sections["boundaries"]:
            # Resync every view, not just the list: the matrix may still
            # show a patch that no longer exists.
            self._refresh_boundaries()
            self._refresh_boundary_matrix()
            self._update_boundary_guidance()
            return
        response = QMessageBox.question(
            self,
            "Remove boundary",
            f"Remove patch configuration {name!r}?",
            QMessageBox.StandardButton.Yes | QMessageBox.StandardButton.No,
            QMessageBox.StandardButton.No,
        )
        if response != QMessageBox.StandardButton.Yes:
            return
        try:
            self._live_section("boundaries", sections["boundaries"]).pop(name, None)
        except ValueError as exc:
            QMessageBox.warning(self, "Boundary validation", _bounded_message(exc))
            return
        self._refresh_boundaries()
        self._refresh_boundary_matrix()
        self._update_boundary_guidance()
        self.changed.emit()

    def _refresh_boundaries(self, *, select: str | None = None) -> None:
        self._validate_widgets(("boundary_list", "boundary_search"))
        if select is not None and _exact_text(select) is None:
            raise TypeError("selected boundary must be text")
        selected = _exact_text(select) if select is not None else None
        if selected is None:
            current = self.boundary_list.currentItem()
            selected = _exact_text(current.text()) if current is not None else None
        boundaries = self._sections_snapshot()["boundaries"]
        names = list(boundaries)
        if any(type(name) is not str for name in names):
            raise ValueError("boundary names must be text")
        blocked = self.boundary_list.blockSignals(True)
        try:
            self.boundary_list.clear()
            self.boundary_list.addItems(names)
        finally:
            self.boundary_list.blockSignals(blocked)
        self._filter_boundary_list(self._line_text(self.boundary_search))
        if selected is not None:
            rows = self.boundary_list.findItems(selected, Qt.MatchFlag.MatchExactly)
            if rows:
                self.boundary_list.setCurrentItem(rows[0])

    def _validated_condition(
        self, boundary: dict, field: str
    ) -> tuple[str, tuple[float, float, float], float, float]:
        try:
            condition = condition_for_field(boundary, field)
        except Exception as exc:  # noqa: BLE001 - hostile stored values
            raise ValueError(_bounded_message(exc)) from None
        snapshot = _snapshot_dict(condition)
        if snapshot is None:
            raise ValueError("field condition must be a mapping")
        condition = snapshot
        # Switching to a not-yet-configured field must not inherit the last
        # field's mode. In particular, an inlet pressure preset must not leak
        # FIXED_VALUE into a newly selected temperature condition.
        mode = condition.get(
            "velocity_type" if field == "velocity" else "scalar_type", "ZERO_GRADIENT"
        )
        if not _is_clean_text(mode, _MAX_CHOICE_CHARS):
            raise ValueError(f"{field} condition type must be clean text")
        vector = _snapshot_sequence(condition.get("velocity_value", (0.0, 0.0, 0.0)))
        if vector is None or len(vector) != 3:
            raise ValueError("velocity_value must be an XYZ vector")
        components = tuple(
            self._finite_real(component, "velocity component") for component in vector
        )
        return (
            _exact_text(mode),  # type: ignore[return-value]
            components,  # type: ignore[return-value]
            self._finite_real(condition.get("value", 0.0), "value"),
            self._finite_real(condition.get("gradient", 0.0), "gradient"),
        )

    def _load_selected_field_condition(self) -> None:
        self._validate_widgets(self._BOUNDARY_WIDGETS)
        name = self._line_text(self.boundary_name).strip()
        try:
            boundaries = self._sections_snapshot()["boundaries"]
        except (TypeError, ValueError):
            return
        boundary = _snapshot_dict(boundaries.get(name))
        if boundary is None:
            return
        field = self._combo_text(self.boundary_field)
        if field not in FIELD_SPECS:
            self.boundary_note.setText(
                f"Stored condition on {name!r} could not be loaded: "
                f"unsupported field {field!r}"
            )
            self._set_validation_state(self.boundary_note, "warning")
            return
        try:
            mode, components, value, gradient = self._validated_condition(
                boundary, field
            )
        except ValueError as exc:
            self.boundary_note.setText(
                f"Stored {field} condition on {name!r} could not be loaded: "
                f"{_bounded_message(exc)}"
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
        exact = _exact_text(name)
        if exact is None:
            raise TypeError("boundary name must be text")
        name = exact
        self._validate_widgets(self._BOUNDARY_WIDGETS)
        self._validate_state()
        if not name or self._loading_boundary:
            return
        try:
            boundaries = self._sections_snapshot()["boundaries"]
        except (TypeError, ValueError) as exc:
            self.boundary_note.setText(
                f"Stored patch {name!r} could not be loaded: {_bounded_message(exc)}"
            )
            self._set_validation_state(self.boundary_note, "warning")
            return
        boundary = _snapshot_dict(boundaries.get(name))
        try:
            if boundary is None:
                raise ValueError("patch definition must be a mapping")
            kind = boundary.get("type", "wall")
            if not _is_clean_text(kind, _MAX_CHOICE_CHARS):
                raise ValueError("patch type must be clean text")
            kind = _exact_text(kind)
            stored_fields = boundary.get("fields")
            if isinstance(stored_fields, str):
                fields = [_exact_text(stored_fields)]
            elif stored_fields is None:
                fields = []
            else:
                fields = _snapshot_sequence(stored_fields)
                if fields is None:
                    raise ValueError("patch fields must be a list of field names")
            if any(type(field) is not str for field in fields):
                raise ValueError("patch fields must be field names")
            field = fields[0] if fields else "pressure"
            if field not in FIELD_SPECS:
                raise ValueError(f"unsupported field: {field!r}")
            # Validate the condition before touching any editor, so a broken
            # stored patch cannot half-replace the previous patch's values.
            self._validated_condition(boundary, field)
        except ValueError as exc:
            previous = self._line_text(self.boundary_name).strip()
            if previous and previous != name and previous in boundaries:
                rows = self.boundary_list.findItems(previous, Qt.MatchFlag.MatchExactly)
                if rows:
                    self._loading_boundary = True
                    try:
                        self.boundary_list.setCurrentItem(rows[0])
                    finally:
                        self._loading_boundary = False
            self.boundary_note.setText(
                f"Stored patch {name!r} could not be loaded: {_bounded_message(exc)}"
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
        self._validate_widgets(
            (
                "initialization_mode",
                "initialization_field",
                "initialization_value",
                "initialization_button",
                "validation_summary",
            )
        )
        self._validate_state()
        try:
            mode = InitializationMode(self._combo_text(self.initialization_mode))
        except ValueError:
            QMessageBox.warning(
                self, "Initialization validation", "Unsupported initialization mode"
            )
            return
        sections = self._sections_or_warn("Initialization validation")
        if sections is None:
            return
        field = self._line_text(self.initialization_field).strip()
        try:
            value = (
                self._real_value(self.initialization_value)
                if mode is InitializationMode.UNIFORM
                else None
            )
            spec = InitializationSpec(mode, field, value)
            spec.validate()
        except ValueError as exc:
            QMessageBox.warning(
                self, "Initialization validation", _bounded_message(exc)
            )
            return
        existing = _snapshot_dict(sections["physics"].get("initialization", {}))
        if existing is None:
            QMessageBox.warning(
                self,
                "Initialization validation",
                "Stored initialization must be a mapping",
            )
            return
        values = dict(existing)
        values.update({"mode": mode.value, "field": spec.field})
        if mode is InitializationMode.UNIFORM:
            values["value"] = spec.value
        else:
            # Field mode declares no value; storing value=None made the
            # stored definition unloadable by this very panel.
            values.pop("value", None)
        try:
            self._live_section("physics", sections["physics"])["initialization"] = (
                values
            )
        except ValueError as exc:
            QMessageBox.warning(
                self, "Initialization validation", _bounded_message(exc)
            )
            return
        self._set_load_error("initialization", None)
        self.changed.emit()
