"""Industrial Workbench tools: bounded data inspection and verified comparisons."""

from __future__ import annotations

import json
import unicodedata
from pathlib import Path

from PySide6.QtCore import QObject, QRunnable, QThreadPool, Signal
from PySide6.QtWidgets import (
    QFileDialog,
    QFormLayout,
    QHBoxLayout,
    QLabel,
    QLineEdit,
    QPlainTextEdit,
    QPushButton,
    QSpinBox,
    QTabWidget,
    QVBoxLayout,
    QWidget,
)

from .conservative_remap import conservative_box_remap
from .convex_polyhedral_remap import conservative_convex_remap
from .progressive_fields import stream_field_statistics
from .simulation_compare import compare_run_reports, compare_scalar_fields

# Input bounds mirror the downstream path/field validators (4096 clean
# characters); display bounds keep a worker result or failure from
# driving unbounded GUI text allocation.
_MAX_INPUT_CHARS = 4096
_MAX_ERROR_CHARS = 4096
_MAX_RESULT_CHARS = 65_536
_MAX_DIFFERENCE_CELLS = 250_000
_UNCLEAN_CATEGORIES = frozenset({"Cc", "Cf", "Cs", "Zl", "Zp"})


def _exact_text(value: object, max_chars: int) -> str | None:
    """Exact bounded ``str`` copy, or None for non-text/oversized input.

    Normalizing through the C encoder means a hostile ``str`` subclass
    cannot lie about its length or raise from later string operations.
    """
    if not isinstance(value, str) or str.__len__(value) > max_chars:
        return None
    try:
        return str.encode(value, "utf-8").decode("utf-8")
    except UnicodeEncodeError:
        return None


def _is_clean(text: str) -> bool:
    return not any(unicodedata.category(char) in _UNCLEAN_CATEGORIES for char in text)


def _clean_input(value: object) -> str | None:
    """Bounded clean input text, or None (empty/format/oversized)."""
    text = _exact_text(value, _MAX_INPUT_CHARS)
    if text is None or not text or not _is_clean(text):
        return None
    return text


def _valid_field(value: object) -> str | None:
    """Absolute /fields/... dataset path, as the downstream readers require."""
    text = _clean_input(value)
    if text is None:
        return None
    components = text.split("/")[1:] if text.startswith("/") else []
    if (
        len(components) < 2
        or components[0] != "fields"
        or any(component in ("", ".", "..") for component in components)
    ):
        return None
    return text


def _exact_int(value: object) -> int | None:
    """Exact ``int`` copy (bool rejected), or None for non-integers."""
    if isinstance(value, bool) or not isinstance(value, int):
        return None
    return int.__int__(value)


def _safe_error_text(error: object) -> str:
    """Bounded format-free failure text, even if ``__str__`` raises."""
    try:
        raw = error if isinstance(error, str) else str(error)
        if isinstance(raw, str) and str.__len__(raw) > _MAX_ERROR_CHARS:
            raw = str.__getitem__(raw, slice(0, _MAX_ERROR_CHARS))
        text = _exact_text(raw, _MAX_ERROR_CHARS)
    except Exception:  # noqa: BLE001 - hostile __str__ is just a failure
        text = None
    if text:
        cleaned = "".join(
            char
            if char == "\n" or unicodedata.category(char) not in _UNCLEAN_CATEGORIES
            else "\ufffd"
            for char in text
        ).strip()
        if cleaned:
            return cleaned
    name = _exact_text(type(error).__name__, 128)
    return name if name and _is_clean(name) else "Error"


class _Events(QObject):
    done = Signal(object, object)


class _Job(QRunnable):
    def __init__(self, callback):
        super().__init__()
        self.callback = callback
        self.events = _Events()

    def run(self):
        try:
            result = self.callback()
        except Exception as exc:  # noqa: BLE001
            # The panel must always hear back: a hostile __str__ or an
            # unbounded message must not kill the worker silently and
            # leave the job registered / comparison marked in flight.
            self.events.done.emit(None, _safe_error_text(exc))
        else:
            self.events.done.emit(result, None)


class IndustrialToolsPanel(QWidget):
    """Docks into Analyze; scientific computations never run in the GUI thread."""

    show_difference = Signal(str, str, str)
    volume_partition_requested = Signal(str, int, int, object)

    def __init__(self, parent=None):
        super().__init__(parent)
        self.setObjectName("workbench.industrial_tools")
        self._pool = QThreadPool.globalInstance()
        self._jobs = []
        self._last_report = None
        self._revisions = {}
        # Inputs of the last successful scalar comparison; the signed
        # difference is only offered for exactly those inputs.
        self._compared_inputs = None
        self._compared_cells = None
        self._comparison_in_flight = False
        layout = QVBoxLayout(self)
        self.tabs = QTabWidget(self)
        layout.addWidget(self.tabs)
        progressive = QWidget()
        form = QFormLayout(progressive)
        self.source_file = QLineEdit()
        self.field = QLineEdit("/fields/scalar/p")
        self.stats_text = QPlainTextEdit()
        self.stats_text.setReadOnly(True)
        self.stats_text.setPlaceholderText("Load an HDF5 field using bounded chunks.")
        row = QHBoxLayout()
        select = QPushButton("Open HDF5…")
        select.clicked.connect(lambda: self._choose(self.source_file))
        inspect = QPushButton("Inspect progressive field")
        inspect.clicked.connect(self.inspect)
        row.addWidget(select)
        row.addWidget(inspect)
        form.addRow("File", self.source_file)
        form.addRow("Scalar dataset", self.field)
        form.addRow(row)
        form.addRow(self.stats_text)
        self.tabs.addTab(progressive, "Large-field inspector")

        tile_tab = QWidget(self)
        vf = QFormLayout(tile_tab)
        self.volume_file = QLineEdit()
        self.volume_file.setPlaceholderText("Source native CFDX mesh HDF5")
        self.volume_start = QSpinBox()
        self.volume_start.setRange(0, 1_000_000_000)
        self.volume_count = QSpinBox()
        self.volume_count.setRange(1, 512)
        self.volume_count.setValue(128)
        self.volume_scalar = QLineEdit()
        self.volume_scalar.setPlaceholderText("Optional /fields/scalar/T")
        vf.addRow("Volume HDF5", self.volume_file)
        vf.addRow("First original cell ID", self.volume_start)
        vf.addRow("Cells per tile (1..512)", self.volume_count)
        vf.addRow("Optional cell scalar", self.volume_scalar)
        tile_button = QPushButton("Load one actual polyhedral volume tile")
        tile_button.setToolTip(
            "I/O off Qt thread; exact cell IDs; VTK CPU/OpenGL renderer; not GPU compute"
        )
        tile_button.clicked.connect(self.request_volume_partition)
        vf.addRow(tile_button)
        self.volume_note = QLabel(
            "Only the selected cell range is loaded. Other cells are absent, not converged or empty. "
        )
        self.volume_note.setWordWrap(True)
        vf.addRow(self.volume_note)
        self.tabs.addTab(tile_tab, "Volume tiles (CPU/VTK)")

        comparison = QWidget()
        cf = QFormLayout(comparison)
        self.left_file, self.right_file = QLineEdit(), QLineEdit()
        self.compare_field = QLineEdit("/fields/scalar/p")
        self.compare_text = QPlainTextEdit()
        self.compare_text.setReadOnly(True)
        for title, control in (
            ("Reference HDF5", self.left_file),
            ("Candidate HDF5", self.right_file),
        ):
            row = QHBoxLayout()
            row.addWidget(control)
            button = QPushButton("Browse…")
            button.clicked.connect(
                lambda _checked=False, target=control: self._choose(target)
            )
            row.addWidget(button)
            cf.addRow(title, row)
        cf.addRow("Field", self.compare_field)
        compare_button = QPushButton("Compare compatible simulations")
        compare_button.clicked.connect(self.compare)
        cf.addRow(compare_button)
        self.difference_button = QPushButton("Show signed difference in 3D (bounded)")
        self.difference_button.setEnabled(False)
        self.difference_button.clicked.connect(self._emit_difference)
        for control in (self.left_file, self.right_file, self.compare_field):
            control.textChanged.connect(self._update_difference_button)
        cf.addRow(self.difference_button)
        cf.addRow(self.compare_text)
        remap_button = QPushButton("Conservative comparison (Cartesian hexahedra)")
        remap_button.setToolTip(
            "Exact volume overlap; only validated axis-aligned 8-vertex cells. "
            "Refuses curved/nonmatching domains and unbounded meshes."
        )
        remap_button.clicked.connect(self.compare_conservative)
        cf.addRow(remap_button)
        convex_button = QPushButton(
            "Conservative comparison (verified convex polyhedra)"
        )
        convex_button.setToolTip(
            "First-order numerical volume overlap via SciPy Qhull with conservative checks. "
            "Rejects concave/warped cells, incompatible domains and large problems."
        )
        convex_button.clicked.connect(self.compare_convex)
        cf.addRow(convex_button)
        self.tabs.addTab(comparison, "Compare runs")

        monitor_panel = QWidget(self)
        mf = QFormLayout(monitor_panel)
        self.reference_run, self.candidate_run = QLineEdit(), QLineEdit()
        mf.addRow("Reference output directory", self.reference_run)
        mf.addRow("Candidate output directory", self.candidate_run)
        telemetry_button = QPushButton(
            "Compare recorded solver metrics and wall forces"
        )
        telemetry_button.clicked.connect(self.compare_telemetry)
        mf.addRow(telemetry_button)
        self.telemetry_text = QPlainTextEdit()
        self.telemetry_text.setReadOnly(True)
        mf.addRow(self.telemetry_text)
        self.tabs.addTab(monitor_panel, "Solver metrics")
        self.disclaimer = QLabel(
            "Data diagnostics only: identical mesh, unit and time checks are mandatory. Conservative remapping is opt-in and restricted to validated Cartesian boxes or convex polyhedra; never a V&V verdict."
        )
        self.disclaimer.setWordWrap(True)
        layout.addWidget(self.disclaimer)

    def _choose(self, target):
        chosen, _ = QFileDialog.getOpenFileName(
            self, "Choose CFDX HDF5", "", "CFDX HDF5 (*.h5);;All files (*)"
        )
        if type(chosen) is str and chosen:
            # textChanged refreshes the difference button when a compared
            # input changes; choosing an unrelated file must not disable it.
            target.setText(chosen)

    @staticmethod
    def _read_input(control):
        """Stripped exact widget text; oversized/non-text reads as empty.

        Reading through the C slots means a mutated widget returning a
        hostile ``str`` subclass cannot raise from ``strip`` in a slot,
        and an oversized paste is rejected by validation instead of
        being copied on every keystroke.
        """
        try:
            value = control.text()
        except Exception:  # noqa: BLE001 - a broken control reads empty
            return ""
        text = _exact_text(value, _MAX_INPUT_CHARS + 64)
        return text.strip() if text is not None else ""

    def _current_inputs(self):
        return (
            self._read_input(self.left_file),
            self._read_input(self.right_file),
            self._read_input(self.compare_field),
        )

    def _compared_state_valid(self):
        """Exact revalidation of the compared state before offering it."""
        inputs = self._compared_inputs
        cells = _exact_int(self._compared_cells)
        if (
            self._comparison_in_flight is not False
            or not isinstance(inputs, tuple)
            or tuple.__len__(inputs) != 3
            or cells is None
            or not 0 <= cells <= _MAX_DIFFERENCE_CELLS
        ):
            return None
        raw = tuple.__getitem__(inputs, slice(None))
        exact = (_clean_input(raw[0]), _clean_input(raw[1]), _valid_field(raw[2]))
        if None in exact or self._current_inputs() != exact:
            return None
        return exact

    def _update_difference_button(self, *_args):
        self.difference_button.setEnabled(self._compared_state_valid() is not None)

    def _emit_difference(self):
        # Enforce the same gates as the button: a direct slot call must
        # not emit an over-bound or superseded comparison.
        inputs = self._compared_state_valid()
        if inputs is not None:
            self.show_difference.emit(*inputs)

    def _clear_comparison(self):
        self._compared_inputs = None
        self._compared_cells = None
        self._comparison_in_flight = False
        self._update_difference_button()

    @staticmethod
    def _inputs_valid(target, paths, field=None):
        for label, value in paths:
            if _clean_input(value) is None:
                target.setPlainText(
                    f"{label} is required: choose or type a clean path "
                    f"of at most {_MAX_INPUT_CHARS} characters first."
                )
                return False
        if field is not None and _valid_field(field) is None:
            target.setPlainText(
                "Field must be an absolute /fields/... HDF5 dataset path."
            )
            return False
        return True

    def _launch(self, callback, target, on_success=None, on_error=None):
        # A newer job for the same target supersedes older completions,
        # which must not overwrite fresher results or button state.
        revision = self._revisions.get(id(target), 0) + 1
        self._revisions[id(target)] = revision
        target.setPlainText("Analyzing... (data worker, GUI remains responsive)")
        job = _Job(callback)
        self._jobs.append(job)

        def finished(result, error):
            if job in self._jobs:
                self._jobs.remove(job)
            if revision != self._revisions.get(id(target)):
                return
            if error is not None:
                target.setPlainText("Analysis rejected: " + _safe_error_text(error))
                if on_error is not None:
                    on_error()
                return
            try:
                # Serialize and validate before any state mutation: a
                # malformed result is a rejection, not a GUI-slot crash.
                # RecursionError from a deeply nested result included:
                # it must still clear the in-flight state via on_error.
                text = json.dumps(result, indent=2, allow_nan=False, ensure_ascii=False)
                if on_success is not None:
                    on_success(result)
            except Exception as exc:  # noqa: BLE001 - slot must fail closed
                target.setPlainText(
                    f"Analysis rejected: malformed result ({_safe_error_text(exc)})"
                )
                if on_error is not None:
                    on_error()
                return
            if len(text) > _MAX_RESULT_CHARS:
                text = text[:_MAX_RESULT_CHARS] + "\n... [truncated for display]"
            target.setPlainText(text)

        job.events.done.connect(finished)
        self._pool.start(job)

    def inspect(self):
        from dataclasses import asdict

        path = self._read_input(self.source_file)
        field = self._read_input(self.field)
        if not self._inputs_valid(self.stats_text, (("HDF5 file", path),), field):
            return
        self._launch(
            lambda: asdict(stream_field_statistics(path, field)), self.stats_text
        )

    def _compare_inputs(self):
        left, right, field = self._current_inputs()
        if not self._inputs_valid(
            self.compare_text,
            (("Reference HDF5", left), ("Candidate HDF5", right)),
            field,
        ):
            return None
        return left, right, field

    def compare(self):
        inputs = self._compare_inputs()
        if inputs is None:
            return
        left, right, field = inputs
        self._comparison_in_flight = True
        self._update_difference_button()

        def accept(result):
            raw = dict.get(result, "cells") if isinstance(result, dict) else None
            cells = _exact_int(raw)
            if cells is None or cells < 0:
                raise ValueError("comparison result has no valid cell count")
            self._compared_inputs = inputs
            self._compared_cells = cells
            self._comparison_in_flight = False
            self._update_difference_button()

        self._launch(
            lambda: compare_scalar_fields(left, right, field).to_dict(),
            self.compare_text,
            accept,
            self._clear_comparison,
        )

    def compare_conservative(self):
        inputs = self._compare_inputs()
        if inputs is None:
            return
        left, right, field = inputs
        self._launch(
            lambda: conservative_box_remap(left, right, field)[1].to_dict(),
            self.compare_text,
            lambda _result: self._clear_comparison(),
            self._clear_comparison,
        )

    def compare_convex(self):
        inputs = self._compare_inputs()
        if inputs is None:
            return
        left, right, field = inputs
        self._launch(
            lambda: conservative_convex_remap(left, right, field)[1].to_dict(),
            self.compare_text,
            lambda _result: self._clear_comparison(),
            self._clear_comparison,
        )

    def request_volume_partition(self):
        path = _clean_input(self._read_input(self.volume_file))
        candidate = Path(path) if path is not None else None
        if candidate is None or candidate.is_symlink() or not candidate.is_file():
            self.volume_note.setText(
                "Choose an existing regular HDF5 file containing the native "
                "CFDX volume mesh"
            )
            return
        raw_field = self._read_input(self.volume_scalar)
        field = _valid_field(raw_field) if raw_field else None
        if raw_field and field is None:
            self.volume_note.setText(
                "Optional scalar must be an absolute /fields/... HDF5 dataset path"
            )
            return
        try:
            start = _exact_int(self.volume_start.value())
            count = _exact_int(self.volume_count.value())
        except Exception:  # noqa: BLE001 - a broken spin box reads invalid
            start = count = None
        if (
            start is None
            or not 0 <= start <= 1_000_000_000
            or count is None
            or not 1 <= count <= 512
        ):
            self.volume_note.setText(
                "Volume tile range is outside the supported bounds"
            )
            return
        self.volume_note.setText(
            f"Requested volume tile {start}-{start + count - 1}; only that "
            "range is loaded, in the 3D view"
        )
        self.volume_partition_requested.emit(path, start, count, field)

    def compare_telemetry(self):
        left = self._read_input(self.reference_run)
        right = self._read_input(self.candidate_run)
        if not self._inputs_valid(
            self.telemetry_text,
            (
                ("Reference output directory", left),
                ("Candidate output directory", right),
            ),
        ):
            return
        self._launch(lambda: compare_run_reports(left, right), self.telemetry_text)
