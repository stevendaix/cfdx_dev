"""Industrial Workbench tools: bounded data inspection and verified comparisons."""

from __future__ import annotations

import json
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
            self.events.done.emit(None, str(exc) or type(exc).__name__)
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
        if chosen:
            # textChanged refreshes the difference button when a compared
            # input changes; choosing an unrelated file must not disable it.
            target.setText(chosen)

    def _current_inputs(self):
        return (
            self.left_file.text().strip(),
            self.right_file.text().strip(),
            self.compare_field.text().strip(),
        )

    def _update_difference_button(self, *_args):
        self.difference_button.setEnabled(
            self._compared_inputs is not None
            and not self._comparison_in_flight
            and self._current_inputs() == self._compared_inputs
            and isinstance(self._compared_cells, int)
            and self._compared_cells <= 250_000
        )

    def _emit_difference(self):
        if (
            self._compared_inputs is not None
            and self._current_inputs() == self._compared_inputs
        ):
            self.show_difference.emit(*self._compared_inputs)

    def _clear_comparison(self):
        self._compared_inputs = None
        self._compared_cells = None
        self._comparison_in_flight = False
        self._update_difference_button()

    @staticmethod
    def _inputs_valid(target, paths, field=None):
        for label, value in paths:
            if not value or any(ord(char) < 32 or ord(char) == 127 for char in value):
                target.setPlainText(
                    f"{label} is required: choose or type a path first."
                )
                return False
        if field is not None and (
            not field.startswith("/fields/")
            or len(field) <= len("/fields/")
            or ".." in Path(field).parts
        ):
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
            if error:
                target.setPlainText("Analysis rejected: " + error)
                if on_error is not None:
                    on_error()
                return
            try:
                # Serialize and validate before any state mutation: a
                # malformed result is a rejection, not a GUI-slot crash.
                text = json.dumps(result, indent=2, allow_nan=False, ensure_ascii=False)
                if on_success is not None:
                    on_success(result)
            except (AttributeError, KeyError, TypeError, ValueError) as exc:
                target.setPlainText(
                    "Analysis rejected: malformed result "
                    f"({str(exc) or type(exc).__name__})"
                )
                if on_error is not None:
                    on_error()
                return
            target.setPlainText(text)

        job.events.done.connect(finished)
        self._pool.start(job)

    def inspect(self):
        from dataclasses import asdict

        path, field = self.source_file.text().strip(), self.field.text().strip()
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
            cells = result.get("cells") if isinstance(result, dict) else None
            if isinstance(cells, bool) or not isinstance(cells, int) or cells < 0:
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
        path = self.volume_file.text().strip()
        candidate = Path(path) if path else None
        if candidate is None or candidate.is_symlink() or not candidate.is_file():
            self.volume_note.setText(
                "Choose an existing regular HDF5 file containing the native "
                "CFDX volume mesh"
            )
            return
        field = self.volume_scalar.text().strip() or None
        if field is not None and (
            not field.startswith("/fields/")
            or len(field) <= len("/fields/")
            or ".." in Path(field).parts
        ):
            self.volume_note.setText(
                "Optional scalar must be an absolute /fields/... HDF5 dataset path"
            )
            return
        start, count = self.volume_start.value(), self.volume_count.value()
        if (
            isinstance(start, bool)
            or not isinstance(start, int)
            or not 0 <= start <= 1_000_000_000
            or isinstance(count, bool)
            or not isinstance(count, int)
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
        left, right = (
            self.reference_run.text().strip(),
            self.candidate_run.text().strip(),
        )
        if not self._inputs_valid(
            self.telemetry_text,
            (
                ("Reference output directory", left),
                ("Candidate output directory", right),
            ),
        ):
            return
        self._launch(lambda: compare_run_reports(left, right), self.telemetry_text)
