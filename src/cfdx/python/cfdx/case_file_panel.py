"""Qt panel for metadata-first CFDX HDF5 inspection."""

from __future__ import annotations

import contextlib
import json
import os
import tempfile
from contextlib import suppress
from math import isfinite
from pathlib import Path

from PySide6.QtCore import QObject, QRunnable, Qt, QThreadPool, Signal
from PySide6.QtWidgets import (
    QApplication,
    QFileDialog,
    QHBoxLayout,
    QLabel,
    QLineEdit,
    QPlainTextEdit,
    QPushButton,
    QTreeWidget,
    QTreeWidgetItem,
    QVBoxLayout,
    QWidget,
)

from .case_inspector import (
    CaseFileSummary,
    Hdf5DatasetInfo,
    read_hdf5_dataset_sample,
    read_hdf5_dataset_statistics,
)
from .mesh_health import analyze_mesh_health_file, mesh_health_text
from .mesh_quality import (
    SURFACE_QUALITY_MAX_FACES,
    analyze_cfdx_surface_file,
)
from .volume_skewness_view import VolumeSkewnessDialog

_MAX_COUNT = 2**63 - 1
# The inspector caps names at 300, attributes at 100 and datasets at
# 5000; these display-side caps keep a directly constructed summary
# from driving unbounded tree allocation while leaving ample headroom.
_MAX_NAMES = 10_000
_MAX_ATTRIBUTES = 10_000
_MAX_DATASETS = 20_000
_MAX_TEXT = 65_536
_MAX_RANK = 64


def _exact_text(value: object) -> str | None:
    """Exact bounded ``str`` copy, or None for non-text/oversized input.

    Normalizing through the C encoder means a hostile ``str`` subclass
    cannot lie about its length or raise from ``strip``/formatting
    after validation; surrogates are preserved so a legitimately
    inspected file with a non-UTF-8 name still displays.
    """
    if not isinstance(value, str) or str.__len__(value) > _MAX_TEXT:
        return None
    return str.encode(value, "utf-8", "surrogatepass").decode("utf-8", "surrogatepass")


def _exact_count(value: object, *, minimum: int = 0) -> int | None:
    """Exact int64-bounded ``int`` copy, or None for invalid input."""
    if isinstance(value, bool) or not isinstance(value, int):
        return None
    result = int.__int__(value)
    return result if minimum <= result <= _MAX_COUNT else None


def _exact_tuple(value: object, max_length: int) -> tuple | None:
    """Exact bounded ``tuple`` copy of the underlying storage, or None."""
    if not isinstance(value, tuple) or tuple.__len__(value) > max_length:
        return None
    return tuple.__getitem__(value, slice(None))


def _safe_error_text(error: object) -> str:
    """Bounded exact text for a failure, even if its ``__str__`` raises."""
    try:
        text = _exact_text(error) if isinstance(error, str) else None
        if text is None:
            text = _exact_text(str(error))
    except Exception:  # noqa: BLE001 - hostile __str__ is just a failure
        text = None
    if text:
        return text
    return type(error).__name__


class _QualityTaskSignals(QObject):
    ready = Signal(int, object, object)


class _QualityTask(QRunnable):
    """Analyze numeric topology in a worker, never on the Qt GUI thread."""

    def __init__(self, job_id: int, path, signature) -> None:
        super().__init__()
        self.job_id = job_id
        self.path = path
        self.signature = signature
        self.signals = _QualityTaskSignals()

    def run(self) -> None:
        try:
            result = analyze_mesh_health_file(
                self.path,
                expected_signature=self.signature,
            )
        except Exception as exc:  # noqa: BLE001 - the panel must always hear back
            # Any failure must reach the panel; a silent worker death would
            # leave the action disabled and the task registered forever.
            self.signals.ready.emit(self.job_id, None, _safe_error_text(exc))
        else:
            self.signals.ready.emit(self.job_id, result, None)


class CaseFilePanel(QWidget):
    """Display case structure and dataset metadata without loading arrays."""

    def __init__(self, parent: QWidget | None = None) -> None:
        super().__init__(parent)
        self.summary: CaseFileSummary | None = None
        self.status = QLabel("No CFDX file inspected")
        self.tree = QTreeWidget()
        self.tree.setObjectName("workbench.case_file.tree")
        self.tree.setHeaderLabels(["Case file", "Details"])
        self.tree.setColumnWidth(0, 260)
        self.filter_input = QLineEdit()
        self.filter_input.setObjectName("workbench.case_file.filter")
        self.filter_input.setPlaceholderText(
            "Filter datasets, fields, regions and metadata…"
        )
        self.filter_input.setClearButtonEnabled(True)
        self.expand_button = QPushButton("Expand all")
        self.expand_button.setObjectName("workbench.case_file.expand_all")
        self.collapse_button = QPushButton("Collapse all")
        self.collapse_button.setObjectName("workbench.case_file.collapse_all")
        self.copy_path_button = QPushButton("Copy dataset path")
        self.copy_path_button.setObjectName("workbench.case_file.copy_dataset_path")
        self.copy_path_button.setEnabled(False)
        self.statistics_button = QPushButton("Compute statistics")
        self.statistics_button.setObjectName("workbench.case_file.compute_statistics")
        self.statistics_button.setEnabled(False)
        self.mesh_quality_button = QPushButton("Analyze surface quality")
        self.mesh_quality_button.setObjectName("workbench.case_file.surface_quality")
        self.mesh_quality_button.setEnabled(False)
        self.volume_quality_button = QPushButton("Inspect volume skewness")
        self.volume_quality_button.setObjectName("workbench.case_file.volume_skewness")
        self.volume_quality_button.setEnabled(False)
        self._volume_quality_dialog = None
        self._mesh_health_snapshot = None
        self._quality_job_id = 0
        self._quality_tasks: dict[int, _QualityTask] = {}
        self.volume_health_button = QPushButton("Mesh health dashboard")
        self.volume_health_button.setObjectName("workbench.case_file.volume_health")
        self.volume_health_button.setEnabled(False)
        self.mesh_health_export = QPushButton("Export mesh audit")
        self.mesh_health_export.setObjectName("workbench.case_file.export_mesh_health")
        self.mesh_health_export.setEnabled(False)
        self.preview = QPlainTextEdit()
        self.preview.setObjectName("workbench.case_file.dataset_preview")
        self.preview.setReadOnly(True)
        self.preview.setMaximumBlockCount(40)
        self.preview.setPlainText("Select a dataset to inspect a bounded sample.")
        layout = QVBoxLayout(self)
        layout.addWidget(self.status)
        layout.addWidget(self.filter_input)
        controls = QHBoxLayout()
        controls.addWidget(self.expand_button)
        controls.addWidget(self.collapse_button)
        controls.addStretch(1)
        controls.addWidget(self.mesh_quality_button)
        controls.addWidget(self.volume_quality_button)
        controls.addWidget(self.volume_health_button)
        controls.addWidget(self.mesh_health_export)
        controls.addWidget(self.statistics_button)
        controls.addWidget(self.copy_path_button)
        layout.addLayout(controls)
        layout.addWidget(self.tree, 3)
        layout.addWidget(self.preview, 1)
        self.tree.itemClicked.connect(self._preview_dataset)
        self.tree.currentItemChanged.connect(self._preview_current_item)
        self.tree.itemSelectionChanged.connect(self._update_selection_actions)
        self.filter_input.textChanged.connect(self._filter_tree)
        self.expand_button.clicked.connect(self.tree.expandAll)
        self.collapse_button.clicked.connect(self.tree.collapseAll)
        self.copy_path_button.clicked.connect(self.copy_selected_dataset_path)
        self.statistics_button.clicked.connect(self.compute_selected_statistics)
        self.mesh_quality_button.clicked.connect(self.compute_surface_quality)
        self.volume_quality_button.clicked.connect(self.open_volume_skewness)
        self.volume_health_button.clicked.connect(self.compute_volume_health)
        self.mesh_health_export.clicked.connect(self.export_mesh_health)

    def _close_volume_dialog(self) -> None:
        dialog = self._volume_quality_dialog
        self._volume_quality_dialog = None
        if dialog is not None:
            with suppress(Exception):  # teardown must not fail the panel
                dialog.close()

    def _selected_dataset_path(self) -> str | None:
        item = self.tree.currentItem()
        if item is None or item.isHidden():
            return None
        dataset_path = item.data(0, Qt.ItemDataRole.UserRole)
        return dataset_path if isinstance(dataset_path, str) and dataset_path else None

    @staticmethod
    def _inspected_file_changed(summary: CaseFileSummary) -> bool:
        """True when the file on disk no longer matches the inspected one."""
        if summary.file_signature is None:
            return False
        try:
            stat = summary.path.stat()
        except OSError:
            return True
        identity = (stat.st_dev, stat.st_ino, stat.st_size, stat.st_mtime_ns)
        return identity != tuple(summary.file_signature)

    def clear(self) -> None:
        self._close_volume_dialog()
        self.summary = None
        self.filter_input.clear()
        self.tree.clear()
        self.copy_path_button.setEnabled(False)
        self.statistics_button.setEnabled(False)
        self.mesh_quality_button.setEnabled(False)
        self.volume_quality_button.setEnabled(False)
        self.volume_health_button.setEnabled(False)
        self.mesh_health_export.setEnabled(False)
        self._mesh_health_snapshot = None
        self._quality_job_id += 1
        self.preview.setPlainText("Select a dataset to inspect a bounded sample.")
        self.status.setText("No CFDX file inspected")

    def _filter_tree(self, text: str) -> None:
        """Filter the metadata tree while retaining matching ancestor nodes."""
        exact = _exact_text(text)
        if exact is None:
            return
        query = exact.strip().casefold()
        for index in range(self.tree.topLevelItemCount()):
            self._filter_item(self.tree.topLevelItem(index), query)
        current = self.tree.currentItem()
        if current is not None and current.isHidden():
            self.preview.setPlainText("Select a dataset to inspect a bounded sample.")
        self._update_selection_actions()

    def _filter_item(self, item: QTreeWidgetItem, query: str) -> bool:
        own_match = not query or any(
            query in item.text(column).casefold() for column in range(2)
        )
        child_match = False
        for index in range(item.childCount()):
            child_match = self._filter_item(item.child(index), query) or child_match
        visible = own_match or child_match
        item.setHidden(not visible)
        return visible

    def _preview_current_item(
        self, current: QTreeWidgetItem | None, _previous: QTreeWidgetItem | None
    ) -> None:
        """Preview datasets selected with either the mouse or keyboard."""
        if current is not None:
            self._preview_dataset(current, 0)

    def _update_selection_actions(self) -> None:
        selected = self._selected_dataset_path() is not None
        self.copy_path_button.setEnabled(selected)
        self.statistics_button.setEnabled(selected)

    @staticmethod
    def _display_number(value: float | None) -> str:
        if value is None:
            return "n/a"
        if isinstance(value, bool) or not isinstance(value, (int, float)):
            return str(value)
        return repr(float(value)) if isinstance(value, float) else str(value)

    def compute_selected_statistics(self) -> None:
        """Compute bounded streaming statistics for the selected dataset."""
        dataset_path = self._selected_dataset_path()
        summary = self.summary
        if dataset_path is None or summary is None:
            return
        if self._inspected_file_changed(summary):
            self.preview.setPlainText(
                "Unable to compute dataset statistics: inspected file has "
                "changed since inspection; re-inspect it first"
            )
            return
        try:
            statistics = read_hdf5_dataset_statistics(summary.path, dataset_path)
            if self._inspected_file_changed(summary):
                raise RuntimeError(
                    "inspected file has changed since inspection; re-inspect it first"
                )

            display = self._display_number

            report = (
                f"{statistics.path} — streaming statistics\n"
                f"shape: {statistics.shape} · dtype: {statistics.dtype}\n"
                f"values: {statistics.value_count:,} · "
                f"finite: {statistics.finite_count:,} · "
                f"non-finite: {statistics.non_finite_count:,}\n"
                f"min: {display(statistics.minimum)} · "
                f"max: {display(statistics.maximum)}\n"
                f"mean: {display(statistics.mean)} · "
                f"RMS: {display(statistics.rms)}\n"
                f"scanned: {statistics.scanned_bytes:,} bytes "
                "(uniform value statistics; no cell-volume weighting)"
            )
        except (OSError, RuntimeError, TypeError, ValueError, KeyError) as exc:
            report = f"Unable to compute dataset statistics: {_safe_error_text(exc)}"
        self.preview.setPlainText(report)

    def compute_surface_quality(self) -> None:
        """Run explicit, bounded geometric diagnostics on the inspected surface."""
        if (
            self.summary is None
            or not self.summary.preview_supported
            or not self.mesh_quality_button.isEnabled()
        ):
            return
        try:
            report = analyze_cfdx_surface_file(
                self.summary.path,
                expected_signature=self.summary.file_signature,
            )

            display = self._display_number

            worst_faces = (
                ", ".join(str(face_id) for face_id in report.worst_warpage_face_ids)
                or "none"
            )
            report_text = (
                "Surface geometry diagnostics (not volume-cell quality)\n"
                f"faces: {report.face_count:,} · valid: {report.valid_face_count:,} · "
                f"degenerate: {len(report.degenerate_face_ids):,}\n"
                f"area min/max: {display(report.face_area_min)} / "
                f"{display(report.face_area_max)}\n"
                f"edge-length ratio min/p95/max: "
                f"{display(report.edge_length_ratio_min)} / "
                f"{display(report.edge_length_ratio_p95)} / "
                f"{display(report.edge_length_ratio_max)}\n"
                f"warpage ratio p95/max: {display(report.warpage_ratio_p95)} / "
                f"{display(report.warpage_ratio_max)}\n"
                f"zero-length-edge faces: {len(report.zero_length_edge_face_ids):,}\n"
                f"worst warpage face IDs: {worst_faces}\n"
                "Volume-cell skewness, non-orthogonality and Jacobian are not "
                "available from this surface-only topology."
            )
        except (OSError, RuntimeError, TypeError, ValueError, KeyError) as exc:
            report_text = f"Unable to analyze surface quality: {_safe_error_text(exc)}"
        self.preview.setPlainText(report_text)

    def open_volume_skewness(self) -> None:
        """Open the interactive cut-plane view for bounded volume topology."""
        if (
            self.summary is None
            or not self.summary.preview_supported
            or not self.volume_quality_button.isEnabled()
        ):
            return
        previous = self._volume_quality_dialog
        dialog = None
        try:
            dialog = VolumeSkewnessDialog(
                self.summary.path,
                expected_signature=self.summary.file_signature,
                parent=self,
            )
            dialog.show()
        except (OSError, RuntimeError, TypeError, ValueError, KeyError) as exc:
            if dialog is not None:
                with contextlib.suppress(Exception):
                    dialog.close()
            self.preview.setPlainText(
                f"Unable to open volume skewness view: {_safe_error_text(exc)}"
            )
            return
        self._volume_quality_dialog = dialog
        if previous is not None and previous is not dialog:
            with contextlib.suppress(Exception):
                previous.close()

    def compute_volume_health(self) -> None:
        """Opt-in, bounded computation with stale-selection protection."""
        summary = self.summary
        if summary is None or not self.volume_health_button.isEnabled():
            return
        self._quality_job_id += 1
        job_id = self._quality_job_id
        self._mesh_health_snapshot = None
        self.mesh_health_export.setEnabled(False)
        self.volume_health_button.setEnabled(False)
        self.preview.setPlainText("Computing bounded volume quality in a worker…")
        task = _QualityTask(job_id, summary.path, summary.file_signature)
        self._quality_tasks[job_id] = task
        try:
            task.signals.ready.connect(self._volume_health_ready)
            QThreadPool.globalInstance().start(task)
        except Exception as exc:  # noqa: BLE001 - restore the GUI state
            self._quality_tasks.pop(job_id, None)
            self.volume_health_button.setEnabled(self.volume_quality_button.isEnabled())
            self.preview.setPlainText(
                f"Mesh health analysis failed: {_safe_error_text(exc)}"
            )

    def _volume_health_ready(self, job_id: int, snapshot, error) -> None:
        self._quality_tasks.pop(job_id, None)
        if job_id != self._quality_job_id or self.summary is None:
            return  # File or selection replaced before this worker completed.
        self.volume_health_button.setEnabled(self.volume_quality_button.isEnabled())
        if error is not None:
            self.preview.setPlainText(
                f"Mesh health analysis failed: {_safe_error_text(error)}"
            )
            return
        if snapshot is None:
            self.preview.setPlainText(
                "Mesh health analysis failed: no result was produced"
            )
            return
        try:
            source_file = _exact_text(snapshot.source_file)
            file_signature = snapshot.file_signature
            to_dict = snapshot.to_dict
        except Exception:  # noqa: BLE001 - hostile snapshot is invalid input
            source_file = None
            file_signature = None
            to_dict = None
        if source_file is None or not callable(to_dict):
            self._mesh_health_snapshot = None
            self.mesh_health_export.setEnabled(False)
            self.preview.setPlainText(
                "Mesh health analysis failed: invalid worker result"
            )
            return
        signature_parts = _exact_tuple(file_signature, 4)
        normalized_signature = (
            tuple(_exact_count(part, minimum=-(2**63)) for part in signature_parts)
            if signature_parts is not None and len(signature_parts) == 4
            else None
        )
        if source_file != str(self.summary.path) or (
            normalized_signature != self.summary.file_signature
            and not (file_signature is None and self.summary.file_signature is None)
        ):
            self.preview.setPlainText(
                "Mesh health result ignored: inspected file changed"
            )
            return
        try:
            report_text = mesh_health_text(snapshot)
        except Exception:  # noqa: BLE001 - invalid worker result, not a crash
            self._mesh_health_snapshot = None
            self.mesh_health_export.setEnabled(False)
            self.preview.setPlainText(
                "Mesh health analysis failed: invalid worker result"
            )
            return
        self._mesh_health_snapshot = snapshot
        self.mesh_health_export.setEnabled(True)
        self.preview.setPlainText(report_text)

    def export_mesh_health(self) -> None:
        snapshot = self._mesh_health_snapshot
        summary = self.summary
        if snapshot is None or summary is None:
            return

        def source_changed() -> bool:
            if summary.file_signature is None:
                return True
            try:
                snapshot_signature = snapshot.file_signature
            except Exception:  # noqa: BLE001 - hostile snapshot is invalid
                return True
            parts = _exact_tuple(snapshot_signature, 4)
            normalized = (
                tuple(_exact_count(part, minimum=-(2**63)) for part in parts)
                if parts is not None and len(parts) == 4
                else None
            )
            if normalized != summary.file_signature:
                return True
            return self._inspected_file_changed(summary)

        if source_changed():
            self.preview.setPlainText(
                "Mesh audit export rejected: source mesh has changed; "
                "recalculate the quality report"
            )
            self.mesh_health_export.setEnabled(False)
            return
        path, _ = QFileDialog.getSaveFileName(
            self,
            "Export mesh quality evidence",
            "cfdx-mesh-health.json",
            "JSON (*.json)",
        )
        if not path:
            return
        destination = Path(path)

        def destination_is_source() -> bool:
            try:
                if destination.resolve() == summary.path.resolve():
                    return True
            except OSError:
                pass
            try:
                if destination.exists() and summary.path.exists():
                    return os.path.samefile(destination, summary.path)
            except OSError:
                pass
            try:
                dest_stat = destination.stat()
                source_stat = summary.path.stat()
            except OSError:
                return False
            return (dest_stat.st_dev, dest_stat.st_ino) == (
                source_stat.st_dev,
                source_stat.st_ino,
            )

        # The source may have changed while the dialog was open, and the
        # destination must never be the inspected mesh itself.
        if source_changed():
            self.preview.setPlainText(
                "Mesh audit export rejected: source mesh has changed; "
                "recalculate the quality report"
            )
            self.mesh_health_export.setEnabled(False)
            return
        if destination.is_dir() or not destination.parent.is_dir():
            self.preview.setPlainText(
                "Mesh audit export rejected: export destination must be a "
                "file in an existing folder"
            )
            return
        if destination_is_source():
            self.preview.setPlainText(
                "Mesh audit export rejected: destination is the inspected source file"
            )
            return
        temporary: Path | None = None
        try:
            payload = (
                json.dumps(
                    snapshot.to_dict(), indent=2, sort_keys=True, allow_nan=False
                )
                + "\n"
            )
        except (OSError, RuntimeError, ValueError, TypeError, RecursionError) as exc:
            self.preview.setPlainText(
                f"Mesh audit export rejected: {_safe_error_text(exc)}"
            )
            return
        try:
            # Serialize first (above), then write a sibling temporary file
            # and replace atomically: a failed export leaves any previous
            # export untouched.
            with tempfile.NamedTemporaryFile(
                mode="w",
                encoding="utf-8",
                prefix=f".{destination.name}.",
                suffix=".tmp",
                dir=destination.parent,
                delete=False,
            ) as handle:
                temporary = Path(handle.name)
                handle.write(payload)
                handle.flush()
                os.fsync(handle.fileno())
            # The save dialog may have stayed open while the source changed.
            if source_changed():
                self.preview.setPlainText(
                    "Mesh audit export rejected: source mesh has changed; "
                    "recalculate the quality report"
                )
                self.mesh_health_export.setEnabled(False)
                return
            if destination_is_source():
                self.preview.setPlainText(
                    "Mesh audit export rejected: destination is the inspected "
                    "source file"
                )
                return
            os.replace(temporary, destination)
            temporary = None
            self.preview.setPlainText(f"Mesh audit exported to {destination}")
        except (OSError, ValueError, TypeError) as exc:
            self.preview.setPlainText(
                f"Mesh audit export failed: {_safe_error_text(exc)}"
            )
        finally:
            if temporary is not None:
                try:
                    temporary.unlink()
                except OSError:
                    pass

    def copy_selected_dataset_path(self) -> None:
        """Copy the selected HDF5 dataset path without reading its payload."""
        dataset_path = self._selected_dataset_path()
        clipboard = QApplication.clipboard()
        if dataset_path is not None and clipboard is not None:
            clipboard.setText(dataset_path)

    def _preview_dataset(self, item: QTreeWidgetItem, _column: int) -> None:
        """Display a bounded sample only when a dataset row is selected."""
        dataset_path = (
            item.data(0, Qt.ItemDataRole.UserRole) if item is not None else None
        )
        summary = self.summary
        if not isinstance(dataset_path, str) or not dataset_path or summary is None:
            self.preview.setPlainText("Select a dataset to inspect a bounded sample.")
            self._update_selection_actions()
            return
        if self._inspected_file_changed(summary):
            self.preview.setPlainText(
                "Unable to read dataset sample: inspected file has changed "
                "since inspection; re-inspect it first"
            )
            return
        try:
            sample = read_hdf5_dataset_sample(summary.path, dataset_path, max_values=32)
            if self._inspected_file_changed(summary):
                raise RuntimeError(
                    "inspected file has changed since inspection; re-inspect it first"
                )
            values = ", ".join(sample.values) or "(empty dataset)"
            if len(values) > 4000:
                values = values[:3997] + "..."
            truncated = (
                f"\nshowing {len(sample.values)} of {sample.total_values:,} values"
                if sample.total_values > len(sample.values)
                else ""
            )
            preview = (
                f"{sample.path}\nshape: {sample.shape}\ndtype: {sample.dtype}"
                f"\nfirst values: {values}{truncated}"
            )
        except (OSError, RuntimeError, TypeError, ValueError, KeyError) as exc:
            preview = f"Unable to read dataset sample: {_safe_error_text(exc)}"
        self.preview.setPlainText(preview)

    @staticmethod
    def _validated_summary(summary: CaseFileSummary) -> CaseFileSummary:
        """Snapshot a summary into exact bounded values before display.

        Validation alone is not enough: a lying subclass (int, str,
        tuple, Path or the summary record itself) could pass the checks
        and then raise or change its answers while the tree is built,
        leaving the panel half-updated. Every field is therefore read
        once, normalized to an exact type and bounded here, before any
        panel state is touched; the displayed summary is this snapshot.
        """
        if not isinstance(summary, CaseFileSummary):
            raise TypeError(
                f"summary must be a CaseFileSummary, got {type(summary).__name__}"
            )

        def field(record: object, name: str) -> object:
            try:
                return getattr(record, name)
            except Exception:  # noqa: BLE001 - hostile record is invalid
                raise ValueError(f"summary field {name} is unreadable") from None

        def count(value: object, name: str) -> int | None:
            if value is None:
                return None
            result = _exact_count(value)
            if result is None:
                raise ValueError(f"{name} must be a non-negative count or None")
            return result

        def text(value: object, name: str) -> str | None:
            if value is None:
                return None
            result = _exact_text(value)
            if result is None:
                raise ValueError(f"{name} must be bounded text or None")
            return result

        def text_tuple(values: object, name: str) -> tuple[str, ...]:
            exact = _exact_tuple(values, _MAX_NAMES)
            if exact is None:
                raise ValueError(f"{name} must be a bounded tuple of names")
            names = tuple(_exact_text(value) for value in exact)
            if any(name_ is None for name_ in names) or len(set(names)) != len(names):
                raise ValueError(f"{name} must be a tuple of unique names")
            return names  # type: ignore[return-value]

        raw_path = field(summary, "path")
        if not isinstance(raw_path, Path):
            raise ValueError("summary path must be a Path")  # noqa: TRY004
        try:
            path_text = _exact_text(os.fspath(raw_path))
        except Exception:  # noqa: BLE001 - hostile __fspath__ is invalid
            path_text = None
        if path_text is None or not path_text.strip():
            raise ValueError("summary path must be a non-empty Path")
        path = Path(path_text)

        flags: dict[str, bool] = {}
        for name in (
            "is_cfdx",
            "has_case_config",
            "has_project_config",
            "has_mesh",
            "mesh_counts_complete",
            "preview_supported",
            "datasets_truncated",
            "tree_truncated",
            "attributes_truncated",
            "regions_truncated",
            "scalar_fields_truncated",
            "vector_fields_truncated",
        ):
            value = field(summary, name)
            if type(value) is not bool:
                raise ValueError(f"{name} must be true or false")
            flags[name] = value

        raw_attributes = _exact_tuple(field(summary, "attributes"), _MAX_ATTRIBUTES)
        if raw_attributes is None:
            raise ValueError("attributes must be bounded pairs of text")
        attributes = []
        for pair in raw_attributes:
            exact_pair = _exact_tuple(pair, 2)
            if exact_pair is None or len(exact_pair) != 2:
                raise ValueError("attributes must be pairs of text")
            key, value = (_exact_text(part) for part in exact_pair)
            if key is None or value is None:
                raise ValueError("attributes must be pairs of text")
            attributes.append((key, value))

        raw_signature = field(summary, "file_signature")
        signature = None
        if raw_signature is not None:
            parts = _exact_tuple(raw_signature, 4)
            # st_dev/st_ino/st_size are non-negative, but st_mtime_ns is
            # negative for a file timestamped before the epoch (same
            # contract as mesh_health/volume_mesh_quality signatures).
            normalized = (
                tuple(_exact_count(part, minimum=-(2**63)) for part in parts)
                if parts is not None and len(parts) == 4
                else (None, None, None, None)
            )
            if any(part is None for part in normalized) or any(
                part < 0
                for part in normalized[:3]  # type: ignore[operator]
            ):
                raise ValueError(
                    "file signature must be (dev, ino, size, mtime_ns) integers "
                    "with non-negative dev/ino/size"
                )
            signature = normalized

        raw_datasets = _exact_tuple(field(summary, "datasets"), _MAX_DATASETS)
        if raw_datasets is None:
            raise ValueError("datasets must be a bounded tuple")
        datasets = []
        seen_paths: set[str] = set()
        for dataset in raw_datasets:
            if not isinstance(dataset, Hdf5DatasetInfo):
                raise ValueError("datasets must be Hdf5DatasetInfo records")  # noqa: TRY004
            dataset_path = _exact_text(field(dataset, "path"))
            if (
                dataset_path is None
                or not dataset_path.startswith("/")
                or dataset_path == "/"
                or dataset_path.endswith("/")
                or "//" in dataset_path
                or dataset_path in seen_paths
            ):
                raise ValueError("invalid or duplicate dataset path")
            seen_paths.add(dataset_path)
            raw_shape = _exact_tuple(field(dataset, "shape"), _MAX_RANK)
            shape = (
                tuple(_exact_count(size) for size in raw_shape)
                if raw_shape is not None
                else ()
            )
            if raw_shape is None or any(size is None for size in shape):
                raise ValueError(f"invalid dataset shape: {dataset_path}")
            dtype = _exact_text(field(dataset, "dtype"))
            if not dtype:
                raise ValueError(f"invalid dataset dtype: {dataset_path}")
            raw_chunks = field(dataset, "chunks")
            chunks = None
            if raw_chunks is not None:
                exact_chunks = _exact_tuple(raw_chunks, _MAX_RANK)
                normalized_chunks = (
                    tuple(_exact_count(size, minimum=1) for size in exact_chunks)
                    if exact_chunks is not None
                    else ()
                )
                if exact_chunks is None or any(
                    size is None for size in normalized_chunks
                ):
                    raise ValueError(f"invalid dataset chunks: {dataset_path}")
                chunks = normalized_chunks
            record = Hdf5DatasetInfo(
                path=dataset_path,
                shape=shape,  # type: ignore[arg-type]
                dtype=dtype,
                size_bytes=count(field(dataset, "size_bytes"), "size_bytes"),
                storage_bytes=count(field(dataset, "storage_bytes"), "storage_bytes"),
                chunks=chunks,  # type: ignore[arg-type]
                compression=text(field(dataset, "compression"), "compression"),
            )
            # Exact counts make the ratio finite and non-negative by
            # construction; a lying int subclass previously reached
            # isfinite() with an overflowing or negative ratio.
            ratio = record.storage_ratio
            if ratio is not None and (not isfinite(ratio) or ratio < 0):
                raise ValueError(f"invalid dataset storage ratio: {dataset_path}")
            datasets.append(record)

        return CaseFileSummary(
            path=path,
            format=text(field(summary, "format"), "format"),
            schema_version=text(field(summary, "schema_version"), "schema_version"),
            preview_block_reason=text(
                field(summary, "preview_block_reason"), "preview_block_reason"
            ),
            n_points=count(field(summary, "n_points"), "n_points"),
            n_faces=count(field(summary, "n_faces"), "n_faces"),
            n_cells=count(field(summary, "n_cells"), "n_cells"),
            regions=text_tuple(field(summary, "regions"), "regions"),
            scalar_fields=text_tuple(field(summary, "scalar_fields"), "scalar_fields"),
            vector_fields=text_tuple(field(summary, "vector_fields"), "vector_fields"),
            case_name=text(field(summary, "case_name"), "case_name"),
            physics=text_tuple(field(summary, "physics"), "physics"),
            numerics=text_tuple(field(summary, "numerics"), "numerics"),
            boundaries=text_tuple(field(summary, "boundaries"), "boundaries"),
            attributes=tuple(attributes),
            datasets=tuple(datasets),
            file_signature=signature,  # type: ignore[arg-type]
            **flags,
        )

    def set_summary(self, summary: CaseFileSummary) -> None:
        summary = self._validated_summary(summary)
        self._close_volume_dialog()
        self.summary = summary
        self._quality_job_id += 1
        self._mesh_health_snapshot = None
        self.mesh_health_export.setEnabled(False)
        self.filter_input.clear()
        self.tree.clear()
        self.copy_path_button.setEnabled(False)
        self.statistics_button.setEnabled(False)
        self.mesh_quality_button.setEnabled(
            summary.preview_supported
            and summary.n_faces is not None
            and summary.n_faces <= SURFACE_QUALITY_MAX_FACES
        )
        dataset_paths = {dataset.path for dataset in summary.datasets}
        self.volume_quality_button.setEnabled(
            summary.preview_supported
            and {
                "/" + name
                for name in (
                    "cell_faces",
                    "cell_offsets",
                    "owner",
                    "neighbour",
                    "face_vertices",
                    "face_offsets",
                    "points",
                )
            }.issubset(dataset_paths)
        )
        self.volume_health_button.setEnabled(self.volume_quality_button.isEnabled())
        self.preview.setPlainText("Select a dataset to inspect a bounded sample.")
        state = "CFDX" if summary.is_cfdx else "HDF5 (unrecognised CFDX layout)"
        self.status.setText(f"{summary.path.name} · {state}")
        root = QTreeWidgetItem(self.tree, ["File", str(summary.path)])
        QTreeWidgetItem(root, ["Format", summary.format or "not declared"])
        QTreeWidgetItem(root, ["Schema", summary.schema_version or "not declared"])
        QTreeWidgetItem(
            root,
            [
                "Project configuration",
                "available" if summary.has_project_config else "not present",
            ],
        )
        QTreeWidgetItem(
            root,
            [
                "Imported case metadata",
                "available"
                if summary.has_case_config and not summary.has_project_config
                else "not present",
            ],
        )
        mesh = QTreeWidgetItem(self.tree, ["Mesh", ""])
        if summary.has_mesh:
            for label, value in (
                ("Points", summary.n_points),
                ("Faces", summary.n_faces),
                ("Cells", summary.n_cells),
                (
                    "Regions",
                    len(summary.regions) if summary.regions else "not declared",
                ),
            ):
                display_value = str(value) if value is not None else "not declared"
                if (
                    summary.regions_truncated
                    and label != "Regions"
                    and value is not None
                ):
                    display_value = f"≥{display_value}"
                if label == "Regions" and summary.regions_truncated:
                    display_value = (
                        f"{len(summary.regions)}+"
                        if len(summary.regions) == 300
                        else "incomplete"
                    )
                QTreeWidgetItem(mesh, [label, display_value])
            if not summary.mesh_counts_complete:
                count_note = (
                    "Region catalog incomplete; totals may be lower bounds"
                    if summary.regions_truncated
                    else "Incomplete topology count metadata"
                )
                QTreeWidgetItem(mesh, ["Count status", count_note])
            for region in summary.regions:
                QTreeWidgetItem(mesh, ["Region", region])
            if summary.regions_truncated:
                QTreeWidgetItem(
                    mesh,
                    [
                        "Regions",
                        "Listing incomplete (safety cap or non-internal links)",
                    ],
                )
        else:
            QTreeWidgetItem(mesh, ["Status", "No recognised mesh topology"])
        fields_truncated = (
            summary.scalar_fields_truncated or summary.vector_fields_truncated
        )
        field_count_is_lower_bound = (
            summary.scalar_fields_truncated and len(summary.scalar_fields) == 300
        ) or (summary.vector_fields_truncated and len(summary.vector_fields) == 300)
        field_total = (
            f"{summary.total_field_count}+"
            if fields_truncated and field_count_is_lower_bound
            else "incomplete"
            if fields_truncated
            else str(summary.total_field_count)
        )
        fields = QTreeWidgetItem(self.tree, ["Fields", field_total])
        for label, names in (
            ("Scalar", summary.scalar_fields),
            ("Vector", summary.vector_fields),
        ):
            truncated = (
                summary.scalar_fields_truncated
                if label == "Scalar"
                else summary.vector_fields_truncated
            )
            count_label = (
                f"{len(names)}+"
                if truncated and len(names) == 300
                else "incomplete"
                if truncated
                else str(len(names))
            )
            group = QTreeWidgetItem(fields, [label, count_label])
            for name in names:
                QTreeWidgetItem(group, [name, ""])
            if truncated:
                QTreeWidgetItem(
                    group,
                    [
                        "Field listing",
                        "Listing incomplete (safety cap or non-internal links)",
                    ],
                )
        if summary.case_name:
            QTreeWidgetItem(self.tree, ["Case name", summary.case_name])
        for label, names in (
            ("Physics", summary.physics),
            ("Numerics", summary.numerics),
            ("Boundaries", summary.boundaries),
        ):
            group = QTreeWidgetItem(self.tree, [label, str(len(names))])
            for name in names:
                QTreeWidgetItem(group, [name, ""])
        datasets = QTreeWidgetItem(
            self.tree, ["HDF5 datasets", str(len(summary.datasets))]
        )
        dataset_groups: dict[str, QTreeWidgetItem] = {"": datasets}
        for dataset in summary.datasets:
            size_label = (
                f"{dataset.size_bytes:,} bytes"
                if dataset.size_bytes is not None
                else "variable/unknown size"
            )
            chunk_label = (
                f"chunks={dataset.chunks}"
                if dataset.chunks is not None
                else "contiguous"
            )
            allocated_label = (
                f"allocated={dataset.storage_bytes:,} bytes"
                if dataset.storage_bytes is not None
                else "allocated=unknown"
            )
            ratio = dataset.storage_ratio
            storage_label = (
                f"storage={ratio:.1%} of logical"
                if ratio is not None
                else "storage ratio=n/a"
            )
            compression_label = (
                f"compression={dataset.compression}"
                if dataset.compression is not None
                else "uncompressed"
            )
            details = (
                f"{dataset.shape} · {dataset.dtype} · {size_label} · "
                f"{allocated_label} · {storage_label} · "
                f"{chunk_label} · {compression_label}"
            )
            parts = dataset.path.strip("/").split("/")
            parent_path = ""
            parent = datasets
            for group_name in parts[:-1]:
                parent_path = f"{parent_path}/{group_name}"
                group_item = dataset_groups.get(parent_path)
                if group_item is None:
                    group_item = QTreeWidgetItem(parent, [group_name, "HDF5 group"])
                    dataset_groups[parent_path] = group_item
                parent = group_item
            item = QTreeWidgetItem(parent, [dataset.path, details])
            item.setToolTip(0, dataset.path)
            item.setToolTip(1, details)
            item.setData(0, Qt.ItemDataRole.UserRole, dataset.path)
        if summary.datasets_truncated:
            QTreeWidgetItem(
                datasets,
                ["Dataset listing", "Truncated at the configured metadata limit"],
            )
        if summary.tree_truncated:
            QTreeWidgetItem(
                datasets,
                ["HDF5 object tree", "Traversal stopped at the safety limit"],
            )
        attributes = QTreeWidgetItem(
            self.tree, ["Attributes", str(len(summary.attributes))]
        )
        for name, value in summary.attributes:
            item = QTreeWidgetItem(attributes, [name, value])
            item.setToolTip(1, value)
        if summary.attributes_truncated:
            QTreeWidgetItem(
                attributes,
                ["Attribute listing", "Truncated at the configured metadata limit"],
            )
        self.tree.expandToDepth(2)
        self._update_selection_actions()
