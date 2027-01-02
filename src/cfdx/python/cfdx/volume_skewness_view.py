"""Interactive cut-plane viewer for volume-cell skewness diagnostics."""

from __future__ import annotations

import os
import unicodedata
from math import isfinite
from numbers import Real
from pathlib import Path
from typing import Any

import numpy as np
from PySide6.QtCore import Qt
from PySide6.QtWidgets import (
    QComboBox,
    QDialog,
    QDoubleSpinBox,
    QHBoxLayout,
    QLabel,
    QPushButton,
    QSlider,
    QTableWidget,
    QTableWidgetItem,
    QVBoxLayout,
)

from .mesh_health import summarize_mesh_health
from .volume_mesh_quality import VolumeSkewnessReport, analyze_cfdx_volume_skewness

_MAX_COUNT = 2**63 - 1


def _exact_int(value: Any) -> int | None:
    if isinstance(value, (bool, np.bool_)):
        return None
    try:
        # Direct call: operator.index would launder a bool result to 1,
        # and int() would run a hostile __int__ on an int subclass.
        result = value.__index__()
    except Exception:  # noqa: BLE001 - a hostile __index__ is invalid input
        return None
    # A custom __index__ can return a bool or an int so large that
    # formatting it in a later message fails outright; stat fields and
    # cell ids are int64-bounded in the rest of the application.
    if type(result) is not int or not -(2**63) <= result <= _MAX_COUNT:
        return None
    return result


def _validated_path(path: str | Path) -> Path:
    """Clean text path identity, as volume_mesh_quality requires.

    A hostile ``__fspath__`` must fail as invalid input rather than
    propagate, and control/format/surrogate characters would make the
    path unrenderable in the panel report that displays failures.
    """
    message = "path must be a non-empty string path"
    try:
        raw = os.fspath(path) if isinstance(path, (str, os.PathLike)) else None
    except Exception:  # noqa: BLE001 - a hostile __fspath__ is invalid input
        raise ValueError(message) from None
    if not isinstance(raw, str):
        raise ValueError(message)  # noqa: TRY004
    try:
        # Normalize to an exact str through the C encoder so a hostile
        # str subclass cannot override strip/encode/iteration below.
        text = str.encode(raw, "utf-8").decode("utf-8")
    except UnicodeEncodeError:
        raise ValueError(message) from None
    if not text.strip() or any(
        unicodedata.category(char) in {"Cc", "Cf", "Cs", "Zl", "Zp"} for char in text
    ):
        raise ValueError(message)
    return Path(text)


def _validated_signature(
    expected_signature: tuple[int, int, int, int],
) -> tuple[int, int, int, int]:
    # Exact container only: a subclass may lie about its length or
    # raise from iteration instead of yielding the four components.
    if type(expected_signature) not in (tuple, list) or len(expected_signature) != 4:
        raise ValueError("invalid expected signature")
    values = [_exact_int(value) for value in expected_signature]
    # st_dev/st_ino/st_size are non-negative, but st_mtime_ns is
    # negative for a file timestamped before the epoch; all four are
    # int64 stat fields (same bounds as volume_mesh_quality).
    if (
        any(value is None for value in values)
        or any(not 0 <= value <= _MAX_COUNT for value in values[:3])  # type: ignore[operator]
        or not -(2**63) <= values[3] <= _MAX_COUNT  # type: ignore[operator]
    ):
        raise ValueError("invalid expected signature")
    return values[0], values[1], values[2], values[3]  # type: ignore[return-value]


def _file_signature(source: Path) -> tuple[int, int, int, int]:
    stat = source.stat()
    return (
        int(stat.st_dev),
        int(stat.st_ino),
        int(stat.st_size),
        int(stat.st_mtime_ns),
    )


def _validated_threshold(value: float) -> float:
    if isinstance(value, (bool, np.bool_)) or not isinstance(value, Real):
        raise ValueError("mesh quality threshold must be a positive finite number")  # noqa: TRY004
    try:
        threshold = float(value)
    except Exception:  # noqa: BLE001 - hostile/overflowing Real is invalid
        raise ValueError(
            "mesh quality threshold must be a positive finite number"
        ) from None
    if not isfinite(threshold) or threshold <= 0:
        raise ValueError("mesh quality threshold must be a positive finite number")
    return threshold


class VolumeSkewnessDialog(QDialog):
    """Inspect a mesh cut and highlight the selected cell and its neighbours."""

    def __init__(
        self,
        path: str | Path,
        *,
        expected_signature: tuple[int, int, int, int] | None = None,
        parent=None,
    ) -> None:
        source = _validated_path(path)
        expected = (
            _validated_signature(expected_signature)
            if expected_signature is not None
            else None
        )
        super().__init__(parent)
        self.setWindowTitle("Volumetric mesh skewness")
        self.resize(1100, 760)
        try:
            import h5py
            import pyvista as pv
            from pyvistaqt import QtInteractor
        except ImportError as exc:
            raise RuntimeError(
                "PyVista and PyVistaQt are required for volume inspection"
            ) from exc
        self._pv = pv
        # Capture the signature before analysis even when the caller did
        # not supply one, so the topology rendered below is provably the
        # file the report was computed from.
        signature = expected if expected is not None else _file_signature(source)
        self.report: VolumeSkewnessReport = analyze_cfdx_volume_skewness(
            source, expected_signature=signature
        )
        if _file_signature(source) != signature:
            raise RuntimeError("mesh file changed before volume rendering")
        with h5py.File(source, "r") as h5:
            points = np.asarray(h5["points"][:], dtype=float)
            face_vertices = np.asarray(h5["face_vertices"][:], dtype=np.int64)
            face_offsets = np.asarray(h5["face_offsets"][:], dtype=np.int64)
            cell_faces = np.asarray(h5["cell_faces"][:], dtype=np.int64)
            cell_offsets = np.asarray(h5["cell_offsets"][:], dtype=np.int64)
        if _file_signature(source) != signature:
            raise RuntimeError(
                "mesh file changed while volume rendering topology was loaded"
            )
        # VTK's legacy polyhedron cell stream starts with the number
        # of following entries, then the face count and each face's point
        # count/IDs. Omitting this leading size makes VTK misparse one cell
        # as several cells and rejects the cell-type array.
        vtk_cells: list[int] = []
        for cell_id in range(len(cell_offsets) - 1):
            face_ids = cell_faces[cell_offsets[cell_id] : cell_offsets[cell_id + 1]]
            face_stream = [len(face_ids)]
            for face_id in face_ids:
                vertices = face_vertices[
                    face_offsets[face_id] : face_offsets[face_id + 1]
                ]
                face_stream.append(len(vertices))
                face_stream.extend(int(value) for value in vertices)
            vtk_cells.extend([len(face_stream), *face_stream])
        grid = pv.UnstructuredGrid(
            np.asarray(vtk_cells, dtype=np.int64),
            np.full(
                self.report.cell_skewness.size, pv.CellType.POLYHEDRON, dtype=np.uint8
            ),
            points,
        )
        grid.cell_data["skewness"] = self.report.cell_skewness
        grid.cell_data["bad"] = (
            self.report.cell_skewness > self.report.threshold
        ).astype(np.uint8)
        self._grid = grid
        self._threshold = float(self.report.threshold)
        self._quality_metric = "skewness"
        self._metric_thresholds = {
            "skewness": self._threshold,
            "non-orthogonality": 70.0,  # user-adjustable visual alert, not a solver gate
        }
        self._cut_axis = "z"
        self._cut_normal = (0.0, 0.0, 1.0)
        self._cut_origin = np.asarray(grid.center, dtype=float)
        self._camera_initialized = False
        self._plotter = QtInteractor(self)
        self._metric_selector = QComboBox(self)
        self._metric_selector.setObjectName("volume_skewness.metric")
        self._metric_selector.addItems(("skewness", "non-orthogonality"))
        self._cell_selector = QComboBox(self)
        self._cell_selector.setObjectName("volume_skewness.cell_selector")
        for cell_id in self.report.worst_cell_ids:
            self._cell_selector.addItem(
                f"Cell {cell_id} · skewness {self.report.cell_skewness[cell_id]:.4g}",
                cell_id,
            )
        self._details = QLabel(self)
        self._details.setWordWrap(True)
        self._slice_axis = QComboBox(self)
        self._slice_axis.setObjectName("volume_skewness.slice_axis")
        self._slice_axis.addItems(["X", "Y", "Z"])
        self._slice_axis.setCurrentText("Z")
        self._slice_position = QSlider(Qt.Orientation.Horizontal, self)
        self._slice_position.setObjectName("volume_skewness.slice_position")
        self._slice_position.setRange(0, 1000)
        self._slice_position.setValue(500)
        self._slice_position.setToolTip("Move the cut plane through the mesh")
        self._slice_position_label = QLabel(self)
        self._threshold_spin = QDoubleSpinBox(self)
        self._threshold_spin.setObjectName("volume_skewness.threshold")
        self._threshold_spin.setDecimals(3)
        self._threshold_spin.setRange(0.001, 10.0)
        self._threshold_spin.setSingleStep(0.05)
        self._threshold_spin.setValue(self._threshold)
        self._threshold_spin.setToolTip("Cells above this skewness are marked red")
        self._slice_button = QPushButton("Reset cut", self)
        self._slice_button.clicked.connect(self._reset_cut)
        controls = QHBoxLayout()
        controls.addWidget(QLabel("Inspect metric:"))
        controls.addWidget(self._metric_selector)
        controls.addWidget(QLabel("Worst cell:"))
        controls.addWidget(self._cell_selector, 1)
        controls.addWidget(QLabel("Cut normal:"))
        controls.addWidget(self._slice_axis)
        controls.addWidget(QLabel("Position:"))
        controls.addWidget(self._slice_position, 2)
        controls.addWidget(self._slice_position_label)
        controls.addWidget(QLabel("Skewness limit:"))
        controls.addWidget(self._threshold_spin)
        controls.addWidget(self._slice_button)
        layout = QVBoxLayout(self)
        layout.addLayout(controls)
        layout.addWidget(self._plotter, 1)
        self._quality_overview = QLabel()
        self._quality_overview.setWordWrap(True)
        self._quality_overview.setObjectName("volume_skewness.overview")
        layout.addWidget(self._quality_overview)
        self._worst_table = QTableWidget(0, 3, self)
        self._worst_table.setObjectName("volume_skewness.worst_cells")
        self._worst_table.setHorizontalHeaderLabels(
            ("Cell ID", "Skewness", "Non-orthogonality [deg]")
        )
        self._worst_table.setMaximumHeight(165)
        self._worst_table.horizontalHeader().setStretchLastSection(True)
        layout.addWidget(self._worst_table)
        layout.addWidget(self._details)
        self._cell_selector.currentIndexChanged.connect(self._show_selected_cell)
        self._metric_selector.currentTextChanged.connect(self._switch_metric)
        self._slice_axis.currentTextChanged.connect(self._render_cut)
        self._slice_position.valueChanged.connect(self._render_cut)
        self._threshold_spin.valueChanged.connect(self._update_threshold)
        self._refresh_worst_cells()
        self._update_threshold(self._threshold)

    def _active_scores(self):
        # Exact str only: a subclass could lie in __eq__ or raise from
        # __repr__ in the error message below.
        if type(self._quality_metric) is str:
            if self._quality_metric == "non-orthogonality":
                return self.report.cell_non_orthogonality_deg
            if self._quality_metric == "skewness":
                return self.report.cell_skewness
        raise ValueError("unsupported mesh quality metric")

    def _refresh_worst_cells(self) -> None:
        scores = self._active_scores()
        assessed = np.flatnonzero(np.isfinite(scores))
        # Stable descending order: ties keep ascending cell ids, like
        # mesh_health worst cells and bad_cell_ids.
        order = assessed[np.argsort(-scores[assessed], kind="stable")][:20]
        was_blocked = self._cell_selector.blockSignals(True)
        try:
            self._cell_selector.clear()
            self._worst_table.setRowCount(len(order))
            for row, cell_id in enumerate(order):
                cell = int(cell_id)
                self._cell_selector.addItem(f"Cell {cell} · {scores[cell]:.4g}", cell)
                for col, text in enumerate(
                    (
                        str(cell),
                        f"{self.report.cell_skewness[cell]:.7g}",
                        f"{self.report.cell_non_orthogonality_deg[cell]:.7g}",
                    )
                ):
                    self._worst_table.setItem(row, col, QTableWidgetItem(text))
        finally:
            # A failure mid-refresh must not leave the selector muted.
            self._cell_selector.blockSignals(was_blocked)
        self._show_selected_cell()

    def _switch_metric(self, name: str) -> None:
        # Normalize to an exact str first: a subclass could raise from
        # __eq__/__hash__ in the membership test or be stored as the
        # metric identity for later comparisons.
        metric = str.__str__(name) if isinstance(name, str) else None
        if metric not in self._metric_thresholds:
            raise ValueError("unsupported mesh quality metric")
        self._metric_thresholds[self._quality_metric] = self._threshold
        self._quality_metric = metric
        was_blocked = self._threshold_spin.blockSignals(True)
        try:
            self._threshold_spin.setRange(
                0.001, 180.0 if metric == "non-orthogonality" else 10.0
            )
            self._threshold_spin.setSuffix(
                " deg" if metric == "non-orthogonality" else ""
            )
            self._threshold_spin.setValue(self._metric_thresholds[metric])
        finally:
            # A failure mid-switch must not leave the spin muted.
            self._threshold_spin.blockSignals(was_blocked)
        self._refresh_worst_cells()
        self._update_threshold(self._threshold_spin.value())

    def _reset_cut(self) -> None:
        self._slice_position.setValue(500)

    def _update_threshold(self, value: float) -> None:
        # Validate and summarize before mutating anything: a rejected
        # threshold must not leave _threshold, the alert table and the
        # "bad" mask holding the invalid value while the overview is stale.
        threshold = _validated_threshold(value)
        scores = self._active_scores()
        candidate_thresholds = dict(self._metric_thresholds)
        candidate_thresholds[self._quality_metric] = threshold
        summary = summarize_mesh_health(
            self.report,
            source_file="inspected volume",
            file_signature=(0, 0, 0, 0),
            skewness_alert=candidate_thresholds["skewness"],
            non_orthogonality_alert_deg=candidate_thresholds["non-orthogonality"],
        )
        self._threshold = threshold
        self._metric_thresholds = candidate_thresholds
        self._grid.cell_data["bad"] = (
            np.isfinite(scores) & (scores > self._threshold)
        ).astype(np.uint8)
        dist = (
            summary.non_orthogonality
            if self._quality_metric == "non-orthogonality"
            else summary.skewness
        )
        self._quality_overview.setText(
            f"Measured {dist.assessed:,}/{summary.cell_count:,} cells | "
            f"unassessed {dist.unavailable:,} | p95 {dist.p95 if dist.p95 is not None else 'n/a'} | "
            f"max {dist.maximum if dist.maximum is not None else 'n/a'} | "
            f"above chosen alert {dist.alert_limit:g}: {dist.above_alert:,}. "
            "Alert ≠ solver mesh rejection."
        )
        self._render_cut()

    def _render_cut(self, *_args) -> None:
        raw_axis = self._slice_axis.currentText()
        # Exact str before lower(): a subclass could lie or raise.
        axis = str.__str__(raw_axis).lower() if isinstance(raw_axis, str) else ""
        axes = {
            "x": (0, (1.0, 0.0, 0.0)),
            "y": (1, (0.0, 1.0, 0.0)),
            "z": (2, (0.0, 0.0, 1.0)),
        }
        if axis not in axes:
            raise ValueError("unsupported cut axis")
        index, normal = axes[axis]
        bounds = self._grid.bounds
        minimum, maximum = bounds[2 * index], bounds[2 * index + 1]
        fraction = self._slice_position.value() / 1000.0
        position = minimum + fraction * (maximum - minimum)
        origin = np.asarray(self._grid.center, dtype=float)
        origin[index] = position
        self._cut_axis = axis
        self._cut_normal = normal
        self._cut_origin = origin
        self._slice_position_label.setText(f"{position:.5g}")
        cut = self._grid.slice(normal=normal, origin=origin)
        camera_position = (
            self._plotter.camera_position if self._camera_initialized else None
        )
        self._plotter.clear()
        if cut.n_cells:
            bad_cut = cut.threshold(0.5, scalars="bad")
            good_cut = cut.threshold(0.5, scalars="bad", invert=True)
            if good_cut.n_cells:
                self._plotter.add_mesh(
                    good_cut,
                    color="lightgray",
                    opacity=0.10,
                    show_edges=True,
                    line_width=0.5,
                    name="volume-cut-good",
                )
            if bad_cut.n_cells:
                self._plotter.add_mesh(
                    bad_cut,
                    color="red",
                    opacity=1.0,
                    show_edges=True,
                    line_width=1.5,
                    name="volume-cut-bad",
                )
        self._plotter.add_text(
            f"Cut {axis.upper()} · red: {self._quality_metric} > {self._threshold:g} · "
            "transparent: remaining cells",
            font_size=10,
        )
        self._show_selected_cell()
        if camera_position is None:
            self._plotter.reset_camera()
            self._camera_initialized = True
        else:
            self._plotter.camera_position = camera_position
        self._plotter.render()

    def _show_selected_cell(self, *_args) -> None:
        cell_id = self._cell_selector.currentData()
        if cell_id is None:
            self._details.setText("No internal-face cell is available for inspection.")
            return
        # Reject bools/floats/strings and out-of-range IDs instead of
        # silently inspecting a coerced or wrapped (negative) cell.
        # _exact_int resolves __index__ once without running a hostile
        # __int__/__repr__ on a subclass.
        exact_cell_id = (
            _exact_int(cell_id) if isinstance(cell_id, (int, np.integer)) else None
        )
        if exact_cell_id is None:
            raise TypeError("selected cell id must be an integer")
        cell_id = exact_cell_id
        if not 0 <= cell_id < len(self.report.cell_neighbours):
            raise ValueError(f"selected cell id out of range: {cell_id}")
        neighbours = self.report.cell_neighbours[cell_id]
        selected_score = self._active_scores()[cell_id]
        selected_non_orth = self.report.cell_non_orthogonality_deg[cell_id]
        status = (
            "above threshold"
            if selected_score > self._threshold
            else "within threshold"
        )
        self._details.setText(
            f"Cell {cell_id} · {status} · {self._quality_metric} {selected_score:.6g} · "
            f"non-orthogonality {selected_non_orth:.3f} deg · "
            f"threshold {self._threshold:g}\n"
            f"Adjacent cells ({len(neighbours)}): "
            + (", ".join(str(value) for value in neighbours) or "none")
        )
        selected_cut = self._grid.extract_cells([cell_id]).slice(
            normal=self._cut_normal, origin=self._cut_origin
        )
        if selected_cut.n_cells:
            self._plotter.add_mesh(
                selected_cut,
                color="orange",
                opacity=1.0,
                show_edges=True,
                line_width=3.0,
                name="selected-cell-cut",
            )
        if neighbours:
            neighbours_cut = self._grid.extract_cells(list(neighbours)).slice(
                normal=self._cut_normal, origin=self._cut_origin
            )
            if neighbours_cut.n_cells:
                self._plotter.add_mesh(
                    neighbours_cut,
                    color="yellow",
                    opacity=1.0,
                    show_edges=True,
                    line_width=2.0,
                    name="selected-cell-neighbours-cut",
                )
        if not selected_cut.n_cells:
            self._details.setText(
                self._details.text()
                + "\nSelected cell does not intersect the current cut plane."
            )

    def closeEvent(self, event) -> None:
        # __init__ can fail after super().__init__() (missing optional
        # dependency, unreadable mesh) before _plotter exists; closing such
        # a partially constructed dialog must not mask the original error.
        plotter = getattr(self, "_plotter", None)
        try:
            if plotter is not None:
                plotter.close()
        finally:
            super().closeEvent(event)
