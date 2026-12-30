"""Validation contracts for theme tokens, the PyVista renderer adapter and
the volume-skewness dialog: no shared-state corruption, no partial mutation
on failure, and clean errors instead of raw crashes or silent coercion."""

import importlib.util
import sys
import types

import numpy as np
import pytest
from cfdx.theme import (
    THEME_LABELS,
    THEMES,
    TOKENS,
    apply_workbench_theme,
    style_scientific_plot,
    theme_tokens,
    workbench_stylesheet,
)


def test_theme_tokens_are_read_only_views() -> None:
    with pytest.raises(TypeError):
        theme_tokens("light")["text.primary"] = "#000000"  # type: ignore[index]
    with pytest.raises(TypeError):
        THEMES["light"] = {}  # type: ignore[index]
    with pytest.raises(TypeError):
        THEME_LABELS["black"] = "Changed"  # type: ignore[index]
    with pytest.raises(TypeError):
        TOKENS["surface.canvas"] = "#FFFFFF"  # type: ignore[index]
    # Identity for the default theme and stylesheet compilation are preserved.
    assert theme_tokens() is TOKENS
    assert TOKENS["surface.canvas"] in workbench_stylesheet()


def test_style_scientific_plot_validates_before_mutating() -> None:
    class BrokenPlot:
        def __init__(self) -> None:
            self.background = None

        def setBackground(self, color) -> None:
            self.background = color

        def getPlotItem(self):
            return self

        def getAxis(self, _direction):
            return None

    plot = BrokenPlot()
    with pytest.raises(TypeError, match="setPen"):
        style_scientific_plot(plot)
    assert plot.background is None
    with pytest.raises(TypeError, match="setBackground"):
        style_scientific_plot(object())


@pytest.mark.skipif(
    importlib.util.find_spec("PySide6") is None, reason="PySide6 optional"
)
def test_apply_workbench_theme_validates_window_before_mutating() -> None:
    from PySide6.QtWidgets import QApplication

    _app = QApplication.instance() or QApplication(["cfdx-theme-validation-test"])

    class HalfWindow:
        def __init__(self) -> None:
            self.palette_set = False

        def setPalette(self, _palette) -> None:
            self.palette_set = True

    window = HalfWindow()
    with pytest.raises(TypeError, match="setStyleSheet"):
        apply_workbench_theme(window)
    assert window.palette_set is False


class _FakeDataset:
    def slice(self, **_kwargs):
        return "slice"

    def contour(self, isosurfaces=None, scalars=None):
        return ("contour", isosurfaces, scalars)

    def glyph(self, **_kwargs):
        return "glyph"


@pytest.fixture()
def renderer(monkeypatch):
    fake_pyvista = types.ModuleType("pyvista")
    fake_pyvista.read = lambda _path: _FakeDataset()  # type: ignore[attr-defined]
    monkeypatch.setitem(sys.modules, "pyvista", fake_pyvista)
    from cfdx.renderer_pyvista import PyVistaRenderer

    return PyVistaRenderer()


def test_pyvista_renderer_load_validates_source_and_resets_selection(
    renderer, tmp_path
) -> None:
    dataset = tmp_path / "mesh.vtu"
    dataset.write_bytes(b"fake")
    renderer.load(str(dataset))
    renderer.select("dataset")
    assert renderer.selected == "dataset"
    # Reloading replaces the scene: the old selection must not survive,
    # matching NullRenderer.
    renderer.load(str(dataset))
    assert renderer.selected is None
    assert renderer.source == str(dataset)

    for bad, error in (
        (None, TypeError),
        (123, TypeError),
        (b"mesh.vtu", TypeError),
        ("", ValueError),
        ("   ", ValueError),
        ("mesh\0.vtu", ValueError),
        (str(tmp_path), ValueError),
    ):
        with pytest.raises(error):
            renderer.load(bad)
    with pytest.raises(FileNotFoundError):
        renderer.load(str(tmp_path / "missing.vtu"))
    # Every failed load kept the previously loaded scene intact.
    assert renderer.source == str(dataset)
    assert renderer.dataset is not None


def test_pyvista_renderer_contour_validates_scalars(renderer, tmp_path) -> None:
    dataset = tmp_path / "mesh.vtu"
    dataset.write_bytes(b"fake")
    renderer.load(str(dataset))
    assert renderer.contour(3, "pressure") == ("contour", 3, "pressure")
    with pytest.raises(TypeError, match="scalars"):
        renderer.contour(3, None)
    with pytest.raises(ValueError, match="scalars"):
        renderer.contour(3, "  ")


def _bare_dialog():
    pytest.importorskip("PySide6")
    from cfdx.volume_mesh_quality import VolumeSkewnessReport
    from cfdx.volume_skewness_view import VolumeSkewnessDialog

    dialog = object.__new__(VolumeSkewnessDialog)
    dialog.report = VolumeSkewnessReport(
        cell_skewness=np.array([0.9, 0.1]),
        face_skewness=np.array([]),
        face_non_orthogonality_deg=np.array([]),
        cell_non_orthogonality_deg=np.array([80.0, 10.0]),
        cell_centres=np.zeros((2, 3)),
        cell_neighbours=((1,), (0,)),
        worst_cell_ids=(0,),
        bad_cell_ids=(0,),
        threshold=0.5,
        internal_face_count=1,
        max_skewness=0.9,
        p95_skewness=0.9,
    )
    dialog._quality_metric = "skewness"
    dialog._threshold = 0.5
    dialog._metric_thresholds = {"skewness": 0.5, "non-orthogonality": 70.0}
    dialog._grid = types.SimpleNamespace(cell_data={})

    class Label:
        def __init__(self) -> None:
            self._text = ""

        def setText(self, text) -> None:
            self._text = text

        def text(self):
            return self._text

    dialog._quality_overview = Label()
    dialog._details = Label()
    dialog._render_cut = lambda *_args: None
    return dialog


@pytest.mark.parametrize(
    ("bad", "error"),
    [
        (float("nan"), ValueError),
        (float("inf"), ValueError),
        (-1.0, ValueError),
        (0.0, ValueError),
        (True, ValueError),
        ("0.5", ValueError),
        (None, ValueError),
    ],
)
def test_skewness_threshold_rejection_leaves_state_unchanged(bad, error) -> None:
    dialog = _bare_dialog()
    with pytest.raises(error, match="mesh quality threshold"):
        dialog._update_threshold(bad)
    assert dialog._threshold == 0.5
    assert dialog._metric_thresholds == {"skewness": 0.5, "non-orthogonality": 70.0}
    assert "bad" not in dialog._grid.cell_data


def test_skewness_threshold_valid_update_still_applies() -> None:
    dialog = _bare_dialog()
    dialog._update_threshold(0.05)
    assert dialog._threshold == 0.05
    assert dialog._metric_thresholds["skewness"] == 0.05
    assert list(dialog._grid.cell_data["bad"]) == [1, 1]
    assert "2/2" in dialog._quality_overview.text()


def test_skewness_metric_switch_and_scores_reject_unknown() -> None:
    dialog = _bare_dialog()
    with pytest.raises(ValueError, match="unsupported mesh quality metric"):
        dialog._switch_metric(["skewness"])
    dialog._quality_metric = "bogus"
    with pytest.raises(ValueError, match="unsupported mesh quality metric"):
        dialog._active_scores()


@pytest.mark.parametrize(
    ("bad_cell", "error"),
    [
        (-1, ValueError),
        (2, ValueError),
        (True, TypeError),
        (0.5, TypeError),
        ("0", TypeError),
    ],
)
def test_skewness_selected_cell_rejects_coerced_or_wrapped_ids(bad_cell, error) -> None:
    dialog = _bare_dialog()
    dialog._cell_selector = types.SimpleNamespace(currentData=lambda: bad_cell)
    with pytest.raises(error, match="cell id"):
        dialog._show_selected_cell()


def test_skewness_refresh_restores_signal_blocking_on_failure() -> None:
    dialog = _bare_dialog()

    class Selector:
        def __init__(self) -> None:
            self.blocked = False

        def blockSignals(self, blocked):
            previous = self.blocked
            self.blocked = blocked
            return previous

        def clear(self) -> None:
            raise RuntimeError("boom")

        def currentData(self):
            return None

    dialog._cell_selector = Selector()
    dialog._worst_table = types.SimpleNamespace(setRowCount=lambda _n: None)
    with pytest.raises(RuntimeError, match="boom"):
        dialog._refresh_worst_cells()
    assert dialog._cell_selector.blocked is False


def test_skewness_render_cut_rejects_unknown_axis_before_mutating() -> None:
    dialog = _bare_dialog()
    dialog._slice_axis = types.SimpleNamespace(currentText=lambda: "Q")
    dialog._cut_axis = "z"
    # _render_cut is stubbed on the bare dialog; call the real method.
    from cfdx.volume_skewness_view import VolumeSkewnessDialog

    with pytest.raises(ValueError, match="unsupported cut axis"):
        VolumeSkewnessDialog._render_cut(dialog)
    assert dialog._cut_axis == "z"


def test_skewness_close_event_tolerates_partial_construction() -> None:
    pytest.importorskip("PySide6")
    from cfdx.volume_skewness_view import VolumeSkewnessDialog
    from PySide6.QtGui import QCloseEvent

    dialog = object.__new__(VolumeSkewnessDialog)
    dialog.closeEvent(QCloseEvent())  # no _plotter: must not raise
