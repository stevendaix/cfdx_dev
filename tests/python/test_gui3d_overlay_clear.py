"""Stale cell-hotspot overlay clearing (gui_3d / panel / workbench contract).

The 3D tests drive unbound methods on a bare view with a fake plotter, so
they run without Qt. The panel signal tests need the real Qt stack and are
skipped when PySide6 is unavailable (CI covers them).
"""

from __future__ import annotations

import importlib.util
from pathlib import Path
from types import SimpleNamespace

import pytest
from cfdx.gui_3d import PyVistaQtView

HAS_QT = importlib.util.find_spec("PySide6") is not None
requires_qt = pytest.mark.skipif(not HAS_QT, reason="PySide6 optional")

_OVERLAY_ACTORS = (
    "workbench.cell_hotspots",
    "workbench.cell_hotspots.map",
    "workbench.cell_hotspots.full_map",
    "workbench.cell_hotspot.selected",
)


class _FakePlotter:
    def __init__(self) -> None:
        self.actors = {name: object() for name in _OVERLAY_ACTORS}
        self.rendered = 0

    def add_mesh(self, mesh, name=None, **kwargs):
        self.actors[name] = mesh
        return object()

    def remove_actor(self, name, render=True) -> None:
        self.actors.pop(name, None)

    def render(self) -> None:
        self.rendered += 1


class _FakePolyData:
    def __init__(self, points) -> None:
        self.point_data = {}


def _bare_view():
    view = object.__new__(PyVistaQtView)
    view.plotter = _FakePlotter()
    view._pv = SimpleNamespace(PolyData=_FakePolyData)
    view._loaded_mesh_for_hotspots = Path("/tmp/mesh.h5").resolve()
    view._dat_dataset = None
    view._hotspot_trace = None
    view._hotspot_frame = None
    return view


_CELL = SimpleNamespace(
    cell_id=2,
    center=(0.0, 0.0, 0.0),
    momentum_scaled=1.0,
    mass_imbalance_abs=0.5,
    nondecrease_streak=3,
)
_TRACE = SimpleNamespace(mesh_source="/tmp/mesh.h5", n_cells=10)
_FRAME = SimpleNamespace(iteration=4, cells=(_CELL,), ranked=lambda m, k: (_CELL,))
_EMPTY = SimpleNamespace(iteration=5, cells=(), ranked=lambda m, k: ())


def test_new_frame_removes_stale_full_map_and_selection():
    view = _bare_view()
    view.show_cell_hotspots(_TRACE, _FRAME)
    assert "workbench.cell_hotspots.full_map" not in view.plotter.actors
    assert "workbench.cell_hotspot.selected" not in view.plotter.actors
    assert "workbench.cell_hotspots" in view.plotter.actors
    assert view._hotspot_frame is _FRAME


def test_empty_frame_clears_overlay_and_updates_state():
    view = _bare_view()
    view._hotspot_trace = _TRACE
    view._hotspot_frame = _FRAME
    view.show_cell_hotspots(_TRACE, _EMPTY)
    assert view.plotter.actors == {}
    assert view._hotspot_frame is _EMPTY


def test_clear_cell_hotspots_is_idempotent_and_resets_state():
    view = _bare_view()
    view._hotspot_trace = _TRACE
    view._hotspot_frame = _FRAME
    view.clear_cell_hotspots()
    view.clear_cell_hotspots()
    assert view.plotter.actors == {}
    assert view._hotspot_trace is None
    assert view._hotspot_frame is None


def test_targeted_clears_keep_sparse_hotspots():
    view = _bare_view()
    view.clear_full_cell_map()
    assert "workbench.cell_hotspots.full_map" not in view.plotter.actors
    assert "workbench.cell_hotspots" in view.plotter.actors
    view.clear_cell_hotspot_selection()
    assert "workbench.cell_hotspot.selected" not in view.plotter.actors
    assert "workbench.cell_hotspots" in view.plotter.actors


@requires_qt
def test_panel_emits_clear_signals():
    from cfdx.cell_hotspots_panel import CellHotspotsPanel
    from PySide6.QtWidgets import QApplication

    app = QApplication.instance() or QApplication(["cfdx-overlay-clear"])
    panel = CellHotspotsPanel()
    events = []
    panel.overlay_cleared.connect(lambda: events.append("overlay"))
    panel.full_map_cleared.connect(lambda: events.append("full_map"))
    panel.cell_selection_cleared.connect(lambda: events.append("selection"))

    panel._clear_trace()
    assert "overlay" in events

    events.clear()
    panel.trace = object()
    panel._map_revision = 7
    panel._map_finished(7, None, "boom")
    assert events == ["full_map"]

    events.clear()
    panel.trace = None
    panel._select_cell()
    assert events == ["selection"]
    panel.close()
    app.processEvents()
