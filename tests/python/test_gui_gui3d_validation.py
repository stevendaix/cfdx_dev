"""Validation/state-coherence regressions for cfdx.gui and cfdx.gui_3d.

The 3D-view tests drive unbound methods on a bare instance with fake
plotter/PyVista doubles, so they run without Qt. The main-window tests need
the real Qt stack and are skipped when PySide6 is unavailable (CI covers
them), mirroring tests/python/test_gui.py.
"""

from __future__ import annotations

import importlib.util
from pathlib import Path
from types import SimpleNamespace

import h5py
import numpy as np
import pytest
from cfdx.gui_3d import PyVistaQtView

HAS_QT = importlib.util.find_spec("PySide6") is not None
requires_qt = pytest.mark.skipif(not HAS_QT, reason="PySide6 optional")


# --------------------------------------------------------------------------
# gui_3d (no Qt required)
# --------------------------------------------------------------------------


def _bare_view(**attrs):
    view = object.__new__(PyVistaQtView)
    for name, value in attrs.items():
        setattr(view, name, value)
    return view


class _FakePlotter:
    def __init__(self) -> None:
        self.cleared = 0
        self.added: list[str | None] = []
        self.removed: list[str] = []

    def disable_picking(self) -> None:
        pass

    def clear(self) -> None:
        self.cleared += 1

    def add_mesh(self, mesh, name=None, **kwargs):
        self.added.append(name)
        return object()

    def remove_actor(self, name, render=True) -> None:
        self.removed.append(name)

    def reset_camera(self) -> None:
        pass

    def enable_mesh_picking(self, **kwargs) -> None:
        pass

    def render(self) -> None:
        pass


def _write_mesh(path: Path, metadata: str) -> None:
    with h5py.File(path, "w") as h5:
        h5.attrs["format"] = "CFDX-HDF5-mesh-v1"
        h5.attrs["n_cells"] = 1
        points = np.array(
            [
                [0.0, 0, 0],
                [1, 0, 0],
                [1, 1, 0],
                [0, 1, 0],
                [0, 0, 1],
                [1, 0, 1],
                [1, 1, 1],
                [0, 1, 1],
            ]
        )
        h5.create_dataset("points", data=points)
        faces = [(0, 1, 2), (0, 2, 3), (4, 6, 5), (4, 7, 6), (0, 4, 5), (0, 5, 1)]
        h5.create_dataset(
            "face_vertices",
            data=np.array([v for face in faces for v in face], dtype=np.int64),
        )
        h5.create_dataset("face_offsets", data=np.arange(0, 19, 3, dtype=np.int64))
        h5.create_dataset("owner", data=np.zeros(6, dtype=np.int64))
        h5.create_dataset("neighbour", data=np.full(6, -1, dtype=np.int64))
        h5.create_dataset("cell_offsets", data=np.array([0, 6], dtype=np.int64))
        h5.create_dataset("cell_faces", data=np.arange(6, dtype=np.int64))
        h5.attrs["boundary_patches"] = metadata
        h5.create_dataset("patch_face_ids", data=np.arange(6, dtype=np.int64))
        h5.create_dataset(
            "patch_face_offsets", data=np.array([0, 2, 6], dtype=np.int64)
        )


def _mesh_view():
    view = _bare_view(
        plotter=_FakePlotter(),
        _actors={"patch:old": object()},
        _preview_revision=0,
        _selected_field="p",
        _dat_fields=["p"],
        _hotspot_trace=None,
        _hotspot_frame=object(),
        _loaded_mesh_for_hotspots=Path("/old.h5"),
        _current_result=None,
        _dat_dataset=None,
        _source_dataset=None,
        _rendered_dataset=None,
        _rendered_scalars=None,
        _visualization_pipeline=None,
        _mesh_points=None,
        _patch_face_vertices={},
        _actor_regions={},
        _selection_id=None,
        _selection_highlight=None,
    )
    view._pv = SimpleNamespace(
        PolyData=lambda points, faces: SimpleNamespace(points=points, faces=faces)
    )
    return view


def test_patch_actor_id_requires_canonical_patch_id() -> None:
    assert PyVistaQtView.patch_actor_id("patch:wall") == "patch:wall"
    for candidate in (
        "patch:",
        "patch:a/b",
        "patch: wall",
        "patch:wall/face:0",
        "region:fluid/patch:wall",
        None,
        42,
    ):
        with pytest.raises(ValueError, match="invalid patch stable ID"):
            PyVistaQtView.patch_actor_id(candidate)


def test_failed_select_keeps_previous_face_highlight() -> None:
    actor = SimpleNamespace(
        GetProperty=lambda: SimpleNamespace(SetOpacity=lambda opacity: None)
    )
    highlight = object()
    view = _bare_view(
        _actors={"patch:wall": actor},
        _patch_face_vertices={"patch:wall": ((0, 1, 2),)},
        _actor_regions={"patch:wall": "default"},
        _selection_highlight=highlight,
        _selection_id="patch:wall/face:0",
        plotter=_FakePlotter(),
        _mesh_points=None,
    )
    with pytest.raises(KeyError):
        view.select("patch:missing")
    assert view.plotter.removed == []
    assert view._selection_highlight is highlight
    assert view._selection_id == "patch:wall/face:0"


def test_load_cfdx_mesh_rejects_duplicate_patches_before_clearing(tmp_path) -> None:
    path = tmp_path / "dup.h5"
    _write_mesh(path, "inlet:0:2:1;inlet:2:4:0")
    view = _mesh_view()
    with pytest.raises(ValueError, match="unique"):
        view.load_cfdx_mesh(str(path))
    assert view.plotter.cleared == 0
    assert list(view._actors) == ["patch:old"]


def test_load_cfdx_mesh_rejects_invalid_metadata_before_clearing(tmp_path) -> None:
    path = tmp_path / "bad.h5"
    _write_mesh(path, "bad;wall:2:4:0")
    view = _mesh_view()
    with pytest.raises(ValueError, match="invalid boundary patch metadata"):
        view.load_cfdx_mesh(str(path))
    assert view.plotter.cleared == 0
    assert list(view._actors) == ["patch:old"]


def test_load_cfdx_mesh_clears_stale_field_and_hotspot_state(tmp_path) -> None:
    path = tmp_path / "good.h5"
    _write_mesh(path, "inlet:0:2:1;wall:2:4:0")
    view = _mesh_view()
    view.load_cfdx_mesh(str(path))
    assert set(view._actors) == {"patch:inlet", "patch:wall"}
    assert view._selected_field is None
    assert view._dat_fields == []
    assert view._hotspot_frame is None
    assert view._loaded_mesh_for_hotspots == path.resolve()


def test_failed_result_load_keeps_preview_revision(tmp_path) -> None:
    result = tmp_path / "r.vtu"
    result.write_text("x", encoding="utf-8")
    view = _bare_view(
        _preview_revision=5,
        _selected_field="gone",
        _hotspot_trace=object(),
        _hotspot_frame=object(),
        _actors={},
        _current_result=None,
        _loaded_mesh_for_hotspots=None,
        _dat_dataset=None,
        _source_dataset=None,
        _dat_fields=["p"],
        _rendered_dataset=None,
        _rendered_scalars=None,
        _visualization_pipeline=None,
        _mesh_points=None,
        _patch_face_vertices={},
        _actor_regions={},
        _selection_id=None,
        _selection_highlight=None,
        plotter=_FakePlotter(),
    )

    def _bad_read(path):
        raise RuntimeError("bad vtu")

    view._pv = SimpleNamespace(read=_bad_read)
    with pytest.raises(RuntimeError, match="bad vtu"):
        view.load(str(result))
    assert view._preview_revision == 5
    assert view.plotter.cleared == 0

    dataset = SimpleNamespace(point_data={"U": [1]}, cell_data={})
    view._pv = SimpleNamespace(read=lambda path: dataset)
    view.load(str(result))
    assert view._preview_revision == 6
    # "gone" is not a field of the new dataset: no stale selection survives.
    assert view._selected_field is None
    assert view._hotspot_frame is None


def test_load_progressive_volume_validates_before_scheduling(tmp_path) -> None:
    mesh = tmp_path / "m.h5"
    mesh.write_text("x", encoding="utf-8")
    started = []
    view = _bare_view(
        _preview_revision=3,
        _preview_jobs={},
        _preview_pool=SimpleNamespace(start=started.append),
    )
    for kwargs in (
        {"start_cell": -1},
        {"count": 0},
        {"count": True},
        {"start_cell": 1.5},
        {"field": 123},
        {"field": "  "},
    ):
        with pytest.raises(ValueError, match="volume tile"):
            view.load_progressive_volume(str(mesh), **kwargs)
    assert started == []
    assert view._preview_revision == 3


# --------------------------------------------------------------------------
# gui main window (real Qt, CI)
# --------------------------------------------------------------------------


def _window(session=None):
    from cfdx.gui import CFDXMainWindow, create_application

    from cfdx import CFDXSession

    app = create_application(["cfdx-gui-validation-test"])
    window = CFDXMainWindow(session or CFDXSession())
    return app, window


def _close(app, window) -> None:
    window._dirty = False
    window.close()
    app.quit()


@requires_qt
def test_controller_rebuilt_after_case_path_change(tmp_path: Path) -> None:
    from cfdx import CFDXSession

    session = CFDXSession()
    session.case.execution.solver = "/bin/true"
    app, window = _window(session)
    window._case_path = tmp_path / "a.cfdx.h5"
    first = window._ensure_controller()
    assert str(tmp_path / "a.cfdx.h5") in first.runner.command
    assert window._ensure_controller() is first
    window._case_path = tmp_path / "b.cfdx.h5"
    second = window._ensure_controller()
    assert second is not first
    assert str(tmp_path / "b.cfdx.h5") in second.runner.command
    _close(app, window)


@requires_qt
def test_pause_without_controller_reports_error() -> None:
    app, window = _window()
    errors = []
    window._show_error = lambda title, message: errors.append((title, message))
    window._pause()
    window._resume()
    window._stop()
    assert window.controller is None
    assert [title for title, _ in errors] == [
        "Pause failed",
        "Resume failed",
        "Stop failed",
    ]
    _close(app, window)


@requires_qt
def test_failed_dat_load_does_not_enable_restart(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    from cfdx.case_io import save_case
    from cfdx.dat_io import DatField, DatRestart, write_dat_hdf5

    from cfdx import CFDXSession

    session = CFDXSession()
    case_path = tmp_path / "case.cfdx.h5"
    save_case(session, case_path)
    dat_path = tmp_path / "solution.dat.h5"
    write_dat_hdf5(
        dat_path,
        DatRestart(
            version=2,
            cells=1,
            iteration=7,
            time=1.25,
            fields={"T": DatField("T", 1, [350.0])},
        ),
    )

    class BadView:
        def load_cfdx_dat(self, case: str, dat: str):
            raise RuntimeError("preview deferred")

        def close(self) -> None:
            pass

    app, window = _window(session)
    window._case_path = case_path
    window.view3d = BadView()
    errors = []
    window._show_error = lambda title, message: errors.append((title, message))
    assert window._load_dat_result(dat_path, use_for_restart=True) is False
    assert window._restart_dat is None
    assert errors and errors[0][0] == "Read DAT failed"
    _close(app, window)


@requires_qt
def test_failed_case_with_dat_open_keeps_current_session(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    from cfdx.case_io import save_case_with_dat
    from PySide6.QtWidgets import QFileDialog

    from cfdx import CFDXSession

    source = tmp_path / "solver.dat"
    source.write_text(
        "CFDX-DAT 3\n"
        "cells 1\n"
        "iteration 1\n"
        "time 0\n"
        "identity 8 6 1 42\n"
        "field U 3\n"
        "1 2 3\n"
        "field p 1\n"
        "4\n"
        "optional_fields\n",
        encoding="utf-8",
    )
    loaded_session = CFDXSession()
    loaded_session.case.name = "loaded"
    case_path, dat_path = save_case_with_dat(
        loaded_session, tmp_path / "new.cfdx.h5", source
    )
    answers = iter([(str(case_path), ""), (str(dat_path), "")])
    monkeypatch.setattr(
        QFileDialog,
        "getOpenFileName",
        staticmethod(lambda *args, **kwargs: next(answers)),
    )

    class BadView:
        def load_cfdx_dat(self, case: str, dat: str):
            raise RuntimeError("preview deferred")

        def close(self) -> None:
            pass

    original = CFDXSession()
    original.case.name = "orig"
    app, window = _window(original)
    window.view3d = BadView()
    errors = []
    window._show_error = lambda title, message: errors.append((title, message))
    assert window._open_case_with_dat() is False
    assert window.session is original
    assert window._case_path is None
    assert window._restart_dat is None
    assert errors and errors[0][0] == "Read Case + DAT failed"
    _close(app, window)


@requires_qt
def test_failed_mesh_open_keeps_previous_catalog(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    import cfdx.gui as gui_module
    from PySide6.QtWidgets import QFileDialog

    monkeypatch.setattr(
        QFileDialog,
        "getOpenFileName",
        staticmethod(lambda *args, **kwargs: (str(tmp_path / "m.h5"), "")),
    )
    monkeypatch.setattr(gui_module, "read_mesh_catalog", lambda path: object())

    class BadView:
        def load_cfdx_mesh(self, path: str):
            raise KeyError("points")

        def close(self) -> None:
            pass

    app, window = _window()
    window.view3d = BadView()
    errors = []
    window._show_error = lambda title, message: errors.append((title, message))
    assert window._open_mesh() is False
    assert window.mesh_browser.catalog is None
    assert errors and errors[0][0] == "Open Mesh failed"
    _close(app, window)


@requires_qt
def test_close_dirty_and_running_offers_save(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    from PySide6.QtWidgets import QMessageBox

    app, window = _window()
    window.view3d = None
    window.controller = SimpleNamespace(runner=SimpleNamespace(running=True))
    window._dirty = True
    stopped, saved = [], []
    window._stop = lambda: stopped.append(True)
    window._save_case = lambda: saved.append(True) or True
    answers = iter([QMessageBox.StandardButton.Yes, QMessageBox.StandardButton.Save])
    monkeypatch.setattr(
        QMessageBox,
        "question",
        staticmethod(lambda *args, **kwargs: next(answers)),
    )
    window.close()
    assert stopped == [True]
    assert saved == [True]
    window._dirty = False
    app.quit()


@requires_qt
def test_cfl_edit_while_running_resets_spinbox() -> None:
    from cfdx import CFDXSession, SimulationState

    session = CFDXSession()
    session.case.numerics["cfl"] = 1.0
    app, window = _window(session)
    session.state = SimulationState.RUNNING
    window.cfl.setValue(2.5)
    assert session.case.numerics["cfl"] == 1.0
    assert window.cfl.value() == pytest.approx(1.0)
    session.state = SimulationState.CREATED
    _close(app, window)


@requires_qt
def test_save_while_running_is_refused(tmp_path: Path) -> None:
    from cfdx import CFDXSession, SimulationState

    session = CFDXSession()
    app, window = _window(session)
    window._case_path = tmp_path / "x.cfdx.h5"
    window._dirty = True
    errors = []
    window._show_error = lambda title, message: errors.append((title, message))
    session.state = SimulationState.RUNNING
    assert window._save_case() is False
    assert not (tmp_path / "x.cfdx.h5").exists()
    assert window._dirty is True
    assert errors
    session.state = SimulationState.CREATED
    _close(app, window)


@requires_qt
def test_native_check_and_command_run_once(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    import cfdx.gui as gui_module
    from PySide6.QtWidgets import QMessageBox

    from cfdx import CFDXSession

    calls = {"check": 0, "command": 0}
    monkeypatch.setattr(
        gui_module,
        "validate_case",
        lambda case, mesh: SimpleNamespace(ok=True, warnings=[], errors=[]),
    )
    monkeypatch.setattr(gui_module, "is_native_production_solver", lambda s: True)
    monkeypatch.setattr(
        gui_module,
        "check_native_production_case",
        lambda path: calls.__setitem__("check", calls["check"] + 1),
    )

    def fake_command(solver, path, output_dir=None, max_iterations=None):
        calls["command"] += 1
        return [solver, "--mesh", str(path)]

    monkeypatch.setattr(gui_module, "native_production_command", fake_command)
    monkeypatch.setattr(
        QMessageBox, "information", staticmethod(lambda *args, **kwargs: None)
    )

    session = CFDXSession()
    session.case.execution.solver = "cfdx_production_solver"
    app, window = _window(session)
    window._case_path = tmp_path / "x.cfdx.h5"
    assert window._check_case() is True
    window._solver_command()
    assert calls == {"check": 1, "command": 1}
    _close(app, window)
