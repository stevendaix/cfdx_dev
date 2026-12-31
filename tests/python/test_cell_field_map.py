"""CFDXMAP1 reader: writer/tracker invariants and clean rejection."""

from __future__ import annotations

import struct

import numpy as np
import pytest
from cfdx.cell_field_map import CellFieldMap, CellMapError, CellMapFrame

VALID = (1e-3, 0.25, 3, 1)
UNASSESSED = (np.nan, np.nan, 0, 0)


def _map(
    path,
    rows=(VALID, UNASSESSED),
    *,
    iteration=4,
    comparable=1,
    tolerance=1e-6,
    mesh=b"/mesh.h5",
    tail=None,
    complete=4,
    frames=True,
):
    data = b"CFDXMAP1" + struct.pack("<QQId", len(rows), 6, len(mesh), tolerance)
    data += mesh
    if frames:
        data += b"FRME" + struct.pack("<QB", iteration, comparable)
        for row in rows:
            data += struct.pack("<ddHB", *row)
        data += b"DONE"
    if tail is not None:
        data += tail
    elif complete is not None:
        data += b"CFND" + struct.pack("<Q", complete)
    path.write_bytes(data)
    return path


def test_valid_map_summary_and_scale(tmp_path):
    with CellFieldMap(_map(tmp_path / "map.bin")) as cell_map:
        assert cell_map.complete and cell_map.accepted_iterations == 4
        assert cell_map.summary()["persistent"] == 1
        values, clim, _title = cell_map.scalar("momentum")
        assert clim == (-2.0, 4.0)
        assert values[0] == pytest.approx(3.0)
        assert np.isnan(values[1])


@pytest.mark.parametrize(
    "rows,kwargs",
    [
        # Streak under an incomparable operator: the tracker resets it.
        ((VALID,), {"comparable": 0}),
        # Streak while at or below the reference tolerance.
        (((1e-6, 0.0, 1, 1),), {}),
        # More transitions than iterations before this frame.
        ((VALID,), {"iteration": 2, "complete": 2}),
        # Non-canonical unassessed row (writer emits NaN/NaN/0).
        (((5.0, 5.0, 99, 0),), {}),
        (((np.nan, np.nan, 1, 0),), {}),
    ],
)
def test_impossible_rows_rejected(tmp_path, rows, kwargs):
    with (
        CellFieldMap(_map(tmp_path / "map.bin", rows, **kwargs)) as cell_map,
        pytest.raises(CellMapError),
    ):
        cell_map.summary()


def test_complete_without_frames_only_for_aborted_run(tmp_path):
    with CellFieldMap(_map(tmp_path / "empty.bin", frames=False, complete=0)) as m:
        assert m.complete and m.accepted_iterations == 0
    with pytest.raises(CellMapError, match="end marker"):
        CellFieldMap(_map(tmp_path / "bad.bin", frames=False, complete=5))


def test_trailing_fragment_must_be_a_live_marker_prefix(tmp_path):
    with CellFieldMap(_map(tmp_path / "live.bin", tail=b"FR")) as cell_map:
        assert not cell_map.complete
    with pytest.raises(CellMapError, match="marker"):
        CellFieldMap(_map(tmp_path / "garbage.bin", tail=b"XYZ"))


def test_mesh_provenance_must_be_utf8(tmp_path):
    with pytest.raises(CellMapError, match="UTF-8"):
        CellFieldMap(_map(tmp_path / "map.bin", mesh=b"/m\xff.h5"))


def test_momentum_scale_survives_extreme_ratio(tmp_path):
    rows = ((1e308, 0.0, 0, 1), (0.0, 0.0, 0, 1))
    with CellFieldMap(_map(tmp_path / "map.bin", rows, tolerance=1e-308)) as m:
        values, _clim, _title = m.scalar("momentum")
        assert values[0] == pytest.approx(616.0)
        assert values[1] == -12.0


@pytest.mark.parametrize("max_bytes", ["100", 1.5, True])
def test_max_bytes_must_be_an_integer(tmp_path, max_bytes):
    with pytest.raises(TypeError, match="max_bytes"):
        CellFieldMap(_map(tmp_path / "map.bin"), max_bytes=max_bytes)


def test_path_and_iteration_types(tmp_path):
    with pytest.raises(TypeError, match="path"):
        CellFieldMap(123)
    with CellFieldMap(_map(tmp_path / "map.bin")) as cell_map:
        assert cell_map.frame(np.int64(4)).iteration == 4
        for bad in (True, 4.0, "4"):
            with pytest.raises(TypeError, match="iteration"):
                cell_map.frame(bad)


def test_use_after_close_is_clean(tmp_path):
    cell_map = CellFieldMap(_map(tmp_path / "map.bin"))
    rows = cell_map.rows()
    with pytest.raises(CellMapError, match="still in use"):
        cell_map.close()
    del rows
    cell_map.close()
    with pytest.raises(CellMapError, match="closed"):
        cell_map.rows()


def test_nul_path_is_a_clean_map_error():
    with pytest.raises(CellMapError, match="cannot safely open"):
        CellFieldMap("map\0.bin")


@pytest.mark.parametrize("mesh", [b"/mesh\x00.h5", b"/mesh\x1b[31m.h5", b"/mesh\n.h5"])
def test_mesh_provenance_rejects_control_characters(tmp_path, mesh):
    with pytest.raises(CellMapError, match="control"):
        CellFieldMap(_map(tmp_path / "map.bin", mesh=mesh))


def test_frame_after_close_is_clean(tmp_path):
    cell_map = CellFieldMap(_map(tmp_path / "map.bin"))
    assert isinstance(cell_map.frames, tuple)
    cell_map.close()
    with pytest.raises(CellMapError, match="closed"):
        cell_map.frame()


def test_tampered_frame_offset_is_a_clean_map_error(tmp_path):
    with CellFieldMap(_map(tmp_path / "map.bin")) as cell_map:
        cell_map.frames = (CellMapFrame(99, 10**9, True),)
        with pytest.raises(CellMapError, match="state"):
            cell_map.rows(99)


def test_hostile_and_mutated_inputs_fail_closed(tmp_path):
    # Provenance follows the trace reader rule: format/bidi and line
    # separator characters are rejected, not only C0/C1 controls.
    for mesh in ("/mesh\u202e.h5", "/mesh\u2028.h5", "/mesh\u200b.h5"):
        with pytest.raises(CellMapError, match="provenance"):
            CellFieldMap(_map(tmp_path / "mesh.bin", mesh=mesh.encode()))

    class BoomPath:
        def __fspath__(self):
            raise RuntimeError("boom")

    with pytest.raises(TypeError, match="path"):
        CellFieldMap(BoomPath())

    class BoomIndex:
        def __index__(self):
            raise RuntimeError("boom")

    good = _map(tmp_path / "map.bin")
    with pytest.raises(TypeError, match="max_bytes"):
        CellFieldMap(good, max_bytes=BoomIndex())

    class EvilStr(str):
        def __contains__(self, _item):
            raise RuntimeError("boom")

        def __bool__(self):
            raise RuntimeError("boom")

    # A str subclass is judged and opened through its exact text snapshot.
    with CellFieldMap(EvilStr(str(good))) as cell_map:
        assert cell_map.summary()["assessed"] == 1
        with pytest.raises(TypeError, match="iteration"):
            cell_map.frame(BoomIndex())

        class EvilMetric(str):
            def __eq__(self, _other):
                raise RuntimeError("boom")

            __hash__ = str.__hash__

        assert cell_map.scalar(EvilMetric("mass"))[1] == (-12.0, 0.0)

        # Public state mutated after opening no longer matches the map:
        # boundaries reject it instead of reporting forged values.
        cell_map.n_cells = 1
        with pytest.raises(CellMapError, match="state"):
            cell_map.summary()
        cell_map.n_cells = 2
        cell_map.reference_tolerance = float("nan")
        with pytest.raises(CellMapError, match="state"):
            cell_map.rows()
        cell_map.reference_tolerance = 1e-6
        object.__setattr__(cell_map.frames[0], "iteration", "x")
        with pytest.raises(CellMapError, match="state"):
            cell_map.rows()
        object.__setattr__(cell_map.frames[0], "iteration", 4)
        cell_map.frames = [object()]
        with pytest.raises(CellMapError, match="state"):
            cell_map.frame()
