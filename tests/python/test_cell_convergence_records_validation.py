"""Record-boundary validation: exact records, mutated state, error echoes."""

from __future__ import annotations

import json

import pytest
from cfdx.cell_convergence import (
    CellConvergenceError,
    CellFrame,
    CellSample,
    CellTrace,
    read_cell_trace,
    sampled_cell_scalar_map,
)


def _sample(cell_id=2, streak=3):
    return CellSample(cell_id, (0, 0, 0), (0.2, 0, 0), 0.1, 0.004, streak)


def _frame(cells=None, assessed=6, nonfinite=0):
    return CellFrame(
        4,
        assessed,
        nonfinite,
        5,
        2,
        True,
        (2.0, 1.0, 1.0),
        (_sample(),) if cells is None else cells,
    )


def _trace(frame=None):
    return CellTrace(
        "/work/mesh.h5",
        6,
        20,
        1,
        3,
        (_frame() if frame is None else frame,),
        True,
        4,
        "a" * 64,
        "/work/cell_convergence.jsonl",
    )


def test_duplicate_key_error_does_not_echo_untrusted_key(tmp_path):
    header = {
        "kind": "header",
        "format": "CFDX-CELL-CONVERGENCE",
        "schema_version": 1,
        "mesh_source": "/work/mesh.h5",
        "n_cells": 6,
        "n_faces": 20,
        "every": 1,
        "top_k": 3,
        "reference_relative_tolerance": 1e-6,
    }
    evil_key = "\x1b[2J\x1b[H" + "A" * 5000
    line = json.dumps(header)[:-1]
    line += f", {json.dumps(evil_key)}: 1, {json.dumps(evil_key)}: 2}}"
    source = tmp_path / "trace.jsonl"
    source.write_text(line + "\n", encoding="utf-8")
    with pytest.raises(CellConvergenceError, match="duplicate") as caught:
        read_cell_trace(source)
    # The key is untrusted trace text: echoing it would inject terminal
    # escapes (and kilobytes) into the CLI/panel error display.
    assert "\x1b" not in str(caught.value)
    assert len(str(caught.value)) < 100


def test_subclass_records_skipping_validation_are_rejected():
    class EvilSample(CellSample):
        def __post_init__(self):
            pass

    class EvilFrame(CellFrame):
        def __post_init__(self):
            pass

    class EvilTrace(CellTrace):
        def __post_init__(self):
            pass

    evil_sample = EvilSample(2, (0, 0, 0), (0, 0, 0), float("nan"), -5.0, 0)
    with pytest.raises(CellConvergenceError, match="CellSample"):
        _frame(cells=(evil_sample,))
    evil_frame = EvilFrame(4, 6, 0, 5, 2, True, (2.0, 1.0, 1.0), (_sample(),))
    with pytest.raises(CellConvergenceError, match="CellFrame"):
        _trace(frame=evil_frame)
    evil_trace = EvilTrace(
        "/work/mesh.h5", 6, 20, 1, 3, (_frame(),), True, 4, "a" * 64, "/work/t.jsonl"
    )
    with pytest.raises(ValueError, match="CellTrace"):
        sampled_cell_scalar_map(evil_trace, _frame())
    with pytest.raises(ValueError, match="CellFrame"):
        sampled_cell_scalar_map(_trace(), evil_frame)


def test_ranked_and_scalar_map_reject_mutated_or_fake_cells():
    trace = _trace()
    frame = _frame(cells=(_sample(), _sample(cell_id=3, streak=0)))
    # The frame stores revalidated snapshots; mutate the stored copy.
    other = frame.cells[1]

    object.__setattr__(other, "nondecrease_streak", 10**30)
    with pytest.raises(ValueError, match="streak|uint16"):
        frame.ranked("persistence")
    with pytest.raises(ValueError, match="streak|uint16"):
        sampled_cell_scalar_map(trace, frame, "persistence")

    object.__setattr__(other, "nondecrease_streak", 0)
    object.__setattr__(other, "cell_id", 2)
    with pytest.raises(ValueError, match="duplicate"):
        frame.ranked()

    object.__setattr__(other, "cell_id", -1)
    with pytest.raises(ValueError, match="cell_id"):
        frame.ranked()

    class Fake:
        cell_id = 1
        momentum_scaled = 9.9
        mass_imbalance_abs = 0.0
        nondecrease_streak = 0

    object.__setattr__(frame, "cells", (Fake(),))
    with pytest.raises(ValueError, match="CellSample"):
        frame.ranked()
    with pytest.raises(ValueError, match="CellSample"):
        sampled_cell_scalar_map(trace, frame)


def test_scalar_map_rejects_frame_from_another_mesh():
    foreign = _frame(assessed=999)
    with pytest.raises(ValueError, match="frame"):
        sampled_cell_scalar_map(_trace(), foreign)


def test_observed_history_and_latest_reject_mutated_state():
    trace = _trace()
    frame = trace.frames[0]
    object.__setattr__(frame, "iteration", "evil")
    with pytest.raises(ValueError, match="iteration"):
        trace.observed_history(2)
    object.__setattr__(frame, "iteration", 4)
    sample = frame.cells[0]
    object.__setattr__(sample, "center", ("x", 0, 0))
    with pytest.raises(ValueError, match="center"):
        trace.observed_history(2)
    object.__setattr__(sample, "center", (0.0, 0.0, 0.0))

    class Fake:
        pass

    object.__setattr__(trace, "frames", (Fake(),))
    with pytest.raises(ValueError, match="CellFrame"):
        trace.observed_history(2)
    with pytest.raises(ValueError, match="CellFrame"):
        _ = trace.latest


def test_to_dict_and_stagnant_reject_mutated_state():
    trace = _trace()
    object.__setattr__(trace, "mesh_source", "\x1b[31mEVIL")
    with pytest.raises(ValueError, match="mesh_source"):
        trace.to_dict()
    object.__setattr__(trace, "mesh_source", "/work/mesh.h5")
    sample = trace.latest.cells[0]
    object.__setattr__(sample, "nondecrease_streak", "x")
    with pytest.raises(ValueError, match="streak"):
        _ = sample.stagnant
    with pytest.raises(ValueError, match="streak"):
        sample.to_dict()


def test_standalone_records_obey_native_mesh_cap():
    # The recorder caps n_cells at 5,000,000, so no real frame can assess
    # more cells and no real sample can name a cell beyond that mesh.
    with pytest.raises(CellConvergenceError, match="counts"):
        _frame(cells=(), assessed=5_000_001)
    with pytest.raises(CellConvergenceError, match="counts"):
        _frame(cells=(), assessed=5_000_000, nonfinite=1)
    assert _frame(cells=(), assessed=5_000_000).assessed == 5_000_000
    with pytest.raises(CellConvergenceError, match="cell_id"):
        _sample(cell_id=5_000_000)
    assert _sample(cell_id=4_999_999).cell_id == 4_999_999


def test_valid_records_still_flow_through_consumers():
    trace = _trace()
    assert trace.latest.ranked("persistence") == (_sample(),)
    assert trace.observed_history(2) == ((4, _sample()),)
    title, values = sampled_cell_scalar_map(trace, trace.latest, "persistence")
    assert title == "Non-decrease streak"
    assert values[2] == 3.0
    assert trace.to_dict()["latest_hotspots"][0]["cell_id"] == 2
    assert _sample().to_dict()["classification"] == "nondecreasing_3+"
