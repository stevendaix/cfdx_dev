"""Fail-closed hotspot trace contracts, non-finite/mismatched/scoped reads."""

from __future__ import annotations

import json
from pathlib import Path

import pytest
from cfdx.cell_convergence import (
    CellConvergenceError,
    cell_trace_metric_name,
    read_cell_trace,
    sampled_cell_scalar_map,
)


def fixture_trace(tmp_path: Path) -> Path:
    source = tmp_path / "cell_convergence.jsonl"
    header = {
        "kind": "header",
        "format": "CFDX-CELL-CONVERGENCE",
        "schema_version": 1,
        "mesh_source": "/work/mesh.cfdx.h5",
        "n_cells": 6,
        "n_faces": 20,
        "every": 1,
        "top_k": 3,
        "reference_relative_tolerance": 1e-6,
    }
    cell = {
        "cell_id": 2,
        "center": [-1.0, 0.1, 6],
        "momentum_abs": [0.2, 0, 0.02],
        "momentum_scaled": 0.1,
        "mass_imbalance_abs": 0.004,
        "nondecrease_streak": 3,
    }
    frame = {
        "kind": "frame",
        "iteration": 4,
        "assessed": 6,
        "nonfinite": 0,
        "momentum_above_reference": 5,
        "persistent_momentum_cells": 2,
        "operator_comparable": True,
        "rhs_scale": [2, 1, 1],
        "cells": [cell],
    }
    end = {"kind": "end", "iterations": 4, "last_frame_iteration": 4}
    source.write_text("".join(json.dumps(row) + "\n" for row in (header, frame, end)))
    return source


def test_correct_spatial_hotspot_and_no_qualification_claim(tmp_path):
    data = read_cell_trace(fixture_trace(tmp_path))
    assert data.complete
    assert data.accepted_iterations == 4
    assert len(data.frames) == 1
    sample = data.latest.cells[0]
    assert sample.center == (-1.0, 0.1, 6.0)
    assert sample.stagnant
    assert sample.cell_id == 2
    assert sample.momentum_scaled == pytest.approx(0.1)
    assert data.latest.ranked("persistence") == (sample,)
    assert not data.to_dict()["solver_convergence_certificate"]
    assert "top-K" in data.to_dict()["spatial_coverage"]
    assert len(data.sha256) == 64


def test_live_file_only_discards_uncommitted_final_fragment(tmp_path):
    source = fixture_trace(tmp_path)
    payload = source.read_bytes().splitlines(keepends=True)
    source.write_bytes(payload[0] + payload[1] + b'{"kind":"end","iteration')
    trace = read_cell_trace(source)
    assert not trace.complete
    assert trace.latest.iteration == 4


def test_header_only_live_file(tmp_path):
    source = fixture_trace(tmp_path)
    source.write_bytes(source.read_bytes().splitlines(keepends=True)[0])
    assert read_cell_trace(source).latest is None


@pytest.mark.parametrize(
    "mutate,match",
    [
        (lambda h, f, e: h.update({"format": "WRONG"}), "format|supported"),
        (lambda h, f, e: h.update({"mesh_source": ""}), "mesh source"),
        (lambda h, f, e: h.update({"n_cells": True}), "n_cells"),
        (lambda h, f, e: h.update({"top_k": 0}), "top_k"),
        (lambda h, f, e: f.update({"assessed": 7}), "counts"),
        (lambda h, f, e: f.update({"nonfinite": 1}), "counts"),
        (lambda h, f, e: f.update({"operator_comparable": "true"}), "boolean"),
        (lambda h, f, e: f.update({"rhs_scale": [1, 0, 1]}), "positive"),
        (
            lambda h, f, e: f.update({"cells": [{**f["cells"][0], "cell_id": 6}]}),
            "out-of-range",
        ),
        (
            lambda h, f, e: f.update({"cells": [f["cells"][0], f["cells"][0]]}),
            "duplicate",
        ),
        (
            lambda h, f, e: f["cells"][0].update({"center": [0, float("nan"), 0]}),
            "non-finite",
        ),
        (
            lambda h, f, e: f["cells"][0].update({"momentum_scaled": 0.5}),
            "does not match",
        ),
        (
            lambda h, f, e: f["cells"][0].update({"nondecrease_streak": 7}),
            "persistence",
        ),
        (
            lambda h, f, e: f["cells"][0].update({"mass_imbalance_abs": -1}),
            "nonnegative",
        ),
        (lambda h, f, e: e.update({"iterations": 3}), "disagrees"),
        (lambda h, f, e: e.update({"last_frame_iteration": 3}), "disagrees"),
    ],
)
def test_invalid_trace_fail_closed(tmp_path, mutate, match):
    source = fixture_trace(tmp_path)
    h, f, e = [json.loads(line) for line in source.read_text().splitlines()]
    mutate(h, f, e)
    source.write_text("\n".join(json.dumps(row) for row in (h, f, e)) + "\n")
    with pytest.raises(CellConvergenceError, match=match):
        read_cell_trace(source)


def test_duplicate_key_rejected(tmp_path):
    source = fixture_trace(tmp_path)
    source.write_text(
        source.read_text().replace('"cell_id": 2', '"cell_id": 2, "cell_id": 2')
    )
    with pytest.raises(CellConvergenceError, match="duplicate"):
        read_cell_trace(source)


def test_file_budgets_and_symlinks_fail_closed(tmp_path):
    source = fixture_trace(tmp_path)
    source.write_bytes(source.read_bytes() + b" " * 2048)
    with pytest.raises(CellConvergenceError, match="budget"):
        read_cell_trace(source, max_bytes=1024)
    alias = tmp_path / "alias.jsonl"
    alias.symlink_to(source)
    with pytest.raises(CellConvergenceError, match="open trace safely"):
        read_cell_trace(alias)


def test_incomplete_or_out_of_order_frames_not_certified(tmp_path):
    source = fixture_trace(tmp_path)
    lines = source.read_text().splitlines()
    source.write_text(
        lines[0] + "\n" + lines[1] + "\n" + lines[1] + "\n" + lines[2] + "\n"
    )
    with pytest.raises(CellConvergenceError, match="increase"):
        read_cell_trace(source)


def test_no_corruption_if_last_partial_line_is_not_ascii(tmp_path):
    source = fixture_trace(tmp_path)
    lines = source.read_bytes().splitlines(keepends=True)
    source.write_bytes(b"".join(lines[:2]) + b"\xff\xfe")
    assert not read_cell_trace(source).complete


def test_jsonl_cli_smoke(tmp_path, capsys):
    from cfdx.cell_convergence import main

    assert main([str(fixture_trace(tmp_path)), "--metric", "persistence"]) == 0
    text = capsys.readouterr().out
    assert "cell        2" in text
    assert "no convergence certificate" in text


def test_ranked_limits(tmp_path):
    frame = read_cell_trace(fixture_trace(tmp_path)).latest
    with pytest.raises(ValueError, match="momentum"):
        frame.ranked("other")
    with pytest.raises(ValueError, match="limit"):
        frame.ranked(limit=0)


def test_no_accepted_iteration_complete_but_not_converged(tmp_path):
    source = fixture_trace(tmp_path)
    header = source.read_text().splitlines()[0]
    source.write_text(
        header
        + "\n"
        + json.dumps({"kind": "end", "iterations": 0, "last_frame_iteration": 0})
        + "\n"
    )
    trace = read_cell_trace(source)
    assert trace.complete
    assert trace.accepted_iterations == 0
    assert trace.latest is None
    assert not trace.to_dict()["solver_convergence_certificate"]


def test_end_marker_allows_last_periodic_frame_before_last_iteration(tmp_path):
    source = fixture_trace(tmp_path)
    h, f, e = [json.loads(line) for line in source.read_text().splitlines()]
    e["iterations"] = 7
    source.write_text("\n".join(json.dumps(row) for row in (h, f, e)) + "\n")
    trace = read_cell_trace(source)
    assert trace.complete
    assert trace.accepted_iterations == 7
    assert trace.latest.iteration == 4


def test_reject_end_with_zero_accepted_and_positive_frame(tmp_path):
    source = fixture_trace(tmp_path)
    lines = source.read_text().splitlines()
    e = json.loads(lines[-1])
    e["iterations"] = 0
    source.write_text("\n".join(lines[:-1] + [json.dumps(e)]) + "\n")
    with pytest.raises(CellConvergenceError, match="end marker"):
        read_cell_trace(source)


def test_observed_history_does_not_interpolate_missing_samples(tmp_path):
    trace = read_cell_trace(fixture_trace(tmp_path))
    history = trace.observed_history(2)
    assert len(history) == 1
    assert history[0][0] == 4
    assert history[0][1].cell_id == 2
    assert trace.observed_history(3) == ()  # unobserved is NOT converged
    with pytest.raises(ValueError, match="cell ID"):
        trace.observed_history(trace.n_cells)
    with pytest.raises(ValueError, match="cell ID"):
        trace.observed_history(True)


def test_sampled_sparse_cell_map_preserves_unknown_cells(tmp_path):
    trace = read_cell_trace(fixture_trace(tmp_path))
    title, values = sampled_cell_scalar_map(trace, trace.latest, "momentum")
    assert title == "Momentum / RHS"
    assert len(values) == trace.n_cells
    assert values[2] == pytest.approx(0.1)
    assert str(values[0]) == "nan"
    title, values = sampled_cell_scalar_map(trace, trace.latest, "persistence")
    assert title == "Non-decrease streak"
    assert values[2] == 3.0
    with pytest.raises(ValueError, match="metric"):
        cell_trace_metric_name("wrong")


def _rewrite(tmp_path, mutate):
    source = fixture_trace(tmp_path)
    rows = [json.loads(line) for line in source.read_text().splitlines()]
    mutate(*rows, rows)
    source.write_text("".join(json.dumps(row) + "\n" for row in rows))
    return source


@pytest.mark.parametrize(
    "mutate,match",
    [
        (lambda h, f, e, r: h.update(schema_version=True), "supported"),
        (lambda h, f, e, r: h.update(schema_version=1.0), "supported"),
        (lambda h, f, e, r: h.update(reference_relative_tolerance=-1), "tolerance"),
        (lambda h, f, e, r: h.pop("reference_relative_tolerance"), "tolerance"),
        (lambda h, f, e, r: h.update(convergence_certificate=True), "certificate"),
        # A streak of 4 at iteration 4 would need four transitions, but the
        # first accepted iteration starts every streak at 0.
        (lambda h, f, e, r: f["cells"][0].update(nondecrease_streak=4), "persistence"),
        (lambda h, f, e, r: f.update(operator_comparable=False), "persistent"),
        (
            lambda h, f, e, r: f["cells"][0].update(center=[10**400, 0, 0]),
            "center",
        ),
        # Sampled cells are a subset of the assessed/above/persistent totals.
        (
            lambda h, f, e, r: f.update(
                momentum_above_reference=0, persistent_momentum_cells=0
            ),
            "above reference|persistent",
        ),
        (
            lambda h, f, e, r: f.update(persistent_momentum_cells=0),
            "persistent",
        ),
        (
            lambda h, f, e, r: f.update(
                assessed=0,
                nonfinite=6,
                momentum_above_reference=0,
                persistent_momentum_cells=0,
            ),
            "top-K",
        ),
    ],
)
def test_native_recorder_invariants_fail_closed(tmp_path, mutate, match):
    with pytest.raises(CellConvergenceError, match=match):
        read_cell_trace(_rewrite(tmp_path, mutate))


def test_rhs_scale_is_frozen_between_frames(tmp_path):
    def mutate(h, f, e, rows):
        second = json.loads(json.dumps(f))
        second["iteration"] = 5
        second["rhs_scale"] = [4, 1, 1]
        second["cells"][0]["momentum_scaled"] = 0.05
        second["cells"][0]["nondecrease_streak"] = 0
        rows.insert(2, second)
        e.update(iterations=5, last_frame_iteration=5)

    with pytest.raises(CellConvergenceError, match="RHS scale changed"):
        read_cell_trace(_rewrite(tmp_path, mutate))


def test_api_guards_reject_malformed_arguments(tmp_path):
    from cfdx.cell_convergence import CellFrame, CellSample

    trace = read_cell_trace(fixture_trace(tmp_path))
    with pytest.raises(ValueError, match="limit"):
        trace.latest.ranked(limit=True)
    with pytest.raises(ValueError, match="metric"):
        cell_trace_metric_name(["momentum"])  # type: ignore[arg-type]
    with pytest.raises(ValueError, match="budget"):
        read_cell_trace(fixture_trace(tmp_path), max_bytes=100000.5)  # type: ignore[arg-type]
    with pytest.raises(CellConvergenceError, match="path"):
        read_cell_trace(123)  # type: ignore[arg-type]
    for cell_id in (-1, True):
        with pytest.raises(ValueError, match="cell_id"):
            CellSample(cell_id, (0, 0, 0), (0, 0, 0), 9.9, 0, 0)  # type: ignore[arg-type]
    frame = CellFrame(
        4,
        6,
        0,
        5,
        2,
        True,
        (2.0, 1.0, 1.0),
        (CellSample(trace.n_cells, (0, 0, 0), (0, 0, 0), 9.9, 0, 0),),
    )
    with pytest.raises(ValueError, match="cell ID"):
        sampled_cell_scalar_map(trace, frame)


def test_trace_rejects_unencodable_mesh_source_and_huge_counts(tmp_path) -> None:
    header = {
        "kind": "header",
        "format": "CFDX-CELL-CONVERGENCE",
        "schema_version": 1,
        "mesh_source": "/work/mesh.cfdx.h5",
        "n_cells": 6,
        "n_faces": 20,
        "every": 1,
        "top_k": 3,
        "reference_relative_tolerance": 1e-6,
    }
    for mutation in (
        {"mesh_source": "\ud800mesh"},
        {"mesh_source": "mesh\nname"},
        {"n_faces": 10**400},
    ):
        path = tmp_path / "trace.jsonl"
        # ensure_ascii keeps the lone surrogate as a JSON escape, as a
        # malformed producer would emit it.
        path.write_text(json.dumps({**header, **mutation}) + "\n", encoding="utf-8")
        with pytest.raises(CellConvergenceError):
            read_cell_trace(path)


def test_direct_frame_rejects_nonfinite_metrics(tmp_path) -> None:
    from cfdx.cell_convergence import CellFrame, CellSample

    trace = read_cell_trace(fixture_trace(tmp_path))
    for score in (float("nan"), float("inf"), -1.0, True):
        # Direct construction rejects garbage metrics immediately.
        with pytest.raises(ValueError, match="finite|numeric"):
            CellSample(2, (0, 0, 0), (0, 0, 0), score, 0, 0)  # type: ignore[arg-type]
    # A sample mutated after construction is still rejected by consumers.
    # The frame stores a revalidated snapshot, so mutate the stored copy.
    sample = CellSample(2, (0, 0, 0), (0, 0, 0), 1.0, 0, 0)
    frame = CellFrame(4, 6, 0, 5, 2, True, (2.0, 1.0, 1.0), (sample,))
    object.__setattr__(frame.cells[0], "momentum_scaled", float("nan"))
    with pytest.raises(ValueError, match="finite"):
        frame.ranked()
    with pytest.raises(ValueError, match="finite"):
        sampled_cell_scalar_map(trace, frame)


def test_hostile_subclasses_and_format_text_fail_closed(tmp_path) -> None:
    import os

    from cfdx.cell_convergence import CellFrame, CellSample, CellTrace

    class BoomInt(int):
        def __lt__(self, other):
            raise RuntimeError("boom")

        __gt__ = __lt__

    class LyingInt(int):
        def __lt__(self, other):
            return False

        __gt__ = __lt__

    class BoomFloat(float):
        def __float__(self):
            raise RuntimeError("boom")

    class BoomStr(str):
        def __hash__(self):
            raise RuntimeError("boom")

        __eq__ = __hash__

        def __iter__(self):
            raise RuntimeError("boom")

    class BoomList(list):
        def __iter__(self):
            raise RuntimeError("boom")

        __len__ = __iter__

    class BoomIndex:
        def __index__(self):
            raise RuntimeError("boom")

    class BoomPath(os.PathLike):
        def __fspath__(self):
            raise RuntimeError("boom")

    # Hostile subclasses are normalised to exact values, never stored and
    # never escaping as raw RuntimeError; a lying bound is really checked.
    sample = CellSample(
        BoomInt(2), BoomList([0, 0, 0]), (0, 0, 0), BoomFloat(0.5), 0, BoomInt(3)
    )
    assert type(sample.cell_id) is int and sample.cell_id == 2
    assert type(sample.momentum_scaled) is float
    assert type(sample.nondecrease_streak) is int
    with pytest.raises(CellConvergenceError, match="cell_id"):
        CellSample(LyingInt(10**30), (0, 0, 0), (0, 0, 0), 0.5, 0, 0)
    frame = CellFrame(BoomInt(4), 6, 0, 5, 1, True, (2.0, 1.0, 1.0), BoomList([sample]))
    assert type(frame.iteration) is int and type(frame.cells) is tuple
    trace = CellTrace(
        BoomStr("/work/mesh.h5"),
        BoomInt(6),
        20,
        1,
        3,
        BoomList([frame]),
        True,
        BoomInt(4),
        BoomStr("a" * 64),
        "/work/cell_convergence.jsonl",
    )
    assert type(trace.mesh_source) is str and type(trace.sha256) is str
    assert type(trace.n_cells) is int and type(trace.accepted_iterations) is int
    assert cell_trace_metric_name(BoomStr("mass")) == "|mass defect|"
    assert frame.ranked(BoomStr("momentum"), BoomInt(5)) == (sample,)
    with pytest.raises(ValueError, match="limit"):
        frame.ranked(limit=BoomIndex())  # type: ignore[arg-type]
    with pytest.raises(ValueError, match="cell ID"):
        trace.observed_history(BoomIndex())  # type: ignore[arg-type]
    # Format/bidi/separator/blank text is refused, direct and via reader.
    for bad in ("/work/\u202eevil.h5", "/work/a\u2028b.h5", "/work/a\x85b.h5", "  "):
        with pytest.raises(CellConvergenceError, match="mesh_source"):
            CellTrace(bad, 6, 20, 1, 3, (frame,), True, 4, "a" * 64, "/work/t.jsonl")
    header = {
        "kind": "header",
        "format": "CFDX-CELL-CONVERGENCE",
        "schema_version": 1,
        "mesh_source": "/work/\u202eevil.h5",
        "n_cells": 6,
        "n_faces": 20,
        "every": 1,
        "top_k": 3,
        "reference_relative_tolerance": 1e-6,
    }
    source = tmp_path / "trace.jsonl"
    source.write_text(json.dumps(header) + "\n", encoding="utf-8")
    with pytest.raises(CellConvergenceError, match="mesh source"):
        read_cell_trace(source)
    # Path and budget boundaries fail with the labelled error, not raw
    # RuntimeError/TypeError/OSError.
    for bad_path in (BoomPath(), "/tmp/a\x00b", "   ", "/tmp/\u202eevil.jsonl"):
        with pytest.raises(CellConvergenceError, match="path"):
            read_cell_trace(bad_path)  # type: ignore[arg-type]
    with pytest.raises(CellConvergenceError, match="path"):
        read_cell_trace("/tmp/" + "a" * 5000)
    assert read_cell_trace(
        fixture_trace(tmp_path), max_bytes=BoomInt(1024 * 1024)
    ).complete
