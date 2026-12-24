import json
from pathlib import Path

import pytest
from cfdx.probe_validation import ProbeSample, ProbeSeries
from cfdx.results_series import ResultFrame, ResultSeries

from cfdx import CFDXSession
from cfdx.application import (
    Application,
    DisplayObject,
    ResultDataset,
    ResultsChanged,
    build_results_state,
)


def sample_series(tmp_path: Path) -> ResultSeries:
    return ResultSeries(
        (
            ResultFrame(
                tmp_path / "result_000.vtu",
                0,
                0.0,
                True,
                ("pressure", "velocity"),
                0,
                "metadata",
            ),
            ResultFrame(
                tmp_path / "result_001.vtu", 1, 0.1, True, ("pressure",), 1, "metadata"
            ),
        )
    )


def test_results_snapshot_exposes_stable_frames_and_fields(tmp_path: Path) -> None:
    state = build_results_state(sample_series(tmp_path), directory=tmp_path)

    assert state.selected_frame_id == "result:0"
    assert state.selected_frame.path.endswith("result_000.vtu")
    assert state.field_names == ("pressure", "velocity")


def test_application_routes_result_selection_as_results_changed(tmp_path: Path) -> None:
    application = Application(CFDXSession())
    events = []
    application.events.subscribe(ResultsChanged, events.append)
    application.set_results(sample_series(tmp_path), directory=tmp_path)

    state = application.select_result_frame("result:1")
    state = application.select_result_field("pressure")

    assert state.results.selected_frame_id == "result:1"
    assert state.results.selected_field == "pressure"
    assert len(events) == 3

    with pytest.raises(KeyError):
        application.select_result_field("temperature")


def test_result_dataset_is_renderer_independent(tmp_path: Path) -> None:
    dataset = ResultDataset(
        stable_id="dataset:0",
        frame_id="result:0",
        path=str(tmp_path / "result_000.vtu"),
        fields=("p", "U"),
        time=0.25,
        iteration=12,
    )
    assert dataset.field_available("p")
    assert not dataset.field_available("T")


def test_display_object_round_trips_without_gui_dependencies() -> None:
    obj = DisplayObject(
        stable_id="display:pressure",
        kind="contour",
        dataset_id="dataset:0",
        field="p",
        parameters=(("levels", "12"), ("opacity", "0.75")),
    )
    assert DisplayObject.from_dict(obj.to_dict()) == obj
    assert obj.parameter_map() == {"levels": "12", "opacity": "0.75"}


def test_display_object_rejects_unknown_renderer_kind() -> None:
    with pytest.raises(ValueError, match="unsupported display object kind"):
        DisplayObject(stable_id="display:x", kind="vtk_actor", dataset_id="dataset:0")


def test_application_probe_csv_contract_round_trips_solver_history(
    tmp_path: Path,
) -> None:
    application = Application(CFDXSession())
    original = (
        ProbeSeries(
            "pressure",
            (0.5, 0.5, 0.5),
            (ProbeSample(1, 0.1, 101325.0), ProbeSample(2, 0.2, 101300.0)),
            field="p",
            unit="Pa",
        ),
    )
    path = application.export_probe_results(tmp_path / "case.probes.csv", original)

    assert path.is_file()
    loaded = application.read_probe_results(path)
    assert loaded == original


def test_application_probe_json_export_includes_version_and_live_buffer_metadata(
    tmp_path: Path,
) -> None:
    application = Application(CFDXSession())
    original = (
        ProbeSeries(
            "pressure",
            (0.5, 0.5, 0.5),
            (ProbeSample(1, 0.1, 101325.0), ProbeSample(2, 0.2, 101300.0)),
            field="p",
            unit="Pa",
        ),
    )

    path = application.export_probe_results_json(
        tmp_path / "stream.json", original, max_samples_per_probe=2000
    )

    assert path.is_file()
    document = json.loads(path.read_text(encoding="utf-8"))
    assert document["schema"] == "cfdx-probe-json"
    assert document["version"] == 1
    assert document["source"] == "live-stream-buffer"
    assert document["max_samples_per_probe"] == 2000
    assert document["probes"] == [
        {
            "name": "pressure",
            "point": [0.5, 0.5, 0.5],
            "field": "p",
            "unit": "Pa",
            "samples": [
                {"iteration": 1, "time": 0.1, "value": 101325.0},
                {"iteration": 2, "time": 0.2, "value": 101300.0},
            ],
        }
    ]
    with pytest.raises(ValueError, match="exceeds the declared live buffer limit"):
        application.export_probe_results_json(
            tmp_path / "oversized.json", original, max_samples_per_probe=1
        )


def test_display_object_from_dict_rejects_coerced_or_unknown_values() -> None:
    for data in (
        {"stable_id": None, "kind": "contour", "dataset_id": "d"},
        {"stable_id": 123, "kind": "contour", "dataset_id": ["x"]},
        {"stable_id": "  ", "kind": "contour", "dataset_id": "d"},
        {"stable_id": "s", "kind": "contour", "dataset_id": "d", "field": 42},
        {
            "stable_id": "s",
            "kind": "contour",
            "dataset_id": "d",
            "parameters": {1: None},
        },
        {"stable_id": "s", "kind": "contour", "dataset_id": "d", "extra": 1},
        {"kind": "contour", "dataset_id": "d"},
    ):
        with pytest.raises(ValueError):
            DisplayObject.from_dict(data)
    with pytest.raises(ValueError, match="duplicates"):
        DisplayObject("s", "contour", "d", parameters=(("a", "1"), ("a", "2")))
    with pytest.raises(ValueError, match="parameter values"):
        DisplayObject("s", "contour", "d", parameters=(("a", 2),))


def test_build_results_state_rejects_duplicate_frame_sequences(tmp_path: Path) -> None:
    series = ResultSeries(
        (
            ResultFrame(tmp_path / "a.vtu", 0, 0.0, True, ("p",), 0, "m"),
            ResultFrame(tmp_path / "b.vtu", 0, 1.0, True, ("p",), 1, "m"),
        )
    )
    with pytest.raises(ValueError, match="duplicate"):
        build_results_state(series)


def test_result_contracts_reject_invalid_values(tmp_path: Path) -> None:
    from cfdx.application import ResultsState

    with pytest.raises(ValueError):
        ResultDataset(stable_id=" ", frame_id="result:0", path="a.vtu", fields=("p",))
    with pytest.raises(ValueError):
        ResultDataset(
            stable_id="d",
            frame_id="result:0",
            path="a.vtu",
            fields=("p", "p"),
            time=float("nan"),
        )
    with pytest.raises(ValueError, match="selected_frame_id"):
        ResultsState(selected_frame_id="result:9")
    with pytest.raises(ValueError, match="selected_field"):
        ResultsState(selected_field="pressure")
