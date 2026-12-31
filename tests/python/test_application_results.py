import json
import os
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
    # Duplicate sequences are now rejected at ResultSeries construction
    # (sequence must match position), before build_results_state sees them.
    with pytest.raises(ValueError, match="sequence"):
        ResultSeries(
            (
                ResultFrame(tmp_path / "a.vtu", 0, 0.0, True, ("p",), 0, "metadata"),
                ResultFrame(tmp_path / "b.vtu", 0, 1.0, True, ("p",), 1, "metadata"),
            )
        )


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


class _BytesPath(os.PathLike):
    def __fspath__(self) -> bytes:
        return b"/tmp/probes.csv"


class _IntPath(os.PathLike):
    def __fspath__(self) -> int:
        return 123


_UNCLEAN_PATHS = (
    123,
    b"/tmp/probes.csv",
    None,
    "",
    "   ",
    "a\x00b",
    "a\nb",
    "a\ud800b",
    "x" * 4097,
    _BytesPath(),
    _IntPath(),
)


def _probe_series() -> tuple[ProbeSeries, ...]:
    return (
        ProbeSeries(
            "pressure",
            (0.5, 0.5, 0.5),
            (ProbeSample(1, 0.1, 101325.0),),
            field="p",
            unit="Pa",
        ),
    )


def test_application_path_methods_reject_unclean_paths(tmp_path: Path) -> None:
    # Pre-wrapping in Path() turned "" into "." (open_results silently
    # opened the cwd) and leaked raw TypeError/UnicodeEncodeError/OSError
    # for non-text, surrogate and over-long paths, unlike the ValueError
    # boundary Project/DAT paths already enforce.
    application = Application(CFDXSession())
    application.set_results(None, directory=tmp_path)
    application.select("stable", "kind", "label")
    for bad in _UNCLEAN_PATHS:
        with pytest.raises(ValueError):
            application.read_probe_results(bad)  # type: ignore[arg-type]
        with pytest.raises(ValueError):
            application.export_probe_results(bad, _probe_series())  # type: ignore[arg-type]
        with pytest.raises(ValueError):
            application.export_probe_results_json(bad, _probe_series())  # type: ignore[arg-type]
        with pytest.raises(ValueError):
            application.open_results(bad)  # type: ignore[arg-type]
        with pytest.raises(ValueError):
            application.inspect_case_file(bad)  # type: ignore[arg-type]
        with pytest.raises(ValueError):
            application.load_mesh(bad)  # type: ignore[arg-type]
        if bad is not None:
            with pytest.raises(ValueError):
                application.set_results(None, directory=bad)  # type: ignore[arg-type]
    # Rejections must not mutate the application state.
    assert application.results.directory == str(tmp_path)
    assert application.selection.stable_id == "stable"
    assert application.mesh_catalog is None


def test_application_export_validates_path_before_consuming_series(
    tmp_path: Path,
) -> None:
    application = Application(CFDXSession())
    consumed: list[ProbeSeries] = []

    def series():
        consumed.extend(_probe_series())
        yield from _probe_series()

    with pytest.raises(ValueError):
        application.export_probe_results("", series())
    assert consumed == []
    assert not list(tmp_path.iterdir())


def test_application_inspect_case_file_directory_is_not_file_not_found(
    tmp_path: Path,
) -> None:
    application = Application(CFDXSession())
    with pytest.raises(IsADirectoryError):
        application.inspect_case_file(tmp_path)
    with pytest.raises(FileNotFoundError):
        application.inspect_case_file(tmp_path / "missing.h5")


def test_application_open_results_still_opens_a_real_directory(
    tmp_path: Path,
) -> None:
    application = Application(CFDXSession())
    state = application.open_results(str(tmp_path))
    assert state.results.directory == str(tmp_path)
    assert state.results.frames == ()


class _EvilStr(str):
    def strip(self) -> str:  # type: ignore[override]
        raise RuntimeError("evil strip")

    def __hash__(self) -> int:
        raise RuntimeError("evil hash")


def test_results_contracts_reject_unclean_paths_directly(tmp_path: Path) -> None:
    # The facade validates paths, but the exported contracts are also built
    # directly: build_results_state stringified any object as the directory
    # (123 -> "123", bytes -> "b'/tmp/x'", an exotic PathLike -> its repr)
    # and a NUL/newline/surrogate/over-long path was stored verbatim in
    # ResultsState/ResultFrameState/ResultDataset, only failing far later.
    from cfdx.application import ResultFrameState, ResultsState

    for bad in _UNCLEAN_PATHS:
        if bad is not None:
            with pytest.raises(ValueError):
                build_results_state(None, directory=bad)  # type: ignore[arg-type]
        with pytest.raises(ValueError):
            build_results_state(
                ResultSeries((ResultFrame(bad, 0),))  # type: ignore[arg-type]
            )
    for bad_text in ("", "   ", "a\x00b", "a\nb", "a\ud800b", "a\u202eb", "x" * 4097):
        with pytest.raises(ValueError):
            ResultsState(directory=bad_text)
        with pytest.raises(ValueError):
            ResultFrameState("result:0", bad_text, 0, None, None, True, ())
        with pytest.raises(ValueError):
            ResultDataset("d", "result:0", bad_text, ("p",))
    with pytest.raises(ValueError):
        ResultsState(directory=_EvilStr("ok"))  # type: ignore[arg-type]
    # Valid forms keep working and are stored as plain path text.
    state = build_results_state(sample_series(tmp_path), directory=tmp_path)
    assert state.directory == str(tmp_path)
    assert ResultsState(directory=str(tmp_path)).directory == str(tmp_path)


def test_build_results_state_rejects_non_series_and_non_text_selection(
    tmp_path: Path,
) -> None:
    # A non-series leaked a raw AttributeError and a non-text selection was
    # silently dropped (123) or crashed on hashing (list/dict/hostile str),
    # instead of the ValueError contract every other field here enforces.
    for bad_series in (123, "series"):
        with pytest.raises(ValueError):
            build_results_state(bad_series)  # type: ignore[arg-type]
    # Malformed frames are now rejected at ResultSeries construction.
    for bad_frames in ("frames", (object(),)):
        with pytest.raises(ValueError):
            ResultSeries(bad_frames)  # type: ignore[arg-type]
    series = sample_series(tmp_path)
    for bad_selection in (123, ["result:0"], {"x": 1}, _EvilStr("result:0")):
        with pytest.raises(ValueError):
            build_results_state(series, selected_frame_id=bad_selection)  # type: ignore[arg-type]
        with pytest.raises(ValueError):
            build_results_state(series, selected_field=bad_selection)  # type: ignore[arg-type]
    # An unknown but well-formed selection still falls back (stale UI state).
    state = build_results_state(
        series, selected_frame_id="result:99", selected_field="gone"
    )
    assert state.selected_frame_id is None
    assert state.selected_field == "pressure"


def test_results_contracts_reject_hostile_str_subclasses() -> None:
    from cfdx.application import ResultFrameState, ResultsState

    with pytest.raises(ValueError):
        ResultFrameState("result:0", "a.vtu", 0, None, None, True, (_EvilStr("p"),))  # type: ignore[arg-type]
    with pytest.raises(ValueError):
        ResultsState(
            frames=(
                ResultFrameState("result:0", "a.vtu", 0, None, None, True, ("p",)),
            ),
            selected_field=_EvilStr("p"),  # type: ignore[arg-type]
        )
    with pytest.raises(ValueError):
        DisplayObject("s", _EvilStr("surface"), "d")  # type: ignore[arg-type]


def test_results_contracts_use_clean_bounded_names_and_exact_numbers() -> None:
    # results_series/results_series_panel already reject format/line-separator
    # characters in displayed names, cap field names at 1024 chars / 4096
    # fields and bound iteration to the native UInt64. These application
    # contracts accepted the same values verbatim (bidi field, 100k-char id,
    # 50k fields, iteration 2**64), leaked OverflowError for a huge int time
    # and RuntimeError from hostile int/float/list subclasses, and embedded
    # an unbounded kind/unknown-key repr in error messages.
    from cfdx.application import ResultFrameState, ResultsState

    for bad_name in ("p\u202e", "p\u2028", "p\u2029", "x" * 1025):
        with pytest.raises(ValueError):
            ResultDataset("d", "result:0", "a.vtu", (bad_name,))
        with pytest.raises(ValueError):
            ResultDataset(bad_name, "result:0", "a.vtu", ("p",))
        with pytest.raises(ValueError):
            DisplayObject("s", "contour", "d", field=bad_name)
    with pytest.raises(ValueError):
        ResultDataset("d", "result:0", "a.vtu", tuple(f"f{i}" for i in range(4097)))
    with pytest.raises(ValueError):
        ResultDataset("d", "result:0", "a\u2028.vtu", ("p",))
    with pytest.raises(ValueError):
        ResultDataset("d", "result:0", "a.vtu", ("p",), iteration=2**64)
    with pytest.raises(ValueError):
        ResultDataset("d", "result:0", "a.vtu", ("p",), time=10**5000)
    dataset = ResultDataset("d", "result:0", "a.vtu", ("p",), time=-0.0)
    assert dataset.time == 0.0
    assert str(dataset.time) == "0.0"

    class _EvilInt(int):
        def __lt__(self, other: object) -> bool:  # type: ignore[override]
            raise RuntimeError("evil lt")

    class _EvilFloat(float):
        def __float__(self) -> float:  # type: ignore[override]
            raise RuntimeError("evil float")

    class _EvilList(list):
        def __iter__(self):  # type: ignore[override]
            raise RuntimeError("evil iter")

    class _EvilRepr:
        def __repr__(self) -> str:
            raise RuntimeError("evil repr")

    with pytest.raises(ValueError):
        ResultDataset("d", "result:0", "a.vtu", ("p",), iteration=_EvilInt(3))  # type: ignore[arg-type]
    with pytest.raises(ValueError):
        ResultDataset("d", "result:0", "a.vtu", ("p",), time=_EvilFloat(1.5))  # type: ignore[arg-type]
    with pytest.raises(ValueError):
        ResultDataset("d", "result:0", "a.vtu", _EvilList(["p"]))  # type: ignore[arg-type]
    with pytest.raises(ValueError):
        ResultsState(frames=_EvilList([]))  # type: ignore[arg-type]
    with pytest.raises(ValueError, match="unsupported display object kind"):
        DisplayObject("s", _EvilRepr(), "d")  # type: ignore[arg-type]
    with pytest.raises(ValueError) as kind_error:
        DisplayObject("s", "x" * 100000, "d")
    assert len(str(kind_error.value)) < 200
    with pytest.raises(ValueError) as key_error:
        DisplayObject.from_dict(
            {"stable_id": "s", "kind": "contour", "dataset_id": "d", "x" * 100000: 1}
        )
    assert len(str(key_error.value)) < 200
    with pytest.raises(ValueError):
        DisplayObject("s", "contour", "d", parameters=(("a", "\u202e" + "x" * 5000),))
    with pytest.raises(ValueError):
        DisplayObject(
            "s",
            "contour",
            "d",
            parameters=tuple((f"k{i}", "v") for i in range(4097)),
        )
    # The field-name union feeds the panel combo box: bound it like the
    # series panel does instead of materialising an unbounded union.
    frames = tuple(
        ResultFrameState(
            f"result:{i}",
            f"a{i}.vtu",
            i,
            None,
            None,
            True,
            tuple(f"f{i}_{j}" for j in range(100)),
        )
        for i in range(50)
    )
    with pytest.raises(ValueError):
        ResultsState(frames=frames)
