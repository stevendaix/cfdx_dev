from cfdx.monitors import MonitorSample, MonitorSeries


def test_monitor_series_is_iteration_synchronized():
    series = MonitorSeries("pressure", [])
    series.append(MonitorSample(1, 0.1, {"p": 2.0}))
    series.append(MonitorSample(2, 0.2, {"p": 2.1}))
    assert series.at(2).time == 0.2


def test_monitor_series_upsert_merges_values_for_same_timestep():
    series = MonitorSeries("solver", [])
    series.upsert(MonitorSample(3, 0.3, {"CFL": 0.5}))
    series.upsert(MonitorSample(3, 0.3, {"p": 1.0e-3}))
    assert len(series.samples) == 1
    assert series.at(3).values == {"CFL": 0.5, "p": 1.0e-3}


def test_monitor_series_upsert_reorders_out_of_order_callbacks():
    series = MonitorSeries("solver", [])
    series.upsert(MonitorSample(2, 0.2, {"p": 2.0}))
    series.upsert(MonitorSample(1, 0.1, {"CFL": 0.5}))
    assert [(sample.iteration, sample.time) for sample in series.samples] == [
        (1, 0.1),
        (2, 0.2),
    ]
    assert series.at(1).values["CFL"] == 0.5
    assert series.at(2).values["p"] == 2.0


def test_monitor_series_json_roundtrip_preserves_iteration_time_and_values(tmp_path):
    series = MonitorSeries("solver", [])
    series.upsert(MonitorSample(1, 0.1, {"CFL": 0.5}))
    series.upsert(MonitorSample(2, 0.2, {"p": 2.0e-3}))

    path = series.write_json(tmp_path / "monitor.json")
    restored = MonitorSeries.read_json(path)

    assert restored.name == "solver"
    assert [s.iteration for s in restored.samples] == [1, 2]
    assert [s.time for s in restored.samples] == [0.1, 0.2]
    assert restored.at(1).values["CFL"] == 0.5
    assert restored.at(2).values["p"] == 2.0e-3


def test_monitor_series_rejects_non_finite_persisted_values():
    payload = {
        "name": "solver",
        "samples": [{"iteration": 1, "time": 0.1, "values": {"p": float("nan")}}],
    }
    import pytest

    with pytest.raises(ValueError, match="invalid monitor value"):
        MonitorSeries.from_dict(payload)


def test_monitor_series_rejects_non_monotonic_persisted_samples():
    payload = {
        "name": "solver",
        "samples": [
            {"iteration": 2, "time": 0.2, "values": {"p": 1.0}},
            {"iteration": 1, "time": 0.1, "values": {"p": 2.0}},
        ],
    }
    import pytest

    with pytest.raises(ValueError, match="monotonic"):
        MonitorSeries.from_dict(payload)


def test_monitor_upsert_rejects_time_inconsistent_with_neighbours():
    import pytest

    series = MonitorSeries("solver", [])
    series.upsert(MonitorSample(1, 0.2, {"p": 1.0}))
    with pytest.raises(ValueError, match="monotonic"):
        series.upsert(MonitorSample(2, 0.1, {"p": 2.0}))
    assert [(s.iteration, s.time) for s in series.samples] == [(1, 0.2)]
    # A consistent out-of-order callback still merges and round-trips.
    series.upsert(MonitorSample(2, 0.3, {"p": 2.0}))
    series.upsert(MonitorSample(1, 0.2, {"CFL": 0.5}))
    restored = MonitorSeries.from_dict(series.to_dict())
    assert [(s.iteration, s.time) for s in restored.samples] == [(1, 0.2), (2, 0.3)]


def test_monitor_append_and_upsert_reject_non_finite_or_malformed_samples():
    import pytest

    series = MonitorSeries("solver", [])
    for sample in (
        MonitorSample(1, float("nan"), {"p": 1.0}),
        MonitorSample(1, 0.1, {"p": float("inf")}),
        MonitorSample(1, -0.1, {"p": 1.0}),
        MonitorSample(True, 0.1, {"p": 1.0}),  # type: ignore[arg-type]
        MonitorSample(1, 0.1, {"p": 10**400}),  # type: ignore[dict-item]
    ):
        with pytest.raises(ValueError, match="invalid monitor"):
            series.append(sample)
        with pytest.raises(ValueError, match="invalid monitor"):
            series.upsert(sample)
    assert series.samples == []


def test_monitor_from_dict_rejects_overflow_and_negative_time():
    import pytest

    for sample in (
        {"iteration": 1, "time": 10**400, "values": {}},
        {"iteration": 1, "time": 0.1, "values": {"p": 10**400}},
        {"iteration": 1, "time": -1.0, "values": {}},
    ):
        with pytest.raises(ValueError, match="invalid monitor"):
            MonitorSeries.from_dict({"name": "solver", "samples": [sample]})
    with pytest.raises(ValueError, match="invalid monitor"):
        MonitorSeries.from_dict([])  # type: ignore[arg-type]


def test_monitor_read_json_rejects_duplicate_fields_and_deep_nesting(tmp_path):
    import pytest

    path = tmp_path / "monitor.json"
    path.write_text('{"name": "a", "name": "b", "samples": []}')
    with pytest.raises(ValueError, match="duplicate"):
        MonitorSeries.read_json(path)
    path.write_text("[" * 10000 + "]" * 10000)
    with pytest.raises(ValueError, match="nested"):
        MonitorSeries.read_json(path)
    path.write_text("[]")
    with pytest.raises(ValueError, match="invalid monitor"):
        MonitorSeries.read_json(path)


def test_monitor_rejects_hostile_subclasses_and_unbounded_names():
    import os

    import pytest

    class HostileStr(str):
        def strip(self, *args):  # type: ignore[override]
            raise RuntimeError("strip")

    class HostileFloat(float):
        def __float__(self):  # type: ignore[override]
            raise RuntimeError("float")

    class HostileIndex:
        def __index__(self):
            raise RuntimeError("index")

    class HostileMapping(dict):
        def items(self):  # type: ignore[override]
            raise RuntimeError("items")

    class HostileList(list):
        def __iter__(self):  # type: ignore[override]
            raise RuntimeError("iter")

    class HostilePath(os.PathLike):
        def __fspath__(self):
            raise RuntimeError("fspath")

    class BytesPath(os.PathLike):
        def __fspath__(self):
            return b"/tmp/monitor.json"

    series = MonitorSeries("solver", [])
    for sample in (
        MonitorSample(HostileIndex(), 0.1, {"p": 1.0}),  # type: ignore[arg-type]
        MonitorSample(2**64, 0.1, {"p": 1.0}),
        MonitorSample(1, HostileFloat(0.1), {"p": 1.0}),
        MonitorSample(1, 0.1, {"p": HostileFloat(1.0)}),
        MonitorSample(1, 0.1, HostileMapping(p=1.0)),
        MonitorSample(1, 0.1, {"p\u200b": 1.0}),
    ):
        with pytest.raises(ValueError, match="invalid monitor"):
            series.append(sample)
    assert series.samples == []
    with pytest.raises(ValueError, match="invalid monitor"):
        MonitorSeries(HostileStr("solver"), []).to_dict()  # type: ignore[arg-type]
    with pytest.raises(ValueError, match="invalid monitor"):
        MonitorSeries("s" * 1025, []).to_dict()
    with pytest.raises(ValueError, match="invalid monitor"):
        MonitorSeries("solver", HostileList()).to_dict()  # type: ignore[arg-type]
    with pytest.raises(ValueError, match="invalid monitor"):
        MonitorSeries.from_dict(HostileMapping(name="solver", samples=[]))
    with pytest.raises(TypeError, match="path"):
        series.write_json(HostilePath())  # type: ignore[arg-type]
    with pytest.raises(TypeError, match="path"):
        series.write_json(BytesPath())  # type: ignore[arg-type]


def test_monitor_normalizes_signed_zero_and_bounds_values():
    import math

    import pytest

    series = MonitorSeries("solver", [])
    series.append(MonitorSample(1, -0.0, {"p": -0.0}))
    assert math.copysign(1.0, series.samples[0].time) == 1.0
    assert math.copysign(1.0, series.samples[0].values["p"]) == 1.0
    assert "-0.0" not in str(series.to_dict())
    # The live producer caps residuals at 4096 names plus CFL.
    full = {f"v{i}": 1.0 for i in range(4097)}
    series.upsert(MonitorSample(2, 0.2, full))
    with pytest.raises(ValueError, match="invalid monitor values"):
        series.append(MonitorSample(3, 0.3, {**full, "extra": 1.0}))
    with pytest.raises(ValueError, match="invalid monitor values"):
        MonitorSeries.from_dict(
            {
                "name": "solver",
                "samples": [
                    {"iteration": 1, "time": 0.0, "values": {**full, "x": 1.0}}
                ],
            }
        )
    # Merging two in-bound samples must not exceed the bound either.
    merged = MonitorSeries("solver", [])
    merged.upsert(MonitorSample(1, 0.0, {f"a{i}": 1.0 for i in range(3000)}))
    with pytest.raises(ValueError, match="invalid monitor values"):
        merged.upsert(MonitorSample(1, 0.0, {f"b{i}": 1.0 for i in range(3000)}))
    assert len(merged.samples[0].values) == 3000


def test_monitor_live_upserts_stay_fast_and_still_reject_malformed_series():
    import time

    import pytest

    # The execution controller upserts once per solver metrics line; the
    # whole history must not be revalidated on every callback.
    series = MonitorSeries("solver", [])
    started = time.perf_counter()
    for iteration in range(3000):
        series.upsert(
            MonitorSample(iteration, float(iteration), {"p": 1.0, "CFL": 0.5})
        )
    assert time.perf_counter() - started < 5.0
    assert len(series.samples) == 3000
    assert series.at(2999).values == {"p": 1.0, "CFL": 0.5}
    # A malformed prebuilt series is still rejected on first mutation,
    # and replacing the sample list invalidates any validated state.
    bad = MonitorSeries("solver", [MonitorSample(1, float("nan"), {"p": 1.0})])
    with pytest.raises(ValueError, match="invalid monitor"):
        bad.append(MonitorSample(2, 0.2, {"p": 1.0}))
    series.samples = [MonitorSample(1, float("nan"), {"p": 1.0})]
    with pytest.raises(ValueError, match="invalid monitor"):
        series.append(MonitorSample(2, 0.2, {"p": 1.0}))
