import pytest
from cfdx.probe_validation import ProbeSample, ProbeSeries

from cfdx import probe_plot


class _FakePyQtGraph:
    @staticmethod
    def mkPen(color, width=1):
        return (color, width)


class _FakePlot:
    def __init__(self):
        self.calls = []

    def clear(self):
        self.calls.append("clear")

    def addLegend(self, offset=None):
        self.calls.append("legend")

    def setLabel(self, *args, **kwargs):
        self.calls.append(("label", args, kwargs))

    def plot(self, x_values, y_values, pen=None, name=None):
        self.calls.append(("plot", x_values, y_values, name))

    def enableAutoRange(self):
        self.calls.append("enableAutoRange")

    def autoRange(self):
        self.calls.append("autoRange")


@pytest.fixture(autouse=True)
def _fake_pyqtgraph(monkeypatch):
    monkeypatch.setattr(probe_plot, "_pyqtgraph", lambda: _FakePyQtGraph)


def _series(samples, name="probe", field="p", unit="Pa"):
    return ProbeSeries(name, (0.0, 0.0, 0.0), tuple(samples), field=field, unit=unit)


def _good():
    return _series([ProbeSample(1, 0.0, 1.0), ProbeSample(2, 0.1, 2.0)])


def test_update_probe_plot_draws_valid_series() -> None:
    plot = _FakePlot()
    probe_plot.update_probe_plot(plot, [_good()])
    assert ("plot", [0.0, 0.1], [1.0, 2.0], "probe") in plot.calls


def test_update_probe_plot_accepts_a_generator() -> None:
    plot = _FakePlot()
    probe_plot.update_probe_plot(plot, (item for item in [_good()]))
    assert ("plot", [0.0, 0.1], [1.0, 2.0], "probe") in plot.calls


# Factories, not values: ProbeSample/ProbeSeries validate at construction,
# so building an invalid series at parametrize (collection) time raises
# before the test body can assert the rejection.
@pytest.mark.parametrize(
    "make_series",
    [
        lambda: [_series([ProbeSample(1, 0.0, float("nan"))])],
        lambda: [_series([ProbeSample(1, float("inf"), 1.0)])],
        lambda: [_series([ProbeSample(1, -1.0, 1.0)])],
        lambda: [_series([ProbeSample(1, 0.0, 1.0), ProbeSample(1, 0.1, 2.0)])],
        lambda: [_series([ProbeSample(1, 0.2, 1.0), ProbeSample(2, 0.1, 2.0)])],
        lambda: [_series([ProbeSample(2**64, 0.0, 1.0)])],
        lambda: [_series([ProbeSample(1, 0.0, 1.0)], name="a\ud800")],
        lambda: [
            _good(),
            _series([ProbeSample(1, 0.0, 300.0)], name="t", field="T", unit="K"),
        ],
    ],
)
def test_update_probe_plot_rejects_invalid_series_without_touching_plot(make_series):
    plot = _FakePlot()
    with pytest.raises(ValueError):
        probe_plot.update_probe_plot(plot, make_series())
    assert plot.calls == []


@pytest.mark.parametrize(
    "make_series",
    [
        lambda: None,
        lambda: "abc",
        lambda: [object()],
        lambda: [_series([ProbeSample(True, 0.0, 1.0)])],
        lambda: [_series(["not-a-sample"])],
    ],
)
def test_update_probe_plot_rejects_invalid_types_without_touching_plot(make_series):
    plot = _FakePlot()
    with pytest.raises(TypeError):
        probe_plot.update_probe_plot(plot, make_series())
    assert plot.calls == []


def test_update_probe_plot_rejects_bad_axis_and_theme_without_touching_plot():
    plot = _FakePlot()
    with pytest.raises(ValueError, match="x_axis"):
        probe_plot.update_probe_plot(plot, [_good()], x_axis=["time"])
    with pytest.raises(TypeError, match="theme"):
        probe_plot.update_probe_plot(plot, [_good()], theme=["dark"])
    assert plot.calls == []


def _mutated(series, attribute, value):
    # ProbeSeries/ProbeSample are frozen and validate at construction, so
    # plot-layer revalidation only sees these forms after mutation.
    object.__setattr__(series, attribute, value)
    return series


@pytest.mark.parametrize(
    "make_series",
    [
        lambda: [_mutated(_good(), "name", "a\u202eb")],
        lambda: [_mutated(_good(), "name", "a\u2028b")],
        lambda: [_mutated(_good(), "field", "p\u200b")],
        lambda: [_mutated(_good(), "unit", "Pa\u2029")],
    ],
)
def test_update_probe_plot_rejects_format_characters(make_series):
    # probe_validation._checked_label rejects Cc/Cf/Cs and U+2028/U+2029;
    # the plot revalidation must not accept a mutated series it rejects.
    plot = _FakePlot()
    with pytest.raises(ValueError, match="control|format"):
        probe_plot.update_probe_plot(plot, make_series())
    assert plot.calls == []


class _StrSubclass(str):
    pass


class _FloatSubclass(float):
    pass


class _HostileIndex:
    def __index__(self):
        raise RuntimeError("boom")


class _HostileIterable:
    def __iter__(self):
        raise RuntimeError("boom")


@pytest.mark.parametrize(
    "make_series",
    [
        lambda: [_mutated(_good(), "name", _StrSubclass("probe"))],
        lambda: [_mutated(_good(), "field", _StrSubclass("p"))],
        lambda: [
            _mutated(
                _good(),
                "samples",
                (_mutated(ProbeSample(1, 0.0, 1.0), "time", _FloatSubclass(0.0)),),
            )
        ],
        lambda: [
            _mutated(
                _good(),
                "samples",
                (_mutated(ProbeSample(1, 0.0, 1.0), "value", _FloatSubclass(1.0)),),
            )
        ],
        lambda: [
            _mutated(
                _good(),
                "samples",
                (_mutated(ProbeSample(1, 0.0, 1.0), "iteration", _HostileIndex()),),
            )
        ],
        lambda: [_mutated(_good(), "samples", _HostileIterable())],
        lambda: _HostileIterable(),
    ],
)
def test_update_probe_plot_rejects_subclasses_and_hostile_iterables(make_series):
    # Exact types and labelled errors, as in metrics/monitors/plot: a
    # hostile subclass/iterator must not escape as a raw RuntimeError.
    plot = _FakePlot()
    with pytest.raises(TypeError):
        probe_plot.update_probe_plot(plot, make_series())
    assert plot.calls == []


def test_update_probe_plot_rejects_str_subclass_axis_and_theme():
    plot = _FakePlot()
    with pytest.raises(ValueError, match="x_axis"):
        probe_plot.update_probe_plot(plot, [_good()], x_axis=_StrSubclass("time"))
    with pytest.raises(TypeError, match="theme"):
        probe_plot.update_probe_plot(plot, [_good()], theme=_StrSubclass("black"))
    assert plot.calls == []


def test_update_probe_plot_validates_before_importing_pyqtgraph(monkeypatch):
    # As in plot.create_metrics_plot: malformed input gets its labelled
    # error even when the optional pyqtgraph dependency is unavailable.
    def _unavailable():
        raise RuntimeError("pyqtgraph is required")

    monkeypatch.setattr(probe_plot, "_pyqtgraph", _unavailable)
    plot = _FakePlot()
    with pytest.raises(ValueError, match="x_axis"):
        probe_plot.update_probe_plot(plot, [_good()], x_axis="bogus")
    with pytest.raises(TypeError, match="widget"):
        probe_plot.update_probe_plot(None, [_good()])
    assert plot.calls == []


def test_update_probe_plot_snapshots_validated_values_before_clearing():
    # Attributes are read once during validation: a series whose name
    # raises on a later access must not leave a cleared, half-drawn plot.
    class _FlakySeries(ProbeSeries):
        @property
        def name(self):  # type: ignore[override]
            if getattr(self, "_armed", False):
                self._reads = getattr(self, "_reads", 0) + 1
                if self._reads > 1:
                    raise RuntimeError("boom")
            return "probe"

        @name.setter
        def name(self, value):
            self._name = value

    series = _FlakySeries(
        "probe", (0.0, 0.0, 0.0), (ProbeSample(1, 0.0, 1.0),), field="p", unit="Pa"
    )
    series._armed = True  # construction already read the name several times
    plot = _FakePlot()
    probe_plot.update_probe_plot(plot, [series])
    assert ("plot", [0.0], [1.0], "probe") in plot.calls


def test_update_probe_plot_groups_like_the_panel():
    # probes_panel groups by (field or "value", unit or ""), so a legacy
    # series (field/unit None) and one spelling the defaults out ("value",
    # "") land in one panel group; the plot must draw that group instead
    # of raising inside the panel slot.
    plot = _FakePlot()
    probe_plot.update_probe_plot(
        plot,
        [
            _series([ProbeSample(1, 0.0, 1.0)], name="legacy", field=None, unit=None),
            _series([ProbeSample(1, 0.0, 2.0)], name="named", field="value", unit=""),
            _series([ProbeSample(1, 0.0, 3.0)], name="blank", field="", unit=None),
        ],
    )
    drawn = [call[3] for call in plot.calls if call[0] == "plot"]
    assert drawn == ["legacy", "named", "blank"]
    # The explicit field spelling wins the axis label over the default.
    assert ("label", ("left", "value"), {"units": None}) in plot.calls


def test_update_probe_plot_still_rejects_distinct_groups():
    plot = _FakePlot()
    with pytest.raises(ValueError, match="share one field/unit group"):
        probe_plot.update_probe_plot(
            plot,
            [
                _series([ProbeSample(1, 0.0, 1.0)], field=None, unit=None),
                _series([ProbeSample(1, 0.0, 2.0)], name="t", field="T", unit=None),
            ],
        )
    assert plot.calls == []


def test_update_probe_plot_bounds_series_and_points(monkeypatch):
    monkeypatch.setattr(probe_plot, "_MAX_SERIES", 2)
    monkeypatch.setattr(probe_plot, "_MAX_TOTAL_POINTS", 3)
    plot = _FakePlot()
    consumed = 0

    def endless():
        nonlocal consumed
        while True:
            consumed += 1
            yield _good()

    with pytest.raises(ValueError, match="too many"):
        probe_plot.update_probe_plot(plot, endless())
    # Bounded consumption: the generator is not drained without limit.
    assert consumed <= 3
    assert plot.calls == []
    with pytest.raises(ValueError, match="too many"):
        probe_plot.update_probe_plot(plot, [_good(), _good()])
    assert plot.calls == []


def test_update_probe_plot_bounds_label_length(monkeypatch):
    monkeypatch.setattr(probe_plot, "_MAX_LABEL_CHARS", 8)
    plot = _FakePlot()
    with pytest.raises(ValueError, match="too long"):
        probe_plot.update_probe_plot(
            plot, [_series([ProbeSample(1, 0.0, 1.0)], name="x" * 9)]
        )
    assert plot.calls == []


def test_update_probe_plot_normalizes_signed_zero():
    import math

    plot = _FakePlot()
    probe_plot.update_probe_plot(plot, [_series([ProbeSample(1, -0.0, -0.0)])])
    drawn = [call for call in plot.calls if call[0] == "plot"]
    assert drawn and math.copysign(1.0, drawn[0][1][0]) > 0
    assert math.copysign(1.0, drawn[0][2][0]) > 0
