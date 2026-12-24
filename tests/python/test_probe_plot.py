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


@pytest.mark.parametrize(
    "series",
    [
        [_series([ProbeSample(1, 0.0, float("nan"))])],
        [_series([ProbeSample(1, float("inf"), 1.0)])],
        [_series([ProbeSample(1, -1.0, 1.0)])],
        [_series([ProbeSample(1, 0.0, 1.0), ProbeSample(1, 0.1, 2.0)])],
        [_series([ProbeSample(1, 0.2, 1.0), ProbeSample(2, 0.1, 2.0)])],
        [_series([ProbeSample(2**64, 0.0, 1.0)])],
        [_series([ProbeSample(1, 0.0, 1.0)], name="a\ud800")],
        [_good(), _series([ProbeSample(1, 0.0, 300.0)], name="t", field="T", unit="K")],
    ],
)
def test_update_probe_plot_rejects_invalid_series_without_touching_plot(series):
    plot = _FakePlot()
    with pytest.raises(ValueError):
        probe_plot.update_probe_plot(plot, series)
    assert plot.calls == []


@pytest.mark.parametrize(
    "series",
    [
        None,
        "abc",
        [object()],
        [_series([ProbeSample(True, 0.0, 1.0)])],
        [_series(["not-a-sample"])],
    ],
)
def test_update_probe_plot_rejects_invalid_types_without_touching_plot(series):
    plot = _FakePlot()
    with pytest.raises(TypeError):
        probe_plot.update_probe_plot(plot, series)
    assert plot.calls == []


def test_update_probe_plot_rejects_bad_axis_and_theme_without_touching_plot():
    plot = _FakePlot()
    with pytest.raises(ValueError, match="x_axis"):
        probe_plot.update_probe_plot(plot, [_good()], x_axis=["time"])
    with pytest.raises(TypeError, match="theme"):
        probe_plot.update_probe_plot(plot, [_good()], theme=["dark"])
    assert plot.calls == []
