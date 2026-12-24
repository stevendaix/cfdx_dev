import importlib.util

import pytest
from cfdx.metrics import SolverMetrics
from cfdx.plot import MetricsHistory, create_metrics_plot


def test_metrics_history_is_bounded() -> None:
    history = MetricsHistory(max_points=2)
    for i in range(3):
        history.append(
            SolverMetrics(iteration=i, residuals=(("p", 1.0 / (i + 1)),)), "p"
        )
    assert history.iterations == [1, 2]
    assert len(history.residuals) == 2


def test_plot_has_clear_optional_dependency_error() -> None:
    if importlib.util.find_spec("pyqtgraph") is not None:
        pytest.skip("pyqtgraph is installed")
    with pytest.raises(RuntimeError, match="pyqtgraph is required"):
        create_metrics_plot(MetricsHistory())


@pytest.mark.parametrize("max_points", [2.5, True, "10", 0, -1])
def test_metrics_history_rejects_bad_max_points(max_points: object) -> None:
    with pytest.raises((TypeError, ValueError)):
        MetricsHistory(max_points)  # type: ignore[arg-type]


@pytest.mark.parametrize(
    "metrics",
    [
        SolverMetrics(iteration=1, residuals=(("p", float("nan")),)),
        SolverMetrics(iteration=1, residuals=(("p", float("inf")),)),
        SolverMetrics(iteration=-1, residuals=(("p", 1.0),)),
        SolverMetrics(iteration=True, residuals=(("p", 1.0),)),
    ],
)
def test_metrics_history_rejects_junk_samples(metrics: SolverMetrics) -> None:
    history = MetricsHistory()
    with pytest.raises((TypeError, ValueError)):
        history.append(metrics, "p")
    assert history.iterations == []
    assert history.residuals == []


def test_metrics_history_rejects_bad_arguments() -> None:
    history = MetricsHistory()
    with pytest.raises(TypeError):
        history.append(object(), "p")  # type: ignore[arg-type]
    with pytest.raises(TypeError):
        history.append(SolverMetrics(iteration=1, residuals=(("p", 1.0),)), 42)  # type: ignore[arg-type]
