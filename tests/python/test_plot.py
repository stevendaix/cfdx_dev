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
    ("field", "value"),
    [
        ("residuals", (("p", float("nan")),)),
        ("residuals", (("p", float("inf")),)),
        ("iteration", -1),
        ("iteration", True),
    ],
)
def test_metrics_history_rejects_junk_samples(field: str, value: object) -> None:
    # SolverMetrics itself now rejects these values at construction (covered
    # by test_session_metrics_monitors_validation.py), so building them in
    # the parametrize list would fail collection. Mutate a valid sample past
    # the frozen dataclass instead: MetricsHistory.append must still reject
    # junk that reaches it, however it was produced.
    metrics = SolverMetrics(iteration=1, residuals=(("p", 1.0),))
    object.__setattr__(metrics, field, value)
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
