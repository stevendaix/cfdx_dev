import importlib.util
from fractions import Fraction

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


class _BadIndex:
    def __index__(self) -> int:
        raise RuntimeError("boom-index")


class _BadFloat(float):
    def __float__(self) -> float:
        raise RuntimeError("boom-float")


class _BadStr(str):
    def __bool__(self) -> bool:
        raise RuntimeError("boom-bool")


class _BadIter:
    def __iter__(self):  # type: ignore[no-untyped-def]
        raise RuntimeError("boom-iter")


def _mutated(field: str, value: object) -> SolverMetrics:
    metrics = SolverMetrics(iteration=1, residuals=(("p", 1.0),))
    object.__setattr__(metrics, field, value)
    return metrics


def test_metrics_history_rejects_hostile_index() -> None:
    # A hostile __index__ must surface as the documented TypeError/ValueError,
    # not escape raw (matching SolverMetrics iteration normalization).
    with pytest.raises(TypeError, match="max_points must be an integer"):
        MetricsHistory(_BadIndex())  # type: ignore[arg-type]
    history = MetricsHistory()
    with pytest.raises(ValueError, match="non-negative integer"):
        history.append(_mutated("iteration", _BadIndex()), "p")
    assert history.iterations == []
    assert history.residuals == []


@pytest.mark.parametrize(
    ("field", "value"),
    [
        # Iteration is bounded to the native size_t counter, as in
        # metrics/monitors/probe_plot; an absurd value must not be stored.
        ("iteration", 2**64),
        pytest.param("iteration", 10**5000, id="iteration-absurd"),
        # Exact int/float only, as in metrics: a hostile float subclass
        # must not escape raw, and other Real values are not accepted.
        ("residuals", (("p", _BadFloat(1.0)),)),
        ("residuals", (("p", Fraction(1, 2)),)),
        # Junk residuals containers must not escape raw from residual().
        ("residuals", _BadIter()),
        ("residuals", {"p": 1.0}),
        ("residuals", None),
    ],
)
def test_metrics_history_rejects_hostile_samples(field: str, value: object) -> None:
    history = MetricsHistory()
    with pytest.raises((TypeError, ValueError)):
        history.append(_mutated(field, value), "p")
    assert history.iterations == []
    assert history.residuals == []


def test_metrics_history_rejects_str_subclass_residual_name() -> None:
    # SolverMetrics.residual() only matches exact str, so a subclass name
    # would otherwise be silently ignored (or raise raw from __bool__).
    metrics = SolverMetrics(iteration=1, residuals=(("p", 1.0),))
    history = MetricsHistory()
    with pytest.raises(TypeError, match="residual_name"):
        history.append(metrics, _BadStr("p"))  # type: ignore[arg-type]
    assert history.iterations == []


@pytest.mark.parametrize("max_points", [0, -1, 2.5, "10", _BadIndex()])
def test_metrics_history_revalidates_mutated_max_points(max_points: object) -> None:
    # max_points is public; a mutated value must not silently unbound the
    # history (0), empty it (-1), or crash trimming with a raw slice error.
    history = MetricsHistory(max_points=2)
    history.max_points = max_points  # type: ignore[assignment]
    with pytest.raises((TypeError, ValueError), match="max_points"):
        history.append(SolverMetrics(iteration=1, residuals=(("p", 1.0),)), "p")
    assert history.iterations == []
    assert history.residuals == []


def test_metrics_history_rejects_desynced_state_on_append() -> None:
    history = MetricsHistory()
    history.iterations = [1, 2]
    history.residuals = [1.0]
    with pytest.raises(ValueError, match="out of sync"):
        history.append(SolverMetrics(iteration=3, residuals=(("p", 3.0),)), "p")
    assert history.iterations == [1, 2]
    assert history.residuals == [1.0]


@pytest.mark.parametrize(
    ("iterations", "residuals"),
    [
        (["a"], [1.0]),
        ([True], [1.0]),
        ([-1], [1.0]),
        ([2**64], [1.0]),
        ([1], ["b"]),
        ([1], [float("nan")]),
        ([1], [float("inf")]),
        ((1,), (1.0,)),
        ("ab", [1.0, 2.0]),
    ],
)
def test_create_metrics_plot_validates_contents(
    iterations: object, residuals: object
) -> None:
    # Contents are validated before pyqtgraph is imported, like probe_plot
    # validates every sample before touching the widget.
    history = MetricsHistory()
    history.iterations = iterations  # type: ignore[assignment]
    history.residuals = residuals  # type: ignore[assignment]
    with pytest.raises((TypeError, ValueError)):
        create_metrics_plot(history)


class _LyingMetrics(SolverMetrics):
    def residual(self, name: str) -> float | None:
        return 999.0


def test_metrics_history_judges_stored_residual_not_override() -> None:
    # A subclass residual() override must not replace the stored value, and
    # duplicate mutated pairs resolve last-wins like SolverMetrics itself.
    history = MetricsHistory()
    history.append(_LyingMetrics(iteration=1, residuals=(("p", 1.0),)), "p")
    assert history.residuals == [1.0]
    mutated = _mutated("residuals", (("p", 1.0), ("p", 2.0)))
    history.append(mutated, "p")
    assert history.residuals == [1.0, 2.0]


def test_metrics_history_rejects_hostile_metrics_attribute() -> None:
    class _Hostile(SolverMetrics):
        @property
        def iteration(self) -> int:  # type: ignore[override]
            raise RuntimeError("boom-iteration")

    metrics = object.__new__(_Hostile)
    object.__setattr__(metrics, "residuals", (("p", 1.0),))
    history = MetricsHistory()
    with pytest.raises(TypeError, match="metrics"):
        history.append(metrics, "p")
    assert history.iterations == []


def test_metrics_history_rejects_junk_already_stored_on_append() -> None:
    history = MetricsHistory()
    history.iterations = ["a"]  # type: ignore[list-item]
    history.residuals = [float("nan")]
    with pytest.raises((TypeError, ValueError)):
        history.append(SolverMetrics(iteration=2, residuals=(("p", 1.0),)), "p")
    assert history.iterations == ["a"]  # type: ignore[comparison-overlap]
    assert len(history.residuals) == 1


def test_metrics_history_normalizes_signed_zero() -> None:
    import math

    history = MetricsHistory()
    history.append(_mutated("residuals", (("p", -0.0),)), "p")
    assert math.copysign(1.0, history.residuals[0]) == 1.0


def test_create_metrics_plot_enforces_history_bound() -> None:
    # Mutated lists longer than max_points must be rejected before the
    # optional dependency is touched, not plotted without limit.
    history = MetricsHistory(max_points=2)
    history.iterations = [0, 1, 2]
    history.residuals = [1.0, 1.0, 1.0]
    with pytest.raises(ValueError, match="max_points"):
        create_metrics_plot(history)


def test_create_metrics_plot_rejects_hostile_history_attribute() -> None:
    class _Hostile(MetricsHistory):
        @property
        def iterations(self) -> list[int]:  # type: ignore[override]
            raise RuntimeError("boom-iterations")

    history = object.__new__(_Hostile)
    with pytest.raises(TypeError, match="history"):
        create_metrics_plot(history)
