"""Optional pyqtgraph monitor plot widget."""

from __future__ import annotations

import math
import operator

from .metrics import SolverMetrics

_MAX_ITERATION = 2**64 - 1  # native size_t iteration counter
_MAX_POINTS = 2**64 - 1  # a point count beyond size_t is never storable


def _validate_max_points(value: object) -> int:
    if isinstance(value, bool):
        raise TypeError("max_points must be an integer")
    try:
        # __index__ accepts int and integer-like (e.g. numpy) values but
        # rejects floats, which would crash later in slice trimming. A
        # hostile __index__ must not escape as a raw error either.
        max_points = operator.index(value)  # type: ignore[arg-type]
    except Exception:  # noqa: BLE001 - a hostile __index__ is invalid input
        raise TypeError("max_points must be an integer") from None
    if not 1 <= max_points <= _MAX_POINTS:
        raise ValueError("max_points must be between 1 and 2**64 - 1")
    return max_points


class MetricsHistory:
    """Bounded in-memory history independent of any GUI toolkit."""

    def __init__(self, max_points: int = 2000) -> None:
        self.max_points = _validate_max_points(max_points)
        self.iterations: list[int] = []
        self.residuals: list[float] = []

    def append(self, metrics: SolverMetrics, residual_name: str) -> None:
        if not isinstance(metrics, SolverMetrics):
            raise TypeError("metrics must be a SolverMetrics")
        # Exact str only: SolverMetrics.residual() matches exact str, so a
        # subclass name would be silently ignored instead of reported, and
        # a hostile subclass could raise from __bool__ instead of validating.
        if type(residual_name) is not str or not residual_name:
            raise TypeError("residual_name must be a non-empty string")
        try:
            value = metrics.residual(residual_name)
        except Exception:  # noqa: BLE001 - junk residuals are invalid input
            # Residuals mutated past the frozen SolverMetrics dataclass
            # must be rejected here, not escape raw from residual().
            raise TypeError("metrics residuals must be name/value pairs") from None
        if metrics.iteration is None or value is None:
            return
        if isinstance(metrics.iteration, bool):
            raise TypeError("metrics iteration must be a non-negative integer")
        try:
            iteration = operator.index(metrics.iteration)
        except Exception:  # noqa: BLE001 - a hostile __index__ is invalid input
            raise ValueError(
                "metrics iteration must be a non-negative integer"
            ) from None
        if not 0 <= iteration <= _MAX_ITERATION:
            raise ValueError("metrics iteration must be a non-negative integer")
        # Exact int/float only (bool excluded), as in metrics: a hostile
        # subclass could raise from __float__ instead of converting.
        if type(value) not in (int, float):
            raise TypeError("residual value must be a finite real number")
        try:
            residual = float(value)
        except OverflowError as exc:
            raise ValueError("residual value must be a finite real number") from exc
        if not math.isfinite(residual):
            raise ValueError("residual value must be a finite real number")
        # max_points and the two lists are public: revalidate before
        # mutating so a mutated bound cannot silently unbound or empty
        # the history, and a desynced history is rejected, not extended.
        max_points = _validate_max_points(self.max_points)
        _validate_history_lists(self.iterations, self.residuals)
        self.max_points = max_points
        self.iterations.append(iteration)
        self.residuals.append(residual)
        del self.iterations[:-max_points]
        del self.residuals[:-max_points]


def _validate_history_lists(iterations: object, residuals: object) -> None:
    if type(iterations) is not list or type(residuals) is not list:
        raise TypeError("history iterations and residuals must be lists")
    if len(iterations) != len(residuals):
        raise ValueError("history iterations and residuals are out of sync")


def create_metrics_plot(history: MetricsHistory):
    """Create a pyqtgraph PlotWidget from history, importing it lazily."""
    if not isinstance(history, MetricsHistory):
        raise TypeError("history must be a MetricsHistory")
    # Validate every point before importing pyqtgraph, as probe_plot
    # validates every sample before touching the widget: junk mutated
    # into the public lists must be rejected here, not crash or be
    # silently plotted downstream.
    _validate_history_lists(history.iterations, history.residuals)
    for iteration in history.iterations:
        if type(iteration) is not int or not 0 <= iteration <= _MAX_ITERATION:
            raise ValueError("history iterations must be non-negative integers")
    for value in history.residuals:
        if type(value) not in (int, float):
            raise ValueError("history residuals must be finite real numbers")
        try:
            residual = float(value)
        except OverflowError as exc:
            raise ValueError("history residuals must be finite real numbers") from exc
        if not math.isfinite(residual):
            raise ValueError("history residuals must be finite real numbers")
    try:
        import pyqtgraph as pg
    except ImportError as exc:
        raise RuntimeError("pyqtgraph is required for metrics plots") from exc
    plot = pg.PlotWidget()
    plot.plot(history.iterations, history.residuals)
    plot.setLabel("bottom", "Iteration")
    plot.setLabel("left", "Residual")
    return plot
