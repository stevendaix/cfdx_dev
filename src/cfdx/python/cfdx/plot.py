"""Optional pyqtgraph monitor plot widget."""

from __future__ import annotations

import math
import operator
from numbers import Real

from .metrics import SolverMetrics


class MetricsHistory:
    """Bounded in-memory history independent of any GUI toolkit."""

    def __init__(self, max_points: int = 2000) -> None:
        if isinstance(max_points, bool):
            raise TypeError("max_points must be an integer")
        try:
            # __index__ accepts int and integer-like (e.g. numpy) values but
            # rejects floats, which would crash later in slice trimming.
            max_points = operator.index(max_points)
        except TypeError as exc:
            raise TypeError("max_points must be an integer") from exc
        if max_points <= 0:
            raise ValueError("max_points must be positive")
        self.max_points = max_points
        self.iterations: list[int] = []
        self.residuals: list[float] = []

    def append(self, metrics: SolverMetrics, residual_name: str) -> None:
        if not isinstance(metrics, SolverMetrics):
            raise TypeError("metrics must be a SolverMetrics")
        if not isinstance(residual_name, str) or not residual_name:
            raise TypeError("residual_name must be a non-empty string")
        value = metrics.residual(residual_name)
        if metrics.iteration is None or value is None:
            return
        if isinstance(metrics.iteration, bool):
            raise TypeError("metrics iteration must be a non-negative integer")
        try:
            iteration = operator.index(metrics.iteration)
        except TypeError as exc:
            raise ValueError(
                "metrics iteration must be a non-negative integer"
            ) from exc
        if iteration < 0:
            raise ValueError("metrics iteration must be a non-negative integer")
        if isinstance(value, bool) or not isinstance(value, Real):
            raise TypeError("residual value must be a finite real number")
        try:
            residual = float(value)
        except (OverflowError, ValueError) as exc:
            raise ValueError("residual value must be a finite real number") from exc
        if not math.isfinite(residual):
            raise ValueError("residual value must be a finite real number")
        self.iterations.append(iteration)
        self.residuals.append(residual)
        del self.iterations[: -self.max_points]
        del self.residuals[: -self.max_points]


def create_metrics_plot(history: MetricsHistory):
    """Create a pyqtgraph PlotWidget from history, importing it lazily."""
    if not isinstance(history, MetricsHistory):
        raise TypeError("history must be a MetricsHistory")
    if len(history.iterations) != len(history.residuals):
        raise ValueError("history iterations and residuals are out of sync")
    try:
        import pyqtgraph as pg
    except ImportError as exc:
        raise RuntimeError("pyqtgraph is required for metrics plots") from exc
    plot = pg.PlotWidget()
    plot.plot(history.iterations, history.residuals)
    plot.setLabel("bottom", "Iteration")
    plot.setLabel("left", "Residual")
    return plot
