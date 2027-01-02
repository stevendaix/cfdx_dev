"""Optional pyqtgraph monitor plot widget."""

from __future__ import annotations

import math
import operator

from .metrics import SolverMetrics

_MAX_ITERATION = 2**64 - 1  # native size_t iteration counter
_MAX_POINTS = 2**64 - 1  # a point count beyond size_t is never storable
_MAX_RESIDUALS = 4096  # same stored-residual bound as SolverMetrics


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


def _read_attribute(owner: object, attribute: str, label: str) -> object:
    try:
        return getattr(owner, attribute)
    except Exception:  # noqa: BLE001 - a hostile attribute is invalid input
        raise TypeError(label) from None


def _stored_residual(metrics: SolverMetrics, residual_name: str) -> float | None:
    """Judge the stored residual pairs, never an overridden residual().

    A subclass override could return a value that was never stored, and
    duplicate pairs mutated past the frozen dataclass must resolve
    last-wins, matching SolverMetrics construction.
    """
    raw = _read_attribute(
        metrics, "residuals", "metrics residuals must be name/value pairs"
    )
    if type(raw) not in (tuple, list) or len(raw) > _MAX_RESIDUALS:
        raise TypeError("metrics residuals must be name/value pairs")
    value: float | None = None
    for pair in raw:
        if type(pair) not in (tuple, list) or len(pair) != 2:
            raise TypeError("metrics residuals must be name/value pairs")
        key, candidate = pair
        if type(key) is not str:
            raise TypeError("metrics residuals must be name/value pairs")
        if key == residual_name:
            value = candidate
    return value


def _validate_points(iterations: list[object], residuals: list[object]) -> list[float]:
    """Validate stored points, returning residuals with -0.0 normalized."""
    normalized: list[float] = []
    for iteration in iterations:
        if type(iteration) is not int or not 0 <= iteration <= _MAX_ITERATION:
            raise ValueError("history iterations must be non-negative integers")
    for value in residuals:
        if type(value) not in (int, float):
            raise ValueError("history residuals must be finite real numbers")
        try:
            residual = float(value)
        except OverflowError as exc:
            raise ValueError("history residuals must be finite real numbers") from exc
        if not math.isfinite(residual):
            raise ValueError("history residuals must be finite real numbers")
        normalized.append(0.0 if residual == 0 else residual)
    return normalized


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
        value = _stored_residual(metrics, residual_name)
        raw_iteration = _read_attribute(
            metrics, "iteration", "metrics iteration must be readable"
        )
        if raw_iteration is None or value is None:
            return
        if isinstance(raw_iteration, bool):
            raise TypeError("metrics iteration must be a non-negative integer")
        try:
            iteration = operator.index(raw_iteration)  # type: ignore[arg-type]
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
        residual = 0.0 if residual == 0 else residual
        # max_points and the two lists are public: revalidate before
        # mutating so a mutated bound cannot silently unbound or empty
        # the history, a desynced history is rejected, not extended, and
        # junk already stored in the retained tail is rejected here
        # instead of being carried into the plot.
        max_points = _validate_max_points(
            _read_attribute(self, "max_points", "history max_points must be readable")
        )
        iterations = _read_attribute(
            self, "iterations", "history iterations must be readable"
        )
        residuals = _read_attribute(
            self, "residuals", "history residuals must be readable"
        )
        _validate_history_lists(iterations, residuals)
        assert isinstance(iterations, list) and isinstance(residuals, list)
        keep = max_points - 1
        retained_iterations = iterations[-keep:] if keep else []
        retained_residuals = residuals[-keep:] if keep else []
        normalized = _validate_points(retained_iterations, retained_residuals)
        try:
            self.max_points = max_points
        except Exception:  # noqa: BLE001 - a hostile attribute is invalid input
            raise TypeError("history max_points must be writable") from None
        iterations[:] = retained_iterations
        residuals[:] = normalized
        iterations.append(iteration)
        residuals.append(residual)


def _validate_history_lists(iterations: object, residuals: object) -> None:
    if type(iterations) is not list or type(residuals) is not list:
        raise TypeError("history iterations and residuals must be lists")
    if len(iterations) != len(residuals):
        raise ValueError("history iterations and residuals are out of sync")


def create_metrics_plot(history: MetricsHistory):
    """Create a pyqtgraph PlotWidget from history, importing it lazily."""
    if not isinstance(history, MetricsHistory):
        raise TypeError("history must be a MetricsHistory")
    # Snapshot and validate every point before importing pyqtgraph, as
    # probe_plot validates every sample before touching the widget: junk
    # mutated into the public lists must be rejected here, not crash or
    # be silently plotted downstream, and the stored length must respect
    # the history bound instead of plotting without limit. Drawing reads
    # only this snapshot, never the caller's lists again.
    max_points = _validate_max_points(
        _read_attribute(history, "max_points", "history max_points must be readable")
    )
    iterations = _read_attribute(
        history, "iterations", "history iterations must be readable"
    )
    residuals = _read_attribute(
        history, "residuals", "history residuals must be readable"
    )
    _validate_history_lists(iterations, residuals)
    assert isinstance(iterations, list) and isinstance(residuals, list)
    if len(iterations) > max_points:
        raise ValueError("history length must not exceed max_points")
    snapshot_iterations = list(iterations)
    snapshot_residuals = _validate_points(snapshot_iterations, list(residuals))
    try:
        import pyqtgraph as pg
    except ImportError as exc:
        raise RuntimeError("pyqtgraph is required for metrics plots") from exc
    plot = pg.PlotWidget()
    plot.plot(snapshot_iterations, snapshot_residuals)
    plot.setLabel("bottom", "Iteration")
    plot.setLabel("left", "Residual")
    return plot
