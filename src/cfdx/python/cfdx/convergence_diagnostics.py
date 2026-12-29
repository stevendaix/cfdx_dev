"""Evidence-first convergence trends for the CFDX monitoring UI.

This module deliberately never evaluates a solver's scientific pass/fail gate.
A trend is a visual diagnostic, computed only from values reported by the real
solver. The independent convergence certificate remains authoritative.
"""

from __future__ import annotations

import math
import operator
from collections.abc import Mapping
from dataclasses import dataclass
from statistics import median
from typing import Any

from .monitors import MonitorSample, MonitorSeries

_SPARK = "▁▂▃▄▅▆▇█"


_GROUPS = (
    "Nonlinear / equation",
    "Conservation",
    "Linear solve",
    "State updates",
    "Other reported",
)
_TRENDS = ("INSUFFICIENT", "OSCILLATING", "GROWING", "DECREASING", "STAGNATING")
_MAX_NAME_LENGTH = 256


def _validated_name(name: Any) -> str:
    """Return the stripped metric name, rejecting unprintable telemetry."""
    if not isinstance(name, str):
        raise ValueError("invalid metric name")  # noqa: TRY004
    stripped = name.strip()
    if (
        not stripped
        or len(stripped) > _MAX_NAME_LENGTH
        or any(ord(char) < 0x20 or 0x7F <= ord(char) <= 0x9F for char in stripped)
        or any(0xD800 <= ord(char) <= 0xDFFF for char in stripped)
    ):
        raise ValueError("invalid metric name")
    return stripped


@dataclass(frozen=True, slots=True)
class MetricTrend:
    name: str
    group: str
    last: float
    count: int
    trend: str
    decades_per_iteration: float | None
    sparkline: str
    # This is source telemetry, not a computed physical convergence verdict.
    source: str = "solver telemetry"

    def __post_init__(self) -> None:
        # A trend row is displayed as solver evidence; a hand-built row must
        # not be able to claim a verdict ("CONVERGED") or non-finite values
        # that analyze_monitor_series would never produce.
        _validated_name(self.name)
        if self.group not in _GROUPS:
            raise ValueError("invalid metric group")
        if self.trend not in _TRENDS:
            raise ValueError("invalid metric trend")
        if isinstance(self.count, bool) or not isinstance(self.count, int):
            raise ValueError("invalid metric count")  # noqa: TRY004
        if self.count < 1:
            raise ValueError("invalid metric count")
        for label, value in (
            ("last", self.last),
            ("decades_per_iteration", self.decades_per_iteration),
        ):
            if value is None and label == "decades_per_iteration":
                continue
            if isinstance(value, bool) or not isinstance(value, (int, float)):
                raise ValueError(f"invalid metric {label}")  # noqa: TRY004
            try:
                finite = math.isfinite(value)
            except OverflowError:
                finite = False
            if not finite:
                raise ValueError(f"invalid metric {label}")
        if not isinstance(self.sparkline, str) or any(
            char not in _SPARK for char in self.sparkline
        ):
            raise ValueError("invalid metric sparkline")
        if not isinstance(self.source, str) or not self.source.strip():
            raise ValueError("invalid metric source")


def metric_group(name: str) -> str:
    """Do not confuse linear algebra, conservation, or update norms."""
    key = _validated_name(name).casefold()
    if key in {
        "continuity_normalized",
        "global_mass_imbalance",
        "local_mass_imbalance",
    } or key.startswith("mass_imbalance"):
        return "Conservation"
    if "flux_velocity_mismatch" in key or "conservation" in key:
        return "Conservation"
    if "linear" in key or key == "pressure_relative_residual" or key.startswith("ksp_"):
        return "Linear solve"
    if "change" in key or "update" in key:
        return "State updates"
    if "residual" in key or key.startswith("res_"):
        return "Nonlinear / equation"
    return "Other reported"


def _trend(values: list[tuple[int, float]]) -> tuple[str, float | None]:
    if len(values) < 4:
        return "INSUFFICIENT", None
    # Theil-Sen robust median slope is less sensitive to transient spikes
    # than a least-squares fit. Floors protect log10(0) without claiming a
    # scientifically meaningful residual tolerance.
    points = [
        (iteration, math.log10(max(abs(value), 1e-300))) for iteration, value in values
    ]

    def _slope(i: int, j: int) -> float:
        # The log difference is bounded (~608 decades); an iteration gap too
        # large to convert to float makes the per-iteration slope zero, not
        # an OverflowError escaping past the panel's ValueError handler.
        try:
            return (points[j][1] - points[i][1]) / (points[j][0] - points[i][0])
        except OverflowError:
            return 0.0

    slopes = [
        _slope(i, j)
        for i in range(len(points))
        for j in range(i + 1, len(points))
        if points[j][0] > points[i][0]
    ]
    if not slopes:
        return "INSUFFICIENT", None
    slope = float(median(slopes))
    log_values = [y for _, y in points]
    reversals = sum(
        (b - a) * (c - b) < 0
        for a, b, c in zip(log_values, log_values[1:], log_values[2:])
    )
    if reversals >= 3 and max(log_values) - min(log_values) >= 0.5:
        return "OSCILLATING", slope
    if slope > 0.02:
        return "GROWING", slope
    if slope < -0.02:
        return "DECREASING", slope
    return "STAGNATING", slope


def _sparkline(values: list[float]) -> str:
    if not values:
        return ""
    logs = [math.log10(max(abs(value), 1e-300)) for value in values]
    low, high = min(logs), max(logs)
    if high == low:
        return _SPARK[len(_SPARK) // 2] * len(logs)
    return "".join(
        _SPARK[min(len(_SPARK) - 1, int((v - low) / (high - low) * (len(_SPARK) - 1)))]
        for v in logs
    )


def _validated_int(value: Any, label: str, *, minimum: int, maximum: int) -> int:
    if isinstance(value, bool):
        raise ValueError(  # noqa: TRY004
            f"{label} must be an integer between {minimum} and {maximum}"
        )
    try:
        result = operator.index(value)
    except TypeError:
        raise ValueError(
            f"{label} must be an integer between {minimum} and {maximum}"
        ) from None
    if not minimum <= result <= maximum:
        raise ValueError(f"{label} must be an integer between {minimum} and {maximum}")
    return int(result)


def _validated_value(name: str, raw: Any) -> float:
    if isinstance(raw, bool):
        raise ValueError(f"invalid/non-finite solver telemetry: {name}")  # noqa: TRY004
    if isinstance(raw, (float, int)):
        candidate: float | int = raw
    else:
        try:
            candidate = operator.index(raw)
        except TypeError:
            raise ValueError(f"invalid/non-finite solver telemetry: {name}") from None
    try:
        value = float(candidate)
    except OverflowError:
        raise ValueError(f"invalid/non-finite solver telemetry: {name}") from None
    if not math.isfinite(value):
        raise ValueError(f"invalid/non-finite solver telemetry: {name}")
    return value


def analyze_monitor_series(
    series: MonitorSeries | None,
    *,
    window: int = 12,
    max_metrics: int = 48,
) -> tuple[MetricTrend, ...]:
    """Analyze a bounded recent window, preserving missing-data semantics.

    Interleaved stdout/stderr samples can contain incomplete rows.  A metric
    is only analyzed where it was explicitly reported; no interpolation and
    no reuse of a preceding measurement are permitted.
    """
    window = _validated_int(window, "window", minimum=4, maximum=256)
    max_metrics = _validated_int(max_metrics, "max_metrics", minimum=1, maximum=1000)
    if series is None:
        return ()
    if not isinstance(series, MonitorSeries):
        raise ValueError("invalid monitor series")  # noqa: TRY004
    if not isinstance(series.samples, (list, tuple)):
        raise ValueError("invalid monitor samples")  # noqa: TRY004
    collected: dict[str, list[tuple[int, float]]] = {}
    # Bound the work to the most recent 4096 snapshots; the run center has
    # its own full monitoring history for archival export.
    previous_iteration: int | None = None
    for sample in series.samples[-4096:]:
        if not isinstance(sample, MonitorSample):
            raise ValueError("invalid monitor sample")  # noqa: TRY004
        if isinstance(sample.iteration, bool):
            raise ValueError("invalid monitor iteration")  # noqa: TRY004
        try:
            iteration = int(operator.index(sample.iteration))
        except TypeError:
            raise ValueError("invalid monitor iteration") from None
        if iteration < 0:
            raise ValueError("invalid monitor iteration")
        # MonitorSeries.append/upsert keep samples chronological.  A series
        # built directly out of order would otherwise report the wrong last
        # value and a reversed sparkline instead of failing like from_dict.
        if previous_iteration is not None and iteration < previous_iteration:
            raise ValueError("monitor samples must be monotonic")
        previous_iteration = iteration
        if not isinstance(sample.values, Mapping):
            raise ValueError("invalid monitor values")  # noqa: TRY004
        for raw_name, raw in sample.values.items():
            name = _validated_name(raw_name)
            value = _validated_value(name, raw)
            if name.casefold() == "cfl":
                continue  # CFL is not a residual, and no residual trend applies.
            if name not in collected and len(collected) >= max_metrics:
                continue
            values = collected.setdefault(name, [])
            if values and iteration == values[-1][0]:
                values[-1] = (iteration, value)
            else:
                values.append((iteration, value))
                if len(values) > window:
                    del values[:-window]
    trends: list[MetricTrend] = []
    for name, values in collected.items():
        if not values:
            continue
        label, slope = _trend(values)
        trends.append(
            MetricTrend(
                name=name,
                group=metric_group(name),
                last=values[-1][1],
                count=len(values),
                trend=label,
                decades_per_iteration=slope,
                sparkline=_sparkline([value for _, value in values]),
            )
        )
    group_order = {group: index for index, group in enumerate(_GROUPS)}
    return tuple(sorted(trends, key=lambda item: (group_order[item.group], item.name)))
