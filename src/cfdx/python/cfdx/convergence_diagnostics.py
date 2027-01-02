"""Evidence-first convergence trends for the CFDX monitoring UI.

This module deliberately never evaluates a solver's scientific pass/fail gate.
A trend is a visual diagnostic, computed only from values reported by the real
solver. The independent convergence certificate remains authoritative.
"""

from __future__ import annotations

import math
import operator
import unicodedata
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
# Same bound as the monitors/metrics contracts that produce these names;
# a shorter bound here made every trend vanish as "invalid telemetry" for
# a legitimately stored long name.
_MAX_NAME_LENGTH = 1024
_MAX_SOURCE_LENGTH = 256
# Hard cap on inspected (sample, metric) entries per analysis.  The panel
# refreshes on solver output, and 4096 snapshots x 4097 values (both
# within the monitors contract) otherwise froze it for ~50 s.
_MAX_INSPECTED_ENTRIES = 1_048_576


def _has_forbidden_characters(text: str) -> bool:
    # Control/format characters (bidi overrides, zero-width spaces, BOM),
    # line/paragraph separators and lone surrogates would let a name
    # display as a different metric than it reports, as in monitors.
    return any(
        unicodedata.category(char) in {"Cc", "Cf", "Cs", "Zl", "Zp"} for char in text
    )


def _validated_name(name: Any) -> str:
    """Return the stripped metric name, rejecting unprintable telemetry."""
    # Exact str only: a hostile subclass could raise from strip() instead
    # of validating, escaping the panel's ValueError handler.
    if type(name) is not str:
        raise ValueError("invalid metric name")
    stripped = name.strip()
    if (
        not stripped
        or len(stripped) > _MAX_NAME_LENGTH
        or _has_forbidden_characters(stripped)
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
        # not be able to claim a verdict ("CONVERGED"), misclassify its
        # metric, or carry values analyze_monitor_series would never
        # produce (inconsistent count/sparkline/slope, unbounded text).
        name = _validated_name(self.name)
        object.__setattr__(self, "name", name)
        if type(self.group) is not str or self.group != metric_group(name):
            raise ValueError("invalid metric group")
        if type(self.trend) is not str or self.trend not in _TRENDS:
            raise ValueError("invalid metric trend")
        if type(self.count) is not int or not 1 <= self.count <= 256:
            raise ValueError("invalid metric count")
        for label, value in (
            ("last", self.last),
            ("decades_per_iteration", self.decades_per_iteration),
        ):
            if value is None and label == "decades_per_iteration":
                continue
            if type(value) not in (int, float):
                raise ValueError(f"invalid metric {label}")
            try:
                number = float(value)
            except OverflowError:
                raise ValueError(f"invalid metric {label}") from None
            if not math.isfinite(number):
                raise ValueError(f"invalid metric {label}")
            # Normalize -0.0 so a displayed last value never carries a
            # signed zero, as in metrics/monitors.
            object.__setattr__(self, label, 0.0 if number == 0 else number)
        slope = self.decades_per_iteration
        if self.trend == "INSUFFICIENT":
            consistent = slope is None and self.count < 4
        elif slope is None or self.count < 4:
            consistent = False
        elif self.trend == "GROWING":
            consistent = slope > 0.02
        elif self.trend == "DECREASING":
            consistent = slope < -0.02
        elif self.trend == "STAGNATING":
            consistent = -0.02 <= slope <= 0.02
        else:  # OSCILLATING: any robust slope, decided by reversals.
            consistent = True
        if not consistent:
            raise ValueError("invalid metric trend")
        if (
            type(self.sparkline) is not str
            or len(self.sparkline) != self.count
            or any(char not in _SPARK for char in self.sparkline)
        ):
            raise ValueError("invalid metric sparkline")
        if type(self.source) is not str:
            raise ValueError("invalid metric source")
        source = self.source.strip()
        if (
            not source
            or len(source) > _MAX_SOURCE_LENGTH
            or _has_forbidden_characters(source)
        ):
            raise ValueError("invalid metric source")
        object.__setattr__(self, "source", source)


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
    except Exception:  # noqa: BLE001 - a hostile __index__ is invalid input
        raise ValueError(
            f"{label} must be an integer between {minimum} and {maximum}"
        ) from None
    if type(result) is not int or not minimum <= result <= maximum:
        raise ValueError(f"{label} must be an integer between {minimum} and {maximum}")
    return result


def _validated_value(name: str, raw: Any) -> float:
    # Exact int/float only (bool excluded): a hostile subclass could raise
    # from __float__ instead of converting.  Integer-like values (numpy
    # scalars) still normalize through __index__.
    if isinstance(raw, bool):
        raise ValueError(f"invalid/non-finite solver telemetry: {name}")  # noqa: TRY004
    if type(raw) in (int, float):
        candidate: float | int = raw
    else:
        try:
            candidate = operator.index(raw)
        except Exception:  # noqa: BLE001 - a hostile __index__ is invalid input
            raise ValueError(f"invalid/non-finite solver telemetry: {name}") from None
        if type(candidate) is not int:
            raise ValueError(f"invalid/non-finite solver telemetry: {name}")
    try:
        value = float(candidate)
    except OverflowError:
        raise ValueError(f"invalid/non-finite solver telemetry: {name}") from None
    if not math.isfinite(value):
        raise ValueError(f"invalid/non-finite solver telemetry: {name}")
    return 0.0 if value == 0 else value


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

    Samples are scanned newest-first so the metrics the solver reports now
    occupy the bounded slots (a metric seen only in the oldest snapshot
    must not crowd out a current one), and the scan stops as soon as every
    slot holds a full window or the inspected-entry budget is spent.
    Older history beyond that point is not validated, exactly like history
    older than the most recent 4096 snapshots.
    """
    window = _validated_int(window, "window", minimum=4, maximum=256)
    max_metrics = _validated_int(max_metrics, "max_metrics", minimum=1, maximum=1000)
    if series is None:
        return ()
    if not isinstance(series, MonitorSeries):
        raise ValueError("invalid monitor series")  # noqa: TRY004
    try:
        samples = series.samples
    except Exception:  # noqa: BLE001 - a hostile attribute is invalid input
        raise ValueError("invalid monitor samples") from None
    if type(samples) not in (list, tuple):
        raise ValueError("invalid monitor samples")
    recent = samples[-4096:]
    # Per metric, values are collected newest-first and reversed at the end.
    collected: dict[str, list[tuple[int, float]]] = {}
    head_sample: dict[str, int] = {}
    name_cache: dict[str, str] = {}
    full_metrics = 0
    inspected = 0
    newer_iteration: int | None = None
    for position in range(len(recent) - 1, -1, -1):
        sample = recent[position]
        if not isinstance(sample, MonitorSample):
            raise ValueError("invalid monitor sample")  # noqa: TRY004
        try:
            raw_iteration = sample.iteration
            raw_values = sample.values
        except Exception:  # noqa: BLE001 - a hostile attribute is invalid input
            raise ValueError("invalid monitor sample") from None
        if isinstance(raw_iteration, bool):
            raise ValueError("invalid monitor iteration")  # noqa: TRY004
        try:
            iteration = operator.index(raw_iteration)
        except Exception:  # noqa: BLE001 - a hostile __index__ is invalid input
            raise ValueError("invalid monitor iteration") from None
        if type(iteration) is not int or iteration < 0:
            raise ValueError("invalid monitor iteration")
        # MonitorSeries.append/upsert keep samples chronological.  A series
        # built directly out of order would otherwise report the wrong last
        # value and a reversed sparkline instead of failing like from_dict.
        if newer_iteration is not None and iteration > newer_iteration:
            raise ValueError("monitor samples must be monotonic")
        newer_iteration = iteration
        # Exact dict, as at the monitors boundary: a Mapping subclass could
        # raise from items() instead of iterating.
        if type(raw_values) is not dict:
            raise ValueError("invalid monitor values")
        for raw_name, raw in raw_values.items():
            inspected += 1
            if inspected > _MAX_INSPECTED_ENTRIES:
                break
            if type(raw_name) is str and raw_name in name_cache:
                name = name_cache[raw_name]
            else:
                name = _validated_name(raw_name)
                if type(raw_name) is str and len(name_cache) < 8192:
                    name_cache[raw_name] = name
            value = _validated_value(name, raw)
            if name.casefold() == "cfl":
                continue  # CFL is not a residual, and no residual trend applies.
            values = collected.get(name)
            if values is None:
                if len(collected) >= max_metrics:
                    continue
                values = collected[name] = []
            if values and values[0][0] == iteration:
                # Same iteration as the newest collected point: a padded
                # duplicate within this sample wins (it is later in the
                # mapping); an earlier sample at the same iteration does
                # not replace the later sample's measurement.
                if head_sample[name] == position:
                    values[0] = (iteration, value)
                continue
            if len(values) >= window:
                continue
            values.append((iteration, value))
            head_sample[name] = position
            if len(values) == window:
                full_metrics += 1
        if inspected > _MAX_INSPECTED_ENTRIES:
            break
        if len(collected) >= max_metrics and full_metrics >= max_metrics:
            break
    trends: list[MetricTrend] = []
    for name, newest_first in collected.items():
        if not newest_first:
            continue
        values = newest_first[::-1]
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
