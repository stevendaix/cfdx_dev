"""Optional interactive plot adapter for native point-probe histories."""

from __future__ import annotations

import math
import operator
import unicodedata
from collections.abc import Iterable, Mapping, Sequence

from .probe_validation import ProbeSample, ProbeSeries
from .theme import DEFAULT_THEME, style_scientific_plot, theme_tokens

_MAX_ITERATION = 2**64 - 1  # native size_t iteration counter
# Drawing bounds, as in metrics/monitors/plot: an unbounded series or
# sample iterable (or a mutated flood) must not be materialized and
# drawn without limit. The live panel retains 2000 samples per probe;
# a loaded history may legitimately carry far more, hence the generous
# total-points bound rather than a per-series one.
_MAX_SERIES = 4096
_MAX_TOTAL_POINTS = 1_000_000
_MAX_LABEL_CHARS = 4096  # same label bound as the live probe stream name


def _pyqtgraph():
    try:
        import pyqtgraph as pg
    except ImportError as exc:
        raise RuntimeError(
            "pyqtgraph is required for interactive probe plots; "
            'install the optional GUI dependencies with `pip install "cfdx[gui]"`'
        ) from exc
    return pg


def _validate_label(value: object, label: str, *, required: bool) -> None:
    if value is None and not required:
        return
    # Exact str only, as in probe_validation._checked_label: a hostile
    # subclass could raise from __bool__/__iter__ instead of validating.
    if type(value) is not str:
        raise TypeError(f"probe plot {label} must be a string")
    if required and not value:
        raise ValueError(f"probe plot {label} must not be empty")
    if len(value) > _MAX_LABEL_CHARS:
        raise ValueError(f"probe plot {label} is too long")
    # Mirror _checked_label (Cc/Cf/Cs plus U+2028/U+2029, i.e. Zl/Zp):
    # a mutated series must not reach the legend/axis labels carrying
    # format characters such as a bidi override that upstream rejects.
    if any(
        unicodedata.category(character) in {"Cc", "Cf", "Cs", "Zl", "Zp"}
        for character in value
    ):
        raise ValueError(
            f"probe plot {label} must not contain control or format characters"
        )
    try:
        value.encode("utf-8")
    except UnicodeEncodeError as exc:
        raise ValueError(f"probe plot {label} must be valid UTF-8 text") from exc


def _read_attribute(owner: object, attribute: str, label: str) -> object:
    try:
        return getattr(owner, attribute)
    except Exception:  # noqa: BLE001 - a hostile attribute is invalid input
        raise TypeError(label) from None


# One validated series snapshot: (name, field, unit, samples), where each
# sample is (iteration, time, value) already converted to exact types.
# Drawing reads only this snapshot, never the caller's objects again, so
# an attribute that changes or raises after validation cannot leave a
# cleared, half-drawn plot behind.
_ValidatedSeries = tuple[
    str, "str | None", "str | None", tuple[tuple[int, float, float], ...]
]


def _bounded_items(iterable: object, limit: int, type_label: str) -> tuple:
    """Materialize at most ``limit`` items, rejecting a longer iterable.

    Consumption stops one item past the limit, so an endless generator
    is rejected instead of being drained into memory.
    """
    items: list = []
    try:
        iterator = iter(iterable)  # type: ignore[arg-type]
    except Exception:  # noqa: BLE001 - a hostile iterator is invalid input
        raise TypeError(type_label) from None
    while True:
        try:
            item = next(iterator)
        except StopIteration:
            return tuple(items)
        except Exception:  # noqa: BLE001 - a hostile iterator is invalid input
            raise TypeError(type_label) from None
        items.append(item)
        if len(items) > limit:
            raise ValueError("probe plot has too many series or samples to draw")


def _validate_series(
    series: Sequence[ProbeSeries] | Iterable[ProbeSeries],
) -> tuple[_ValidatedSeries, ...]:
    """Materialize and validate every series before the plot is touched."""
    if isinstance(series, (str, bytes, Mapping)) or series is None:
        raise TypeError("probe plot series must be a sequence of ProbeSeries")
    items = _bounded_items(
        series, _MAX_SERIES, "probe plot series must be a sequence of ProbeSeries"
    )
    validated: list[_ValidatedSeries] = []
    group: tuple[str, str] | None = None
    total_points = 0
    for probe in items:
        if not isinstance(probe, ProbeSeries):
            raise TypeError("probe plot series must contain only ProbeSeries items")
        label = "probe plot series must contain only ProbeSeries items"
        name = _read_attribute(probe, "name", label)
        field = _read_attribute(probe, "field", label)
        unit = _read_attribute(probe, "unit", label)
        raw_samples = _read_attribute(probe, "samples", label)
        _validate_label(name, "series name", required=True)
        _validate_label(field, "field", required=False)
        _validate_label(unit, "unit", required=False)
        # Group exactly like probes_panel._probe_group: a legacy series
        # (field/unit None) and one spelling the defaults out ("value",
        # "") are one panel group, so the plot must draw them together
        # instead of raising inside the panel slot. Empty field/unit
        # normalize to None for the axis label.
        field = field or None
        unit = unit or None
        canonical = (field or "value", unit or "")
        if group is None:
            group = canonical
        elif canonical != group:
            raise ValueError(
                "probe plot series must share one field/unit group; "
                "plot other groups separately"
            )
        if isinstance(raw_samples, (str, bytes, Mapping)) or raw_samples is None:
            raise TypeError("probe plot samples must be a sequence of ProbeSample")
        samples = _bounded_items(
            raw_samples,
            _MAX_TOTAL_POINTS - total_points,
            "probe plot samples must be a sequence of ProbeSample",
        )
        total_points += len(samples)
        points: list[tuple[int, float, float]] = []
        previous: tuple[int, float] | None = None
        for sample in samples:
            if not isinstance(sample, ProbeSample):
                raise TypeError(
                    "probe plot samples must contain only ProbeSample items"
                )
            sample_label = "probe plot samples must contain only ProbeSample items"
            raw_iteration = _read_attribute(sample, "iteration", sample_label)
            if isinstance(raw_iteration, bool):
                raise TypeError("probe plot iteration must be an integer")
            try:
                iteration = operator.index(raw_iteration)  # type: ignore[arg-type]
            except Exception:  # noqa: BLE001 - a hostile __index__ is invalid input
                raise TypeError("probe plot iteration must be an integer") from None
            if type(iteration) is not int:
                raise TypeError("probe plot iteration must be an integer")
            if iteration < 0 or iteration > _MAX_ITERATION:
                raise ValueError("probe plot iteration is out of range")
            numbers: dict[str, float] = {}
            for number_label in ("time", "value"):
                raw = _read_attribute(sample, number_label, sample_label)
                # Exact int/float only, as in metrics/monitors/plot: a
                # hostile subclass could raise from __float__/__lt__.
                if type(raw) not in (int, float):
                    raise TypeError(f"probe plot {number_label} must be a real number")
                try:
                    number = float(raw)
                except OverflowError as exc:
                    raise ValueError(
                        f"probe plot {number_label} must be finite"
                    ) from exc
                if not math.isfinite(number):
                    raise ValueError(f"probe plot {number_label} must be finite")
                # Normalize -0.0, as in metrics/plot.
                numbers[number_label] = number if number else 0.0
            if numbers["time"] < 0:
                raise ValueError("probe plot time must not be negative")
            if previous is not None:
                if iteration <= previous[0]:
                    raise ValueError(
                        "probe samples must be strictly monotonic in iteration"
                    )
                if numbers["time"] < previous[1]:
                    raise ValueError("probe samples must be monotonic in time")
            previous = (iteration, numbers["time"])
            points.append((iteration, numbers["time"], numbers["value"]))
        validated.append((name, field, unit, tuple(points)))  # type: ignore[arg-type]
    return tuple(validated)


def create_probe_plot():
    """Create a pan/zoom plot widget without importing Qt at module import time."""
    pg = _pyqtgraph()
    plot = pg.PlotWidget()
    plot.setObjectName("workbench.probes.history_plot")
    style_scientific_plot(plot, DEFAULT_THEME)
    plot.showGrid(x=True, y=True, alpha=0.25)
    plot.setMouseEnabled(x=True, y=True)
    plot.setMenuEnabled(True)
    plot.setClipToView(True)
    plot.setDownsampling(auto=True, mode="peak")
    plot.setLabel("bottom", "Time", units="s")
    plot.setLabel("left", "Value")
    return plot


def update_probe_plot(
    plot,
    series: Sequence[ProbeSeries],
    *,
    x_axis: str = "time",
    theme: str = DEFAULT_THEME,
) -> None:
    """Redraw selected probe series, keeping unit groups separate in the caller.

    Every series is validated before the widget is cleared, so malformed
    input leaves the previously drawn plot untouched.
    """
    # Validate everything before importing pyqtgraph, as
    # plot.create_metrics_plot does: malformed input gets its labelled
    # error even when the optional GUI dependency is unavailable.
    # Exact str only: a hostile subclass could raise from __hash__/__eq__.
    if type(x_axis) is not str or x_axis not in {"time", "iteration"}:
        raise ValueError("x_axis must be 'time' or 'iteration'")
    if type(theme) is not str:
        raise TypeError("probe plot theme must be a string")
    tokens = theme_tokens(theme)
    validated = _validate_series(series)
    if plot is None:
        raise TypeError("probe plot widget must not be None")
    pg = _pyqtgraph()
    colors = (
        tokens["accent.primary"],
        tokens["accent.secondary"],
        tokens["status.info"],
        tokens["status.warning"],
        tokens["status.error"],
    )
    plot.clear()
    plot.addLegend(offset=(10, 10))
    if x_axis == "time":
        plot.setLabel("bottom", "Time", units="s")
    else:
        plot.setLabel("bottom", "Iteration")
    if validated:
        # An explicit field/unit spelling anywhere in the group wins the
        # axis label over the legacy default (field/unit None).
        field = next((item[1] for item in validated if item[1]), None)
        unit = next((item[2] for item in validated if item[2]), None)
        plot.setLabel("left", field or "Probe value", units=unit)
    else:
        plot.setLabel("left", "Value")
    for index, (name, _field, _unit, points) in enumerate(validated):
        if not points:
            continue
        x_values = [
            time if x_axis == "time" else iteration
            for iteration, time, _value in points
        ]
        y_values = [value for _iteration, _time, value in points]
        plot.plot(
            x_values,
            y_values,
            pen=pg.mkPen(colors[index % len(colors)], width=2),
            name=name,
        )
    plot.enableAutoRange()
    plot.autoRange()
