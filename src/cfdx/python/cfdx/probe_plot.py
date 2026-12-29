"""Optional interactive plot adapter for native point-probe histories."""

from __future__ import annotations

import math
import operator
from collections.abc import Iterable, Mapping, Sequence

from .probe_validation import ProbeSample, ProbeSeries
from .theme import DEFAULT_THEME, style_scientific_plot, theme_tokens

_MAX_ITERATION = 2**64 - 1  # native size_t iteration counter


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
    if not isinstance(value, str):
        raise TypeError(f"probe plot {label} must be a string")
    if required and not value:
        raise ValueError(f"probe plot {label} must not be empty")
    if any(
        ord(character) < 0x20 or 0x7F <= ord(character) <= 0x9F for character in value
    ):
        raise ValueError(f"probe plot {label} must not contain control characters")
    try:
        value.encode("utf-8")
    except UnicodeEncodeError as exc:
        raise ValueError(f"probe plot {label} must be valid UTF-8 text") from exc


def _validate_series(
    series: Sequence[ProbeSeries] | Iterable[ProbeSeries],
) -> tuple[tuple[ProbeSeries, tuple[ProbeSample, ...]], ...]:
    """Materialize and validate every series before the plot is touched."""
    if isinstance(series, (str, bytes, Mapping)) or series is None:
        raise TypeError("probe plot series must be a sequence of ProbeSeries")
    try:
        items = tuple(series)
    except TypeError as exc:
        raise TypeError("probe plot series must be a sequence of ProbeSeries") from exc
    validated: list[tuple[ProbeSeries, tuple[ProbeSample, ...]]] = []
    group: tuple[str | None, str | None] | None = None
    for probe in items:
        if not isinstance(probe, ProbeSeries):
            raise TypeError("probe plot series must contain only ProbeSeries items")
        _validate_label(probe.name, "series name", required=True)
        _validate_label(probe.field, "field", required=False)
        _validate_label(probe.unit, "unit", required=False)
        if group is None:
            group = (probe.field, probe.unit)
        elif (probe.field, probe.unit) != group:
            raise ValueError(
                "probe plot series must share one field/unit group; "
                "plot other groups separately"
            )
        if isinstance(probe.samples, (str, bytes, Mapping)) or probe.samples is None:
            raise TypeError("probe plot samples must be a sequence of ProbeSample")
        try:
            samples = tuple(probe.samples)
        except TypeError as exc:
            raise TypeError(
                "probe plot samples must be a sequence of ProbeSample"
            ) from exc
        previous: ProbeSample | None = None
        for sample in samples:
            if not isinstance(sample, ProbeSample):
                raise TypeError(
                    "probe plot samples must contain only ProbeSample items"
                )
            if isinstance(sample.iteration, bool):
                raise TypeError("probe plot iteration must be an integer")
            try:
                iteration = operator.index(sample.iteration)
            except TypeError as exc:
                raise TypeError("probe plot iteration must be an integer") from exc
            if iteration < 0 or iteration > _MAX_ITERATION:
                raise ValueError("probe plot iteration is out of range")
            for label in ("time", "value"):
                raw = getattr(sample, label)
                if isinstance(raw, bool) or not isinstance(raw, (int, float)):
                    raise TypeError(f"probe plot {label} must be a real number")
                try:
                    number = float(raw)
                except OverflowError as exc:
                    raise ValueError(f"probe plot {label} must be finite") from exc
                if not math.isfinite(number):
                    raise ValueError(f"probe plot {label} must be finite")
            if sample.time < 0:
                raise ValueError("probe plot time must not be negative")
            if previous is not None:
                if iteration <= operator.index(previous.iteration):
                    raise ValueError(
                        "probe samples must be strictly monotonic in iteration"
                    )
                if sample.time < previous.time:
                    raise ValueError("probe samples must be monotonic in time")
            previous = sample
        validated.append((probe, samples))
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
    pg = _pyqtgraph()
    if not isinstance(x_axis, str) or x_axis not in {"time", "iteration"}:
        raise ValueError("x_axis must be 'time' or 'iteration'")
    if not isinstance(theme, str):
        raise TypeError("probe plot theme must be a string")
    tokens = theme_tokens(theme)
    validated = _validate_series(series)
    if plot is None:
        raise TypeError("probe plot widget must not be None")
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
        first = validated[0][0]
        field_label = first.field or "Probe value"
        unit_label = first.unit or ""
        plot.setLabel("left", field_label, units=unit_label or None)
    else:
        plot.setLabel("left", "Value")
    for index, (probe, samples) in enumerate(validated):
        x_values = [
            float(sample.time) if x_axis == "time" else operator.index(sample.iteration)
            for sample in samples
        ]
        y_values = [float(sample.value) for sample in samples]
        if not x_values:
            continue
        plot.plot(
            x_values,
            y_values,
            pen=pg.mkPen(colors[index % len(colors)], width=2),
            name=probe.name,
        )
    plot.enableAutoRange()
    plot.autoRange()
