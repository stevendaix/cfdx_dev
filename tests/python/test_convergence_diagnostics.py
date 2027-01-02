"""The monitoring math must never be misinterpreted as a convergence gate."""

import math

import pytest
from cfdx.convergence_diagnostics import (
    analyze_monitor_series,
    metric_group,
)
from cfdx.monitors import MonitorSample, MonitorSeries


def build_series(values, name="momentum_residual_relative"):
    return MonitorSeries(
        "solver",
        [
            MonitorSample(i, float(i), {name: value})
            for i, value in enumerate(values, 1)
        ],
    )


def test_descending_physical_residual_is_not_a_pass_certificate():
    result = analyze_monitor_series(build_series([1e-2, 1e-3, 1e-4, 1e-5, 1e-6]))
    assert result[0].group == "Nonlinear / equation"
    assert result[0].trend == "DECREASING"
    assert result[0].decades_per_iteration == pytest.approx(-1)
    assert result[0].source == "solver telemetry"
    assert not hasattr(result[0], "converged")


def test_stagnating_and_growing_and_missing_are_distinct():
    stagnant = analyze_monitor_series(build_series([1.0] * 6))[0]
    assert stagnant.trend == "STAGNATING"
    growing = analyze_monitor_series(build_series([0.001, 0.01, 0.1, 1]))[0]
    assert growing.trend == "GROWING"
    sparse = analyze_monitor_series(build_series([1, 0.1, 0.01]))[0]
    assert sparse.trend == "INSUFFICIENT"
    assert sparse.decades_per_iteration is None
    assert analyze_monitor_series(MonitorSeries("test", [])) == ()


def test_metric_categories_are_not_falsely_equated():
    assert metric_group("momentum_residual_relative") == "Nonlinear / equation"
    assert metric_group("continuity_normalized") == "Conservation"
    assert metric_group("flux_velocity_mismatch_linf") == "Conservation"
    assert metric_group("pressure_relative_residual") == "Linear solve"
    assert metric_group("pressure_linear_residual_true") == "Linear solve"
    assert metric_group("velocity_change_inf") == "State updates"
    assert metric_group("CFL") == "Other reported"


def test_missing_measurements_do_not_get_forward_filled():
    series = MonitorSeries(
        "solver",
        [
            MonitorSample(1, 0.0, {"momentum_residual_relative": 1.0}),
            MonitorSample(2, 0.0, {"continuity_normalized": 1e-3}),
            MonitorSample(3, 0.0, {"momentum_residual_relative": 0.1}),
            MonitorSample(4, 0.0, {"momentum_residual_relative": 0.01}),
        ],
    )
    result = {m.name: m for m in analyze_monitor_series(series)}
    assert result["momentum_residual_relative"].count == 3
    assert result["continuity_normalized"].count == 1
    assert all(row.trend == "INSUFFICIENT" for row in result.values())


def test_zero_and_signed_metrics_are_handled_without_log_nan():
    result = analyze_monitor_series(build_series([0, 0, -1e-20, 0]))[0]
    assert result.count == 4
    assert result.sparkline and len(result.sparkline) == 4
    assert math.isfinite(result.decades_per_iteration)


def test_non_finite_or_bad_limits_are_rejected():
    for bad in [float("nan"), float("inf"), True]:
        with pytest.raises(ValueError, match="non-finite"):
            analyze_monitor_series(build_series([bad]))
    with pytest.raises(ValueError, match="window"):
        analyze_monitor_series(build_series([]), window=2)
    with pytest.raises(ValueError, match="max_metrics"):
        analyze_monitor_series(build_series([]), max_metrics=0)


def test_latest_metric_slope_not_distorted_by_old_unrelated_cfl():
    series = MonitorSeries(
        "solver",
        [
            MonitorSample(
                i, float(i), {"CFL": 0.6, "momentum_residual_relative": 10 ** (-i)}
            )
            for i in range(1, 16)
        ],
    )
    rows = analyze_monitor_series(series, window=6)
    assert len(rows) == 1 and rows[0].count == 6
    assert rows[0].trend == "DECREASING"


def test_out_of_order_sample_is_not_silent_divergence():
    series = MonitorSeries(
        "solver",
        [
            MonitorSample(i, float(i), {"momentum_residual_relative": 10 ** (-i)})
            for i in (1, 3, 4, 8, 10)
        ],
    )
    assert analyze_monitor_series(series)[0].decades_per_iteration == pytest.approx(-1)


def test_malformed_telemetry_is_rejected_with_value_error():
    # The run center only catches ValueError around analyze_monitor_series;
    # a giant integer must not escape as OverflowError.
    with pytest.raises(ValueError, match="non-finite"):
        analyze_monitor_series(build_series([10**400]))
    with pytest.raises(ValueError, match="metric name"):
        analyze_monitor_series(build_series([1.0], name="  "))
    with pytest.raises(ValueError, match="metric name"):
        metric_group(None)
    bad_values = MonitorSeries("solver", [MonitorSample(1, 0.0, [("r", 1.0)])])
    with pytest.raises(ValueError, match="monitor values"):
        analyze_monitor_series(bad_values)


def test_out_of_order_samples_are_rejected_not_reversed():
    series = MonitorSeries(
        "solver",
        [
            MonitorSample(i, float(i), {"momentum_residual_relative": 10**-i})
            for i in (4, 3, 2, 1)
        ],
    )
    with pytest.raises(ValueError, match="monotonic"):
        analyze_monitor_series(series)


def test_cfl_is_skipped_regardless_of_case():
    series = MonitorSeries(
        "solver",
        [MonitorSample(i, float(i), {"cfl": 0.5}) for i in range(1, 6)],
    )
    assert analyze_monitor_series(series) == ()


def test_index_like_limits_are_accepted():
    class Index:
        def __index__(self):
            return 6

    rows = analyze_monitor_series(build_series([1.0] * 8), window=Index())
    assert rows[0].count == 6
    with pytest.raises(ValueError, match="window"):
        analyze_monitor_series(build_series([1.0]), window=True)


def test_malformed_series_and_samples_raise_value_error():
    # The run center only catches ValueError around analyze_monitor_series;
    # a malformed series must not escape as AttributeError/TypeError.
    for bad_series in ("nope", {"samples": []}, 42):
        with pytest.raises(ValueError, match="monitor series"):
            analyze_monitor_series(bad_series)
    with pytest.raises(ValueError, match="monitor samples"):
        analyze_monitor_series(MonitorSeries("solver", "abcd"))
    with pytest.raises(ValueError, match="monitor sample"):
        analyze_monitor_series(MonitorSeries("solver", [None]))
    with pytest.raises(ValueError, match="monitor sample"):
        analyze_monitor_series(MonitorSeries("solver", [(1, 0.0, {"r": 1.0})]))


def test_huge_iteration_gap_does_not_overflow_slope():
    series = MonitorSeries(
        "solver",
        [
            MonitorSample(iteration, 0.0, {"momentum_residual_relative": value})
            for iteration, value in [
                (0, 1.0),
                (1, 0.1),
                (2, 0.01),
                (10**400, 0.001),
            ]
        ],
    )
    row = analyze_monitor_series(series)[0]
    assert math.isfinite(row.decades_per_iteration)


def test_padded_names_are_normalized_before_classification():
    # A padded CFL must still be skipped, a padded conservation metric must
    # still group as Conservation, and padded duplicates must not split.
    series = MonitorSeries(
        "solver",
        [
            MonitorSample(
                i,
                0.0,
                {
                    " CFL ": 0.5,
                    " continuity_normalized ": 1e-3,
                    "momentum_residual_relative": 1.0,
                    " momentum_residual_relative ": 0.5,
                },
            )
            for i in range(1, 6)
        ],
    )
    rows = {row.name: row for row in analyze_monitor_series(series)}
    assert set(rows) == {"continuity_normalized", "momentum_residual_relative"}
    assert rows["continuity_normalized"].group == "Conservation"
    assert metric_group(" continuity_normalized ") == "Conservation"


def test_control_and_surrogate_metric_names_are_rejected():
    for bad_name in ("residual\x1b[31m", "residual\ud800", "x" * 1025):
        with pytest.raises(ValueError, match="metric name"):
            metric_group(bad_name)
        with pytest.raises(ValueError, match="metric name"):
            analyze_monitor_series(build_series([1.0], name=bad_name))


def test_name_bound_matches_monitor_and_metrics_contracts():
    # monitors/metrics accept names up to 1024 chars; a legitimately stored
    # 300-char name must not make every trend vanish as invalid telemetry.
    name = "residual_" + "x" * 291
    assert metric_group(name) == "Nonlinear / equation"
    rows = analyze_monitor_series(build_series([1.0], name=name))
    assert rows[0].name == name
    # Format characters (bidi override, zero-width space, BOM) would let a
    # name display as a different metric; monitors/metrics reject them too.
    for bad_name in ("residual\u202efoo", "residual\u200bfoo", "residual\ufefffoo"):
        with pytest.raises(ValueError, match="metric name"):
            metric_group(bad_name)


def test_metric_trend_cannot_claim_a_verdict_or_non_finite_values():
    from cfdx.convergence_diagnostics import MetricTrend

    valid = {
        "name": "momentum_residual_relative",
        "group": "Nonlinear / equation",
        "last": 1e-6,
        "count": 5,
        "trend": "DECREASING",
        "decades_per_iteration": -1.0,
        "sparkline": "█▅▃▂▁",
    }
    assert MetricTrend(**valid).trend == "DECREASING"
    for override in (
        {"trend": "CONVERGED"},
        {"group": "Verdict"},
        {"last": float("nan")},
        {"decades_per_iteration": float("inf")},
        {"count": 0},
        {"count": True},
        {"sparkline": "not a sparkline"},
        {"name": "  "},
    ):
        with pytest.raises(ValueError, match="invalid metric"):
            MetricTrend(**{**valid, **override})


def test_recent_metrics_are_not_crowded_out_by_stale_ones():
    # The panel shows current trends: a metric that only appeared in the
    # oldest sample must not permanently occupy a slot while a metric the
    # solver reports now is silently dropped.
    rows = [{f"old_{i}": 1.0 for i in range(48)}] + [
        {"new_residual": 1e-9} for _ in range(20)
    ]
    series = MonitorSeries(
        "solver",
        [MonitorSample(i, 0.0, values) for i, values in enumerate(rows, 1)],
    )
    result = analyze_monitor_series(series)
    assert len(result) == 48
    assert "new_residual" in {row.name for row in result}


def test_analysis_work_is_bounded_at_legitimate_maxima():
    # 4096 snapshots x 4097 values is within the monitors contract, but
    # scanning all of it on every panel refresh froze the UI for ~50 s.
    import time

    values = {f"residual_{i}": 1.0 for i in range(4097)}
    series = MonitorSeries(
        "solver", [MonitorSample(i, 0.0, values) for i in range(4096)]
    )
    start = time.monotonic()
    rows = analyze_monitor_series(series)
    assert time.monotonic() - start < 10
    assert len(rows) == 48
    assert all(row.count == 12 for row in rows)


def test_hostile_subclasses_raise_value_error_not_raw_errors():
    # The run center only catches ValueError around analyze_monitor_series.
    class BadStr(str):
        def strip(self, *args):
            raise RuntimeError("boom")

    class BadFloat(float):
        def __float__(self):
            raise RuntimeError("boom")

    class BadIndex:
        def __index__(self):
            raise RuntimeError("boom")

    class BadDict(dict):
        def items(self):
            raise RuntimeError("boom")

    def one(values):
        return MonitorSeries("solver", [MonitorSample(1, 0.0, values)])

    with pytest.raises(ValueError, match="metric name"):
        analyze_monitor_series(one({BadStr("residual"): 1.0}))
    with pytest.raises(ValueError, match="non-finite"):
        analyze_monitor_series(one({"residual": BadFloat(1.0)}))
    with pytest.raises(ValueError, match="window"):
        analyze_monitor_series(one({"residual": 1.0}), window=BadIndex())
    with pytest.raises(ValueError, match="monitor iteration"):
        analyze_monitor_series(
            MonitorSeries("solver", [MonitorSample(BadIndex(), 0.0, {"r": 1.0})])
        )
    with pytest.raises(ValueError, match="monitor values"):
        analyze_monitor_series(one(BadDict(residual=1.0)))


def test_metric_trend_must_be_internally_consistent():
    from cfdx.convergence_diagnostics import MetricTrend

    valid = {
        "name": "continuity_normalized",
        "group": "Conservation",
        "last": 1e-6,
        "count": 5,
        "trend": "DECREASING",
        "decades_per_iteration": -1.0,
        "sparkline": "█▅▃▂▁",
    }
    row = MetricTrend(**{**valid, "name": "  continuity_normalized  ", "last": -0.0})
    assert row.name == "continuity_normalized"
    assert row.last == 0.0
    assert str(row.last) == "0.0"
    for override in (
        {"group": "Linear solve"},  # misclassified conservation metric
        {"count": 1},  # sparkline/trend claim five points
        {"count": 300, "sparkline": "█" * 300},  # beyond the window bound
        {"decades_per_iteration": None},  # DECREASING without a slope
        {"decades_per_iteration": 1.0},  # slope sign contradicts the trend
        {"trend": "INSUFFICIENT"},  # slope present but trend insufficient
        {"source": "x" * 100_000},
        {"source": "telemetry\x1b[31m"},
    ):
        with pytest.raises(ValueError, match="invalid metric"):
            MetricTrend(**{**valid, **override})
