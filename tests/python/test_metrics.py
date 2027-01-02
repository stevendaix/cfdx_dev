from cfdx.metrics import SolverMetricsParser


def test_parse_iteration_time_and_cfl() -> None:
    metrics = SolverMetricsParser().parse("Iteration 42: Time = 1.25e-2 CFL: 0.8")
    assert metrics is not None
    assert metrics.iteration == 42
    assert metrics.time == 1.25e-2
    assert metrics.cfl == 0.8


def test_parse_completion_iteration_count() -> None:
    metrics = SolverMetricsParser().parse("Converged YES Iterations 20")
    assert metrics is not None
    assert metrics.iteration == 20


def test_parse_multiple_residuals() -> None:
    metrics = SolverMetricsParser().parse(
        "Iteration 7 residual(U)=2.5e-4 residual(p): 8.0e-3"
    )
    assert metrics is not None
    assert metrics.residual("U") == 2.5e-4
    assert metrics.residual("p") == 8.0e-3


def test_parse_common_parenthesized_residual() -> None:
    metrics = SolverMetricsParser().parse("residual(T): 1e-6")
    assert metrics is not None
    assert metrics.residual("T") == 1e-6


def test_ignore_unrelated_output() -> None:
    assert SolverMetricsParser().parse("Writing mesh to disk...") is None


def test_parse_production_solver_trace() -> None:
    """The production solver emits a structured trace, not a progress line.

    ``INCOMPRESSIBLE_ITER iter=N momentum_residual_relative=X ...`` is the
    authoritative convergence evidence for the production path, so the monitor
    parser must extract the iteration and the convergence vocabulary the solver
    actually reports rather than dropping them.
    """
    line = (
        "INCOMPRESSIBLE_ITER iter=1 momentum_residual_relative=0 "
        "momentum_residual_reference_relative=0 momentum_residual_raw=0 "
        "momentum_rhs_scale=1e-300 momentum_residual_reference=1e-300 "
        "continuity_normalized=0 velocity_change_inf=0 pressure_change_inf=0 "
        "alpha_u=0.7 alpha_p=0.3 pressure_linear_iterations=0 "
        "pressure_relative_residual=0 momentum_linear_iterations=0 "
        "flux_velocity_mismatch_linf=0"
    )
    metrics = SolverMetricsParser().parse(line)
    assert metrics is not None
    assert metrics.iteration == 1
    assert metrics.residual("momentum_residual_relative") == 0.0
    assert metrics.residual("momentum_residual_raw") == 0.0
    assert metrics.residual("momentum_residual_reference") == 1e-300
    assert metrics.residual("continuity_normalized") == 0.0
    assert metrics.residual("flux_velocity_mismatch_linf") == 0.0


def test_parse_production_trace_does_not_capture_non_convergence_tokens() -> None:
    """Only the solver's convergence vocabulary becomes residuals.

    The production trace carries many ``key=value`` tokens that are not
    convergence evidence (alpha_u, pressure_linear_iterations, ...). The
    parser must not mislabel them as residuals, or the monitor series would
    report non-convergence quantities as if they were convergence evidence.
    """
    line = (
        "INCOMPRESSIBLE_ITER iter=2 momentum_residual_relative=1e-6 "
        "alpha_u=0.7 pressure_linear_iterations=3 continuity_normalized=1e-8"
    )
    metrics = SolverMetricsParser().parse(line)
    assert metrics is not None
    assert metrics.iteration == 2
    assert metrics.residual("momentum_residual_relative") == 1e-6
    assert metrics.residual("continuity_normalized") == 1e-8
    assert metrics.residual("alpha_u") is None
    assert metrics.residual("pressure_linear_iterations") is None


def test_parser_drops_nonfinite_overflow_values():
    parser = SolverMetricsParser()
    metrics = parser.parse("Iteration 10 time=1e999 CFL=1e999 residual(p)=1e999")
    assert metrics is not None
    assert metrics.iteration == 10
    assert metrics.time is None
    assert metrics.cfl is None
    assert metrics.residuals == ()
    assert parser.parse("iter=3 continuity_normalized=1e999").residuals == ()


def test_parser_unnamed_residual_is_not_misparsed():
    parser = SolverMetricsParser()
    # "res" inside "residual" used to capture the name "idual".
    assert parser.parse("residual: 1e-5") is None
    assert parser.parse("residual(p)=1e-5").residuals == (("p", 1e-05),)


def test_parser_huge_iteration_does_not_crash():
    parser = SolverMetricsParser()
    assert parser.parse("Iteration " + "9" * 5000) is None
    assert parser.parse("iter=" + "9" * 5000) is None


def test_parser_fortran_d_exponent_not_truncated():
    metrics = SolverMetricsParser().parse("Iteration 5 residual(p)=1.0D-03 time=2.5d-1")
    assert metrics is not None
    assert metrics.residual("p") == 1.0e-3
    assert metrics.time == 0.25


def test_parser_fractional_iteration_not_truncated():
    assert SolverMetricsParser().parse("Iteration 5.5") is None


def test_parser_run_duration_is_not_physical_time():
    parser = SolverMetricsParser()
    assert parser.parse("wall time = 12.3") is None
    assert parser.parse("cpu time: 4") is None
    assert parser.parse("elapsed time=3") is None
    metrics = parser.parse("wall time = 12.3 time=0.5")
    assert metrics is not None
    assert metrics.time == 0.5


def test_parser_duplicate_residual_last_wins():
    metrics = SolverMetricsParser().parse(
        "residual(p)=1e-3 residual(p)=2e-3 continuity_normalized=1 "
        "continuity_normalized=2"
    )
    assert metrics is not None
    assert metrics.residuals == (("p", 2e-3), ("continuity_normalized", 2.0))
    assert metrics.residual("p") == 2e-3


def test_parser_production_key_not_matched_as_suffix():
    assert SolverMetricsParser().parse("xcontinuity_normalized=1") is None


def test_parser_rejects_non_string_line():
    import pytest

    with pytest.raises(TypeError):
        SolverMetricsParser().parse(None)  # type: ignore[arg-type]


def test_solver_metrics_rejects_hostile_and_unclean_forms() -> None:
    import pytest
    from cfdx.metrics import SolverMetrics

    class BadStr(str):
        def strip(self, *args):  # type: ignore[override]
            raise RuntimeError("boom")

    class BadFloat(float):
        def __float__(self):  # type: ignore[override]
            raise RuntimeError("boom")

    class BadIndex:
        def __index__(self):
            raise RuntimeError("boom")

    class BadTuple(tuple):
        def __iter__(self):  # type: ignore[override]
            raise RuntimeError("boom")

    for kwargs in (
        {"residuals": (("p\u200b", 1.0),)},  # ZWSP format character
        {"residuals": (("p\u202e", 1.0),)},  # bidi control
        {"residuals": (("p" * 1025, 1.0),)},
        {"residuals": ((BadStr("p"), 1.0),)},
        {"time": BadFloat(1.0)},
        {"residuals": (("p", BadFloat(1.0)),)},
        {"iteration": BadIndex()},
        {"iteration": 2**64},
        {"residuals": BadTuple((("p", 1.0),))},
        {"residuals": (BadTuple(("p", 1.0)),)},
    ):
        with pytest.raises(ValueError):
            SolverMetrics(**kwargs)
    metrics = SolverMetrics(iteration=3, residuals=(("p", 1.0),))
    assert metrics.residual(BadStr("p")) is None  # type: ignore[arg-type]
    assert metrics.residual("p") == 1.0


def test_parser_underscore_suffix_is_not_truncated() -> None:
    parser = SolverMetricsParser()
    assert parser.parse("CFL=0.5_foo") is None
    assert parser.parse("time=1_000") is None
    assert parser.parse("CFL=0.5") is not None


def test_parser_iteration_last_report_on_line_wins() -> None:
    parser = SolverMetricsParser()
    # The completion count is the final authoritative iteration; an earlier
    # structured trace token on the same line must not shadow it, and the
    # reverse order keeps the trace value. Repeated generic reports follow
    # the same last-wins rule as residuals.
    assert parser.parse("iter=19 Iterations 20").iteration == 20
    assert parser.parse("Iterations 20 iter=19").iteration == 19
    assert parser.parse("iteration 1 iteration 2").iteration == 2


def test_parser_iteration_label_must_not_be_glued_to_digits() -> None:
    parser = SolverMetricsParser()
    assert parser.parse("iteration5 converged") is None
    assert parser.parse("iter5 converged") is None
    assert parser.parse("iterations5 converged") is None
    assert parser.parse("Iteration 5").iteration == 5
    assert parser.parse("iter=5").iteration == 5
    assert parser.parse("iter:5").iteration == 5


def test_parser_run_duration_prefix_variants_are_not_physical_time() -> None:
    parser = SolverMetricsParser()
    assert parser.parse("wall-clock time = 12.3") is None
    assert parser.parse("wall clock time = 12.3") is None
    assert parser.parse("cpu-time: 4") is None
    assert parser.parse("elapsed-time=3") is None
    metrics = parser.parse("wall-clock time = 12.3 time=0.5")
    assert metrics is not None
    assert metrics.time == 0.5


def test_solver_metrics_residual_count_is_bounded() -> None:
    import pytest
    from cfdx.metrics import SolverMetrics

    with pytest.raises(ValueError):
        SolverMetrics(residuals=tuple((f"r{i}", 1.0) for i in range(4097)))
    # The parser fails soft on a flooded line instead of raising inside the
    # runner output loop, and the production convergence vocabulary is not
    # crowded out by generic residual tokens.
    line = " ".join(f"residual(r{i})=1" for i in range(5000))
    metrics = SolverMetricsParser().parse(line + " continuity_normalized=2")
    assert metrics is not None
    assert len(metrics.residuals) <= 4096
    assert metrics.residual("continuity_normalized") == 2.0


def test_solver_metrics_negative_zero_is_normalized() -> None:
    from cfdx.metrics import SolverMetrics

    metrics = SolverMetrics(time=-0.0, cfl=-0.0, residuals=(("p", -0.0),))
    assert repr(metrics.time) == "0.0"
    assert repr(metrics.cfl) == "0.0"
    assert repr(metrics.residuals[0][1]) == "0.0"


def test_parser_time_and_cfl_last_valid_report_wins() -> None:
    parser = SolverMetricsParser()
    # Same last-wins rule as iteration and residuals; an invalid later
    # report must not erase the last valid one.
    metrics = parser.parse("time=0.5 CFL=0.1 time=1.0 CFL=0.9")
    assert metrics is not None
    assert metrics.time == 1.0
    assert metrics.cfl == 0.9
    metrics = parser.parse("wall time=9 time=0.5 time=-1 CFL=0.2 CFL=1e999")
    assert metrics is not None
    assert metrics.time == 0.5
    assert metrics.cfl == 0.2


def test_parser_long_line_of_time_reports_is_not_quadratic() -> None:
    import time as time_module

    parser = SolverMetricsParser()
    line = "wall time=1 " * 8000
    start = time_module.perf_counter()
    assert parser.parse(line) is None
    # The prefix check used to copy/lower the whole line prefix for every
    # match (12 s for this line); a bounded suffix check is milliseconds.
    assert time_module.perf_counter() - start < 2.0
    # Long separators between the duration word and the label still count.
    assert parser.parse("wall" + " " * 5000 + "time=1") is None
    assert parser.parse("elapsed" + "-" * 5000 + "clock time=1") is None
    metrics = parser.parse("wall time=9 time=0.5")
    assert metrics is not None
    assert metrics.time == 0.5
