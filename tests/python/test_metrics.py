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
