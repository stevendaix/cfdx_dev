import pytest
from cfdx.metrics import SolverMetrics, SolverMetricsParser
from cfdx.monitors import MonitorSample, MonitorSeries
from cfdx.session import CaseNode, CFDXSession, Checkpoint


def test_parser_drops_negative_time_and_cfl_without_hiding_valid_values() -> None:
    parser = SolverMetricsParser()
    metrics = parser.parse(
        "Iteration 1 Time = -1.0 Time = 2.0 CFL = -0.5 CFL = 0.25 residual p = 1"
    )
    assert metrics is not None
    assert metrics.time == 2.0
    assert metrics.cfl == 0.25
    assert parser.parse("Iteration 1 Time = -1.0").time is None


def test_parser_rejects_non_ascii_digits_and_absurd_tokens() -> None:
    parser = SolverMetricsParser()
    assert parser.parse("Iteration ١٢ Time = ١.٥") is None
    metrics = parser.parse("Iteration 1 Time = " + "9" * 5000)
    assert metrics is not None
    assert metrics.time is None


@pytest.mark.parametrize(
    "kwargs",
    [
        {"iteration": -1},
        {"iteration": True},
        {"time": -1.0},
        {"cfl": float("nan")},
        {"residuals": (("p", float("inf")),)},
        {"residuals": ((" p", 1.0),)},
        {"residuals": (("p",),)},
        {"residuals": "p=1"},
    ],
)
def test_solver_metrics_rejects_invalid_values(kwargs) -> None:
    with pytest.raises(ValueError):
        SolverMetrics(**kwargs)


def test_solver_metrics_duplicate_residual_last_wins() -> None:
    metrics = SolverMetrics(residuals=(("p", 1.0), ("p", 2.0)))
    assert metrics.residual("p") == 2.0
    assert metrics.residuals == (("p", 2.0),)


def test_checkpoint_and_case_node_validate_at_construction() -> None:
    with pytest.raises(ValueError):
        Checkpoint(-1, 0, 0, 0, 0, 0.0)
    with pytest.raises(ValueError):
        Checkpoint(0, 0, 0, 0, 0, float("nan"))
    with pytest.raises(ValueError):
        CaseNode("", "Geometry", "geometry")
    with pytest.raises(ValueError):
        CaseNode("geometry", "Geometry", "geometry", parent=123)


def test_session_rejects_garbage_case_fields_and_cell_ids() -> None:
    with pytest.raises(ValueError):
        CFDXSession(case=object())
    with pytest.raises(ValueError):
        CFDXSession(fields={"U": object()})
    with pytest.raises(ValueError):
        CFDXSession(field_cell_ids=(1, 1))
    with pytest.raises(ValueError):
        CFDXSession(field_cell_ids=(-1,))


def test_session_edit_key_is_canonical_and_failure_does_not_mutate() -> None:
    session = CFDXSession()
    with pytest.raises(ValueError):
        session.edit("  solver  ", 1)
    assert session.case.numerics == {}
    assert session.case_revision == 0
    session.case_revision = "bad"
    with pytest.raises(ValueError):
        session.edit("solver", 1)
    assert session.case.numerics == {}


def test_session_acknowledge_restart_failure_keeps_flag() -> None:
    session = CFDXSession()
    session.mark_restart_required()
    session.numerics_revision = "bad"
    with pytest.raises(ValueError):
        session.acknowledge_restart()
    assert session.requires_restart is True


def test_monitor_serialization_rejects_invalid_series() -> None:
    series = MonitorSeries("x", [MonitorSample(-1, float("nan"), {"a": 1.0})])
    with pytest.raises(ValueError):
        series.to_dict()
    surrogate = MonitorSeries("bad\ud800", [])
    with pytest.raises(ValueError):
        surrogate.to_dict()
    with pytest.raises(ValueError):
        MonitorSeries.from_dict({"name": "x", "samples": [], "extra": 1})
    with pytest.raises(ValueError):
        MonitorSeries.from_dict(
            {
                "name": "x",
                "samples": [{"iteration": 0, "time": 0.0, "values": {}, "extra": 1}],
            }
        )


def test_monitor_at_requires_exact_iteration() -> None:
    series = MonitorSeries("solver", [MonitorSample(1, 0.0, {})])
    assert series.at(1).iteration == 1
    for bad in (True, 1.0, "1", -1):
        with pytest.raises(ValueError):
            series.at(bad)


def test_monitor_write_json_is_atomic_and_validates_path(tmp_path) -> None:
    destination = tmp_path / "monitor.json"
    destination.write_text("previous\n", encoding="utf-8")
    invalid = MonitorSeries("x", [MonitorSample(0, float("nan"), {})])
    with pytest.raises(ValueError):
        invalid.write_json(destination)
    assert destination.read_text(encoding="utf-8") == "previous\n"
    series = MonitorSeries("solver", [MonitorSample(0, 0.0, {"p": 1.0})])
    assert series.write_json(destination) == destination
    assert MonitorSeries.read_json(destination).samples[0].values == {"p": 1.0}
    with pytest.raises(TypeError):
        series.write_json(123)
    with pytest.raises(IsADirectoryError):
        series.write_json(tmp_path)
