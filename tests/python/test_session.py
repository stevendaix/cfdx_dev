from __future__ import annotations

import pytest

from cfdx import CFDXSession, ChangeImpact, SimulationState, TuiRenderer


def test_session_lifecycle_and_checkpoint() -> None:
    session = CFDXSession()
    assert session.state is SimulationState.CREATED

    session.validate()
    assert session.state is SimulationState.READY

    session.run()
    session.advance(iterations=3, dt=0.1)
    assert session.iteration == 3
    assert session.time == pytest.approx(0.3)

    session.pause()
    assert session.state is SimulationState.PAUSED
    checkpoint = session.checkpoint()
    assert checkpoint.iteration == 3
    assert checkpoint.time == pytest.approx(0.3)


def test_hot_and_restart_edits_are_explicit() -> None:
    session = CFDXSession()
    session.validate()

    assert session.edit("output.frequency", 10) is ChangeImpact.HOT
    assert not session.requires_restart

    assert (
        session.edit("pressure.solver", "gmres", ChangeImpact.REBUILD)
        is ChangeImpact.REBUILD
    )
    assert session.requires_restart

    session.acknowledge_restart()
    assert not session.requires_restart
    assert session.numerics_revision == 1


def test_invalid_running_edit_is_rejected() -> None:
    session = CFDXSession()
    session.validate()
    session.run()

    with pytest.raises(RuntimeError, match="case edits"):
        session.edit("solver", "new")


def test_case_tree_is_stable() -> None:
    session = CFDXSession()
    ids = [node.id for node in session.case_tree()]
    assert ids == [
        "geometry",
        "mesh",
        "physics",
        "materials",
        "boundaries",
        "numerics",
        "solver",
        "run",
        "monitors",
        "results",
        "reports",
    ]


def test_tui_is_headless_and_reflects_state() -> None:
    session = CFDXSession()
    session.validate()
    session.run()
    session.pause()
    session.edit("solver", "new", ChangeImpact.RESTART)

    rendered = TuiRenderer.render(session)
    assert "CFDX | Case: untitled" in rendered
    assert "State: PAUSED" in rendered
    assert "[RUN]" in rendered
    assert "restart/rebuild required" in rendered


def test_session_rejects_invalid_state_values() -> None:
    import math

    for kwargs in (
        {"iteration": -1},
        {"iteration": 1.5},
        {"iteration": True},
        {"time": -1.0},
        {"time": math.nan},
        {"time": math.inf},
        {"case_revision": -1},
        {"state": "READY"},
    ):
        with pytest.raises(ValueError):
            CFDXSession(**kwargs)  # type: ignore[arg-type]


def test_validate_does_not_interrupt_running_session() -> None:
    session = CFDXSession()
    session.validate()
    session.run()
    with pytest.raises(RuntimeError, match="cannot validate"):
        session.validate()
    assert session.state is SimulationState.RUNNING


def test_advance_rejects_invalid_values_without_mutating() -> None:
    import math

    session = CFDXSession()
    session.validate()
    session.run()
    session.advance(iterations=2, dt=0.5)
    for iterations, dt in (
        (2.5, 0.1),
        (True, 0.1),
        (-1, 0.1),
        (1, -0.1),
        (1, math.nan),
        (1, math.inf),
        (10**400, 1.0),
        (1, 10**400),
    ):
        with pytest.raises(ValueError):
            session.advance(iterations=iterations, dt=dt)  # type: ignore[arg-type]
        assert session.iteration == 2
        assert session.time == pytest.approx(1.0)


def test_edit_rejects_invalid_key_and_impact() -> None:
    session = CFDXSession()
    session.validate()
    for key, impact in ((123, ChangeImpact.HOT), ("", ChangeImpact.HOT), ("k", "HOT")):
        with pytest.raises(ValueError):
            session.edit(key, 1, impact)  # type: ignore[arg-type]
    assert session.case_revision == 0
    assert not session.requires_restart


def test_validate_hostile_execution_fails_closed_not_stuck() -> None:
    class HostileExecution:
        @property
        def mpi_ranks(self) -> int:
            raise RuntimeError("boom")

    session = CFDXSession()
    session.case.execution = HostileExecution()  # type: ignore[assignment]
    with pytest.raises(ValueError, match="mpi_ranks must be a positive integer"):
        session.validate()
    assert session.state is SimulationState.FAILED

    # Not stuck in VALIDATING: fixing the configuration lets validate run.
    from cfdx.case import ExecutionConfig

    session.case.execution = ExecutionConfig()
    session.validate()
    assert session.state is SimulationState.READY


def test_advance_rejects_hostile_float_without_mutating() -> None:
    class HostileFloat(float):
        def __float__(self) -> float:
            raise RuntimeError("boom")

    session = CFDXSession()
    session.validate()
    session.run()
    with pytest.raises(ValueError, match="dt"):
        session.advance(iterations=1, dt=HostileFloat(0.5))
    assert session.iteration == 0
    assert session.time == 0.0
