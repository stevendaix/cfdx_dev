from dataclasses import FrozenInstanceError

import pytest

from cfdx import CFDXSession, SimulationState
from cfdx.application import (
    ApplicationStateChanged,
    EventBus,
    ExecutionChanged,
    SelectionState,
    build_application_state,
)


def test_application_state_is_a_read_only_snapshot(tmp_path) -> None:
    session = CFDXSession()
    session.case.name = "channel"
    session.edit("cfl", 2.0)

    state = build_application_state(
        session,
        project_path=tmp_path / "channel.cfdx.h5",
        dirty=True,
        selection=SelectionState("patch:inlet", "patch", "inlet"),
        capabilities=["solver.steady", "solver.steady"],
    )

    assert state.project.name == "channel"
    assert state.project.path.endswith("channel.cfdx.h5")
    assert state.project.dirty is True
    assert state.numerics_revision == session.numerics_revision
    assert state.capabilities == ("solver.steady",)
    assert state.selection.label == "inlet"
    assert state.case_tree == session.case_tree()
    with pytest.raises(FrozenInstanceError):
        state.project = state.project


def test_application_state_reads_execution_controller_without_owning_it() -> None:
    session = CFDXSession()

    class Controller:
        latest_metrics = "metrics"
        error = None

        class Series:
            samples = [1, 2]  # noqa: RUF012 - test double

        monitor_series = Series()

    state = build_application_state(session, controller=Controller())
    assert state.execution.latest_metrics == "metrics"
    assert state.execution.monitor_sample_count == 2
    assert state.simulation_state is SimulationState.CREATED


def test_event_bus_delivers_specific_and_general_state_events() -> None:
    session = CFDXSession()
    state = build_application_state(session)
    bus = EventBus()
    received = []
    bus.subscribe(ExecutionChanged, received.append)
    bus.subscribe(ApplicationStateChanged, received.append)

    event = ExecutionChanged(state)
    bus.publish(event)

    assert received == [event, event]
    bus.unsubscribe(ExecutionChanged, received.append)
    bus.publish(ExecutionChanged(state))
    assert received == [event, event, event]


def test_application_state_rejects_unclean_unbounded_and_tampered_snapshots() -> None:
    # Audit 2026-12-27: snapshot text accepted bidi/format characters and
    # unbounded lengths, hostile str/int/list subclasses crashed validation
    # with raw errors, huge counts/time leaked OverflowError or poisoned
    # formatting, and frozen nested snapshots tampered after construction
    # were accepted into ApplicationState verbatim.
    import os
    from types import SimpleNamespace

    from cfdx.application.state import (
        ApplicationState,
        ExecutionState,
        ProjectState,
    )

    class HostileStr(str):
        def strip(self, *args):
            raise RuntimeError("boom")

        def __hash__(self):
            raise RuntimeError("boom")

    class HostileInt(int):
        def __lt__(self, other):
            raise RuntimeError("boom")

    class HostileList(list):
        def __iter__(self):
            raise RuntimeError("boom")

    for build in (
        lambda: ProjectState("a\u202eb", None, False),
        lambda: ProjectState("x" * 100_000, None, False),
        lambda: ProjectState(HostileStr("case"), None, False),
        lambda: ProjectState("case", "/tmp/\u202e" + "x" * 100_000, False),
        lambda: SelectionState("\u202e" + "x" * 100_000, None, None),
        lambda: SelectionState(None, HostileStr("patch"), None),
        lambda: ExecutionState(HostileInt(1), 0.0, None, 0, None),
        lambda: ExecutionState(10**5000, 0.0, None, 0, None),
        lambda: ExecutionState(0, 10**5000, None, 0, None),
        lambda: ExecutionState(0, 0.0, None, 10**5000, None),
    ):
        with pytest.raises((TypeError, ValueError)):
            build()
    assert ExecutionState(0, -0.0, None, 0, None).time == 0.0
    assert str(ExecutionState(0, -0.0, None, 0, None).time) == "0.0"

    session = CFDXSession()
    good = build_application_state(session, capabilities=["b", "a", "a"])
    assert good.capabilities == ("a", "b")

    def make(**overrides):
        fields = {
            "project": good.project,
            "simulation_state": good.simulation_state,
            "case_revision": 0,
            "mesh_revision": 0,
            "physics_revision": 0,
            "numerics_revision": 0,
            "requires_restart": False,
            "execution": good.execution,
            "selection": good.selection,
            "capabilities": (),
            "diagnostics": (),
            "case_tree": good.case_tree,
            "workflow": good.workflow,
            "results": good.results,
        }
        fields.update(overrides)
        return ApplicationState(**fields)

    # Direct construction normalises capabilities like the builder.
    assert make(capabilities=("b", "a", "a")).capabilities == ("a", "b")

    tampered_project = ProjectState("case", None, False)
    object.__setattr__(tampered_project, "name", 123)
    tampered_execution = ExecutionState(0, 0.0, None, 0, None)
    object.__setattr__(tampered_execution, "iteration", -5)
    tampered_selection = SelectionState()
    object.__setattr__(tampered_selection, "label", "\u202e")
    tampered_node = good.case_tree[0]
    object.__setattr__(tampered_node, "label", "\u202e" + "x" * 100_000)
    tampered_step = good.workflow[0]
    object.__setattr__(tampered_step, "label", 123)
    try:
        for overrides in (
            {"case_revision": HostileInt(1)},
            {"case_revision": 10**5000},
            {"capabilities": HostileList(["a"])},
            {"capabilities": ["\u202e" + "x" * 100_000]},
            {"capabilities": tuple(f"c{i}" for i in range(100_000))},
            {"diagnostics": HostileList([1])},
            {"diagnostics": tuple(range(100_000))},
            {"case_tree": HostileList(good.case_tree)},
            {"workflow": HostileList(good.workflow)},
            {"project": tampered_project},
            {"execution": tampered_execution},
            {"selection": tampered_selection},
            {"case_tree": (tampered_node,) + good.case_tree[1:]},
            {"workflow": (tampered_step,) + good.workflow[1:]},
        ):
            with pytest.raises((TypeError, ValueError)):
                make(**overrides)
    finally:
        object.__setattr__(tampered_node, "label", "Geometry")
        object.__setattr__(tampered_step, "label", "SETUP")

    def hostile_capabilities():
        yield "a"
        raise RuntimeError("boom")

    class HostilePath(os.PathLike):
        def __fspath__(self):
            raise RuntimeError("boom")

    class LyingSamples(list):
        def __len__(self):
            return -5  # noqa: PLE0303 - hostile test double

    for kwargs in (
        {"capabilities": HostileList(["a"])},
        {"capabilities": hostile_capabilities()},
        {"capabilities": [f"c{i}" for i in range(100_000)]},
        {"diagnostics": hostile_capabilities()},
        {"diagnostics": list(range(100_000))},
        {"project_path": HostilePath()},
        {"project_path": "/tmp/\u202e" + "x" * 100_000},
        {"project_path": HostileStr("/tmp/x")},
        {"selection": tampered_selection},
        {
            "controller": SimpleNamespace(
                latest_metrics=None,
                error=None,
                monitor_series=SimpleNamespace(samples=LyingSamples([1, 2])),
            )
        },
    ):
        with pytest.raises((TypeError, ValueError)):
            build_application_state(session, **kwargs)

    session.case.name = "\u202e" + "x" * 100_000
    with pytest.raises((TypeError, ValueError)):
        build_application_state(session)
