"""Regression tests for application commands / workflow / state validation.

Audit 2026-12-24: a HOT property edit required a restart because the setup
layer and the session layer declare two different ``ChangeImpact`` enums and
the command compared them by identity; property/probe edits mutated the case
while the session was running (then raised, or not at all); workflow
diagnostics were last-wins so a warning masked an error, info painted a node
warning, a FAILED session rendered the Run node complete; and the state
snapshot accepted coercible garbage (``dirty="false"``, a capability string
split into characters, incoherent validation flags).
"""

from __future__ import annotations

from types import SimpleNamespace

import pytest
from cfdx.application.commands import (
    ConfigureProbes,
    RunSolver,
    SetNumericalOption,
    SetProperty,
    ValidateCase,
)
from cfdx.application.state import (
    ApplicationState,
    ExecutionState,
    ProjectState,
    SelectionState,
    build_application_state,
)
from cfdx.application.workflow import (
    WorkflowStatus,
    WorkflowStepState,
    build_workflow_state,
    diagnostic_node_id,
    workflow_children,
)
from cfdx.probe import Probe, ProbeCatalog
from cfdx.session import CFDXSession, ChangeImpact, SimulationState
from cfdx.setup_model import ChangeImpact as SetupChangeImpact


def _ctx(session=None, controller=None):
    return SimpleNamespace(session=session or CFDXSession(), controller=controller)


def _diag(**kwargs):
    diag = SimpleNamespace(node_id=None, path="", message="m", severity="warning")
    diag.__dict__.update(kwargs)
    return diag


def _by_id(steps):
    return {step.id: step for step in steps}


# --- commands -------------------------------------------------------------


def test_hot_property_edit_does_not_require_restart() -> None:
    session = CFDXSession()
    SetProperty("numerics.cfl", 2.0).execute(_ctx(session))
    assert session.case.numerics["cfl"] == 2.0
    assert session.requires_restart is False
    SetProperty("execution.solver", "/bin/solver").execute(_ctx(session))
    assert session.requires_restart is True


def test_numerical_option_accepts_both_impact_enums() -> None:
    session = CFDXSession()
    SetNumericalOption("cfl", 1.0, SetupChangeImpact.HOT).execute(_ctx(session))
    assert session.requires_restart is False
    SetNumericalOption("cfl", 1.0, SetupChangeImpact.REQUIRES_REBUILD).execute(
        _ctx(session)
    )
    assert session.requires_restart is True
    command = SetNumericalOption("cfl", 1.0, ChangeImpact.RESTART)
    assert command.impact is ChangeImpact.RESTART


@pytest.mark.parametrize("impact", ["HOT", None, 0, ["HOT"]])
def test_numerical_option_rejects_non_enum_impact(impact) -> None:
    with pytest.raises(TypeError):
        SetNumericalOption("cfl", 1.0, impact)


@pytest.mark.parametrize("key", [123, None, "", "  ", "a\0b", "\ud800", " cfl", ["x"]])
def test_commands_reject_malformed_keys(key) -> None:
    with pytest.raises(ValueError):
        SetNumericalOption(key, 1.0)
    with pytest.raises(ValueError):
        SetProperty(key, 1.0)


@pytest.mark.parametrize("state", [SimulationState.RUNNING, SimulationState.VALIDATING])
def test_property_and_probe_edits_blocked_while_active_without_mutation(state) -> None:
    session = CFDXSession()
    session.state = state
    with pytest.raises(RuntimeError):
        SetProperty("execution.solver", "/bin/x").execute(_ctx(session))
    assert session.case.execution.solver is None
    assert session.case_revision == 0
    catalog = ProbeCatalog()
    catalog.add(Probe("p1", 0.0, 0.0, 0.0))
    with pytest.raises(RuntimeError):
        ConfigureProbes(catalog).execute(_ctx(session))
    assert session.case.probes == []
    assert session.case_revision == 0


def test_configure_probes_requires_a_real_catalog_of_probes() -> None:
    with pytest.raises(TypeError):
        ConfigureProbes(None)
    with pytest.raises(TypeError):
        ConfigureProbes(SimpleNamespace(validate=lambda: None, probes=[]))
    catalog = ProbeCatalog()
    catalog.probes = ["not-a-probe"]
    session = CFDXSession()
    with pytest.raises(TypeError):
        ConfigureProbes(catalog).execute(_ctx(session))
    assert session.case.probes == []
    assert session.case_revision == 0


def test_controller_commands_reject_garbage_controllers() -> None:
    with pytest.raises(TypeError):
        RunSolver().execute(_ctx(controller=object()))
    with pytest.raises(TypeError):
        RunSolver().execute(_ctx(controller=SimpleNamespace(start=3)))
    with pytest.raises(TypeError):
        RunSolver().execute(None)
    context = SimpleNamespace(
        session=CFDXSession(), controller=None, ensure_controller=lambda: None
    )
    with pytest.raises(TypeError):
        RunSolver().execute(context)
    with pytest.raises(RuntimeError):
        RunSolver().execute(_ctx())


def test_validate_case_clears_stale_report_on_failure() -> None:
    with pytest.raises(TypeError):
        ValidateCase("not callable")
    command = ValidateCase(lambda case, mesh: "report")
    command.execute(_ctx())
    assert command.report == "report"

    def boom(case, mesh):
        raise RuntimeError("boom")

    command.validator = boom
    with pytest.raises(RuntimeError):
        command.execute(_ctx())
    assert command.report is None


def test_commands_reject_context_without_session() -> None:
    with pytest.raises(TypeError):
        SetNumericalOption("cfl", 1.0).execute(SimpleNamespace(controller=None))
    with pytest.raises(TypeError):
        SetProperty("numerics.cfl", 1.0).execute(None)


# --- workflow -------------------------------------------------------------


def test_workflow_keeps_most_severe_diagnostic_per_node() -> None:
    steps = build_workflow_state(
        CFDXSession(),
        diagnostics=[
            _diag(path="mesh.x", severity="error", message="bad"),
            _diag(path="mesh.y", severity="warning", message="meh"),
        ],
    )
    by_id = _by_id(steps)
    assert by_id["mesh"].status is WorkflowStatus.ERROR
    assert by_id["mesh"].message == "bad"
    assert by_id["workflow.setup"].status is WorkflowStatus.ERROR


def test_workflow_info_diagnostic_does_not_paint_warning() -> None:
    steps = build_workflow_state(
        CFDXSession(), diagnostics=[_diag(path="mesh.x", severity="info")]
    )
    assert _by_id(steps)["mesh"].status is WorkflowStatus.NOT_CONFIGURED


@pytest.mark.parametrize("severity", [b"error", "fatal", 3])
def test_workflow_rejects_unknown_severity(severity) -> None:
    with pytest.raises(ValueError):
        build_workflow_state(
            CFDXSession(), diagnostics=[_diag(path="mesh.x", severity=severity)]
        )


def test_workflow_accepts_mapping_diagnostics_and_group_targets() -> None:
    steps = build_workflow_state(
        CFDXSession(),
        diagnostics=[
            {"path": "mesh.x", "severity": "error", "message": "e"},
            _diag(node_id="workflow.results", severity="warning", message="w"),
        ],
    )
    by_id = _by_id(steps)
    assert by_id["mesh"].status is WorkflowStatus.ERROR
    assert by_id["workflow.results"].status is WorkflowStatus.WARNING
    assert by_id["workflow.results"].message == "w"


@pytest.mark.parametrize("node_id", ["bogus", 123, " mesh", "MESH"])
def test_workflow_rejects_unknown_node_id(node_id) -> None:
    with pytest.raises((TypeError, ValueError)):
        build_workflow_state(
            CFDXSession(), diagnostics=[_diag(node_id=node_id, severity="error")]
        )


@pytest.mark.parametrize("diagnostics", [None, "mesh error", {"path": "mesh"}])
def test_workflow_rejects_non_iterable_diagnostics(diagnostics) -> None:
    with pytest.raises(TypeError):
        build_workflow_state(CFDXSession(), diagnostics=diagnostics)


def test_diagnostic_node_id_typing_and_roots() -> None:
    assert diagnostic_node_id("execution.mpi_ranks") == "solver"
    assert diagnostic_node_id("name") == "geometry"
    assert diagnostic_node_id("fields.U") == "fields"
    assert diagnostic_node_id("unknown.x") is None
    with pytest.raises(TypeError):
        diagnostic_node_id(123)


@pytest.mark.parametrize(
    ("state", "expected"),
    [
        (SimulationState.CREATED, WorkflowStatus.NOT_CONFIGURED),
        (SimulationState.VALIDATING, WorkflowStatus.NOT_CONFIGURED),
        (SimulationState.READY, WorkflowStatus.NOT_CONFIGURED),
        (SimulationState.RUNNING, WorkflowStatus.COMPLETE),
        (SimulationState.CONVERGED, WorkflowStatus.COMPLETE),
        (SimulationState.FAILED, WorkflowStatus.ERROR),
    ],
)
def test_workflow_run_status_follows_session_state(state, expected) -> None:
    session = CFDXSession()
    session.state = state
    assert _by_id(build_workflow_state(session))["run"].status is expected


def test_workflow_configured_nodes_need_real_configuration() -> None:
    session = CFDXSession()
    session.case.execution.mesh = "mesh.cfdx.h5"
    session.case.execution.solver = "   "
    by_id = _by_id(build_workflow_state(session))
    assert by_id["mesh"].status is WorkflowStatus.COMPLETE
    assert by_id["solver"].status is WorkflowStatus.NOT_CONFIGURED
    session.case.physics = "false"
    with pytest.raises(TypeError):
        build_workflow_state(session)
    session.case.physics = {}
    session.case.execution.solver = 123
    with pytest.raises(TypeError):
        build_workflow_state(session)


def test_workflow_step_and_children_validation() -> None:
    with pytest.raises(TypeError):
        WorkflowStepState("mesh", "Mesh", "mesh", "complete")
    with pytest.raises(ValueError):
        WorkflowStepState(1, "Mesh", "mesh", WorkflowStatus.COMPLETE)
    steps = build_workflow_state(CFDXSession())
    with pytest.raises(TypeError):
        workflow_children("abc", None)
    with pytest.raises(ValueError):
        workflow_children(steps, 123)
    assert workflow_children(steps, "workflow.setup")


# --- state ----------------------------------------------------------------


def test_state_builder_rejects_coercible_garbage() -> None:
    session = CFDXSession()
    with pytest.raises(TypeError):
        build_application_state(session, dirty="false")
    with pytest.raises(TypeError):
        build_application_state(session, project_path=123)
    with pytest.raises(ValueError):
        build_application_state(session, project_path="")
    with pytest.raises(TypeError):
        build_application_state(session, capabilities="solver.steady")
    with pytest.raises((TypeError, ValueError)):
        build_application_state(session, capabilities=[123, "a"])
    with pytest.raises(TypeError):
        build_application_state(session, diagnostics="oops")
    with pytest.raises(TypeError):
        build_application_state(session, selection=object())
    with pytest.raises(TypeError):
        build_application_state(session, selection=0)
    with pytest.raises(TypeError):
        build_application_state(session, results="x")
    with pytest.raises(TypeError):
        build_application_state(None)
    with pytest.raises(ValueError):
        build_application_state(session, validation_current=True)


def test_state_builder_monitor_samples_must_be_a_sequence() -> None:
    session = CFDXSession()
    for samples in ("abc", 123, {"a": 1}, None):
        controller = SimpleNamespace(
            latest_metrics=None,
            error=None,
            monitor_series=SimpleNamespace(samples=samples),
        )
        with pytest.raises(TypeError):
            build_application_state(session, controller=controller)
    controller = SimpleNamespace(
        latest_metrics=None,
        error=None,
        monitor_series=SimpleNamespace(samples=[1, 2]),
    )
    state = build_application_state(session, controller=controller)
    assert state.execution.monitor_sample_count == 2


def test_snapshot_dataclasses_validate_their_fields() -> None:
    with pytest.raises((TypeError, ValueError)):
        ProjectState(1, None, False)
    with pytest.raises(TypeError):
        ProjectState("case", None, "false")
    with pytest.raises(ValueError):
        SelectionState(1, None, None)
    with pytest.raises(ValueError):
        ExecutionState(-1, 0.0, None, 0, None)
    with pytest.raises(ValueError):
        ExecutionState(0, float("nan"), None, 0, None)
    with pytest.raises(ValueError):
        ExecutionState(0, 0.0, None, -3, None)


def test_snapshot_rejects_garbage_session_fields() -> None:
    session = CFDXSession()
    session.case_revision = -5
    with pytest.raises(ValueError):
        build_application_state(session)
    session.case_revision = 0
    session.state = "RUNNING"
    with pytest.raises(TypeError):
        build_application_state(session)
    session.state = SimulationState.CREATED
    session.case.name = 123
    with pytest.raises(ValueError):
        build_application_state(session)


def test_application_state_direct_construction_is_validated() -> None:
    session = CFDXSession()
    good = build_application_state(session, capabilities=["b", "a", "a"])
    assert good.capabilities == ("a", "b")
    assert isinstance(good, ApplicationState)
    with pytest.raises(TypeError):
        ApplicationState(
            project="x",
            simulation_state=SimulationState.CREATED,
            case_revision=0,
            mesh_revision=0,
            physics_revision=0,
            numerics_revision=0,
            requires_restart=False,
            execution=good.execution,
            selection=good.selection,
            capabilities=(),
            diagnostics=(),
            case_tree=good.case_tree,
            workflow=good.workflow,
            results=good.results,
        )


def test_commands_reject_unclean_keys_and_corrupt_session_without_mutation() -> None:
    # Audit 2026-12-27: a bidi/format key was stored verbatim in the case
    # numerics, a 100k key and a hostile str subclass crashed or passed
    # validation, and SetProperty/ConfigureProbes mutated the case before
    # discovering a corrupt case_revision (or accepted a corrupt state /
    # non-Case case), so a raised command still left the edit applied.
    class HostileKey(str):
        def strip(self, *args):
            raise RuntimeError("boom")

    for key in (
        "a b",
        "a\u202eb",
        "a\u2028b",
        "a\u0085b",
        "x" * 100_000,
        HostileKey("cfl"),
    ):
        with pytest.raises(ValueError):
            SetNumericalOption(key, 1.0)
        with pytest.raises(ValueError):
            SetProperty(key, 1.0)

    class HostileRevision(int):
        def __add__(self, other):
            raise RuntimeError("boom")

    for revision in ("x", -5, True, HostileRevision(0), 2**64 - 1):
        session = CFDXSession()
        session.case_revision = revision
        with pytest.raises((TypeError, ValueError)):
            SetProperty("numerics.cfl", 2.0).execute(_ctx(session))
        assert "cfl" not in session.case.numerics
        catalog = ProbeCatalog()
        catalog.add(Probe("p1", 0.0, 0.0, 0.0))
        with pytest.raises((TypeError, ValueError)):
            ConfigureProbes(catalog).execute(_ctx(session))
        assert session.case.probes == []

    for state in (None, 123, "RUNNING"):
        session = CFDXSession()
        session.state = state
        with pytest.raises((TypeError, ValueError)):
            SetProperty("numerics.cfl", 2.0).execute(_ctx(session))
        assert "cfl" not in session.case.numerics

    session = CFDXSession()
    session.case = SimpleNamespace(probes=[])
    catalog = ProbeCatalog()
    catalog.add(Probe("p1", 0.0, 0.0, 0.0))
    with pytest.raises(TypeError):
        ConfigureProbes(catalog).execute(_ctx(session))
    assert session.case.probes == []
    assert session.case_revision == 0

    class HostileCatalog(ProbeCatalog):
        def validate(self) -> None:
            raise RuntimeError("boom")

    command = ConfigureProbes(ProbeCatalog())
    object.__setattr__(command, "catalog", object.__new__(HostileCatalog))
    with pytest.raises(TypeError):
        command.execute(_ctx())

    class HostileList(list):
        def __iter__(self):
            raise RuntimeError("boom")

    catalog = ProbeCatalog()
    catalog.probes = HostileList([Probe("p1", 0.0, 0.0, 0.0)])
    session = CFDXSession()
    ConfigureProbes(catalog).execute(_ctx(session))
    assert [probe.name for probe in session.case.probes] == ["p1"]

    class HostileContext:
        @property
        def session(self):
            raise RuntimeError("boom")

        @property
        def controller(self):
            raise RuntimeError("boom")

    with pytest.raises(TypeError):
        SetProperty("numerics.cfl", 1.0).execute(HostileContext())
    with pytest.raises(TypeError):
        RunSolver().execute(HostileContext())

    class HostileController:
        @property
        def start(self):
            raise RuntimeError("boom")

    with pytest.raises(TypeError):
        RunSolver().execute(_ctx(controller=HostileController()))

    big_type = type("X" * 100_000, (), {})
    with pytest.raises(TypeError) as excinfo:
        SetNumericalOption("cfl", 1.0, big_type())
    assert len(str(excinfo.value)) < 200
