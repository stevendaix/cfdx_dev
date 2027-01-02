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


def test_session_rejects_unclean_unbounded_and_hostile_inputs() -> None:
    from cfdx.dat_io import DatField
    from cfdx.session import CaseNode, Checkpoint

    class HostileStr(str):
        def strip(self, *args: object, **kwargs: object) -> str:
            raise RuntimeError("boom")

    class HostileDict(dict):
        def items(self):  # type: ignore[override]
            raise RuntimeError("boom")

    class HostileList(list):
        def __iter__(self):  # type: ignore[override]
            raise RuntimeError("boom")

    # Displayed/routed text follows the neighbouring clean-text contract:
    # exact str, no bidi/format characters, bounded length.
    for make in (
        lambda: CaseNode("a\u202eb", "Label", "kind"),
        lambda: CaseNode("x" * 100_000, "Label", "kind"),
        lambda: CaseNode(HostileStr("node"), "Label", "kind"),  # type: ignore[arg-type]
        lambda: CFDXSession().edit("a\u202eb", 1),
        lambda: CFDXSession().edit("x" * 100_000, 1),
        lambda: CFDXSession().edit(HostileStr("key"), 1),  # type: ignore[arg-type]
    ):
        with pytest.raises(ValueError):
            make()

    # Counts use the int64 bound checkpoint serialization and every
    # already enforces; an unbounded count poisons int->str formatting.
    for make in (
        lambda: CFDXSession(iteration=10**5000),
        lambda: Checkpoint(10**5000, 0, 0, 0, 0, 0.0),
        lambda: CFDXSession(field_cell_ids=(10**5000,)),
        lambda: CFDXSession(fields=HostileDict()),  # type: ignore[arg-type]
        lambda: CFDXSession(field_cell_ids=HostileList([1])),  # type: ignore[arg-type]
        lambda: CFDXSession(
            fields={f"f{i}": DatField(f"f{i}", 1, [0.0]) for i in range(5000)}
        ),
    ):
        with pytest.raises(ValueError):
            make()

    assert repr(CFDXSession(time=-0.0).time) == "0.0"

    # Increments must not cross the bound after mutating.
    session = CFDXSession(case_revision=2**63 - 1)
    with pytest.raises(ValueError):
        session.edit("solver", "gmres")
    assert session.case.numerics == {}
    assert session.case_revision == 2**63 - 1

    session = CFDXSession(numerics_revision=2**63 - 1)
    session.mark_restart_required()
    with pytest.raises(ValueError):
        session.acknowledge_restart()
    assert session.requires_restart is True

    session = CFDXSession(iteration=2**63 - 1)
    session.validate()
    session.run()
    with pytest.raises(ValueError):
        session.advance(iterations=1, dt=0.0)
    assert session.iteration == 2**63 - 1

    # A hostile numerics mapping must not mutate before failing.
    class HostileNumerics(dict):
        def __setitem__(self, key: object, value: object) -> None:
            super().__setitem__(key, value)  # type: ignore[arg-type]
            raise RuntimeError("boom")

    session = CFDXSession()
    session.case.numerics = HostileNumerics()  # type: ignore[assignment]
    with pytest.raises(ValueError):
        session.edit("solver", "gmres")
    assert dict(session.case.numerics) == {}
    assert session.case_revision == 0

    # A tampered restart flag is not published as a truthy string.
    session = CFDXSession()
    session._requires_restart = "false"  # type: ignore[assignment]
    with pytest.raises(ValueError):
        _ = session.requires_restart


def test_session_fields_are_revalidated_copied_and_cell_consistent() -> None:
    import math

    from cfdx.dat_io import DatField

    # A field mutated after its own construction must not enter the
    # session as poison (DatRestart already rebuilds its fields).
    mutated = DatField("p", 1, [1.0, 2.0])
    object.__setattr__(mutated, "dimension", -1)
    mutated.values[:] = [math.nan]
    with pytest.raises(ValueError):
        CFDXSession(fields={"p": mutated})

    truncated = DatField("p", 1, [1.0, 2.0])
    object.__setattr__(truncated, "values", (1.0, 2.0))
    with pytest.raises(ValueError):
        CFDXSession(fields={"p": truncated})

    # The session owns its fields: later caller mutation cannot poison it.
    field = DatField("p", 1, [1.0, 2.0])
    session = CFDXSession(fields={"p": field}, field_cell_ids=(10, 11))
    field.values.append(math.inf)
    assert session.fields["p"] is not field
    assert session.fields["p"].values == [1.0, 2.0]

    # Fields share one cell ordering: cell counts must agree with each
    # other and with field_cell_ids when present.
    for kwargs in (
        {
            "fields": {
                "p": DatField("p", 1, [1.0, 2.0]),
                "U": DatField("U", 3, [1.0, 2.0, 3.0]),
            }
        },
        {
            "fields": {"p": DatField("p", 1, [1.0, 2.0])},
            "field_cell_ids": (10, 11, 12),
        },
        {"fields": {"p": DatField("p", 1, [1.0])}, "field_cell_ids": ()},
        {"field_cell_ids": (10, 11)},
    ):
        with pytest.raises(ValueError):
            CFDXSession(**kwargs)  # type: ignore[arg-type]

    # Consistent vector/scalar fields with matching ids are accepted.
    session = CFDXSession(
        fields={
            "p": DatField("p", 1, [1.0, 2.0]),
            "U": DatField("U", 3, [1.0, 2.0, 3.0, 4.0, 5.0, 6.0]),
        },
        field_cell_ids=(10, 11),
    )
    assert session.field_cell_ids == (10, 11)
