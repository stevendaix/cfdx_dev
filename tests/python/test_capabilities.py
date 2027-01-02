"""Behavior tests for the capability registry and solver state views.

Covers gap G3 of docs/gui/PHASE0_AUDIT.md (no silently disabled action) and
the P0 solver-state review requirement (RUNNING is never convergence).
"""

import importlib.util

import pytest
from cfdx.capabilities import (
    CAPABILITIES,
    PREREQUISITES,
    Capability,
    CapabilityContext,
    CapabilityStatus,
    evaluate_capability,
    get_capability,
)
from cfdx.gui import create_application
from cfdx.solver_states import (
    convergence_status_view,
    session_state_view,
    unknown_state_view,
)
from cfdx.workbench import CFDXWorkbenchWindow

from cfdx import CFDXSession


def test_capability_ids_are_stable_and_unique() -> None:
    ids = list(CAPABILITIES)
    assert len(ids) == len(set(ids))
    assert "workbench.action.contour" in CAPABILITIES
    for capability in CAPABILITIES.values():
        assert capability.id
        assert capability.label
        assert capability.lot >= 1


def test_contour_reports_missing_prerequisites_in_clear_text() -> None:
    status = evaluate_capability("workbench.action.contour", CapabilityContext())
    assert not status.available
    expected = "requires a 3D renderer and a mesh or result loaded in the 3D viewport"
    assert status.reason == expected
    assert status.tip.startswith("Requires:")


def test_contour_available_once_renderer_and_dataset_are_ready() -> None:
    context = CapabilityContext(renderer_ready=True, dataset_loaded=True)
    status = evaluate_capability("workbench.action.contour", context)
    assert status.available
    assert status.missing == ()
    assert status.tip == ""


def test_run_unavailable_while_simulation_is_active() -> None:
    context = CapabilityContext(simulation_active=True)
    status = evaluate_capability("workbench.action.run", context)
    assert not status.available
    assert "no simulation currently running" in status.reason
    assert evaluate_capability("workbench.action.run", CapabilityContext()).available


def test_stop_requires_an_active_simulation() -> None:
    idle = CapabilityContext()
    assert not evaluate_capability("workbench.action.stop", idle).available
    active = CapabilityContext(simulation_active=True)
    assert evaluate_capability("workbench.action.stop", active).available
    assert not evaluate_capability("workbench.action.run", active).available


def test_undo_and_redo_report_their_history_prerequisites() -> None:
    empty = CapabilityContext()
    undo = evaluate_capability("workbench.action.undo", empty)
    redo = evaluate_capability("workbench.action.redo", empty)
    assert not undo.available
    assert not redo.available
    assert undo.tip == "Requires: an edit to undo"
    assert redo.tip == "Requires: an edit to redo"
    ready = CapabilityContext(undo_available=True, redo_available=True)
    assert evaluate_capability("workbench.action.undo", ready).available
    assert evaluate_capability("workbench.action.redo", ready).available


def test_unknown_capability_is_rejected_explicitly() -> None:
    import pytest

    assert get_capability("workbench.action.nope") is None
    with pytest.raises(KeyError, match="unknown capability"):
        evaluate_capability("workbench.action.nope", CapabilityContext())


def test_solver_states_are_never_conflated() -> None:
    keys = ("RUNNING", "CONVERGED", "STAGNATED", "DIVERGED", "STOPPED")
    markers = [convergence_status_view(key).marker for key in keys]
    assert len(set(markers)) == len(markers)

    running = session_state_view("RUNNING")
    assert not running.converged
    assert not running.terminal
    assert "convergence not established" in running.label
    assert session_state_view("CONVERGED").converged
    for key in ("STAGNATED", "DIVERGED", "MAX_ITERATIONS"):
        view = convergence_status_view(key)
        assert view.terminal
        assert not view.converged
        assert view.token in {"status.warning", "status.error"}


def test_unknown_solver_values_are_surfaced_verbatim() -> None:
    view = convergence_status_view("SOMETHING_NEW")
    assert view.key == "SOMETHING_NEW"
    assert view.label == "SOMETHING_NEW"
    assert view.marker == "?"
    assert not view.converged
    assert unknown_state_view(None).key == "None"
    # Unhashable/malformed solver values surface as unknown, never crash
    # and never claim convergence.
    for value in (["RUNNING"], {}, "A\nB\x00C", "\ud800", "", "X" * 100000):
        view = session_state_view(value)
        assert view.marker == "?"
        assert not view.converged
        assert len(view.label) <= 256
    assert not unknown_state_view("CONVERGED").converged


def test_solver_state_view_invariants_and_immutable_catalogs() -> None:
    import pytest
    from cfdx.solver_states import (
        CONVERGENCE_STATUS_VIEWS,
        SESSION_STATE_VIEWS,
        SolverStateView,
    )

    for kwargs in (
        {"key": "RUNNING", "converged": True, "terminal": True},
        {"key": "CONVERGED", "converged": True},
        {"key": "X", "converged": "false"},
        {"key": 1},
        {"key": "X\nY"},
    ):
        fields = {"key": "X", "label": "x", "marker": "?", "token": "status.warning"}
        fields.update(kwargs)
        with pytest.raises((TypeError, ValueError)):
            SolverStateView(**fields)  # type: ignore[arg-type]
    with pytest.raises(TypeError):
        SESSION_STATE_VIEWS["RUNNING"] = SESSION_STATE_VIEWS["CONVERGED"]  # type: ignore[index]
    with pytest.raises(TypeError):
        del CONVERGENCE_STATUS_VIEWS["RUNNING"]  # type: ignore[attr-defined]


@pytest.mark.skipif(
    importlib.util.find_spec("PySide6") is None, reason="PySide6 optional"
)
def test_disabled_actions_explain_their_prerequisites() -> None:
    app = create_application(["cfdx-capabilities-test"])
    session = CFDXSession()
    window = CFDXWorkbenchWindow(session)
    for name in ("contour_action", "slice_action", "glyph_action"):
        action = getattr(window, name)
        assert not action.isEnabled()
        assert action.statusTip().startswith("Requires:")
        assert "mesh or result" in action.statusTip()

    assert window.run_action.isEnabled()
    assert not window.stop_action.isEnabled()
    assert "Requires:" in window.stop_action.statusTip()

    window._show_command_palette()
    window.command_palette_query.setText("Contour")
    assert window.command_palette_results.count() == 1
    item_text = window.command_palette_results.item(0).text()
    assert item_text.startswith("Contour —")
    assert "Requires:" in item_text
    window.command_palette_dialog.close()

    window.workspace_actions["analyze"].trigger()
    assert window._workspace == "analyze"
    # Restore the default workspace before closing: closeEvent persists the
    # workspace and dock layout through QSettings, and later test modules
    # assert the fresh-launch layout of a brand new window.
    window.workspace_actions["setup"].trigger()
    window.close()
    app.quit()


def test_registry_covers_every_workbench_command() -> None:
    assert set(CAPABILITIES) == {
        "workbench.action.contour",
        "workbench.action.slice",
        "workbench.action.glyph",
        "workbench.action.clip",
        "workbench.action.threshold",
        "workbench.action.run",
        "workbench.action.check",
        "workbench.action.save",
        "workbench.action.stop",
        "workbench.action.undo",
        "workbench.action.redo",
        "workbench.action.new_project",
        "workbench.action.open",
        "workbench.action.open_mesh",
        "workbench.action.open_dat_result",
        "workbench.action.open_dat_checkpoint",
        "workbench.workspace.overview",
        "workbench.workspace.setup",
        "workbench.workspace.mesh",
        "workbench.workspace.run",
        "workbench.workspace.analyze",
        "workbench.workspace.validate",
    }


def test_file_and_workspace_commands_are_always_available() -> None:
    context = CapabilityContext()
    for capability_id in (
        "workbench.action.new_project",
        "workbench.action.open",
        "workbench.action.open_mesh",
        "workbench.action.open_dat_result",
        "workbench.action.open_dat_checkpoint",
        "workbench.workspace.setup",
        "workbench.workspace.mesh",
        "workbench.workspace.run",
        "workbench.workspace.analyze",
        "workbench.workspace.validate",
    ):
        status = evaluate_capability(capability_id, context)
        assert status.available
        assert status.tip == ""


def test_session_replacing_and_restart_actions_require_idle() -> None:
    # New/Open replace the session, which the application refuses while a
    # solver is active, and Open DAT Checkpoint arms a restart (the legacy
    # GUI disables it while running too): offering them enabled only leads
    # to a file dialog, a discard prompt whose Save bypasses the disabled
    # Save action, then a refusal.  Open Mesh / Open DAT Result stay
    # available: they only inspect data while the solver runs.
    active = CapabilityContext(simulation_active=True)
    for capability_id in (
        "workbench.action.new_project",
        "workbench.action.open",
        "workbench.action.open_dat_checkpoint",
    ):
        status = evaluate_capability(capability_id, active)
        assert not status.available
        assert "no simulation currently running" in status.reason
        assert evaluate_capability(capability_id, CapabilityContext()).available
    for capability_id in (
        "workbench.action.open_mesh",
        "workbench.action.open_dat_result",
    ):
        assert evaluate_capability(capability_id, active).available


def test_capability_labels_are_unique() -> None:
    labels = [capability.label for capability in CAPABILITIES.values()]
    assert len(labels) == len(set(labels))


@pytest.mark.skipif(
    importlib.util.find_spec("PySide6") is None, reason="PySide6 optional"
)
def test_palette_lists_the_registry_and_only_the_registry() -> None:
    from PySide6.QtGui import QAction

    app = create_application(["cfdx-palette-test"])
    window = CFDXWorkbenchWindow(CFDXSession())
    assert set(window._capability_actions) == set(CAPABILITIES)
    # Unnamed QActions belong to Qt itself (QDockWidget view toggles,
    # QToolBar builtin actions) and the command palette never lists them:
    # every named action must be either a registered capability or the
    # palette search action.
    named_actions = {
        action.objectName()
        for action in window.findChildren(QAction)
        if action.objectName() and not action.objectName().startswith("_q_")
    }
    assert named_actions - set(CAPABILITIES) == {
        "workbench.action.search",
        "workbench.action.export_native_boundary_case",
        "workbench.appearance.black",
        "workbench.appearance.graphite",
        "workbench.appearance.light",
        "workbench.appearance.reset_layout",
    }

    window._show_command_palette()
    results = window.command_palette_results
    labels = [results.item(i).text().split(" — ")[0] for i in range(results.count())]
    expected_labels = {capability.label for capability in CAPABILITIES.values()}
    command_labels = labels[: len(CAPABILITIES)]
    assert set(command_labels) == expected_labels
    assert command_labels == sorted(command_labels, key=str.casefold)
    appearance_labels = {
        f"Appearance: {action.text()}" for action in window.theme_actions.values()
    }
    assert set(labels) == expected_labels | appearance_labels | {"Reset panel layout"}

    contour_text = results.item(labels.index("Contour")).text()
    assert "Requires:" in contour_text

    window.command_palette_query.setText("Mesh workspace")
    assert results.count() == 1
    window.command_palette_query.returnPressed.emit()
    assert window._workspace == "mesh"
    # Restore the default workspace before closing (see
    # test_disabled_actions_explain_their_prerequisites).
    window.workspace_actions["setup"].trigger()
    window.command_palette_dialog.close()
    window.close()
    app.quit()


def test_capability_registry_rejects_malformed_values() -> None:
    with pytest.raises(ValueError):
        CapabilityContext(renderer_ready="yes")  # type: ignore[arg-type]
    with pytest.raises(ValueError):
        evaluate_capability("workbench.action.run", None)  # type: ignore[arg-type]
    assert get_capability(["workbench.action.run"]) is None  # type: ignore[arg-type]
    run = CAPABILITIES["workbench.action.run"]
    with pytest.raises(ValueError):
        CapabilityStatus(run, True, (PREREQUISITES["idle"],))
    with pytest.raises(ValueError):
        CapabilityStatus(run, False, ())
    with pytest.raises(ValueError):
        Capability("bad id", "Bad", 1, ())
    with pytest.raises(ValueError):
        Capability("workbench.action.bad", "Bad", 0, ())
    with pytest.raises(TypeError):
        CAPABILITIES["workbench.action.run"] = run  # type: ignore[index]


def test_capability_prerequisites_must_be_the_registered_ones() -> None:
    from cfdx.capabilities import Prerequisite

    # A known key with a rewritten description would make the clear-text
    # tip lie about what the action actually requires.
    fake = Prerequisite("renderer", "nothing at all, go ahead")
    with pytest.raises(ValueError, match="registered prerequisites"):
        Capability("workbench.action.fake", "Fake", 1, (fake,))
    with pytest.raises(ValueError, match="unknown capability prerequisite"):
        Capability(
            "workbench.action.fake",
            "Fake",
            1,
            (Prerequisite("nope", "a made-up requirement"),),
        )
    run = CAPABILITIES["workbench.action.run"]
    idle = PREREQUISITES["idle"]
    with pytest.raises(ValueError, match="must not repeat"):
        CapabilityStatus(run, False, (idle, idle))


def test_capability_text_rejects_format_characters_and_overflow() -> None:
    # Bidi overrides / zero-width characters spoof labels and ids while
    # plain control characters were already rejected.
    with pytest.raises(ValueError):
        Capability("workbench.action.fake", "Run\u202egnp", 1, ())
    with pytest.raises(ValueError):
        Capability("workbench.action.fake\u200b", "Fake", 1, ())
    with pytest.raises(ValueError):
        Capability("workbench.action.fake", "L" * 100_000, 1, ())


def test_capability_lookup_survives_hostile_str_subclass() -> None:
    class Evil(str):
        def __hash__(self) -> int:
            raise RuntimeError("boom")

    assert get_capability(Evil("workbench.action.run")) is None  # type: ignore[arg-type]
    with pytest.raises(KeyError, match="unknown capability"):
        evaluate_capability(Evil("workbench.action.run"), CapabilityContext())  # type: ignore[arg-type]
    with pytest.raises(KeyError) as excinfo:
        evaluate_capability("x\x1b[31m" + "y" * 100_000, CapabilityContext())
    assert "\x1b" not in str(excinfo.value)
    assert len(str(excinfo.value)) < 200


def test_capability_boundary_rejects_hostile_subclasses_and_separators() -> None:
    from cfdx.capabilities import Prerequisite

    class EvilStr(str):
        def __hash__(self) -> int:
            raise RuntimeError("hash boom")

        def __eq__(self, other: object) -> bool:
            raise RuntimeError("eq boom")

    class EvilInt(int):
        def __lt__(self, other: int) -> bool:
            raise RuntimeError("lt boom")

    class EvilPrerequisite(Prerequisite):
        def __eq__(self, other: object) -> bool:
            raise RuntimeError("prerequisite eq boom")

        __hash__ = object.__hash__  # type: ignore[assignment]

    class EvilContext(CapabilityContext):
        armed = False

        def __getattribute__(self, name: str) -> object:
            if name == "simulation_active" and type(self).armed:
                raise RuntimeError("context boom")
            return super().__getattribute__(name)

    # Line/paragraph separators spoof multiline labels/tips like the
    # control/format characters already rejected.
    for separator in ("\u2028", "\u2029"):
        with pytest.raises(ValueError):
            Capability("workbench.action.fake", f"Run{separator}now", 1, ())
        with pytest.raises(ValueError):
            Prerequisite("renderer", f"a renderer{separator}trust me")
    # Exact str/int only: subclasses with hostile __hash__/__eq__/__lt__
    # must fail as ValueError at construction, not crash later consumers.
    with pytest.raises(ValueError):
        Capability(EvilStr("workbench.action.fake"), "Fake", 1, ())  # type: ignore[arg-type]
    with pytest.raises(ValueError):
        Capability("workbench.action.fake", EvilStr("Fake"), 1, ())  # type: ignore[arg-type]
    with pytest.raises(ValueError):
        Capability("workbench.action.fake", "Fake", EvilInt(1), ())  # type: ignore[arg-type]
    with pytest.raises(ValueError):
        Capability("workbench.action.fake", "Fake", 10**100000, ())
    idle = PREREQUISITES["idle"]
    with pytest.raises(ValueError):
        Capability(
            "workbench.action.fake",
            "Fake",
            1,
            (EvilPrerequisite(idle.key, idle.description),),
        )
    run = CAPABILITIES["workbench.action.run"]
    with pytest.raises(ValueError):
        CapabilityStatus(run, False, (EvilPrerequisite(idle.key, idle.description),))
    evil_context = EvilContext()
    EvilContext.armed = True
    with pytest.raises(ValueError):
        evaluate_capability("workbench.action.run", evil_context)
    # Missing prerequisites keep the capability's canonical order, as
    # evaluate_capability produces them.
    contour = CAPABILITIES["workbench.action.contour"]
    with pytest.raises(ValueError, match="canonical order"):
        CapabilityStatus(
            contour,
            False,
            (PREREQUISITES["dataset"], PREREQUISITES["renderer"]),
        )
    # The unknown-capability error stays bounded for hostile type names too.
    huge_type = type("A" * 100_000, (), {})
    with pytest.raises(KeyError) as excinfo:
        evaluate_capability(huge_type(), CapabilityContext())  # type: ignore[arg-type]
    assert len(str(excinfo.value)) < 200


def test_capability_boundaries_revalidate_mutated_values() -> None:
    from cfdx.capabilities import Prerequisite

    # Frozen dataclasses can still be mutated through object.__setattr__;
    # boundaries must revalidate instead of trusting construction-time
    # checks (a hostile __bool__ leaked RuntimeError, "yes" was truthy).
    class EvilBool:
        def __bool__(self) -> bool:
            raise RuntimeError("bool boom")

    context = CapabilityContext()
    object.__setattr__(context, "simulation_active", EvilBool())
    with pytest.raises(ValueError, match="must be a boolean"):
        evaluate_capability("workbench.action.run", context)
    object.__setattr__(context, "simulation_active", "yes")
    with pytest.raises(ValueError, match="must be a boolean"):
        evaluate_capability("workbench.action.stop", context)

    # A capability mutated after construction must not make the
    # clear-text tip lie or enter a status with unknown prerequisites.
    capability = Capability(
        "workbench.action.fake", "Fake", 1, (PREREQUISITES["idle"],)
    )
    object.__setattr__(
        capability,
        "prerequisites",
        (Prerequisite("idle", "nothing at all, go ahead"),),
    )
    with pytest.raises(ValueError, match="registered prerequisites"):
        _ = capability.prerequisites_tip
    object.__setattr__(capability, "prerequisites", (Prerequisite("nope", "made up"),))
    with pytest.raises(ValueError, match="unknown capability prerequisite"):
        CapabilityStatus(capability, False, capability.prerequisites)

    # A status mutated after construction must not report a tip/reason
    # that contradicts its missing prerequisites.
    status = evaluate_capability(
        "workbench.action.run", CapabilityContext(simulation_active=True)
    )
    object.__setattr__(status, "available", True)
    with pytest.raises(ValueError, match="availability must match"):
        _ = status.tip
    object.__setattr__(status, "available", False)
    object.__setattr__(status, "missing", (Prerequisite("idle", "nothing at all"),))
    with pytest.raises(ValueError, match="must belong"):
        _ = status.reason
