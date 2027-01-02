"""Headless, deterministic Mission Control and recent-project regressions."""

from __future__ import annotations

import json
from pathlib import Path
from types import SimpleNamespace

import pytest
from cfdx.convergence_evidence import ConvergenceEvidence
from cfdx.operations_overview import (
    OperationsOverview,
    OverviewFinding,
    build_operations_overview,
)
from cfdx.recent_projects import normalize_recent_projects, remember_recent_project
from cfdx.session import SimulationState

from cfdx import CFDXSession
from cfdx.application import Application


def test_new_case_does_not_claim_preflight_or_solver_convergence():
    app = Application(CFDXSession())
    state = app.state
    assert not state.validation_performed
    assert not state.validation_current
    board = build_operations_overview(state)
    assert board.check_state == "not_checked"
    assert board.solver_evidence == "missing_or_unverified"
    assert board.configured_sections < board.section_count
    assert (
        board.to_dict()["solver_evidence"]["independent_physical_qualification"]
        is False
    )
    assert any(item.key == "checks" for item in board.findings)
    assert "not_a_readiness_certificate" in board.to_dict()["configuration"]
    assert (
        json.loads(json.dumps(board.to_dict(), allow_nan=False))["schema_version"] == 1
    )


def test_config_check_is_distinct_from_physical_qualification_and_stales_on_edits():
    app = Application(CFDXSession())
    checked = app.validate_case()
    assert checked.validation_performed and checked.validation_current
    assert not checked.validation_with_mesh
    board = build_operations_overview(checked)
    # The default empty case is not ready; a validation call records real
    # diagnostics and can never be silently promoted to solver convergence.
    assert board.check_state in ("errors", "warnings")
    assert board.solver_evidence == "missing_or_unverified"
    app.set_project_path(None, dirty=True)
    stale = app.state
    assert stale.validation_performed and not stale.validation_current
    assert build_operations_overview(stale).check_state == "stale"
    refreshed = app.validate_case()
    assert refreshed.validation_current
    app.session.case_revision += 1  # independent direct CFD revision
    assert not app.state.validation_current


def test_diagnostic_override_does_not_count_as_successful_check():
    app = Application(CFDXSession())
    app.set_diagnostics(())  # An empty table is not validation evidence.
    assert build_operations_overview(app.state).check_state == "not_checked"


def test_solver_certification_requires_verified_run_evidence():
    app = Application(CFDXSession())
    app.session.iteration = 20
    app.session.state = SimulationState.STOPPED
    missing = SimpleNamespace(
        convergence_evidence=None, convergence_evidence_error="missing native artifact"
    )
    board = build_operations_overview(app.state, run=missing)
    assert board.solver_evidence == "missing_or_unverified"
    assert any(f.key == "solver.evidence" for f in board.findings)
    evidence = ConvergenceEvidence(
        overall_converged=True,
        flow_converged=True,
        iterations=20,
        reason="criteria met",
        convergence_status=0,
        final_metrics=(("mass", 0.0),),
        flow_history_count=20,
        execution_sha256="a" * 64,
        convergence_sha256="b" * 64,
        output_directory="/test/run",
    )
    verified = SimpleNamespace(
        convergence_evidence=evidence, convergence_evidence_error=None
    )
    board = build_operations_overview(app.state, run=verified)
    assert board.solver_evidence == "converged"
    assert board.solver_evidence_sha256 == ("a" * 64, "b" * 64)
    assert not board.to_dict()["solver_evidence"]["independent_physical_qualification"]
    failed = SimpleNamespace(
        convergence_evidence=SimpleNamespace(
            overall_converged=False,
            reason="momentum stalled",
            execution_sha256="a" * 64,
            convergence_sha256="b" * 64,
        ),
        convergence_evidence_error=None,
    )
    board = build_operations_overview(app.state, run=failed)
    assert board.solver_evidence == "not_converged"
    assert any(row.key == "solver.not_converged" for row in board.findings)


def test_mesh_and_result_counts_are_actual_snapshot_values():
    app = Application(CFDXSession())
    absent = build_operations_overview(app.state)
    assert not absent.mesh_catalog_loaded
    assert absent.results_frames == 0
    assert any(f.key == "mesh.not_inspected" for f in absent.findings)
    loaded = build_operations_overview(app.state, mesh_catalog_loaded=True)
    assert loaded.mesh_catalog_loaded
    assert all(f.key != "mesh.not_inspected" for f in loaded.findings)


def test_recent_cases_bounded_deduplicated_and_only_existing(tmp_path: Path):
    case_a = tmp_path / "a.cfdx.h5"
    case_b = tmp_path / "b.h5"
    case_a.write_bytes(b"x")
    case_b.write_bytes(b"y")
    missing = tmp_path / "missing.cfdx.h5"
    alias = tmp_path / "linked.cfdx.h5"
    alias.symlink_to(case_a)
    rows = normalize_recent_projects(
        [
            str(case_a),
            str(case_a),
            str(case_b),
            str(missing),
            str(alias),
            "relative.cfdx.h5",
            "",
            17,
            None,
        ]
    )
    assert rows == (str(case_a), str(case_b))
    assert remember_recent_project(case_b, rows) == (str(case_b), str(case_a))
    assert remember_recent_project(missing, rows) == rows
    assert normalize_recent_projects("not a list") == ()
    assert normalize_recent_projects([str(case_a)] * 100) == (str(case_a),)


def test_manual_diagnostic_override_invalidates_preflight():
    app = Application(CFDXSession())
    assert app.validate_case().validation_current
    app.set_diagnostics(())
    assert app.state.validation_performed
    assert not app.state.validation_current


def test_recent_project_limit_and_suffix_filter(tmp_path: Path):
    files = [tmp_path / f"project-{n}.cfdx.h5" for n in range(14)]
    for file in files:
        file.write_bytes(b"test")
    seen = normalize_recent_projects([str(file) for file in files])
    assert len(seen) == 8
    assert seen[0] == str(files[0])
    assert seen[-1] == str(files[7])
    other = tmp_path / "notes.txt"
    other.write_text("not an HDF5 project")
    assert normalize_recent_projects([str(other)]) == ()


def test_recent_cases_survive_malformed_settings_entries(tmp_path: Path):
    case_a = tmp_path / "a.cfdx.h5"
    case_a.write_bytes(b"x")
    # An unknown ~user makes Path.expanduser() raise RuntimeError; a stale
    # settings entry must be skipped, never crash the recent menu.
    assert normalize_recent_projects(["~cfdx_no_such_user/case.h5", str(case_a)]) == (
        str(case_a),
    )
    # QSettings may collapse a one-element list to a plain string.
    assert normalize_recent_projects(str(case_a)) == (str(case_a),)
    # Lone surrogates cannot round-trip through settings storage.
    assert normalize_recent_projects(["/tmp/\udcff.h5"], require_existing=False) == ()
    # require_existing=False tolerates a missing file, never an existing
    # directory wearing a project suffix.
    directory = tmp_path / "folder.cfdx.h5"
    directory.mkdir()
    assert normalize_recent_projects([str(directory)], require_existing=False) == ()
    missing = tmp_path / "missing.cfdx.h5"
    assert normalize_recent_projects([str(missing)], require_existing=False) == (
        str(missing),
    )
    # Invalid remember targets preserve the previous list instead of raising.
    previous = (str(case_a),)
    for invalid in (None, 17, b"/tmp/a.h5", "/tmp/a\x00.h5"):
        assert remember_recent_project(invalid, previous) == previous


def test_recent_cases_survive_hostile_containers_and_entries(tmp_path: Path):
    case_a = tmp_path / "a.cfdx.h5"
    case_a.write_bytes(b"x")
    previous = (str(case_a),)

    class HostileList(list):
        def __getitem__(self, key):
            raise RuntimeError("hostile slice")

    class HostileTuple(tuple):
        def __getitem__(self, key):
            raise RuntimeError("hostile slice")

    class HostileStr(str):
        def __contains__(self, item):
            raise RuntimeError("hostile contains")

        def __len__(self):
            raise RuntimeError("hostile len")

    class HostilePath:
        def __fspath__(self):
            raise RuntimeError("hostile fspath")

    # Malformed settings must be skipped, never crash the recent menu:
    # only exact str/list/tuple containers and exact str entries count.
    assert normalize_recent_projects(HostileList([str(case_a)])) == ()
    assert normalize_recent_projects(HostileTuple([str(case_a)])) == ()
    assert normalize_recent_projects(HostileStr(str(case_a))) == ()
    assert normalize_recent_projects([HostileStr(str(case_a)), str(case_a)]) == previous
    assert normalize_recent_projects([str(case_a)], require_existing="yes") == ()
    assert remember_recent_project(HostilePath(), previous) == previous
    assert remember_recent_project(str(case_a), HostileList()) == previous


def test_recent_cases_require_clean_text_paths(tmp_path: Path):
    case_a = tmp_path / "a.cfdx.h5"
    case_a.write_bytes(b"x")
    previous = (str(case_a),)
    # Project paths elsewhere must be clean text; a bidi/control/format
    # character would spoof the Recent menu label and tooltip and then
    # fail to open, so such entries are skipped, never offered or stored.
    for name in (
        "bidi\u202efh.h5",
        "newline\nname.h5",
        "tab\tname.h5",
        "control\x01.h5",
        "zero\u200bwidth.h5",
        "line\u2028separator.h5",
    ):
        unclean = tmp_path / name
        unclean.write_bytes(b"x")
        assert normalize_recent_projects([str(unclean), str(case_a)]) == previous
        assert remember_recent_project(unclean, previous) == previous
    assert (
        normalize_recent_projects(
            [str(tmp_path / "missing\u202e.h5")], require_existing=False
        )
        == ()
    )
    # A clean entry resolving through a parent symlink into an unclean
    # directory is judged on the normalized path that would be offered.
    unclean_dir = tmp_path / "dir\u202e"
    unclean_dir.mkdir()
    (unclean_dir / "case.h5").write_bytes(b"x")
    alias_dir = tmp_path / "alias"
    alias_dir.symlink_to(unclean_dir, target_is_directory=True)
    assert normalize_recent_projects([str(alias_dir / "case.h5")]) == ()


def test_new_project_emits_result_and_selection_reset_events():
    from cfdx.application import ResultsChanged, SelectionChanged

    app = Application(CFDXSession())
    observed = []
    app.events.subscribe(
        ResultsChanged, lambda event: observed.append(("results", event.state))
    )
    app.events.subscribe(
        SelectionChanged, lambda event: observed.append(("selection", event.state))
    )
    app.new_project()
    assert [kind for kind, _state in observed] == ["results", "selection"]
    assert observed[0][1].results.frames == ()
    assert observed[1][1].selection.stable_id is None


def test_contradictory_run_verdict_is_fail_closed():
    app = Application(CFDXSession())
    evidence = ConvergenceEvidence(
        overall_converged=True,
        flow_converged=True,
        iterations=10,
        reason="converged",
        convergence_status=0,
        final_metrics=(("mass", 0.0),),
        flow_history_count=10,
        execution_sha256="a" * 64,
        convergence_sha256="b" * 64,
        output_directory="/run",
    )
    run = SimpleNamespace(
        convergence_evidence=evidence,
        convergence_verdict=False,
        convergence_evidence_error=None,
    )
    board = build_operations_overview(app.state, run=run)
    assert board.solver_evidence == "missing_or_unverified"
    assert board.solver_evidence_sha256 is None
    assert any(
        row.key == "solver.contradiction" and row.level == "error"
        for row in board.findings
    )


def test_overview_never_promotes_malformed_evidence_or_flags():
    app = Application(CFDXSession())
    malformed = SimpleNamespace(
        convergence_evidence=SimpleNamespace(
            overall_converged="false",
            reason="stalled",
            execution_sha256="a" * 64,
            convergence_sha256="b" * 64,
        ),
        convergence_evidence_error=None,
    )
    board = build_operations_overview(app.state, run=malformed)
    assert board.solver_evidence == "missing_or_unverified"
    assert board.solver_evidence_sha256 is None
    with pytest.raises(ValueError, match="mesh_catalog_loaded"):
        build_operations_overview(app.state, mesh_catalog_loaded="false")


def _overview(**overrides):
    values = {
        "project": "p",
        "project_path": None,
        "unsaved_changes": False,
        "execution_state": "idle",
        "iteration": 0,
        "physical_time": 0.0,
        "configured_sections": 0,
        "section_count": 5,
        "check_state": "passed",
        "check_scope": "case_only",
        "solver_evidence": "missing_or_unverified",
        "solver_evidence_sha256": None,
        "mesh_catalog_loaded": False,
        "results_frames": 0,
        "findings": (),
    }
    values.update(overrides)
    return OperationsOverview(**values)


def test_overview_dataclasses_fail_closed_on_hostile_inputs():
    class HostileStr(str):
        def __iter__(self):
            raise RuntimeError("hostile iter")

    class LyingStr(str):
        def __iter__(self):
            return iter("clean")

        def strip(self, *args):
            return "clean"

    class HostileHash(str):
        def __hash__(self):
            raise RuntimeError("hostile hash")

    class HostileTuple(tuple):
        def __len__(self):
            raise RuntimeError("hostile len")

    class ShiftingFloat(float):
        calls = 0

        def __float__(self):
            ShiftingFloat.calls += 1
            return 1.0 if ShiftingFloat.calls < 3 else float("inf")

    finding = {
        "key": "k",
        "title": "t",
        "detail": "d",
        "level": "warning",
        "workspace": "run",
    }
    for overrides in (
        {"title": LyingStr("bad\x00\udcff")},
        {"title": "a\u202eb\u2028c\x7fd"},
        {"title": "x" * 100_000},
        {"level": ["warning"]},
    ):
        with pytest.raises(ValueError):
            OverviewFinding(**{**finding, **overrides})
    # Exact values are stored, never the caller's subclass.
    stored = OverviewFinding(
        **{**finding, "title": HostileStr("clean"), "level": HostileHash("warning")}
    )
    assert type(stored.title) is str and stored.title == "clean"
    assert type(stored.level) is str and stored.level == "warning"

    ShiftingFloat.calls = 0
    assert _overview(physical_time=ShiftingFloat(1.0)).physical_time == 1.0
    for overrides in (
        {"physical_time": 10**400},
        {"iteration": 10**10_000},
        {"check_state": ["passed"]},
        {"solver_evidence": "converged"},  # claim without digests
        {"solver_evidence": "converged", "solver_evidence_sha256": ("x", "y")},
        {
            "findings": tuple(
                OverviewFinding(**{**finding, "key": f"k{i}"}) for i in range(33)
            )
        },
        {"findings": (OverviewFinding(**finding), OverviewFinding(**finding))},
        {"project": "\u202e" + "x" * 100_000},
    ):
        with pytest.raises(ValueError):
            _overview(**overrides)
    snapshot = _overview(
        solver_evidence="not_converged",
        solver_evidence_sha256=HostileTuple(("a" * 64, "b" * 64)),
        findings=HostileTuple((OverviewFinding(**finding),)),
    )
    assert snapshot.solver_evidence_sha256 == ("a" * 64, "b" * 64)
    assert type(snapshot.findings) is tuple and len(snapshot.findings) == 1


def test_overview_build_survives_malformed_run_evidence_and_errors():
    app = Application(CFDXSession())
    # ConvergenceEvidence allows an empty reason; building the overview
    # must not crash on the resulting empty finding detail.
    evidence = ConvergenceEvidence(
        overall_converged=False,
        flow_converged=False,
        iterations=1,
        reason="",
        convergence_status=1,
        final_metrics=(),
        flow_history_count=0,
        execution_sha256="a" * 64,
        convergence_sha256="b" * 64,
        output_directory="/run",
    )
    board = build_operations_overview(
        app.state,
        run=SimpleNamespace(
            convergence_evidence=evidence, convergence_evidence_error=None
        ),
    )
    assert board.solver_evidence == "not_converged"
    assert any(
        row.key == "solver.not_converged" and row.detail.strip()
        for row in board.findings
    )

    class BadStr:
        def __str__(self):
            raise RuntimeError("hostile str")

    class BadRun:
        @property
        def convergence_evidence(self):
            raise RuntimeError("hostile property")

    for error in ("   ", "bad\x00err", BadStr()):
        board = build_operations_overview(
            app.state,
            run=SimpleNamespace(
                convergence_evidence=None, convergence_evidence_error=error
            ),
        )
        assert board.solver_evidence == "missing_or_unverified"
        assert any(row.key == "solver.evidence" for row in board.findings)
    board = build_operations_overview(app.state, run=BadRun())
    assert board.solver_evidence == "missing_or_unverified"
    assert board.solver_evidence_sha256 is None

    # Bogus digests and a non-bool verdict never certify convergence.
    fake = SimpleNamespace(
        overall_converged=True,
        reason="ok",
        execution_sha256="x",
        convergence_sha256="y",
    )
    board = build_operations_overview(
        app.state,
        run=SimpleNamespace(convergence_evidence=fake, convergence_evidence_error=None),
    )
    assert board.solver_evidence == "missing_or_unverified"
    fake.execution_sha256 = "a" * 64
    fake.convergence_sha256 = "b" * 64
    board = build_operations_overview(
        app.state,
        run=SimpleNamespace(
            convergence_evidence=fake,
            convergence_verdict=1,
            convergence_evidence_error=None,
        ),
    )
    assert board.solver_evidence == "missing_or_unverified"
    assert any(row.key == "solver.contradiction" for row in board.findings)


def test_overview_rejects_hostile_repr_path_and_mutated_finding():
    import copy
    import math

    class BadRepr:
        def __repr__(self):
            raise RuntimeError("hostile repr")

    # A rejected choice must be a bounded labelled ValueError, never a
    # raw hostile __repr__ or an echo of an unbounded rejected value.
    with pytest.raises(ValueError, match="check state"):
        _overview(check_state=BadRepr())
    with pytest.raises(ValueError) as caught:
        _overview(check_state="x" * 100_000)
    assert len(str(caught.value)) < 200
    # Project names may carry newlines (case_io), project paths may not.
    assert _overview(project="a\nb").project == "a\nb"
    with pytest.raises(ValueError, match="project_path"):
        _overview(project_path="/tmp/a\nb")
    # -0.0 is normalised like every other stored physical quantity.
    assert math.copysign(1.0, _overview(physical_time=-0.0).physical_time) == 1.0
    # Findings are snapshotted: mutating the caller's finding afterwards
    # (or handing in an already-mutated one) cannot poison the overview.
    finding = OverviewFinding(
        key="k", title="t", detail="d", level="warning", workspace="run"
    )
    board = _overview(findings=(finding,))
    object.__setattr__(finding, "level", "evil\u202e")
    assert board.findings[0].level == "warning"
    assert board.findings[0] is not finding
    with pytest.raises(ValueError):
        _overview(findings=(finding,))

    app = Application(CFDXSession())
    # Results frames are an exact tuple/list in every producer; a set or
    # bytearray must not be counted as frames.
    for frames in ({"a", "b"}, bytearray(b"ab"), range(3)):
        state = copy.copy(app.state)
        results = copy.copy(state.results)
        object.__setattr__(results, "frames", frames)
        object.__setattr__(state, "results", results)
        with pytest.raises(ValueError, match="results frames"):
            build_operations_overview(state)
    # A duplicated tracked workflow step must not hide an error step
    # behind a later complete one.
    state = copy.copy(app.state)
    steps = list(state.workflow)
    physics = next(step for step in steps if step.id == "physics")
    from cfdx.application.state import WorkflowStatus

    error = copy.copy(physics)
    object.__setattr__(error, "status", WorkflowStatus.ERROR)
    complete = copy.copy(physics)
    object.__setattr__(complete, "status", WorkflowStatus.COMPLETE)
    object.__setattr__(state, "workflow", (error, complete))
    with pytest.raises(ValueError, match="workflow"):
        build_operations_overview(state)

    # Hostile state properties are labelled ValueErrors / fail closed,
    # never raw RuntimeErrors escaping the panel refresh.
    class HostileState:
        workflow = ()
        diagnostics = ()

        @property
        def project(self):
            raise RuntimeError("hostile project")

    with pytest.raises(ValueError, match="project"):
        build_operations_overview(HostileState())
