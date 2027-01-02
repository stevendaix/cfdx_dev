from pathlib import Path
from unittest.mock import patch

from cfdx.probe import Probe, ProbeField

from cfdx import CFDXSession
from cfdx.application import Application, ApplicationStateChanged


class MinimalController:
    def __init__(self, session):
        self.session = session
        self.latest_metrics = None
        self.monitor_series = type("Series", (), {"samples": []})()
        self.error = None


def test_application_can_attach_controller_after_project_save() -> None:
    application = Application(CFDXSession())
    events = []
    application.events.subscribe(ApplicationStateChanged, events.append)

    state = application.attach_controller(MinimalController(application.session))

    assert application.run_center is not None
    assert state.execution.monitor_sample_count == 0
    assert events[-1].state.execution.monitor_sample_count == 0


def test_application_replaces_session_and_clears_project_context() -> None:
    application = Application(CFDXSession(), project_path="case.cfdx.h5")
    application.dirty = True

    loaded = CFDXSession()
    loaded.case.name = "loaded"
    state = application.replace_session(loaded, project_path="loaded.cfdx.h5")

    assert state.project.name == "loaded"
    assert state.project.path.endswith("loaded.cfdx.h5")
    assert state.project.dirty is False
    assert application.controller is None


def test_application_owns_controller_construction_and_restart_selection(
    tmp_path,
) -> None:
    application = Application(CFDXSession(), project_path=tmp_path / "case.cfdx.h5")
    application.session.case.execution.solver = "/usr/bin/cfdx-solver"
    application.session.case.execution.restart_option = "--restart"
    dat_path = tmp_path / "checkpoint.dat.h5"

    # The DAT parser is intentionally not bypassed by the application facade.
    # A valid artifact is not required to test the ownership boundary.
    class Restart:
        iteration = 12
        time = 0.25
        fields = ("p",)

    with patch("cfdx.application.application.read_dat_restart", return_value=Restart()):
        loaded = application.load_dat(dat_path, use_for_restart=True)

    assert loaded.iteration == 12
    assert application.restart_dat == dat_path

    controller = application.ensure_controller()
    assert controller.session is application.session
    assert controller.runner.command == (
        "/usr/bin/cfdx-solver",
        str(tmp_path / "case.cfdx.h5"),
        "--restart",
        str(dat_path),
    )


def test_application_enables_probe_stream_when_probe_catalog_is_configured(
    tmp_path,
) -> None:
    project_path = tmp_path / "case.cfdx.h5"
    application = Application(CFDXSession(), project_path=project_path)
    application.session.case.execution.solver = "/usr/bin/cfdx_production_solver"
    application.session.case.probes.append(
        Probe("pressure", 0.5, 0.0, 0.0, ProbeField.PRESSURE)
    )

    command = application.ensure_controller().runner.command

    assert "--probe" in command
    assert "--probe-csv" in command
    assert command[-1] == "--probe-stream"


def test_application_new_project_clears_restart_and_controller() -> None:
    application = Application(CFDXSession(), project_path="case.cfdx.h5")
    application._restart_dat = Path("checkpoint.dat.h5")
    application.new_project()

    assert application.restart_dat is None
    assert application.controller is None


def test_application_open_project_with_dat_preserves_restart_identity(tmp_path):
    application = Application(CFDXSession())
    project_path = tmp_path / "case.cfdx.h5"
    dat_path = tmp_path / "case.dat.h5"

    loaded = CFDXSession()
    loaded.case.name = "loaded"

    class ProjectStub:
        path = project_path

        def load_with_dat(self, requested):
            assert requested == dat_path
            return loaded, dat_path

        def load(self):
            return loaded

    with patch("cfdx.application.application.Project", return_value=ProjectStub()):
        state = application.open_project(project_path, with_dat=True, dat_path=dat_path)

    assert state.project.path.endswith("case.cfdx.h5")
    assert application.restart_dat == dat_path


def test_application_open_dat_restart_round_trip_keeps_controller_contract(tmp_path):
    application = Application(CFDXSession())
    project_path = tmp_path / "case.cfdx.h5"
    dat_path = tmp_path / "case.dat.h5"
    canonical_dat = tmp_path / "canonical.dat.h5"

    loaded = CFDXSession()
    loaded.case.name = "loaded"
    loaded.case.execution.solver = "/usr/bin/cfdx-solver"
    loaded.case.execution.restart_option = "--restart"
    calls = []

    class ProjectStub:
        path = project_path

        def load_with_dat(self, requested):
            assert requested == dat_path
            return loaded, dat_path

        def save_with_dat(self, session, source_dat):
            calls.append((session, source_dat))
            return project_path, canonical_dat

        def load(self):
            return loaded

    with patch("cfdx.application.application.Project", return_value=ProjectStub()):
        application.open_project(project_path, with_dat=True, dat_path=dat_path)
        controller = application.ensure_controller()
        application.save_project()

    assert controller.runner.command == (
        "/usr/bin/cfdx-solver",
        str(project_path),
        "--restart",
        str(dat_path),
    )
    assert application.restart_dat == canonical_dat
    assert calls == [(loaded, dat_path)]


def test_bare_dat_restart_requires_mesh_and_output_dir(tmp_path) -> None:
    import pytest

    dat_path = tmp_path / "restart.dat"
    dat_path.write_bytes(b"x")
    application = Application(CFDXSession())
    with patch("cfdx.application.application.read_dat_restart", return_value=object()):
        application.load_restart(dat_path, solver="/bin/solver")
    with pytest.raises(ValueError, match="execution.mesh"):
        application.ensure_controller()
    application.session.case.execution.mesh = "mesh.cgns"
    with pytest.raises(ValueError, match="execution.output_dir"):
        application.ensure_controller()


def test_load_restart_dirties_and_invalidates_validation(tmp_path) -> None:
    dat_path = tmp_path / "restart.dat"
    dat_path.write_bytes(b"x")
    application = Application(CFDXSession())

    class Report:
        diagnostics = ()

    application.validate(lambda case, mesh: Report())
    assert application.state.validation_current is True
    with patch("cfdx.application.application.read_dat_restart", return_value=object()):
        application.load_restart(
            dat_path, solver="/bin/other", mesh="m.cgns", output_dir="out"
        )
    assert application.dirty is True
    assert application.state.validation_current is False


def test_configure_probes_marks_application_dirty() -> None:
    from cfdx.application.commands import ConfigureProbes
    from cfdx.probe import ProbeCatalog

    application = Application(CFDXSession())
    application.execute(
        ConfigureProbes(ProbeCatalog([Probe("p", 0, 0, 0, ProbeField.PRESSURE)]))
    )
    assert application.dirty is True


def test_ensure_controller_rebuilds_after_restart_or_project_change(tmp_path) -> None:
    application = Application(CFDXSession(), project_path=tmp_path / "case.cfdx.h5")
    application.session.case.execution.solver = "/bin/solver"
    dat_path = tmp_path / "checkpoint.dat"
    with patch("cfdx.application.application.read_dat_restart", return_value=object()):
        application.load_dat(dat_path, use_for_restart=True)
    first = application.ensure_controller()
    assert "--restart" in first.runner.command

    application.clear_restart()
    second = application.ensure_controller()
    assert second is not first
    assert "--restart" not in second.runner.command

    application.set_project_path(tmp_path / "other.cfdx.h5")
    third = application.ensure_controller()
    assert third is not second
    assert str(tmp_path / "other.cfdx.h5") in third.runner.command
    # Unchanged inputs keep the same controller.
    assert application.ensure_controller() is third


def test_application_rejects_mismatched_controller_and_string_inputs(tmp_path) -> None:
    import pytest

    application = Application(CFDXSession())
    with pytest.raises(ValueError, match="different session"):
        application.attach_controller(MinimalController(CFDXSession()))
    with pytest.raises(ValueError, match="capabilities"):
        Application(CFDXSession(), capabilities="solver.steady")
    with pytest.raises(ValueError, match="diagnostics"):
        application.set_diagnostics("one error")
    with pytest.raises(ValueError, match="with_dat"):
        application.open_project(
            tmp_path / "case.cfdx.h5", dat_path=tmp_path / "case.dat.h5"
        )


def test_application_rejects_invalid_mpi_ranks_before_building_command(
    tmp_path,
) -> None:
    import pytest

    class HostileIndex:
        def __init__(self, value):
            self.value = value

        def __gt__(self, other):
            return True

        def __str__(self):
            return str(self.value)

        def __index__(self):
            return self.value

    # Raw consumption previously put "-n 3.5"/"-n True" in the mpiexec
    # argv, ran serial silently for bool/0/negative, and crashed with a
    # bare TypeError for str/None.
    for invalid in (3.5, True, "4", None, 0, -2, HostileIndex(3.5), HostileIndex(True)):
        application = Application(CFDXSession(), project_path=tmp_path / "case.cfdx.h5")
        application.session.case.execution.solver = "/usr/bin/cfdx-solver"
        application.session.case.execution.mpi_ranks = invalid
        with pytest.raises(ValueError, match="mpi_ranks must be a positive integer"):
            application.ensure_controller()
        assert application.controller is None


def test_application_normalizes_integer_like_mpi_ranks(tmp_path) -> None:
    class IntegerLike:
        def __index__(self):
            return 4

    application = Application(CFDXSession(), project_path=tmp_path / "case.cfdx.h5")
    application.session.case.execution.solver = "/usr/bin/cfdx-solver"
    application.session.case.execution.mpi_ranks = IntegerLike()

    command = application.ensure_controller().runner.command

    assert command[:3] == ("mpiexec", "-n", "4")
    # Mutating to an invalid value afterwards fails closed instead of
    # silently reusing the frozen controller.
    import pytest

    application.session.case.execution.mpi_ranks = 3.5
    with pytest.raises(ValueError, match="mpi_ranks must be a positive integer"):
        application.ensure_controller()


def test_application_facade_validates_before_mutating() -> None:
    # Construction used to store a junk session / hostile or unbounded
    # capabilities and only fail later in ``state``; replace_session,
    # set_diagnostics, validate, set_project_path and attach_controller
    # mutated (or closed the old run center) before the snapshot build
    # rejected the candidate, leaving a bricked application behind.
    import pytest

    class HostileStr(str):
        def strip(self, *args):
            raise RuntimeError("hostile strip")

    with pytest.raises(TypeError, match="session must be a CFDXSession"):
        Application(session=42)
    with pytest.raises(TypeError, match="session must be a CFDXSession"):
        Application(session=0)
    for bad_capabilities in (
        [HostileStr("solver.steady")],
        ["\u202esolver.steady"],
        ["x" * 100_000],
        [f"c{i}" for i in range(100_000)],
        {"solver.steady": True},
    ):
        with pytest.raises(ValueError, match="capabilit"):
            Application(capabilities=bad_capabilities)
    assert Application(capabilities=["b", "a"]).state.capabilities == ("a", "b")

    application = Application(CFDXSession(), project_path="case.cfdx.h5")
    original_session = application.session
    with pytest.raises(TypeError, match="session must be a CFDXSession"):
        application.replace_session(42)
    assert application.session is original_session
    assert application.state.project.path.endswith("case.cfdx.h5")

    with pytest.raises(ValueError, match="diagnostics"):
        application.set_diagnostics([object()] * 100_000)
    assert application.diagnostics == ()
    assert application.state.diagnostics == ()

    class HugeReport:
        diagnostics = [object()] * 100_000

    with pytest.raises(ValueError, match="diagnostics"):
        application.validate(lambda case, mesh: HugeReport())
    assert application.diagnostics == ()
    assert application.state.validation_performed is False
    with pytest.raises(TypeError, match="validator"):
        application.validate(None)
    with pytest.raises(TypeError, match="validator"):
        application.validate(lambda case, mesh: None)
    assert application.state.validation_performed is False

    with pytest.raises(TypeError, match="dirty must be a bool"):
        application.set_project_path(None, dirty="yes")
    assert application.dirty is False
    assert application.state.project.path.endswith("case.cfdx.h5")

    with pytest.raises(TypeError, match="command must be a Command"):
        application.execute(42)
    assert application.state.project.dirty is False

    controller = MinimalController(application.session)
    application.attach_controller(controller)
    run_center = application.run_center
    with pytest.raises(TypeError):
        application.attach_controller(42)
    assert application.controller is controller
    assert application.run_center is run_center
    assert application.state.execution.monitor_sample_count == 0

    # A hostile str subclass path is judged on its stored text, so a
    # missing file is a plain FileNotFoundError, not a raw RuntimeError.
    with pytest.raises(FileNotFoundError):
        application.read_probe_results(HostileStr("no-such-probes-xyz.csv"))
