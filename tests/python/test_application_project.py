from pathlib import Path
from unittest.mock import patch

import pytest
from cfdx.application.application import Application

from cfdx import CFDXSession


def test_application_project_lifecycle_uses_shared_case_boundary(
    tmp_path: Path,
) -> None:
    path = tmp_path / "channel.cfdx.h5"
    session = CFDXSession()
    session.case.name = "channel"
    session.case.enable("incompressible")
    session.case.set_numerics(cfl=0.8)

    app = Application(session)
    saved = app.save_project(path)

    assert saved.project.path == str(path)
    assert saved.project.dirty is False

    opened = Application().open_project(path)
    assert opened.project.path == str(path)
    assert opened.project.name == "channel"
    assert opened.project.dirty is False
    assert opened.case_revision == session.case_revision
    assert opened.simulation_state.name == "CREATED"


def test_application_requires_project_path_for_save() -> None:
    app = Application(CFDXSession())

    try:
        app.save_project()
    except ValueError as exc:
        assert "project path" in str(exc)
    else:
        raise AssertionError("save_project() must require a path for a new application")


def test_application_project_paths_use_project_value_error_contract() -> None:
    # Pre-wrapping arguments in Path() defeated Project's boundary check:
    # int/bytes paths escaped as a raw TypeError instead of ValueError.
    app = Application()
    with pytest.raises(ValueError):
        app.open_project(123)
    with pytest.raises(ValueError):
        app.open_project(b"channel.cfdx.h5")
    with pytest.raises(ValueError):
        app.save_project(123)
    with pytest.raises(ValueError):
        app.save_project(b"channel.cfdx.h5")
    with pytest.raises(ValueError):
        app.open_project("channel.cfdx.h5", with_dat=True, dat_path=123)
    with pytest.raises(ValueError):
        app.save_project_with_dat(123, "channel.cfdx.h5")


class _BadPath:
    def __init__(self, value: object) -> None:
        self.value = value

    def __fspath__(self) -> object:
        return self.value


@pytest.mark.parametrize(
    "bad",
    [
        123,
        b"channel.cfdx.h5",
        "",
        "   ",
        "channel.h5",
        "a\x01b.cfdx.h5",
        _BadPath(b"channel.cfdx.h5"),
        _BadPath(123),
    ],
)
def test_application_project_path_validated_at_boundary(
    tmp_path: Path, bad: object
) -> None:
    # project_path was stored unchecked: construction succeeded and only
    # .state raised (TypeError), while set_project_path/replace_session
    # mutated the application first and then failed publishing state,
    # leaving a broken path (and, for replace_session, a replaced session).
    with pytest.raises(ValueError):
        Application(CFDXSession(), project_path=bad)

    app = Application(CFDXSession(), project_path=tmp_path / "channel.cfdx.h5")
    with pytest.raises(ValueError):
        app.set_project_path(bad, dirty=True)
    assert app.project_path == tmp_path / "channel.cfdx.h5"
    assert app.dirty is False

    session = app.session
    with pytest.raises(ValueError):
        app.replace_session(CFDXSession(), project_path=bad)
    assert app.session is session
    assert app.project_path == tmp_path / "channel.cfdx.h5"


def test_application_project_path_normalized_and_resignalable(
    tmp_path: Path,
) -> None:
    app = Application(CFDXSession(), project_path=str(tmp_path / "channel.cfdx.h5"))
    assert app.project_path == tmp_path / "channel.cfdx.h5"
    # The workbench signals setup edits by re-setting the current path;
    # that must keep working even if the artifact vanished meanwhile.
    (tmp_path / "channel.cfdx.h5").mkdir()
    state = app.set_project_path(app.project_path, dirty=True)
    assert state.project.dirty is True


def test_application_dat_paths_use_dat_value_error_contract(
    tmp_path: Path,
) -> None:
    # load_dat/load_restart/the facade pre-wrapped in Path(), so int/bytes
    # escaped as a raw TypeError instead of read_dat_restart's ValueError.
    app = Application(CFDXSession(), project_path=tmp_path / "channel.cfdx.h5")
    for bad in (123, b"state.dat", _BadPath(b"state.dat"), None):
        with pytest.raises(ValueError, match="string or path"):
            app.load_dat(bad)
        with pytest.raises(ValueError, match="string or path"):
            app.read_dat_restart(bad)
        with pytest.raises(ValueError, match="string or path"):
            app.load_restart(bad, solver="/bin/solver")
    # A directory is not a missing file: same ValueError as read_dat_restart.
    with pytest.raises(ValueError, match="is a directory"):
        app.load_restart(tmp_path, solver="/bin/solver")
    with pytest.raises(FileNotFoundError):
        app.load_restart(tmp_path / "missing.dat", solver="/bin/solver")


def test_application_load_dat_stores_the_path_it_read(tmp_path: Path) -> None:
    # Path(path) was evaluated twice, so a PathLike whose __fspath__ changes
    # its answer made the stored restart a different file than the one read.
    dat_path = tmp_path / "state.dat"
    dat_path.write_bytes(b"x")

    class FlipPath:
        def __init__(self) -> None:
            self.calls = 0

        def __fspath__(self) -> str:
            self.calls += 1
            return str(dat_path) if self.calls == 1 else str(tmp_path / "other.dat")

    app = Application(CFDXSession(), project_path=tmp_path / "channel.cfdx.h5")
    with patch(
        "cfdx.application.application.read_dat_restart", return_value=object()
    ) as read:
        app.load_dat(FlipPath(), use_for_restart=True)
    assert read.call_args.args == (dat_path,)
    assert app.restart_dat == dat_path


@pytest.mark.parametrize(
    "kwargs",
    [
        {"solver": 123},
        {"solver": b"/bin/solver"},
        {"solver": Path("/bin/solver")},
        {"solver": "/bin/solver\x00x"},
        {"solver": "/bin/solver", "mesh": 123},
        {"solver": "/bin/solver", "mesh": b"mesh.cgns"},
        {"solver": "/bin/solver", "mesh": _BadPath(b"mesh.cgns")},
        {"solver": "/bin/solver", "mesh": "mesh\x01.cgns"},
        {"solver": "/bin/solver", "output_dir": 123},
        {"solver": "/bin/solver", "output_dir": ""},
    ],
)
def test_application_load_restart_validates_execution_options(
    tmp_path: Path, kwargs: dict
) -> None:
    # str(value) accepted int/bytes solvers, stored them on the execution
    # config, and only then failed publishing state, leaving the session
    # mutated and .state broken; mesh/output_dir leaked Path() TypeErrors.
    dat_path = tmp_path / "restart.dat"
    dat_path.write_bytes(b"x")
    app = Application(CFDXSession())
    with (
        patch("cfdx.application.application.read_dat_restart", return_value=object()),
        pytest.raises(ValueError),
    ):
        app.load_restart(dat_path, **kwargs)
    assert app.session.case.execution.solver is None
    assert app.session.case.execution.mesh is None
    assert app.session.case.execution.output_dir is None
    assert app.restart_dat is None
    assert app.dirty is False
    assert app.state.project.path is None
