from pathlib import Path

import pytest
from cfdx.case_io import save_case

from cfdx import CFDXSession, Project


def make_session() -> CFDXSession:
    session = CFDXSession()
    session.case.name = "channel"
    session.case.enable("incompressible")
    session.case.set_numerics(cfl=1.0)
    session.case.set_boundary("inlet", type="inlet", value=1.0)
    session.case_revision = 3
    session.mesh_revision = 2
    session.physics_revision = 4
    session.numerics_revision = 5
    return session


def test_project_normalizes_path_and_pairs_dat(tmp_path: Path) -> None:
    project = Project(tmp_path / "channel.cfdx.h5")

    assert project.name == "channel"
    assert project.path == tmp_path / "channel.cfdx.h5"
    assert project.dat_path == tmp_path / "channel.dat.h5"
    assert not project.exists()
    assert not project.has_dat()


def test_project_rejects_non_cfdx_case(tmp_path: Path) -> None:
    with pytest.raises(ValueError, match="canonical .cfdx.h5 extension"):
        Project(tmp_path / "channel.h5")


def test_project_save_load_is_setup_only(tmp_path: Path) -> None:
    project = Project(tmp_path / "channel.cfdx.h5")
    original = make_session()
    original.iteration = 17
    original.time = 2.5

    saved = project.save(original)
    loaded = project.load()

    assert saved == project.path
    assert project.exists()
    assert loaded.case.as_dict() == original.case.as_dict()
    assert loaded.case_revision == original.case_revision
    assert loaded.iteration == 0
    assert loaded.time == pytest.approx(0.0)
    assert not project.has_dat()


def test_project_validate_delegates_to_case_bundle(tmp_path: Path) -> None:
    project = Project(tmp_path / "channel.cfdx.h5")
    path = save_case(make_session(), project.path)

    # A minimal configuration artifact is not a self-contained mesh bundle,
    # so validation must report the existing case artifact as invalid rather
    # than silently treating persistence as a complete project.
    assert path == project.path
    with pytest.raises(ValueError, match="mesh data is missing"):
        project.validate()


@pytest.mark.parametrize(
    "bad",
    [
        123,
        b"channel.cfdx.h5",
        ".cfdx.h5",
        "  .cfdx.h5",
        "a\x00.cfdx.h5",
        "a\ud800.cfdx.h5",
        "",
    ],
)
def test_project_rejects_malformed_paths(bad) -> None:
    with pytest.raises(ValueError):
        Project(bad)


def test_project_rejects_existing_directory(tmp_path: Path) -> None:
    # A directory wearing the canonical suffix is not a case artifact:
    # exists() reported False for it and save() failed deep in HDF5.
    directory = tmp_path / "channel.cfdx.h5"
    directory.mkdir()
    with pytest.raises(ValueError, match="must be a file"):
        Project(directory)
    link = tmp_path / "linked.cfdx.h5"
    link.symlink_to(directory, target_is_directory=True)
    with pytest.raises(ValueError, match="must be a file"):
        Project(link)


@pytest.mark.parametrize(
    "bad",
    [
        # case_io rejects Cc/Cf path text on every save/load/validate, so a
        # Project built around one was a dead artifact that only failed
        # deep inside persistence instead of at this boundary.
        "a\x01b.cfdx.h5",
        "a\nb.cfdx.h5",
        "a\tb.cfdx.h5",
        "a\x7fb.cfdx.h5",
        "a\u202eb.cfdx.h5",
        "a\u200db.cfdx.h5",
        "dir\x01/channel.cfdx.h5",
        # Beyond the 4096-char path bound case_io enforces, and a single
        # over-long component: both used to escape construction as a raw
        # OSError from the exists() stat instead of the ValueError contract.
        "/".join(["d"] * 2100) + "/channel.cfdx.h5",
        "a" * 300 + ".cfdx.h5",
    ],
)
def test_project_rejects_unclean_or_unusable_paths(bad) -> None:
    with pytest.raises(ValueError):
        Project(bad)


def test_project_rejects_pathlike_returning_non_text() -> None:
    class BadPath:
        def __fspath__(self):
            return 123

    with pytest.raises(ValueError, match="string or path"):
        Project(BadPath())


def test_project_rejects_dangling_or_looping_symlink(tmp_path: Path) -> None:
    # exists() is False for both, so they slipped past the directory/FIFO
    # check and save() only failed deep inside HDF5 with FileExistsError.
    dangling = tmp_path / "dangling.cfdx.h5"
    dangling.symlink_to(tmp_path / "target.cfdx.h5")
    with pytest.raises(ValueError, match="must be a file"):
        Project(dangling)
    loop = tmp_path / "loop.cfdx.h5"
    loop.symlink_to(loop)
    with pytest.raises(ValueError, match="must be a file"):
        Project(loop)
