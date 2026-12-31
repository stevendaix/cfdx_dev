import json
from pathlib import Path

import h5py
import pytest
from cfdx.case_io import (
    _checkpoint_revision_attributes,
    read_case,
    read_case_with_dat,
    save_case,
    save_case_with_dat,
)
from cfdx.dat_io import DatField, DatRestart, read_dat_restart, write_dat_hdf5
from cfdx.probe import Probe, ProbeField

from cfdx import CFDXSession


def make_session() -> CFDXSession:
    session = CFDXSession()
    session.case.name = "channel"
    session.case.enable("energy")
    session.case.materials["air"] = {
        "density": 1.2,
        "dynamic_viscosity": 1.8e-5,
        "cp": 1005.0,
        "conductivity": 0.026,
    }
    session.case.set_numerics(cfl=2.5, scheme="upwind")
    session.case.set_boundary("inlet", type="inlet", value=1.0)
    session.case.execution.solver = "cfdx-solver"
    session.case.execution.mpi_ranks = 4
    session.case_revision = 7
    session.mesh_revision = 3
    session.physics_revision = 5
    session.numerics_revision = 6
    session.iteration = 120
    session.time = 2.5
    return session


def write_solver_dat(path: Path, restart: DatRestart, *, bind: bool = True) -> Path:
    """Write a solver checkpoint, bound to the case identity by default.

    Only an unbound checkpoint is a usable restart input, so a fixture that
    exercises cell-id remapping has to stamp the same revision attributes the
    canonical save path writes.
    """
    attributes = _checkpoint_revision_attributes(make_session()) if bind else None
    return write_dat_hdf5(path, restart, attributes=attributes)


def test_case_hdf5_roundtrip_preserves_configuration_without_numerical_state(
    tmp_path: Path,
) -> None:
    original = make_session()
    path = save_case(original, tmp_path / "channel.cfdx.h5")

    loaded = read_case(path)

    assert loaded.case.as_dict() == original.case.as_dict()
    assert loaded.case_revision == 7
    assert loaded.mesh_revision == 3
    assert loaded.physics_revision == 5
    assert loaded.numerics_revision == 6
    assert loaded.iteration == 0
    assert loaded.time == pytest.approx(0.0)


def test_case_hdf5_roundtrip_preserves_probe_catalogue(tmp_path: Path) -> None:
    original = make_session()
    original.case.probes = [
        Probe("p_wall", 1.0, 2.0, 3.0, ProbeField.PRESSURE),
        Probe("u_inlet", 0.5, 0.0, 0.0, ProbeField.U_X),
        Probe("mag_sensor", -1.5, 2.5, 0.0, ProbeField.U_MAGNITUDE),
    ]
    path = save_case(original, tmp_path / "channel.cfdx.h5")

    loaded = read_case(path)

    assert loaded.case.probes == original.case.probes
    assert loaded.case.as_dict() == original.case.as_dict()


def test_read_case_without_probe_catalogue_defaults_to_empty(tmp_path: Path) -> None:
    """A case saved before the probe catalogue existed loads cleanly."""
    path = save_case(make_session(), tmp_path / "legacy.cfdx.h5")
    with h5py.File(path, "a") as h5:
        raw = h5["case/config"][()]
        if isinstance(raw, bytes):
            raw = raw.decode("utf-8")
        config = json.loads(raw)
        config.pop("probes", None)
        del h5["case/config"]
        h5.create_dataset(
            "case/config",
            data=json.dumps(config, sort_keys=True, separators=(",", ":")),
        )

    loaded = read_case(path)

    assert loaded.case.probes == []


def test_case_hdf5_contains_no_separate_checkpoint_file(tmp_path: Path) -> None:
    path = save_case(make_session(), tmp_path / "channel.cfdx.h5")

    assert path.is_file()
    assert not path.with_suffix(".json").exists()
    with h5py.File(path, "r") as h5:
        assert "case/config" in h5
        assert "runtime/checkpoint" not in h5
        assert "runtime/restart" not in h5


def test_save_and_read_case_with_dat(tmp_path: Path) -> None:
    source = tmp_path / "solver.dat"
    write_solver_dat(
        source,
        DatRestart(
            version=2,
            cells=1,
            iteration=120,
            time=2.5,
            fields={
                "U": DatField("U", 3, [1.0, 2.0, 3.0]),
                "p": DatField("p", 1, [4.0]),
            },
        ),
    )
    case_path, dat_path = save_case_with_dat(
        make_session(), tmp_path / "channel.cfdx.h5", source
    )

    assert dat_path.name == "channel.dat.h5"
    loaded, loaded_dat = read_case_with_dat(case_path)

    assert loaded.case.as_dict() == make_session().case.as_dict()
    assert loaded.iteration == 120
    assert loaded.time == pytest.approx(2.5)
    assert loaded.field_cell_ids is None
    assert loaded.fields["U"].dimension == 3
    assert loaded.fields["U"].values == [1.0, 2.0, 3.0]
    assert loaded.fields["p"].values == [4.0]
    assert loaded_dat == dat_path
    restart = read_dat_restart(loaded_dat)
    assert restart == read_dat_restart(source)
    with h5py.File(loaded_dat, "r") as h5:
        assert int(h5.attrs["checkpoint_schema_version"]) == 1
        assert int(h5.attrs["case_revision"]) == 7
        assert int(h5.attrs["mesh_revision"]) == 3
        assert int(h5.attrs["physics_revision"]) == 5
        assert int(h5.attrs["numerics_revision"]) == 6


def test_save_case_with_dat_rejects_unusable_paired_target_before_saving(
    tmp_path: Path,
) -> None:
    """The paired DAT target is settled before the case is written.

    A directory or dangling symlink at the canonical ``.dat.h5`` path used
    to surface only after ``save_case`` had already persisted the case,
    leaving a half-paired artifact behind a raw ``OSError``; a symlink (or
    hard link) from the paired path back to the case itself was worse: the
    DAT write truncated the case just saved and replaced it with numerical
    state, destroying the setup artifact.
    """
    source = tmp_path / "solver.dat"
    write_solver_dat(source, DatRestart(2, 1, 12, 0.5, {"p": DatField("p", 1, [1.0])}))

    directory_target = tmp_path / "directory"
    directory_target.mkdir()
    (directory_target / "channel.dat.h5").mkdir()
    with pytest.raises(ValueError, match="paired DAT"):
        save_case_with_dat(make_session(), directory_target / "channel.cfdx.h5", source)
    assert not (directory_target / "channel.cfdx.h5").exists()

    dangling_target = tmp_path / "dangling"
    dangling_target.mkdir()
    (dangling_target / "channel.dat.h5").symlink_to(
        dangling_target / "missing" / "channel.dat.h5"
    )
    with pytest.raises(ValueError, match="paired DAT"):
        save_case_with_dat(make_session(), dangling_target / "channel.cfdx.h5", source)
    assert not (dangling_target / "channel.cfdx.h5").exists()

    future_case = tmp_path / "future-case"
    future_case.mkdir()
    (future_case / "channel.dat.h5").symlink_to(future_case / "channel.cfdx.h5")
    with pytest.raises(ValueError, match="paired DAT"):
        save_case_with_dat(make_session(), future_case / "channel.cfdx.h5", source)
    assert not (future_case / "channel.cfdx.h5").exists()

    for link_name, link in (
        ("symlink", Path.symlink_to),
        ("hardlink", lambda target, case: target.hardlink_to(case)),
    ):
        aliased = tmp_path / link_name
        aliased.mkdir()
        case_path = save_case(make_session(), aliased / "channel.cfdx.h5")
        link(aliased / "channel.dat.h5", case_path)
        with pytest.raises(ValueError, match="paired DAT"):
            save_case_with_dat(make_session(), case_path, source)
        # The pre-existing case must survive untouched and readable.
        assert read_case(case_path).case.name == "channel"


def test_read_case_with_dat_is_independent_of_case_state(tmp_path: Path) -> None:
    source = tmp_path / "solver.dat"
    write_solver_dat(source, DatRestart(2, 1, 120, 2.5, {"p": DatField("p", 1, [1.0])}))
    case_path, dat_path = save_case_with_dat(
        make_session(), tmp_path / "channel.cfdx.h5", source
    )
    loaded, loaded_dat = read_case_with_dat(case_path)
    assert loaded.iteration == 120
    assert loaded.time == pytest.approx(2.5)
    assert loaded_dat == dat_path


def test_read_case_with_dat_requires_paired_dat(tmp_path: Path) -> None:
    case_path = save_case(make_session(), tmp_path / "channel.cfdx.h5")

    with pytest.raises(FileNotFoundError):
        read_case_with_dat(case_path)


def test_save_case_preserves_existing_hdf5_mesh_data(tmp_path: Path) -> None:
    path = tmp_path / "channel.cfdx.h5"
    with h5py.File(path, "w") as h5:
        h5.create_dataset("points", data=[0.0, 1.0, 2.0])

    save_case(make_session(), path)

    with h5py.File(path, "r") as h5:
        assert list(h5["points"][()]) == [0.0, 1.0, 2.0]


def test_read_case_with_dat_remaps_fields_to_case_cell_order(tmp_path: Path) -> None:
    source = tmp_path / "solver.dat"
    write_solver_dat(
        source,
        DatRestart(
            version=2,
            cells=2,
            iteration=9,
            time=0.75,
            fields={
                "U": DatField("U", 3, [10.0, 0.0, 0.0, 20.0, 0.0, 0.0]),
                "p": DatField("p", 1, [100.0, 200.0]),
            },
            cell_ids=(20, 10),
        ),
    )
    case_path = save_case(make_session(), tmp_path / "channel.cfdx.h5")
    with h5py.File(case_path, "a") as h5:
        h5.create_dataset("cell_ids", data=[10, 20])

    loaded, _ = read_case_with_dat(case_path, source)

    assert loaded.field_cell_ids == (10, 20)
    assert loaded.fields["U"].values == [20.0, 0.0, 0.0, 10.0, 0.0, 0.0]
    assert loaded.fields["p"].values == [200.0, 100.0]


def test_read_case_with_dat_rejects_idless_dat_for_identified_mesh(
    tmp_path: Path,
) -> None:
    source = tmp_path / "solver.dat"
    write_solver_dat(
        source,
        DatRestart(
            version=2,
            cells=1,
            iteration=9,
            time=0.75,
            fields={"p": DatField("p", 1, [100.0])},
        ),
    )
    case_path = save_case(make_session(), tmp_path / "channel.cfdx.h5")
    with h5py.File(case_path, "a") as h5:
        h5.create_dataset("cell_ids", data=[0])

    with pytest.raises(ValueError, match="persistent cell ids"):
        read_case_with_dat(case_path, source)


def test_read_case_with_dat_rejects_different_cell_id_sets(tmp_path: Path) -> None:
    source = tmp_path / "solver.dat"
    write_solver_dat(
        source,
        DatRestart(
            version=2,
            cells=2,
            iteration=9,
            time=0.75,
            fields={"p": DatField("p", 1, [100.0, 200.0])},
            cell_ids=(10, 30),
        ),
    )
    case_path = save_case(make_session(), tmp_path / "channel.cfdx.h5")
    with h5py.File(case_path, "a") as h5:
        h5.create_dataset("cell_ids", data=[10, 20])

    with pytest.raises(ValueError, match="missing from checkpoint"):
        read_case_with_dat(case_path, source)


def test_read_case_with_dat_rejects_extra_checkpoint_cell_ids(tmp_path: Path) -> None:
    source = tmp_path / "solver.dat"
    write_solver_dat(
        source,
        DatRestart(
            version=2,
            cells=2,
            iteration=9,
            time=0.75,
            fields={"p": DatField("p", 1, [100.0, 200.0])},
            cell_ids=(10, 30),
        ),
    )
    case_path = save_case(make_session(), tmp_path / "channel.cfdx.h5")
    with h5py.File(case_path, "a") as h5:
        h5.create_dataset("cell_ids", data=[10])

    with pytest.raises(ValueError, match="absent from target mesh"):
        read_case_with_dat(case_path, source)


def test_read_case_with_dat_rejects_unbound_checkpoint(tmp_path: Path) -> None:
    source = tmp_path / "solver.dat.h5"
    write_solver_dat(
        source, DatRestart(2, 1, 12, 0.5, {"p": DatField("p", 1, [1.0])}), bind=False
    )
    case_path = save_case(make_session(), tmp_path / "channel.cfdx.h5")

    with pytest.raises(ValueError, match="unsupported CFDX DAT checkpoint schema"):
        read_case_with_dat(case_path, source)


def test_read_case_with_dat_rejects_missing_revision_metadata(tmp_path: Path) -> None:
    source = tmp_path / "solver.dat.h5"
    attributes = _checkpoint_revision_attributes(make_session())
    del attributes["numerics_revision"]
    write_dat_hdf5(
        source,
        DatRestart(2, 1, 12, 0.5, {"p": DatField("p", 1, [1.0])}),
        attributes=attributes,
    )
    case_path = save_case(make_session(), tmp_path / "channel.cfdx.h5")

    with pytest.raises(ValueError, match="missing compatibility metadata"):
        read_case_with_dat(case_path, source)


def test_read_case_with_dat_rejects_non_integer_revision_metadata(
    tmp_path: Path,
) -> None:
    source = tmp_path / "solver.dat.h5"
    write_solver_dat(source, DatRestart(2, 1, 12, 0.5, {"p": DatField("p", 1, [1.0])}))
    with h5py.File(source, "a") as h5:
        h5.attrs["mesh_revision"] = "not-a-revision"
    case_path = save_case(make_session(), tmp_path / "channel.cfdx.h5")

    with pytest.raises(ValueError, match="non-integer 'mesh_revision' binding"):
        read_case_with_dat(case_path, source)


def test_read_case_with_dat_rejects_incompatible_revisions(tmp_path: Path) -> None:
    source = tmp_path / "solver.dat.h5"
    attributes = _checkpoint_revision_attributes(make_session())
    attributes["physics_revision"] = 99
    write_dat_hdf5(
        source,
        DatRestart(2, 1, 12, 0.5, {"p": DatField("p", 1, [1.0])}),
        attributes=attributes,
    )
    case_path = save_case(make_session(), tmp_path / "channel.cfdx.h5")

    with pytest.raises(ValueError, match="incompatible DAT checkpoint revisions"):
        read_case_with_dat(case_path, source)


def test_read_case_with_dat_rejects_revision_before_reading_numerical_state(
    tmp_path: Path,
) -> None:
    """An incompatible checkpoint must be rejected without its fields parsed."""
    source = tmp_path / "solver.dat.h5"
    attributes = _checkpoint_revision_attributes(make_session())
    attributes["case_revision"] = 99
    write_solver_dat(source, DatRestart(2, 1, 12, 0.5, {"p": DatField("p", 1, [1.0])}))
    with h5py.File(source, "a") as h5:
        for name, value in attributes.items():
            h5.attrs[name] = value
        # Any code path that parsed the numerical state before settling the case
        # identity would trip this cell-count contradiction instead.
        h5.attrs["cells"] = 4
    case_path = save_case(make_session(), tmp_path / "channel.cfdx.h5")

    with pytest.raises(ValueError, match="incompatible DAT checkpoint revisions"):
        read_case_with_dat(case_path, source)


def test_read_case_with_dat_rejects_unsupported_checkpoint_schema(
    tmp_path: Path,
) -> None:
    source = tmp_path / "solver.dat.h5"
    attributes = _checkpoint_revision_attributes(make_session())
    attributes["checkpoint_schema_version"] = 99
    write_dat_hdf5(
        source,
        DatRestart(2, 1, 12, 0.5, {"p": DatField("p", 1, [1.0])}),
        attributes=attributes,
    )
    case_path = save_case(make_session(), tmp_path / "channel.cfdx.h5")

    with pytest.raises(ValueError, match="unsupported CFDX DAT checkpoint schema"):
        read_case_with_dat(case_path, source)


@pytest.mark.parametrize(
    ("attribute", "value"),
    [
        ("case_revision", 7.9),
        ("case_revision", -3),
        ("case_revision", True),
        ("schema_version", 1.9),
        ("schema_version", "abc"),
    ],
)
def test_read_case_rejects_non_integer_identity_attributes(
    tmp_path: Path, attribute: str, value: object
) -> None:
    path = save_case(make_session(), tmp_path / "channel.cfdx.h5")
    with h5py.File(path, "a") as h5:
        h5.attrs[attribute] = value

    with pytest.raises(ValueError):
        read_case(path)


def test_case_pathlike_returning_non_text_uses_value_error_contract(
    tmp_path: Path,
) -> None:
    # Same leak as dat_io: _validate_path/_validate_dat_path accepted any
    # PathLike, then Path() raised a raw TypeError when __fspath__ returned
    # bytes instead of the documented ValueError.
    class BadPath:
        def __fspath__(self) -> bytes:
            return b"channel.cfdx.h5"

    with pytest.raises(ValueError, match="must be a path"):
        read_case(BadPath())
    with pytest.raises(ValueError, match="must be a path"):
        save_case_with_dat(make_session(), tmp_path / "channel.cfdx.h5", BadPath())


def test_case_io_writer_never_persists_unreadable_case_and_reader_fails_closed(
    tmp_path: Path,
) -> None:
    # Writer/reader contract: save_case accepted a name over the reader's
    # 4096-char cap and a configuration over the reader's 64 MiB cap, so a
    # "successful" save produced an artifact read_case then refused. The
    # reader likewise accepted values the writer rejects (1e999 -> inf,
    # integers beyond int64, over-long keys) and leaked RecursionError on
    # deeply nested JSON; hostile subclasses/PathLikes leaked raw errors.
    import os

    long_name = make_session()
    long_name.case.name = "x" * 5000
    path = tmp_path / "long.cfdx.h5"
    with pytest.raises(ValueError):
        save_case(long_name, path)
    assert not path.exists()

    huge = make_session()
    huge.case.physics = {f"k{i}": "y" * (1024 * 1024) for i in range(70)}
    huge_path = tmp_path / "huge.cfdx.h5"
    with pytest.raises(ValueError):
        save_case(huge, huge_path)
    assert not huge_path.exists()

    def craft(name: str, payload: str) -> Path:
        target = save_case(make_session(), tmp_path / name)
        with h5py.File(target, "a") as h5:
            del h5["case/config"]
            h5["case"].create_dataset("config", data=payload)
        return target

    base = json.dumps(
        {
            "name": "c",
            "physics": {},
            "numerics": {},
            "boundaries": {},
            "materials": {},
            "execution": {},
            "probes": [],
        }
    )
    for label, payload in [
        ("inf", base.replace('"physics": {}', '"physics": {"x": 1e999}')),
        ("bigint", base.replace('"physics": {}', f'"physics": {{"x": {10**30}}}')),
        ("longkey", base.replace('"physics": {}', f'"physics": {{"{"k" * 5000}": 1}}')),
        (
            "deep",
            '{"name": "c", "physics": {"x": '
            + "[" * 20000
            + "]" * 20000
            + '}, "numerics": {}, "boundaries": {}, "execution": {}, "probes": []}',
        ),
    ]:
        with pytest.raises(ValueError):
            read_case(craft(f"{label}.cfdx.h5", payload))

    class HostilePath(os.PathLike):
        def __fspath__(self) -> str:
            raise RuntimeError("boom")

    with pytest.raises(ValueError, match="must be a path"):
        read_case(HostilePath())

    class BadInt(int):
        def __le__(self, other: object) -> bool:
            raise RuntimeError("boom")

    hostile = make_session()
    hostile.case_revision = BadInt(3)  # type: ignore[assignment]
    saved = save_case(hostile, tmp_path / "hostile.cfdx.h5")
    assert read_case(saved).case_revision == 3

    loop = tmp_path / "loop.cfdx.h5"
    loop.symlink_to(loop)
    dat = tmp_path / "source.dat.h5"
    dat.write_bytes(b"x")
    with pytest.raises(ValueError):
        save_case_with_dat(make_session(), loop, dat)
