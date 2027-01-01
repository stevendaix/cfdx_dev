import json
from pathlib import Path

import pytest
from cfdx.checkpoint import CHECKPOINT_SCHEMA_VERSION, load_checkpoint, save_checkpoint

from cfdx import Checkpoint


def test_checkpoint_roundtrip(tmp_path: Path) -> None:
    original = Checkpoint(2, 3, 4, 5, 120, 1.25)
    path = tmp_path / "checkpoint.json"
    save_checkpoint(original, path)
    assert load_checkpoint(path) == original
    assert json.loads(path.read_text())["schema_version"] == CHECKPOINT_SCHEMA_VERSION


def test_checkpoint_schema_is_strict(tmp_path: Path) -> None:
    path = tmp_path / "bad.json"
    path.write_text("{}")
    with pytest.raises(ValueError, match="fields"):
        load_checkpoint(path)


def test_checkpoint_rejects_unsupported_schema_version(tmp_path: Path) -> None:
    path = tmp_path / "bad.json"
    path.write_text(
        json.dumps(
            {
                "schema_version": 99,
                "case_revision": 0,
                "mesh_revision": 0,
                "physics_revision": 0,
                "numerics_revision": 0,
                "iteration": 0,
                "time": 0.0,
            }
        )
    )
    with pytest.raises(ValueError, match="schema version"):
        load_checkpoint(path)


@pytest.mark.parametrize(
    "field",
    [
        "case_revision",
        "mesh_revision",
        "physics_revision",
        "numerics_revision",
        "iteration",
    ],
)
def test_checkpoint_rejects_negative_integer_metadata(
    tmp_path: Path, field: str
) -> None:
    payload = {
        "schema_version": CHECKPOINT_SCHEMA_VERSION,
        "case_revision": 0,
        "mesh_revision": 0,
        "physics_revision": 0,
        "numerics_revision": 0,
        "iteration": 0,
        "time": 0.0,
    }
    payload[field] = -1
    path = tmp_path / "bad.json"
    path.write_text(json.dumps(payload))
    with pytest.raises(ValueError, match="non-negative"):
        load_checkpoint(path)


@pytest.mark.parametrize("time_value", ["nan", "inf", "-inf"])
def test_checkpoint_rejects_non_finite_time(tmp_path: Path, time_value: str) -> None:
    path = tmp_path / "bad.json"
    path.write_text(
        json.dumps(
            {
                "schema_version": CHECKPOINT_SCHEMA_VERSION,
                "case_revision": 0,
                "mesh_revision": 0,
                "physics_revision": 0,
                "numerics_revision": 0,
                "iteration": 0,
                "time": time_value,
            }
        )
    )
    with pytest.raises(ValueError, match="time"):
        load_checkpoint(path)


def test_checkpoint_publish_failure_preserves_previous_checkpoint(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    path = tmp_path / "checkpoint.json"
    original = Checkpoint(1, 2, 3, 4, 5, 0.5)
    save_checkpoint(original, path)

    def fail_replace(_source: str, _destination: Path) -> None:
        raise OSError("simulated publish failure")

    monkeypatch.setattr("cfdx.checkpoint.os.replace", fail_replace)
    with pytest.raises(OSError, match="publish"):
        save_checkpoint(Checkpoint(6, 7, 8, 9, 10, 1.0), path)

    assert load_checkpoint(path) == original
    assert not list(tmp_path.glob(".checkpoint.json.*.tmp"))


def test_checkpoint_rejects_duplicate_fields(tmp_path: Path) -> None:
    path = tmp_path / "bad.json"
    path.write_text(
        '{"schema_version": 99, "schema_version": 1, "case_revision": 0,'
        ' "mesh_revision": 0, "physics_revision": 0, "numerics_revision": 0,'
        ' "iteration": 0, "time": 0.0}'
    )
    with pytest.raises(ValueError, match="duplicate"):
        load_checkpoint(path)


@pytest.mark.parametrize("time_value", [-1.0, 10**400])
def test_checkpoint_rejects_negative_or_unrepresentable_time(
    tmp_path: Path, time_value: object
) -> None:
    path = tmp_path / "bad.json"
    path.write_text(
        json.dumps(
            {
                "schema_version": CHECKPOINT_SCHEMA_VERSION,
                "case_revision": 0,
                "mesh_revision": 0,
                "physics_revision": 0,
                "numerics_revision": 0,
                "iteration": 0,
                "time": time_value,
            }
        )
    )
    with pytest.raises(ValueError, match="time"):
        load_checkpoint(path)
    with pytest.raises(ValueError, match="time"):
        save_checkpoint(Checkpoint(0, 0, 0, 0, 0, time_value), path)  # type: ignore[arg-type]


def test_checkpoint_rejects_deeply_nested_json(tmp_path: Path) -> None:
    path = tmp_path / "bad.json"
    path.write_text("[" * 10000 + "]" * 10000)
    with pytest.raises(ValueError, match="nested"):
        load_checkpoint(path)


def test_save_checkpoint_rejects_non_checkpoint_without_creating_dirs(
    tmp_path: Path,
) -> None:
    path = tmp_path / "a" / "b" / "checkpoint.json"
    with pytest.raises(TypeError, match="Checkpoint"):
        save_checkpoint({"time": 0.0}, path)  # type: ignore[arg-type]
    assert not (tmp_path / "a").exists()


def test_save_checkpoint_validates_before_creating_dirs(tmp_path: Path) -> None:
    path = tmp_path / "a" / "b" / "checkpoint.json"
    with pytest.raises(ValueError, match="time"):
        save_checkpoint(Checkpoint(0, 0, 0, 0, 0, -1.0), path)
    assert not (tmp_path / "a").exists()


def test_checkpoint_path_rejects_hostile_text_and_pathlike(tmp_path: Path) -> None:
    import os

    class EvilStr(str):
        def strip(self, *args: object) -> str:
            raise RuntimeError("evil strip")

    class EvilPath(os.PathLike):  # type: ignore[type-arg]
        def __fspath__(self) -> str:
            raise RuntimeError("evil fspath")

    checkpoint = Checkpoint(1, 2, 3, 4, 5, 0.5)
    # Hostile str hooks are bypassed via the C slot: the stored text is
    # judged and used, never the subclass methods.
    save_checkpoint(checkpoint, EvilStr(str(tmp_path / "cp.json")))  # type: ignore[arg-type]
    assert load_checkpoint(tmp_path / "cp.json") == checkpoint
    with pytest.raises((TypeError, ValueError), match="checkpoint path"):
        load_checkpoint(EvilPath())  # type: ignore[arg-type]


@pytest.mark.parametrize(
    "name", ["evil\u202e.json", "evil\nname.json", "x" * 300 + ".json"]
)
def test_checkpoint_path_rejects_unclean_or_overlong_names(
    tmp_path: Path, name: str
) -> None:
    with pytest.raises(ValueError, match="checkpoint path"):
        save_checkpoint(Checkpoint(1, 2, 3, 4, 5, 0.5), tmp_path / name)
    with pytest.raises(ValueError, match="checkpoint path"):
        load_checkpoint(tmp_path / name)


def test_checkpoint_roundtrip_at_name_max(tmp_path: Path) -> None:
    import os

    name_max = os.pathconf(tmp_path, "PC_NAME_MAX")
    path = tmp_path / ("x" * (name_max - 5) + ".json")
    original = Checkpoint(2, 3, 4, 5, 120, 1.25)
    save_checkpoint(original, path)
    assert load_checkpoint(path) == original


def test_checkpoint_rejects_non_regular_file(tmp_path: Path) -> None:
    import os

    if not hasattr(os, "mkfifo"):
        pytest.skip("mkfifo unavailable")
    fifo = tmp_path / "cp.json"
    os.mkfifo(fifo)
    with pytest.raises(ValueError, match="regular file"):
        load_checkpoint(fifo)
    with pytest.raises(ValueError, match="regular file"):
        save_checkpoint(Checkpoint(1, 2, 3, 4, 5, 0.5), fifo)
    assert fifo.exists()


def test_save_checkpoint_normalizes_hostile_numeric_subclasses(
    tmp_path: Path,
) -> None:
    class EvilInt(int):
        def __lt__(self, other: object) -> bool:
            raise RuntimeError("evil lt")

        def __gt__(self, other: object) -> bool:
            raise RuntimeError("evil gt")

    class EvilFloat(float):
        def __float__(self) -> float:
            raise RuntimeError("evil float")

    checkpoint = Checkpoint(1, 2, 3, 4, 5, 0.5)
    object.__setattr__(checkpoint, "iteration", EvilInt(5))
    object.__setattr__(checkpoint, "time", EvilFloat(0.5))
    path = tmp_path / "cp.json"
    save_checkpoint(checkpoint, path)
    assert load_checkpoint(path) == Checkpoint(1, 2, 3, 4, 5, 0.5)


def test_save_checkpoint_requires_exact_checkpoint_type(tmp_path: Path) -> None:
    class SubCheckpoint(Checkpoint):
        pass

    with pytest.raises(TypeError, match="Checkpoint"):
        save_checkpoint(SubCheckpoint(1, 2, 3, 4, 5, 0.5), tmp_path / "cp.json")
    assert not list(tmp_path.iterdir())
