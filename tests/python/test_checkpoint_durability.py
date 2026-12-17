"""Opt-in directory sync for restart metadata; no simulated power-loss claims."""

import errno
import os
import stat

import pytest
from cfdx.checkpoint_durable import CheckpointDurabilityError, save_checkpoint_durable

from cfdx import Checkpoint
from cfdx import checkpoint as cp

pytestmark = pytest.mark.skipif(
    os.name != "posix" or not hasattr(os, "O_DIRECTORY"),
    reason="directory durability protocol is POSIX-only",
)

OLD = Checkpoint(1, 2, 3, 4, 5, 0.5)
NEW = Checkpoint(1, 2, 3, 4, 6, 0.6)


def _observe(monkeypatch, fail=None):
    original_sync, original_replace = os.fsync, os.replace
    calls = []

    def sync(fd):
        stage = "directory" if stat.S_ISDIR(os.fstat(fd).st_mode) else "file"
        calls.append(stage)
        if fail == stage:
            raise OSError(errno.EIO, f"simulated {stage} failure")
        return original_sync(fd)

    def replace(src, dst):
        calls.append("rename")
        if fail == "rename":
            raise OSError(errno.EIO, "simulated rename failure")
        return original_replace(src, dst)

    monkeypatch.setattr(cp.os, "fsync", sync)
    monkeypatch.setattr(cp.os, "replace", replace)
    return calls


def test_durable_checkpoint_flushes_file_then_publishes_then_flushes_directory(
    tmp_path, monkeypatch
):
    path = tmp_path / "checkpoint.json"
    cp.save_checkpoint(OLD, path)
    calls = _observe(monkeypatch)
    save_checkpoint_durable(NEW, path)
    assert calls == ["file", "rename", "directory"]
    assert cp.load_checkpoint(path) == NEW


@pytest.mark.parametrize("fail", ["file", "rename"])
def test_failed_prepublication_durable_checkpoint_preserves_old(
    tmp_path, monkeypatch, fail
):
    path = tmp_path / "checkpoint.json"
    cp.save_checkpoint(OLD, path)
    before = path.read_bytes()
    calls = _observe(monkeypatch, fail)
    with pytest.raises(OSError, match=fail):
        save_checkpoint_durable(NEW, path)
    assert calls == (["file"] if fail == "file" else ["file", "rename"])
    assert path.read_bytes() == before
    assert not list(tmp_path.glob(".checkpoint.json.*.tmp"))


def test_postpublication_sync_failure_reports_unknown_durability(tmp_path, monkeypatch):
    path = tmp_path / "checkpoint.json"
    cp.save_checkpoint(OLD, path)
    calls = _observe(monkeypatch, "directory")
    with pytest.raises(
        CheckpointDurabilityError, match="published.*durability"
    ) as caught:
        save_checkpoint_durable(NEW, path)
    assert caught.value.errno == errno.EIO
    assert calls == ["file", "rename", "directory"]
    assert cp.load_checkpoint(path) == NEW
    assert not list(tmp_path.glob(".checkpoint.json.*.tmp"))


def test_durable_checkpoint_requires_preexisting_directory(tmp_path):
    path = tmp_path / "missing" / "checkpoint.json"
    with pytest.raises(FileNotFoundError):
        save_checkpoint_durable(NEW, path)
    assert not path.parent.exists()


def test_default_preserves_atomic_only_path(tmp_path, monkeypatch):
    path = tmp_path / "missing" / "checkpoint.json"
    calls = _observe(monkeypatch)
    cp.save_checkpoint(NEW, path)
    assert calls == ["file", "rename"]
    assert cp.load_checkpoint(path) == NEW
