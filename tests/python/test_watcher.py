import time
from pathlib import Path

from cfdx.watcher import ResultWatcher


def test_result_watcher_detects_file_change(tmp_path: Path) -> None:
    events = []
    watcher = ResultWatcher(tmp_path, lambda: events.append("changed"), interval=0.01)
    watcher.start()
    try:
        (tmp_path / "result.vtu").write_text("data", encoding="utf-8")
        deadline = time.monotonic() + 1.0
        while not events and time.monotonic() < deadline:
            time.sleep(0.01)
        assert events == ["changed"]
    finally:
        watcher.stop()


def test_result_watcher_rejects_invalid_arguments(tmp_path: Path) -> None:
    import math

    import pytest

    for interval in (math.nan, math.inf, True, "0.5", 10**400, 0, -1):
        with pytest.raises(ValueError):
            ResultWatcher(tmp_path, lambda: None, interval=interval)
    with pytest.raises(TypeError):
        ResultWatcher(tmp_path, None)  # type: ignore[arg-type]
    target = tmp_path / "result.vtu"
    target.write_text("data", encoding="utf-8")
    with pytest.raises(ValueError):
        ResultWatcher(target, lambda: None)
    watcher = ResultWatcher(tmp_path, lambda: None, interval=0.01)
    with pytest.raises(ValueError):
        watcher.stop(timeout=math.nan)


def test_result_watcher_survives_callback_failure(tmp_path: Path) -> None:
    calls = []

    def callback() -> None:
        calls.append("changed")
        if len(calls) == 1:
            raise RuntimeError("consumer failed")

    watcher = ResultWatcher(tmp_path, callback, interval=0.01)
    watcher.start()
    try:
        (tmp_path / "a.vtu").write_text("a", encoding="utf-8")
        deadline = time.monotonic() + 1.0
        while not calls and time.monotonic() < deadline:
            time.sleep(0.01)
        assert calls == ["changed"]
        (tmp_path / "b.vtu").write_text("b", encoding="utf-8")
        while len(calls) < 2 and time.monotonic() < deadline:
            time.sleep(0.01)
        assert calls == ["changed", "changed"]
    finally:
        watcher.stop()


def test_result_watcher_detects_size_change_with_same_mtime(tmp_path: Path) -> None:
    import os

    target = tmp_path / "result.vtu"
    target.write_text("x", encoding="utf-8")
    watcher = ResultWatcher(tmp_path, lambda: None, interval=0.01)
    before = watcher._signature_for()
    stat = target.stat()
    target.write_text("much longer", encoding="utf-8")
    os.utime(target, ns=(stat.st_atime_ns, stat.st_mtime_ns))
    assert watcher._signature_for() != before
