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


def test_result_watcher_rejects_unhonourable_timeouts(tmp_path: Path) -> None:
    import pytest

    # Finite but beyond the platform wait primitives: the polling thread
    # used to die with OverflowError at start(), leaving a dead watcher
    # that reported success. Same one-year cap as the solver runner.
    for interval in (31_536_001, 1e308):
        with pytest.raises(ValueError, match="interval"):
            ResultWatcher(tmp_path, lambda: None, interval=interval)
    ResultWatcher(tmp_path, lambda: None, interval=31_536_000)

    events = []
    watcher = ResultWatcher(tmp_path, lambda: events.append("changed"), interval=0.01)
    watcher.start()
    try:
        with pytest.raises(ValueError, match="timeout"):
            watcher.stop(timeout=1e308)
        # Validation happens before signalling: the watcher keeps running.
        (tmp_path / "result.vtu").write_text("data", encoding="utf-8")
        deadline = time.monotonic() + 1.0
        while not events and time.monotonic() < deadline:
            time.sleep(0.01)
        assert events == ["changed"]
    finally:
        watcher.stop()


def test_result_watcher_rejects_unusable_directory(tmp_path: Path) -> None:
    import os

    import pytest

    # NUL / lone-surrogate names can never be a directory; accepting them
    # left a watcher silently polling nothing forever.
    for directory in ("/tmp/\x00results", "/tmp/\ud800results"):
        with pytest.raises(ValueError, match="directory"):
            ResultWatcher(directory, lambda: None)

    class BytesPath(os.PathLike):
        def __fspath__(self) -> bytes:
            return b"/tmp"

    with pytest.raises(TypeError, match="directory"):
        ResultWatcher(BytesPath(), lambda: None)  # type: ignore[arg-type]


def test_result_watcher_restart_after_timed_out_stop(tmp_path: Path) -> None:
    import threading

    started = threading.Event()
    release = threading.Event()
    calls = []

    def callback() -> None:
        calls.append("changed")
        if len(calls) == 1:
            started.set()
            release.wait(2.0)

    watcher = ResultWatcher(tmp_path, callback, interval=0.01)
    watcher.start()
    try:
        (tmp_path / "a.vtu").write_text("a", encoding="utf-8")
        assert started.wait(1.0)
        # The callback is still blocked, so stop() cannot join the thread;
        # a start() issued now must not be silently lost when it exits.
        watcher.stop(timeout=0)
        watcher.start()
        release.set()
        deadline = time.monotonic() + 1.0
        while watcher._stop.is_set() and time.monotonic() < deadline:
            time.sleep(0.01)
        assert not watcher._stop.is_set()
        (tmp_path / "b.vtu").write_text("b", encoding="utf-8")
        while len(calls) < 2 and time.monotonic() < deadline:
            time.sleep(0.01)
        assert calls == ["changed", "changed"]
    finally:
        release.set()
        watcher.stop()


def test_result_watcher_rejects_overlong_directory(tmp_path: Path) -> None:
    import pytest

    # A component beyond NAME_MAX made Path.exists() leak a raw
    # ENAMETOOLONG OSError at construction (uncaught in the GUI window
    # constructor) instead of the watcher's ValueError directory contract.
    with pytest.raises(ValueError, match="directory"):
        ResultWatcher(tmp_path / ("x" * 300), lambda: None)
    with pytest.raises(ValueError, match="directory"):
        ResultWatcher("/tmp/" + "x" * 5000, lambda: None)
    # A merely missing directory stays accepted: it may appear later.
    ResultWatcher(tmp_path / "missing", lambda: None)
