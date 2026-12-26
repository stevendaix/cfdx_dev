"""Headless-safe result directory change detection."""

from __future__ import annotations

import errno
import math
import os
import threading
from collections.abc import Callable
from pathlib import Path

# A wait beyond a year cannot be honoured by the underlying primitives
# (Event.wait/Thread.join overflow on huge finite timeouts, which used to
# kill the polling thread silently at start) and is never a real polling
# interval or shutdown budget. Same cap as the solver runner.
_MAX_TIMEOUT_SECONDS = 31_536_000.0


def _bounded_seconds(value: float, name: str, *, allow_zero: bool) -> float:
    requirement = "non-negative" if allow_zero else "positive"
    message = f"{name} must be a {requirement} finite number"
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        raise ValueError(message)  # noqa: TRY004
    try:
        number = float(value)
    except OverflowError:
        raise ValueError(message) from None
    if (
        not math.isfinite(number)
        or number < 0
        or (number == 0 and not allow_zero)
        or number > _MAX_TIMEOUT_SECONDS
    ):
        raise ValueError(message)
    return number


class ResultWatcher:
    """Poll a result directory and notify when its signature changes."""

    def __init__(
        self,
        directory: Path,
        callback: Callable[[], None],
        interval: float = 0.5,
    ) -> None:
        if not isinstance(directory, (str, os.PathLike)):
            raise TypeError("directory must be a path")
        raw = os.fspath(directory)
        if not isinstance(raw, str):
            raise TypeError("directory must be a text path")
        if not raw:
            raise ValueError("directory must not be empty")
        # A NUL or lone surrogate can never name a directory; accepting it
        # left a watcher silently polling nothing forever.
        if "\x00" in raw:
            raise ValueError("directory must not contain NUL")
        try:
            raw.encode("utf-8")
        except UnicodeEncodeError:
            raise ValueError("directory must be encodable text") from None
        directory = Path(raw)
        try:
            exists = directory.exists()
            is_directory = directory.is_dir() if exists else False
        except OSError as exc:
            # A component beyond NAME_MAX leaks ENAMETOOLONG from
            # exists(); it can never name a directory to watch.
            if exc.errno != errno.ENAMETOOLONG:
                raise
            raise ValueError("directory must be a directory") from None
        if exists and not is_directory:
            raise ValueError("directory must be a directory")
        if not callable(callback):
            raise TypeError("callback must be callable")
        self.directory = directory
        self.callback = callback
        self.interval = _bounded_seconds(interval, "interval", allow_zero=False)
        self._stop = threading.Event()
        self._thread: threading.Thread | None = None
        self._lock = threading.Lock()
        self._desired_running = False
        self._restart_pending = False
        self._signature: tuple[tuple[str, int, int], ...] = ()

    def _signature_for(self) -> tuple[tuple[str, int, int], ...]:
        entries: list[tuple[str, int, int]] = []
        try:
            paths = list(self.directory.rglob("*"))
        except OSError:
            return self._signature
        for path in paths:
            try:
                if not path.is_file():
                    continue
                stat = path.stat()
                relative = str(path.relative_to(self.directory))
            except (OSError, ValueError):
                # A result file removed or replaced mid-scan is a change
                # the next signature reflects; it must not kill the thread.
                continue
            entries.append((relative, stat.st_mtime_ns, stat.st_size))
        return tuple(sorted(entries))

    def _launch_locked(self) -> None:
        """Start the polling thread; caller must hold ``_lock``."""
        self._signature = self._signature_for()
        self._stop.clear()
        self._thread = threading.Thread(
            target=self._watch, name="cfdx-result-watcher", daemon=True
        )
        self._thread.start()

    def start(self) -> None:
        with self._lock:
            self._desired_running = True
            if self._thread and self._thread.is_alive():
                if self._stop.is_set():
                    # stop() timed out (e.g. a blocked callback) and the
                    # old thread has not exited yet: relaunch when it
                    # does instead of silently losing this start().
                    self._restart_pending = True
                return
            self._launch_locked()

    def _watch(self) -> None:
        try:
            while not self._stop.wait(self.interval):
                signature = self._signature_for()
                if signature != self._signature:
                    self._signature = signature
                    try:
                        self.callback()
                    except Exception:  # noqa: BLE001, S112
                        # A failing consumer must not silently stop
                        # watching; the signature is already updated, so
                        # the same change is not reported again in a
                        # tight loop.
                        continue
        finally:
            with self._lock:
                if self._restart_pending and self._desired_running:
                    self._restart_pending = False
                    self._launch_locked()

    def stop(self, timeout: float = 2.0) -> None:
        # Validate fully before signalling, so a rejected timeout leaves
        # the watcher running instead of half-stopped.
        timeout = _bounded_seconds(timeout, "timeout", allow_zero=True)
        with self._lock:
            self._desired_running = False
            self._restart_pending = False
            self._stop.set()
            thread = self._thread
        if thread and thread is not threading.current_thread():
            thread.join(timeout)
