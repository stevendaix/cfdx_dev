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
# Below a millisecond the polling thread rescans the tree in a busy
# loop (a denormal interval measured over a thousand scans in half a
# second on a near-empty directory); it is never a real poll cadence.
_MIN_INTERVAL_SECONDS = 0.001
# The signature is rebuilt every poll, so materialising an unbounded
# tree listing each time is a memory/time sink on a huge result tree.
# Beyond the cap the signature degrades to a constant sentinel (the
# NUL name can never be a real relative path): changes stop being
# reported while the tree stays oversized instead of the watcher
# growing without bound, and dropping back under the cap is itself a
# signature change. The character cap bounds the stored names too.
_MAX_SIGNATURE_PATHS = 65_536
_MAX_SIGNATURE_CHARS = 8_388_608
_TRUNCATED_SIGNATURE: tuple[tuple[str, int, int], ...] = (
    ("\x00too-many-entries", -1, -1),
)


def _bounded_seconds(value: float, name: str, *, allow_zero: bool) -> float:
    requirement = "non-negative" if allow_zero else "positive"
    message = f"{name} must be a {requirement} finite number"
    # Exact types only: a hostile int/float subclass hook (__float__)
    # used to leak a raw RuntimeError past this boundary.
    if type(value) not in (int, float):
        raise ValueError(message)
    try:
        number = float(value)
    except OverflowError:
        raise ValueError(message) from None
    if (
        not math.isfinite(number)
        or number < 0
        or (number == 0 and not allow_zero)
        or number > _MAX_TIMEOUT_SECONDS
        or (not allow_zero and number < _MIN_INTERVAL_SECONDS)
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
        try:
            raw = os.fspath(directory)
        except Exception:  # noqa: BLE001
            # A hostile __fspath__ must not leak past the boundary.
            raise TypeError("directory must be a path") from None
        if not isinstance(raw, str):
            raise TypeError("directory must be a text path")
        # Judge a str subclass on its stored text, not its hooks.
        raw = str.__str__(raw)
        if len(raw) > 4096:
            raise ValueError("directory must be a directory")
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
        # The thread runs on these validated snapshots: mutating the
        # public attributes afterwards used to kill the polling thread
        # (interval replaced by a string) or silently swallow every
        # change (callback replaced by None).
        self._directory = directory
        self._callback = callback
        self._interval = self.interval
        self._stop = threading.Event()
        self._thread: threading.Thread | None = None
        self._lock = threading.Lock()
        self._desired_running = False
        self._restart_pending = False
        self._signature: tuple[tuple[str, int, int], ...] = ()

    def _signature_for(self) -> tuple[tuple[str, int, int], ...]:
        entries: list[tuple[str, int, int]] = []
        visited = 0
        stored_chars = 0
        try:
            for path in self._directory.rglob("*"):
                visited += 1
                if visited > _MAX_SIGNATURE_PATHS:
                    return _TRUNCATED_SIGNATURE
                try:
                    if not path.is_file():
                        continue
                    stat = path.stat()
                    relative = str(path.relative_to(self._directory))
                except (OSError, ValueError):
                    # A result file removed or replaced mid-scan is a
                    # change the next signature reflects; it must not
                    # kill the thread.
                    continue
                stored_chars += len(relative)
                if stored_chars > _MAX_SIGNATURE_CHARS:
                    return _TRUNCATED_SIGNATURE
                entries.append((relative, stat.st_mtime_ns, stat.st_size))
        except OSError:
            return self._signature
        return tuple(sorted(entries))

    def _launch_locked(self, *, reset_signature: bool = True) -> None:
        """Start the polling thread; caller must hold ``_lock``."""
        if reset_signature:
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
            while not self._stop.wait(self._interval):
                signature = self._signature_for()
                if signature != self._signature:
                    self._signature = signature
                    try:
                        self._callback()
                    except Exception:  # noqa: BLE001, S112
                        # A failing consumer must not silently stop
                        # watching; the signature is already updated, so
                        # the same change is not reported again in a
                        # tight loop.
                        continue
        finally:
            with self._lock:
                # Relaunch when watching was never stopped: a callback
                # raising SystemExit/KeyboardInterrupt (not caught by
                # the Exception guard above) used to kill the thread
                # silently while _desired_running stayed True. The
                # relaunched thread waits a full interval before its
                # first scan, so a persistently dying callback cannot
                # spin. Preserve the last delivered signature on recovery:
                # recomputing it would lose changes during the dying callback.
                # An explicit start after stop still takes a fresh baseline.
                if self._desired_running and (
                    self._restart_pending or not self._stop.is_set()
                ):
                    reset_signature = self._restart_pending
                    self._restart_pending = False
                    self._launch_locked(reset_signature=reset_signature)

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
