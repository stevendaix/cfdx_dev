"""Headless-safe result directory change detection."""

from __future__ import annotations

import math
import os
import threading
from collections.abc import Callable
from pathlib import Path


def _positive_finite(value: float, name: str) -> float:
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        raise ValueError(f"{name} must be a positive finite number")  # noqa: TRY004
    try:
        number = float(value)
    except OverflowError:
        raise ValueError(f"{name} must be a positive finite number")
    if not math.isfinite(number) or number <= 0:
        raise ValueError(f"{name} must be a positive finite number")
    return number


class ResultWatcher:
    """Poll a result directory and notify when its signature changes."""

    def __init__(
        self,
        directory: Path,
        callback: Callable[[], None],
        interval: float = 0.5,
    ) -> None:
        if isinstance(directory, (str, os.PathLike)):
            if isinstance(directory, str) and not directory:
                raise ValueError("directory must not be empty")
            directory = Path(directory)
        else:
            raise TypeError("directory must be a path")
        if directory.exists() and not directory.is_dir():
            raise ValueError("directory must be a directory")
        if not callable(callback):
            raise TypeError("callback must be callable")
        self.directory = directory
        self.callback = callback
        self.interval = _positive_finite(interval, "interval")
        self._stop = threading.Event()
        self._thread: threading.Thread | None = None
        self._lock = threading.Lock()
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

    def start(self) -> None:
        with self._lock:
            if self._thread and self._thread.is_alive():
                return
            self._signature = self._signature_for()
            self._stop.clear()
            self._thread = threading.Thread(
                target=self._watch, name="cfdx-result-watcher", daemon=True
            )
            self._thread.start()

    def _watch(self) -> None:
        while not self._stop.wait(self.interval):
            signature = self._signature_for()
            if signature != self._signature:
                self._signature = signature
                try:
                    self.callback()
                except Exception:  # noqa: BLE001, S112
                    # A failing consumer must not silently stop watching;
                    # the signature is already updated, so the same change
                    # is not reported again in a tight loop.
                    continue

    def stop(self, timeout: float = 2.0) -> None:
        if isinstance(timeout, bool) or not isinstance(timeout, (int, float)):
            raise ValueError("timeout must be a non-negative finite number")  # noqa: TRY004
        try:
            timeout = float(timeout)
        except OverflowError:
            raise ValueError("timeout must be a non-negative finite number")
        if not math.isfinite(timeout) or timeout < 0:
            raise ValueError("timeout must be a non-negative finite number")
        self._stop.set()
        thread = self._thread
        if thread and thread is not threading.current_thread():
            thread.join(timeout)
