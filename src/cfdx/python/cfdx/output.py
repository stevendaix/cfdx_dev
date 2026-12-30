"""Bounded solver output delivery for interactive clients."""

from __future__ import annotations

import math
import threading
import time
from collections import deque
from collections.abc import Callable


def _finite_positive(value: object, name: str) -> float:
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        raise TypeError(f"{name} must be a number")
    try:
        number = float(value)
    except OverflowError as exc:
        raise ValueError(f"{name} must be finite and positive") from exc
    if not math.isfinite(number) or number <= 0:
        raise ValueError(f"{name} must be finite and positive")
    return number


class OutputThrottle:
    """Batch output callbacks so high-volume solver logs do not flood a UI."""

    def __init__(
        self,
        emit: Callable[[str, bool], None],
        interval: float = 0.05,
        max_lines: int = 100,
    ) -> None:
        if not callable(emit):
            raise TypeError("emit must be callable")
        if isinstance(max_lines, bool) or not isinstance(max_lines, int):
            raise TypeError("max_lines must be an integer")
        if max_lines <= 0:
            raise ValueError("max_lines must be positive")
        self._emit = emit
        self._interval = _finite_positive(interval, "interval")
        self._max_lines = max_lines
        self._queue: deque[tuple[str, bool]] = deque()
        self._lock = threading.Lock()
        self._last_flush: float | None = None

    def push(self, line: str, is_stderr: bool = False) -> None:
        if not isinstance(line, str):
            raise TypeError("line must be a string")
        if not isinstance(is_stderr, bool):
            raise TypeError("is_stderr must be a boolean")
        with self._lock:
            self._queue.append((line, is_stderr))

    def flush(self, now: float | None = None) -> int:
        if now is None:
            moment = time.monotonic()
        elif isinstance(now, bool) or not isinstance(now, (int, float)):
            raise TypeError("now must be a number")
        else:
            try:
                moment = float(now)
            except OverflowError as exc:
                raise ValueError("now must be finite") from exc
            if not math.isfinite(moment):
                raise ValueError("now must be finite")
        with self._lock:
            if not self._queue or (
                self._last_flush is not None
                and moment - self._last_flush < self._interval
            ):
                return 0
            batch = [
                self._queue.popleft()
                for _ in range(min(self._max_lines, len(self._queue)))
            ]
            self._last_flush = moment
        for index, (line, is_stderr) in enumerate(batch):
            try:
                self._emit(line, is_stderr)
            except BaseException:
                # The failing line may or may not have been delivered, but
                # the lines after it were not: put them back at the front
                # instead of dropping them with the dequeued batch.
                remaining = batch[index + 1 :]
                if remaining:
                    with self._lock:
                        self._queue.extendleft(reversed(remaining))
                raise
        return len(batch)

    def pending(self) -> int:
        with self._lock:
            return len(self._queue)
