"""Bounded solver output delivery for interactive clients."""

from __future__ import annotations

import math
import threading
import time
import unicodedata
from collections import deque
from collections.abc import Callable

# Same caps as the neighbouring output contracts: the run-center
# transcript keeps at most 4096 lines of 16384 chars, and a wait beyond
# a year is never a real throttle interval (same cap as the watcher
# and the solver runner).
_MAX_LINES = 4096
_MAX_LINE_CHARS = 16384
_MAX_INTERVAL_SECONDS = 31_536_000.0
_UNCLEAN_CATEGORIES = frozenset({"Cc", "Cf", "Cs", "Zl", "Zp"})


def _finite_positive(value: object, name: str) -> float:
    # Exact int/float only: a hostile subclass could raise from
    # __float__ instead of converting (bool is already excluded).
    if type(value) not in (int, float):
        raise TypeError(f"{name} must be a number")
    try:
        number = float(value)
    except OverflowError as exc:
        raise ValueError(f"{name} must be finite and positive") from exc
    if not math.isfinite(number) or number <= 0 or number > _MAX_INTERVAL_SECONDS:
        raise ValueError(f"{name} must be finite and positive")
    return number


def _clean_line(line: str) -> str:
    # Judge and store the real text: a hostile subclass must not raise
    # raw from formatting or hide its real content downstream.
    text = str.__str__(line)
    # Sanitize and bound instead of rejecting: a bidi/control character
    # would spoof the log, and a huge line would flood the client, but
    # raising here would drop the rest of the solver's output stream.
    stored = "".join(
        "\ufffd"
        if unicodedata.category(char) in _UNCLEAN_CATEGORIES and char != "\t"
        else char
        for char in text[:_MAX_LINE_CHARS]
    )
    if len(text) > _MAX_LINE_CHARS:
        stored = stored[: _MAX_LINE_CHARS - 1] + "…"
    return stored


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
        # Exact int only: a hostile subclass could raise from its
        # comparisons or change value between check and use.
        if type(max_lines) is not int:
            raise TypeError("max_lines must be an integer")
        if not 1 <= max_lines <= _MAX_LINES:
            raise ValueError("max_lines must be positive")
        self._emit = emit
        self._interval = _finite_positive(interval, "interval")
        self._max_lines = max_lines
        self._queue: deque[tuple[str, bool]] = deque()
        self._lock = threading.Lock()
        self._last_flush: float | None = None
        self._flushing = False

    def push(self, line: str, is_stderr: bool = False) -> None:
        if not isinstance(line, str):
            raise TypeError("line must be a string")
        if type(is_stderr) is not bool:
            raise TypeError("is_stderr must be a boolean")
        cleaned = _clean_line(line)
        with self._lock:
            # Bounded queue: a producer faster than the flush timer
            # must not grow memory without limit. The oldest undelivered
            # lines go first, like the run-center transcript.
            while len(self._queue) >= _MAX_LINES:
                self._queue.popleft()
            self._queue.append((cleaned, is_stderr))

    def flush(self, now: float | None = None) -> int:
        if now is None:
            moment = time.monotonic()
        elif type(now) not in (int, float):
            raise TypeError("now must be a number")
        else:
            try:
                moment = float(now)
            except OverflowError as exc:
                raise ValueError("now must be finite") from exc
            if not math.isfinite(moment):
                raise ValueError("now must be finite")
        with self._lock:
            # A reentrant or concurrent flush must not bypass the batch
            # bound or interleave batches; the timer retries shortly.
            if self._flushing:
                return 0
            if not self._queue or (
                self._last_flush is not None
                and 0 <= moment - self._last_flush < self._interval
            ):
                return 0
            batch = [
                self._queue.popleft()
                for _ in range(min(self._max_lines, len(self._queue)))
            ]
            self._flushing = True
        delivered = 0
        try:
            for index, (line, is_stderr) in enumerate(batch):
                try:
                    self._emit(line, is_stderr)
                except BaseException:
                    # The failing line may or may not have been
                    # delivered, but the lines after it were not: put
                    # them back at the front instead of dropping them
                    # with the dequeued batch.
                    remaining = batch[index + 1 :]
                    if remaining:
                        with self._lock:
                            self._queue.extendleft(reversed(remaining))
                    raise
                delivered += 1
            return len(batch)
        finally:
            with self._lock:
                self._flushing = False
                # Only a flush that delivered something starts the
                # throttle window; a first-line failure must not make
                # the retry wait out the whole interval.
                if delivered:
                    self._last_flush = moment

    def pending(self) -> int:
        with self._lock:
            return len(self._queue)
