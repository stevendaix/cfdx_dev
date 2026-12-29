""" "Headless monitor/probe contracts synchronized to solver iteration/time."""

from __future__ import annotations

import json
import math
import operator
import os
import tempfile
import unicodedata
from bisect import bisect_left
from collections.abc import Mapping
from dataclasses import dataclass, field
from itertools import pairwise
from pathlib import Path

# The live producer (execution controller) stores at most the 4096
# residual names SolverMetrics accepts, plus CFL.
_MAX_VALUES = 4097


@dataclass(frozen=True)
class MonitorSample:
    iteration: int
    time: float
    values: Mapping[str, float]


def _valid_name(value: object, *, allow_spaces: bool = False) -> bool:
    if type(value) is not str or not value or len(value) > 1024:
        return False
    if value != value.strip():
        return False
    if any(
        (character.isspace() and not (allow_spaces and character == " "))
        or unicodedata.category(character) in {"Cc", "Cf", "Cs", "Zl", "Zp"}
        for character in value
    ):
        return False
    try:
        value.encode("utf-8")
    except UnicodeEncodeError:
        return False
    return True


def _validated_iteration(value: object) -> int:
    if isinstance(value, bool):
        raise ValueError("invalid monitor iteration")  # noqa: TRY004
    try:
        iteration = operator.index(value)  # type: ignore[arg-type]
    except Exception:  # noqa: BLE001 - a hostile __index__ is invalid input
        raise ValueError("invalid monitor iteration") from None
    if type(iteration) is not int or not 0 <= iteration <= 2**64 - 1:
        raise ValueError("invalid monitor iteration")
    return iteration


def _validated_number(value: object, label: str) -> float:
    if type(value) not in (int, float):
        raise ValueError(f"invalid monitor {label}")
    try:
        number = float(value)
    except OverflowError:
        raise ValueError(f"invalid monitor {label}") from None
    if not math.isfinite(number):
        raise ValueError(f"invalid monitor {label}")
    # Normalize -0.0 so artifacts never carry a signed zero, as in metrics.
    return 0.0 if number == 0 else number


def _validated_sample(sample: MonitorSample) -> MonitorSample:
    if not isinstance(sample, MonitorSample):
        raise TypeError("sample must be a MonitorSample")
    iteration = _validated_iteration(sample.iteration)
    time_value = _validated_number(sample.time, "time")
    if time_value < 0:
        raise ValueError("invalid monitor time")
    if type(sample.values) is not dict or len(sample.values) > _MAX_VALUES:
        raise ValueError("invalid monitor values")
    raw_values = sample.values
    values: dict[str, float] = {}
    for key, value in raw_values.items():
        if not _valid_name(key):
            raise ValueError("invalid monitor value name")
        values[key] = _validated_number(value, "value")
    return MonitorSample(iteration, time_value, values)


def _validated_series(name: object, samples: object) -> list[MonitorSample]:
    """Validate a whole series at a serialization/lookup boundary.

    Construction deliberately stays a plain container (callers such as
    the convergence diagnostics build malformed series to have them
    rejected downstream), so the contract is enforced where a series
    is persisted or queried instead of emitting invalid JSON.
    """
    if not _valid_name(name, allow_spaces=True):
        raise ValueError("invalid monitor series name")
    if type(samples) not in (list, tuple):
        raise ValueError("invalid monitor series samples")
    validated = [_validated_sample(sample) for sample in samples]
    for previous, current in pairwise(validated):
        if current.iteration < previous.iteration or current.time < previous.time:
            raise ValueError("monitor samples must be monotonic")
    return validated


def _validated_path(path: str | Path) -> Path:
    if type(path) is str:
        raw_path: object = path
    elif isinstance(path, os.PathLike):
        try:
            raw_path = os.fspath(path)
        except Exception:  # noqa: BLE001 - a hostile __fspath__ is invalid input
            raise TypeError("monitor series path must be a string or path") from None
    else:
        raise TypeError("monitor series path must be a string or path")
    if type(raw_path) is not str:
        raise TypeError("monitor series path must be a string or path")
    destination = Path(raw_path)
    if not str(destination) or "\x00" in str(destination):
        raise ValueError("monitor series path must not be empty")
    return destination


@dataclass
class MonitorSeries:
    name: str
    samples: list[MonitorSample]
    # Identity of the sample list append/upsert last validated in full.
    # The execution controller upserts once per solver metrics line, so
    # revalidating the whole archival history on every callback made a
    # run quadratic (2000 upserts took ~20 s). Only the exact list this
    # series produced, unchanged in length and endpoints, is trusted;
    # anything else (prebuilt, replaced, resized) is validated in full,
    # and to_dict/at always validate in full before emitting or answering.
    _validated_list: list[MonitorSample] | None = field(
        default=None, init=False, repr=False, compare=False
    )
    _validated_len: int = field(default=-1, init=False, repr=False, compare=False)
    _validated_first: MonitorSample | None = field(
        default=None, init=False, repr=False, compare=False
    )
    _validated_last: MonitorSample | None = field(
        default=None, init=False, repr=False, compare=False
    )

    def _existing_for_mutation(self) -> list[MonitorSample]:
        if not _valid_name(self.name, allow_spaces=True):
            raise ValueError("invalid monitor series name")
        samples = self.samples
        if (
            type(samples) is list
            and samples is self._validated_list
            and len(samples) == self._validated_len
            and (not samples or samples[0] is self._validated_first)
            and (not samples or samples[-1] is self._validated_last)
        ):
            return list(samples)
        return _validated_series(self.name, samples)

    def _store(self, existing: list[MonitorSample]) -> None:
        self.samples = existing
        self._validated_list = existing
        self._validated_len = len(existing)
        self._validated_first = existing[0] if existing else None
        self._validated_last = existing[-1] if existing else None

    def append(self, sample: MonitorSample) -> None:
        sample = _validated_sample(sample)
        existing = self._existing_for_mutation()
        if existing and (
            sample.iteration < existing[-1].iteration or sample.time < existing[-1].time
        ):
            raise ValueError("monitor samples must be monotonic")
        existing.append(sample)
        self._store(existing)

    def upsert(self, sample: MonitorSample) -> None:
        """Insert a sample in chronological order or merge an existing key.

        Solver stdout and stderr are consumed by independent threads, so their
        callbacks can arrive out of order even though each stream is ordered.
        ``upsert`` therefore keeps the public series ordered instead of treating
        callback arrival order as physical iteration order.
        """
        sample = _validated_sample(sample)
        existing = self._existing_for_mutation()
        key = (sample.iteration, sample.time)
        if existing and key >= (existing[-1].iteration, existing[-1].time):
            # Ordered live callbacks (the common case) merge into or
            # extend the last sample without scanning the history.
            if sample.time < existing[-1].time:
                raise ValueError("monitor samples must be monotonic")
            if key == (existing[-1].iteration, existing[-1].time):
                values = dict(existing[-1].values)
                values.update(sample.values)
                if len(values) > _MAX_VALUES:
                    raise ValueError("invalid monitor values")
                existing[-1] = MonitorSample(
                    existing[-1].iteration, existing[-1].time, values
                )
            else:
                existing.append(sample)
            self._store(existing)
            return
        keys = [(item.iteration, item.time) for item in existing]
        index = bisect_left(keys, key)
        if index < len(existing) and keys[index] == key:
            current = existing[index]
            values = dict(current.values)
            values.update(sample.values)
            if len(values) > _MAX_VALUES:
                raise ValueError("invalid monitor values")
            existing[index] = MonitorSample(current.iteration, current.time, values)
            self._store(existing)
            return
        # Lexicographic insertion keeps iterations ordered, but a sample
        # whose time disagrees with its neighbours would break the same
        # monotonic contract append() and from_dict() enforce (and its own
        # JSON round-trip would then be rejected).
        if index > 0 and sample.time < existing[index - 1].time:
            raise ValueError("monitor samples must be monotonic")
        if index < len(existing) and sample.time > existing[index].time:
            raise ValueError("monitor samples must be monotonic")
        existing.insert(index, sample)
        self._store(existing)

    def to_dict(self) -> dict[str, object]:
        """Return a stable, JSON-serializable monitor representation."""
        samples = _validated_series(self.name, self.samples)
        return {
            "name": self.name,
            "samples": [
                {
                    "iteration": sample.iteration,
                    "time": sample.time,
                    "values": dict(sample.values),
                }
                for sample in samples
            ],
        }

    def write_json(self, path: str | Path) -> Path:
        """Persist the monitor series without losing iteration/time provenance."""
        destination = _validated_path(path)
        if destination.is_dir():
            raise IsADirectoryError(
                f"monitor series path is a directory: {destination}"
            )
        text = (
            json.dumps(self.to_dict(), indent=2, sort_keys=True, allow_nan=False) + "\n"
        )
        destination.parent.mkdir(parents=True, exist_ok=True)
        # Publish atomically: a failed write must not truncate the
        # previously persisted series.
        handle, temporary = tempfile.mkstemp(
            dir=destination.parent, prefix=destination.name + ".", suffix=".tmp"
        )
        try:
            with os.fdopen(handle, "w", encoding="utf-8") as stream:
                stream.write(text)
                stream.flush()
                os.fsync(stream.fileno())
            os.replace(temporary, destination)
        except BaseException:
            try:
                os.unlink(temporary)
            except OSError:
                pass
            raise
        return destination

    @classmethod
    def from_dict(cls, payload: Mapping[str, object]) -> MonitorSeries:
        """Reconstruct a monitor series while applying the normal monotonic contract."""
        if type(payload) is not dict:
            raise ValueError("invalid monitor series payload")
        if set(payload) != {"name", "samples"}:
            raise ValueError("invalid monitor series payload")
        name = payload.get("name")
        raw_samples = payload.get("samples")
        if not _valid_name(name, allow_spaces=True):
            raise ValueError("invalid monitor series name")
        if type(raw_samples) is not list:
            raise ValueError("invalid monitor series samples")
        samples: list[MonitorSample] = []
        for raw in raw_samples:
            if type(raw) is not dict:
                raise ValueError("invalid monitor sample payload")
            if set(raw) != {"iteration", "time", "values"}:
                raise ValueError("invalid monitor sample payload")
            samples.append(
                MonitorSample(
                    raw.get("iteration"),  # type: ignore[arg-type]
                    raw.get("time"),  # type: ignore[arg-type]
                    raw.get("values"),  # type: ignore[arg-type]
                )
            )
        return cls(name, _validated_series(name, samples))

    @classmethod
    def read_json(cls, path: str | Path) -> MonitorSeries:
        """Load a persisted monitor series."""
        source = _validated_path(path)

        def _unique_object(pairs: list[tuple[str, object]]) -> dict[str, object]:
            data: dict[str, object] = {}
            for key, value in pairs:
                if key in data:
                    raise ValueError(f"duplicate monitor series field {key!r}")
                data[key] = value
            return data

        def _reject_constant(value: str) -> object:
            raise ValueError(f"invalid JSON constant: {value}")

        try:
            payload = json.loads(
                source.read_text(encoding="utf-8"),
                object_pairs_hook=_unique_object,
                parse_constant=_reject_constant,
            )
        except RecursionError:
            raise ValueError("monitor series JSON is nested too deeply") from None
        return cls.from_dict(payload)

    def at(self, iteration: int) -> MonitorSample:
        wanted = _validated_iteration(iteration)
        for sample in reversed(_validated_series(self.name, self.samples)):
            if sample.iteration == wanted:
                return sample
        raise KeyError(wanted)
