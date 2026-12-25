""" "Headless monitor/probe contracts synchronized to solver iteration/time."""

from __future__ import annotations

import json
import math
import operator
import os
import tempfile
from bisect import bisect_left
from collections.abc import Mapping
from dataclasses import dataclass
from itertools import pairwise
from pathlib import Path


@dataclass(frozen=True)
class MonitorSample:
    iteration: int
    time: float
    values: Mapping[str, float]


def _valid_name(value: object, *, allow_spaces: bool = False) -> bool:
    if not isinstance(value, str) or not value or value != value.strip():
        return False
    if any(
        (character.isspace() and not (allow_spaces and character == " "))
        or ord(character) < 0x20
        or 0x7F <= ord(character) <= 0x9F
        for character in value
    ):
        return False
    try:
        value.encode("utf-8")
    except UnicodeEncodeError:
        return False
    return True


def _validated_sample(sample: MonitorSample) -> MonitorSample:
    if not isinstance(sample, MonitorSample):
        raise TypeError("sample must be a MonitorSample")
    if isinstance(sample.iteration, bool):
        raise ValueError("invalid monitor iteration")  # noqa: TRY004
    try:
        iteration = operator.index(sample.iteration)
    except TypeError:
        raise ValueError("invalid monitor iteration") from None
    if iteration < 0:
        raise ValueError("invalid monitor iteration")
    if isinstance(sample.time, bool) or not isinstance(sample.time, (int, float)):
        raise ValueError("invalid monitor time")  # noqa: TRY004
    try:
        time_value = float(sample.time)
    except OverflowError:
        raise ValueError("invalid monitor time") from None
    if not math.isfinite(time_value) or time_value < 0:
        raise ValueError("invalid monitor time")
    if not isinstance(sample.values, Mapping):
        raise ValueError("invalid monitor values")  # noqa: TRY004
    values: dict[str, float] = {}
    for key, value in sample.values.items():
        if not _valid_name(key):
            raise ValueError("invalid monitor value name")
        if isinstance(value, bool) or not isinstance(value, (int, float)):
            raise ValueError("invalid monitor value")  # noqa: TRY004
        try:
            value_float = float(value)
        except OverflowError:
            raise ValueError("invalid monitor value") from None
        if not math.isfinite(value_float):
            raise ValueError("invalid monitor value")
        values[key] = value_float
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
    if not isinstance(samples, (list, tuple)):
        raise ValueError("invalid monitor series samples")  # noqa: TRY004
    validated = [_validated_sample(sample) for sample in samples]
    for previous, current in pairwise(validated):
        if current.iteration < previous.iteration or current.time < previous.time:
            raise ValueError("monitor samples must be monotonic")
    return validated


def _validated_path(path: str | Path) -> Path:
    if not isinstance(path, (str, os.PathLike)):
        raise TypeError("monitor series path must be a string or path")
    destination = Path(path)
    if not str(destination) or "\x00" in str(destination):
        raise ValueError("monitor series path must not be empty")
    return destination


@dataclass
class MonitorSeries:
    name: str
    samples: list[MonitorSample]

    def append(self, sample: MonitorSample) -> None:
        sample = _validated_sample(sample)
        existing = _validated_series(self.name, self.samples)
        if existing and (
            sample.iteration < existing[-1].iteration or sample.time < existing[-1].time
        ):
            raise ValueError("monitor samples must be monotonic")
        existing.append(sample)
        self.samples = existing

    def upsert(self, sample: MonitorSample) -> None:
        """Insert a sample in chronological order or merge an existing key.

        Solver stdout and stderr are consumed by independent threads, so their
        callbacks can arrive out of order even though each stream is ordered.
        ``upsert`` therefore keeps the public series ordered instead of treating
        callback arrival order as physical iteration order.
        """
        sample = _validated_sample(sample)
        existing = _validated_series(self.name, self.samples)
        key = (sample.iteration, sample.time)
        keys = [(item.iteration, item.time) for item in existing]
        index = bisect_left(keys, key)
        if index < len(existing) and keys[index] == key:
            current = existing[index]
            values = dict(current.values)
            values.update(sample.values)
            existing[index] = MonitorSample(current.iteration, current.time, values)
            self.samples = existing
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
        self.samples = existing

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
        if not isinstance(payload, Mapping):
            raise ValueError("invalid monitor series payload")  # noqa: TRY004
        if set(payload) != {"name", "samples"}:
            raise ValueError("invalid monitor series payload")
        name = payload.get("name")
        raw_samples = payload.get("samples")
        if not _valid_name(name, allow_spaces=True):
            raise ValueError("invalid monitor series name")
        if not isinstance(raw_samples, list):
            raise ValueError("invalid monitor series samples")  # noqa: TRY004
        samples: list[MonitorSample] = []
        for raw in raw_samples:
            if not isinstance(raw, Mapping) or set(raw) != {
                "iteration",
                "time",
                "values",
            }:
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
        if isinstance(iteration, bool):
            raise ValueError("invalid monitor iteration")  # noqa: TRY004
        try:
            wanted = operator.index(iteration)
        except TypeError:
            raise ValueError("invalid monitor iteration") from None
        if wanted < 0:
            raise ValueError("invalid monitor iteration")
        for sample in reversed(_validated_series(self.name, self.samples)):
            if sample.iteration == wanted:
                return sample
        raise KeyError(wanted)
