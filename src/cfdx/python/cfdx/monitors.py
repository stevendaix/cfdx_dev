""" "Headless monitor/probe contracts synchronized to solver iteration/time."""

from __future__ import annotations

import json
import math
from bisect import bisect_left
from collections.abc import Mapping
from dataclasses import dataclass
from pathlib import Path


@dataclass(frozen=True)
class MonitorSample:
    iteration: int
    time: float
    values: Mapping[str, float]


def _validated_sample(sample: MonitorSample) -> MonitorSample:
    if not isinstance(sample, MonitorSample):
        raise TypeError("sample must be a MonitorSample")
    iteration = sample.iteration
    if isinstance(iteration, bool) or not isinstance(iteration, int) or iteration < 0:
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
        if not isinstance(key, str) or not key:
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


@dataclass
class MonitorSeries:
    name: str
    samples: list[MonitorSample]

    def append(self, sample: MonitorSample) -> None:
        sample = _validated_sample(sample)
        if self.samples and (
            sample.iteration < self.samples[-1].iteration
            or sample.time < self.samples[-1].time
        ):
            raise ValueError("monitor samples must be monotonic")
        self.samples.append(sample)

    def upsert(self, sample: MonitorSample) -> None:
        """Insert a sample in chronological order or merge an existing key.

        Solver stdout and stderr are consumed by independent threads, so their
        callbacks can arrive out of order even though each stream is ordered.
        ``upsert`` therefore keeps the public series ordered instead of treating
        callback arrival order as physical iteration order.
        """
        sample = _validated_sample(sample)
        key = (sample.iteration, sample.time)
        keys = [(item.iteration, item.time) for item in self.samples]
        index = bisect_left(keys, key)
        if index < len(self.samples) and keys[index] == key:
            current = self.samples[index]
            values = dict(current.values)
            values.update(sample.values)
            self.samples[index] = MonitorSample(current.iteration, current.time, values)
            return
        # Lexicographic insertion keeps iterations ordered, but a sample
        # whose time disagrees with its neighbours would break the same
        # monotonic contract append() and from_dict() enforce (and its own
        # JSON round-trip would then be rejected).
        if index > 0 and sample.time < self.samples[index - 1].time:
            raise ValueError("monitor samples must be monotonic")
        if index < len(self.samples) and sample.time > self.samples[index].time:
            raise ValueError("monitor samples must be monotonic")
        self.samples.insert(index, sample)

    def to_dict(self) -> dict[str, object]:
        """Return a stable, JSON-serializable monitor representation."""
        return {
            "name": self.name,
            "samples": [
                {
                    "iteration": sample.iteration,
                    "time": sample.time,
                    "values": dict(sample.values),
                }
                for sample in self.samples
            ],
        }

    def write_json(self, path: str | Path) -> Path:
        """Persist the monitor series without losing iteration/time provenance."""
        destination = Path(path)
        text = (
            json.dumps(self.to_dict(), indent=2, sort_keys=True, allow_nan=False) + "\n"
        )
        destination.parent.mkdir(parents=True, exist_ok=True)
        destination.write_text(text, encoding="utf-8")
        return destination

    @classmethod
    def from_dict(cls, payload: Mapping[str, object]) -> MonitorSeries:
        """Reconstruct a monitor series while applying the normal monotonic contract."""
        if not isinstance(payload, Mapping):
            raise ValueError("invalid monitor series payload")  # noqa: TRY004
        name = payload.get("name")
        raw_samples = payload.get("samples")
        if not isinstance(name, str) or not name:
            raise ValueError("invalid monitor series name")
        if not isinstance(raw_samples, list):
            raise ValueError("invalid monitor series samples")  # noqa: TRY004
        series = cls(name, [])
        for raw in raw_samples:
            if not isinstance(raw, Mapping):
                raise ValueError("invalid monitor sample payload")  # noqa: TRY004
            series.append(
                MonitorSample(
                    raw.get("iteration"),  # type: ignore[arg-type]
                    raw.get("time"),  # type: ignore[arg-type]
                    raw.get("values"),  # type: ignore[arg-type]
                )
            )
        return series

    @classmethod
    def read_json(cls, path: str | Path) -> MonitorSeries:
        """Load a persisted monitor series."""
        source = Path(path)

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
        for sample in reversed(self.samples):
            if sample.iteration == iteration:
                return sample
        raise KeyError(iteration)
