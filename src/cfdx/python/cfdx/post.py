"""Small, dependency-free post-processing readers and reductions."""

from __future__ import annotations

import csv
import math
import os
import re
from collections.abc import Iterable, Mapping
from dataclasses import dataclass
from numbers import Real
from pathlib import Path
from types import MappingProxyType

# Same numeric vocabulary as the solver metrics parser: no nan/inf words,
# no Python literal underscores, no hex.
_NUMBER = re.compile(r"[-+]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][-+]?\d+)?")


def _finite_real(value: object, label: str) -> float:
    if isinstance(value, bool) or not isinstance(value, Real):
        raise TypeError(f"{label} must be a real number")
    try:
        number = float(value)
    except (OverflowError, ValueError) as exc:
        raise ValueError(f"{label} must be representable as a float") from exc
    if not math.isfinite(number):
        raise ValueError(f"{label} must be finite")
    return number


@dataclass(frozen=True)
class MonitorPoint:
    time: float
    values: Mapping[str, float]

    def __post_init__(self) -> None:
        time = _finite_real(self.time, "monitor time")
        if time < 0:
            raise ValueError("monitor time must not be negative")
        if not isinstance(self.values, Mapping):
            raise TypeError("monitor values must be a mapping of name to value")
        values: dict[str, float] = {}
        for name, value in self.values.items():
            if not isinstance(name, str) or not name.strip():
                raise ValueError("monitor value names must be non-empty strings")
            values[name] = _finite_real(value, f"monitor value {name!r}")
        object.__setattr__(self, "time", time)
        # Copy behind a read-only view so the frozen point cannot change
        # through the caller's dict.
        object.__setattr__(self, "values", MappingProxyType(values))


def _parse_number(text: str, label: str) -> float:
    stripped = text.strip()
    if not _NUMBER.fullmatch(stripped):
        raise ValueError(f"{label} is not a valid number: {text!r}")
    value = float(stripped)
    if not math.isfinite(value):  # e.g. 1e999 overflows to inf
        raise ValueError(f"{label} must be finite: {text!r}")
    return value


def read_monitor_csv(path: Path) -> tuple[MonitorPoint, ...]:
    """Read a CSV with a time column and numeric monitor columns."""
    if not isinstance(path, (str, os.PathLike)):
        raise TypeError("monitor CSV path must be a path")
    # utf-8-sig so a BOM does not hide the time column.
    with Path(path).open(newline="", encoding="utf-8-sig") as stream:
        reader = csv.DictReader(stream)
        fieldnames = reader.fieldnames
        if not fieldnames or "time" not in fieldnames:
            raise ValueError("monitor CSV must contain a time column")
        if any(not name.strip() for name in fieldnames):
            raise ValueError("monitor CSV column names must not be empty")
        if len(set(fieldnames)) != len(fieldnames):
            # DictReader would silently keep only the last duplicate column.
            raise ValueError("monitor CSV column names must be unique")
        points: list[MonitorPoint] = []
        for row in reader:
            line = reader.line_num
            if None in row:
                raise ValueError(
                    f"monitor CSV line {line} has more fields than the header"
                )
            if any(value is None for value in row.values()):
                raise ValueError(
                    f"monitor CSV line {line} has fewer fields than the header"
                )
            time = _parse_number(row["time"], f"monitor CSV line {line} time")
            if points and time < points[-1].time:
                raise ValueError(
                    f"monitor CSV line {line} time decreases "
                    f"({time} after {points[-1].time})"
                )
            points.append(
                MonitorPoint(
                    time=time,
                    values={
                        key: _parse_number(
                            value, f"monitor CSV line {line} column {key!r}"
                        )
                        for key, value in row.items()
                        if key != "time" and value.strip() != ""
                    },
                )
            )
    return tuple(points)


def reduce_values(values: Iterable[float]) -> dict[str, float]:
    """Return count, min, max and arithmetic mean for a scalar sequence."""
    if isinstance(values, (str, bytes)):
        raise TypeError("cannot reduce a string; pass an iterable of numbers")
    data = tuple(_finite_real(value, "reduced value") for value in values)
    if not data:
        raise ValueError("cannot reduce an empty sequence")
    # Scale by an exact power of two before summing so the mean of large
    # same-sign values (e.g. [1e308, 1e308]) does not overflow to inf.
    largest = max(abs(value) for value in data)
    if largest == 0.0:
        mean = 0.0
    else:
        _, exponent = math.frexp(largest)
        scaled_mean = math.fsum(math.ldexp(value, -exponent) for value in data)
        mean = math.ldexp(scaled_mean / len(data), exponent)
    return {
        "count": float(len(data)),
        "min": min(data),
        "max": max(data),
        "mean": mean,
    }
