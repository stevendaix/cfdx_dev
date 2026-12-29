"""Small, dependency-free post-processing readers and reductions."""

from __future__ import annotations

import csv
import math
import os
import re
import stat
import unicodedata
from collections.abc import Iterable, Mapping
from dataclasses import dataclass
from numbers import Real
from pathlib import Path
from types import MappingProxyType

# Same numeric vocabulary as the solver metrics parser: no nan/inf words,
# no Python literal underscores, no hex.
_NUMBER = re.compile(r"[-+]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][-+]?\d+)?")

# Bounds aligned with the neighbouring monitor/session modules: names stay
# safe to store and quote, a point carries a handful of monitors, and a
# flooded file or iterable cannot grow memory without limit.
_MAX_NAME_CHARS = 1024
_MAX_VALUES = 4096
_MAX_POINTS = 1_048_576
_MAX_REDUCED_VALUES = 1_048_576
_MAX_NUMBER_CHARS = 1024
_MAX_PATH_CHARS = 4096
_MAX_COMPONENT_BYTES = 255
_UNCLEAN_CATEGORIES = frozenset({"Cc", "Cf", "Cs", "Zl", "Zp"})


def _finite_real(value: object, label: str) -> float:
    if isinstance(value, bool) or not isinstance(value, Real):
        raise TypeError(f"{label} must be a real number")
    try:
        # Judge int/float subclasses on their stored value through the C
        # slots: a hostile __float__ must not escape as a raw error.
        # Other Real values (Fraction, numpy scalars) convert normally,
        # with any conversion failure reported as invalid input.
        if isinstance(value, float):
            number = float.__float__(value)
        elif isinstance(value, int):
            number = float(int.__int__(value))
        else:
            number = float(value)  # type: ignore[arg-type]
    except Exception:  # noqa: BLE001 - hostile conversion is invalid input
        raise ValueError(f"{label} must be representable as a float") from None
    if not math.isfinite(number):
        raise ValueError(f"{label} must be finite")
    # Normalize -0.0 so artifacts never carry a signed zero.
    return 0.0 if number == 0 else number


def _valid_name(value: object) -> bool:
    # Exact str only: a hostile subclass could raise from strip() instead
    # of validating. Control/format characters, line/paragraph separators
    # and lone surrogates would corrupt the artifacts the name is written
    # to, and a format-character variant (ZWSP, bidi) would alias a
    # distinct monitor.
    return (
        type(value) is str
        and bool(value.strip())
        and len(value) <= _MAX_NAME_CHARS
        and not any(
            unicodedata.category(character) in _UNCLEAN_CATEGORIES
            for character in value
        )
    )


@dataclass(frozen=True)
class MonitorPoint:
    time: float
    values: Mapping[str, float]

    def __post_init__(self) -> None:
        time = _finite_real(self.time, "monitor time")
        if time < 0:
            raise ValueError("monitor time must not be negative")
        if type(self.values) not in (dict, MappingProxyType):
            raise TypeError("monitor values must be a mapping of name to value")
        if len(self.values) > _MAX_VALUES:
            raise ValueError("monitor point has too many values")
        values: dict[str, float] = {}
        # Snapshot the items first so a mapping mutated during validation
        # cannot change what gets stored halfway through.
        for name, value in list(self.values.items()):
            if not _valid_name(name):
                raise ValueError("monitor value names must be clean bounded strings")
            values[name] = _finite_real(value, "monitor value")
        object.__setattr__(self, "time", time)
        # Copy behind a read-only view so the frozen point cannot change
        # through the caller's dict.
        object.__setattr__(self, "values", MappingProxyType(values))


def _parse_number(text: str, label: str) -> float:
    stripped = text.strip()
    # Bound the token before parsing and never echo it: an oversized or
    # unclean token would otherwise flood the error message.
    if len(stripped) > _MAX_NUMBER_CHARS or not _NUMBER.fullmatch(stripped):
        raise ValueError(f"{label} is not a valid number")
    value = float(stripped)
    if not math.isfinite(value):  # e.g. 1e999 overflows to inf
        raise ValueError(f"{label} must be finite")
    return 0.0 if value == 0 else value


def _validated_csv_path(value: object) -> Path:
    """Return ``value`` as a monitor CSV path, or reject it cleanly.

    Same contract as the checkpoint path: hostile text/path-like objects,
    unclean or over-long paths, directories and non-regular files (a FIFO
    blocked forever on ``open``) are rejected before any read.
    """
    if isinstance(value, (bytes, bytearray)) or not isinstance(
        value, (str, os.PathLike)
    ):
        raise TypeError("monitor CSV path must be a path")
    try:
        raw = os.fspath(value)
    except Exception:  # noqa: BLE001 - hostile __fspath__ is invalid input
        raise TypeError("monitor CSV path must be a path") from None
    if not isinstance(raw, str):
        raise ValueError("monitor CSV path must be a non-empty file path")  # noqa: TRY004
    # Judge the stored text through the C slot, not subclass hooks.
    raw = str.__str__(raw)
    if not raw.strip() or "\x00" in raw:
        raise ValueError("monitor CSV path must be a non-empty file path")
    if len(raw) > _MAX_PATH_CHARS:
        raise ValueError("monitor CSV path is too long")
    if any(unicodedata.category(char) in _UNCLEAN_CATEGORIES for char in raw):
        raise ValueError("monitor CSV path must be clean text")
    path = Path(raw)
    if path.name in ("", ".", ".."):
        raise ValueError("monitor CSV path must name a file")
    if any(
        len(part.encode("utf-8")) > _MAX_COMPONENT_BYTES
        for part in path.parts
        if part not in (path.anchor, path.drive)
    ):
        raise ValueError("monitor CSV path component is too long")
    try:
        mode = path.stat().st_mode
    except OSError:
        # Missing or unstat-able: the open itself surfaces the error.
        mode = None
    if mode is not None:
        if stat.S_ISDIR(mode):
            raise ValueError("monitor CSV path is a directory")
        if not stat.S_ISREG(mode):
            raise ValueError("monitor CSV path is not a regular file")
    return path


def read_monitor_csv(path: Path) -> tuple[MonitorPoint, ...]:
    """Read a CSV with a time column and numeric monitor columns."""
    validated = _validated_csv_path(path)
    # O_NONBLOCK + fstat so a FIFO swapped in after validation cannot
    # block the open; utf-8-sig so a BOM does not hide the time column.
    fd = os.open(validated, os.O_RDONLY | getattr(os, "O_NONBLOCK", 0))
    try:
        if not stat.S_ISREG(os.fstat(fd).st_mode):
            raise ValueError("monitor CSV path is not a regular file")
        stream = os.fdopen(fd, newline="", encoding="utf-8-sig")
        fd = -1
    finally:
        if fd >= 0:
            os.close(fd)
    with stream:
        reader = csv.DictReader(stream)
        try:
            fieldnames = reader.fieldnames
            if not fieldnames or "time" not in fieldnames:
                raise ValueError("monitor CSV must contain a time column")
            if len(fieldnames) > _MAX_VALUES + 1:
                raise ValueError("monitor CSV has too many columns")
            if any(not _valid_name(name) for name in fieldnames):
                raise ValueError(
                    "monitor CSV column names must be clean bounded strings"
                )
            if len(set(fieldnames)) != len(fieldnames):
                # DictReader would silently keep only the last duplicate.
                raise ValueError("monitor CSV column names must be unique")
            points: list[MonitorPoint] = []
            for row in reader:
                if len(points) >= _MAX_POINTS:
                    raise ValueError("monitor CSV has too many rows")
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
        except csv.Error as exc:
            # e.g. a field beyond the csv module size limit.
            raise ValueError(f"monitor CSV is not readable CSV: {exc}") from None
    return tuple(points)


def reduce_values(values: Iterable[float]) -> dict[str, float]:
    """Return count, min, max and arithmetic mean for a scalar sequence."""
    if isinstance(values, (str, bytes)):
        raise TypeError("cannot reduce a string; pass an iterable of numbers")
    data: list[float] = []
    try:
        for value in values:
            if len(data) >= _MAX_REDUCED_VALUES:
                raise ValueError("cannot reduce that many values")
            data.append(_finite_real(value, "reduced value"))
    except (TypeError, ValueError):
        raise
    except Exception:  # noqa: BLE001 - hostile iterable is invalid input
        raise TypeError("reduced values must be an iterable of numbers") from None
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
        "mean": 0.0 if mean == 0 else mean,
    }
