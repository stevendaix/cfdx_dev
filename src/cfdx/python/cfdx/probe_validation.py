"""Quantitative point-probe validation contracts for GUI post-processing."""

from __future__ import annotations

import json
import math
import operator
import os
import re
import unicodedata
from collections.abc import Iterable, Mapping, Sequence
from dataclasses import dataclass
from numbers import Integral, Real
from pathlib import Path

# Schema written by the native probe exporter (`cfdx::io::write_probe_csv`) and
# read back here, so a file produced by a solver run is consumable by the
# application layer without a translation step.
PROBE_CSV_MAGIC = "cfdx-probe-csv"
PROBE_CSV_VERSION = 1
_PROBE_CSV_COLUMNS = ("probe", "iteration", "time", "value")
_MAX_ITERATION = 2**64 - 1  # native size_t iteration counter


def _checked_probe_path(value: object, label: str) -> Path:
    """Validate a probe file path under the Project ValueError contract.

    The application facade already checks these paths, but direct access
    wrapped them in a bare ``Path()``: ``""`` became ``"."``
    (IsADirectoryError for the cwd), a blank path silently created a file
    named ``"   "``, control/format-character names were written and read
    back, and int/bytes/exotic PathLike results, lone surrogates and
    over-long paths leaked a raw TypeError/UnicodeEncodeError/OSError.
    Resolve ``os.fspath`` exactly once; exact ``str`` only, so a hostile
    subclass cannot crash validation itself. The clean-text rules mirror
    ``Project._checked_path``.
    """
    if isinstance(value, (str, os.PathLike)):
        try:
            raw = os.fspath(value)
        except TypeError:
            raise ValueError(f"{label} must be a string or path") from None
    else:
        raise ValueError(f"{label} must be a string or path")  # noqa: TRY004
    if type(raw) is not str:
        raise ValueError(f"{label} must be a string or path")
    if not raw.strip():
        raise ValueError(f"{label} must be a non-empty string path")
    if len(raw) > 4096:
        raise ValueError(f"{label} is too long")
    if any(unicodedata.category(char) in {"Cc", "Cf", "Cs"} for char in raw):
        raise ValueError(f"{label} must be clean text")
    return Path(raw)


def _checked_label(value: object, label: str) -> str:
    """Return a probe name/field/unit as clean exact text.

    Only comma/CR/LF were rejected before, so a name or field containing
    a vertical tab, NEL or line separator was written to CSV but split
    into two lines by the reader (unreadable round-trip), a lone
    surrogate raised a raw UnicodeEncodeError on CSV write and produced
    a lone-surrogate JSON escape, and other control/format characters
    built series the probe definition, live stream and plot layers all
    reject. Exact ``str`` only, so a hostile subclass cannot crash
    validation itself.
    """
    if type(value) is not str:
        raise TypeError(f"probe {label} must be a string")
    if any(
        unicodedata.category(char) in {"Cc", "Cf", "Cs"} or char in "\u2028\u2029"
        for char in value
    ):
        raise ValueError(f"probe {label} must be clean text: {value!r}")
    return value


def _finite_float(value: object, label: str) -> float:
    """Return ``value`` as a finite float, rejecting disguised/non-numeric data.

    Booleans, strings and integers too large for a double previously slipped
    through (or raised a raw ``OverflowError``/``TypeError`` from ``math``),
    so every numeric entry point funnels through here.
    """
    # No ``{value!r}`` in these messages: a hostile __repr__ must not
    # crash validation itself, and a hostile __float__ must surface as
    # the documented TypeError/ValueError, not a raw RuntimeError.
    if isinstance(value, bool) or not isinstance(value, Real):
        raise TypeError(f"{label} must be a finite number")
    try:
        result = float(value)
    except Exception as exc:  # hostile __float__ is invalid input
        raise ValueError(f"{label} must be a finite number") from exc
    if not math.isfinite(result):
        raise ValueError(f"{label} must be finite")
    return result


def _iteration(value: object, label: str = "probe iteration") -> int:
    if isinstance(value, bool) or not isinstance(value, Integral):
        raise TypeError(f"{label} must be a non-negative integer")
    try:
        result = operator.index(value)
    except Exception as exc:  # hostile __index__ is invalid input
        raise TypeError(f"{label} must be a non-negative integer") from exc
    if result < 0:
        raise ValueError(f"{label} must be non-negative")
    if result > _MAX_ITERATION:
        # The native counter is a size_t (the live stream and plot layers
        # already bound it); a larger iteration cannot round-trip through
        # the native schema and crashes CSV/JSON serialization once it
        # exceeds the integer string-conversion limit.
        raise ValueError(f"{label} exceeds the native size_t range")
    return result


@dataclass(frozen=True)
class ProbeSample:
    iteration: int
    time: float
    value: float

    def __post_init__(self) -> None:
        # Normalize once so writers never serialize ``True``/``1.5``/``"1"``
        # iterations or non-finite times/values that the reader then rejects.
        object.__setattr__(self, "iteration", _iteration(self.iteration))
        object.__setattr__(
            self, "time", _finite_float(self.time, "probe sample time (non-finite)")
        )
        object.__setattr__(
            self,
            "value",
            _finite_float(self.value, "probe sample value (non-finite)"),
        )


@dataclass(frozen=True)
class ProbeSeries:
    name: str
    point: tuple[float, ...]
    samples: tuple[ProbeSample, ...]
    field: str | None = None
    unit: str | None = None

    def __post_init__(self) -> None:
        if type(self.name) is not str:
            raise TypeError("probe name must be a string")
        if not self.name:
            raise ValueError("probe name must not be empty")
        if any(character in self.name for character in ",\r\n"):
            raise ValueError(
                f"probe name must not contain a comma or newline: {self.name!r}"
            )
        _checked_label(self.name, "name")
        for label, text in (("field", self.field), ("unit", self.unit)):
            if text is not None:
                _checked_label(text, label)
        # A Mapping iterates its keys, so {0: x, 1: y, 2: z} silently
        # became the coordinates (0, 1, 2); bytearray iterates byte
        # values. Both are rejected like str/bytes (the reference check
        # already rejected Mapping).
        if isinstance(self.point, (str, bytes, bytearray, Mapping)) or not isinstance(
            self.point, Iterable
        ):
            raise TypeError("probe point must be a sequence of coordinates")
        # Copy into an immutable tuple of floats: a caller-owned list must
        # not alias into the frozen series, and bool/huge coordinates must
        # not reach the CSV/JSON writers.
        object.__setattr__(
            self,
            "point",
            tuple(
                _finite_float(coordinate, "probe coordinate (non-finite)")
                for coordinate in self.point
            ),
        )
        if isinstance(self.samples, (str, bytes, bytearray, Mapping)) or not isinstance(
            self.samples, Iterable
        ):
            raise TypeError("probe samples must be a sequence of ProbeSample")
        samples = tuple(self.samples)
        if any(not isinstance(sample, ProbeSample) for sample in samples):
            raise TypeError("probe samples must be ProbeSample instances")
        object.__setattr__(self, "samples", samples)

    def validate_monotonic(self) -> None:
        """Require samples to be ordered by iteration and by physical time.

        Iteration ordering is the structural contract: a probe history is a
        sequence of samples indexed by iteration, so duplicate or out-of-order
        iterations are rejected. Physical time must move in the same direction
        as iteration, because a solver that rewinds the clock between two
        successive iterations would be emitting an inconsistent history.
        """
        # Re-check the sample contract: NaN comparisons are always false, so
        # a NaN time/iteration would otherwise pass as "monotonic".
        for sample in self.samples:
            _iteration(sample.iteration)
            _finite_float(sample.time, "probe sample time (non-finite)")
            _finite_float(sample.value, "probe sample value (non-finite)")
        for a, b in zip(self.samples, self.samples[1:]):
            if b.iteration <= a.iteration:
                raise ValueError(
                    "probe samples must be strictly monotonic in iteration"
                )
            if b.time < a.time:
                raise ValueError("probe samples must be monotonic in time")

    def _reference_values(self, reference: Sequence[float]) -> tuple[float, ...]:
        if isinstance(reference, (str, bytes, bytearray, Mapping)) or not isinstance(
            reference, Iterable
        ):
            raise TypeError("reference must be a sequence of finite numbers")
        values = tuple(
            _finite_float(expected, "reference value (non-finite)")
            for expected in reference
        )
        if len(values) != len(self.samples):
            raise ValueError("reference and probe sample lengths differ")
        return values

    def max_relative_error(self, reference: Sequence[float]) -> float:
        values = self._reference_values(reference)
        self.validate_monotonic()
        maximum = 0.0
        for sample, expected in zip(self.samples, values):
            scale = max(abs(expected), 1.0)
            maximum = max(maximum, abs(sample.value - expected) / scale)
        return maximum

    def validate_against(
        self, reference: Sequence[float], *, atol: float = 1e-12, rtol: float = 1e-8
    ) -> float:
        # A NaN/infinite/negative tolerance silently passes (or fails) every
        # comparison, so tolerances must be finite and non-negative.
        atol_value = _finite_float(atol, "atol")
        rtol_value = _finite_float(rtol, "rtol")
        if atol_value < 0 or rtol_value < 0:
            raise ValueError("probe validation tolerances must be non-negative")
        values = self._reference_values(reference)
        error = self.max_relative_error(values)
        for sample, expected in zip(self.samples, values):
            if abs(sample.value - expected) > atol_value + rtol_value * abs(expected):
                raise ValueError(
                    f"probe {self.name!r} exceeds tolerance at iteration {sample.iteration}"
                )
        return error


def _format_probe_csv_value(value: float) -> str:
    """Canonical probe-CSV float token shared with the C++ writer.

    ``repr(float)`` yields the shortest representation that round-trips exactly,
    using Python notation (decimal for 10^-4 <= |v| < 10^16, scientific
    otherwise, with a trailing ``.0`` for integer magnitudes). The C++ writer
    reproduces this verbatim, so the two implementations emit byte-identical
    values. See ``CANONICAL_FLOATS`` / ``test_canonical_float_format_matches_cpp``.
    """
    return repr(_finite_float(value, "probe CSV value (non-finite)"))


def _format_probe_metadata_line(
    name: str, point: Sequence[float], field: str, unit: str
) -> str:
    """Serialize a ``# probe`` metadata line byte-for-byte with the C++ writer."""
    coords = ",".join(_format_probe_csv_value(coordinate) for coordinate in point)
    return f"# probe {name} at {coords} field={field} unit={unit}"


def _parse_probe_metadata_line(
    body: str,
) -> tuple[str, tuple[float, float, float], str, str] | None:
    """Parse the text after the leading ``#`` of a ``# probe`` metadata line.

    Returns ``(name, (x, y, z), field, unit)`` or ``None`` for anything that does
    not match the ``# probe <name> at <x>,<y>,<z> field=<f> unit=<u>`` schema.
    """
    prefix = "probe "
    if not body.startswith(prefix):
        return None
    rest = body[len(prefix) :]
    field_key = " field="
    unit_key = " unit="
    field_index = rest.rfind(field_key)
    unit_index = rest.rfind(unit_key)
    if field_index == -1 or unit_index == -1 or unit_index < field_index:
        return None
    unit = rest[unit_index + len(unit_key) :]
    field = rest[field_index + len(field_key) : unit_index]
    head = rest[:field_index]
    at_key = " at "
    at_index = head.rfind(at_key)
    if at_index == -1:
        return None
    name = head[:at_index]
    coords = head[at_index + len(at_key) :].split(",")
    if not name or not field or not unit or len(coords) != 3:
        return None
    point = tuple(_parse_csv_float(coordinate) for coordinate in coords)
    if any(coordinate is None for coordinate in point):
        return None
    return name, point, field, unit  # type: ignore[return-value]


_CSV_FLOAT = re.compile(r"-?[0-9]+(?:\.[0-9]+)?(?:[eE][+-]?[0-9]+)?\Z")
_CSV_ITERATION = re.compile(r"[0-9]+\Z")


def _parse_csv_float(token: str) -> float | None:
    """Parse a canonical numeric token, rejecting ``nan``/``1_0``/``+1``/spaces."""
    if not _CSV_FLOAT.fullmatch(token):
        return None
    value = float(token)
    return value if math.isfinite(value) else None


def _materialize_series(
    series: Sequence[ProbeSeries], kind: str
) -> tuple[ProbeSeries, ...]:
    """Copy ``series`` once so generators cannot lose metadata on a second pass."""
    if isinstance(series, (str, bytes, bytearray, Mapping)) or not isinstance(
        series, Iterable
    ):
        raise TypeError(f"probe {kind} export requires a sequence of probe series")
    materialized = tuple(series)
    if any(not isinstance(probe, ProbeSeries) for probe in materialized):
        raise TypeError(f"probe {kind} export requires ProbeSeries instances")
    if not materialized:
        raise ValueError(f"probe {kind} export requires at least one probe series")
    return materialized


def write_probe_csv(path: str | Path, series: Sequence[ProbeSeries]) -> Path:
    """Write probe series as the native probe CSV schema.

    Rows are ordered by probe name then iteration, matching
    ``cfdx::io::write_probe_csv``, so the same run produces the same bytes from
    either language.
    """
    destination = _checked_probe_path(path, "probe export path")
    materialized = _materialize_series(series, "CSV")

    rows: list[tuple[str, int, float, float]] = []
    seen_names: set[str] = set()
    for probe in materialized:
        if probe.name.startswith("#"):
            # A data row starting with '#' would be read back as a comment,
            # silently dropping every sample of this probe.
            raise ValueError(f"probe name must not start with '#': {probe.name!r}")
        if probe.name in seen_names:
            raise ValueError(f"probe names must be unique: {probe.name!r}")
        seen_names.add(probe.name)
        if not probe.samples:
            # The CSV schema has no row for an empty probe, so it would
            # silently disappear (or leave an unreadable header-only file).
            raise ValueError(f"probe {probe.name!r} has no samples to export")
        has_metadata = (
            bool(probe.point) or probe.field is not None or probe.unit is not None
        )
        if has_metadata and (
            len(probe.point) != 3 or not probe.field or not probe.unit
        ):
            raise ValueError(
                f"probe {probe.name!r} has incomplete metadata; expected "
                "three coordinates, field, and unit"
            )
        if has_metadata and any(
            text != text.strip() or any(c in text for c in "\r\n")
            for text in (probe.field or "", probe.unit or "")
        ):
            # Newlines would inject extra rows; surrounding whitespace is
            # stripped by the metadata-line reader, breaking the round-trip.
            raise ValueError(
                f"probe {probe.name!r} field/unit must not contain newlines "
                "or surrounding whitespace"
            )
        seen_iterations: set[int] = set()
        history: list[ProbeSample] = []
        for sample in probe.samples:
            if sample.iteration in seen_iterations:
                raise ValueError(
                    f"probe {probe.name!r} has duplicate iteration {sample.iteration}"
                )
            seen_iterations.add(sample.iteration)
            history.append(sample)
            rows.append((probe.name, sample.iteration, sample.time, sample.value))
        # Validate the same iteration-ordered history that will be serialized.
        # Sort a copy so callers may provide samples in arbitrary input order.
        ordered_history = sorted(history, key=lambda sample: sample.iteration)
        ProbeSeries(
            probe.name,
            probe.point,
            tuple(ordered_history),
            field=probe.field,
            unit=probe.unit,
        ).validate_monotonic()
    rows.sort(key=lambda row: (row[0], row[1]))

    lines = [
        f"# {PROBE_CSV_MAGIC} v{PROBE_CSV_VERSION}",
        "# columns: " + ",".join(_PROBE_CSV_COLUMNS),
    ]
    by_name: dict[str, ProbeSeries] = {probe.name: probe for probe in materialized}
    sampled_names = sorted({row[0] for row in rows})
    for name in sampled_names:
        probe = by_name.get(name)
        if (
            probe is not None
            and probe.point
            and probe.field is not None
            and probe.unit is not None
        ):
            lines.append(
                _format_probe_metadata_line(name, probe.point, probe.field, probe.unit)
            )
    for name, iteration, time_value, value in rows:
        lines.append(
            f"{name},{iteration},{_format_probe_csv_value(time_value)},"
            f"{_format_probe_csv_value(value)}"
        )
    destination.parent.mkdir(parents=True, exist_ok=True)
    destination.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return destination


def write_probe_json(
    path: str | Path,
    series: Sequence[ProbeSeries],
    *,
    max_samples_per_probe: int | None = None,
) -> Path:
    """Write a versioned JSON snapshot of probe series and their metadata."""
    destination = _checked_probe_path(path, "probe export path")
    materialized = _materialize_series(series, "JSON")
    # Convert through __index__ exactly once: comparing/int()-ing the raw
    # value let a hostile Integral subclass crash validation with a raw
    # RuntimeError/TypeError instead of the documented ValueError.
    max_samples: int | None = None
    if max_samples_per_probe is not None:
        if isinstance(max_samples_per_probe, bool) or not isinstance(
            max_samples_per_probe, Integral
        ):
            raise ValueError("max_samples_per_probe must be a positive integer")
        try:
            max_samples = operator.index(max_samples_per_probe)
        except Exception as exc:  # hostile __index__ is invalid input
            raise ValueError(
                "max_samples_per_probe must be a positive integer"
            ) from exc
        if max_samples <= 0:
            raise ValueError("max_samples_per_probe must be a positive integer")

    probes: list[dict[str, object]] = []
    seen_names: set[str] = set()
    for probe in sorted(materialized, key=lambda item: item.name):
        if probe.name in seen_names:
            raise ValueError(f"probe names must be unique: {probe.name!r}")
        seen_names.add(probe.name)
        if len(probe.point) != 3 or not probe.field or not probe.unit:
            raise ValueError(
                f"probe {probe.name!r} has incomplete metadata; expected "
                "three coordinates, field, and unit"
            )
        if max_samples is not None and len(probe.samples) > max_samples:
            raise ValueError(
                f"probe {probe.name!r} exceeds the declared live buffer limit"
            )
        probe.validate_monotonic()
        samples: list[dict[str, int | float]] = []
        for sample in probe.samples:
            samples.append(
                {
                    "iteration": sample.iteration,
                    "time": sample.time,
                    "value": sample.value,
                }
            )
        probes.append(
            {
                "name": probe.name,
                "point": list(probe.point),
                "field": probe.field,
                "unit": probe.unit,
                "samples": samples,
            }
        )

    document: dict[str, object] = {
        "schema": "cfdx-probe-json",
        "version": 1,
        "probes": probes,
    }
    if max_samples is not None:
        document["source"] = "live-stream-buffer"
        document["max_samples_per_probe"] = max_samples
    # Serialize before creating the parent directory, so a serialization
    # failure leaves no directory behind (as in write_probe_csv).
    text = json.dumps(document, indent=2, sort_keys=True, allow_nan=False) + "\n"
    destination.parent.mkdir(parents=True, exist_ok=True)
    destination.write_text(text, encoding="utf-8")
    return destination


def read_probe_csv(path: str | Path) -> tuple[ProbeSeries, ...]:
    """Read the native probe CSV schema back into probe series.

    ``# probe`` metadata lines record each probe's location, sampled field and
    unit, so a series comes back with ``point``/``field``/``unit`` populated when
    the file carries them (a legacy file without metadata yields empty values).
    Series are returned in probe-name order.
    """
    source = _checked_probe_path(path, "probe results path")
    text = source.read_text(encoding="utf-8")

    magic: str | None = None
    columns_ok = False
    metadata: dict[str, tuple[tuple[float, ...], str | None, str | None]] = {}
    data_lines: list[str] = []
    for line in text.splitlines():
        if line.startswith("#"):
            body = line[1:].strip()
            if body.startswith(PROBE_CSV_MAGIC):
                if magic is not None:
                    raise ValueError("duplicate probe CSV header")
                parts = body.split()
                if len(parts) != 2 or parts[0] != PROBE_CSV_MAGIC:
                    raise ValueError("malformed probe CSV header")
                version_text = parts[1].removeprefix("v")
                if not _CSV_ITERATION.fullmatch(version_text):
                    raise ValueError(f"malformed probe CSV header: {body}")
                if version_text.lstrip("0") != str(PROBE_CSV_VERSION):
                    raise ValueError(f"unsupported probe CSV version: {parts[1]}")
                magic = parts[0]
            elif body.startswith("columns:"):
                if columns_ok:
                    raise ValueError("duplicate probe CSV columns header")
                expected_columns = "columns: " + ",".join(_PROBE_CSV_COLUMNS)
                if body != expected_columns:
                    raise ValueError(
                        "probe CSV column header mismatch: expected "
                        + ",".join(_PROBE_CSV_COLUMNS)
                    )
                columns_ok = True
            elif body.startswith("probe "):
                parsed = _parse_probe_metadata_line(body)
                if parsed is None:
                    # A reserved metadata line that does not parse (bad or
                    # non-finite coordinates, empty field/unit) must not be
                    # silently dropped, losing the probe location.
                    raise ValueError(f"malformed probe metadata line: {line!r}")
                name, point, field, unit = parsed
                if name in metadata:
                    raise ValueError(f"duplicate probe metadata for {name!r}")
                metadata[name] = (point, field, unit)
            continue
        if line.strip():
            if magic is None:
                raise ValueError(f"not a CFDX probe CSV: {source}")
            if not columns_ok:
                raise ValueError("probe CSV is missing the # columns: header")
            data_lines.append(line)

    if magic is None:
        raise ValueError(f"not a CFDX probe CSV: {source}")
    if not columns_ok:
        raise ValueError("probe CSV is missing the # columns: header")

    grouped: dict[str, list[ProbeSample]] = {}
    for line in data_lines:
        fields = line.split(",")
        if len(fields) != len(_PROBE_CSV_COLUMNS):
            raise ValueError(f"probe CSV row must have four columns: {line!r}")
        name, iteration_text, time_text, value_text = fields
        if not name:
            raise ValueError("probe CSV row has an empty probe name")
        if not _CSV_ITERATION.fullmatch(iteration_text):
            raise ValueError(f"probe CSV row has a non-integer iteration: {line!r}")
        try:
            iteration = int(iteration_text)
        except ValueError as exc:
            raise ValueError(
                f"probe CSV row has a non-integer iteration: {line!r}"
            ) from exc
        time_value = _parse_csv_float(time_text)
        value = _parse_csv_float(value_text)
        if time_value is None or value is None:
            raise ValueError(
                f"probe CSV row has a non-numeric or non-finite value: {line!r}"
            )
        grouped.setdefault(name, []).append(ProbeSample(iteration, time_value, value))

    if not grouped:
        raise ValueError("probe CSV contains no samples")
    unknown_metadata = sorted(set(metadata) - set(grouped))
    if unknown_metadata:
        raise ValueError(
            f"probe CSV metadata for unknown probe(s): {unknown_metadata!r}"
        )

    series = []
    for name in sorted(grouped):
        samples = grouped[name]
        seen_iterations = {sample.iteration for sample in samples}
        if len(seen_iterations) != len(samples):
            raise ValueError(f"probe {name!r} has duplicate iteration IDs in the CSV")
        samples = tuple(sorted(samples, key=lambda sample: sample.iteration))
        point, field, unit = metadata.get(name, ((), None, None))
        probe = ProbeSeries(name, point, samples, field=field, unit=unit)
        probe.validate_monotonic()
        series.append(probe)
    return tuple(series)
