"""Versioned line protocol for committed live point-probe samples."""

from __future__ import annotations

import math
import operator
import re
import unicodedata
from dataclasses import dataclass

_MARKER = "CFDX_PROBE_SAMPLE_V1"
_HEX = re.compile(r"[0-9a-fA-F]+\Z")
_ITERATION = re.compile(r"[0-9]+\Z")
_FLOAT = re.compile(r"-?(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[eE][+-]?[0-9]+)?\Z")
_MAX_NAME_BYTES = 4096
_MAX_TOKEN_CHARS = 256
_MAX_ITERATION = 2**64 - 1  # native size_t iteration counter


def _exact_text(value: object) -> str | None:
    """Return the stored text of a ``str`` (subclass) without dispatching
    to overridden methods, or ``None`` for non-text values."""
    if not isinstance(value, str):
        return None
    return str.__str__(value)


def _validate_text(value: object, label: str, *, max_chars: int) -> str:
    # Judge and return the exact stored text: a hostile str subclass must
    # neither bypass the checks through overridden __len__/__iter__/encode
    # nor be stored as-is in the frozen sample (hash/eq would leak later).
    text = _exact_text(value)
    if text is None:
        raise TypeError(f"probe stream {label} must be a string")
    if not text:
        raise ValueError(f"probe stream {label} must not be empty")
    if len(text) > max_chars:
        raise ValueError(f"probe stream {label} is too long")
    if any(
        unicodedata.category(character) in {"Cc", "Cf", "Cs", "Zl", "Zp"}
        for character in text
    ):
        # Control, format (bidi override, zero-width, BOM) and line/paragraph
        # separator characters would break or spoof the framing and the
        # line-oriented consumers; the probe catalogue rejects them too.
        raise ValueError(f"probe stream {label} must not contain control characters")
    try:
        text.encode("utf-8")
    except UnicodeEncodeError as exc:
        raise ValueError(f"probe stream {label} must be valid UTF-8 text") from exc
    return text


def _validate_token(value: object, label: str) -> str:
    token = _validate_text(value, label, max_chars=_MAX_TOKEN_CHARS)
    if any(character.isspace() for character in token):
        raise ValueError(f"probe stream {label} must not contain whitespace")
    return token


@dataclass(frozen=True)
class ProbeStreamSample:
    """One committed native probe sample received from solver stdout."""

    name: str
    field: str
    unit: str
    iteration: int
    time: float
    value: float

    def __post_init__(self) -> None:
        name = _validate_text(self.name, "name", max_chars=_MAX_NAME_BYTES)
        if len(name.encode("utf-8")) > _MAX_NAME_BYTES:
            raise ValueError("probe stream name is too long")
        object.__setattr__(self, "name", name)
        object.__setattr__(self, "field", _validate_token(self.field, "field"))
        object.__setattr__(self, "unit", _validate_token(self.unit, "unit"))
        if isinstance(self.iteration, bool):
            raise TypeError("probe stream iteration must be an integer")
        try:
            iteration = operator.index(self.iteration)
        except Exception as exc:
            raise TypeError("probe stream iteration must be an integer") from exc
        if iteration < 0:
            raise ValueError("probe stream iteration must not be negative")
        if iteration > _MAX_ITERATION:
            raise ValueError("probe stream iteration exceeds the native size_t range")
        object.__setattr__(self, "iteration", iteration)
        for label in ("time", "value"):
            raw = getattr(self, label)
            if isinstance(raw, bool) or not isinstance(raw, (int, float)):
                raise TypeError(f"probe stream {label} must be a real number")
            try:
                # Exact slots: a hostile int/float subclass is judged on its
                # stored value, never leaks its own __float__ exception.
                number = (
                    float.__float__(raw)
                    if isinstance(raw, float)
                    else int.__float__(raw)
                )
            except OverflowError as exc:
                raise ValueError(f"probe stream {label} must be finite") from exc
            if not math.isfinite(number):
                raise ValueError("probe stream time and value must be finite")
            object.__setattr__(self, label, number)
        if self.time < 0:
            raise ValueError("probe stream time must not be negative")


def parse_probe_stream_line(line: str) -> ProbeStreamSample | None:
    """Parse a ``CFDX_PROBE_SAMPLE_V1`` line; ignore unrelated solver output.

    Probe names are UTF-8 hex-encoded by the native solver so spaces, tabs and
    other text characters cannot alter the tab-delimited transport framing.
    """
    # Normalize first: an overridden endswith/startswith/split on a str
    # subclass must not turn unrelated output into a sample or inject
    # hostile column objects.
    exact_line = _exact_text(line)
    if exact_line is None:
        raise TypeError("probe stream line must be a string")
    line = exact_line
    # Tolerate one transport line terminator; embedded controls stay malformed.
    if line.endswith("\r\n"):
        line = line[:-2]
    elif line.endswith(("\n", "\r")):
        line = line[:-1]
    if line != _MARKER and not line.startswith(_MARKER + "\t"):
        return None
    columns = line.split("\t")
    if len(columns) != 7 or columns[0] != _MARKER:
        raise ValueError("malformed CFDX_PROBE_SAMPLE_V1 record: expected 7 columns")
    name_hex, field, unit, iteration_text, time_text, value_text = columns[1:]
    if (
        not _HEX.fullmatch(name_hex)
        or len(name_hex) % 2
        or len(name_hex) > 2 * _MAX_NAME_BYTES
    ):
        raise ValueError("malformed CFDX_PROBE_SAMPLE_V1 probe name encoding")
    try:
        name = bytes.fromhex(name_hex).decode("utf-8")
    except UnicodeDecodeError as exc:
        raise ValueError("probe stream name is not valid UTF-8") from exc
    if not field or not unit:
        raise ValueError("probe stream field and unit must not be empty")
    if not _ITERATION.fullmatch(iteration_text) or len(iteration_text) > 20:
        if iteration_text.startswith("-") and _ITERATION.fullmatch(iteration_text[1:]):
            raise ValueError("probe stream iteration must not be negative")
        raise ValueError("probe stream iteration/time/value must be numeric")
    for token in (time_text, value_text):
        if token.lower().lstrip("+-") in {"nan", "inf", "infinity"}:
            raise ValueError("probe stream time and value must be finite")
    if not _FLOAT.fullmatch(time_text) or not _FLOAT.fullmatch(value_text):
        raise ValueError("probe stream iteration/time/value must be numeric")
    # ProbeStreamSample enforces the remaining invariants (non-empty text,
    # no controls, iteration range, finite non-negative time, finite value).
    return ProbeStreamSample(
        name,
        field,
        unit,
        int(iteration_text),
        float(time_text),
        float(value_text),
    )
