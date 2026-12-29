"""Deterministic, exportable text reports for CFDX runs."""

from __future__ import annotations

import os
import unicodedata
from collections.abc import Mapping
from dataclasses import dataclass
from pathlib import Path
from types import MappingProxyType

# A heading is a single Markdown line: control/format characters (including
# newlines, bidi overrides and zero-width marks) would inject extra
# headings/structure or spoof the displayed text, line/paragraph separators
# break the single line, and lone surrogates cannot be encoded as UTF-8
# when written. This matches the clean-text contract of neighbouring labels.
_UNCLEAN_CATEGORIES = frozenset({"Cc", "Cf", "Cs", "Zl", "Zp"})


def _exact_str(value: object) -> str | None:
    # Judge and store the stored text: strip/encode/__format__ on a hostile
    # subclass can raise raw, hide a blank heading, or let a surrogate body
    # through validation only to crash the export.
    if not isinstance(value, str):
        return None
    return str.__str__(value)


def _validate_heading(value: object, label: str) -> str:
    exact = _exact_str(value)
    if exact is None:
        raise TypeError(f"report {label} must be a string")
    if not exact.strip():
        raise ValueError(f"report {label} must not be empty")
    try:
        exact.encode("utf-8")
    except UnicodeEncodeError as exc:
        raise ValueError(f"report {label} must be encodable as UTF-8") from exc
    if any(unicodedata.category(char) in _UNCLEAN_CATEGORIES for char in exact):
        raise ValueError(f"report {label} must be a single line without controls")
    return exact


def _validate_body(name: str, value: object) -> str:
    exact = _exact_str(value)
    if exact is None:
        raise TypeError(f"report section {name!r} body must be a string")
    try:
        exact.encode("utf-8")
    except UnicodeEncodeError as exc:
        raise ValueError(
            f"report section {name!r} body must be encodable as UTF-8"
        ) from exc
    return exact


def _validate_path(value: object) -> Path:
    if isinstance(value, (bytes, bytearray)) or not isinstance(
        value, (str, os.PathLike)
    ):
        raise TypeError("report path must be a path")
    if isinstance(value, str):
        raw: object = value
    else:
        try:
            raw = os.fspath(value)
        except Exception:  # noqa: BLE001 - a hostile __fspath__ is invalid input
            raise TypeError("report path must be a path") from None
    exact = _exact_str(raw)
    if exact is None:
        raise TypeError("report path must be a path")
    if not exact.strip():
        raise ValueError("report path must not be empty or blank")
    # Same clean-path contract as the rest of the application: a control,
    # format/bidi or separator character in the destination name would make
    # the exported file's displayed name misleading, and a lone surrogate
    # cannot be encoded for the filesystem.
    if any(unicodedata.category(char) in _UNCLEAN_CATEGORIES for char in exact):
        raise ValueError("report path must be clean text without controls")
    return Path(exact)


@dataclass(frozen=True)
class Report:
    title: str
    sections: Mapping[str, str]

    def __post_init__(self) -> None:
        object.__setattr__(self, "title", _validate_heading(self.title, "title"))
        if not isinstance(self.sections, Mapping):
            raise TypeError("report sections must be a mapping of name to body")
        try:
            items = list(self.sections.items())
        except Exception:  # noqa: BLE001 - a hostile mapping is invalid input
            raise TypeError(
                "report sections must be a mapping of name to body"
            ) from None
        sections: dict[str, str] = {}
        for item in items:
            if isinstance(item, (str, bytes, bytearray)):
                raise TypeError("report sections must be a mapping of name to body")
            try:
                name, body = item
            except (TypeError, ValueError):
                raise TypeError(
                    "report sections must be a mapping of name to body"
                ) from None
            exact_name = _validate_heading(name, "section name")
            if exact_name in sections:
                raise ValueError(f"report section {exact_name!r} is duplicated")
            sections[exact_name] = _validate_body(exact_name, body)
        # Copy behind a read-only view: the report is frozen, so later
        # mutation of the caller's mapping must not change its export.
        object.__setattr__(self, "sections", MappingProxyType(sections))

    def to_markdown(self) -> str:
        lines = [f"# {self.title}", ""]
        for name, body in self.sections.items():
            lines.extend([f"## {name}", "", body.strip(), ""])
        return "\n".join(lines)

    def write_markdown(self, path: Path) -> None:
        _validate_path(path).write_text(self.to_markdown(), encoding="utf-8")
