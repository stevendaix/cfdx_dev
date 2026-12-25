"""Deterministic, exportable text reports for CFDX runs."""

from __future__ import annotations

import os
from collections.abc import Mapping
from dataclasses import dataclass
from pathlib import Path
from types import MappingProxyType


def _validate_heading(value: object, label: str) -> str:
    if not isinstance(value, str):
        raise TypeError(f"report {label} must be a string")
    if not value.strip():
        raise ValueError(f"report {label} must not be empty")
    # A heading is a single Markdown line: control characters (including
    # newlines) would inject extra headings/structure into the export, and
    # lone surrogates cannot be encoded as UTF-8 when written.
    if any(ord(char) < 0x20 or 0x7F <= ord(char) <= 0x9F for char in value):
        raise ValueError(f"report {label} must be a single line without controls")
    try:
        value.encode("utf-8")
    except UnicodeEncodeError as exc:
        raise ValueError(f"report {label} must be encodable as UTF-8") from exc
    return value


@dataclass(frozen=True)
class Report:
    title: str
    sections: Mapping[str, str]

    def __post_init__(self) -> None:
        _validate_heading(self.title, "title")
        if not isinstance(self.sections, Mapping):
            raise TypeError("report sections must be a mapping of name to body")
        sections: dict[str, str] = {}
        for name, body in self.sections.items():
            _validate_heading(name, "section name")
            if not isinstance(body, str):
                raise TypeError(f"report section {name!r} body must be a string")
            try:
                body.encode("utf-8")
            except UnicodeEncodeError as exc:
                raise ValueError(
                    f"report section {name!r} body must be encodable as UTF-8"
                ) from exc
            sections[name] = body
        # Copy behind a read-only view: the report is frozen, so later
        # mutation of the caller's mapping must not change its export.
        object.__setattr__(self, "sections", MappingProxyType(sections))

    def to_markdown(self) -> str:
        lines = [f"# {self.title}", ""]
        for name, body in self.sections.items():
            lines.extend([f"## {name}", "", body.strip(), ""])
        return "\n".join(lines)

    def write_markdown(self, path: Path) -> None:
        if not isinstance(path, (str, os.PathLike)):
            raise TypeError("report path must be a path")
        Path(path).write_text(self.to_markdown(), encoding="utf-8")
