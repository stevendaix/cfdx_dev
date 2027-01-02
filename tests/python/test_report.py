from pathlib import Path

import pytest
from cfdx.report import Report


def test_report_is_deterministic(tmp_path: Path) -> None:
    report = Report("CFDX validation", {"Run": "Iteration: 10\nResidual: 1e-6"})
    expected = "# CFDX validation\n\n## Run\n\nIteration: 10\nResidual: 1e-6\n"
    assert report.to_markdown() == expected
    path = tmp_path / "report.md"
    report.write_markdown(path)
    assert path.read_text(encoding="utf-8") == expected


def test_report_rejects_malformed_headings_and_bodies() -> None:
    with pytest.raises(ValueError, match="single line"):
        Report("Title\n## injected", {})
    with pytest.raises(ValueError, match="single line"):
        Report("Title", {"Run\n## injected": "body"})
    with pytest.raises(ValueError, match="empty"):
        Report("  ", {})
    with pytest.raises(TypeError, match="title"):
        Report(42, {})  # type: ignore[arg-type]
    with pytest.raises(TypeError, match="body"):
        Report("Title", {"Run": 42})  # type: ignore[dict-item]
    with pytest.raises(ValueError, match="UTF-8"):
        Report("Title\ud800", {})
    with pytest.raises(TypeError, match="mapping"):
        Report("Title", [("Run", "body")])  # type: ignore[arg-type]


def test_report_is_immune_to_caller_mutation() -> None:
    sections = {"Run": "body"}
    report = Report("Title", sections)
    sections["Run"] = "mutated"
    sections["Extra"] = "new"
    assert report.to_markdown() == "# Title\n\n## Run\n\nbody\n"


class _HostileStr(str):
    def __format__(self, spec: str = "") -> str:
        raise RuntimeError("format boom")

    def strip(self, *args: object) -> str:
        raise RuntimeError("strip boom")

    def encode(self, *args: object, **kwargs: object) -> bytes:
        return b"ok"


class _LyingStr(str):
    def strip(self, *args: object) -> str:
        return "x"

    def encode(self, *args: object, **kwargs: object) -> bytes:
        return b"ok"


def test_report_normalizes_hostile_str_subclasses() -> None:
    report = Report(_HostileStr("Title"), {_HostileStr("Run"): _HostileStr("body")})
    assert report.to_markdown() == "# Title\n\n## Run\n\nbody\n"
    assert type(report.title) is str
    with pytest.raises(ValueError, match="empty"):
        Report(_LyingStr("   "), {})
    with pytest.raises(ValueError, match="UTF-8"):
        Report("Title", {"Run": _LyingStr("bad\ud800")})


def test_report_rejects_format_and_separator_characters_in_headings() -> None:
    for char in ("\u202e", "\u2028", "\u2029", "\u200b", "\ufeff"):
        with pytest.raises(ValueError, match="single line"):
            Report(f"Ti{char}tle", {})
        with pytest.raises(ValueError, match="single line"):
            Report("Title", {f"Ru{char}n": "body"})


def test_report_rejects_duplicate_and_malformed_sections() -> None:
    from collections.abc import Mapping

    class DuplicateSections(Mapping):  # type: ignore[type-arg]
        def __getitem__(self, key: object) -> str:
            return "x"

        def __iter__(self):  # type: ignore[no-untyped-def]
            return iter(["Run", "Run"])

        def __len__(self) -> int:
            return 2

        def items(self):  # type: ignore[no-untyped-def,override]
            return [("Run", "first"), ("Run", "second")]

    class HostileSections(Mapping):  # type: ignore[type-arg]
        def __getitem__(self, key: object) -> str:
            return "x"

        def __iter__(self):  # type: ignore[no-untyped-def]
            return iter(["Run"])

        def __len__(self) -> int:
            return 1

        def items(self):  # type: ignore[no-untyped-def,override]
            raise RuntimeError("items boom")

    class BadPairSections(HostileSections):
        def items(self):  # type: ignore[no-untyped-def,override]
            return [("Run",)]

    with pytest.raises(ValueError, match="duplicate"):
        Report("Title", DuplicateSections())  # type: ignore[arg-type]
    with pytest.raises(TypeError, match="mapping"):
        Report("Title", HostileSections())  # type: ignore[arg-type]
    with pytest.raises(TypeError, match="mapping"):
        Report("Title", BadPairSections())  # type: ignore[arg-type]


def test_report_write_markdown_validates_path(tmp_path: Path) -> None:
    import os

    report = Report("Title", {})

    class HostilePath(os.PathLike):  # type: ignore[type-arg]
        def __fspath__(self) -> str:
            raise RuntimeError("fspath boom")

    class BytesPath(os.PathLike):  # type: ignore[type-arg]
        def __fspath__(self) -> bytes:
            return b"report.md"

    with pytest.raises(TypeError, match="path"):
        report.write_markdown(HostilePath())  # type: ignore[arg-type]
    with pytest.raises(TypeError, match="path"):
        report.write_markdown(BytesPath())  # type: ignore[arg-type]
    with pytest.raises(ValueError, match="empty"):
        report.write_markdown("   ")  # type: ignore[arg-type]
    with pytest.raises(ValueError, match="path"):
        report.write_markdown(str(tmp_path / "a\nb.md"))  # type: ignore[arg-type]
    with pytest.raises(ValueError, match="path"):
        report.write_markdown(str(tmp_path / "a\u202eb.md"))  # type: ignore[arg-type]
    with pytest.raises(ValueError, match="path"):
        report.write_markdown(str(tmp_path / "a\ud800b.md"))  # type: ignore[arg-type]
    target = tmp_path / "ok.md"
    report.write_markdown(str(target))  # type: ignore[arg-type]
    assert target.read_text(encoding="utf-8") == "# Title\n"
