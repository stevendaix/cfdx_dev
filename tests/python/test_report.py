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
