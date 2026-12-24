"""GapAnalysis findings must be validated at insertion time.

A plain-string or unknown severity used to be stored verbatim: counted
in the total but in no category, never blocking, and crashing
``to_json()`` on ``.value``. Non-text fields were serialised as
null/numbers, and a ``|`` or newline in a detail split the Markdown
table row.
"""

from __future__ import annotations

import json

import pytest
from cfdx.io.gap_analysis import Finding, GapAnalysis, GapAnalysisReport
from cfdx.io.schema import Severity


def test_string_severity_is_coerced_to_enum() -> None:
    gap = GapAnalysis()
    gap.add("unsupported_blocking", "mesh", "cells", "bad cells")
    assert gap.has_blocking()
    assert gap.findings[0].severity is Severity.UNSUPPORTED_BLOCK
    data = json.loads(GapAnalysisReport(gap).to_json())
    assert data["has_blocking"] is True
    assert data["summary"]["unsupported_blocking"] == 1
    assert data["findings"][0]["severity"] == "unsupported_blocking"


def test_unknown_severity_is_rejected() -> None:
    gap = GapAnalysis()
    with pytest.raises(ValueError, match="bogus"):
        gap.add("bogus", "mesh", "cells")
    assert gap.findings == []


def test_finding_direct_construction_validates() -> None:
    finding = Finding("supported", "mesh", "cells")
    assert finding.severity is Severity.SUPPORTED
    with pytest.raises(ValueError, match="nope"):
        Finding("nope", "mesh", "cells")


@pytest.mark.parametrize(
    "kwargs",
    [
        {"category": None},
        {"feature": 123},
        {"detail": None},
        {"suggestion": ["do it"]},
    ],
)
def test_non_text_fields_are_rejected(kwargs: dict) -> None:
    fields = {"category": "mesh", "feature": "cells", "detail": "", "suggestion": ""}
    fields.update(kwargs)
    gap = GapAnalysis()
    with pytest.raises(TypeError, match="must be str"):
        gap.add(Severity.SUPPORTED, **fields)
    assert gap.findings == []


def test_markdown_escapes_pipe_and_newline() -> None:
    gap = GapAnalysis()
    gap.unsupported_blocking("mesh", "cells", "bad | pipe\nsecond line", "fix \\ it")
    markdown = GapAnalysisReport(gap).to_markdown()
    rows = [line for line in markdown.splitlines() if "bad" in line]
    assert rows == ["| mesh | cells | bad \\| pipe<br>second line | fix \\\\ it |"]


def test_valid_report_unchanged() -> None:
    gap = GapAnalysis()
    gap.supported("mesh", "cells", "mapped")
    gap.approximated("physics", "turbulence", "fallback")
    gap.unavailable("source", "version", "missing")
    data = json.loads(GapAnalysisReport(gap).to_json())
    assert data["summary"] == {
        "supported": 2,
        "approximated": 1,
        "unsupported_nonblocking": 0,
        "unsupported_blocking": 0,
        "unavailable": 1,
        "total": 3,
    }
    assert (
        "**Blocking incompatibilities:** NONE" in GapAnalysisReport(gap).to_markdown()
    )
