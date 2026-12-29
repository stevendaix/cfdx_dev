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


class _EncodeHookStr(str):
    def encode(self, *args, **kwargs):  # type: ignore[override]
        raise RuntimeError("encode hook")


class _ReplaceHookStr(str):
    def replace(self, *args, **kwargs):  # type: ignore[override]
        raise RuntimeError("replace hook")


class _EqSpoofStr(str):
    def __eq__(self, other: object) -> bool:
        return True

    def __hash__(self) -> int:
        return hash("supported")


def test_str_subclass_fields_and_severity_spoof_rejected() -> None:
    gap = GapAnalysis()
    with pytest.raises(TypeError, match="must be str"):
        gap.supported(_EncodeHookStr("mesh"), "cells")
    with pytest.raises(TypeError, match="must be str"):
        gap.supported("mesh", _ReplaceHookStr("cells"))
    # An eq/hash spoof must not resolve to a real severity.
    with pytest.raises(TypeError, match="severity"):
        Finding(_EqSpoofStr("whatever"), "mesh", "cells")  # type: ignore[arg-type]
    with pytest.raises(TypeError, match="severity"):
        Finding(True, "mesh", "cells")  # type: ignore[arg-type]
    assert gap.findings == []


def test_text_and_findings_are_bounded() -> None:
    gap = GapAnalysis()
    with pytest.raises(ValueError, match="category"):
        gap.supported("x" * 4097, "cells")
    with pytest.raises(ValueError, match="feature"):
        gap.supported("mesh", "x" * 4097)
    with pytest.raises(ValueError, match="detail"):
        gap.supported("mesh", "cells", "x" * 16385)
    with pytest.raises(ValueError, match="suggestion"):
        gap.approximated("mesh", "cells", "", "x" * 4097)
    assert gap.findings == []
    # At the bound is still accepted.
    gap.supported("x" * 4096, "cells", "x" * 16384)
    full = GapAnalysis()
    full._findings.extend([Finding(Severity.SUPPORTED, "m", "c")] * 100_000)
    with pytest.raises(ValueError, match="findings"):
        full.supported("mesh", "cells")
    assert len(full.findings) == 100_000


def test_surrogate_error_message_is_bounded() -> None:
    gap = GapAnalysis()
    with pytest.raises(ValueError, match="UTF-8") as excinfo:
        gap.supported("mesh", "cells", "x" * 1000 + "\ud800")
    assert len(str(excinfo.value)) < 200


def test_markdown_escapes_format_chars_and_link_injection() -> None:
    gap = GapAnalysis()
    gap.supported(
        "m\u202eevil",
        "[click](https://evil.example) ![i](https://evil.example/x.png)",
        "a\u0085b\u200bc\ufeffd <b>html</b> `code`",
    )
    markdown = GapAnalysisReport(gap).to_markdown()
    rows = [line for line in markdown.splitlines() if "evil" in line]
    assert len(rows) == 1
    row = rows[0]
    assert "\u202e" not in row and "\u0085" not in row
    assert "\u200b" not in row and "\ufeff" not in row
    assert "[click](" not in row and "![" not in row
    assert "<b>" not in row and "`code`" not in row


def test_report_requires_exact_gap_and_snapshots_findings() -> None:
    class SubGap(GapAnalysis):
        def n_supported(self) -> int:  # type: ignore[override]
            return "lots"  # type: ignore[return-value]

    with pytest.raises(TypeError, match="GapAnalysis"):
        GapAnalysisReport(SubGap())

    gap = GapAnalysis()
    gap.supported("mesh", "cells")
    report = GapAnalysisReport(gap)
    gap.unsupported_blocking("mesh", "cells", "late")
    data = json.loads(report.to_json())
    assert data["has_blocking"] is False
    assert data["summary"]["total"] == 1
    assert len(data["findings"]) == 1


def test_corrupt_findings_fail_cleanly_not_attribute_error() -> None:
    gap = GapAnalysis()
    gap._findings.append("junk")  # type: ignore[arg-type]
    with pytest.raises(TypeError, match="Finding"):
        gap.has_blocking()
    with pytest.raises(TypeError, match="Finding"):
        GapAnalysisReport(gap)

    poked = GapAnalysis()
    poked.supported("mesh", "cells")
    object.__setattr__(poked.findings[0], "severity", "bogus")
    # findings returns copies of the list, not of the records: the
    # stored record itself was mutated above via the shared object.
    with pytest.raises((TypeError, ValueError), match="Severity"):
        GapAnalysisReport(poked)
