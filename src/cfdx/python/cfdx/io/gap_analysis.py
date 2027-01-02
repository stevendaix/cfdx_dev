"""Gap Analysis report engine — generates Markdown + JSON reports.

Corresponds to the C++ header:
  src/cfdx_io/gap_analysis.h/.cpp
"""

from __future__ import annotations

import json
from dataclasses import dataclass, field

from cfdx.io.schema import Severity

# Bounds aligned with the io schema (text 4096, collections 100_000)
# and the setup-model message bound (detail 16384): findings embed
# solver messages and joined name lists, but a report must stay a
# bounded document, not a copy of an unbounded input file.
_MAX_TEXT_CHARS = 4096
_MAX_DETAIL_CHARS = 16384
_MAX_FINDINGS = 100_000


def _type_name(value: object) -> str:
    name = type(value).__name__
    if type(name) is str and len(name) <= 64 and name.isprintable():
        return name
    return "object"


@dataclass(frozen=True)
class Finding:
    severity: Severity
    category: str
    feature: str
    detail: str = ""
    suggestion: str = ""

    def __post_init__(self) -> None:
        # Accept the plain string value ("unsupported_blocking") as well
        # as the enum, but reject anything else here: an unknown severity
        # used to be stored verbatim, counted in the total but in no
        # category, never blocking, and crashed to_json() on .value.
        # Frozen: a finding validated here must not be mutated back
        # into an invalid state through GapAnalysis.findings (an
        # unknown severity used to crash to_json() on .value).
        # Exact types only: a str subclass can hook encode()/replace()
        # (crashing report generation long after insertion) and an
        # eq/hash-spoofing str used to resolve to a real Severity it
        # does not name.
        if type(self.severity) is Severity:
            severity = self.severity
        elif type(self.severity) is str:
            severity = Severity(self.severity)
        else:
            raise TypeError(
                "Finding.severity must be Severity or str, "
                f"got {_type_name(self.severity)}"
            )
        object.__setattr__(self, "severity", severity)
        for name in ("category", "feature", "detail", "suggestion"):
            value = getattr(self, name)
            if type(value) is not str:
                raise TypeError(f"Finding.{name} must be str, got {_type_name(value)}")
            limit = _MAX_DETAIL_CHARS if name == "detail" else _MAX_TEXT_CHARS
            if len(value) > limit:
                raise ValueError(f"Finding.{name} exceeds {limit} characters")
            try:
                value.encode("utf-8")
            except UnicodeEncodeError as exc:
                # Reports are written as UTF-8 files; a lone surrogate
                # (e.g. from a decoded solver message) would crash the
                # write long after the finding was recorded. The value
                # itself is not echoed: it can be arbitrarily long.
                raise ValueError(f"Finding.{name} is not UTF-8 encodable") from exc


class GapAnalysis:
    """Accumulates findings from a conversion/import operation.

    Every unsupported or approximated feature must be recorded here.
    No silent substitutions/fallbacks.
    """

    def __init__(self) -> None:
        self._findings: list[Finding] = []

    def add(
        self,
        severity: Severity,
        category: str,
        feature: str,
        detail: str = "",
        suggestion: str = "",
    ) -> GapAnalysis:
        finding = Finding(severity, category, feature, detail, suggestion)
        if len(self._findings) >= _MAX_FINDINGS:
            raise ValueError(f"GapAnalysis findings exceed {_MAX_FINDINGS} entries")
        self._findings.append(finding)
        return self

    def supported(self, category: str, feature: str, detail: str = "") -> GapAnalysis:
        return self.add(Severity.SUPPORTED, category, feature, detail)

    def approximated(
        self, category: str, feature: str, detail: str, suggestion: str = ""
    ) -> GapAnalysis:
        return self.add(Severity.APPROXIMATED, category, feature, detail, suggestion)

    def unsupported_nonblocking(
        self, category: str, feature: str, detail: str, suggestion: str = ""
    ) -> GapAnalysis:
        return self.add(
            Severity.UNSUPPORTED_NONBLOCK, category, feature, detail, suggestion
        )

    def unsupported_blocking(
        self, category: str, feature: str, detail: str, suggestion: str = ""
    ) -> GapAnalysis:
        return self.add(
            Severity.UNSUPPORTED_BLOCK, category, feature, detail, suggestion
        )

    def unavailable(self, category: str, feature: str, detail: str) -> GapAnalysis:
        return self.add(Severity.UNAVAILABLE, category, feature, detail)

    @property
    def findings(self) -> list[Finding]:
        return list(self._findings)

    def _validated(self) -> tuple[Finding, ...]:
        # Revalidate instead of trusting the stored list: a record
        # corrupted after insertion (or a non-Finding appended to the
        # private list) used to crash counts/reports with a raw
        # AttributeError, or be silently counted in no category.
        validated = []
        for finding in self._findings:
            if type(finding) is not Finding:
                raise TypeError(
                    "GapAnalysis findings must be Finding records, "
                    f"got {_type_name(finding)}"
                )
            validated.append(
                Finding(
                    finding.severity,
                    finding.category,
                    finding.feature,
                    finding.detail,
                    finding.suggestion,
                )
            )
        return tuple(validated)

    def _count(self, *severities: Severity) -> int:
        return sum(1 for f in self._validated() if f.severity in severities)

    def has_blocking(self) -> bool:
        return any(f.severity is Severity.UNSUPPORTED_BLOCK for f in self._validated())

    def n_supported(self) -> int:
        return self._count(Severity.SUPPORTED, Severity.APPROXIMATED)

    def n_approximated(self) -> int:
        return self._count(Severity.APPROXIMATED)

    def n_unsupported_nonblocking(self) -> int:
        return self._count(Severity.UNSUPPORTED_NONBLOCK)

    def n_unsupported_blocking(self) -> int:
        return self._count(Severity.UNSUPPORTED_BLOCK)

    def n_unavailable(self) -> int:
        return self._count(Severity.UNAVAILABLE)


_FORMAT_CHARS = frozenset(
    [0x061C, 0xFEFF]
    + list(range(0x200B, 0x2010))
    + list(range(0x202A, 0x202F))
    + list(range(0x2060, 0x2065))
    + list(range(0x2066, 0x206A))
)


def _markdown_cell(text: str) -> str:
    """Escape a finding field for a Markdown table cell.

    Details routinely embed solver messages and paths; a raw ``|`` or
    newline would split the row and corrupt the table.
    """
    escaped = (
        text.replace("\\", "\\\\")
        .replace("|", "\\|")
        .replace("[", "\\[")
        .replace("]", "\\]")
        .replace("`", "\\`")
        .replace("<", "&lt;")
        .replace("\r\n", "<br>")
        .replace("\n", "<br>")
        .replace("\r", "<br>")
        .replace("\u2028", "<br>")
        .replace("\u2029", "<br>")
    )

    # Remaining controls and format characters (C0/DEL/C1, bidi
    # overrides, zero-width marks from solver output) have no Markdown
    # meaning and corrupt or spoof the rendered table; show them
    # literally instead of emitting them raw. Tab stays readable.
    # Brackets/backticks/angle brackets are escaped above so a finding
    # cannot inject a link, image, code span or raw HTML into the
    # rendered report.
    def _clean(ch: str) -> str:
        code = ord(ch)
        if ch == "\t" or (0x20 <= code != 0x7F and not 0x80 <= code <= 0x9F):
            if code in _FORMAT_CHARS:
                return f"\\u{code:04x}"
            return ch
        return f"\\x{code:02x}"

    return "".join(_clean(ch) for ch in escaped)


@dataclass(frozen=True)
class GapAnalysisReport:
    """Generates Markdown and JSON reports from a GapAnalysis."""

    gap: GapAnalysis
    _findings: tuple[Finding, ...] = field(init=False, repr=False)

    def __post_init__(self) -> None:
        # Exact type: a subclass could override the counters/findings
        # so the summary disagreed with the listed findings (or was
        # not a number at all). Snapshot the validated findings so
        # later additions to the gap do not rewrite a report that was
        # already generated from it.
        if type(self.gap) is not GapAnalysis:
            raise TypeError(f"gap must be GapAnalysis, got {_type_name(self.gap)}")
        object.__setattr__(self, "_findings", self.gap._validated())

    def _count(self, *severities: Severity) -> int:
        return sum(1 for f in self._findings if f.severity in severities)

    def _has_blocking(self) -> bool:
        return any(f.severity is Severity.UNSUPPORTED_BLOCK for f in self._findings)

    def to_json(self) -> str:
        data = {
            "has_blocking": self._has_blocking(),
            "summary": {
                "supported": self._count(Severity.SUPPORTED, Severity.APPROXIMATED),
                "approximated": self._count(Severity.APPROXIMATED),
                "unsupported_nonblocking": self._count(Severity.UNSUPPORTED_NONBLOCK),
                "unsupported_blocking": self._count(Severity.UNSUPPORTED_BLOCK),
                "unavailable": self._count(Severity.UNAVAILABLE),
                "total": len(self._findings),
            },
            "findings": [
                {
                    "severity": f.severity.value,
                    "category": f.category,
                    "feature": f.feature,
                    "detail": f.detail,
                    "suggestion": f.suggestion,
                }
                for f in self._findings
            ],
        }
        return json.dumps(data, indent=2)

    def to_markdown(self) -> str:
        lines = ["# Gap Analysis Report", ""]
        lines.append("## Summary")
        lines.append("")
        lines.append("| Severity | Count |")
        lines.append("|----------|-------|")
        lines.append(
            f"| Supported / Mapped | "
            f"{self._count(Severity.SUPPORTED, Severity.APPROXIMATED)} |"
        )
        lines.append(f"| Approximated | {self._count(Severity.APPROXIMATED)} |")
        lines.append(
            f"| Unsupported (non-blocking) | "
            f"{self._count(Severity.UNSUPPORTED_NONBLOCK)} |"
        )
        lines.append(
            f"| Unsupported (blocking) | {self._count(Severity.UNSUPPORTED_BLOCK)} |"
        )
        lines.append(
            f"| Unavailable (source info missing) | "
            f"{self._count(Severity.UNAVAILABLE)} |"
        )
        lines.append(f"| **Total** | {len(self._findings)} |")
        lines.append("")

        if self._has_blocking():
            lines.append("**Blocking incompatibilities:** YES — conversion blocked")
        else:
            lines.append("**Blocking incompatibilities:** NONE")
        lines.append("")

        categories = [
            ("## 1. Supported / Mapped Features", Severity.SUPPORTED),
            ("## 2. Approximated / Fallback Mappings", Severity.APPROXIMATED),
            ("## 3. Unavailable Source Information", Severity.UNAVAILABLE),
            (
                "## 4. Unsupported Features (non-blocking)",
                Severity.UNSUPPORTED_NONBLOCK,
            ),
            ("## 5. Unsupported Features (blocking)", Severity.UNSUPPORTED_BLOCK),
        ]

        for header, sev in categories:
            items = [f for f in self._findings if f.severity is sev]
            lines.append(header)
            lines.append("")
            if items:
                lines.append("| Category | Feature | Detail | Suggestion |")
                lines.append("|----------|---------|--------|------------|")
                for f in items:
                    lines.append(
                        f"| {_markdown_cell(f.category)} "
                        f"| {_markdown_cell(f.feature)} "
                        f"| {_markdown_cell(f.detail)} "
                        f"| {_markdown_cell(f.suggestion) if f.suggestion else '—'} |"
                    )
            else:
                lines.append("_None._")
            lines.append("")

        return "\n".join(lines)
