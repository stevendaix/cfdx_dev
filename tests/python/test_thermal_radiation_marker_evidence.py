"""Required marker evidence needs a payload and must precede the summary."""

from __future__ import annotations

import json
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts"))
import thermal_radiation_regression as campaign


@pytest.mark.parametrize(
    "suite,marker",
    [
        (suite, marker)
        for suite, markers in campaign.REQUIRED.items()
        for marker in markers
    ],
)
@pytest.mark.parametrize("mutation", ["empty", "whitespace", "after-summary"])
def test_required_marker_evidence(suite, marker, mutation, tmp_path, monkeypatch):
    build = tmp_path / "build"
    out = tmp_path / "out"
    build.mkdir()
    for name, executable in campaign.SUITES:
        f = build / executable
        lines = [
            m + " witness=1"
            for m in campaign.REQUIRED[name]
            if name != suite or m != marker
        ]
        if name == suite and mutation != "after-summary":
            lines.append(marker + ("  \t" if mutation == "whitespace" else ""))
        names = campaign.REQUIRED_CASES[name]
        lines.extend("PASS: " + case for case in names)
        lines.append(f"Results: {len(names)} passed, 0 failed")
        if name == suite and mutation == "after-summary":
            lines.append(marker + " witness=1")
        report = "\n".join(lines)
        f.write_text(f"#!/usr/bin/env python3\nprint({report!r})\n", encoding="utf-8")
        f.chmod(0o755)
    monkeypatch.setattr(
        sys, "argv", ["tool", "--build-dir", str(build), "--output-dir", str(out)]
    )
    assert campaign.main() == 1
    summary = json.loads((out / "thermal-radiation-regression.json").read_text())
    assert summary["status"] == "FAIL"
    assert [r["suite"] for r in summary["suites"] if r["status"] == "FAIL"] == [suite]
    failed = next(r for r in summary["suites"] if r["suite"] == suite)
    assert marker in failed["missing_markers"]
    assert failed["summary_verified"]
