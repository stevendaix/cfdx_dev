"""A zero exit and marker text are not a complete native test report."""

from __future__ import annotations

import json
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts"))
import thermal_radiation_regression as campaign


@pytest.mark.parametrize(
    "report",
    [
        "PASS:\nResults: 1 passed, 0 failed",
        "PASS:    \nResults: 1 passed, 0 failed",
        "PASS: ok\nFAIL:\nResults: 1 passed, 0 failed",
        "PASS: ok\nFAIL:   \nResults: 1 passed, 0 failed",
        "Results: 1 passed, 0 failed\nPASS: ok",
        "PASS: ok\nResults: 1 passed, 0 failed\nResults: malformed",
        "PASS: ok\nPASS:\nResults: 2 passed, 0 failed",
        "PASS:\nPASS: ok\nResults: 1 passed, 0 failed",
        "  PASS: oracle",
        "Results: 0 passed, 0 failed",
        "  PASS: oracle\nResults: 1 passed, 0 failed\nResults: 1 passed, 0 failed",
        "  FAIL: oracle\nResults: 1 passed, 0 failed",
        "  PASS: oracle\nResults: 2 passed, 0 failed",
        "  PASS: oracle\nquoted Results: 1 passed, 0 failed",
    ],
)
def test_incomplete_or_contradictory_summary_fails(tmp_path, monkeypatch, report):
    assert check_campaign(tmp_path, monkeypatch, report) == ("FAIL", 1)


def test_native_summary_passes(tmp_path, monkeypatch):
    assert check_campaign(
        tmp_path,
        monkeypatch,
        "  PASS: first\n  PASS: second\n\nResults: 2 passed, 0 failed",
    ) == ("PASS", 0)


def check_campaign(tmp_path, monkeypatch, report):
    build = tmp_path / "build"
    out = tmp_path / "out"
    build.mkdir()
    for name, executable in campaign.SUITES:
        f = build / executable
        markers = "\n".join(marker + " witness=1" for marker in campaign.REQUIRED[name])
        f.write_text(
            f"#!/usr/bin/env python3\nprint({(markers + chr(10) + report)!r})\n",
            encoding="utf-8",
        )
        f.chmod(0o755)
    monkeypatch.setattr(
        sys, "argv", ["tool", "--build-dir", str(build), "--output-dir", str(out)]
    )
    rc = campaign.main()
    summary = json.loads((out / "thermal-radiation-regression.json").read_text())
    return summary["status"], rc
