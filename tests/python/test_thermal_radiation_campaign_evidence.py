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


def test_relative_nested_build_dir_launches_with_correct_workdir(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    build = Path("nested/build")
    build.mkdir(parents=True)
    logs = Path("logs")
    logs.mkdir()
    witness = build / "test_fixture"
    witness.write_text(
        "#!/usr/bin/env python3\n"
        "from pathlib import Path\n"
        "assert Path.cwd().name == 'nested'\n"
        "print('PASS: fixture\\nResults: 1 passed, 0 failed')\n",
        encoding="utf-8",
    )
    witness.chmod(0o755)
    result = campaign.run_suite(build, "fixture", "test_fixture", logs)
    assert result["returncode"] == 0
    assert result["summary_verified"] is True


def test_unlaunchable_executable_is_a_logged_failure(tmp_path):
    build = tmp_path / "build"
    build.mkdir()
    logs = tmp_path / "logs"
    logs.mkdir()
    witness = build / "test_fixture"
    witness.write_text("not an executable", encoding="utf-8")
    witness.chmod(0o644)
    result = campaign.run_suite(build, "fixture", "test_fixture", logs)
    assert result["returncode"] != 0
    assert result["passed"] == 0
    assert result["failed"] == 1
    assert not result.get("summary_verified", False)
    assert "ERROR" in (logs / "fixture.log").read_text(encoding="utf-8")


def test_campaign_finishes_other_suites_after_launch_failure(tmp_path, monkeypatch):
    build = tmp_path / "nested" / "build"
    build.mkdir(parents=True)
    out = tmp_path / "results"
    for index, (name, executable) in enumerate(campaign.SUITES):
        witness = build / executable
        markers = "\n".join(marker + " witness=1" for marker in campaign.REQUIRED[name])
        report = markers + "\nPASS: fixture\nResults: 1 passed, 0 failed"
        witness.write_text(
            f"#!/usr/bin/env python3\nprint({report!r})\n", encoding="utf-8"
        )
        witness.chmod(0o644 if index == 1 else 0o755)
    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr(
        sys, "argv", ["tool", "--build-dir", "nested/build", "--output-dir", str(out)]
    )
    assert campaign.main() == 1
    summary = json.loads((out / "thermal-radiation-regression.json").read_text())
    assert summary["suite_count"] == len(campaign.SUITES)
    assert (
        sum(r["status"] == "PASS" for r in summary["suites"])
        == len(campaign.SUITES) - 1
    )
    assert summary["suites"][1]["error"] == "cannot launch executable"
