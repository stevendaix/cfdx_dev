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
    # These pre-existing cases specifically exercise the summary grammar.
    # Inventory tests below exercise the actual required identities.
    monkeypatch.setattr(
        campaign, "REQUIRED_CASES", {name: () for name, _ in campaign.SUITES}
    )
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
        names = declared_native_cases(executable)
        report = markers + "\n" + "\n".join("PASS: " + name for name in names)
        report += f"\nResults: {len(names)} passed, 0 failed"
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


def declared_native_cases(executable):
    """Fixture roster independently derived from static native run_case calls."""
    import re

    p = (
        Path(__file__).resolve().parents[2]
        / "tests"
        / "validation"
        / (executable + ".cpp")
    )
    return re.findall(r'run_case\("([^"]+)"', p.read_text(encoding="utf-8"))


@pytest.mark.parametrize(
    ("mutation", "expected"),
    [
        ("none", ("PASS", 0)),
        ("drop", ("FAIL", 1)),
        ("substitute", ("FAIL", 1)),
        ("repeat", ("FAIL", 1)),
        ("duplicate", ("FAIL", 1)),
        ("duplicate_space", ("FAIL", 1)),
        ("unique_extra", ("PASS", 0)),
    ],
)
def test_complete_native_case_identities(tmp_path, monkeypatch, mutation, expected):
    build = tmp_path / "build"
    out = tmp_path / "out"
    build.mkdir()
    original_count = 0
    for name, executable in campaign.SUITES:
        f = build / executable
        names = declared_native_cases(executable)
        assert names
        original_count += len(names)
        if name == "thermal_challenge":
            if mutation == "drop":
                names.pop(0)
            elif mutation == "substitute":
                names[0] = "unrelated_case"
            elif mutation == "repeat":
                names[0] = names[1]
            elif mutation == "duplicate":
                names.append(names[0])
            elif mutation == "duplicate_space":
                names.append(names[0] + "  ")
            elif mutation == "unique_extra":
                names.append("new_native_case")
        markers = "\n".join(marker + " witness=1" for marker in campaign.REQUIRED[name])
        report = "\n".join(
            [f"Running {len(names)} test cases...", markers]
            + ["  PASS: " + case for case in names]
            + [f"Results: {len(names)} passed, 0 failed"]
        )
        f.write_text(f"#!/usr/bin/env python3\nprint({report!r})\n", encoding="utf-8")
        f.chmod(0o755)
    assert original_count >= 52
    monkeypatch.setattr(
        sys, "argv", ["tool", "--build-dir", str(build), "--output-dir", str(out)]
    )
    rc = campaign.main()
    summary = json.loads((out / "thermal-radiation-regression.json").read_text())
    assert (summary["status"], rc) == expected


def test_required_case_registry_matches_native_sources():
    total = 0
    for name, executable in campaign.SUITES:
        names = declared_native_cases(executable)
        expected = campaign.REQUIRED_CASES[name]
        assert len(names) == len(set(names))
        assert len(expected) == len(set(expected))
        assert set(expected) <= set(names)
        total += len(expected)
    assert total >= 52


@pytest.mark.parametrize("mutation", ["invalid_output_encoding", "oversized_count"])
def test_malformed_native_output_replaces_old_pass_and_finishes_campaign(
    tmp_path, monkeypatch, mutation
):
    build = tmp_path / "build"
    out = tmp_path / "results"
    build.mkdir()
    reports = {}
    for name, executable in campaign.SUITES:
        names = declared_native_cases(executable)
        markers = "\n".join(marker + " witness=1" for marker in campaign.REQUIRED[name])
        report = markers + "\n" + "\n".join("PASS: " + case for case in names)
        report += f"\nResults: {len(names)} passed, 0 failed\n"
        reports[executable] = report
        path = build / executable
        path.write_text(
            f"#!/usr/bin/env python3\nprint({report!r})\n", encoding="utf-8"
        )
        path.chmod(0o755)
    monkeypatch.setattr(
        sys, "argv", ["tool", "--build-dir", str(build), "--output-dir", str(out)]
    )
    assert campaign.main() == 0
    target = campaign.SUITES[0][1]
    path = build / target
    report = reports[target]
    if mutation == "invalid_output_encoding":
        payload = report.encode("utf-8") + b"\xff\n"
        path.write_text(
            f"#!/usr/bin/env python3\nimport sys\nsys.stdout.buffer.write({payload!r})\n",
            encoding="utf-8",
        )
    else:
        report = (
            report.split("Results:")[0]
            + "Results: "
            + "9" * 5000
            + " passed, 0 failed\n"
        )
        path.write_text(
            f"#!/usr/bin/env python3\nprint({report!r})\n", encoding="utf-8"
        )
    assert campaign.main() == 1
    summary = json.loads((out / "thermal-radiation-regression.json").read_text())
    assert summary["status"] == "FAIL"
    assert summary["suite_count"] == len(campaign.SUITES)
    assert summary["suites"][0]["status"] == "FAIL"
    assert not summary["suites"][0]["summary_verified"]
    assert all(suite["status"] == "PASS" for suite in summary["suites"][1:])
    assert "**Status:** FAIL" in (out / "thermal-radiation-regression.md").read_text()


def test_decimal_counter_and_universal_newlines_preserve_valid_reports(
    tmp_path, monkeypatch
):
    assert check_campaign(
        tmp_path, monkeypatch, "PASS: oracle\r\nResults: 0001 passed, 00 failed"
    ) == ("PASS", 0)
