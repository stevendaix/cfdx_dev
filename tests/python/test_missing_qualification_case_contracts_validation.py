"""Fail-closed validation for scripts/test_missing_qualification_case_contracts.py."""

from __future__ import annotations

import os
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[2]
SCRIPT = REPO / "scripts" / "test_missing_qualification_case_contracts.py"
CASES = (
    "EXT-NACA0012",
    "INT-CHANNEL",
    "SEP-BFS",
    "TUR-FLATPLATE",
    "TUR-CHANNEL",
    "TUR-NACA0012",
)
GOOD = (
    "Reference: a reference.\n\n"
    "Required evidence: some evidence.\n\n"
    "**Current status:** PLANNED.\n"
)


def make_root(tmp_path: Path) -> Path:
    (tmp_path / "scripts").mkdir()
    shutil.copyfile(SCRIPT, tmp_path / "scripts" / SCRIPT.name)
    docs = tmp_path / "docs" / "validation"
    docs.mkdir(parents=True)
    for ident in CASES:
        (docs / f"{ident}_QUALIFICATION_CASE.md").write_text(GOOD, encoding="utf-8")
    return tmp_path


def run(root: Path, *args: str) -> subprocess.CompletedProcess[str]:
    return subprocess.run(
        [sys.executable, str(root / "scripts" / SCRIPT.name), *args],
        capture_output=True,
        text=True,
        timeout=10,
        check=False,
    )


def case_path(root: Path, ident: str = "EXT-NACA0012") -> Path:
    return root / "docs" / "validation" / f"{ident}_QUALIFICATION_CASE.md"


def test_nominal_and_help(tmp_path: Path) -> None:
    root = make_root(tmp_path)
    result = run(root)
    assert result.returncode == 0, result.stdout + result.stderr
    assert result.stdout.count(": PASS") == len(CASES) + 1
    help_result = run(root, "--help")
    assert help_result.returncode == 0
    assert "usage" in help_result.stdout.lower()


@pytest.mark.parametrize("args", [("--bogus",), ("extra",), ("--help", "extra"), ("",)])
def test_cli_rejects_unknown_arguments(tmp_path: Path, args: tuple[str, ...]) -> None:
    result = run(make_root(tmp_path), *args)
    assert result.returncode == 2
    assert "Traceback" not in result.stderr


def test_heading_style_sections_pass(tmp_path: Path) -> None:
    root = make_root(tmp_path)
    case_path(root).write_text(
        "## Reference:\nA reference.\n\n## Required evidence:\nEvidence.\n\n"
        "**Current status:** BLOCKED.\n",
        encoding="utf-8",
    )
    assert run(root).returncode == 0


@pytest.mark.parametrize(
    "content",
    [
        # Marker mentioned in prose, not a contract section.
        "See Reference: x, Required evidence: y, **Current status:** z.\n",
        # Markers only inside an HTML comment.
        "<!--\nReference: x\nRequired evidence: y\n**Current status:** z\n-->\n",
        # Markers only inside a fenced code block.
        "```\nReference: x\nRequired evidence: y\n**Current status:** z\n```\n",
        # Empty sections.
        "Reference:\nRequired evidence:\n**Current status:**\n",
        # Duplicated status section is ambiguous.
        GOOD + "\n**Current status:** PASS.\n",
        # Out-of-order sections.
        "**Current status:** z\nReference: x\nRequired evidence: y\n",
        # Missing a section entirely.
        "Reference: x\n**Current status:** z\n",
    ],
)
def test_invalid_contract_content_fails_without_pass_line(
    tmp_path: Path, content: str
) -> None:
    root = make_root(tmp_path)
    case_path(root).write_text(content, encoding="utf-8")
    result = run(root)
    assert result.returncode == 1
    assert "EXT-NACA0012: PASS" not in result.stdout
    assert "Traceback" not in result.stderr


@pytest.mark.parametrize(
    "payload",
    [
        b"Reference: x\xff\n",
        b"Reference: x\x00\n" + GOOD.encode(),
        GOOD.encode() + b"x" * (1024 * 1024 + 1),
    ],
)
def test_invalid_bytes_fail_cleanly(tmp_path: Path, payload: bytes) -> None:
    root = make_root(tmp_path)
    case_path(root).write_bytes(payload)
    result = run(root)
    assert result.returncode == 1
    assert "Traceback" not in result.stderr


def test_missing_and_non_regular_case_files_fail_cleanly(tmp_path: Path) -> None:
    root = make_root(tmp_path)
    case_path(root).unlink()
    result = run(root)
    assert result.returncode == 1
    assert "missing" in result.stdout

    case_path(root).mkdir()
    result = run(root)
    assert result.returncode == 1
    assert "Traceback" not in result.stderr


def test_symlink_case_file_is_rejected(tmp_path: Path) -> None:
    root = make_root(tmp_path)
    outside = tmp_path / "outside.md"
    outside.write_text(GOOD, encoding="utf-8")
    case_path(root).unlink()
    case_path(root).symlink_to(outside)
    result = run(root)
    assert result.returncode == 1
    assert "Traceback" not in result.stderr


@pytest.mark.skipif(not hasattr(os, "mkfifo"), reason="no FIFO support")
def test_fifo_case_file_does_not_block(tmp_path: Path) -> None:
    root = make_root(tmp_path)
    case_path(root).unlink()
    os.mkfifo(case_path(root))
    result = run(root)  # subprocess timeout bounds a blocking read
    assert result.returncode == 1
    assert "Traceback" not in result.stderr
