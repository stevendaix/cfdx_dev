"""Fail-closed validation tests for scripts/check_lean_placeholders.py."""

from __future__ import annotations

import os
import shutil
import subprocess
import sys
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path

import pytest

REPO_ROOT = Path(__file__).resolve().parents[2]
SCRIPT_PATH = REPO_ROOT / "scripts" / "check_lean_placeholders.py"
SPEC = spec_from_file_location("check_lean_placeholders_validation", SCRIPT_PATH)
assert SPEC is not None
assert SPEC.loader is not None
GUARD = module_from_spec(SPEC)
SPEC.loader.exec_module(GUARD)


def violations(source: str) -> list[str]:
    return GUARD.find_violations(source, "fixture.lean")


# --- bypasses of the old line-anchored axiom regex / token set ---


@pytest.mark.parametrize(
    "source",
    [
        "@[simp] axiom bogus : False",
        "set_option maxHeartbeats 0 in axiom bogus : False",
        "/-- doc -/ axiom bogus : False",
        "end Foo\ntheorem ok : True := trivial axiom bogus : False",
        "private\n  axiom bogus : False",
        'macro "x" : command => `(axiom bogus : False)',
        "theorem bogus : False := sorryAx False",
        "theorem bogus : False := _root_.sorryAx False",
        "theorem bogus : True := by admit",
        'def s : String := "--"\ntheorem bogus : False := sorry',
        "def c : Char := '\"'\ntheorem bogus : False := sorry",
        'def s := s!"value {sorry}"',
        'def s := s!"{fun x => x} tail"\ntheorem bogus : False := sorry',
    ],
)
def test_placeholders_and_axioms_are_rejected(source: str) -> None:
    assert violations(source), source


# --- false positives: mentions in comments / strings are not placeholders ---


@pytest.mark.parametrize(
    "source",
    [
        "-- never use sorry or admit here\ntheorem ok : True := trivial",
        "/- sorry admit\n   axiom bogus : False\n-/\ntheorem ok : True := trivial",
        "/- outer /- inner -/ still comment sorry -/ theorem ok : True := trivial",
        "/-- The word sorry in documentation. -/\ntheorem ok : True := trivial",
        'def s : String := "sorry admit axiom bogus"',
        'def s : String := r#"sorry"#',
        'def s : String := r##"a "# sorry"##',
        "def sorryCount : Nat := 0",
        "def admit' : Nat := 0",
        "def axiom' : Nat := 0",
        "#print axioms Nat.add_comm",
        "theorem ok : True := trivial",
    ],
)
def test_mentions_and_similar_identifiers_are_accepted(source: str) -> None:
    assert violations(source) == [], source


def test_violations_are_ordered_by_position_with_lines() -> None:
    source = "axiom a : False\ntheorem b : False := sorry\n"
    found = violations(source)
    assert found == ["fixture.lean:1: axiom declaration", "fixture.lean:2: sorry"]


@pytest.mark.parametrize(
    "source",
    [
        "/- unterminated comment\ntheorem ok : True := trivial",
        'def s : String := "unterminated',
        'def s : String := r#"unterminated',
    ],
)
def test_unterminated_lexical_constructs_raise(source: str) -> None:
    with pytest.raises(ValueError):
        violations(source)


# --- whole-tree behaviour, exercised through a copied script ---


def make_tree(tmp_path: Path) -> Path:
    """Copy the guard into a synthetic repo layout and return its path."""
    script = tmp_path / "scripts" / "check_lean_placeholders.py"
    script.parent.mkdir(parents=True)
    shutil.copy(SCRIPT_PATH, script)
    lean = tmp_path / "formal" / "lean"
    (lean / "CFDX").mkdir(parents=True)
    (lean / "CFDX.lean").write_text("import CFDX.Good\n", encoding="utf-8")
    (lean / "CFDX" / "Good.lean").write_text(
        "theorem ok : True := trivial\n", encoding="utf-8"
    )
    return script


def run_guard(script: Path, *args: str) -> subprocess.CompletedProcess[str]:
    try:
        return subprocess.run(
            [sys.executable, str(script), *args],
            capture_output=True,
            text=True,
            timeout=10,
            check=False,
        )
    except subprocess.TimeoutExpired:
        pytest.fail("guard hung instead of failing closed")


def test_clean_tree_passes(tmp_path: Path) -> None:
    result = run_guard(make_tree(tmp_path))
    assert result.returncode == 0, result.stderr
    assert "passed" in result.stdout


def test_root_module_is_scanned(tmp_path: Path) -> None:
    script = make_tree(tmp_path)
    (tmp_path / "formal" / "lean" / "CFDX.lean").write_text(
        "axiom bogus : False\n", encoding="utf-8"
    )
    result = run_guard(script)
    assert result.returncode == 1
    assert "CFDX.lean:1: axiom declaration" in result.stdout


def test_missing_root_module_fails(tmp_path: Path) -> None:
    script = make_tree(tmp_path)
    (tmp_path / "formal" / "lean" / "CFDX.lean").unlink()
    result = run_guard(script)
    assert result.returncode == 1
    assert "Traceback" not in result.stderr


def test_empty_source_directory_fails(tmp_path: Path) -> None:
    script = make_tree(tmp_path)
    (tmp_path / "formal" / "lean" / "CFDX" / "Good.lean").unlink()
    result = run_guard(script)
    assert result.returncode == 1
    assert "Traceback" not in result.stderr


def test_non_utf8_and_nul_fail_without_traceback(tmp_path: Path) -> None:
    script = make_tree(tmp_path)
    target = tmp_path / "formal" / "lean" / "CFDX" / "Good.lean"
    target.write_bytes(b"theorem ok : True := trivial \xff\n")
    result = run_guard(script)
    assert result.returncode == 1
    assert "Traceback" not in result.stderr
    target.write_bytes(b"theorem ok : True := trivial\x00\n")
    result = run_guard(script)
    assert result.returncode == 1
    assert "Traceback" not in result.stderr


def test_directory_named_lean_fails_without_traceback(tmp_path: Path) -> None:
    script = make_tree(tmp_path)
    (tmp_path / "formal" / "lean" / "CFDX" / "Bad.lean").mkdir()
    result = run_guard(script)
    assert result.returncode == 1
    assert "Traceback" not in result.stderr


def test_symlinked_source_is_refused(tmp_path: Path) -> None:
    script = make_tree(tmp_path)
    outside = tmp_path / "outside.lean"
    outside.write_text("theorem ok : True := trivial\n", encoding="utf-8")
    os.symlink(outside, tmp_path / "formal" / "lean" / "CFDX" / "Link.lean")
    result = run_guard(script)
    assert result.returncode == 1
    assert "symlink" in result.stderr


@pytest.mark.skipif(not hasattr(os, "mkfifo"), reason="needs mkfifo")
def test_fifo_source_does_not_hang(tmp_path: Path) -> None:
    script = make_tree(tmp_path)
    os.mkfifo(tmp_path / "formal" / "lean" / "CFDX" / "Pipe.lean")
    result = run_guard(script)
    assert result.returncode == 1
    assert "Traceback" not in result.stderr


def test_oversized_source_is_refused(tmp_path: Path) -> None:
    script = make_tree(tmp_path)
    target = tmp_path / "formal" / "lean" / "CFDX" / "Good.lean"
    target.write_text("--" + "x" * (5 * 1024 * 1024) + "\n", encoding="utf-8")
    result = run_guard(script)
    assert result.returncode == 1
    assert "Traceback" not in result.stderr


@pytest.mark.parametrize("args", [["--bogus"], ["extra"], ["--help", "extra"]])
def test_cli_rejects_unknown_arguments(tmp_path: Path, args: list[str]) -> None:
    result = run_guard(make_tree(tmp_path), *args)
    assert result.returncode == 2
    assert "Traceback" not in result.stderr


def test_cli_help(tmp_path: Path) -> None:
    result = run_guard(make_tree(tmp_path), "--help")
    assert result.returncode == 0
    assert "usage" in result.stdout.lower()
