"""Fail-closed CLI validation for the sparse HDF5 inspector benchmark."""

from __future__ import annotations

import json
import os
import subprocess
import sys
from pathlib import Path

import pytest

REPOSITORY = Path(__file__).resolve().parents[2]
SCRIPT = REPOSITORY / "scripts" / "benchmark_cfdx_hdf5_inspector.py"
MIN_CELLS = "16667"


def run_cli(*args: str, timeout: float = 30) -> subprocess.CompletedProcess[str]:
    return subprocess.run(
        [sys.executable, str(SCRIPT), *args],
        capture_output=True,
        text=True,
        timeout=timeout,
        check=False,
    )


@pytest.mark.parametrize(
    "args",
    [
        ("--sizes", "abc"),
        ("--sizes", "1.5"),
        ("--sizes", "+16667"),
        ("--sizes", "016667"),
        ("--sizes", "16_667"),
        ("--sizes", " 16667 "),
        ("--sizes", "16667,,16668"),
        ("--sizes", "16667,16667"),
        ("--sizes", ""),
        ("--sizes", "16666"),
        ("--sizes", "100"),
        ("--sizes=-5",),
        ("--worker", "100"),
        ("--worker=-5",),
        ("--worker", "999999999999999999"),
        ("--siz", MIN_CELLS),
        ("--sizes", MIN_CELLS, "--sizes", MIN_CELLS),
        ("--worker", MIN_CELLS, "--output", "x.json"),
        ("--worker", MIN_CELLS, "--sizes", MIN_CELLS),
    ],
)
def test_invalid_cli_fails_cleanly(args):
    completed = run_cli(*args)
    assert completed.returncode == 2
    assert "Traceback" not in completed.stderr
    assert completed.stdout == ""


def test_minimum_size_runs_and_report_is_exact(tmp_path):
    output = tmp_path / "report.json"
    completed = run_cli("--sizes", MIN_CELLS, "--output", str(output))
    assert completed.returncode == 0, completed.stderr
    report = json.loads(output.read_text(encoding="utf-8"))
    assert json.loads(completed.stdout) == report
    result = report["results"][0]
    assert result["cells"] == 16667
    assert result["points"] == 4 * 16667
    assert result["faces"] == 6 * 16667
    assert result["sample_values"] == 30
    assert result["logical_dataset_bytes"] == 488 * 16667 + 32792
    assert result["field_statistics"]["mean"] == -0.5
    assert result["field_statistics"]["non_finite_count"] == 0


@pytest.mark.parametrize("kind", ["existing", "symlink", "directory", "devnull"])
def test_output_refuses_to_overwrite_or_follow(tmp_path, kind):
    if kind == "existing":
        output = tmp_path / "report.json"
        output.write_text("keep\n", encoding="utf-8")
    elif kind == "symlink":
        victim = tmp_path / "victim.txt"
        victim.write_text("keep\n", encoding="utf-8")
        output = tmp_path / "report.json"
        output.symlink_to(victim)
    elif kind == "directory":
        output = tmp_path / "report.json"
        output.mkdir()
    else:
        output = Path("/dev/null")
    completed = run_cli("--sizes", MIN_CELLS, "--output", str(output))
    assert completed.returncode == 2
    assert "Traceback" not in completed.stderr
    assert completed.stdout == ""
    if kind == "existing":
        assert output.read_text(encoding="utf-8") == "keep\n"
    if kind == "symlink":
        assert (tmp_path / "victim.txt").read_text(encoding="utf-8") == "keep\n"


def test_output_fifo_does_not_block(tmp_path):
    output = tmp_path / "report.json"
    os.mkfifo(output)
    completed = run_cli("--sizes", MIN_CELLS, "--output", str(output), timeout=10)
    assert completed.returncode == 2
    assert "Traceback" not in completed.stderr


def test_output_symlink_ancestor_refused(tmp_path):
    real = tmp_path / "real"
    real.mkdir()
    link = tmp_path / "link"
    link.symlink_to(real, target_is_directory=True)
    completed = run_cli("--sizes", MIN_CELLS, "--output", str(link / "report.json"))
    assert completed.returncode == 2
    assert not (real / "report.json").exists()
