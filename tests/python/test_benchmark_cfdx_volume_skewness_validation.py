"""Fail-closed validation tests for scripts/benchmark_cfdx_volume_skewness.py."""

from __future__ import annotations

import json
import math
import os
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest

REPO_ROOT = Path(__file__).resolve().parents[2]
SCRIPT_PATH = REPO_ROOT / "scripts" / "benchmark_cfdx_volume_skewness.py"
SPEC = spec_from_file_location("benchmark_cfdx_volume_skewness_validation", SCRIPT_PATH)
assert SPEC is not None
assert SPEC.loader is not None
BENCH = module_from_spec(SPEC)
SPEC.loader.exec_module(BENCH)

EXPECTED_MAX = 0.0636953604762458


def _report(**overrides: object) -> SimpleNamespace:
    fields: dict[str, object] = {
        "cell_skewness": np.array([EXPECTED_MAX, EXPECTED_MAX]),
        "internal_face_count": 1,
        "threshold": 0.01,
        "max_skewness": EXPECTED_MAX,
        "p95_skewness": EXPECTED_MAX,
        "bad_cell_ids": (0, 1),
        "cell_neighbours": ((1,), (0,)),
    }
    fields.update(overrides)
    return SimpleNamespace(**fields)


def test_nominal_schema_and_values(tmp_path: Path) -> None:
    output = tmp_path / "nested" / "report.json"
    result = BENCH.run_benchmark(output)
    payload = json.loads(output.read_text(encoding="utf-8"))
    assert payload == result
    assert list(payload) == [
        "fixture",
        "cells",
        "internal_faces",
        "threshold",
        "max_skewness",
        "p95_skewness",
        "bad_cell_ids",
        "cell_neighbours",
        "elapsed_seconds",
        "metric_definition",
    ]
    assert payload["fixture"] == "two-tetrahedra-shared-skewed-face"
    assert payload["cells"] == 2
    assert payload["internal_faces"] == 1
    assert payload["threshold"] == 0.01
    assert payload["max_skewness"] == pytest.approx(EXPECTED_MAX)
    assert payload["p95_skewness"] == pytest.approx(EXPECTED_MAX)
    assert payload["bad_cell_ids"] == [0, 1]
    assert payload["cell_neighbours"] == [[1], [0]]
    assert math.isfinite(payload["elapsed_seconds"])
    assert payload["elapsed_seconds"] >= 0.0


@pytest.mark.parametrize("output", ["", "  ", None, 3, "bad\x00name.json", "a\nb.json"])
def test_invalid_output_rejected(output: object) -> None:
    with pytest.raises(ValueError, match="output"):
        BENCH.run_benchmark(output)  # type: ignore[arg-type]


def test_existing_output_is_not_overwritten(tmp_path: Path) -> None:
    output = tmp_path / "report.json"
    output.write_text("SENTINEL", encoding="utf-8")
    with pytest.raises(ValueError, match="already exists"):
        BENCH.run_benchmark(output)
    assert output.read_text(encoding="utf-8") == "SENTINEL"


def test_symlink_output_is_not_followed(tmp_path: Path) -> None:
    victim = tmp_path / "victim"
    victim.write_text("SENTINEL", encoding="utf-8")
    link = tmp_path / "link.json"
    link.symlink_to(victim)
    with pytest.raises(ValueError, match="already exists"):
        BENCH.run_benchmark(link)
    assert victim.read_text(encoding="utf-8") == "SENTINEL"


def test_dangling_symlink_output_is_not_created(tmp_path: Path) -> None:
    target = tmp_path / "missing.json"
    link = tmp_path / "link.json"
    link.symlink_to(target)
    with pytest.raises(ValueError, match="already exists"):
        BENCH.run_benchmark(link)
    assert not target.exists()


def test_fifo_output_is_rejected_without_blocking(tmp_path: Path) -> None:
    fifo = tmp_path / "fifo.json"
    os.mkfifo(fifo)
    with pytest.raises(ValueError, match="already exists"):
        BENCH.run_benchmark(fifo)


def test_device_output_is_rejected() -> None:
    with pytest.raises(ValueError, match="already exists"):
        BENCH.run_benchmark(Path("/dev/null"))


def test_symlink_ancestor_is_not_followed(tmp_path: Path) -> None:
    real = tmp_path / "real"
    real.mkdir()
    alias = tmp_path / "alias"
    alias.symlink_to(real, target_is_directory=True)
    with pytest.raises(ValueError, match="ancestor"):
        BENCH.run_benchmark(alias / "report.json")
    assert not (real / "report.json").exists()


def test_directory_output_is_clean_error(tmp_path: Path) -> None:
    with pytest.raises(ValueError, match="already exists"):
        BENCH.run_benchmark(tmp_path)


def test_file_parent_is_clean_error(tmp_path: Path) -> None:
    parent = tmp_path / "file"
    parent.write_text("x", encoding="utf-8")
    with pytest.raises(ValueError, match="ancestor"):
        BENCH.run_benchmark(parent / "report.json")


@pytest.mark.parametrize(
    "overrides",
    [
        {"max_skewness": float("nan")},
        {"max_skewness": float("inf")},
        {"max_skewness": -1.0},
        {"max_skewness": 0.005},
        {"max_skewness": None},
        {"max_skewness": True},
        {"p95_skewness": float("nan")},
        {"p95_skewness": -3.0},
        {"p95_skewness": EXPECTED_MAX * 2},
        {"threshold": 0.5},
        {"threshold": float("nan")},
        {"internal_face_count": 0},
        {"internal_face_count": 2},
        {"internal_face_count": True},
        {"internal_face_count": 1.0},
        {"bad_cell_ids": (5, 7)},
        {"bad_cell_ids": (0,)},
        {"bad_cell_ids": (0, 0)},
        {"bad_cell_ids": [0, 1]},
        {"bad_cell_ids": (0, True)},
        {"cell_neighbours": ((9,), ())},
        {"cell_neighbours": ((1,), (0,), ())},
        {"cell_neighbours": [[1], [0]]},
        {"cell_skewness": np.array([EXPECTED_MAX])},
        {"cell_skewness": np.array([EXPECTED_MAX, float("nan")])},
        {"cell_skewness": np.array([0.001, 0.001])},
        {"cell_skewness": [EXPECTED_MAX, EXPECTED_MAX]},
        {"cell_skewness": np.array([1, 1])},
    ],
)
def test_inconsistent_report_is_rejected(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, overrides: dict[str, object]
) -> None:
    monkeypatch.setattr(
        BENCH, "analyze_cfdx_volume_skewness", lambda *a, **k: _report(**overrides)
    )
    output = tmp_path / "report.json"
    with pytest.raises(RuntimeError, match="skewness|fixture|report"):
        BENCH.run_benchmark(output)
    assert not output.exists()


def test_cli_rejects_abbreviation_and_duplicates(tmp_path: Path) -> None:
    output = tmp_path / "report.json"
    assert BENCH.main(["--out", str(output)]) == 2
    assert BENCH.main(["--output", str(output), "--output", str(output)]) == 2
    assert not output.exists()


def test_cli_unknown_and_missing_are_clean_errors(tmp_path: Path) -> None:
    assert BENCH.main(["--bogus"]) == 2
    assert BENCH.main([]) == 2
    assert BENCH.main(["--output"]) == 2


def test_cli_help_and_nominal_return_zero(tmp_path: Path) -> None:
    assert BENCH.main(["--help"]) == 0
    output = tmp_path / "report.json"
    assert BENCH.main(["--output", str(output)]) == 0
    assert json.loads(output.read_text(encoding="utf-8"))["cells"] == 2
    # A rerun onto the existing artifact is refused, not overwritten.
    assert BENCH.main(["--output", str(output)]) == 2
