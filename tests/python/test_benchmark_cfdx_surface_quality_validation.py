"""Fail-closed validation tests for scripts/benchmark_cfdx_surface_quality.py."""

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
SCRIPT_PATH = REPO_ROOT / "scripts" / "benchmark_cfdx_surface_quality.py"
SPEC = spec_from_file_location("benchmark_cfdx_surface_quality_validation", SCRIPT_PATH)
assert SPEC is not None
assert SPEC.loader is not None
BENCH = module_from_spec(SPEC)
SPEC.loader.exec_module(BENCH)


def test_nominal_small_resolution_and_schema(tmp_path: Path) -> None:
    output = tmp_path / "nested" / "report.json"
    result = BENCH.run_benchmark(output, 4)
    assert result["face_count"] == 16
    assert result["valid_face_count"] == 16
    assert result["warpage_ratio_max"] > 0.0
    payload = json.loads(output.read_text(encoding="utf-8"))
    assert payload == result
    assert list(payload) == [
        "benchmark",
        "fixture",
        "resolution",
        "face_count",
        "valid_face_count",
        "degenerate_face_count",
        "zero_length_edge_face_count",
        "face_area_min",
        "face_area_max",
        "edge_length_ratio_min",
        "edge_length_ratio_p95",
        "edge_length_ratio_max",
        "warpage_ratio_p95",
        "warpage_ratio_max",
        "worst_warpage_face_ids",
        "elapsed_ms",
        "notes",
    ]


@pytest.mark.parametrize("resolution", [2, 63, 141])
def test_advertised_resolution_bounds_actually_run(
    tmp_path: Path, resolution: int
) -> None:
    # Below 64 the fixed HDF5 chunks exceeded the dataset shape; above 141
    # the face count exceeds the analyzer budget.  Both used to traceback.
    result = BENCH.run_benchmark(tmp_path / f"r{resolution}.json", resolution)
    assert result["face_count"] == resolution * resolution


@pytest.mark.parametrize(
    "resolution",
    [True, False, 4.0, float("nan"), float("inf"), "4", None, 0, 1, -1, 142, 512],
)
def test_invalid_resolution_rejected(tmp_path: Path, resolution: object) -> None:
    with pytest.raises(ValueError, match="resolution"):
        BENCH.run_benchmark(tmp_path / "out.json", resolution)
    assert not (tmp_path / "out.json").exists()


def test_numpy_integer_resolution_is_normalized(tmp_path: Path) -> None:
    result = BENCH.run_benchmark(tmp_path / "out.json", np.int64(4))
    assert result["resolution"] == 4
    assert type(result["resolution"]) is int


@pytest.mark.parametrize("output", ["", "  ", None, 3, "bad\x00name.json", "a\nb.json"])
def test_invalid_output_rejected(tmp_path: Path, output: object) -> None:
    with pytest.raises(ValueError, match="output"):
        BENCH.run_benchmark(output, 4)  # type: ignore[arg-type]


def test_existing_output_is_not_overwritten(tmp_path: Path) -> None:
    output = tmp_path / "report.json"
    output.write_text("SENTINEL", encoding="utf-8")
    with pytest.raises(ValueError, match="already exists"):
        BENCH.run_benchmark(output, 4)
    assert output.read_text(encoding="utf-8") == "SENTINEL"


def test_symlink_output_does_not_touch_target(tmp_path: Path) -> None:
    victim = tmp_path / "victim.txt"
    victim.write_text("VICTIM", encoding="utf-8")
    link = tmp_path / "report.json"
    link.symlink_to(victim)
    with pytest.raises(ValueError, match="already exists"):
        BENCH.run_benchmark(link, 4)
    assert victim.read_text(encoding="utf-8") == "VICTIM"


def test_dangling_symlink_and_fifo_and_directory_rejected(tmp_path: Path) -> None:
    dangling = tmp_path / "dangling.json"
    dangling.symlink_to(tmp_path / "created.json")
    with pytest.raises(ValueError, match="already exists"):
        BENCH.run_benchmark(dangling, 4)
    assert not (tmp_path / "created.json").exists()

    fifo = tmp_path / "fifo.json"
    os.mkfifo(fifo)
    with pytest.raises(ValueError, match="already exists"):
        BENCH.run_benchmark(fifo, 4)

    directory = tmp_path / "dir.json"
    directory.mkdir()
    with pytest.raises(ValueError, match="already exists"):
        BENCH.run_benchmark(directory, 4)


def test_symlinked_ancestor_and_file_ancestor_rejected(tmp_path: Path) -> None:
    real = tmp_path / "real"
    real.mkdir()
    link = tmp_path / "link"
    link.symlink_to(real, target_is_directory=True)
    with pytest.raises(ValueError, match="ancestor"):
        BENCH.run_benchmark(link / "report.json", 4)
    assert not (real / "report.json").exists()

    plain = tmp_path / "plain.txt"
    plain.write_text("x", encoding="utf-8")
    with pytest.raises(ValueError, match="ancestor"):
        BENCH.run_benchmark(plain / "report.json", 4)


def _fake_report(**overrides: object) -> SimpleNamespace:
    values: dict[str, object] = {
        "face_count": 16,
        "valid_face_count": 16,
        "degenerate_face_ids": (),
        "zero_length_edge_face_ids": (),
        "face_area_min": 0.05,
        "face_area_max": 0.07,
        "edge_length_ratio_min": 1.0,
        "edge_length_ratio_p95": 1.05,
        "edge_length_ratio_max": 1.1,
        "warpage_ratio_p95": 0.001,
        "warpage_ratio_max": 0.002,
        "worst_warpage_face_ids": (1, 2),
    }
    values.update(overrides)
    return SimpleNamespace(**values)


@pytest.mark.parametrize(
    "overrides",
    [
        {"face_area_min": math.nan},
        {"warpage_ratio_max": math.inf},
        {"warpage_ratio_max": None},
        {"face_area_min": None},
        {"face_area_min": -1.0},
        {"face_area_min": 1.0, "face_area_max": 0.5},
        {"edge_length_ratio_min": 0.5},
        {"edge_length_ratio_p95": 2.0},
        {"warpage_ratio_p95": 0.5},
        {"warpage_ratio_max": 0.0, "warpage_ratio_p95": 0.0},
        {"degenerate_face_ids": (3,)},
        {"zero_length_edge_face_ids": (3,)},
        {"worst_warpage_face_ids": (999,)},
        {"worst_warpage_face_ids": (True,)},
        {"worst_warpage_face_ids": ()},
        {"face_count": 16.0},
        {"valid_face_count": 15},
    ],
)
def test_inconsistent_report_rejected_without_output(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, overrides: dict[str, object]
) -> None:
    monkeypatch.setattr(
        BENCH, "analyze_cfdx_surface_file", lambda path: _fake_report(**overrides)
    )
    output = tmp_path / "report.json"
    with pytest.raises(RuntimeError):
        BENCH.run_benchmark(output, 4)
    assert not output.exists()


@pytest.mark.parametrize(
    "argv",
    [
        ["--res", "4"],
        ["--resolution", "4", "--resolution", "8"],
        ["--output", "a.json", "--output", "b.json"],
        ["--resolution", "+4"],
        ["--resolution", "04"],
        ["--resolution", " 4"],
        ["--resolution", "4 "],
        ["--resolution", "1_0"],
        ["--resolution", "4.0"],
        ["--resolution", "-1"],
        ["--resolution", "142"],
        ["--unknown"],
        ["extra"],
        ["--resolution"],
        ["--output", ""],
    ],
)
def test_cli_rejects_noncanonical_arguments(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, argv: list[str]
) -> None:
    monkeypatch.chdir(tmp_path)
    assert BENCH.main(argv) == 2


def test_cli_nominal_and_help(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.chdir(tmp_path)
    assert BENCH.main(["--resolution=4", "--output=report.json"]) == 0
    assert json.loads((tmp_path / "report.json").read_text())["face_count"] == 16
    assert BENCH.main(["--help"]) == 0
    # A second run refuses to overwrite the published artifact.
    assert BENCH.main(["--resolution=4", "--output=report.json"]) == 2
