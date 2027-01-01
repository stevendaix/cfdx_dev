"""Fail-closed validation tests for scripts/benchmark_volume_tiling.py."""

from __future__ import annotations

import json
import os
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path

import pytest

REPO_ROOT = Path(__file__).resolve().parents[2]
SCRIPT_PATH = REPO_ROOT / "scripts" / "benchmark_volume_tiling.py"
SPEC = spec_from_file_location("benchmark_volume_tiling_validation", SCRIPT_PATH)
assert SPEC is not None
assert SPEC.loader is not None
BENCH = module_from_spec(SPEC)
SPEC.loader.exec_module(BENCH)


def test_nominal_schema(tmp_path: Path) -> None:
    output = tmp_path / "nested" / "report.json"
    assert (
        BENCH.main(["--sizes", "1000", "--tile", "128", "--output", str(output)]) == 0
    )
    payload = json.loads(output.read_text(encoding="utf-8"))
    assert payload["kind"] == "CFDX-VOLUME-TILE-IO-BENCHMARK"
    assert payload["complete_gpu_certification"] is False
    (result,) = payload["results"]
    assert result["synthetic_cells"] == 1000
    assert result["tile_cells"] == 128
    assert result["gpu_render_fps"] is None
    assert result["physical_case"] is False


@pytest.mark.parametrize(
    "argv",
    [
        ["--tile", "0"],
        ["--tile", "-1"],
        ["--tile", "513"],
        ["--tile", "+128"],
        ["--tile", "0128"],
        ["--sizes", "1000,1000"],
        ["--sizes", "+1000"],
        ["--sizes", "1_000"],
        ["--sizes", " 1000"],
        ["--sizes", "1000,"],
        ["--sizes", ""],
        ["--sizes", "127"],
        ["--sizes", "100001"],
        ["--til", "128"],
        ["--tile", "128", "--tile", "64"],
        ["--sizes", "1000", "--sizes", "2000"],
        ["extra"],
    ],
)
def test_cli_rejected_cleanly(argv: list[str]) -> None:
    assert BENCH.main(argv) == 2


def test_output_never_overwrites(tmp_path: Path) -> None:
    output = tmp_path / "report.json"
    output.write_text("keep\n", encoding="utf-8")
    assert BENCH.main(["--sizes", "1000", "--output", str(output)]) == 2
    assert output.read_text(encoding="utf-8") == "keep\n"


def test_output_symlink_and_fifo_rejected(tmp_path: Path) -> None:
    target = tmp_path / "target.json"
    target.write_text("keep\n", encoding="utf-8")
    link = tmp_path / "link.json"
    link.symlink_to(target)
    assert BENCH.main(["--sizes", "1000", "--output", str(link)]) == 2
    assert target.read_text(encoding="utf-8") == "keep\n"
    fifo = tmp_path / "fifo.json"
    os.mkfifo(fifo)
    assert BENCH.main(["--sizes", "1000", "--output", str(fifo)]) == 2


def test_write_synthetic_grid_bounds(tmp_path: Path) -> None:
    for bad in (0, -1, 100_001, True, 1.5, "10"):
        with pytest.raises((TypeError, ValueError)):
            BENCH.write_synthetic_grid(tmp_path / "x.h5", bad)
