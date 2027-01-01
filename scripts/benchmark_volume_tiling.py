"""Bounded synthetic HDF5 volume tile benchmark (I/O only, not GPU FPS).

The benchmark uses independently defined hexahedral cells, preserves original
cell identity and reports wall time/RSS. It is not a physical CFD qualification
nor a benchmark of distributed VTK, GPU rendering or a 50M-cell production mesh.
"""

from __future__ import annotations

import argparse
import json
import os
import re
import resource
import sys
import tempfile
import time
from pathlib import Path

import h5py
import numpy as np

# Execute with: PYTHONPATH=src/cfdx/python python -m scripts.benchmark_volume_tiling
from cfdx.volume_partitions import MAX_TILE_BYTES, read_volume_partition

_FACES = np.asarray(
    (
        (0, 3, 2, 1),
        (4, 5, 6, 7),
        (0, 1, 5, 4),
        (3, 7, 6, 2),
        (0, 4, 7, 3),
        (1, 2, 6, 5),
    ),
    dtype=np.int64,
)


def write_synthetic_grid(path: Path, n: int):
    if isinstance(n, bool) or not isinstance(n, int):
        raise TypeError("synthetic benchmark size must be an integer")
    if not 1 <= n <= 100_000:
        raise ValueError("synthetic benchmark size outside 1..100000")
    x = np.arange(n, dtype=np.float64)
    xyz = np.zeros((n, 8, 3), dtype=np.float64)
    xyz[:, :, 0] = x[:, None] + np.asarray([0, 1, 1, 0, 0, 1, 1, 0])
    xyz[:, :, 1] = np.asarray([0, 0, 1, 1, 0, 0, 1, 1])
    xyz[:, :, 2] = np.asarray([0, 0, 0, 0, 1, 1, 1, 1])
    vertices = (_FACES[None, :, :] + (8 * np.arange(n))[:, None, None]).reshape(-1)
    with h5py.File(path, "w") as h5:
        h5.create_dataset(
            "points", data=xyz.reshape(-1, 3), chunks=(min(8192, n * 8), 3)
        )
        h5.create_dataset("face_vertices", data=vertices, chunks=(min(16384, n * 24),))
        h5.create_dataset(
            "face_offsets", data=np.arange(0, n * 24 + 1, 4, dtype=np.int64)
        )
        h5.create_dataset("cell_faces", data=np.arange(n * 6, dtype=np.int64))
        h5.create_dataset(
            "cell_offsets", data=np.arange(0, n * 6 + 1, 6, dtype=np.int64)
        )
        h5.create_dataset("fields/scalar/T", data=np.linspace(273.0, 373.0, n))
        h5["fields/scalar/T"].attrs["units"] = "K"


def run_sizes(sizes: list[int], tile: int):
    data = []
    with tempfile.TemporaryDirectory(prefix="cfdx-tiles-") as root:
        for n in sizes:
            path = Path(root) / f"mesh_{n}.h5"
            write_synthetic_grid(path, n)
            start = max(0, n // 2 - tile // 2)
            start = min(start, n - tile)
            begin = time.perf_counter()
            part = read_volume_partition(
                path, start, count=tile, field="/fields/scalar/T"
            )
            seconds = time.perf_counter() - begin
            resident = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
            if (
                len(part.original_cell_ids) != tile
                or part.original_cell_ids[0] != start
            ):
                raise RuntimeError("tile reader failed original IDs")
            data.append(
                {
                    "synthetic_cells": n,
                    "tile_cells": tile,
                    "seconds": round(seconds, 6),
                    "maxrss_kib": resident,
                    "tile_fractions": part.fraction,
                    "points_in_tile": len(part.points),
                    "max_tile_bytes": MAX_TILE_BYTES,
                    "gpu_render_fps": None,
                    "physical_case": False,
                }
            )
    return data


_INT = re.compile(r"(0|[1-9][0-9]*)\Z")


def _parse_sizes(raw: str) -> list[int]:
    parts = raw.split(",")
    if not parts or any(_INT.fullmatch(part) is None for part in parts):
        raise ValueError("sizes must be canonical comma-separated integers")
    sizes = [int(part) for part in parts]
    if len(set(sizes)) != len(sizes):
        raise ValueError("sizes must not contain duplicates")
    return sizes


def _write_output(path: Path, payload: str) -> None:
    parent = path.parent
    if parent != Path("."):
        parent.mkdir(parents=True, exist_ok=True)
        if parent.is_symlink() or not parent.is_dir():
            raise ValueError("output parent must be a real directory")
    if path.is_symlink() or path.exists():
        raise ValueError("output already exists; refusing to overwrite")
    fd, tmp_name = tempfile.mkstemp(dir=parent, prefix=".cfdx-tiles-", suffix=".tmp")
    tmp = Path(tmp_name)
    try:
        with os.fdopen(fd, "w", encoding="utf-8") as stream:
            stream.write(payload)
        os.link(tmp, path)
    finally:
        tmp.unlink(missing_ok=True)


def main(argv=None):
    parser = argparse.ArgumentParser(allow_abbrev=False)
    parser.add_argument("--sizes", default="1000,10000")
    parser.add_argument("--tile", default="128")
    parser.add_argument("--output", type=Path)
    argv = list(sys.argv[1:] if argv is None else argv)
    seen = set()
    for token in argv:
        if token.startswith("--"):
            name = token[2:].split("=", 1)[0]
            if name in seen:
                print(f"error: duplicate option --{name}", file=sys.stderr)
                return 2
            seen.add(name)
    try:
        args = parser.parse_args(argv)
    except SystemExit as exc:
        return int(exc.code or 0) if exc.code != 0 else 0
    try:
        if _INT.fullmatch(args.tile) is None:
            raise ValueError("tile must be a canonical integer")
        tile = int(args.tile)
        if not 1 <= tile <= 512:
            raise ValueError("tile must satisfy 1 <= tile <= 512")
        sizes = _parse_sizes(args.sizes)
        if any(n < tile or n > 100_000 for n in sizes):
            raise ValueError("all synthetic sizes must satisfy tile <= size <= 100000")
        data = {
            "kind": "CFDX-VOLUME-TILE-IO-BENCHMARK",
            "scope": "synthetic CPU I/O only",
            "complete_gpu_certification": False,
            "results": run_sizes(sizes, tile),
        }
        payload = json.dumps(data, indent=2, allow_nan=False) + "\n"
        if args.output:
            _write_output(args.output, payload)
        else:
            print(payload, end="")
    except (OSError, RuntimeError, TypeError, ValueError) as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
