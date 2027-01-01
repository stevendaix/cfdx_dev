"""Benchmark metadata-only inspection and bounded samples on sparse HDF5 meshes.

The generated datasets have production-scale logical dimensions but contain no
materialized mesh payload. This isolates HDF5 metadata traversal and bounded
sampling; it is not a PyVista rendering benchmark.
"""

from __future__ import annotations

import argparse
import json
import math
import os
import platform
import re
import stat
import subprocess
import sys
import tempfile
import unicodedata
from pathlib import Path
from time import perf_counter
from typing import Any

import h5py

# scripts/cfdx.py shadows the installed package when this file is executed
# directly (Python puts the script directory at sys.path[0]). Resolve the
# source package explicitly before importing it, independent of PYTHONPATH.
_PACKAGE_ROOT = Path(__file__).resolve().parents[1] / "src" / "cfdx" / "python"
sys.path.insert(0, str(_PACKAGE_ROOT))

from cfdx.case_inspector import (
    inspect_cfdx_file,
    read_hdf5_dataset_sample,
    read_hdf5_dataset_statistics,
)

# The fixture only exercises metadata-only mode once the inspector preview
# limit is exceeded: faces = 6 * cells must be > 100_000, i.e. cells >= 16667
# (16666 keeps preview supported and the benchmark assertion fails).
_MIN_CELLS = 16_667
# Derived counts (connectivity = 24 * cells) must stay inside int64.
_MAX_CELLS = (2**63 - 1) // 24
_MAX_PATH_CHARS = 4096
_CANONICAL_INT = re.compile(r"(0|[1-9][0-9]*)\Z")
_WORKER_TIMEOUT_SECONDS = 600


def _validated_cells(value: object) -> int:
    if isinstance(value, bool) or not isinstance(value, int):
        raise ValueError("cell count must be an integer")  # noqa: TRY004
    if not _MIN_CELLS <= value <= _MAX_CELLS:
        raise ValueError(
            f"cell count must satisfy {_MIN_CELLS} <= cells <= {_MAX_CELLS}"
        )
    return value


def _parse_cells(text: object) -> int:
    if not isinstance(text, str) or _CANONICAL_INT.fullmatch(text) is None:
        raise ValueError("cell counts must be canonical integers")
    return _validated_cells(int(text))


def _parse_sizes(raw: object) -> list[int]:
    if not isinstance(raw, str) or not raw:
        raise ValueError("--sizes must contain canonical integer cell counts")
    sizes = [_parse_cells(part) for part in raw.split(",")]
    if len(set(sizes)) != len(sizes):
        raise ValueError("--sizes must not contain duplicates")
    return sizes


def _validated_output(value: object) -> Path:
    message = "output must be a non-empty string path"
    try:
        raw = os.fspath(value) if isinstance(value, (str, os.PathLike)) else None
    except Exception:  # noqa: BLE001 - a hostile __fspath__ is invalid input
        raise ValueError(message) from None
    if not isinstance(raw, str):
        raise ValueError(message)  # noqa: TRY004
    try:
        text = str.encode(raw, "utf-8").decode("utf-8")
    except UnicodeEncodeError:
        raise ValueError(message) from None
    if (
        not text.strip()
        or len(text) > _MAX_PATH_CHARS
        or any(
            unicodedata.category(char) in {"Cc", "Cf", "Cs", "Zl", "Zp"}
            for char in text
        )
    ):
        raise ValueError(message)
    path = Path(text)
    if not path.name:
        raise ValueError(message)
    return path


def _check_ancestors(path: Path) -> None:
    absolute = path if path.is_absolute() else Path.cwd() / path
    current = Path(absolute.anchor)
    for part in absolute.parts[1:-1]:
        current = current / part
        try:
            info = current.lstat()
        except FileNotFoundError:
            return
        except OSError as exc:
            raise ValueError("output ancestor is not accessible") from exc
        if stat.S_ISLNK(info.st_mode) or not stat.S_ISDIR(info.st_mode):
            raise ValueError("output ancestor must be a real directory")


def _check_output_absent(path: Path) -> None:
    _check_ancestors(path)
    if os.path.lexists(path):
        raise ValueError("output already exists; refusing to overwrite")


def _write_output(path: Path, data: str) -> None:
    _check_output_absent(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    _check_output_absent(path)
    temporary = path.parent / f".{path.name}.tmp-{os.getpid()}"
    descriptor = os.open(
        temporary, os.O_WRONLY | os.O_CREAT | os.O_EXCL | os.O_NOFOLLOW, 0o644
    )
    try:
        with os.fdopen(descriptor, "w", encoding="utf-8") as stream:
            stream.write(data)
            stream.flush()
            os.fsync(stream.fileno())
        os.link(temporary, path, follow_symlinks=False)
    finally:
        try:
            temporary.unlink()
        except OSError:
            pass


def _peak_rss_mb() -> float | None:
    try:
        import resource

        peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    except (ImportError, AttributeError):
        return None
    return float(peak / (1024 * 1024 if sys.platform == "darwin" else 1024))


def _create_sparse_case(path: Path, n_cells: int) -> None:
    n_points = 4 * n_cells
    n_faces = 6 * n_cells
    n_connectivity = 4 * n_faces
    with h5py.File(path, "w") as h5:
        h5.attrs["format"] = "CFDX-HDF5-mesh-v1"
        h5.attrs["n_cells"] = n_cells
        h5.attrs["source_case_name"] = f"sparse-{n_cells}-cells"
        points = h5.create_dataset(
            "points",
            shape=(n_points, 3),
            dtype="f8",
            chunks=(1024, 3),
        )
        # Materialize the chunk touched by the bounded sample. The rest of the
        # production-scale logical arrays remain sparse, isolating metadata
        # traversal while ensuring the sample exercises real chunk I/O.
        points[:11, :] = [
            [float(row * 3 + column) for column in range(3)] for row in range(11)
        ]
        for name, dtype in (
            ("owner", "i8"),
            ("neighbour", "i8"),
            ("patch_face_ids", "u8"),
        ):
            h5.create_dataset(
                name,
                shape=(n_faces,),
                dtype=dtype,
                chunks=(4096,),
            )
        h5.create_dataset(
            "face_vertices",
            shape=(n_connectivity,),
            dtype="u8",
            chunks=(4096,),
        )
        h5.create_dataset(
            "face_offsets",
            shape=(n_faces + 1,),
            dtype="u8",
            chunks=(4096,),
        )
        h5.create_dataset("patch_face_offsets", data=[0, n_faces])
        h5.create_dataset(
            "fields/scalar/p",
            shape=(n_cells,),
            dtype="f8",
            chunks=(4096,),
        )
        h5.create_dataset(
            "fields/scalar/temperature_probe",
            data=[float(value - 2048) for value in range(4096)],
            chunks=(512,),
        )


def _benchmark_one(n_cells: int) -> dict[str, Any]:
    n_cells = _validated_cells(n_cells)
    with tempfile.TemporaryDirectory(prefix="cfdx-hdf5-bench-") as directory:
        path = Path(directory) / f"case-{n_cells}.cfdx.h5"
        _create_sparse_case(path, n_cells)
        rss_before = _peak_rss_mb()

        start = perf_counter()
        summary = inspect_cfdx_file(path)
        inspect_ms = (perf_counter() - start) * 1000

        start = perf_counter()
        sample = read_hdf5_dataset_sample(path, "/points", max_values=32)
        sample_ms = (perf_counter() - start) * 1000

        start = perf_counter()
        statistics = read_hdf5_dataset_statistics(
            path, "/fields/scalar/temperature_probe"
        )
        statistics_ms = (perf_counter() - start) * 1000
        rss_after = _peak_rss_mb()

        if (
            summary.n_cells != n_cells
            or summary.n_points != 4 * n_cells
            or summary.n_faces != 6 * n_cells
            or summary.preview_supported
            or not summary.preview_block_reason
        ):
            raise RuntimeError("large sparse fixture did not hit metadata-only mode")
        if len(sample.values) != 30:
            raise RuntimeError("bounded dataset sample violated its 32-value cap")
        expected_sample = tuple(
            str(float(value)) for value in range(len(sample.values))
        )
        if sample.values != expected_sample:
            raise RuntimeError(
                "bounded sample did not read the materialized HDF5 chunk"
            )
        expected_rms = math.sqrt(
            sum(value * value for value in range(-2048, 2048)) / 4096
        )
        if (
            statistics.path != "/fields/scalar/temperature_probe"
            or statistics.value_count != 4096
            or statistics.finite_count != 4096
            or statistics.non_finite_count != 0
            or statistics.minimum != -2048.0
            or statistics.maximum != 2047.0
            or statistics.mean is None
            or not math.isclose(statistics.mean, -0.5, rel_tol=0.0, abs_tol=1e-12)
            or statistics.rms is None
            or not math.isclose(statistics.rms, expected_rms, rel_tol=1e-12)
            or statistics.scanned_bytes != 4096 * 8
        ):
            raise RuntimeError("streaming field statistics returned unexpected values")
        for elapsed in (inspect_ms, sample_ms, statistics_ms):
            if not math.isfinite(elapsed) or elapsed < 0.0:
                raise RuntimeError("benchmark timing is not finite")

        logical_bytes = sum(item.size_bytes or 0 for item in summary.datasets)
        with h5py.File(path, "r") as h5:
            points_allocated_bytes = int(h5["points"].id.get_storage_size())
        return {
            "cells": n_cells,
            "points": summary.n_points,
            "faces": summary.n_faces,
            "logical_dataset_bytes": logical_bytes,
            "allocated_dataset_bytes": sum(
                item.storage_bytes or 0 for item in summary.datasets
            ),
            "dataset_storage_audit": [
                {
                    "path": item.path,
                    "logical_bytes": item.size_bytes,
                    "allocated_bytes": item.storage_bytes,
                    "allocated_ratio": (
                        round(item.storage_ratio, 6)
                        if item.storage_ratio is not None
                        else None
                    ),
                    "chunks": item.chunks,
                    "compression": item.compression,
                }
                for item in summary.datasets
            ],
            "physical_file_bytes": path.stat().st_size,
            "points_allocated_bytes": points_allocated_bytes,
            "inspect_ms": round(inspect_ms, 3),
            "sample_ms": round(sample_ms, 3),
            "sample_values": len(sample.values),
            "field_statistics": {
                "path": statistics.path,
                "value_count": statistics.value_count,
                "finite_count": statistics.finite_count,
                "non_finite_count": statistics.non_finite_count,
                "minimum": statistics.minimum,
                "maximum": statistics.maximum,
                "mean": round(statistics.mean, 9)
                if statistics.mean is not None
                else None,
                "rms": round(statistics.rms, 9) if statistics.rms is not None else None,
                "scanned_bytes": statistics.scanned_bytes,
                "elapsed_ms": round(statistics_ms, 3),
            },
            "peak_rss_mb": round(rss_after, 3) if rss_after is not None else None,
            "rss_growth_mb": (
                round(max(0.0, rss_after - rss_before), 3)
                if rss_before is not None and rss_after is not None
                else None
            ),
            "preview_block_reason": summary.preview_block_reason,
        }


def _validated_worker_result(result: object, n_cells: int) -> dict[str, Any]:
    """Re-check the worker JSON against the exact sparse fixture."""
    if not isinstance(result, dict):
        raise RuntimeError("benchmark worker returned a non-object result")  # noqa: TRY004
    expected_logical = 488 * n_cells + 32_792
    checks = (
        result.get("cells") == n_cells,
        result.get("points") == 4 * n_cells,
        result.get("faces") == 6 * n_cells,
        result.get("logical_dataset_bytes") == expected_logical,
        result.get("sample_values") == 30,
        isinstance(result.get("preview_block_reason"), str)
        and bool(result["preview_block_reason"]),
    )
    if not all(checks):
        raise RuntimeError("benchmark worker result does not match the fixture")
    for key in ("inspect_ms", "sample_ms"):
        value = result.get(key)
        if (
            isinstance(value, bool)
            or not isinstance(value, (int, float))
            or not math.isfinite(value)
            or value < 0
        ):
            raise RuntimeError(f"benchmark worker returned an invalid {key}")
    allocated = result.get("allocated_dataset_bytes")
    points_allocated = result.get("points_allocated_bytes")
    physical = result.get("physical_file_bytes")
    if (
        isinstance(allocated, bool)
        or not isinstance(allocated, int)
        or isinstance(points_allocated, bool)
        or not isinstance(points_allocated, int)
        or isinstance(physical, bool)
        or not isinstance(physical, int)
        or not 0 < points_allocated <= allocated < expected_logical
        or not 0 < physical < expected_logical
    ):
        raise RuntimeError("benchmark worker returned inconsistent byte counts")
    audit = result.get("dataset_storage_audit")
    if not isinstance(audit, list) or not audit:
        raise RuntimeError("benchmark worker returned no dataset storage audit")
    by_path = {}
    for item in audit:
        if not isinstance(item, dict) or not isinstance(item.get("path"), str):
            raise RuntimeError("benchmark worker returned a malformed storage audit")  # noqa: TRY004
        if item["path"] in by_path:
            raise RuntimeError("benchmark worker returned duplicate dataset paths")
        by_path[item["path"]] = item
    points_audit = by_path.get("/points")
    if (
        points_audit is None
        or points_audit.get("logical_bytes") != 96 * n_cells
        or points_audit.get("allocated_bytes") != points_allocated
    ):
        raise RuntimeError("benchmark worker points audit does not match")
    statistics = result.get("field_statistics")
    if not isinstance(statistics, dict) or (
        statistics.get("path") != "/fields/scalar/temperature_probe"
        or statistics.get("value_count") != 4096
        or statistics.get("finite_count") != 4096
        or statistics.get("non_finite_count") != 0
        or statistics.get("minimum") != -2048.0
        or statistics.get("maximum") != 2047.0
        or statistics.get("mean") != -0.5
        or statistics.get("scanned_bytes") != 4096 * 8
    ):
        raise RuntimeError("benchmark worker statistics do not match the probe")
    return result


class _Parser(argparse.ArgumentParser):
    def error(self, message: str) -> None:
        raise ValueError(message)


def main(argv: list[str] | tuple[str, ...] | None = None) -> int:
    if argv is not None and (
        type(argv) not in (list, tuple) or not all(type(item) is str for item in argv)
    ):
        print("error: invalid argument list", file=sys.stderr)
        return 2
    tokens = list(sys.argv[1:] if argv is None else argv)
    parser = _Parser(description=__doc__, allow_abbrev=False)
    parser.add_argument(
        "--sizes",
        default="1000000,10000000,50000000",
        help="comma-separated logical cell counts",
    )
    parser.add_argument("--output")
    parser.add_argument("--worker", help=argparse.SUPPRESS)
    try:
        seen: set[str] = set()
        for token in tokens:
            name = token.split("=", 1)[0]
            if name.startswith("--"):
                if name in seen:
                    raise ValueError(f"duplicate option {name}")
                seen.add(name)
        args = parser.parse_args(tokens)
        if args.worker is not None:
            if "--sizes" in seen or "--output" in seen:
                raise ValueError("--worker cannot be combined with --sizes/--output")
            result = _benchmark_one(_parse_cells(args.worker))
            print(json.dumps(result, allow_nan=False))
            return 0
        sizes = _parse_sizes(args.sizes)
        output = _validated_output(args.output) if args.output is not None else None
        if output is not None:
            # Fail before any benchmark if the artifact cannot be published.
            _check_output_absent(output)
        results = []
        for size in sizes:
            try:
                completed = subprocess.run(
                    [
                        sys.executable,
                        str(Path(__file__).resolve()),
                        "--worker",
                        str(size),
                    ],
                    check=False,
                    capture_output=True,
                    text=True,
                    timeout=_WORKER_TIMEOUT_SECONDS,
                    env=os.environ.copy(),
                )
            except subprocess.TimeoutExpired as exc:
                raise RuntimeError(
                    f"benchmark worker timed out for {size} cells"
                ) from exc
            if completed.returncode != 0:
                raise RuntimeError(
                    f"benchmark worker failed for {size} cells "
                    f"(exit {completed.returncode})"
                )
            try:
                parsed = json.loads(
                    completed.stdout,
                    parse_constant=lambda name: (_ for _ in ()).throw(
                        ValueError(f"non-finite JSON constant {name}")
                    ),
                )
            except ValueError as exc:
                raise RuntimeError(
                    f"benchmark worker returned invalid JSON for {size} cells"
                ) from exc
            results.append(_validated_worker_result(parsed, size))
        report = {
            "scope": "metadata inspection and bounded HDF5 sampling only; no rendering",
            "environment": {
                "python": sys.version.split()[0],
                "platform": platform.platform(),
                "machine": platform.machine(),
                "logical_cpus": os.cpu_count(),
                "h5py": h5py.__version__,
                "hdf5": h5py.version.hdf5_version,
            },
            "results": results,
        }
        rendered = json.dumps(report, indent=2, allow_nan=False)
        if output is not None:
            _write_output(output, rendered + "\n")
        print(rendered)
    except SystemExit as exc:  # --help
        return int(exc.code or 0)
    except (ValueError, RuntimeError, OSError) as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
