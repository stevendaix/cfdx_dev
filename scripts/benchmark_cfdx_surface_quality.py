"""Generate a reproducible HDF5 surface-quality diagnostic artifact.

The probe builds a deterministic warped quad surface, analyzes it through
``cfdx.mesh_quality.analyze_cfdx_surface_file`` and publishes the measured
diagnostics as JSON.  It fails closed: the resolution must be an exact
integer whose face count fits the analyzer's surface budget, every reported
metric must be finite and mutually consistent, and the output must not
already exist (no overwrite, symlink, FIFO or device is ever followed or
blocked on).  The artifact is written atomically without replacing any
existing file.
"""

from __future__ import annotations

import argparse
import json
import math
import os
import re
import stat
import sys
import tempfile
import unicodedata
from pathlib import Path
from time import perf_counter

REPOSITORY_ROOT = Path(__file__).resolve().parents[1]
PYTHON_PACKAGE_ROOT = REPOSITORY_ROOT / "src" / "cfdx" / "python"
sys.path.insert(0, str(PYTHON_PACKAGE_ROOT))

import h5py
import numpy as np
from cfdx.mesh_quality import SURFACE_QUALITY_MAX_FACES, analyze_cfdx_surface_file

MIN_RESOLUTION = 2
# resolution**2 faces must fit the analyzer budget; a larger advertised
# bound only failed later inside the analyzer with a traceback.
MAX_RESOLUTION = math.isqrt(SURFACE_QUALITY_MAX_FACES)
_MAX_PATH_CHARS = 4096
_CANONICAL_INT = re.compile(r"(0|[1-9][0-9]*)\Z")


def _validated_resolution(value: object) -> int:
    if isinstance(value, (bool, np.bool_)) or not isinstance(value, (int, np.integer)):
        raise ValueError("resolution must be an integer")  # noqa: TRY004
    resolution = int(value)
    if not MIN_RESOLUTION <= resolution <= MAX_RESOLUTION:
        raise ValueError(
            f"resolution must be between {MIN_RESOLUTION} and {MAX_RESOLUTION}"
        )
    return resolution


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
        # link() fails if the destination appeared meanwhile: the artifact
        # is published atomically and never replaces an existing file.
        os.link(temporary, path, follow_symlinks=False)
    finally:
        try:
            temporary.unlink()
        except OSError:
            pass


def _exact_count(value: object, label: str) -> int:
    if isinstance(value, (bool, np.bool_)) or not isinstance(value, (int, np.integer)):
        raise RuntimeError(f"surface quality report has an invalid {label}")  # noqa: TRY004
    return int(value)


def _finite_metric(value: object, label: str) -> float:
    if isinstance(value, (bool, np.bool_)) or not isinstance(
        value, (int, float, np.integer, np.floating)
    ):
        raise RuntimeError(f"surface quality report has an invalid {label}")  # noqa: TRY004
    metric = float(value)
    if not math.isfinite(metric):
        raise RuntimeError(f"surface quality report has a non-finite {label}")
    return metric


def _face_ids(value: object, label: str, face_count: int) -> list[int]:
    if type(value) is not tuple:
        raise RuntimeError(f"surface quality report has an invalid {label}")
    ids = [_exact_count(item, label) for item in value]
    if len(set(ids)) != len(ids) or any(not 0 <= item < face_count for item in ids):
        raise RuntimeError(f"surface quality report has an invalid {label}")
    return ids


def _validated_result(
    report: object, resolution: int, elapsed_ms: float
) -> dict[str, object]:
    expected_faces = resolution * resolution
    face_count = _exact_count(getattr(report, "face_count", None), "face_count")
    valid_face_count = _exact_count(
        getattr(report, "valid_face_count", None), "valid_face_count"
    )
    if face_count != expected_faces or valid_face_count != expected_faces:
        raise RuntimeError(
            "surface quality analysis did not cover every generated face"
        )
    degenerate = _face_ids(
        getattr(report, "degenerate_face_ids", None),
        "degenerate_face_ids",
        expected_faces,
    )
    zero_length = _face_ids(
        getattr(report, "zero_length_edge_face_ids", None),
        "zero_length_edge_face_ids",
        expected_faces,
    )
    # Every generated face is valid, so no face may be reported degenerate
    # (a zero-length edge makes a face degenerate in the analyzer).
    if degenerate or zero_length:
        raise RuntimeError("surface quality report is inconsistent with valid faces")
    worst = _face_ids(
        getattr(report, "worst_warpage_face_ids", None),
        "worst_warpage_face_ids",
        expected_faces,
    )
    if not worst or len(worst) > 20:
        raise RuntimeError("surface quality report has invalid worst_warpage_face_ids")

    face_area_min = _finite_metric(
        getattr(report, "face_area_min", None), "face_area_min"
    )
    face_area_max = _finite_metric(
        getattr(report, "face_area_max", None), "face_area_max"
    )
    edge_ratio_min = _finite_metric(
        getattr(report, "edge_length_ratio_min", None), "edge_length_ratio_min"
    )
    edge_ratio_p95 = _finite_metric(
        getattr(report, "edge_length_ratio_p95", None), "edge_length_ratio_p95"
    )
    edge_ratio_max = _finite_metric(
        getattr(report, "edge_length_ratio_max", None), "edge_length_ratio_max"
    )
    warpage_p95 = _finite_metric(
        getattr(report, "warpage_ratio_p95", None), "warpage_ratio_p95"
    )
    warpage_max = _finite_metric(
        getattr(report, "warpage_ratio_max", None), "warpage_ratio_max"
    )
    if not 0.0 < face_area_min <= face_area_max:
        raise RuntimeError("surface quality report has inconsistent face areas")
    if not 1.0 <= edge_ratio_min <= edge_ratio_p95 <= edge_ratio_max:
        raise RuntimeError("surface quality report has inconsistent edge ratios")
    if not 0.0 <= warpage_p95 <= warpage_max:
        raise RuntimeError("surface quality report has inconsistent warpage ratios")
    if warpage_max <= 0.0:
        raise RuntimeError("warped-surface probe did not produce nonzero warpage")
    if not math.isfinite(elapsed_ms) or elapsed_ms < 0.0:
        raise RuntimeError("surface quality timing is not finite")

    return {
        "benchmark": "cfdx_surface_quality",
        "fixture": "synthetic_warped_quad_surface",
        "resolution": resolution,
        "face_count": face_count,
        "valid_face_count": valid_face_count,
        "degenerate_face_count": len(degenerate),
        "zero_length_edge_face_count": len(zero_length),
        "face_area_min": face_area_min,
        "face_area_max": face_area_max,
        "edge_length_ratio_min": edge_ratio_min,
        "edge_length_ratio_p95": edge_ratio_p95,
        "edge_length_ratio_max": edge_ratio_max,
        "warpage_ratio_p95": warpage_p95,
        "warpage_ratio_max": warpage_max,
        "worst_warpage_face_ids": worst,
        "elapsed_ms": round(elapsed_ms, 3),
        "notes": (
            "Synthetic surface-only diagnostic; does not measure volume-cell "
            "quality, mesh rendering, solver throughput or mesh repair."
        ),
    }


def run_benchmark(output: Path, resolution: int = 128) -> dict[str, object]:
    """Build a deterministic warped quad surface and export measured diagnostics."""
    resolution = _validated_resolution(resolution)
    output = _validated_output(output)
    # Fail before the expensive probe if the artifact cannot be published.
    _check_output_absent(output)
    coordinates = np.linspace(0.0, 1.0, resolution + 1)
    xx, yy = np.meshgrid(coordinates, coordinates, indexing="xy")
    zz = 0.01 * np.sin(np.pi * xx) * np.sin(np.pi * yy)
    points = np.column_stack((xx.ravel(), yy.ravel(), zz.ravel()))

    i, j = np.meshgrid(
        np.arange(resolution, dtype=np.int64),
        np.arange(resolution, dtype=np.int64),
        indexing="xy",
    )
    lower_left = (j * (resolution + 1) + i).ravel()
    face_vertices = np.column_stack(
        (
            lower_left,
            lower_left + 1,
            lower_left + resolution + 2,
            lower_left + resolution + 1,
        )
    ).ravel()
    face_offsets = np.arange(0, face_vertices.size + 1, 4, dtype=np.int64)

    with tempfile.TemporaryDirectory(prefix="cfdx-surface-quality-") as directory:
        path = Path(directory) / "warped-surface.cfdx.h5"
        with h5py.File(path, "w") as h5:
            # Chunk shapes must not exceed the dataset shape: the previous
            # fixed chunks made every resolution below 64 fail in h5py.
            h5.create_dataset(
                "points", data=points, chunks=(min(4096, points.shape[0]), 3)
            )
            h5.create_dataset(
                "face_vertices",
                data=face_vertices,
                chunks=(min(16384, face_vertices.size),),
            )
            h5.create_dataset(
                "face_offsets",
                data=face_offsets,
                chunks=(min(4096, face_offsets.size),),
            )
        start = perf_counter()
        report = analyze_cfdx_surface_file(path)
        elapsed_ms = (perf_counter() - start) * 1000.0

    result = _validated_result(report, resolution, elapsed_ms)
    payload = json.dumps(result, indent=2, allow_nan=False) + "\n"
    _write_output(output, payload)
    return result


class _Parser(argparse.ArgumentParser):
    def error(self, message: str) -> None:
        raise ValueError(message)


def _parse_resolution(text: str) -> int:
    if not _CANONICAL_INT.fullmatch(text):
        raise ValueError(f"invalid --resolution value: {text!r}")
    return _validated_resolution(int(text))


def main(argv: list[str] | tuple[str, ...] | None = None) -> int:
    if argv is not None and (
        type(argv) not in (list, tuple) or not all(type(item) is str for item in argv)
    ):
        print("error: invalid argument list", file=sys.stderr)
        return 2
    tokens = list(sys.argv[1:] if argv is None else argv)
    parser = _Parser(description=__doc__, allow_abbrev=False)
    parser.add_argument("--output", default="artifacts/cfdx-surface-quality.json")
    parser.add_argument("--resolution", default="128")
    try:
        seen: set[str] = set()
        for token in tokens:
            name = token.split("=", 1)[0]
            if name.startswith("--"):
                if name in seen:
                    raise ValueError(f"duplicate option {name}")
                seen.add(name)
        args = parser.parse_args(tokens)
        output = _validated_output(args.output)
        resolution = _parse_resolution(args.resolution)
        result = run_benchmark(output, resolution)
    except SystemExit as exc:  # --help
        return int(exc.code or 0)
    except (ValueError, RuntimeError, OSError) as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 2
    print(
        f"Surface quality export: faces={result['face_count']}, "
        f"warpage_max={result['warpage_ratio_max']:.6g}, "
        f"elapsed_ms={result['elapsed_ms']:.3f}, output={output}"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
