"""Generate a deterministic volume-skewness diagnostic JSON artifact.

The probe builds two tetrahedra sharing one skewed internal face, analyzes
them through ``cfdx.volume_mesh_quality.analyze_cfdx_volume_skewness`` and
publishes the measured diagnostics as JSON.  It fails closed: every
reported value must match the synthetic fixture exactly (two cells, one
internal face, both cells above the threshold, symmetric neighbours,
finite and mutually consistent skewness), and the output must not already
exist (no overwrite, symlink, FIFO or device is ever followed or blocked
on).  The artifact is written atomically without replacing any existing
file.
"""

from __future__ import annotations

import argparse
import json
import math
import os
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
from cfdx.volume_mesh_quality import analyze_cfdx_volume_skewness

_THRESHOLD = 0.01
_MAX_PATH_CHARS = 4096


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


def _finite_metric(value: object, label: str) -> float:
    if isinstance(value, (bool, np.bool_)) or not isinstance(
        value, (int, float, np.integer, np.floating)
    ):
        raise RuntimeError(f"volume skewness report has an invalid {label}")  # noqa: TRY004
    metric = float(value)
    if not math.isfinite(metric):
        raise RuntimeError(f"volume skewness report has a non-finite {label}")
    return metric


def _validated_result(report: object, elapsed: float) -> dict[str, object]:
    # The fixture is fixed, so the report is checked against it exactly:
    # a length-only check used to publish out-of-range bad cell ids, NaN
    # metrics (invalid JSON) and asymmetric neighbours verbatim.
    cell_skewness = getattr(report, "cell_skewness", None)
    if (
        type(cell_skewness) is not np.ndarray
        or cell_skewness.shape != (2,)
        or cell_skewness.dtype.kind != "f"
        or not np.isfinite(cell_skewness).all()
    ):
        raise RuntimeError("volume skewness report has invalid cell_skewness")
    internal = getattr(report, "internal_face_count", None)
    if isinstance(internal, (bool, np.bool_)) or not isinstance(
        internal, (int, np.integer)
    ):
        raise RuntimeError("volume skewness report has an invalid internal count")  # noqa: TRY004
    if int(internal) != 1:
        raise RuntimeError("synthetic skewness fixture lost its internal face")
    threshold = _finite_metric(getattr(report, "threshold", None), "threshold")
    if threshold != _THRESHOLD:
        raise RuntimeError("volume skewness report has an unexpected threshold")
    max_skewness = _finite_metric(getattr(report, "max_skewness", None), "max_skewness")
    p95_skewness = _finite_metric(getattr(report, "p95_skewness", None), "p95_skewness")
    if not threshold < max_skewness:
        raise RuntimeError("synthetic skewness fixture did not exceed the threshold")
    if not 0.0 <= p95_skewness <= max_skewness:
        raise RuntimeError("volume skewness report has inconsistent p95 skewness")
    # Each cell score is the max over its internal faces; with the single
    # shared face both cells carry exactly the reported maximum.
    if not all(
        math.isclose(float(score), max_skewness, rel_tol=1e-12, abs_tol=0.0)
        for score in cell_skewness
    ):
        raise RuntimeError("volume skewness report has inconsistent cell skewness")
    bad = getattr(report, "bad_cell_ids", None)
    if (
        type(bad) is not tuple
        or len(bad) != 2
        or any(
            isinstance(item, (bool, np.bool_))
            or not isinstance(item, (int, np.integer))
            for item in bad
        )
        or tuple(int(item) for item in bad) != (0, 1)
    ):
        raise RuntimeError("synthetic skewness fixture did not identify both bad cells")
    neighbours = getattr(report, "cell_neighbours", None)
    if (
        type(neighbours) is not tuple
        or len(neighbours) != 2
        or any(type(values) is not tuple for values in neighbours)
        or any(
            isinstance(item, (bool, np.bool_))
            or not isinstance(item, (int, np.integer))
            for values in neighbours
            for item in values
        )
        or tuple(tuple(int(item) for item in values) for values in neighbours)
        != ((1,), (0,))
    ):
        raise RuntimeError("volume skewness report has inconsistent cell neighbours")
    if not math.isfinite(elapsed) or elapsed < 0.0:
        raise RuntimeError("volume skewness timing is not finite")
    return {
        "fixture": "two-tetrahedra-shared-skewed-face",
        "cells": 2,
        "internal_faces": 1,
        "threshold": threshold,
        "max_skewness": max_skewness,
        "p95_skewness": p95_skewness,
        "bad_cell_ids": [0, 1],
        "cell_neighbours": [[1], [0]],
        "elapsed_seconds": elapsed,
        "metric_definition": (
            "CFDX core convention: distance from face centre to "
            "owner-neighbour centre line / centre distance"
        ),
    }


def run_benchmark(output: Path) -> dict[str, object]:
    """Build the two-tetrahedra fixture and export measured diagnostics."""
    output = _validated_output(output)
    # Fail before the probe if the artifact cannot be published.
    _check_output_absent(output)
    points = np.asarray(
        [
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
            [0.0, 0.0, 1.0],
            [1.0, 1.0, 2.0],
        ]
    )
    faces = [
        [1, 2, 3],
        [0, 2, 1],
        [0, 1, 3],
        [0, 3, 2],
        [4, 2, 1],
        [4, 1, 3],
        [4, 3, 2],
    ]
    arrays = {
        "points": points,
        "face_vertices": np.asarray(
            [v for face in faces for v in face], dtype=np.int64
        ),
        "face_offsets": np.arange(0, 24, 3, dtype=np.int64),
        "owner": np.asarray([0, 0, 0, 0, 1, 1, 1], dtype=np.int64),
        "neighbour": np.asarray([1, -1, -1, -1, -1, -1, -1], dtype=np.int64),
        "cell_faces": np.asarray([0, 1, 2, 3, 0, 4, 5, 6], dtype=np.int64),
        "cell_offsets": np.asarray([0, 4, 8], dtype=np.int64),
    }
    with tempfile.TemporaryDirectory() as directory:
        source = Path(directory) / "volume-quality.h5"
        with h5py.File(source, "w") as h5:
            for name, values in arrays.items():
                h5.create_dataset(name, data=values)
        start = perf_counter()
        report = analyze_cfdx_volume_skewness(source, threshold=_THRESHOLD)
        elapsed = perf_counter() - start
    result = _validated_result(report, elapsed)
    payload = json.dumps(result, indent=2, allow_nan=False) + "\n"
    _write_output(output, payload)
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
    parser.add_argument("--output", required=True)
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
        result = run_benchmark(output)
    except SystemExit as exc:  # --help
        return int(exc.code or 0)
    except (ValueError, RuntimeError, OSError) as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 2
    print(
        f"Volume skewness export: cells={result['cells']}, "
        f"max_skewness={result['max_skewness']:.6g}, "
        f"elapsed_seconds={result['elapsed_seconds']:.3f}, output={output}"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
