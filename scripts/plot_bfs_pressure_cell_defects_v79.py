"""Compare native signed pressure face defects per cell before/after one step.

Mesh plotting uses the average of each cell's unique vertices as a nominal
location; it is NOT a certified FV polyhedron centroid. No velocity/force/Cf
or SST solution is inferred from this pre-commit pressure probe.

Inputs are parsed strictly and fail-closed, in the exact producer forms:
the V79 face-defect files (magic, ``n nnz`` header, one canonical value per
line, identical ``nnz`` before/after so both vectors belong to the same
matrix) and the HDF5 case topology (finite ``points`` and consistent,
in-range CSR offsets/indices). Each input is read once as a bounded
regular non-symlink file. Outputs are rendered and validated before
anything is written, then written atomically, never through a symlink,
onto a non-regular file, or over an input. The map keeps its nominal
x/H, y/H window; the report states how many cells it actually plots.
"""

from __future__ import annotations

import argparse
import csv
import io
import json
import math
import os
import re
import stat
import sys
import tempfile
from pathlib import Path

import numpy as np

_MAX_FILE_BYTES = 512 * 1024**2
_MAX_PATH_CHARS = 4096
_MAX_CELLS = 20_000_000
_MAX_NNZ = 200_000_000
_MAX_DATASET_ELEMENTS = 200_000_000
_MAGIC = "CFDX_PRESSURE_FACE_DEFECT_V79"
# Producer forms: C++ setprecision(17) default formatting, e.g. ``1``,
# ``-0``, ``0.5``, ``1.0000000000000000e+00``. A leading ``+``, underscores,
# leading zeros and nan/inf spellings are not producer output.
_INT_TOKEN = re.compile(r"(?:0|[1-9][0-9]*)\Z")
_FLOAT_TOKEN = re.compile(r"-?(?:0|[1-9][0-9]*)(?:\.[0-9]+)?(?:[eE][+-]?[0-9]+)?\Z")
_OUTPUT_NAMES = (
    "cell_defect_evidence_v79.json",
    "signed_pressure_face_defects_v79.csv",
    "03_native_cell_face_defect_map_v79.png",
)
_PLOT_X = (-2.0, 15.0)
_PLOT_Y = (0.0, 9.0)


def _checked_path(path):
    try:
        text = os.fspath(path)
    except TypeError:
        raise ValueError("path must be a text path") from None
    if type(text) is not str:
        raise ValueError("path must be a text path")
    if not text or len(text) > _MAX_PATH_CHARS or "\x00" in text:
        raise ValueError("path must be a bounded non-empty path")
    if any(ord(char) < 0x20 or ord(char) == 0x7F for char in text):
        raise ValueError("path must not contain control characters")
    return text


def _read_bounded(path):
    """Read one bounded regular non-symlink file once; return bytes+identity."""
    flags = os.O_RDONLY | getattr(os, "O_NONBLOCK", 0) | getattr(os, "O_NOFOLLOW", 0)
    try:
        fd = os.open(path, flags)
    except OSError as exc:
        raise ValueError(f"cannot open {path}: {exc.strerror or exc}") from None
    try:
        info = os.fstat(fd)
        if not stat.S_ISREG(info.st_mode):
            raise ValueError(f"{path} is not a regular file")
        if info.st_size > _MAX_FILE_BYTES:
            raise ValueError(f"{path} exceeds the {_MAX_FILE_BYTES}-byte cap")
        chunks = []
        remaining = _MAX_FILE_BYTES + 1
        while remaining > 0:
            chunk = os.read(fd, min(1024 * 1024, remaining))
            if not chunk:
                break
            chunks.append(chunk)
            remaining -= len(chunk)
        data = b"".join(chunks)
        if len(data) > _MAX_FILE_BYTES:
            raise ValueError(f"{path} exceeds the {_MAX_FILE_BYTES}-byte cap")
        return data, (info.st_dev, info.st_ino)
    finally:
        os.close(fd)


def _ascii_lines(data, label):
    try:
        text = data.decode("ascii")
    except UnicodeDecodeError:
        raise ValueError(f"{label} must be ASCII") from None
    if "\r" in text or not text.endswith("\n"):
        raise ValueError(f"{label} must use LF line endings and end with a newline")
    lines = text[:-1].split("\n")
    if any(not line or line != line.strip() for line in lines):
        raise ValueError(f"{label} contains a blank or padded line")
    return lines


def _parse_float(token):
    if not _FLOAT_TOKEN.match(token):
        raise ValueError(f"invalid numeric token: {token!r}")
    value = float(token)
    if not math.isfinite(value):
        raise ValueError(f"numeric token overflows to non-finite: {token!r}")
    if value == 0.0 and any(char in "123456789" for char in token):
        raise ValueError(f"numeric token underflows to zero: {token!r}")
    return value


def _checked_count(n):
    if type(n) is not int or not 1 <= n <= _MAX_CELLS:
        raise ValueError("cell count must be a bounded positive integer")
    return n


def _parse_defect(data, label, n):
    lines = _ascii_lines(data, label)
    if len(lines) != n + 2 or lines[0] != _MAGIC:
        raise ValueError("invalid native physical defect file")
    header = lines[1].split(" ")
    if len(header) != 2 or not all(_INT_TOKEN.match(t) for t in header):
        raise ValueError("defect header must hold canonical 'n nnz'")
    file_n, nnz = (int(token) for token in header)
    if file_n != n:
        raise ValueError("defect belongs to a different mesh/matrix")
    if not 1 <= nnz <= _MAX_NNZ or nnz > n * n:
        raise ValueError("defect nnz is out of bounds for its cell count")
    values = []
    for line in lines[2:]:
        tokens = line.split(" ")
        if len(tokens) != 1:
            raise ValueError("defect entries must hold one value per line")
        values.append(_parse_float(tokens[0]))
    return np.asarray(values, dtype=np.float64), nnz


def load_defect(path, n):
    n = _checked_count(n)
    text = _checked_path(path)
    data, _identity = _read_bounded(text)
    values, _nnz = _parse_defect(data, text, n)
    return values


def _dataset(group, name, ndim, kinds):
    import h5py

    link = group.get(name, getlink=True)
    if link is None or not isinstance(link, h5py.HardLink):
        raise ValueError(f"case dataset {name} must be an internal hard link")
    dataset = group[name]
    shape = tuple(dataset.shape)
    if len(shape) != ndim or any(type(dim) is not int or dim < 0 for dim in shape):
        raise ValueError(f"case dataset {name} has an invalid shape")
    size = 1
    for dim in shape:
        size *= dim
    if size > _MAX_DATASET_ELEMENTS:
        raise ValueError(f"case dataset {name} exceeds the element cap")
    dtype = np.dtype(dataset.dtype)
    if dtype.kind not in kinds or dtype.itemsize > 8:
        raise ValueError(f"case dataset {name} has an invalid dtype")
    return np.asarray(dataset[:])


def _index_array(values, label):
    if values.ndim != 1:
        raise ValueError(f"case dataset {label} must be one-dimensional")
    if values.size and int(values.min()) < 0:
        raise ValueError(f"case dataset {label} holds a negative index")
    return values


def _offsets(values, label, target_size, minimum_span):
    values = _index_array(values, label)
    if values.size < 2:
        raise ValueError(f"case dataset {label} must hold at least two offsets")
    if int(values[0]) != 0 or int(values[-1]) != target_size:
        raise ValueError(f"case dataset {label} does not span its target")
    offsets = values.astype(np.int64)
    if np.any(np.diff(offsets) < minimum_span):
        raise ValueError(f"case dataset {label} is not strictly covering")
    return offsets


def _mesh_locations(data, label):
    import h5py

    try:
        group = h5py.File(io.BytesIO(data))
    except OSError as exc:
        raise ValueError(f"cannot open case {label}: {exc}") from None
    with group as f:
        points = _dataset(f, "points", 2, "f")
        cell_faces = _index_array(_dataset(f, "cell_faces", 1, "iu"), "cell_faces")
        cell_offsets_raw = _dataset(f, "cell_offsets", 1, "iu")
        face_offsets_raw = _dataset(f, "face_offsets", 1, "iu")
        face_vertices = _index_array(
            _dataset(f, "face_vertices", 1, "iu"), "face_vertices"
        )
    if points.shape[1] != 3 or points.shape[0] < 1:
        raise ValueError("case points must be a non-empty (n, 3) array")
    points = points.astype(np.float64)
    if not np.all(np.isfinite(points)):
        raise ValueError("case points must be finite")
    n_cells = _checked_count(len(cell_offsets_raw) - 1)
    face_offsets = _offsets(face_offsets_raw, "face_offsets", len(face_vertices), 1)
    n_faces = len(face_offsets) - 1
    cell_offsets = _offsets(cell_offsets_raw, "cell_offsets", len(cell_faces), 1)
    if cell_faces.size and int(cell_faces.max()) >= n_faces:
        raise ValueError("case cell_faces holds an out-of-range face")
    if face_vertices.size and int(face_vertices.max()) >= len(points):
        raise ValueError("case face_vertices holds an out-of-range point")
    cell_faces = cell_faces.astype(np.int64)
    face_vertices = face_vertices.astype(np.int64)
    points_ld = points.astype(np.longdouble)
    centers = np.empty((n_cells, 3), dtype=np.float64)
    for i in range(n_cells):
        faces = cell_faces[cell_offsets[i] : cell_offsets[i + 1]]
        vertices = np.unique(
            np.concatenate(
                [face_vertices[face_offsets[k] : face_offsets[k + 1]] for k in faces]
            )
        )
        # Extended-precision mean: plain fp64 averaging overflows for
        # extreme but finite coordinates.
        center = points_ld[vertices].mean(axis=0).astype(np.float64)
        if not np.all(np.isfinite(center)):
            raise ValueError("nominal cell location is not representable")
        centers[i] = center
    return centers


def mesh_nominal_cell_locations(path):
    text = _checked_path(path)
    data, _identity = _read_bounded(text)
    return _mesh_locations(data, text)


def _check_output_target(target, protected):
    if target.is_symlink():
        raise ValueError(f"output must not be a symlink: {target}")
    if target.exists():
        info = target.stat()
        if not stat.S_ISREG(info.st_mode):
            raise ValueError(f"output is not a regular file: {target}")
        if (info.st_dev, info.st_ino) in protected:
            raise ValueError("output must not overwrite an input file")
    if str(target.resolve()) in protected:
        raise ValueError("output must not overwrite an input file")


def _atomic_write(target, payload):
    fd, tmp_name = tempfile.mkstemp(
        dir=target.parent, prefix=target.name + ".", suffix=".partial"
    )
    try:
        os.fchmod(fd, 0o644)
        with os.fdopen(fd, "wb") as stream:
            stream.write(payload)
        os.replace(tmp_name, target)
    except BaseException:
        Path(tmp_name).unlink(missing_ok=True)
        raise


def _finite_value(value, label):
    result = float(value)
    if not math.isfinite(result):
        raise ValueError(f"{label} is not representable in float64")
    return result


def _checked_h(h):
    if type(h) not in (int, float):
        raise ValueError("h must be a positive finite number")
    value = float(h)
    if not math.isfinite(value) or value <= 0.0:
        raise ValueError("h must be a positive finite number")
    return value


def run(case, before, after, output_dir, h=0.0127):
    h = _checked_h(h)
    case_text = _checked_path(case)
    before_text = _checked_path(before)
    after_text = _checked_path(after)
    out = Path(_checked_path(output_dir))
    if out.is_symlink():
        raise ValueError("output directory must not be a symlink")
    if out.exists() and not out.is_dir():
        raise ValueError(f"output directory is not a directory: {out}")
    case_bytes, case_identity = _read_bounded(case_text)
    before_bytes, before_identity = _read_bounded(before_text)
    after_bytes, after_identity = _read_bounded(after_text)
    centers = _mesh_locations(case_bytes, case_text)
    n = len(centers)
    b, before_nnz = _parse_defect(before_bytes, before_text, n)
    a, after_nnz = _parse_defect(after_bytes, after_text, n)
    if before_nnz != after_nnz:
        raise ValueError(
            "before/after defects belong to different matrices "
            f"(nnz {before_nnz} != {after_nnz})"
        )
    scaled = centers[:, :2] / h
    if not np.all(np.isfinite(scaled)):
        raise ValueError("scaled cell locations are not representable")
    mask = (
        (scaled[:, 0] >= _PLOT_X[0])
        & (scaled[:, 0] <= _PLOT_X[1])
        & (scaled[:, 1] >= _PLOT_Y[0])
        & (scaled[:, 1] <= _PLOT_Y[1])
    )
    plotted = int(np.count_nonzero(mask))
    if plotted == 0:
        raise ValueError("no cell lies inside the plotted x/H, y/H window")
    ld = np.longdouble
    rep = {
        "schema": "CFDX-PRESSURE-CELL-DEFECTS-V79/1",
        "cell_count": n,
        "plotted_cell_count": plotted,
        "matrix_nnz": before_nnz,
        "before_l2": _finite_value(
            np.sqrt(np.sum(b.astype(ld) ** 2, dtype=ld)), "before_l2"
        ),
        "after_l2": _finite_value(
            np.sqrt(np.sum(a.astype(ld) ** 2, dtype=ld)), "after_l2"
        ),
        "before_linf": float(np.max(np.abs(b))),
        "after_linf": float(np.max(np.abs(a))),
        "before_global_sum": _finite_value(
            np.sum(b.astype(ld), dtype=ld), "before_global_sum"
        ),
        "after_global_sum": _finite_value(
            np.sum(a.astype(ld), dtype=ld), "after_global_sum"
        ),
        "max_before_cell": int(np.argmax(np.abs(b))),
        "max_after_cell": int(np.argmax(np.abs(a))),
        "native_linear_certificates": False,
        "production_commit_authorized": False,
    }
    json_payload = (json.dumps(rep, indent=2, allow_nan=False) + "\n").encode()

    buffer = io.StringIO(newline="")
    writer = csv.writer(buffer)
    writer.writerow(
        ("cell", "x_over_h_nominal", "y_over_h_nominal", "before_kg_s", "after_kg_s")
    )
    for i in range(n):
        writer.writerow(
            (
                i,
                f"{scaled[i, 0]:.17g}",
                f"{scaled[i, 1]:.17g}",
                f"{b[i]:.17g}",
                f"{a[i]:.17g}",
            )
        )
    csv_payload = buffer.getvalue().encode()

    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(1, 2, figsize=(13.4, 4.8), sharex=True, sharey=True)
    try:
        all_vals = np.log10(np.maximum(np.abs(np.concatenate((b, a))), 1e-20))
        vmin = float(np.percentile(all_vals, 2))
        vmax = float(np.max(all_vals))
        if vmin == vmax:
            vmin -= 0.5
            vmax += 0.5
        last = None
        for ax, vec, title in zip(
            axes,
            (b, a),
            ("Before face-defect correction", "After face-defect correction"),
        ):
            last = ax.scatter(
                scaled[mask, 0],
                scaled[mask, 1],
                c=np.log10(np.maximum(np.abs(vec[mask]), 1e-20)),
                s=4,
                marker="s",
                vmin=vmin,
                vmax=vmax,
                rasterized=True,
            )
            ax.set_title(title)
            ax.set_xlabel("x / H")
            ax.set_xlim(*_PLOT_X)
            ax.set_ylim(*_PLOT_Y)
            ax.grid(alpha=0.15)
        axes[0].set_ylabel("y / H")
        fig.suptitle(
            f"CFDX V79 - native first pressure corrector, {n:,} cells "
            f"({plotted:,} plotted, not committed)"
        )
        fig.subplots_adjust(top=0.86, bottom=0.13, left=0.06, right=0.88, wspace=0.08)
        cax = fig.add_axes([0.90, 0.20, 0.016, 0.62])
        cb = fig.colorbar(last, cax=cax)
        cb.set_label("log10(abs(native face defect, kg/s))")
        png_buffer = io.BytesIO()
        fig.savefig(png_buffer, format="png", dpi=170)
        png_payload = png_buffer.getvalue()
    finally:
        plt.close(fig)

    protected = {
        str(Path(case_text).resolve()),
        str(Path(before_text).resolve()),
        str(Path(after_text).resolve()),
        case_identity,
        before_identity,
        after_identity,
    }
    for name in _OUTPUT_NAMES:
        _check_output_target(out / name, protected)
    out.mkdir(parents=True, exist_ok=True)
    if out.is_symlink() or not out.is_dir():
        raise ValueError(f"output directory is not a directory: {out}")
    for name in _OUTPUT_NAMES:
        _check_output_target(out / name, protected)
    for name, payload in zip(_OUTPUT_NAMES, (json_payload, csv_payload, png_payload)):
        _atomic_write(out / name, payload)
    return rep


def main(argv=None):
    argv = list(sys.argv[1:] if argv is None else argv)
    seen = [
        token.split("=", 1)[0]
        for token in argv
        if token.startswith("--") and token != "--"
    ]
    if len(seen) != len(set(seen)):
        print("error: duplicate option", file=sys.stderr)
        return 2
    p = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    p.add_argument("--case", required=True, type=Path)
    p.add_argument("--before", required=True, type=Path)
    p.add_argument("--after", required=True, type=Path)
    p.add_argument("--output-dir", required=True, type=Path)
    try:
        args = p.parse_args(argv)
    except SystemExit as exc:
        return int(exc.code or 0)
    try:
        rep = run(args.case, args.before, args.after, args.output_dir)
    except (ValueError, OSError, RuntimeError, ImportError) as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 2
    print(json.dumps(rep, indent=2, allow_nan=False))
    return 0


if __name__ == "__main__":
    sys.exit(main())
