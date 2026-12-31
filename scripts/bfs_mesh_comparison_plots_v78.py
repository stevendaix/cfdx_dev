"""Mesh/profile comparison diagnostic plots (V78), no physical qualification.

Inputs are untrusted and fail closed: producer HDF5 only (float64 points,
uint64 CSR, hard links, extruded footprints in the step-aligned frame with
H = 0.0127 m) and the exact 52-row profile CSV written by the V77 native
diagnostic comparison (stations 1/4/6/10, 13 samples each).  Titles name
BFS152 / the 20 540-cell reference only when the mesh actually has that many
cells; any other mesh is labelled with its real cell count.  Everything is
validated and rendered before the output directory is created, so a failure
leaves no partial output behind.
"""

import argparse
import contextlib
import csv
import io
import math
import os
import re
import stat
import sys
import tempfile
from pathlib import Path

import h5py
import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import PolyCollection

H_REF = 0.0127
_WINDOW_X = (-4.0, 14.0)
_WINDOW_Y = (-0.05, 2.5)
_PROFILE_HEADER = [
    "x_over_h",
    "y_over_h",
    "exp_u_u_ref",
    "cfdx_u_interp",
    "exp_uv_times1000",
    "cfdx_uv_wls_proxy",
]
_STATIONS = (1.0, 4.0, 6.0, 10.0)
_PLOTTED_STATIONS = (4.0, 6.0, 10.0)
_ROWS_PER_STATION = 13
_MAX_CASE_BYTES = 2 << 30
_MAX_CSV_BYTES = 1 << 20
_MAX_DATASET_ELEMENTS = 100_000_000
_MAX_TOTAL_ELEMENTS = 250_000_000
_STRICT_FLOAT = re.compile(r"-?(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[eE][+-]?[0-9]+)?\Z")
_MESH_PNG = "15_densite_maillage_pres_marche.png"
_PROFILE_PNG = "16_v77_vs_v78_profils_vitesse.png"


def _fail(message):
    raise ValueError(message)


def _open_regular_file(path, label, max_bytes):
    """Open a bounded regular file once, never following a symlink/FIFO."""
    if type(path) not in (str, type(Path())):
        _fail(f"{label} path must be str or Path, got {type(path).__name__}")
    path = Path(path)
    try:
        before = os.lstat(path)
    except OSError as exc:
        raise ValueError(f"{label} is not readable: {exc}") from exc
    if not stat.S_ISREG(before.st_mode):
        _fail(f"{label} must be a regular file (no symlink/FIFO/directory)")
    if before.st_size > max_bytes:
        _fail(f"{label} exceeds {max_bytes} bytes")
    try:
        fd = os.open(
            path,
            os.O_RDONLY | getattr(os, "O_NOFOLLOW", 0) | getattr(os, "O_NONBLOCK", 0),
        )
    except OSError as exc:
        raise ValueError(f"{label} is not readable: {exc}") from exc
    handle = os.fdopen(fd, "rb")
    after = os.fstat(handle.fileno())
    if (after.st_dev, after.st_ino) != (before.st_dev, before.st_ino) or not (
        stat.S_ISREG(after.st_mode)
    ):
        handle.close()
        _fail(f"{label} changed while opening")
    return path, handle, (after.st_dev, after.st_ino)


def _read_dataset(group, name, kind, budget):
    if name not in group:
        _fail(f"missing HDF5 dataset {name}")
    if type(group.get(name, getlink=True)) is not h5py.HardLink:
        _fail(f"HDF5 dataset {name} must be a hard link, not a soft/external link")
    dataset = group[name]
    if type(dataset) is not h5py.Dataset:
        _fail(f"HDF5 entry {name} is not a dataset")
    if dataset.dtype.kind != kind or dataset.dtype.itemsize != 8:
        _fail(
            f"HDF5 dataset {name} must be "
            f"{'float64' if kind == 'f' else 'uint64'}, got {dataset.dtype}"
        )
    if dataset.size > _MAX_DATASET_ELEMENTS:
        _fail(f"HDF5 dataset {name} is too large")
    budget[0] += int(dataset.size)
    if budget[0] > _MAX_TOTAL_ELEMENTS:
        _fail("HDF5 datasets are too large in total")
    return dataset[:]


def _validate_csr(offsets, data, label, min_segment):
    if offsets.ndim != 1 or len(offsets) < 2:
        _fail(f"{label} offsets must be 1-D with at least 2 entries")
    if data.ndim != 1:
        _fail(f"{label} data must be 1-D")
    if int(offsets[0]) != 0 or int(offsets[-1]) != len(data):
        _fail(f"{label} offsets must start at 0 and end at the data length")
    widths = np.diff(offsets.astype(np.int64))
    if (widths < min_segment).any():
        _fail(f"{label} segment shorter than {min_segment}")
    return widths


def _validate_ids(ids, bound, label, offsets):
    if len(ids) and int(ids.max()) >= bound:
        _fail(f"{label} contains an id outside [0, {bound})")
    for index in range(len(offsets) - 1):
        segment = ids[int(offsets[index]) : int(offsets[index + 1])]
        if len(np.unique(segment)) != len(segment):
            _fail(f"{label} contains a duplicate id within a segment")


def _cell_footprint(points, vertex_ids):
    """Ordered (x/H, y/H) footprint of one extruded cell, or fail closed."""
    cell = points[np.array(sorted(vertex_ids), dtype=np.int64)]
    z_min, z_max = float(cell[:, 2].min()), float(cell[:, 2].max())
    if not z_max > z_min:
        _fail("cell has no z extent (not an extruded footprint)")
    tol = 1e-9 * H_REF
    lower = cell[np.abs(cell[:, 2] - z_min) <= tol][:, :2]
    upper = cell[np.abs(cell[:, 2] - z_max) <= tol][:, :2]
    if len(lower) + len(upper) != len(cell):
        _fail("cell vertices are not on two z planes (not extruded)")
    lower_xy = {(float(x), float(y)) for x, y in lower}
    upper_xy = {(float(x), float(y)) for x, y in upper}
    if len(lower_xy) != len(lower) or lower_xy != upper_xy:
        _fail("cell lower/upper footprints differ (not extruded)")
    if len(lower_xy) < 3:
        _fail("cell footprint has fewer than 3 distinct corners")
    footprint = np.array(sorted(lower_xy), dtype=np.float64) / H_REF
    centre = footprint.mean(axis=0)
    order = np.argsort(
        np.arctan2(footprint[:, 1] - centre[1], footprint[:, 0] - centre[0])
    )
    polygon = footprint[order]
    edges = np.roll(polygon, -1, axis=0) - polygon
    crosses = (
        edges[:, 0] * np.roll(edges, -1, axis=0)[:, 1]
        - edges[:, 1] * np.roll(edges, -1, axis=0)[:, 0]
    )
    if (crosses > 0).any() and (crosses < 0).any():
        _fail("cell footprint is concave; angular ordering would misdraw it")
    area = 0.5 * abs(
        float(
            np.dot(polygon[:, 0], np.roll(polygon[:, 1], -1))
            - np.dot(polygon[:, 1], np.roll(polygon[:, 0], -1))
        )
    )
    if not area > 1e-12:
        _fail("cell footprint is degenerate (zero area)")
    return polygon


def read_mesh_polygons(path):
    """Validate a producer case and return its window-visible footprints."""
    path, handle, _ = _open_regular_file(path, "case file", _MAX_CASE_BYTES)
    budget = [0]
    with handle:
        try:
            file = h5py.File(handle, "r")
        except OSError as exc:
            raise ValueError(f"case file is not readable HDF5: {exc}") from exc
        with file as f:
            points = _read_dataset(f, "points", "f", budget)
            face_offsets = _read_dataset(f, "face_offsets", "u", budget)
            face_vertices = _read_dataset(f, "face_vertices", "u", budget)
            cell_faces = _read_dataset(f, "cell_faces", "u", budget)
            cell_offsets = _read_dataset(f, "cell_offsets", "u", budget)
    if points.ndim != 2 or points.shape[1] != 3 or len(points) == 0:
        _fail("points must have shape (n_points, 3) with n_points >= 1")
    if not np.isfinite(points).all():
        _fail("points contain non-finite coordinates")
    _validate_csr(face_offsets, face_vertices, "face", 3)
    _validate_csr(cell_offsets, cell_faces, "cell", 4)
    n_faces = len(face_offsets) - 1
    n_cells = len(cell_offsets) - 1
    _validate_ids(face_vertices, len(points), "face_vertices", face_offsets)
    _validate_ids(cell_faces, n_faces, "cell_faces", cell_offsets)
    ref_counts = np.bincount(cell_faces.astype(np.int64), minlength=n_faces)
    if (ref_counts < 1).any() or (ref_counts > 2).any():
        _fail("each face must belong to one or two cells")
    # Step-aligned frame: downstream wall at y=0, step face at x=0.
    if not points[:, 0].min() < 0 < points[:, 0].max():
        _fail("mesh does not span both sides of the step (x=0)")
    if abs(float(points[:, 1].min())) > 1e-4 * H_REF:
        _fail("mesh y_min is not the downstream wall (y=0)")
    if not points[:, 1].max() > _WINDOW_Y[1] * H_REF:
        _fail("mesh does not reach the top of the plotted window")
    polygons = []
    for i in range(n_cells):
        vertex_ids = set()
        for j in cell_faces[int(cell_offsets[i]) : int(cell_offsets[i + 1])]:
            vertex_ids.update(
                int(v)
                for v in face_vertices[
                    int(face_offsets[int(j)]) : int(face_offsets[int(j) + 1])
                ]
            )
        polygon = _cell_footprint(points, vertex_ids)
        if (
            polygon[:, 0].max() >= _WINDOW_X[0]
            and polygon[:, 0].min() <= _WINDOW_X[1]
            and polygon[:, 1].max() >= _WINDOW_Y[0]
            and polygon[:, 1].min() <= _WINDOW_Y[1]
        ):
            polygons.append(polygon)
    if not polygons:
        _fail("no cell footprint intersects the plotted window")
    return {"n_cells": n_cells, "polygons": polygons}


def mesh_label(role, n_cells):
    if role not in ("pilot", "reference"):
        _fail(f"unknown mesh role {role!r}")
    if type(n_cells) is not int or n_cells <= 0:
        _fail("n_cells must be a positive int")
    if role == "pilot":
        if n_cells == 152:
            return "CFDX BFS152 (pilote diagnostic)"
        return f"CFDX pilote diagnostic ({n_cells:,} cellules)"
    if n_cells == 20540:
        return "CFDX TH03 20 540 (reconstruction six blocs)"
    return f"CFDX référence ({n_cells:,} cellules)"


def profile_title(n_cells):
    if type(n_cells) is not int or n_cells <= 0:
        _fail("n_cells must be a positive int")
    subject = "BFS152" if n_cells == 152 else f"Pilote {n_cells:,} cellules"
    return (
        f"{subject} non convergé : influence de la correction des centres "
        "d’interpolation — PAS une validation NASA"
    )


def _validate_mesh(mesh, label):
    if type(mesh) is not dict or set(mesh) != {"n_cells", "polygons"}:
        _fail(f"{label} mesh must be a dict with n_cells and polygons")
    if type(mesh["n_cells"]) is not int or mesh["n_cells"] <= 0:
        _fail(f"{label} n_cells must be a positive int")
    polygons = mesh["polygons"]
    if type(polygons) is not list or not polygons:
        _fail(f"{label} polygons must be a non-empty list")
    if len(polygons) > mesh["n_cells"]:
        _fail(f"{label} has more visible polygons than cells")
    for polygon in polygons:
        if (
            type(polygon) is not np.ndarray
            or polygon.dtype != np.float64
            or polygon.ndim != 2
            or polygon.shape[1] != 2
            or len(polygon) < 3
            or not np.isfinite(polygon).all()
        ):
            _fail(f"{label} polygon must be a finite float64 (n>=3, 2) array")
    return mesh


def _figure_bytes(fig, dpi):
    buffer = io.BytesIO()
    try:
        fig.savefig(buffer, dpi=dpi, format="png")
    finally:
        plt.close(fig)
    return buffer.getvalue()


def render_mesh_comparison(pilot, reference):
    pilot = _validate_mesh(pilot, "pilot")
    reference = _validate_mesh(reference, "reference")
    fig, axs = plt.subplots(1, 2, figsize=(14, 4.8), sharex=True, sharey=True)
    for mesh, role, ax in (
        (pilot, "pilot", axs[0]),
        (reference, "reference", axs[1]),
    ):
        polygons = mesh["polygons"]
        ax.add_collection(
            PolyCollection(
                polygons,
                facecolors="none",
                edgecolors="black",
                linewidths=0.55 if len(polygons) < 50 else 0.2,
            )
        )
        ax.text(
            0.02,
            0.96,
            f"{len(polygons):,} cellules intersectant la fenêtre",
            transform=ax.transAxes,
            ha="left",
            va="top",
            fontsize=9,
        )
        ax.set(
            xlim=_WINDOW_X,
            ylim=_WINDOW_Y,
            xlabel="x/H",
            title=mesh_label(role, mesh["n_cells"]),
        )
        ax.grid(alpha=0.1)
    axs[0].set_ylabel("y/H depuis la paroi aval")
    fig.suptitle(
        "Mailles effectivement reconstruites près de la marche — même cadrage "
        "spatial, tailles très différentes"
    )
    fig.tight_layout()
    return _figure_bytes(fig, dpi=210)


def _strict_float(token, label):
    if type(token) is not str or not _STRICT_FLOAT.fullmatch(token):
        _fail(f"{label} is not a strict finite number: {token!r}")
    value = float(token)
    if not math.isfinite(value):
        _fail(f"{label} is not finite: {token!r}")
    return value


def read_profile_csv(path):
    """Read exactly the 52-row profile CSV the V77 diagnostic writes."""
    _, handle, _ = _open_regular_file(path, "profile CSV", _MAX_CSV_BYTES)
    with handle:
        raw = handle.read(_MAX_CSV_BYTES + 1)
    if len(raw) > _MAX_CSV_BYTES:
        _fail(f"profile CSV exceeds {_MAX_CSV_BYTES} bytes")
    try:
        text = raw.decode("utf-8")
    except UnicodeDecodeError as exc:
        raise ValueError("profile CSV is not valid UTF-8") from exc
    if "\x00" in text:
        _fail("profile CSV contains NUL")
    try:
        rows = list(csv.reader(io.StringIO(text, newline=""), strict=True))
    except csv.Error as exc:
        raise ValueError(f"profile CSV is malformed: {exc}") from exc
    if not rows or rows[0] != _PROFILE_HEADER:
        _fail("profile CSV header must be exactly the V77 profile columns")
    records = rows[1:]
    expected = len(_STATIONS) * _ROWS_PER_STATION
    if len(records) != expected:
        _fail(f"profile CSV must contain exactly {expected} records")
    parsed = []
    for index, row in enumerate(records):
        if len(row) != len(_PROFILE_HEADER):
            _fail("profile CSV record must have exactly 6 columns")
        station = _STATIONS[index // _ROWS_PER_STATION]
        x = _strict_float(row[0], "profile x_over_h")
        if x != station:
            _fail("profile CSV stations must be 1, 4, 6, 10 in order")
        y = _strict_float(row[1], "profile y_over_h")
        if not 0 < y <= 1.3:
            _fail("profile y_over_h must lie in (0, 1.3] (plotted range)")
        if index % _ROWS_PER_STATION and not y > parsed[-1]["y_over_h"]:
            _fail("profile y_over_h must strictly increase within a station")
        parsed.append(
            {
                "x_over_h": x,
                "y_over_h": y,
                "exp_u_u_ref": _strict_float(row[2], "profile exp_u_u_ref"),
                "cfdx_u_interp": (
                    None
                    if row[3] == ""
                    else _strict_float(row[3], "profile cfdx_u_interp")
                ),
                "exp_uv_times1000": _strict_float(row[4], "profile exp_uv_times1000"),
                "cfdx_uv_wls_proxy": (
                    None
                    if row[5] == ""
                    else _strict_float(row[5], "profile cfdx_uv_wls_proxy")
                ),
            }
        )
    return parsed


def _validate_profile_rows(rows, label):
    if type(rows) is not list or len(rows) != len(_STATIONS) * _ROWS_PER_STATION:
        _fail(f"{label} profile must be the 52 producer rows")
    for index, row in enumerate(rows):
        if type(row) is not dict or set(row) != set(_PROFILE_HEADER):
            _fail(f"{label} profile row must have exactly the producer columns")
        for key in ("x_over_h", "y_over_h", "exp_u_u_ref", "exp_uv_times1000"):
            if type(row[key]) not in (int, float) or not math.isfinite(row[key]):
                _fail(f"{label} profile {key} must be a finite number")
        for key in ("cfdx_u_interp", "cfdx_uv_wls_proxy"):
            value = row[key]
            if value is not None and (
                type(value) not in (int, float) or not math.isfinite(value)
            ):
                _fail(f"{label} profile {key} must be finite or None")
        if row["x_over_h"] != _STATIONS[index // _ROWS_PER_STATION]:
            _fail(f"{label} profile stations must be 1, 4, 6, 10 in order")
        if not 0 < row["y_over_h"] <= 1.3:
            _fail(f"{label} profile y_over_h must lie in (0, 1.3]")
        if (
            index % _ROWS_PER_STATION
            and not row["y_over_h"] > rows[index - 1]["y_over_h"]
        ):
            _fail(f"{label} profile y_over_h must strictly increase")
    return rows


def validate_profile_pair(before, after):
    """Before/after must sample the same experiment, with drawable lines."""
    before = _validate_profile_rows(before, "before")
    after = _validate_profile_rows(after, "after")
    for old, new in zip(before, after, strict=True):
        for key in ("x_over_h", "y_over_h", "exp_u_u_ref", "exp_uv_times1000"):
            if old[key] != new[key]:
                _fail(
                    "before/after profiles do not share the same "
                    f"experimental samples ({key} differs)"
                )
    for station in _PLOTTED_STATIONS:
        for label, rows in (("before", before), ("after", after)):
            points = [
                r
                for r in rows
                if r["x_over_h"] == station and r["cfdx_u_interp"] is not None
            ]
            if len(points) < 2:
                _fail(
                    f"{label} profile has fewer than 2 interpolated points "
                    f"at x/H={station:g}; refusing to draw an empty profile"
                )
    return before, after


def render_profile_comparison(before, after, pilot_cells):
    before, after = validate_profile_pair(before, after)
    title = profile_title(pilot_cells)
    fig, axs = plt.subplots(1, 3, figsize=(13.7, 5), sharey=True)
    for ax, station in zip(axs, _PLOTTED_STATIONS, strict=True):
        old = [r for r in before if r["x_over_h"] == station]
        new = [r for r in after if r["x_over_h"] == station]
        ax.plot(
            [r["exp_u_u_ref"] for r in new],
            [r["y_over_h"] for r in new],
            "o",
            ms=4,
            label="Expérience NASA",
        )
        for rows, style, marker, label in (
            (old, "--", "x", "CFDX V77 (centres VTK biaisés)"),
            (new, "-", "s", "CFDX corrigé (centres HDF5)"),
        ):
            points = [r for r in rows if r["cfdx_u_interp"] is not None]
            ax.plot(
                [r["cfdx_u_interp"] for r in points],
                [r["y_over_h"] for r in points],
                style,
                marker=marker,
                ms=4 if marker == "x" else 3,
                label=label,
            )
        ax.axvline(0, color="gray", lw=0.7)
        ax.set(
            xlabel="U/Uref (réf. non strictement alignées)",
            title=f"x/H={station:g}",
            ylim=(0, 1.3),
        )
        ax.grid(alpha=0.18)
    axs[0].set_ylabel("y/H")
    axs[-1].legend(fontsize=7, loc="upper left")
    fig.suptitle(title)
    fig.tight_layout()
    return _figure_bytes(fig, dpi=200)


def _check_output_dir(out):
    try:
        info = os.lstat(out)
    except OSError as exc:
        raise ValueError(f"output directory is not accessible: {exc}") from exc
    if not stat.S_ISDIR(info.st_mode):
        _fail("output directory must be an existing non-symlink directory")
    return out


def _prepare_output_dir(out_dir):
    if type(out_dir) is not type(Path()):
        _fail("output directory must be a Path")
    absolute = Path(os.path.abspath(out_dir))
    current = Path(absolute.anchor)
    for part in absolute.parts[1:]:
        current = current / part
        try:
            info = os.lstat(current)
        except FileNotFoundError:
            break
        if stat.S_ISLNK(info.st_mode):
            _fail("output directory path contains a symlink")
        if current != absolute and not stat.S_ISDIR(info.st_mode):
            _fail("output directory parent is not a directory")
    absolute.mkdir(parents=True, exist_ok=True)
    return _check_output_dir(absolute)


def _atomic_write(path, data, forbidden=()):
    parent = _check_output_dir(path.parent)
    try:
        info = os.lstat(path)
    except FileNotFoundError:
        info = None
    except OSError as exc:
        raise ValueError(f"output {path.name} is not accessible: {exc}") from exc
    if info is not None:
        if not stat.S_ISREG(info.st_mode):
            _fail(f"output {path.name} exists and is not a regular file")
        if (info.st_dev, info.st_ino) in forbidden:
            _fail(f"output {path.name} aliases an input file")
    fd, temporary = tempfile.mkstemp(dir=parent, prefix=f".{path.name}.", suffix=".tmp")
    try:
        with os.fdopen(fd, "wb") as handle:
            handle.write(data)
            handle.flush()
            os.fsync(handle.fileno())
        os.replace(temporary, path)
    except BaseException:
        with contextlib.suppress(OSError):
            os.unlink(temporary)
        raise


class _CliError(Exception):
    pass


class _Parser(argparse.ArgumentParser):
    def error(self, message):
        raise _CliError(message)


_OPTIONS = (
    "--pilot-case",
    "--reference-case",
    "--before-csv",
    "--after-csv",
    "--out-dir",
)


def main(argv=None):
    parser = _Parser(
        description="Mesh comparison diagnostic, no physical qualification",
        allow_abbrev=False,
    )
    parser.add_argument("--pilot-case", type=Path, required=True)
    parser.add_argument("--reference-case", type=Path, required=True)
    parser.add_argument("--before-csv", type=Path, required=True)
    parser.add_argument("--after-csv", type=Path, required=True)
    parser.add_argument("--out-dir", type=Path, required=True)
    try:
        raw_argv = list(sys.argv[1:] if argv is None else argv)
        if any(type(arg) is not str for arg in raw_argv):
            _fail("command-line arguments must be strings")
        for option in _OPTIONS:
            occurrences = sum(
                1 for arg in raw_argv if arg == option or arg.startswith(option + "=")
            )
            if occurrences > 1:
                raise _CliError(f"duplicate option {option}")
        args = parser.parse_args(raw_argv)
        inputs = (
            args.pilot_case,
            args.reference_case,
            args.before_csv,
            args.after_csv,
        )
        identities = []
        for path in inputs:
            try:
                info = os.lstat(path)
            except OSError:
                continue
            identity = (info.st_dev, info.st_ino)
            if identity in identities:
                _fail("input files must be four distinct files")
            identities.append(identity)
        # Validate and render everything before creating the output
        # directory, so a failure leaves no partial output behind.
        pilot = read_mesh_polygons(args.pilot_case)
        reference = read_mesh_polygons(args.reference_case)
        before = read_profile_csv(args.before_csv)
        after = read_profile_csv(args.after_csv)
        outputs = [
            (_MESH_PNG, render_mesh_comparison(pilot, reference)),
            (
                _PROFILE_PNG,
                render_profile_comparison(before, after, pilot["n_cells"]),
            ),
        ]
        forbidden = set(identities)
        script = Path(__file__)
        try:
            info = os.lstat(script)
            forbidden.add((info.st_dev, info.st_ino))
        except OSError:
            pass
        out = _prepare_output_dir(args.out_dir)
        for name, _ in outputs:
            target = out / name
            try:
                info = os.lstat(target)
            except FileNotFoundError:
                continue
            if not stat.S_ISREG(info.st_mode):
                _fail(f"output {name} exists and is not a regular file")
            if (info.st_dev, info.st_ino) in forbidden:
                _fail(f"output {name} aliases an input file")
        for name, payload in outputs:
            _atomic_write(out / name, payload, forbidden)
    except _CliError as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 2
    except SystemExit as exc:  # --help
        return int(exc.code or 0)
    except (ValueError, OSError) as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 1
    print(
        f"pilot {pilot['n_cells']} cells, reference {reference['n_cells']} "
        f"cells; wrote {_MESH_PNG} and {_PROFILE_PNG} to {out}"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
