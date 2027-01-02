"""CFDX BFS wall-family preflight: descriptive, fail-closed; NOT a wall-law validation.

Inputs are untrusted and must match their producers exactly, otherwise they
are refused with ``ValueError`` instead of being coerced or reinterpreted:

- the log carries exactly one ``BFS_WALL_REGIME_V74`` row, emitted once at
  iteration 23 in fixed field order with ``scientific<<setprecision(12)``
  floats and ``openfoam_equivalent=0 qualified=0``
  (``steady_incompressible_solver.h``, ``bfs_wall_regime_v74.h``); the
  rejected ``comparable=0`` form carries no counts and is refused here;
- the HDF5 case is producer form (float64 points, uint64 CSR datasets,
  ``name:first:count:type`` patch metadata) with the four BFS wall patches
  ``upstream_wall``/``step_wall``/``downstream_wall``/``top`` of wall type,
  in the expected step geometry;
- the log face/corner counts must agree with the sampled wall faces, so a
  log and a case from different meshes cannot be paired silently.

The report never qualifies a wall law: both qualification flags stay false
and every number shown is derived from the inputs actually read.
"""

import argparse
import contextlib
import io
import json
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

_MAX_LOG_BYTES = 64 << 20
_MAX_CASE_BYTES = 2 << 30
_MAX_ATTR_CHARS = 16 << 20
_MAX_DATASET_ELEMENTS = 100_000_000
_MAX_TOTAL_ELEMENTS = 250_000_000
_MAX_PATCHES = 100_000
_WALL_PATCHES = ("upstream_wall", "step_wall", "downstream_wall", "top")
_CANONICAL_INT = re.compile(r"0|[1-9][0-9]*\Z")
_SCIENTIFIC = re.compile(r"[0-9]\.[0-9]{12}e[+-](?:[0-9]{2}|[1-9][0-9]{2,})\Z")
_WALL_FIELDS = (
    "iteration",
    "faces",
    "wall_resolved",
    "buffer",
    "log_layer",
    "out_of_range",
    "corner_owners",
    "min_yplus_spalding",
    "max_yplus_spalding",
    "omega_step_gap",
    "omega_blended_gap",
    "wall_nut_gap",
    "active_openfoam_triplet",
    "openfoam_equivalent",
    "qualified",
)
_MARKER = "BFS_WALL_REGIME_V74"


def _fail(message):
    raise ValueError(message)


def _open_regular_file(path, label, max_bytes):
    """Open a bounded regular file once, never following a symlink/FIFO."""
    if type(path) not in (str, type(Path())):
        _fail(f"{label} path must be str or Path")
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


def _input_identity(path):
    try:
        info = os.lstat(path)
    except (OSError, TypeError, ValueError):
        return None
    return (info.st_dev, info.st_ino)


def _count(token, label, maximum=None, minimum=0):
    if not _CANONICAL_INT.fullmatch(token) or len(token) > 19:
        _fail(f"wall evidence {label} is not a canonical count")
    value = int(token)
    if value < minimum or (maximum is not None and value > maximum):
        _fail(f"wall evidence {label} is out of range")
    return value


def _scientific(token, label):
    """Non-negative ``scientific<<setprecision(12)`` producer token."""
    if not _SCIENTIFIC.fullmatch(token):
        _fail(f"wall evidence {label} is not producer scientific form")
    mantissa = token.split("e", 1)[0]
    if mantissa[0] == "0" and any(char in "123456789" for char in mantissa):
        _fail(f"wall evidence {label} is not normalized")
    value = float(token)
    if not math.isfinite(value) or (
        value == 0.0 and any(char in "123456789" for char in mantissa)
    ):
        _fail(f"wall evidence {label} is not finite")
    return value


def _le_state(value, threshold):
    """``value <= threshold`` on the unprinted double, or None if rounding
    of the 12-decimal printing could put it on either side."""
    if value <= threshold * (1 - 1e-12):
        return True
    if value > threshold * (1 + 1e-12):
        return False
    return None


def read_yplus_counts(logfile):
    _, handle, _ = _open_regular_file(logfile, "log file", _MAX_LOG_BYTES)
    with handle:
        raw = handle.read(_MAX_LOG_BYTES + 1)
    if len(raw) > _MAX_LOG_BYTES:
        _fail("log file is too large")
    try:
        text = raw.decode("utf-8")
    except UnicodeDecodeError as exc:
        raise ValueError("log file is not valid UTF-8") from exc
    if "\r" in text:
        _fail("log file contains carriage returns")
    lines = text.split("\n")
    if lines and lines[-1] == "":
        lines.pop()
    rows = [line for line in lines if _MARKER in line]
    if not rows:
        _fail("missing native BFS_WALL_REGIME_V74 evidence")
    if len(rows) != 1:
        _fail("expected exactly one BFS_WALL_REGIME_V74 row")
    line = rows[0]
    if lines and lines[-1] == line and not text.endswith("\n"):
        _fail("BFS_WALL_REGIME_V74 row is not newline-terminated")
    if not line.startswith(_MARKER + " "):
        _fail("BFS_WALL_REGIME_V74 marker is quoted or embedded")
    tokens = line.split(" ")
    if tokens[0] != _MARKER or len(tokens) != len(_WALL_FIELDS) + 1:
        _fail("BFS_WALL_REGIME_V74 row is not in producer form")
    raw_fields = {}
    for token, name in zip(tokens[1:], _WALL_FIELDS):
        prefix = name + "="
        if not token.startswith(prefix) or len(token) == len(prefix):
            _fail(f"BFS_WALL_REGIME_V74 field {name} missing or out of order")
        raw_fields[name] = token[len(prefix) :]
    if raw_fields["iteration"] != "23":
        _fail("BFS_WALL_REGIME_V74 outside its pilot iteration 23")
    if raw_fields["openfoam_equivalent"] != "0" or raw_fields["qualified"] != "0":
        _fail("BFS_WALL_REGIME_V74 claims equivalence or qualification")
    if raw_fields["active_openfoam_triplet"] not in ("0", "1"):
        _fail("active_openfoam_triplet is not a flag")
    faces = _count(raw_fields["faces"], "faces", minimum=1)
    vals = {"faces": faces}
    for name in ("wall_resolved", "buffer", "log_layer", "out_of_range"):
        vals[name] = _count(raw_fields[name], name, maximum=faces)
    if (
        sum(
            vals[name]
            for name in ("wall_resolved", "buffer", "log_layer", "out_of_range")
        )
        != faces
    ):
        _fail("wall yplus classification does not close")
    corner = _count(raw_fields["corner_owners"], "corner_owners", maximum=faces)
    if 2 * corner > faces:
        _fail("corner_owners contradicts the face count")
    vals["corner_owners"] = corner
    vals["min_yplus"] = _scientific(
        raw_fields["min_yplus_spalding"], "min_yplus_spalding"
    )
    vals["max_yplus"] = _scientific(
        raw_fields["max_yplus_spalding"], "max_yplus_spalding"
    )
    if vals["min_yplus"] > vals["max_yplus"]:
        _fail("wall yplus range is inverted")
    for name in ("omega_step_gap", "omega_blended_gap", "wall_nut_gap"):
        vals[name] = _scientific(raw_fields[name], name)
        if vals[name] > 1.0:
            _fail(f"wall evidence {name} is above one")
    vals["active_openfoam_triplet"] = int(raw_fields["active_openfoam_triplet"])
    # Categories are y+ <= 1, (1, 30), [30, 300], > 300; the printed
    # extrema must not decisively contradict the counts.
    low, high = vals["min_yplus"], vals["max_yplus"]
    if vals["wall_resolved"] and _le_state(low, 1.0) is False:
        _fail("wall_resolved contradicts min yplus")
    if not vals["wall_resolved"] and _le_state(low, 1.0) is True:
        _fail("min yplus contradicts wall_resolved")
    if vals["out_of_range"] and _le_state(high, 300.0) is True:
        _fail("out_of_range contradicts max yplus")
    if not vals["out_of_range"] and _le_state(high, 300.0) is False:
        _fail("max yplus contradicts out_of_range")
    if vals["buffer"] and (
        _le_state(low, 30.0) is False or _le_state(high, 1.0) is True
    ):
        _fail("buffer contradicts the yplus range")
    if vals["log_layer"] and (
        _le_state(high, 30.0) is True or _le_state(low, 300.0) is False
    ):
        _fail("log_layer contradicts the yplus range")
    if vals["wall_resolved"] == faces and _le_state(high, 1.0) is False:
        _fail("all wall_resolved contradicts max yplus")
    if vals["buffer"] == faces and (
        _le_state(low, 1.0) is True or _le_state(high, 30.0) is False
    ):
        _fail("all buffer contradicts the yplus range")
    if vals["log_layer"] == faces and (
        _le_state(low, 30.0) is True or _le_state(high, 300.0) is False
    ):
        _fail("all log_layer contradicts the yplus range")
    if vals["out_of_range"] == faces and _le_state(low, 300.0) is True:
        _fail("all out_of_range contradicts min yplus")
    vals["face_fraction_out_of_range"] = vals["out_of_range"] / faces
    return vals


def _read_dataset(group, name, kind, budget):
    """Read one hard-linked producer dataset, checking metadata first."""
    if name not in group:
        _fail(f"missing HDF5 dataset {name}")
    if type(group.get(name, getlink=True)) is not h5py.HardLink:
        _fail(f"HDF5 dataset {name} must be a hard link, not a soft/external link")
    dataset = group[name]
    if type(dataset) is not h5py.Dataset:
        _fail(f"HDF5 entry {name} is not a dataset")
    dtype = dataset.dtype
    if dtype.kind != kind or dtype.itemsize != 8:
        _fail(
            f"HDF5 dataset {name} must be "
            f"{'float64' if kind == 'f' else 'uint64'}, got {dtype}"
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


def _validate_ids(ids, bound, label, unique_within=None):
    if len(ids) and int(ids.max()) >= bound:
        _fail(f"{label} contains an id outside [0, {bound})")
    if unique_within is not None:
        for index in range(len(unique_within) - 1):
            segment = ids[int(unique_within[index]) : int(unique_within[index + 1])]
            if len(np.unique(segment)) != len(segment):
                _fail(f"{label} contains a duplicate id within a segment")


def wall_distances(h5path):
    """Return ``(step_height, samples, n_cells)`` for the four wall patches.

    Each sample is ``(patch, face_id, first_cell_distance_over_h, owner)``.
    """
    _, handle, _ = _open_regular_file(h5path, "case file", _MAX_CASE_BYTES)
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
            patch_offsets = _read_dataset(f, "patch_face_offsets", "u", budget)
            patch_ids = _read_dataset(f, "patch_face_ids", "u", budget)
            owners = _read_dataset(f, "owner", "u", budget)
            cell_offsets = _read_dataset(f, "cell_offsets", "u", budget)
            cell_faces = _read_dataset(f, "cell_faces", "u", budget)
            attrs = dict(f.attrs)

    if points.ndim != 2 or points.shape[1] != 3 or len(points) == 0:
        _fail("points must have shape (n_points, 3) with n_points >= 1")
    if not np.isfinite(points).all():
        _fail("points contain non-finite coordinates")
    n_points = len(points)
    _validate_csr(face_offsets, face_vertices, "face", 3)
    _validate_csr(cell_offsets, cell_faces, "cell", 4)
    n_faces = len(face_offsets) - 1
    n_cells = len(cell_offsets) - 1
    if owners.ndim != 1 or len(owners) != n_faces:
        _fail("owner must be 1-D with one entry per face")
    _validate_ids(face_vertices, n_points, "face_vertices", face_offsets)
    _validate_ids(cell_faces, n_faces, "cell_faces", cell_offsets)
    _validate_ids(owners, n_cells, "owner")
    # Each face belongs to one (boundary) or two (internal) cells, and its
    # owner is one of them; anything else is not producer topology.
    ref_counts = np.bincount(cell_faces.astype(np.int64), minlength=n_faces)
    if (ref_counts < 1).any() or (ref_counts > 2).any():
        _fail("each face must belong to one or two cells")
    ref_cell = np.repeat(np.arange(n_cells), np.diff(cell_offsets.astype(np.int64)))
    order = np.argsort(cell_faces, kind="stable")
    sorted_cells = ref_cell[order]
    first_ref = np.zeros(n_faces, dtype=np.int64)
    first_ref[1:] = np.cumsum(ref_counts)[:-1]
    owner_ok = owners.astype(np.int64) == sorted_cells[first_ref]
    second = ref_counts == 2
    if second.any():
        owner_ok[second] |= (
            owners.astype(np.int64)[second] == sorted_cells[first_ref[second] + 1]
        )
    if not owner_ok.all():
        _fail("face owner is not one of the cells containing the face")

    if "boundary_patches" not in attrs:
        _fail("missing HDF5 attribute boundary_patches")
    raw_patches = attrs["boundary_patches"]
    if type(raw_patches) is not str or not raw_patches:
        _fail("boundary_patches must be a non-empty string")
    if len(raw_patches) > _MAX_ATTR_CHARS or any(
        ord(char) < 0x20 or ord(char) == 0x7F for char in raw_patches
    ):
        _fail("boundary_patches is too large or contains control characters")
    if patch_offsets.ndim != 1 or len(patch_offsets) < 2:
        _fail("patch_face_offsets must be 1-D with at least 2 entries")
    if patch_ids.ndim != 1:
        _fail("patch_face_ids must be 1-D")
    if int(patch_offsets[0]) != 0 or int(patch_offsets[-1]) != len(patch_ids):
        _fail("patch_face_offsets must start at 0 and end at patch_face_ids length")
    if (np.diff(patch_offsets.astype(np.int64)) < 0).any():
        _fail("patch_face_offsets must be non-decreasing")
    _validate_ids(patch_ids, n_faces, "patch_face_ids")
    if len(np.unique(patch_ids)) != len(patch_ids):
        _fail("patch_face_ids contains a duplicate face")
    if len(patch_ids) and (ref_counts[patch_ids.astype(np.int64)] != 1).any():
        _fail("boundary patch face must belong to exactly one cell")

    entries = raw_patches.split(";")
    if len(entries) != len(patch_offsets) - 1 or len(entries) > _MAX_PATCHES:
        _fail("boundary_patches count disagrees with patch_face_offsets")
    patch = {}
    patch_types = {}
    for i, entry in enumerate(entries):
        parts = entry.split(":")
        if len(parts) != 4:
            _fail("boundary_patches entry must be name:first:count:type")
        name, first, count, patch_type = parts
        if not name or any(char.isspace() for char in name):
            _fail("boundary patch name is empty or contains whitespace")
        if name in patch:
            _fail(f"duplicate boundary patch {name}")
        for label, token in (("first", first), ("count", count), ("type", patch_type)):
            if not _CANONICAL_INT.fullmatch(token) or len(token) > 19:
                _fail(f"boundary patch {label} is not a canonical integer")
        if int(patch_type) > 7:
            _fail("boundary patch type is outside the producer range 0..7")
        segment = patch_ids[int(patch_offsets[i]) : int(patch_offsets[i + 1])]
        expected_first = int(segment[0]) if len(segment) else 0
        if int(first) != expected_first or int(count) != len(segment):
            _fail("boundary_patches first/count disagree with patch CSR datasets")
        patch[name] = segment
        patch_types[name] = int(patch_type)
    for name in _WALL_PATCHES:
        if name not in patch:
            _fail(f"missing BFS wall patch {name}")
        if patch_types[name] != 0:
            _fail(f"BFS wall patch {name} is not of wall type")
        if len(patch[name]) == 0:
            _fail(f"BFS wall patch {name} contains no faces")

    def face_vertices_of(fid):
        return face_vertices[
            int(face_offsets[fid]) : int(face_offsets[fid + 1])
        ].astype(np.int64)

    def center(fid):
        return points[face_vertices_of(fid)].mean(axis=0)

    def cell_center(cell):
        vids = set()
        for k in cell_faces[int(cell_offsets[cell]) : int(cell_offsets[cell + 1])]:
            vids.update(map(int, face_vertices_of(int(k))))
        return points[sorted(vids)].mean(axis=0)

    # Step geometry: horizontal upstream/downstream/top walls, vertical
    # step between them.  Every face is checked, not just the first.
    scale = float(np.abs(points).max())
    tol = max(1e-12, 1e-9 * scale)

    def horizontal_y(name):
        ys = []
        for fid in patch[name]:
            verts = points[face_vertices_of(int(fid))]
            if float(verts[:, 1].max() - verts[:, 1].min()) > tol:
                _fail(f"{name} face is not horizontal")
            ys.append(float(verts[0, 1]))
        if max(ys) - min(ys) > tol:
            _fail(f"{name} faces are not coplanar")
        return ys[0]

    y_upstream = horizontal_y("upstream_wall")
    y_downstream = horizontal_y("downstream_wall")
    y_top = horizontal_y("top")
    height = y_upstream - y_downstream
    if not height > tol:
        _fail("bad step height")
    if not y_top > y_upstream + tol:
        _fail("top wall is not above the upstream wall")
    step_xs = []
    for fid in patch["step_wall"]:
        verts = points[face_vertices_of(int(fid))]
        if float(verts[:, 0].max() - verts[:, 0].min()) > tol:
            _fail("step_wall face is not vertical")
        if (
            float(verts[:, 1].min()) < y_downstream - tol
            or float(verts[:, 1].max()) > y_upstream + tol
        ):
            _fail("step_wall face spans outside the step height")
        step_xs.append(float(verts[0, 0]))
    if max(step_xs) - min(step_xs) > tol:
        _fail("step_wall faces are not coplanar")

    samples = []
    for name in _WALL_PATCHES:
        for fid in patch[name]:
            fid = int(fid)
            owner = int(owners[fid])
            verts = points[face_vertices_of(fid)]
            # Newell normal: robust for any polygon vertex order, unlike a
            # cross product of the first three (possibly collinear) vertices.
            normal = np.cross(verts, np.roll(verts, -1, axis=0)).sum(axis=0)
            length = float(np.linalg.norm(normal))
            if not math.isfinite(length) or not length > 0:
                _fail("degenerate wall face")
            distance = abs(
                float(np.dot(cell_center(owner) - center(fid), normal / length))
            )
            if not math.isfinite(distance) or distance <= 0:
                _fail("degenerate owner-to-wall distance")
            samples.append((name, fid, float(distance / height), owner))
    return float(height), samples, n_cells


def _check_output_dir(out):
    if type(out) is not type(Path()):
        _fail("output directory must be a Path")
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


def _precheck_output(path, forbidden):
    try:
        info = os.lstat(path)
    except FileNotFoundError:
        return
    except OSError as exc:
        raise ValueError(f"output {path.name} is not accessible: {exc}") from exc
    if not stat.S_ISREG(info.st_mode):
        _fail(f"output {path.name} exists and is not a regular file")
    if (info.st_dev, info.st_ino) in forbidden:
        _fail(f"output {path.name} aliases an input file")


def _atomic_write(path, data, forbidden=()):
    """Write bytes atomically, refusing symlink targets and input aliases."""
    parent = _check_output_dir(path.parent)
    _precheck_output(path, forbidden)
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


def _render(y, groups, label):
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.6))
    try:
        names = ["y+<=1", "1<y+<30", "30<=y+<=300", "y+>300"]
        counts = [
            y[x] for x in ("wall_resolved", "buffer", "log_layer", "out_of_range")
        ]
        axes[0].bar(names, counts)
        axes[0].set(
            ylabel="Nombre de faces",
            title=f"{label} : V74 y+ selon Spalding, non converge",
        )
        for i, n in enumerate(counts):
            axes[0].text(i, n + 0.3, str(n), ha="center")
        axes[0].set_ylim(0, max(counts) * 1.15 + 1)
        axes[0].tick_params(axis="x", rotation=18)
        axes[1].boxplot([groups[n] for n in groups], tick_labels=list(groups))
        axes[1].set(
            ylabel="Distance géométrique centre-face / H",
            title=f"{label} : distance 1re cellule, indépendante de y+",
        )
        axes[1].tick_params(axis="x", rotation=15)
        fig.tight_layout()
        buffer = io.BytesIO()
        fig.savefig(buffer, dpi=180, format="png")
        return buffer.getvalue()
    finally:
        plt.close(fig)


class _CliError(Exception):
    pass


class _Parser(argparse.ArgumentParser):
    def error(self, message):
        raise _CliError(message)


def main(argv=None):
    parser = _Parser(description=__doc__, allow_abbrev=False)
    parser.add_argument("--case-h5", type=Path, required=True)
    parser.add_argument("--log", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    try:
        raw_argv = list(sys.argv[1:] if argv is None else argv)
        if any(type(arg) is not str for arg in raw_argv):
            raise _CliError("command-line arguments must be strings")
        for option in ("--case-h5", "--log", "--output-dir"):
            occurrences = sum(
                1 for arg in raw_argv if arg == option or arg.startswith(option + "=")
            )
            if occurrences > 1:
                raise _CliError(f"duplicate option {option}")
        args = parser.parse_args(raw_argv)
        # Validate and render everything before creating the output
        # directory, so a failure leaves no partial output behind.
        y = read_yplus_counts(args.log)
        height, samples, n_cells = wall_distances(args.case_h5)
        if y["faces"] != len(samples):
            _fail(
                "log wall face count disagrees with the case wall patches "
                f"({y['faces']} != {len(samples)})"
            )
        owner_counts = {}
        for _, _, _, owner in samples:
            owner_counts[owner] = owner_counts.get(owner, 0) + 1
        corner_owners = sum(1 for count in owner_counts.values() if count > 1)
        if y["corner_owners"] != corner_owners:
            _fail(
                "log corner_owners disagrees with the case wall patches "
                f"({y['corner_owners']} != {corner_owners})"
            )
        label = "BFS152" if n_cells == 152 else f"{n_cells}-cell case"
        groups = {
            name: [v for patch, _, v, _ in samples if patch == name]
            for name in _WALL_PATCHES
        }
        report = {
            "schema": "CFDX-WALL-FAMILY-PREFLIGHT/1",
            "mesh": f"{label} pilot" if n_cells == 152 else label,
            "n_cells": n_cells,
            "nfaces_wall": len(samples),
            "step_height_m": height,
            "yplus_native_report": y,
            "geometric_first_cell_d_over_h_by_patch": {
                name: {
                    "min": min(values),
                    "median": float(np.median(values)),
                    "max": max(values),
                    "n": len(values),
                }
                for name, values in groups.items()
            },
            "wall_resolved_qualified": False,
            "wall_function_qualified": False,
            "reason": (
                f"{y['wall_resolved']}/{y['faces']} faces at y+<=1, "
                f"{y['out_of_range']}/{y['faces']} faces above y+=300; "
                "final converged field and matched wall laws unavailable"
            ),
            "remark": "low shear y+ near reattachment does not certify "
            "geometric nearwall resolution",
        }
        outputs = [
            ("08_cfdx_wall_family_preflight.png", _render(y, groups, label)),
            (
                "wall_family_preflight_v77.json",
                (json.dumps(report, indent=2, allow_nan=False) + "\n").encode(),
            ),
        ]
        forbidden = {
            identity
            for identity in (
                _input_identity(args.case_h5),
                _input_identity(args.log),
                _input_identity(Path(__file__)),
            )
            if identity is not None
        }
        out = _prepare_output_dir(args.output_dir)
        for name, _ in outputs:
            _precheck_output(out / name, forbidden)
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
    print(json.dumps(report, indent=2, allow_nan=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
