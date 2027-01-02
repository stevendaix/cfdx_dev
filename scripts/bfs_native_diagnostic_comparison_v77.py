"""CFDX BFS V77 diagnostic-only comparison using ACTUAL accepted VTU fields.

Strict provenance: the native CFDX solver emits the VTU; these plots are NOT
converged Cf/Cp/uv, nor wall traction from CFDX's own wall operator.

Inputs are untrusted and fail closed: the HDF5 case must satisfy the strict
producer contract enforced by V78 ``read_case`` (no coercions, duplicate JSON
keys, non-finite constants, wrapped indices, or symlink/FIFO inputs), VTU
files must be the producer's canonical ``result_<iteration>.vtu`` regular
files, and the experimental near-wall CSV must be the fixed 52-row
transcription already enforced by V76. Outputs are rendered in memory,
pre-checked against symlink/input aliases, and written atomically, so a
refused run leaves no partial output. Labels (cell count, inlet speed,
geometry warning) are derived from the actual case, never assumed to be the
152-cell pilot.
"""

import argparse
import contextlib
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

import h5py
import matplotlib
import numpy as np
from scipy.interpolate import LinearNDInterpolator
from scipy.spatial import QhullError, cKDTree

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import vtk
from bfs_comparison_plots_v76 import CF_EXP, CF_NASA, CP_EXP_BOTTOM, CP_NASA
from bfs_geometry_comparability_v78 import read_case, validate_one
from vtk.util.numpy_support import vtk_to_numpy

_MAX_CASE_BYTES = 2 << 30
_MAX_VTU_BYTES = 1 << 30
_MAX_EXP_BYTES = 1 << 20
_MAX_DATASET_ELEMENTS = 100_000_000
_MAX_TOTAL_ELEMENTS = 250_000_000
_MAX_DIR_ENTRIES = 100_000
_MAX_ITERATION = 999_999_999
_REQUIRED_PATCHES = (
    "downstream_wall",
    "upstream_wall",
    "step_wall",
    "inlet",
    "outlet",
)
_NATIVE_FIELDS = ("u_x", "u_y", "p", "k", "omega", "nu_t", "wall_distance")
_EXP_HEADER = ["xH", "yH", "uUref", "uv_times1000"]
_EXP_STATIONS = (1, 4, 6, 10)
_EXP_ROWS_PER_STATION = 13
_STRICT_FLOAT = re.compile(
    r"^[+-]?(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[eE][+-]?[0-9]+)?$"
)
_CANONICAL_INT = re.compile(r"0|[1-9][0-9]*\Z")
_VTU_NAME = re.compile(r"result_(0|[1-9][0-9]{0,8})\.vtu\Z")


def _fail(message):
    raise ValueError(message)


def require(cond, message):
    if type(cond) not in (bool, np.bool_):
        _fail(f"invalid condition for: {message}")
    if not cond:
        raise ValueError(message)


def _exact_number(value, label, *, positive=False, nonnegative=False):
    if isinstance(value, bool) or not isinstance(
        value, (int, float, np.integer, np.floating)
    ):
        _fail(f"{label} must be an exact number, got {type(value).__name__}")
    try:
        number = float(value)
    except OverflowError:
        _fail(f"{label} is out of range")
    if not math.isfinite(number):
        _fail(f"{label} must be finite")
    if positive and not number > 0:
        _fail(f"{label} must be positive")
    if nonnegative and not number >= 0:
        _fail(f"{label} must be non-negative")
    return number


def _exact_int(value, label, *, minimum=None, maximum=None):
    if isinstance(value, (bool, np.bool_)) or not isinstance(value, (int, np.integer)):
        _fail(f"{label} must be an exact int, got {type(value).__name__}")
    number = int(value)
    if minimum is not None and number < minimum:
        _fail(f"{label} must be at least {minimum}")
    if maximum is not None and number > maximum:
        _fail(f"{label} must be at most {maximum}")
    return number


def _strict_float_token(value, label):
    if type(value) is not str or not _STRICT_FLOAT.match(value):
        _fail(f"{label} is not a strict finite number: {value!r}")
    number = float(value)
    if not math.isfinite(number):
        _fail(f"{label} is not finite: {value!r}")
    return number


def _sample_number(value, label):
    if type(value) is str:
        return _strict_float_token(value, label)
    return _exact_number(value, label)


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
    except OSError:
        return None
    return (info.st_dev, info.st_ino)


def _strict_json(text, label):
    def no_duplicates(pairs):
        obj = {}
        for key, value in pairs:
            if key in obj:
                _fail(f"{label} has duplicate key {key!r}")
            obj[key] = value
        return obj

    def no_constant(name):
        _fail(f"{label} contains non-finite constant {name}")

    try:
        return json.loads(
            text, object_pairs_hook=no_duplicates, parse_constant=no_constant
        )
    except ValueError:
        raise
    except (TypeError, RecursionError) as exc:
        raise ValueError(f"{label} is not valid JSON") from exc


def _float_array(value, label, *, ndim=None, tail=None, allow_nan=False):
    try:
        array = np.asarray(value)
    except (TypeError, ValueError) as exc:
        raise ValueError(f"{label} is not a numeric array") from exc
    if array.dtype.kind not in "fiu":
        _fail(f"{label} must be a numeric array, got {array.dtype}")
    if ndim is not None and array.ndim != ndim:
        _fail(f"{label} must be {ndim}-D, got shape {array.shape}")
    if tail is not None and (array.ndim < 1 or array.shape[-1] != tail):
        _fail(f"{label} must end in dimension {tail}, got shape {array.shape}")
    array = array.astype(np.float64, copy=False)
    if allow_nan:
        if np.isinf(array).any():
            _fail(f"{label} contains infinite values")
    elif not np.isfinite(array).all():
        _fail(f"{label} contains non-finite values")
    return array


def _int_array(value, label):
    try:
        array = np.asarray(value)
    except (TypeError, ValueError) as exc:
        raise ValueError(f"{label} is not an integer array") from exc
    if array.dtype.kind not in "iu" or array.ndim != 1:
        _fail(f"{label} must be a 1-D integer array, got {array.dtype} {array.shape}")
    if array.dtype.kind == "u" and len(array) and int(array.max()) > 2**63 - 1:
        _fail(f"{label} contains an id out of range")
    return array.astype(np.int64, copy=False)


def _validate_csr(offsets, data, label, min_segment):
    if len(offsets) < 2:
        _fail(f"{label} offsets must have at least 2 entries")
    if int(offsets[0]) != 0 or int(offsets[-1]) != len(data):
        _fail(f"{label} offsets must start at 0 and end at the data length")
    if (np.diff(offsets) < min_segment).any():
        _fail(f"{label} segment shorter than {min_segment}")


def _validate_ids(ids, bound, label):
    if len(ids) and (int(ids.min()) < 0 or int(ids.max()) >= bound):
        _fail(f"{label} contains an id outside [0, {bound})")


def _mesh_arrays(mesh, *, need_patch=False, need_scalars=False):
    """Validate the mesh mapping every consumer relies on; no wrapped ids."""
    if type(mesh) is not dict:
        _fail("mesh must be a dict")
    for key in ("points", "faceoffset", "vertices", "cell_faces", "cell_offsets"):
        if key not in mesh:
            _fail(f"mesh is missing {key}")
    points = _float_array(mesh["points"], "mesh points", ndim=2, tail=3)
    if len(points) == 0:
        _fail("mesh points must be non-empty")
    faceoffset = _int_array(mesh["faceoffset"], "mesh faceoffset")
    vertices = _int_array(mesh["vertices"], "mesh vertices")
    _validate_csr(faceoffset, vertices, "face", 3)
    _validate_ids(vertices, len(points), "face vertices")
    n_faces = len(faceoffset) - 1
    cell_offsets = _int_array(mesh["cell_offsets"], "mesh cell_offsets")
    cell_faces = _int_array(mesh["cell_faces"], "mesh cell_faces")
    _validate_csr(cell_offsets, cell_faces, "cell", 4)
    _validate_ids(cell_faces, n_faces, "cell faces")
    ncell = len(cell_offsets) - 1
    if "ncell" in mesh:
        declared = _exact_int(mesh["ncell"], "mesh ncell", minimum=1)
        if declared != ncell:
            _fail("mesh ncell disagrees with cell_offsets")
    result = {
        "points": points,
        "faceoffset": faceoffset,
        "vertices": vertices,
        "cell_faces": cell_faces,
        "cell_offsets": cell_offsets,
        "ncell": ncell,
        "n_faces": n_faces,
    }
    if need_patch:
        if "owners" not in mesh or "patch" not in mesh:
            _fail("mesh is missing owners/patch")
        owners = _int_array(mesh["owners"], "mesh owners")
        if len(owners) != n_faces:
            _fail("mesh owners must have one entry per face")
        _validate_ids(owners, ncell, "face owners")
        if type(mesh["patch"]) is not dict:
            _fail("mesh patch must be a dict")
        patch = {}
        for name, ids in mesh["patch"].items():
            if type(name) is not str or not name:
                _fail("mesh patch names must be non-empty strings")
            segment = _int_array(ids, f"patch {name}")
            _validate_ids(segment, n_faces, f"patch {name} face ids")
            if len(np.unique(segment)) != len(segment):
                _fail(f"patch {name} contains a duplicate face")
            patch[name] = segment
        result["owners"] = owners
        result["patch"] = patch
    if need_scalars:
        for key in ("height", "rho", "mu", "u_ref"):
            if key not in mesh:
                _fail(f"mesh is missing {key}")
            result[key] = _exact_number(mesh[key], f"mesh {key}", positive=True)
    return result


def _field_array(fields, name, ncell, *, nonnegative=False, positive=False):
    if type(fields) is not dict or name not in fields:
        _fail(f"missing field {name}")
    array = _float_array(fields[name], f"field {name}", ndim=1)
    if len(array) != ncell:
        _fail(f"field {name} must have one value per cell")
    if nonnegative and (array < 0).any():
        _fail(f"field {name} must be non-negative")
    if positive and (array <= 0).any():
        _fail(f"field {name} must be positive")
    return array


def _read_dataset(group, name, kind, budget):
    """Read one hard-linked producer dataset, checking metadata before data."""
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


def get_mesh_and_case(path):
    """Strict producer case: V78 ``read_case`` semantics plus raw arrays.

    The summary from ``read_case`` (strict JSON, exact material/inlet values,
    topology, patch metadata) is bound to the raw arrays re-read here by file
    identity, patch names, counts, config equality, and step height, so a
    swapped or mislabeled case cannot mix two provenances.
    """
    identity_before = _input_identity(path)
    summary = read_case(path)
    _, handle, identity = _open_regular_file(path, "case file", _MAX_CASE_BYTES)
    if identity_before is not None and identity != identity_before:
        handle.close()
        _fail("case file changed while reading")
    budget = [0]
    with handle:
        try:
            file = h5py.File(handle, "r")
        except OSError as exc:
            raise ValueError(f"case file is not readable HDF5: {exc}") from exc
        with file as f:
            coords = _read_dataset(f, "points", "f", budget)
            faceoffset = _read_dataset(f, "face_offsets", "u", budget)
            verts = _read_dataset(f, "face_vertices", "u", budget)
            owners = _read_dataset(f, "owner", "u", budget)
            poff = _read_dataset(f, "patch_face_offsets", "u", budget)
            pfaces = _read_dataset(f, "patch_face_ids", "u", budget)
            cell_faces = _read_dataset(f, "cell_faces", "u", budget)
            cell_offsets = _read_dataset(f, "cell_offsets", "u", budget)
            attrs = dict(f.attrs)
    mesh = {
        "points": coords,
        "faceoffset": faceoffset,
        "vertices": verts,
        "owners": owners,
        "cell_faces": cell_faces,
        "cell_offsets": cell_offsets,
        "ncell": summary["n_cells"],
    }
    arrays = _mesh_arrays(mesh, need_patch=False)
    owners64 = _int_array(owners, "owner")
    if len(owners64) != arrays["n_faces"]:
        _fail("owner must have one entry per face")
    _validate_ids(owners64, arrays["ncell"], "owner")
    if summary["n_cells"] != arrays["ncell"] or summary["n_faces"] != arrays["n_faces"]:
        _fail("case counts disagree with the raw mesh arrays")
    raw_cfg = attrs.get("case_setup_json")
    if type(raw_cfg) is not str:
        _fail("missing HDF5 attribute case_setup_json")
    if _strict_json(raw_cfg, "case_setup_json") != summary["case_setup"]:
        _fail("case_setup_json changed while reading")
    raw_patches = attrs.get("boundary_patches")
    if type(raw_patches) is not str:
        _fail("missing HDF5 attribute boundary_patches")
    poff64 = _int_array(poff, "patch_face_offsets")
    pfaces64 = _int_array(pfaces, "patch_face_ids")
    entries = raw_patches.split(";")
    if len(poff64) != len(entries) + 1:
        _fail("boundary_patches count disagrees with patch_face_offsets")
    if int(poff64[0]) != 0 or int(poff64[-1]) != len(pfaces64):
        _fail("patch_face_offsets must start at 0 and end at patch_face_ids length")
    if (np.diff(poff64) < 0).any():
        _fail("patch_face_offsets must be non-decreasing")
    _validate_ids(pfaces64, arrays["n_faces"], "patch_face_ids")
    if len(np.unique(pfaces64)) != len(pfaces64):
        _fail("patch_face_ids contains a duplicate face")
    patch = {}
    names = []
    for i, entry in enumerate(entries):
        parts = entry.split(":")
        if len(parts) != 4:
            _fail("boundary_patches entry must be name:first:count:type")
        name, first, count, patch_type = parts
        if not name or any(char.isspace() for char in name) or name in patch:
            _fail(f"invalid or duplicate boundary patch {name!r}")
        for label, token in (("first", first), ("count", count), ("type", patch_type)):
            if not _CANONICAL_INT.fullmatch(token) or len(token) > 19:
                _fail(f"boundary patch {label} is not a canonical integer")
        segment = pfaces[int(poff64[i]) : int(poff64[i + 1])]
        expected_first = int(segment[0]) if len(segment) else 0
        if int(first) != expected_first or int(count) != len(segment):
            _fail("boundary_patches first/count disagree with patch CSR datasets")
        names.append(name)
        patch[name] = segment
    if names != summary["boundary_names"]:
        _fail("boundary patch names changed while reading")
    for name in _REQUIRED_PATCHES:
        if name not in patch:
            _fail("missing required wall and inlet/outlet patches")
        if len(patch[name]) == 0:
            _fail(f"required boundary patch {name} contains no faces")

    points = arrays["points"]
    fo, fv = arrays["faceoffset"], arrays["vertices"]

    def center_y(fid):
        return float(points[fv[fo[fid] : fo[fid + 1]], 1].mean())

    wall_lower = np.array([center_y(int(fid)) for fid in patch["downstream_wall"]])
    wall_upper = np.array([center_y(int(fid)) for fid in patch["upstream_wall"]])
    h = float(np.median(wall_upper) - np.median(wall_lower))
    require(
        bool(h > 0 and np.max(np.abs(wall_lower - np.median(wall_lower))) < 1e-8),
        "invalid BFS step height/wall flatness",
    )
    require(
        bool(np.max(np.abs(wall_upper - np.median(wall_upper))) < 1e-8),
        "inconsistent upstream wall height",
    )
    if abs(h - summary["h_m"]) > 1e-6:
        _fail("wall patch step height disagrees with the validated case geometry")
    return {
        "config": summary["case_setup"],
        "points": coords,
        "faceoffset": faceoffset,
        "vertices": verts,
        "owners": owners,
        "patch": patch,
        "ncell": arrays["ncell"],
        "height": h,
        "cell_faces": cell_faces,
        "cell_offsets": cell_offsets,
        "rho": summary["rho"],
        "mu": summary["mu"],
        "u_ref": summary["u_in"],
    }


def audited_cell_centers(grid, mesh):
    """Use original HDF5 cell connectivity, not vtkCellCenters for VTK_POLYHEDRON.

    This vertex-average is an EXACT centroid only for the rectangular, affine
    BFS hexahedra; reject any skewed or warped cell rather than silently
    changing the sampling scheme. A larger case must use a verified FVM
    volume centroid before any field comparison is certified.
    """
    if grid is None or not hasattr(grid, "GetNumberOfCells"):
        _fail("VTU grid is missing")
    arrays = _mesh_arrays(mesh)
    pts, fo, fv = arrays["points"], arrays["faceoffset"], arrays["vertices"]
    cf, co, ncell = arrays["cell_faces"], arrays["cell_offsets"], arrays["ncell"]
    require(grid.GetNumberOfCells() == ncell, "VTU/HDF5 cell count differs")
    centers = np.empty((ncell, 3), dtype=float)
    for i in range(ncell):
        if grid.GetCellType(i) not in (vtk.VTK_HEXAHEDRON, vtk.VTK_POLYHEDRON):
            _fail("VTU cell is not a hexahedron/polyhedron")
        faces = cf[co[i] : co[i + 1]]
        ids = np.unique(np.concatenate([fv[fo[f] : fo[f + 1]] for f in faces]))
        cell = grid.GetCell(i)
        vtkids = np.array(
            [cell.GetPointId(j) for j in range(cell.GetNumberOfPoints())],
            dtype=np.int64,
        )
        require(
            bool(len(ids) == 8 and np.array_equal(np.sort(vtkids), ids)),
            "VTU/HDF5 cell vertex IDs inconsistent or not a hexahedron",
        )
        p = pts[ids]
        for axis in range(3):
            require(
                len(np.unique(np.round(p[:, axis], decimals=12))) == 2,
                "non-rectilinear cell: do not use a vertex-average as volume centroid",
            )
        centers[i] = p.mean(axis=0)
    require(bool(np.isfinite(centers).all()), "nonfinite verified cell center")
    return centers


def read_native_vtu(path, mesh):
    if type(path) not in (str, type(Path())):
        _fail("VTU path must be str or Path")
    path = Path(path)
    try:
        before = os.lstat(path)
    except OSError as exc:
        raise ValueError(f"VTU file is not readable: {exc}") from exc
    if not stat.S_ISREG(before.st_mode):
        _fail("VTU file must be a regular file (no symlink/FIFO/directory)")
    if before.st_size > _MAX_VTU_BYTES:
        _fail(f"VTU file exceeds {_MAX_VTU_BYTES} bytes")
    arrays = _mesh_arrays(mesh)
    reader = vtk.vtkXMLUnstructuredGridReader()
    reader.SetFileName(str(path))
    reader.Update()
    if _input_identity(path) != (before.st_dev, before.st_ino):
        _fail("VTU file changed while reading")
    grid = reader.GetOutput()
    if grid is None or grid.GetPoints() is None:
        _fail("VTU file contains no grid points")
    require(
        grid.GetNumberOfCells() == arrays["ncell"],
        "VTU cell count differs from original HDF5 mesh",
    )
    if grid.GetNumberOfPoints() != len(arrays["points"]):
        _fail("VTU/HDF5 point count differs")
    try:
        vtu_points = vtk_to_numpy(grid.GetPoints().GetData())
    except Exception as exc:
        raise ValueError(f"VTU points are not a numeric array: {exc}") from exc
    vtu_points = _float_array(vtu_points, "VTU points", ndim=2, tail=3)
    require(
        bool(np.allclose(arrays["points"], vtu_points, rtol=0, atol=1e-12)),
        "VTU/HDF5 point geometry differs",
    )
    xyz = audited_cell_centers(grid, mesh)
    cell_data = grid.GetCellData()
    names = [cell_data.GetArrayName(i) for i in range(cell_data.GetNumberOfArrays())]
    if len(set(names)) != len(names):
        _fail("VTU cell data contains a duplicate array name")
    fields = {}
    for name in _NATIVE_FIELDS:
        arr = cell_data.GetArray(name)
        require(arr is not None, "missing native VTU field " + name)
        if arr.GetNumberOfComponents() != 1:
            _fail(f"native VTU field {name} must have one component")
        if arr.GetNumberOfTuples() != arrays["ncell"]:
            _fail(f"native VTU field {name} must have one value per cell")
        try:
            values = vtk_to_numpy(arr).copy()
        except Exception as exc:
            raise ValueError(f"native VTU field {name} is not numeric: {exc}") from exc
        fields[name] = _float_array(values, f"native {name}", ndim=1)
        if len(fields[name]) != len(xyz):
            _fail(f"invalid native {name}")
    _field_array(fields, "k", arrays["ncell"], nonnegative=True)
    _field_array(fields, "omega", arrays["ncell"], positive=True)
    _field_array(fields, "nu_t", arrays["ncell"], nonnegative=True)
    _field_array(fields, "wall_distance", arrays["ncell"], nonnegative=True)
    return grid, xyz, fields


def _scan_vtu_dir(root):
    """Producer ``result_<iteration>.vtu`` files only; nothing silently dropped."""
    if type(root) not in (str, type(Path())):
        _fail("VTU directory path must be str or Path")
    root = Path(root)
    try:
        info = os.lstat(root)
    except OSError as exc:
        raise ValueError(f"VTU directory is not readable: {exc}") from exc
    if not stat.S_ISDIR(info.st_mode):
        _fail("VTU directory must be an existing non-symlink directory")
    found = {}
    try:
        with os.scandir(root) as entries:
            for count, entry in enumerate(entries, start=1):
                if count > _MAX_DIR_ENTRIES:
                    _fail("VTU directory contains too many entries")
                if not (
                    entry.name.startswith("result_") and entry.name.endswith(".vtu")
                ):
                    continue
                match = _VTU_NAME.fullmatch(entry.name)
                if match is None:
                    _fail(f"malformed native VTU file name {entry.name!r}")
                iteration = int(match.group(1))
                if iteration in found:
                    _fail(f"duplicate native VTU iteration {iteration}")
                entry_info = os.lstat(entry.path)
                if not stat.S_ISREG(entry_info.st_mode):
                    _fail(f"native VTU {entry.name} must be a regular file")
                if entry_info.st_size > _MAX_VTU_BYTES:
                    _fail(f"native VTU {entry.name} exceeds {_MAX_VTU_BYTES} bytes")
                found[iteration] = Path(entry.path)
    except OSError as exc:
        raise ValueError(f"VTU directory is not readable: {exc}") from exc
    return sorted(found.items())


def wall_faces(mesh, xyz, fields, iteration):
    """One-point viscous Cf and owner pressure; DO NOT call native wall outputs."""
    iteration = _exact_int(iteration, "iteration", minimum=0, maximum=_MAX_ITERATION)
    arrays = _mesh_arrays(mesh, need_patch=True, need_scalars=True)
    xyz = _float_array(xyz, "cell centers", ndim=2, tail=3)
    if len(xyz) != arrays["ncell"]:
        _fail("cell centers must have one row per cell")
    u_x = _field_array(fields, "u_x", arrays["ncell"])
    pressure = _field_array(fields, "p", arrays["ncell"])
    for name in ("upstream_wall", "downstream_wall"):
        if name not in arrays["patch"] or len(arrays["patch"][name]) == 0:
            _fail(f"missing or empty {name} patch")
    wall_ids = np.concatenate(
        [arrays["patch"]["upstream_wall"], arrays["patch"]["downstream_wall"]]
    )
    if len(np.unique(wall_ids)) != len(wall_ids):
        _fail("wall patches contain a duplicate face")
    row = []
    q = 0.5 * arrays["rho"] * arrays["u_ref"] ** 2
    if not math.isfinite(q) or q <= 0:
        _fail("invalid dynamic pressure normalization")
    for patch in ("upstream_wall", "downstream_wall"):
        for fid in arrays["patch"][patch]:
            fid = int(fid)
            owner = int(arrays["owners"][fid])
            vind = arrays["vertices"][
                arrays["faceoffset"][fid] : arrays["faceoffset"][fid + 1]
            ]
            vert = arrays["points"][vind]
            fc = vert.mean(axis=0)
            # Both target wall patches are horizontal; normal distance is y.
            require(
                bool(np.ptp(vert[:, 1]) < 1e-9),
                "one-point wall proxy requires flat y-wall",
            )
            d = abs(float(xyz[owner, 1] - fc[1]))
            require(bool(d > 0 and math.isfinite(d)), "invalid wall-normal distance")
            cx = float(fc[0] / arrays["height"])
            # rho cancels in Cf = mu du/dn / (0.5 rho Uref^2).
            cf_proxy = (arrays["mu"] * float(u_x[owner]) / d) / q
            if not (math.isfinite(cx) and math.isfinite(cf_proxy)):
                _fail("non-finite wall proxy value")
            row.append(
                {
                    "patch": patch,
                    "face": fid,
                    "owner": owner,
                    "x_over_h": cx,
                    "y": float(fc[1]),
                    "u_x_owner": float(u_x[owner]),
                    "p_owner": float(pressure[owner]),
                    "d_normal": d,
                    "cf_one_point_viscous_proxy": cf_proxy,
                    "iteration": iteration,
                }
            )
    downstream = sorted(
        (a for a in row if a["patch"] == "downstream_wall"), key=lambda a: a["x_over_h"]
    )
    require(len(downstream) >= 4, "too few downstream wall faces")
    if len({a["x_over_h"] for a in downstream}) != len(downstream):
        _fail("downstream wall faces contain a duplicate x/H")
    # Native p has arbitrary gauge; offset Cp from last downstream wall OWNER.
    # This is NOT an exact wall-face pressure nor an experimental U_ref match.
    p_far = downstream[-1]["p_owner"]
    for x in row:
        x["cp_owner_proxy_shifted"] = (x["p_owner"] - p_far) / q
        if not math.isfinite(x["cp_owner_proxy_shifted"]):
            _fail("non-finite wall Cp proxy value")
        x["pressure_reference_x_over_h"] = downstream[-1]["x_over_h"]
    return sorted(row, key=lambda a: a["x_over_h"])


def wls_uv_proxy(xyz, fields, u_ref, neighbours=16):
    """External 2-D WLS gradient of velocity; modeled uv, NOT a native flux."""
    u_ref = _exact_number(u_ref, "u_ref", positive=True)
    neighbours = _exact_int(neighbours, "neighbours", minimum=4, maximum=1024)
    xyz = _float_array(xyz, "cell centers", ndim=2, tail=3)
    if len(xyz) == 0:
        _fail("cell centers must be non-empty")
    u_x = _field_array(fields, "u_x", len(xyz))
    u_y = _field_array(fields, "u_y", len(xyz))
    nu_t = _field_array(fields, "nu_t", len(xyz), nonnegative=True)
    xy = xyz[:, :2]
    tree = cKDTree(xy)
    neighbors = min(neighbours + 1, len(xy))
    uv = np.full(len(xy), np.nan)
    condition = np.full(len(xy), np.nan)
    for i, x in enumerate(xy):
        dist, ids = tree.query(x, k=neighbors)
        dist = np.atleast_1d(dist)
        ids = np.atleast_1d(ids)
        selected = dist > 1e-12
        r = dist[selected]
        ix = ids[selected]
        if len(ix) < 4:
            continue
        delta = xy[ix] - x
        weight = 1.0 / np.maximum(r, 1e-7)
        A = delta * weight[:, None]
        try:
            cond = float(np.linalg.cond(A))
        except np.linalg.LinAlgError as exc:
            raise ValueError(f"WLS condition failed: {exc}") from exc
        condition[i] = cond
        if not math.isfinite(cond) or cond > 1e5:
            continue
        diff_ux = (u_x[ix] - u_x[i]) * weight
        diff_uy = (u_y[ix] - u_y[i]) * weight
        try:
            dx = np.linalg.lstsq(A, diff_ux, rcond=None)[0]
            dy = np.linalg.lstsq(A, diff_uy, rcond=None)[0]
        except np.linalg.LinAlgError as exc:
            raise ValueError(f"WLS solve failed: {exc}") from exc
        value = -nu_t[i] * (dx[1] + dy[0]) / (u_ref * u_ref) * 1000.0
        if math.isfinite(value):
            uv[i] = value
    return uv, condition


def interpolated_profiles(xyz, fields, h, u_ref, samples, uv_proxy):
    h = _exact_number(h, "height", positive=True)
    u_ref = _exact_number(u_ref, "u_ref", positive=True)
    xyz = _float_array(xyz, "cell centers", ndim=2, tail=3)
    if len(xyz) == 0:
        _fail("cell centers must be non-empty")
    u_x = _field_array(fields, "u_x", len(xyz))
    uv_proxy = _float_array(uv_proxy, "uv proxy", ndim=1, allow_nan=True)
    if len(uv_proxy) != len(xyz):
        _fail("uv proxy must have one value per cell")
    if type(samples) is not list or not 1 <= len(samples) <= 10_000:
        _fail("experimental samples must be a non-empty list")
    parsed = []
    seen = set()
    for entry in samples:
        if type(entry) is not dict or set(entry) != set(_EXP_HEADER):
            _fail("experimental sample must have exactly the transcription columns")
        values = tuple(
            _sample_number(entry[key], f"experimental {key}") for key in _EXP_HEADER
        )
        if (values[0], values[1]) in seen:
            _fail("experimental samples contain a duplicate station point")
        seen.add((values[0], values[1]))
        parsed.append(values)
    # Use ONLY downstream cell centers: do not interpolate through the solid step.
    mask = (xyz[:, 0] > 0) & (xyz[:, 1] > 0)
    if int(mask.sum()) < 4:
        _fail("too few downstream cell centers to interpolate profiles")
    coord = xyz[mask, :2] / h
    # Keep genuine convex-hull extrapolation as NaN: no fabricated near-wall layer.
    try:
        u_interp = LinearNDInterpolator(coord, u_x[mask] / u_ref, fill_value=np.nan)
        uv_interp = LinearNDInterpolator(coord, uv_proxy[mask], fill_value=np.nan)
    except (QhullError, ValueError) as exc:
        raise ValueError(f"profile interpolation failed: {exc}") from exc
    rows = []
    for x, y, u, uv in parsed:
        est_u = float(u_interp(np.array([[x, y]]))[0])
        est_uv = float(uv_interp(np.array([[x, y]]))[0])
        rows.append(
            {
                "x_over_h": x,
                "y_over_h": y,
                "exp_u_u_ref": u,
                "cfdx_u_interp": est_u if math.isfinite(est_u) else None,
                "exp_uv_times1000": uv,
                "cfdx_uv_wls_proxy": est_uv if math.isfinite(est_uv) else None,
            }
        )
    return rows


def read_experimental_samples(path):
    """The fixed V76 near-wall transcription, exactly as V76 enforces it."""
    _, handle, _ = _open_regular_file(path, "experimental CSV", _MAX_EXP_BYTES)
    with handle:
        raw = handle.read(_MAX_EXP_BYTES + 1)
    if len(raw) > _MAX_EXP_BYTES:
        _fail(f"experimental CSV exceeds {_MAX_EXP_BYTES} bytes")
    try:
        text = raw.decode("utf-8-sig")
    except UnicodeDecodeError as exc:
        raise ValueError("experimental CSV is not valid UTF-8") from exc
    try:
        rows = list(csv.reader(io.StringIO(text), strict=True))
    except csv.Error as exc:
        raise ValueError(f"experimental CSV is malformed: {exc}") from exc
    if not rows or rows[0] != _EXP_HEADER:
        _fail("experimental CSV header is invalid")
    records = rows[1:]
    expected = len(_EXP_STATIONS) * _EXP_ROWS_PER_STATION
    if len(records) != expected:
        _fail(f"experimental CSV must contain exactly {expected} records")
    samples = []
    for index, row in enumerate(records):
        if len(row) != len(_EXP_HEADER):
            _fail("experimental CSV record must have exactly 4 columns")
        values = [_strict_float_token(value, "experimental value") for value in row]
        station = _EXP_STATIONS[index // _EXP_ROWS_PER_STATION]
        if values[0] != station:
            _fail("experimental CSV stations must be 1, 4, 6, 10 in order")
        if index % _EXP_ROWS_PER_STATION and not values[1] > samples[-1]["_y"]:
            _fail("experimental CSV y/H must strictly increase within a station")
        sample = dict(zip(_EXP_HEADER, row, strict=True))
        sample["_y"] = values[1]
        samples.append(sample)
    for sample in samples:
        del sample["_y"]
    return samples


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
    # Refuse to create/write through any symlinked existing component.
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
    try:
        absolute.mkdir(parents=True, exist_ok=True)
    except OSError as exc:
        raise ValueError(f"output directory is not creatable: {exc}") from exc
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


def _csv_bytes(rows, cols=None):
    if type(rows) is not list or not 1 <= len(rows) <= 1_000_000:
        _fail("CSV rows must be a non-empty list")
    if cols is None:
        if type(rows[0]) is not dict:
            _fail("CSV rows must be dicts")
        cols = list(rows[0])
    if (
        type(cols) is not list
        or not cols
        or any(type(col) is not str or not col for col in cols)
        or len(set(cols)) != len(cols)
    ):
        _fail("CSV columns must be unique non-empty strings")
    clean = []
    for row in rows:
        if type(row) is not dict or set(row) != set(cols):
            _fail("CSV row keys must match the columns exactly")
        values = {}
        for col in cols:
            value = row[col]
            if value is None or type(value) is str:
                if type(value) is str and any(
                    ord(char) < 0x20 or ord(char) == 0x7F for char in value
                ):
                    _fail("CSV string value contains control characters")
                values[col] = value
            elif isinstance(value, (bool, np.bool_)):
                _fail("CSV boolean values are not accepted")
            elif isinstance(value, (int, np.integer)):
                values[col] = int(value)
            elif isinstance(value, (float, np.floating)):
                values[col] = _exact_number(value, f"CSV {col}")
            else:
                _fail(
                    f"CSV value for {col} has unsupported type {type(value).__name__}"
                )
        clean.append(values)
    buffer = io.StringIO(newline="")
    writer = csv.DictWriter(buffer, fieldnames=cols)
    writer.writeheader()
    writer.writerows(clean)
    return buffer.getvalue().encode("utf-8")


def write_csv(path, rows, cols=None):
    if type(path) not in (str, type(Path())):
        _fail("CSV output path must be str or Path")
    _atomic_write(Path(path), _csv_bytes(rows, cols))


def _validate_wall_rows(wall):
    if type(wall) is not list or not wall:
        _fail("wall rows must be a non-empty list")
    downstream = []
    for row in wall:
        if type(row) is not dict:
            _fail("wall rows must be dicts")
        if row.get("patch") not in ("upstream_wall", "downstream_wall"):
            _fail("wall row patch is invalid")
        x = _exact_number(row.get("x_over_h"), "wall x_over_h")
        cp = _exact_number(
            row.get("cp_owner_proxy_shifted"), "wall cp_owner_proxy_shifted"
        )
        if row["patch"] == "downstream_wall":
            downstream.append((x, cp))
    if not downstream:
        _fail("wall rows contain no downstream faces")
    if len({x for x, _ in downstream}) != len(downstream):
        _fail("downstream wall rows contain a duplicate x/H")
    return downstream


def _validate_profile_rows(profile):
    if type(profile) is not list:
        _fail("profile rows must be a list")
    rows = []
    for row in profile:
        if type(row) is not dict:
            _fail("profile rows must be dicts")
        clean = {
            "x_over_h": _exact_number(row.get("x_over_h"), "profile x_over_h"),
            "y_over_h": _exact_number(row.get("y_over_h"), "profile y_over_h"),
            "exp_u_u_ref": _exact_number(row.get("exp_u_u_ref"), "profile exp_u"),
            "exp_uv_times1000": _exact_number(
                row.get("exp_uv_times1000"), "profile exp_uv"
            ),
        }
        for key in ("cfdx_u_interp", "cfdx_uv_wls_proxy"):
            value = row.get(key)
            clean[key] = (
                None if value is None else _exact_number(value, f"profile {key}")
            )
        rows.append(clean)
    return rows


def compare_metrics(wall, profile):
    downstream = _validate_wall_rows(wall)
    profile = _validate_profile_rows(profile)
    cp_x = np.array([x for x, _ in downstream])
    cp = np.array([value for _, value in downstream])
    mask = (cp_x >= CP_EXP_BOTTOM[0, 0]) & (cp_x <= CP_EXP_BOTTOM[-1, 0])
    cp_rmse = (
        float(
            np.sqrt(
                np.mean(
                    (
                        cp[mask]
                        - np.interp(
                            cp_x[mask], CP_EXP_BOTTOM[:, 0], CP_EXP_BOTTOM[:, 1]
                        )
                    )
                    ** 2
                )
            )
        )
        if mask.sum()
        else None
    )
    if cp_rmse is not None and not math.isfinite(cp_rmse):
        _fail("non-finite Cp metric")
    result = {
        "cp_owner_proxy_rmse_vs_exp_on_CFDX_wall_face_x": cp_rmse,
        "cp_faces_evaluated": int(mask.sum()),
    }
    for station in (1, 4, 6, 10):
        points = [
            r
            for r in profile
            if r["x_over_h"] == station and r["cfdx_u_interp"] is not None
        ]
        rmse = (
            float(
                np.sqrt(
                    np.mean(
                        [(r["cfdx_u_interp"] - r["exp_u_u_ref"]) ** 2 for r in points]
                    )
                )
            )
            if points
            else None
        )
        if rmse is not None and not math.isfinite(rmse):
            _fail("non-finite profile metric")
        result[f"u_station_{station}"] = {
            "experimental_stations_interpolable": len(points),
            "rmse_u_u_ref": rmse,
        }
    return result


def _figure_bytes(fig):
    buffer = io.BytesIO()
    try:
        fig.savefig(buffer, dpi=180, format="png")
    finally:
        plt.close(fig)
    return buffer.getvalue()


def _case_label(ncell):
    return "BFS152" if ncell == 152 else f"{ncell}-cell"


def _render_plots(mesh, grid, xyz, fields, wall, profile, iteration, mid_native=None):
    """Render every figure in memory; a failure writes nothing."""
    iteration = _exact_int(iteration, "iteration", minimum=0, maximum=_MAX_ITERATION)
    arrays = _mesh_arrays(mesh, need_scalars=True)
    xyz = _float_array(xyz, "cell centers", ndim=2, tail=3)
    if len(xyz) != arrays["ncell"]:
        _fail("cell centers must have one row per cell")
    clean_fields = {
        name: _field_array(fields, name, arrays["ncell"]) for name in _NATIVE_FIELDS
    }
    _field_array(clean_fields, "nu_t", arrays["ncell"], nonnegative=True)
    _field_array(clean_fields, "wall_distance", arrays["ncell"], nonnegative=True)
    downstream = _validate_wall_rows(wall)
    profile = _validate_profile_rows(profile)
    if not profile:
        _fail("profile rows must be non-empty to plot")
    for station in (4, 6, 10):
        if not any(r["x_over_h"] == station for r in profile):
            _fail(f"profile rows contain no station x/H={station}")
    cf_values = {}
    for row in wall:
        if row["patch"] == "downstream_wall":
            cf_values[row["x_over_h"]] = _exact_number(
                row.get("cf_one_point_viscous_proxy"), "wall Cf proxy"
            )
    if grid is None or grid.GetNumberOfCells() != arrays["ncell"]:
        _fail("VTU/HDF5 cell count differs")
    mid = None
    if mid_native is not None:
        if type(mid_native) is not tuple or len(mid_native) != 3:
            _fail("mid native state must be an (iteration, centers, fields) tuple")
        it_mid = _exact_int(
            mid_native[0], "mid iteration", minimum=0, maximum=_MAX_ITERATION
        )
        xyz_mid = _float_array(mid_native[1], "mid cell centers", ndim=2, tail=3)
        if xyz_mid.shape != xyz.shape or not np.allclose(
            xyz_mid, xyz, rtol=0, atol=1e-12
        ):
            _fail("inconsistent mesh between native VTUs")
        mid = (
            it_mid,
            _field_array(mid_native[2], "u_x", arrays["ncell"]),
            _field_array(mid_native[2], "p", arrays["ncell"]),
        )
    height, u_ref = arrays["height"], arrays["u_ref"]
    # Native cell map preserving polygons, not a smoothed/digitized contour.
    from matplotlib.collections import PolyCollection

    polys = []
    val = []
    for i in range(grid.GetNumberOfCells()):
        cell = grid.GetCell(i)
        vertices = np.array(
            [
                grid.GetPoint(cell.GetPointId(j))
                for j in range(cell.GetNumberOfPoints())
            ],
            dtype=float,
        )
        if not np.isfinite(vertices).all():
            _fail("VTU cell vertices are non-finite")
        lower = vertices[np.abs(vertices[:, 2] - vertices[:, 2].min()) < 1e-9][:, :2]
        if len(lower) < 3:
            _fail("VTU cell has no lower face to plot; refusing to drop it silently")
        center = lower.mean(axis=0)
        order = np.argsort(np.arctan2(lower[:, 1] - center[1], lower[:, 0] - center[0]))
        polys.append(lower[order] / height)
        val.append(clean_fields["u_x"][i] / u_ref)
    outputs = []
    fig, ax = plt.subplots(figsize=(12, 4.7))
    obj = PolyCollection(
        polys, array=np.array(val), edgecolors="gray", linewidths=0.15, cmap="coolwarm"
    )
    ax.add_collection(obj)
    fig.colorbar(obj, ax=ax, label="U_x / U_in (CFDX natif)")
    ax.autoscale_view()
    ax.set(
        xlabel="x/H",
        ylabel="y/H",
        title=(
            f"CFDX {_case_label(arrays['ncell'])}, iteration acceptee {iteration}"
            " — vraie carte VTU, non converge"
        ),
    )
    ax.set_aspect("equal", adjustable="box")
    fig.tight_layout()
    outputs.append(("01_cfdx_vtu_ux_map.png", _figure_bytes(fig)))
    px = np.array([x for x, _ in sorted(downstream)])
    pcp = np.array([cp for _, cp in sorted(downstream)])
    fig, ax = plt.subplots(figsize=(11, 5.2))
    ax.plot(
        CP_EXP_BOTTOM[:, 0],
        CP_EXP_BOTTOM[:, 1],
        "o",
        ms=4,
        label="Exp. Driver–Seegmiller",
    )
    ax.plot(CP_NASA[:, 0], CP_NASA[:, 1], "-", label="NASA CFL3D SSTm")
    ax.plot(
        px,
        pcp,
        "s--",
        label=f"CFDX iter {iteration}: Cp des cellules proches paroi, non converge",
    )
    ax.set(
        xlabel="x/H",
        ylabel="Cp (reference aval approx.)",
        xlim=(-1, 32),
        title="Cp — CFDX reel vs NASA / experience (comparaison DIAGNOSTIQUE seulement)",
    )
    ax.grid(alpha=0.25)
    ax.legend(fontsize=8)
    fig.tight_layout()
    outputs.append(("02_cfdx_cp_owner_vs_nasa.png", _figure_bytes(fig)))
    fig, ax = plt.subplots(figsize=(11, 5.2))
    ax.errorbar(
        CF_EXP[:, 0],
        CF_EXP[:, 1] * 1000,
        yerr=CF_EXP[:, 2] * 1000,
        fmt="o",
        capsize=2,
        ms=3,
        label="Exp. Driver–Seegmiller",
    )
    ax.plot(CF_NASA[:, 0], CF_NASA[:, 1] * 1000, "-", label="NASA CFL3D SSTm")
    ax.plot(
        px,
        np.array([cf_values[x] for x in px]) * 1000,
        "s--",
        label="CFDX: proxy mu*U_owner/d (PAS Cf natif)",
    )
    ax.axhline(0, linewidth=0.7, color="gray")
    ax.set(
        xlim=(-1, 32),
        xlabel="x/H",
        ylabel="1000 × Cf",
        title="Diagnostic de cisaillement estimé — CFDX non converge, non qualifiable",
    )
    ax.grid(alpha=0.2)
    ax.legend(fontsize=8)
    fig.tight_layout()
    outputs.append(("03_cfdx_cf_one_point_proxy_vs_nasa.png", _figure_bytes(fig)))
    fig, axes = plt.subplots(1, 3, figsize=(14, 5), sharey=True)
    for ax, station in zip(axes, (4, 6, 10), strict=True):
        rows = [x for x in profile if x["x_over_h"] == station]
        e = np.array([[r["exp_u_u_ref"], r["y_over_h"]] for r in rows])
        code = np.array(
            [
                [r["cfdx_u_interp"], r["y_over_h"]]
                for r in rows
                if r["cfdx_u_interp"] is not None
            ]
        )
        ax.plot(e[:, 0], e[:, 1], "o", label="Experience", ms=4)
        if len(code):
            ax.plot(code[:, 0], code[:, 1], "-s", ms=3, label=f"CFDX iter {iteration}")
        ax.axvline(0, color="gray", lw=0.7)
        ax.set(xlabel="U_x/U_in", title=f"x/H={station}", ylim=(0, 1.3))
        ax.grid(alpha=0.2)
    axes[0].set_ylabel("y/H")
    axes[-1].legend(fontsize=8)
    fig.suptitle(
        "CFDX vrai champ U vs vitesse experimentee — non convergé, entree differente"
    )
    fig.tight_layout()
    outputs.append(("04_cfdx_u_profiles_vs_experiment.png", _figure_bytes(fig)))
    fig, axes = plt.subplots(1, 3, figsize=(14, 5), sharey=True)
    for ax, station in zip(axes, (4, 6, 10), strict=True):
        rows = [x for x in profile if x["x_over_h"] == station]
        e = np.array([[r["exp_uv_times1000"], r["y_over_h"]] for r in rows])
        code = np.array(
            [
                [r["cfdx_uv_wls_proxy"], r["y_over_h"]]
                for r in rows
                if r["cfdx_uv_wls_proxy"] is not None
            ]
        )
        ax.plot(e[:, 0], e[:, 1], "o", label="Experience", ms=4)
        if len(code):
            ax.plot(
                code[:, 0],
                code[:, 1],
                "-s",
                ms=3,
                label="CFDX, -nut*Sxy via WLS externe",
            )
        ax.axvline(0, color="gray", lw=0.7)
        ax.set(xlabel="1000 × u'v'/Uref²", title=f"x/H={station}", ylim=(0, 1.3))
        ax.grid(alpha=0.2)
    axes[0].set_ylabel("y/H")
    axes[-1].legend(fontsize=8)
    fig.suptitle(
        "CFDX eddy-viscosity stress proxy vs turbulence mesuree — non qualifie"
    )
    fig.tight_layout()
    outputs.append(("05_cfdx_uv_wls_proxy_vs_experiment.png", _figure_bytes(fig)))
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.6))
    n = clean_fields["nu_t"] / (arrays["mu"] / arrays["rho"])
    axes[0].scatter(xyz[:, 0] / height, n, s=12)
    axes[0].set(
        yscale="log",
        xlabel="x/H",
        ylabel="nu_t/nu",
        title="CFDX natif : viscosite turbulente",
    )
    axes[0].grid(alpha=0.2)
    axes[1].scatter(xyz[:, 0] / height, clean_fields["wall_distance"] / height, s=12)
    axes[1].set(xlabel="x/H", ylabel="d_paroi/H", title="CFDX natif : distance paroi")
    axes[1].grid(alpha=0.2)
    fig.tight_layout()
    outputs.append(("06_cfdx_nut_and_wall_distance.png", _figure_bytes(fig)))
    if mid is not None:
        it_mid, u_mid, p_mid = mid
        fig, ax = plt.subplots(figsize=(11, 4.5))
        ax.plot(
            np.arange(len(xyz)),
            clean_fields["u_x"] - u_mid,
            label="Delta U_x (m/s)",
        )
        ax.plot(np.arange(len(xyz)), clean_fields["p"] - p_mid, label="Delta p (Pa)")
        ax.set(
            xlabel="cell ID",
            ylabel="ecart brut (unites differentes)",
            title=f"Changement natif d etat CFDX iter {it_mid} vers {iteration} : PAS convergence",
        )
        ax.grid(alpha=0.2)
        ax.legend()
        fig.tight_layout()
        outputs.append(("07_cfdx_field_change_accepted.png", _figure_bytes(fig)))
    return outputs


def plots(out, mesh, grid, xyz, fields, wall, profile, iteration, mid_native=None):
    if type(out) not in (str, type(Path())):
        _fail("output directory path must be str or Path")
    outputs = _render_plots(
        mesh, grid, xyz, fields, wall, profile, iteration, mid_native
    )
    target_dir = _prepare_output_dir(Path(out))
    for name, _ in outputs:
        _precheck_output(target_dir / name, ())
    for name, payload in outputs:
        _atomic_write(target_dir / name, payload)
    return [name for name, _ in outputs]


class _CliError(Exception):
    pass


class _Parser(argparse.ArgumentParser):
    def error(self, message):
        raise _CliError(message)


_OPTIONS = (
    "--case-h5",
    "--vtu-dir",
    "--exp-nearwall-csv",
    "--output-dir",
    "--allow-nonconverged-diagnostic",
)


def main(argv=None):
    parser = _Parser(description=__doc__, allow_abbrev=False)
    parser.add_argument("--case-h5", required=True, type=Path)
    parser.add_argument("--vtu-dir", required=True, type=Path)
    parser.add_argument("--exp-nearwall-csv", required=True, type=Path)
    parser.add_argument("--output-dir", required=True, type=Path)
    parser.add_argument("--allow-nonconverged-diagnostic", action="store_true")
    try:
        raw_argv = list(sys.argv[1:] if argv is None else argv)
        if any(type(arg) is not str for arg in raw_argv):
            raise _CliError("command-line arguments must be strings")
        for option in _OPTIONS:
            occurrences = sum(
                1 for arg in raw_argv if arg == option or arg.startswith(option + "=")
            )
            if occurrences > 1:
                raise _CliError(f"duplicate option {option}")
        args = parser.parse_args(raw_argv)
        require(
            bool(args.allow_nonconverged_diagnostic),
            "unconverged diagnostic requires explicit --allow-nonconverged-diagnostic",
        )
        vtu = _scan_vtu_dir(args.vtu_dir)
        require(bool(vtu), "No native accepted VTU output")
        mesh = get_mesh_and_case(args.case_h5)
        comparability = validate_one(read_case(args.case_h5))
        if (
            comparability["n_cells"] != mesh["ncell"]
            or abs(comparability["h_m"] - mesh["height"]) > 1e-6
            or comparability["rho"] != mesh["rho"]
            or comparability["mu"] != mesh["mu"]
            or comparability["u_in"] != mesh["u_ref"]
        ):
            _fail("case file changed between mesh and comparability reads")
        iteration, path = vtu[-1]
        grid, xyz, fields = read_native_vtu(path, mesh)
        wall = wall_faces(mesh, xyz, fields, iteration)
        uv, cond = wls_uv_proxy(xyz, fields, mesh["u_ref"])
        samples = read_experimental_samples(args.exp_nearwall_csv)
        profiles = interpolated_profiles(
            xyz, fields, mesh["height"], mesh["u_ref"], samples, uv
        )
        other = None
        if len(vtu) > 1:
            idx, path0 = vtu[max(0, len(vtu) // 2 - 1)]
            _, x0, f0 = read_native_vtu(path0, mesh)
            other = (idx, x0, f0)
        figures = _render_plots(
            mesh, grid, xyz, fields, wall, profiles, iteration, other
        )
        finite_cond = cond[np.isfinite(cond)]
        geometry_matches = bool(
            comparability["geometry_checks"]["pass_reference_domain"]
        )
        ncell = mesh["ncell"]
        code = {
            "source": "CFDX actual accepted VTU + native HDF5 case",
            "native_output_file": str(path),
            "iteration": iteration,
            "reference_geometry_status": comparability["geometry_status"],
            "benchmark_geometry_matches": geometry_matches,
            "reference_comparability_gate": comparability["geometry_checks"],
            "model_status": (
                f"{_case_label(ncell)} pilot (NOT converged; no physical qualification)"
                if ncell == 152
                else f"{ncell}-cell case (NOT converged; no physical qualification)"
            ),
            "normalized_ref": (
                f"CFDX inlet U={mesh['u_ref']!r} m/s; NASA Uref near x/H=-4; "
                + (
                    "geometry matches the reference domain, BCs and convergence "
                    "remain unverified"
                    if geometry_matches
                    else "geometry and BCs incompatible"
                )
            ),
            "model": "CFDX legacy wall-resolved SST on insufficient mesh (no OpenFOAM triplet)",
            "fields_native": list(_NATIVE_FIELDS),
            "cell_centers": (
                "original HDF5 hex connectivity vertex average "
                + (
                    "(exact for axis-aligned BFS152)"
                    if ncell == 152
                    else "(exact for axis-aligned hexahedra)"
                )
            ),
            "vtkCellCenters_used": False,
            "fields_estimated": [
                "wall owner Cp shifted at last downstream face",
                "viscous one-point Cf using owner Ux and normal distance",
                "modeled uv = -nu_t Sxy with external WLS gradients",
            ],
            "unsupported": [
                "native wall traction Cf",
                "validated pressure-face Cp",
                "native Reynolds uv stress",
                "qualified x_re/H",
            ],
            "height_m": mesh["height"],
            "rho": mesh["rho"],
            "mu": mesh["mu"],
            "inlet_speed_m_s": mesh["u_ref"],
            "mesh_cells": ncell,
            "wall_faces_downstream": len(mesh["patch"]["downstream_wall"]),
            "pressure_zero_shift_x_over_h": wall[-1]["pressure_reference_x_over_h"],
            "model_uv_wls_valid_cells": int(np.isfinite(uv).sum()),
            "model_uv_wls_max_condition": (
                float(finite_cond.max()) if len(finite_cond) else None
            ),
            "metrics_diagnostic_only": compare_metrics(wall, profiles),
            "figures": [name for name, _ in figures],
            "physical_validation_authorized": False,
            "absolute_comparison_warning": (
                "NOT VALIDATION: geometry matches the reference domain but the "
                f"state is nonconverged on {ncell} cells; previous "
                "vtkCellCenters positions incorrect."
                if geometry_matches
                else "NOT VALIDATION: wrong 7H/8H channel geometry vs 8H/9H "
                f"experiment, {ncell} cells, nonconverged; previous "
                "vtkCellCenters positions incorrect."
            ),
        }
        metrics_text = json.dumps(code, indent=2, allow_nan=False)
        outputs = [
            ("cfdx_wall_approximation.csv", _csv_bytes(wall)),
            ("cfdx_profiles_comparable_points.csv", _csv_bytes(profiles)),
            *figures,
            ("metrics_native_cfdx_v77.json", metrics_text.encode("utf-8")),
        ]
        forbidden = {
            identity
            for identity in (
                [_input_identity(args.case_h5), _input_identity(args.exp_nearwall_csv)]
                + [_input_identity(vtu_path) for _, vtu_path in vtu]
            )
            if identity is not None
        }
        out = _prepare_output_dir(args.output_dir)
        # Pre-check every target before writing any of them.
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
    print(metrics_text)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
