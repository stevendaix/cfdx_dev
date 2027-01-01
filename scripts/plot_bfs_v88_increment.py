"""Render gauge-invariant and per-cell step changes from CFDX VTU snapshots.

No vtkCellCenters: polyhedral coordinates are computed from the HDF5 mesh
vertices, matching the geometry's cell indexing.  V87 can be supplied as a
baseline and V88 as a trial.  This tool has no solver log, so it cannot
certify that a state was committed or converged; it only accepts
producer-shaped snapshots and labels every map NOT CONVERGED.

Producer forms enforced exactly (no silent coercion):
- case HDF5 (``case_hdf5_io.cpp``): ``points`` float64 (n, 3), uint64
  cell/face offset+id datasets for 20540 cells, and a ``case_setup_json``
  string attribute whose inlet velocity and material density define the
  velocity/pressure scales (never hard-coded values);
- VTU snapshots ``result_<iteration>.vtu`` as written by the production
  solver callback and ``VtuWriter``: ascii Float64 SST cell fields,
  FieldData ``iteration`` matching the file name, points and the Cells
  topology (connectivity/offsets/types/faces/faceoffsets) matching the
  case mesh cell by cell.  With the V85 flag enabled in both the V87 and
  V88 cases, the callback only writes iterations 1..10, then every tenth
  iteration, plus the final iteration; a series must be exactly such a
  snapshot prefix, and increments are only formed between consecutive
  exported iterations (never across a sparse gap).

Inputs are snapshotted once (bounded, regular non-symlink files only).
Figures and metrics are rendered fully in memory, then published
atomically per file, refusing symlink outputs and any alias of an input.
Heavy dependencies (h5py, numpy, matplotlib) are imported lazily; VTK is
not required.
"""

from __future__ import annotations

import argparse
import hashlib
import io
import itertools
import json
import math
import os
import re
import stat
import sys
import tempfile
import xml.etree.ElementTree as ET
from pathlib import Path

H = 0.0127
EXPECTED_CELLS = 20540
_REQUIRED_FIELDS = ("u_x", "u_y", "u_z", "p", "k", "omega")
# Exact CellData set written for an SST state by the production callback.
_PRODUCER_FIELDS = frozenset(
    (*_REQUIRED_FIELDS, "nu_t", "wall_distance", "sst_strain_rate")
)
_MAX_CASE_BYTES = 1024 * 1024 * 1024
_MAX_VTU_BYTES = 512 * 1024 * 1024
_MAX_SETUP_JSON_CHARS = 1_000_000
_MAX_DATASET_ELEMENTS = 200_000_000
_LABEL_RE = re.compile(r"[A-Za-z0-9][A-Za-z0-9_-]*\Z")
_INT = r"(?:0|[1-9][0-9]*)"
# Default C++ stream formatting of a double: no leading '+', no underscores,
# no bare '.'; inf/nan spellings are matched so they can be rejected as
# nonfinite rather than silently accepted.
_DOUBLE = r"-?(?:(?:0|[1-9][0-9]*)(?:\.[0-9]+)?(?:[eE][+-]?[0-9]+)?|inf|nan)"
_DOUBLE_RE = re.compile(rf"^{_DOUBLE}$")
_RESULT_RE = re.compile(rf"^result_({_INT})\.vtu$")


def _fail(message):
    raise ValueError(message)


def _h5py():
    try:
        import h5py
    except ImportError as exc:
        raise RuntimeError("h5py is required for CFDX HDF5 cases") from exc
    return h5py


def _numpy():
    try:
        import numpy
    except ImportError as exc:
        raise RuntimeError("numpy is required for the V88 increment plot") from exc
    return numpy


def _as_path(value, label):
    if not isinstance(value, (str, os.PathLike)) or not str(value):
        _fail(f"{label} must be a non-empty path")
    return Path(value)


def _snapshot(path, label, max_bytes):
    """Read *path* once: bounded regular file, never a symlink/FIFO/device."""
    path = _as_path(path, label)
    try:
        before = path.lstat()
    except OSError as exc:
        raise OSError(f"cannot inspect {label}: {path}") from exc
    if stat.S_ISLNK(before.st_mode) or not stat.S_ISREG(before.st_mode):
        _fail(f"{label} must be a regular file, not a symlink: {path}")
    if before.st_size > max_bytes:
        _fail(f"{label} exceeds the {max_bytes}-byte bound: {path}")
    flags = os.O_RDONLY | getattr(os, "O_NOFOLLOW", 0) | getattr(os, "O_NONBLOCK", 0)
    fd = os.open(path, flags)
    try:
        opened = os.fstat(fd)
        if (opened.st_dev, opened.st_ino) != (before.st_dev, before.st_ino) or not (
            stat.S_ISREG(opened.st_mode)
        ):
            _fail(f"{label} changed while opening it: {path}")
        chunks = []
        total = 0
        while True:
            chunk = os.read(fd, 1024 * 1024)
            if not chunk:
                break
            total += len(chunk)
            if total > max_bytes:
                _fail(f"{label} exceeds the {max_bytes}-byte bound: {path}")
            chunks.append(chunk)
        after = os.fstat(fd)
    finally:
        os.close(fd)
    data = b"".join(chunks)
    if len(data) != before.st_size or after.st_size != before.st_size:
        _fail(f"{label} changed while reading it: {path}")
    return data, hashlib.sha256(data).hexdigest()


def _strict_json(text):
    # Native case_write_attr_str writes a fixed-length H5T_C_S1 scalar.
    # h5py returns bytes (including numpy.bytes_); the generator uses str.
    if isinstance(text, bytes):
        if len(text) > _MAX_SETUP_JSON_CHARS:
            _fail("case_setup_json must be a bounded JSON string")
        try:
            text = text.decode("utf-8", errors="strict")
        except UnicodeDecodeError as exc:
            raise ValueError("case_setup_json is not valid UTF-8") from exc
    if type(text) is not str or len(text) > _MAX_SETUP_JSON_CHARS:
        _fail("case_setup_json must be a bounded JSON string")

    def no_duplicates(pairs):
        result = {}
        for key, value in pairs:
            if key in result:
                _fail(f"duplicate case_setup_json key: {key}")
            result[key] = value
        return result

    def finite_float(token):
        value = float(token)
        if not math.isfinite(value):
            _fail("nonfinite case_setup_json number")
        return value

    def bounded_int(token):
        if len(token.lstrip("-")) > 30:
            _fail("case_setup_json integer out of bounds")
        return int(token)

    try:
        return json.loads(
            text,
            object_pairs_hook=no_duplicates,
            parse_float=finite_float,
            parse_int=bounded_int,
            parse_constant=lambda token: _fail(
                f"nonfinite case_setup_json constant: {token}"
            ),
        )
    except ValueError:
        raise
    except Exception as exc:
        raise ValueError("case_setup_json is not valid JSON") from exc


def _physical_data(setup):
    """(rho, inlet speed, q, max_iterations or None) from case_setup_json."""
    if not isinstance(setup, dict):
        _fail("case_setup_json must be a JSON object")
    boundaries = setup.get("boundary_conditions")
    if not isinstance(boundaries, list) or any(
        not isinstance(bc, dict) for bc in boundaries
    ):
        _fail("case_setup_json carries no boundary_conditions list")
    inlets = [bc for bc in boundaries if bc.get("patch_name") == "inlet"]
    if len(inlets) != 1 or inlets[0].get("type") != "inlet":
        _fail("A unique fixed-velocity inlet must be present")
    velocity = inlets[0].get("velocity_vector")
    if (
        not isinstance(velocity, list)
        or len(velocity) != 3
        or any(type(component) not in (int, float) for component in velocity)
        or not all(math.isfinite(float(component)) for component in velocity)
    ):
        _fail("inlet velocity_vector must be three finite JSON numbers")
    materials = setup.get("materials")
    if (
        not isinstance(materials, list)
        or len(materials) != 1
        or not isinstance(materials[0], dict)
    ):
        _fail("case_setup_json must carry exactly one material")
    density = materials[0].get("density")
    if type(density) not in (int, float) or not math.isfinite(float(density)):
        _fail("material density must be a finite JSON number")
    rho = float(density)
    speed = math.hypot(*(float(component) for component in velocity))
    q = 0.5 * rho * speed * speed
    if rho <= 0 or not math.isfinite(speed) or speed <= 0:
        _fail("nonfinite physical inlet velocity or density")
    if not math.isfinite(q) or q <= 0:
        _fail("inlet dynamic pressure is not finite and positive")
    max_iterations = None
    numerics = setup.get("numerics")
    if isinstance(numerics, dict) and "max_iterations" in numerics:
        value = numerics["max_iterations"]
        if type(value) is not int or value <= 0:
            _fail("numerics.max_iterations must be a positive integer")
        max_iterations = value
    return rho, speed, q, max_iterations


def _dataset(handle, name, kind, itemsize):
    h5py = _h5py()
    link = handle.get(name, getlink=True)
    if not isinstance(link, h5py.HardLink):
        _fail(f"case {name} is missing or not a hard-linked dataset")
    dataset = handle[name]
    if not isinstance(dataset, h5py.Dataset):
        _fail(f"case {name} is not a dataset")
    if dataset.dtype.kind != kind or dataset.dtype.itemsize != itemsize:
        _fail(f"case {name} has the wrong dtype: {dataset.dtype}")
    elements = 1
    for dim in dataset.shape:
        elements *= dim
    if elements > _MAX_DATASET_ELEMENTS:
        _fail(f"case {name} dataset is unreasonably large")
    return dataset


def _topology(handle, np):
    """Validated mesh: points, centres and the exact VTU Cells arrays."""
    points_ds = _dataset(handle, "points", "f", 8)
    if len(points_ds.shape) != 2 or points_ds.shape[1] != 3 or points_ds.shape[0] < 4:
        _fail("case points must have shape (n_points, 3)")
    arrays = {}
    for name in ("cell_offsets", "cell_faces", "face_offsets", "face_vertices"):
        dataset = _dataset(handle, name, "u", 8)
        if len(dataset.shape) != 1:
            _fail(f"case {name} must be one-dimensional")
        arrays[name] = dataset[...]
    points = points_ds[...]
    if not np.isfinite(points).all():
        _fail("nonfinite mesh point")
    cell_offsets = arrays["cell_offsets"]
    cell_faces = arrays["cell_faces"]
    face_offsets = arrays["face_offsets"]
    face_vertices = arrays["face_vertices"]
    if len(cell_offsets) != EXPECTED_CELLS + 1:
        _fail("Requires real BFS20540 mesh (20540 cells)")
    n_faces = len(face_offsets) - 1
    if n_faces <= 0:
        _fail("case carries no faces")

    def check_offsets(offsets, total, label):
        if int(offsets[0]) != 0 or int(offsets[-1]) != total:
            _fail(f"case {label} offsets do not span their id array")
        if bool((offsets[1:] < offsets[:-1]).any()):
            _fail(f"case {label} offsets are not monotone")

    check_offsets(cell_offsets, len(cell_faces), "cell")
    check_offsets(face_offsets, len(face_vertices), "face")
    if len(cell_faces) and int(cell_faces.max()) >= n_faces:
        _fail("case cell_faces reference a missing face")
    if len(face_vertices) and int(face_vertices.max()) >= len(points):
        _fail("case face_vertices reference a missing point")
    if bool(((face_offsets[1:] - face_offsets[:-1]) < 3).any()):
        _fail("case face has fewer than three vertices")

    centres = np.empty((EXPECTED_CELLS, 3), dtype=np.float64)
    connectivity, conn_offsets, faces, face_offsets_vtu = [], [], [], []
    for cell in range(EXPECTED_CELLS):
        face_ids = [
            int(f) for f in cell_faces[cell_offsets[cell] : cell_offsets[cell + 1]]
        ]
        if len(face_ids) < 4 or len(set(face_ids)) != len(face_ids):
            _fail("case cell must have at least four distinct faces")
        seen, encoded = [], [len(face_ids)]
        for face in face_ids:
            verts = [
                int(v)
                for v in face_vertices[face_offsets[face] : face_offsets[face + 1]]
            ]
            if len(set(verts)) != len(verts):
                _fail("case face has a duplicated vertex")
            encoded.append(len(verts))
            encoded.extend(verts)
            for vertex in verts:
                if vertex not in seen:
                    seen.append(vertex)
        if len(seen) < 4:
            _fail("case cell has fewer than four distinct vertices")
        centres[cell] = points[seen].mean(axis=0)
        connectivity.extend(seen)
        conn_offsets.append(len(connectivity))
        faces.extend(encoded)
        face_offsets_vtu.append(len(faces))
    if not np.isfinite(centres).all():
        _fail("nonfinite cell centre")
    cells = {
        "connectivity": np.array(connectivity, dtype=np.int64),
        "offsets": np.array(conn_offsets, dtype=np.int64),
        "types": np.full(EXPECTED_CELLS, 42, dtype=np.int64),
        "faces": np.array(faces, dtype=np.int64),
        "faceoffsets": np.array(face_offsets_vtu, dtype=np.int64),
    }
    return points, centres, cells


def _read_case(data, require_setup=True):
    h5py = _h5py()
    np = _numpy()
    try:
        handle = h5py.File(io.BytesIO(data), "r")
    except Exception as exc:
        raise ValueError("case is not a readable HDF5 file") from exc
    with handle:
        physical = None
        if require_setup:
            if "case_setup_json" not in handle.attrs:
                _fail("case is missing case_setup_json")
            physical = _physical_data(_strict_json(handle.attrs["case_setup_json"]))
        points, centres, cells = _topology(handle, np)
    return {
        "points": points,
        "centres": centres,
        "cells": cells,
        "physical": physical,
    }


def centers(path):
    """Validated BFS20540 cell centres from the HDF5 mesh vertices."""
    data, _sha = _snapshot(path, "HDF5 input", _MAX_CASE_BYTES)
    return _read_case(data, require_setup=False)["centres"]


def _canonical_int_attr(element, name, label):
    raw = element.get(name)
    if raw is None or re.fullmatch(_INT, raw) is None:
        _fail(f"VTU {label} must be a canonical nonnegative integer")
    return int(raw)


def _ascii_floats(element, label, count, np, components="1"):
    if element.get("type") != "Float64" or element.get("format") != "ascii":
        _fail(f"VTU {label} must be an ascii Float64 DataArray")
    if element.get("NumberOfComponents") not in (None, components):
        _fail(f"VTU {label} must have {components} component(s)")
    tokens = (element.text or "").split()
    if len(tokens) != count or any(_DOUBLE_RE.match(t) is None for t in tokens):
        _fail(f"VTU {label} must carry exactly {count} numeric values")
    values = np.array([float(t) for t in tokens], dtype=np.float64)
    if not np.isfinite(values).all():
        _fail(f"VTU {label} carries a nonfinite value")
    return values


def _ascii_ints(element, label, np):
    if element.get("format") != "ascii":
        _fail(f"VTU {label} must be an ascii DataArray")
    tokens = (element.text or "").split()
    values = []
    for token in tokens:
        if (
            not token.isascii()
            or not token.isdigit()
            or (len(token) > 1 and token[0] == "0")
        ):
            _fail(f"VTU {label} must carry canonical nonnegative integers")
        try:
            values.append(int(token))
        except ValueError:
            _fail(f"VTU {label} integer out of bounds")
    return np.array(values, dtype=np.int64)


def _parse_vtu(data, expected_iteration=None, case=None):
    np = _numpy()
    if b"<!DOCTYPE" in data or b"<!ENTITY" in data:
        _fail("VTU must not carry a DOCTYPE or ENTITY declaration")
    try:
        root = ET.fromstring(data)
    except ET.ParseError as exc:
        raise ValueError("VTU is not well-formed XML") from exc
    if root.tag != "VTKFile" or root.get("type") != "UnstructuredGrid":
        _fail("VTU root must be a VTKFile UnstructuredGrid")
    grids = root.findall("UnstructuredGrid")
    pieces = grids[0].findall("Piece") if len(grids) == 1 else []
    if len(pieces) != 1:
        _fail("VTU must carry exactly one Piece")
    piece = pieces[0]
    if _canonical_int_attr(piece, "NumberOfCells", "NumberOfCells") != EXPECTED_CELLS:
        _fail("Wrong VTU cell count")
    n_points = _canonical_int_attr(piece, "NumberOfPoints", "NumberOfPoints")
    if n_points <= 0:
        _fail("VTU carries no points")
    if case is not None and n_points != len(case["points"]):
        _fail("VTU point count/mesh mismatch")

    field_data = grids[0].findall("FieldData")
    meta = {}
    if len(field_data) == 1:
        for array in field_data[0].findall("DataArray"):
            name = array.get("Name")
            if not name or name in meta:
                _fail("VTU FieldData array names must be present and unique")
            meta[name] = array
    if set(meta) != {"physical_time", "iteration"}:
        _fail("VTU FieldData must carry exactly physical_time and iteration")
    _ascii_floats(meta["physical_time"], "physical_time", 1, np)
    iteration_el = meta["iteration"]
    if (
        iteration_el.get("type") != "UInt64"
        or iteration_el.get("format") != "ascii"
        or iteration_el.get("NumberOfTuples") != "1"
    ):
        _fail("VTU FieldData iteration has the wrong form")
    tokens = (iteration_el.text or "").split()
    if len(tokens) != 1 or re.fullmatch(_INT, tokens[0]) is None:
        _fail("VTU FieldData iteration must be a canonical integer")
    if expected_iteration is not None and int(tokens[0]) != expected_iteration:
        _fail(
            f"VTU internal iteration {tokens[0]} does not match "
            f"the snapshot name result_{expected_iteration}.vtu"
        )

    points_sections = piece.findall("Points")
    if len(points_sections) != 1:
        _fail("VTU must carry exactly one Points section")
    point_arrays = points_sections[0].findall("DataArray")
    if len(point_arrays) != 1:
        _fail("VTU Points must carry exactly one DataArray")
    points_el = point_arrays[0]
    if points_el.get("NumberOfComponents") != "3":
        _fail("VTU Points must have three components")
    flat = _ascii_floats(points_el, "Points", 3 * n_points, np, components="3")
    if case is not None and not np.allclose(
        flat.reshape(n_points, 3), case["points"], rtol=1e-5, atol=1e-9
    ):
        _fail("VTU points do not match the case mesh")

    cells_sections = piece.findall("Cells")
    if len(cells_sections) != 1:
        _fail("VTU must carry exactly one Cells section")
    cell_arrays = {}
    for array in cells_sections[0].findall("DataArray"):
        name = array.get("Name")
        if not name or name in cell_arrays:
            _fail("VTU Cells array names must be present and unique")
        cell_arrays[name] = array
    if set(cell_arrays) != {
        "connectivity",
        "offsets",
        "types",
        "faces",
        "faceoffsets",
    }:
        _fail("VTU Cells must carry the producer topology arrays")
    expected_types = {
        "connectivity": "UInt64",
        "offsets": "UInt64",
        "types": "UInt8",
        "faces": "UInt64",
        "faceoffsets": "UInt64",
    }
    cells = {}
    for name, type_name in expected_types.items():
        if cell_arrays[name].get("type") != type_name:
            _fail(f"VTU Cells {name} must be {type_name}")
        cells[name] = _ascii_ints(cell_arrays[name], f"Cells {name}", np)
    if case is not None:
        for name, expected in case["cells"].items():
            if not np.array_equal(cells[name], expected):
                _fail(
                    f"VTU Cells {name} does not match the case topology; "
                    "refusing index-wise comparison on another mesh"
                )
    elif (
        len(cells["offsets"]) != EXPECTED_CELLS
        or len(cells["types"]) != EXPECTED_CELLS
        or len(cells["faceoffsets"]) != EXPECTED_CELLS
        or bool((cells["types"] != 42).any())
        or int(cells["offsets"][-1]) != len(cells["connectivity"])
        or int(cells["faceoffsets"][-1]) != len(cells["faces"])
        or bool((np.diff(cells["offsets"]) < 4).any())
        or bool((np.diff(cells["faceoffsets"]) < 1).any())
        or (len(cells["connectivity"]) and int(cells["connectivity"].max()) >= n_points)
    ):
        _fail("VTU Cells topology is not producer-shaped")

    cell_data = piece.findall("CellData")
    if len(cell_data) != 1:
        _fail("VTU must carry exactly one CellData section")
    fields = {}
    for array in cell_data[0].findall("DataArray"):
        name = array.get("Name")
        if not name or name in fields:
            _fail("VTU CellData array names must be present and unique")
        fields[name] = _ascii_floats(array, f"cell field {name}", EXPECTED_CELLS, np)
    if set(fields) != _PRODUCER_FIELDS:
        _fail(
            "VTU CellData must carry exactly the producer SST fields: "
            f"{sorted(_PRODUCER_FIELDS)}"
        )
    if bool((fields["k"] < 0).any()) or bool((fields["omega"] <= 0).any()):
        _fail("VTU k must be nonnegative and omega positive")
    if (
        bool((fields["nu_t"] < 0).any())
        or bool((fields["wall_distance"] <= 0).any())
        or bool((fields["sst_strain_rate"] < 0).any())
    ):
        _fail("VTU SST fields carry a physically invalid value")
    return {key: fields[key] for key in _REQUIRED_FIELDS}


def read(path):
    """Validated producer VTU cell fields (u_x/u_y/u_z/p/k/omega)."""
    path = _as_path(path, "VTU input")
    match = _RESULT_RE.match(path.name)
    expected = int(match.group(1)) if match else None
    data, _sha = _snapshot(path, "VTU input", _MAX_VTU_BYTES)
    return _parse_vtu(data, expected_iteration=expected)


def _positive_finite(value, label):
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        _fail(f"{label} must be a finite positive number")
    result = float(value)
    if not math.isfinite(result) or result <= 0:
        _fail(f"{label} must be a finite positive number")
    return result


def _validated_state(state, label, np):
    if not isinstance(state, dict):
        _fail(f"{label} state must be a dict of cell fields")
    validated = {}
    length = None
    for key in _REQUIRED_FIELDS:
        if key not in state:
            _fail(f"{label} state is missing field {key}")
        try:
            values = np.asarray(state[key], dtype=np.float64)
        except (TypeError, ValueError) as exc:
            raise ValueError(f"{label} field {key} is not numeric") from exc
        if values.ndim != 1 or values.size == 0:
            _fail(f"{label} field {key} must be a non-empty 1-D array")
        if length is None:
            length = values.size
        elif values.size != length:
            _fail(f"{label} fields do not share one cell count")
        if not np.isfinite(values).all():
            _fail(f"{label} field {key} carries a nonfinite value")
        validated[key] = values
    if bool((validated["k"] < 0).any()) or bool((validated["omega"] <= 0).any()):
        _fail(f"{label} k must be nonnegative and omega positive")
    return validated


def step(before, after, inlet=44.2, rho=1.2):
    np = _numpy()
    inlet = _positive_finite(inlet, "inlet speed")
    rho = _positive_finite(rho, "density")
    q = 0.5 * rho * inlet**2
    if not math.isfinite(q) or q <= 0:
        _fail("inlet dynamic pressure is not finite and positive")
    before = _validated_state(before, "previous", np)
    after = _validated_state(after, "current", np)
    if len(before["p"]) != len(after["p"]):
        _fail("states do not share one cell count")
    with np.errstate(over="ignore", invalid="ignore"):
        delta = np.linalg.norm(
            np.column_stack([after["u_" + k] - before["u_" + k] for k in "xyz"]),
            axis=1,
        )
        dp = after["p"] - before["p"]
    if not np.isfinite(delta).all() or not np.isfinite(dp).all():
        _fail("step increment overflowed to a nonfinite value")
    result = {
        "delta_u": delta,
        "dp": dp,
        "q": q,
        "max_delta_u_over_uin": float(delta.max() / inlet),
        "worst_delta_u_cell": int(delta.argmax()),
        "pressure_increment_span_over_qin": float(np.ptp(dp) / q),
        "max_k": float(after["k"].max()),
        "negative_ux_count": int((after["u_x"] < 0).sum()),
        "pressure_span_over_qin": float(np.ptp(after["p"]) / q),
    }
    if any(
        isinstance(value, float) and not math.isfinite(value)
        for value in result.values()
    ):
        _fail("step metric is not finite")
    return result


def _discover_series(directory, label, max_iterations):
    directory = _as_path(directory, f"{label} states directory")
    try:
        info = directory.lstat()
    except OSError as exc:
        raise OSError(f"cannot inspect {label} states directory: {directory}") from exc
    if stat.S_ISLNK(info.st_mode) or not stat.S_ISDIR(info.st_mode):
        _fail(f"{label} states must be an existing non-symlink directory: {directory}")
    present = {}
    for entry in sorted(directory.iterdir(), key=lambda p: p.name):
        if not (entry.name.startswith("result_") and entry.name.endswith(".vtu")):
            continue
        match = _RESULT_RE.match(entry.name)
        if match is None:
            _fail(f"Unexpected VTU filename in {label} states: {entry.name}")
        present[int(match.group(1))] = entry
    if not present:
        _fail(f"{label} series carries no VTU snapshot; refusing to drop it")
    if max_iterations is not None and max(present) > max_iterations:
        _fail(f"{label} snapshot exceeds the case max_iterations")

    # The V85-enabled callback writes 1..10, then every tenth iteration,
    # plus the final iteration: a series is exactly such a prefix.
    def permitted(iteration):
        return iteration <= 10 or iteration % 10 == 0 or iteration == max_iterations

    unexpected = sorted(i for i in present if i < 1 or not permitted(i))
    if unexpected:
        _fail(f"{label} VTU snapshots are not producer snapshots: {unexpected}")
    required = {i for i in range(1, max(present) + 1) if permitted(i)}
    missing = sorted(required - set(present))
    if missing:
        _fail(f"{label} series is missing producer snapshot(s): {missing}")
    if len(present) < 2:
        _fail(f"{label} series needs at least two exported states")
    return directory, [present[i] for i in sorted(present)], sorted(present)


def _check_output(out, series_dirs):
    out = _as_path(out, "output directory")
    if os.path.lexists(out):
        info = out.lstat()
        if stat.S_ISLNK(info.st_mode) or not stat.S_ISDIR(info.st_mode):
            _fail(f"output must be a non-symlink directory: {out}")
    resolved = Path(os.path.abspath(out))
    for directory in series_dirs:
        other = Path(os.path.abspath(directory))
        if resolved == other or resolved in other.parents or other in resolved.parents:
            _fail("output directory must not overlap a states directory")
    return out


def _publish(out, payloads, input_paths):
    input_abs = {os.path.abspath(p) for p in input_paths}
    for name in payloads:
        target = out / name
        if os.path.abspath(target) in input_abs:
            _fail(f"output {name} would overwrite an input file")
        if os.path.lexists(target):
            info = target.lstat()
            if stat.S_ISLNK(info.st_mode) or not stat.S_ISREG(info.st_mode):
                _fail(f"output {name} exists and is not a regular file")
            for source in input_paths:
                if os.path.exists(source) and os.path.samefile(target, source):
                    _fail(f"output {name} is an alias of an input file")
    out.mkdir(parents=True, exist_ok=True)
    if out.is_symlink() or not out.is_dir():
        _fail(f"output must be a non-symlink directory: {out}")
    temps = []
    try:
        for name, payload in payloads.items():
            fd, temp_name = tempfile.mkstemp(prefix=f".{name}.", dir=out)
            temps.append((Path(temp_name), out / name))
            os.chmod(temp_name, 0o644)
            with os.fdopen(fd, "wb") as handle:
                handle.write(payload)
        for temp, target in temps:
            os.replace(temp, target)
    finally:
        for temp, _target in temps:
            temp.unlink(missing_ok=True)


def _render(entries, rows, x, y, mask, inlet):
    try:
        import matplotlib

        matplotlib.use("Agg")
        from matplotlib.figure import Figure
    except ImportError as exc:
        raise RuntimeError("matplotlib is required for the V88 increment plot") from exc
    np = _numpy()
    # One scale shared across all candidate methods and across all states;
    # a zero increment still needs a non-degenerate colour scale.
    max_du = max(float(e[3]["delta_u"].max() / inlet) for e in entries) or 1.0
    max_dp = max(float(np.max(np.abs(e[3]["dp"])) / e[3]["q"]) for e in entries) or 1.0
    payloads = {}
    for (label, prev, it, d), _row in zip(entries, rows, strict=True):
        fig = Figure(figsize=(13, 7), layout="constrained")
        axs = fig.subplots(2, 1)
        a = d["delta_u"] / inlet
        c1 = axs[0].scatter(
            x[mask],
            y[mask],
            c=a[mask],
            s=10,
            cmap="inferno",
            vmin=0,
            vmax=max_du,
            edgecolor="none",
        )
        fig.colorbar(c1, ax=axs[0], label=r"$|\Delta U|/U_{in}$")
        b = d["dp"] / d["q"]
        c2 = axs[1].scatter(
            x[mask],
            y[mask],
            c=b[mask],
            s=10,
            cmap="coolwarm",
            vmin=-max_dp,
            vmax=max_dp,
            edgecolor="none",
        )
        fig.colorbar(c2, ax=axs[1], label=r"$\Delta p/q_{in}$ (gauge increment only)")
        axs[0].set_title(
            f"{label} accepted {prev}->{it}: "
            f"max |dU|/Uin={d['max_delta_u_over_uin']:.3f}, "
            f"worst cell {d['worst_delta_u_cell']}"
        )
        axs[1].set_title(
            f"{label}: pressure increment span / q = "
            f"{d['pressure_increment_span_over_qin']:.2f} (NOT Cp)"
        )
        for ax in axs:
            ax.set_xlim(-1, 8)
            ax.set_ylim(0, 2)
            ax.set_xlabel("x/H")
            ax.set_ylabel("y/H")
        fig.suptitle(
            "CFDX BFS20540 - producer VTU snapshots, NOT CONVERGED", fontsize=15
        )
        buffer = io.BytesIO()
        fig.savefig(buffer, format="png", dpi=160)
        payload = buffer.getvalue()
        if not payload.startswith(b"\x89PNG"):
            _fail("figure rendering did not produce a PNG")
        payloads[f"local_step_{label}_{prev}_{it}.png"] = payload
    payloads["local_step_metrics.json"] = (
        json.dumps(rows, indent=2, allow_nan=False) + "\n"
    ).encode()
    return payloads


def summarize(h5, series, out):
    if not isinstance(series, (list, tuple)) or not series:
        _fail("at least one labelled series is required")
    labels = []
    for item in series:
        if not isinstance(item, (list, tuple)) or len(item) != 2:
            _fail("each series must be a (label, directory) pair")
        label = item[0]
        if not isinstance(label, str) or _LABEL_RE.fullmatch(label) is None:
            _fail(f"series label is not a safe output name: {label!r}")
        if label in labels:
            _fail(f"duplicated series label: {label}")
        labels.append(label)
    case_path = _as_path(h5, "HDF5 input")
    out_path = _check_output(
        out, [_as_path(item[1], "states directory") for item in series]
    )
    case_data, _sha = _snapshot(case_path, "HDF5 input", _MAX_CASE_BYTES)
    case = _read_case(case_data)
    rho, inlet, _q, max_iterations = case["physical"]
    ctr = case["centres"]
    x = ctr[:, 0] / H
    y = ctr[:, 1] / H
    mask = (x >= -1) & (x <= 8) & (y >= 0) & (y <= 2)
    if not mask.any():
        _fail("no HDF5 cell centre in the near-step window")

    entries = []
    input_paths = [case_path]
    seen_dirs = set()
    for label, directory in series:
        directory, files, iterations = _discover_series(
            directory, label, max_iterations
        )
        resolved = os.path.abspath(directory)
        if resolved in seen_dirs:
            _fail("the same states directory is supplied twice")
        seen_dirs.add(resolved)
        values = {}
        for iteration, file in zip(iterations, files, strict=True):
            data, _sha = _snapshot(file, "VTU snapshot", _MAX_VTU_BYTES)
            values[iteration] = _parse_vtu(
                data, expected_iteration=iteration, case=case
            )
            input_paths.append(file)
        pairs = [
            (prev, it) for prev, it in itertools.pairwise(iterations) if it == prev + 1
        ]
        if not pairs:
            _fail(f"{label} series has no consecutive exported states")
        for prev, it in pairs:
            entries.append(
                (label, prev, it, step(values[prev], values[it], inlet, rho))
            )
    if not entries:
        _fail("Need at least two actually exported accepted states")
    rows = []
    for label, prev, it, d in entries:
        row = {key: value for key, value in d.items() if key not in ("delta_u", "dp")}
        row.update(
            {"version": label, "previous_accepted": prev, "accepted_iteration": it}
        )
        rows.append(row)
    payloads = _render(entries, rows, x, y, mask, inlet)
    _publish(out_path, payloads, input_paths)
    return rows


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    parser.add_argument("--h5", type=Path, required=True)
    parser.add_argument("--baseline", type=Path, required=True)
    parser.add_argument("--trial", type=Path)
    parser.add_argument("--output", type=Path, required=True)
    args_list = list(sys.argv[1:] if argv is None else argv)
    seen = set()
    for token in args_list:
        if token.startswith("--"):
            option = token.split("=", 1)[0]
            if option in seen:
                parser.error(f"duplicate option: {option}")
            seen.add(option)
    args = parser.parse_args(args_list)
    series = [("V87", args.baseline)]
    if args.trial:
        series.append(("V88", args.trial))
    try:
        rows = summarize(args.h5, series, args.output)
    except (OSError, RuntimeError, ValueError) as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 2
    print(json.dumps(rows, indent=2, allow_nan=False))
    return 0


if __name__ == "__main__":
    sys.exit(main())
