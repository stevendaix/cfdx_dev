"""Independent, fail-closed V90 pressure/spatial audit on accepted native VTU.

This read-only tool never certifies convergence.  It requires an explicit native
GLOBAL_PROGRESS_COMMITTED_V85 marker for every plotted provisional state; the
HDF5 inlet velocity, NOT 'ref_velocity', defines the pressure-dynamic scale.

Producer forms enforced exactly (no silent coercion):
- solver stderr: ``GLOBAL_PROGRESS_COMMITTED_V85 iteration=<i> committed=<i>
  k_debt=.. omega_debt=.. merit=.. U=.. U_global=.. k=.. omega=..
  p_continuity=.. converged=0 qualified=0`` with iteration == committed,
  contiguous from 1 (one commit per completed outer iteration);
- case HDF5: ``case_setup_json`` string attribute (strict JSON, no duplicate
  keys, no NaN/Infinity), ``points`` float64 (n, 3) and uint64
  cell/face offset+id datasets describing 20540 hexahedra (6 quad faces,
  8 distinct vertices per cell);
- VTU snapshots ``result_<iteration>.vtu`` as written by the production
  solver callback, which only writes iteration <= 10, iteration % 10 == 0, or
  the final iteration: ascii Float64 cell fields, FieldData ``iteration``
  matching the file name, and points matching the case mesh.

Inputs are snapshotted once (bounded, regular non-symlink files only) so the
audited bytes cannot change between checks.  Outputs are rendered fully in
memory, then published atomically, refusing symlink outputs and any alias of
an input file.  Heavy dependencies (h5py, numpy, matplotlib) are imported
lazily so log parsing and ``--help`` work without them; VTK is not required.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import io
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
_MAX_LOG_BYTES = 256 * 1024 * 1024
_MAX_CASE_BYTES = 1024 * 1024 * 1024
_MAX_VTU_BYTES = 512 * 1024 * 1024
_MAX_SETUP_JSON_CHARS = 1_000_000
_MAX_DATASET_ELEMENTS = 200_000_000
_OUTPUT_NAMES = ("regions_v90.csv", "audit_v90.json", "pressure_region_drift_v90.png")
_REQUIRED_FIELDS = ("u_x", "u_y", "p", "k", "omega")

_INT = r"(?:0|[1-9][0-9]*)"
# Default C++ stream formatting of a double: no leading '+', no underscores,
# no bare '.'; inf/nan spellings are matched so they can be rejected as
# nonfinite rather than silently accepted.
_DOUBLE = r"-?(?:(?:0|[1-9][0-9]*)(?:\.[0-9]+)?(?:[eE][+-]?[0-9]+)?|inf|nan)"
_COMMIT_RE = re.compile(
    r"^GLOBAL_PROGRESS_COMMITTED_V85 "
    rf"iteration=({_INT}) committed=({_INT}) "
    rf"k_debt={_INT} omega_debt={_INT} "
    rf"merit=({_DOUBLE}) U=({_DOUBLE}) U_global=({_DOUBLE}) "
    rf"k=({_DOUBLE}) omega=({_DOUBLE}) p_continuity=({_DOUBLE}) "
    rf"converged=({_INT}) qualified=({_INT})$"
)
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
        raise RuntimeError("numpy is required for the V90 audit") from exc
    return numpy


def _as_path(value, label):
    if not isinstance(value, (str, os.PathLike)):
        _fail(f"{label} must be a path")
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
    flags = os.O_RDONLY | getattr(os, "O_NOFOLLOW", 0)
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
    finally:
        os.close(fd)
    data = b"".join(chunks)
    return data, hashlib.sha256(data).hexdigest()


def _parse_log(data):
    try:
        text = data.decode("utf-8")
    except UnicodeDecodeError as exc:
        raise ValueError("log is not valid UTF-8") from exc
    if "\r" in text:
        _fail("log must use LF line endings")
    if text and not text.endswith("\n"):
        _fail("log must end with a newline")
    rows = []
    for line in text.split("\n")[:-1] if text else []:
        if "GLOBAL_PROGRESS_COMMITTED_V85" not in line:
            continue
        match = _COMMIT_RE.match(line)
        if match is None:
            _fail(f"malformed GLOBAL_PROGRESS_COMMITTED_V85 line: {line!r}")
        iteration, committed = int(match.group(1)), int(match.group(2))
        for token in match.groups()[2:8]:
            value = float(token)
            if not math.isfinite(value) or value < 0:
                _fail("committed-state residuals must be finite and nonnegative")
        if match.group(9) != "0" or match.group(10) != "0":
            _fail("V90 reads provisional unqualified native states only")
        expected = len(rows) + 1
        if iteration != expected or committed != expected:
            _fail(
                "committed iterations must be contiguous from 1 with "
                f"iteration == committed (got iteration={iteration} "
                f"committed={committed}, expected {expected})"
            )
        rows.append(iteration)
    if not rows:
        _fail("no native accepted state found")
    return rows


def accepted_iterations(log):
    data, _sha = _snapshot(log, "log", _MAX_LOG_BYTES)
    return _parse_log(data)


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
    return rho, speed, q


def _dataset(handle, name, kind, itemsize):
    h5py = _h5py()
    if name not in handle:
        _fail(f"case is missing the {name} dataset")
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


def _centres(handle, np):
    points_ds = _dataset(handle, "points", "f", 8)
    if len(points_ds.shape) != 2 or points_ds.shape[1] != 3 or points_ds.shape[0] < 8:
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
        _fail("V90 pressure region audit expects 20540-cell BFS")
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
    if bool(((cell_offsets[1:] - cell_offsets[:-1]) != 6).any()):
        _fail("non-hexahedral geometry: every cell must have 6 faces")
    if bool(((face_offsets[1:] - face_offsets[:-1]) != 4).any()):
        _fail("non-hexahedral geometry: every face must be a quad")
    if len(cell_faces) and int(cell_faces.max()) >= n_faces:
        _fail("case cell_faces reference a missing face")
    if len(face_vertices) and int(face_vertices.max()) >= len(points):
        _fail("case face_vertices reference a missing point")
    cell_offsets = [int(v) for v in cell_offsets]
    face_offsets = [int(v) for v in face_offsets]
    centres = np.empty((EXPECTED_CELLS, 3), dtype=np.float64)
    for i in range(EXPECTED_CELLS):
        faces = [int(f) for f in cell_faces[cell_offsets[i] : cell_offsets[i + 1]]]
        if len(set(faces)) != 6:
            _fail("non-hexahedral geometry: duplicate face in a cell")
        vertices = np.unique(
            np.concatenate(
                [face_vertices[face_offsets[j] : face_offsets[j + 1]] for j in faces]
            )
        )
        # Reconstruction by mean vertex position is valid for hexahedra used
        # on this case, NOT for general skew polyhedra.
        if len(vertices) != 8:
            _fail("non-hexahedral geometry: no vertex-centre shortcut")
        centres[i] = points[vertices].mean(axis=0)
    if not np.isfinite(centres).all():
        _fail("nonfinite cell centre")
    return centres, points


def _read_case(data):
    """Parse one case snapshot: (rho, speed, q, centres, points)."""
    h5py = _h5py()
    np = _numpy()
    try:
        handle = h5py.File(io.BytesIO(data), "r")
    except Exception as exc:
        raise ValueError("case is not a readable HDF5 file") from exc
    with handle:
        if "case_setup_json" not in handle.attrs:
            _fail("case is missing case_setup_json")
        setup = _strict_json(handle.attrs["case_setup_json"])
        rho, speed, q = _physical_data(setup)
        centres, points = _centres(handle, np)
    return rho, speed, q, centres, points


def inlet_physical_data(case):
    data, _sha = _snapshot(case, "case", _MAX_CASE_BYTES)
    h5py = _h5py()
    try:
        handle = h5py.File(io.BytesIO(data), "r")
    except Exception as exc:
        raise ValueError("case is not a readable HDF5 file") from exc
    with handle:
        if "case_setup_json" not in handle.attrs:
            _fail("case is missing case_setup_json")
        return _physical_data(_strict_json(handle.attrs["case_setup_json"]))


def centres_from_native_hdf5(path):
    data, _sha = _snapshot(path, "case", _MAX_CASE_BYTES)
    return _read_case(data)[3]


def _canonical_int_attr(element, name, label):
    raw = element.get(name)
    if raw is None or re.fullmatch(_INT, raw) is None:
        _fail(f"VTU {label} must be a canonical nonnegative integer")
    return int(raw)


def _ascii_array(element, label, count, np, components="1"):
    if element.get("type") != "Float64" or element.get("format") != "ascii":
        _fail(f"VTU {label} must be an ascii Float64 DataArray")
    if element.get("NumberOfComponents") not in (None, components):
        _fail(f"VTU {label} must have one component")
    tokens = (element.text or "").split()
    if len(tokens) != count or any(_DOUBLE_RE.match(t) is None for t in tokens):
        _fail(f"VTU {label} must carry exactly {count} numeric values")
    values = np.array([float(t) for t in tokens], dtype=np.float64)
    if not np.isfinite(values).all():
        _fail(f"VTU {label} carries a nonfinite value")
    return values


def _parse_vtu(data, n, expected_iteration, expected_points):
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
    if _canonical_int_attr(piece, "NumberOfCells", "NumberOfCells") != n:
        _fail("VTU cell count/mesh mismatch")
    n_points = _canonical_int_attr(piece, "NumberOfPoints", "NumberOfPoints")
    if n_points <= 0:
        _fail("VTU carries no points")
    if expected_points is not None and n_points != len(expected_points):
        _fail("VTU point count/mesh mismatch")

    field_data = grids[0].findall("FieldData")
    iterations = []
    if len(field_data) == 1:
        for array in field_data[0].findall("DataArray"):
            if array.get("Name") == "iteration":
                iterations.append(array)
    if len(iterations) != 1:
        _fail("VTU must carry exactly one FieldData iteration")
    iteration_el = iterations[0]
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
            f"the committed state {expected_iteration}"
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
    flat = _ascii_array(points_el, "Points", 3 * n_points, np, components="3")
    if expected_points is not None and not np.allclose(
        flat.reshape(n_points, 3), expected_points, rtol=1e-5, atol=1e-9
    ):
        _fail("VTU points do not match the case mesh")

    cell_data = piece.findall("CellData")
    if len(cell_data) != 1:
        _fail("VTU must carry exactly one CellData section")
    fields = {}
    for array in cell_data[0].findall("DataArray"):
        name = array.get("Name")
        if not name or name in fields:
            _fail("VTU CellData array names must be present and unique")
        fields[name] = _ascii_array(array, f"cell field {name}", n, np)
    for key in _REQUIRED_FIELDS:
        if key not in fields:
            _fail(f"Missing CFDX cell field {key}")
    if bool((fields["k"] < 0).any()) or bool((fields["omega"] < 0).any()):
        _fail("VTU k/omega must be nonnegative")
    return {key: fields[key] for key in _REQUIRED_FIELDS}


def load_vtu(path, n, expected_iteration=None, expected_points=None):
    if type(n) is not int or n <= 0:
        _fail("expected VTU cell count must be a positive integer")
    data, _sha = _snapshot(path, "VTU snapshot", _MAX_VTU_BYTES)
    return _parse_vtu(data, n, expected_iteration, expected_points)


def _states_entries(states, committed):
    states = _as_path(states, "states directory")
    try:
        info = states.lstat()
    except OSError as exc:
        raise OSError(f"cannot inspect states directory: {states}") from exc
    if stat.S_ISLNK(info.st_mode) or not stat.S_ISDIR(info.st_mode):
        _fail(f"states must be an existing non-symlink directory: {states}")
    present = {}
    for entry in sorted(states.iterdir(), key=lambda p: p.name):
        if not (entry.name.startswith("result_") and entry.name.endswith(".vtu")):
            continue
        match = _RESULT_RE.match(entry.name)
        if match is None:
            _fail(f"Unexpected VTU filename: {entry.name}")
        present[int(match.group(1))] = entry
    # The producer callback writes only sparse snapshots, plus the final
    # iteration when the run reaches it.
    required = {i for i in committed if i <= 10 or i % 10 == 0}
    permitted = required | {committed[-1]}
    unexpected = sorted(set(present) - permitted)
    if unexpected:
        _fail(
            "VTU snapshots cannot be linked to a permitted committed "
            f"state: {unexpected}"
        )
    missing = sorted(required - set(present))
    if missing:
        _fail(f"Native committed states have no VTU snapshot: {missing}")
    if not present:
        _fail("no plotted provisional state has a VTU snapshot")
    return [present[i] for i in sorted(present)], sorted(present)


def _render_png(rows, q):
    try:
        import matplotlib

        matplotlib.use("Agg")
        from matplotlib.figure import Figure
    except ImportError as exc:
        raise RuntimeError("matplotlib is required for the V90 plot") from exc
    fig = Figure(figsize=(9, 4.6))
    ax = fig.subplots()
    t = [r["iteration"] for r in rows]
    for name in ("all", "upstream", "step", "outlet"):
        ax.plot(t, [r[f"{name}_span_pa"] / q for r in rows], marker="o", label=name)
    ax.set(
        xlabel="Accepted external state (provisional)",
        ylabel="Pressure span / q_in",
        title="CFDX BFS20540: pressure span by physical region (NOT converged)",
    )
    ax.grid(alpha=0.3)
    ax.legend()
    fig.tight_layout()
    buffer = io.BytesIO()
    fig.savefig(buffer, format="png", dpi=150)
    return buffer.getvalue()


def _publish(out, payloads, input_paths):
    out = _as_path(out, "output directory")
    if os.path.lexists(out):
        info = out.lstat()
        if stat.S_ISLNK(info.st_mode) or not stat.S_ISDIR(info.st_mode):
            _fail(f"output must be a non-symlink directory: {out}")
    input_abs = {os.path.abspath(p) for p in input_paths}
    for name in _OUTPUT_NAMES:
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
        for name in _OUTPUT_NAMES:
            fd, temp_name = tempfile.mkstemp(prefix=f".{name}.", dir=out)
            temps.append((Path(temp_name), out / name))
            os.chmod(temp_name, 0o644)
            with os.fdopen(fd, "wb") as handle:
                handle.write(payloads[name])
        for temp, target in temps:
            os.replace(temp, target)
    finally:
        for temp, _target in temps:
            temp.unlink(missing_ok=True)


def make_audit(case, log, states, out):
    np = _numpy()
    case_path = _as_path(case, "case")
    log_path = _as_path(log, "log")
    states_path = _as_path(states, "states directory")
    out_path = _as_path(out, "output directory")
    if os.path.abspath(out_path) == os.path.abspath(states_path):
        _fail("output directory must differ from the states directory")

    case_data, case_sha = _snapshot(case_path, "case", _MAX_CASE_BYTES)
    rho, u, q, centre, points = _read_case(case_data)
    log_data, log_sha = _snapshot(log_path, "log", _MAX_LOG_BYTES)
    committed = _parse_log(log_data)
    vtu_paths, plotted = _states_entries(states_path, committed)

    x = centre[:, 0] / H
    y = centre[:, 1] / H
    regions = {
        "all": np.ones(len(x), dtype=bool),
        "upstream": x < -1,
        "step": (x > 0) & (x < 20) & (y < 3),
        "outlet": x > 40,
        "upper_outlet": (x > 40) & (y > 8.9),
    }
    if not all(mask.any() for mask in regions.values()):
        _fail("incomplete BFS regions")
    rows = []
    vtu_sha = {}
    for iteration, file in zip(plotted, vtu_paths, strict=True):
        data, sha = _snapshot(file, "VTU snapshot", _MAX_VTU_BYTES)
        vtu_sha[file.name] = sha
        a = _parse_vtu(data, len(x), iteration, points)
        p = a["p"]
        j = int(p.argmin())
        k = int(p.argmax())
        entry = {
            "iteration": iteration,
            "p_span_over_q": float(np.ptp(p) / q),
            "p_min_pa": float(p[j]),
            "p_min_xH": float(x[j]),
            "p_min_yH": float(y[j]),
            "p_max_pa": float(p[k]),
            "p_max_xH": float(x[k]),
            "p_max_yH": float(y[k]),
            "ux_min_ms": float(a["u_x"].min()),
            "k_max_m2s2": float(a["k"].max()),
            "reverse_ux_cells": int(np.count_nonzero(a["u_x"] < 0)),
            "p_cell20539_pa": float(p[20539]),
            "uy_cell20539_ms": float(a["u_y"][20539]),
            "p_cell7406_pa": float(p[7406]),
            "k_cell7406_m2s2": float(a["k"][7406]),
            "qualification": "PROVISIONAL_NOT_CONVERGED",
        }
        for name, mask in regions.items():
            entry[f"{name}_span_pa"] = float(np.ptp(p[mask]))
        if any(
            isinstance(value, float) and not math.isfinite(value)
            for value in entry.values()
        ):
            _fail(f"derived metric is not finite at iteration {iteration}")
        rows.append(entry)

    csv_buffer = io.StringIO(newline="")
    writer = csv.DictWriter(csv_buffer, fieldnames=list(rows[0]))
    writer.writeheader()
    writer.writerows(rows)
    payload = {
        "case": str(case_path),
        "case_sha256": case_sha,
        "log": str(log_path),
        "log_sha256": log_sha,
        "vtu_sha256": vtu_sha,
        "rho": rho,
        "physical_uin_ms": u,
        "q_in_pa": q,
        "source": "native HDF5 + native COMMITTED stderr + native per-cell VTU",
        "certified": False,
        "committed_iterations": committed,
        "plotted_iterations": plotted,
        "states": rows,
    }
    payloads = {
        "regions_v90.csv": csv_buffer.getvalue().encode(),
        "audit_v90.json": (
            json.dumps(payload, indent=2, allow_nan=False) + "\n"
        ).encode(),
        "pressure_region_drift_v90.png": _render_png(rows, q),
    }
    _publish(
        out_path,
        payloads,
        [case_path, log_path, *vtu_paths],
    )
    return rows


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    parser.add_argument("--case", required=True, type=Path)
    parser.add_argument("--log", required=True, type=Path)
    parser.add_argument("--states", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    args_list = list(sys.argv[1:] if argv is None else argv)
    seen = set()
    for token in args_list:
        if token.startswith("--"):
            option = token.split("=", 1)[0]
            if option in seen:
                parser.error(f"duplicate option: {option}")
            seen.add(option)
    args = parser.parse_args(args_list)
    try:
        rows = make_audit(args.case, args.log, args.states, args.output)
    except (OSError, RuntimeError, ValueError) as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 2
    print(
        "ACCEPTED_PROVISIONAL",
        len(rows),
        "max_iteration",
        rows[-1]["iteration"],
        "CERTIFIED",
        False,
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
