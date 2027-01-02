"""Fail-closed geometry/BC comparability of CFDX TH03 against Driver-Seegmiller.

Two independent gates: matching benchmark GEOMETRY and full PHYSICAL VALIDATION.
A geometry pass does NOT assert exact OpenFOAM polyMesh connectivity, proper wall
functions, experimental inlet profile, or a converged field. Plot is schematic,
using the coordinates read from the actual HDF5 input, not a computed solution.

Inputs are untrusted: producer-conformant HDF5 (float64 points, uint64 CSR,
string attrs, ``name:first:count:type`` patch metadata), strict JSON without
duplicate keys or non-finite constants, and producer-format native rejection
lines. Anything else is refused with ``ValueError`` instead of being coerced,
wrapped (negative indices), or silently dropped.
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

H_REF = 0.0127
NU_REF = 1.56e-5
U_REF = 44.2
K_REF = 1.09e-3
OMEGA_REF = K_REF / (NU_REF * 0.009)

_MAX_CASE_BYTES = 2 << 30
_MAX_LOG_BYTES = 64 << 20
_MAX_EXECUTION_BYTES = 1 << 20
_MAX_ATTR_CHARS = 16 << 20
_MAX_DATASET_ELEMENTS = 100_000_000
_MAX_TOTAL_ELEMENTS = 250_000_000
_MAX_PATCHES = 100_000
_CANONICAL_INT = re.compile(r"0|[1-9][0-9]*\Z")
_UNSIGNED_NUMBER = r"(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[eE][+-]?[0-9]+)?"
_SIGNED_NUMBER = rf"-?{_UNSIGNED_NUMBER}"


def _fail(message):
    raise ValueError(message)


def _exact_number(value, label):
    if type(value) not in (int, float):
        _fail(f"{label} must be an exact int/float, got {type(value).__name__}")
    try:
        number = float(value)
    except OverflowError:
        _fail(f"{label} is out of range")
    if not math.isfinite(number):
        _fail(f"{label} must be finite")
    return number


def _check_text(value, label, *, max_chars=4096, allow_empty=False):
    if type(value) is not str:
        _fail(f"{label} must be a string, got {type(value).__name__}")
    if len(value) > max_chars or (not allow_empty and not value):
        _fail(f"{label} has an invalid length")
    if any(ord(char) < 0x20 or ord(char) == 0x7F for char in value):
        _fail(f"{label} contains control characters")
    return value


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
        fd = os.open(path, os.O_RDONLY | getattr(os, "O_NOFOLLOW", 0))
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


def _read_bounded_text(path, label, max_bytes):
    _, handle, _ = _open_regular_file(path, label, max_bytes)
    with handle:
        raw = handle.read(max_bytes + 1)
    if len(raw) > max_bytes:
        _fail(f"{label} exceeds {max_bytes} bytes")
    try:
        return raw.decode("utf-8")
    except UnicodeDecodeError as exc:
        raise ValueError(f"{label} is not valid UTF-8") from exc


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
        data = json.loads(
            text, object_pairs_hook=no_duplicates, parse_constant=no_constant
        )
    except ValueError:
        raise
    except (TypeError, RecursionError) as exc:
        raise ValueError(f"{label} is not valid JSON") from exc
    # json.loads accepts 1e999 as inf and deeply nested structures; walk the
    # result iteratively so no non-finite float survives into any output.
    stack = [(data, 0)]
    nodes = 0
    while stack:
        value, depth = stack.pop()
        nodes += 1
        if nodes > 1_000_000 or depth > 100:
            _fail(f"{label} is too large or too deeply nested")
        if type(value) is float and not math.isfinite(value):
            _fail(f"{label} contains a non-finite number")
        if type(value) is dict:
            stack.extend((item, depth + 1) for item in value.values())
        elif type(value) is list:
            stack.extend((item, depth + 1) for item in value)
    return data


def gate_reference_geometry(s):
    if type(s) is not dict:
        _fail("geometry summary must be a dict")
    needed = ("h_m", "h_upstream", "h_downstream", "x_min_h", "x_max_h")
    if any(k not in s for k in needed):
        _fail("incomplete geometry preflight")
    vals = {k: _exact_number(s[k], k) for k in needed}
    if vals["h_m"] <= 0 or vals["h_upstream"] <= 0 or vals["h_downstream"] <= 0:
        _fail("benchmark geometry heights must be positive")
    if not vals["x_min_h"] < vals["x_max_h"]:
        _fail("benchmark geometry x range is empty")
    result = {
        "step_height_match": bool(abs(vals["h_m"] / H_REF - 1) < 1e-9),
        "upstream_height_8H": bool(abs(vals["h_upstream"] - 8) < 1e-7),
        "downstream_height_9H": bool(abs(vals["h_downstream"] - 9) < 1e-7),
        "long_inlet_for_uniform_profile": bool(vals["x_min_h"] <= -110 + 1e-7),
        "outlet_at_least_40H": bool(vals["x_max_h"] >= 40 - 1e-7),
    }
    result["pass_reference_domain"] = all(result.values())
    return result


def _read_dataset(group, name, kind, budget):
    """Read one hard-linked producer dataset, checking metadata before data."""
    if name not in group:
        _fail(f"missing HDF5 dataset {name}")
    link = group.get(name, getlink=True)
    if type(link) is not h5py.HardLink:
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


def _validate_ids(ids, bound, label, *, unique_within=None):
    if len(ids) and int(ids.max()) >= bound:
        _fail(f"{label} contains an id outside [0, {bound})")
    if unique_within is not None:
        offsets = unique_within
        for index in range(len(offsets) - 1):
            start, stop = offsets[index], offsets[index + 1]
            segment = ids[int(start) : int(stop)]
            if len(np.unique(segment)) != len(segment):
                _fail(f"{label} contains a duplicate id within a segment")


def _attr_count(attrs, name, actual):
    if name not in attrs:
        _fail(f"missing HDF5 attribute {name}")
    value = attrs[name]
    if type(value) is str:
        if not _CANONICAL_INT.fullmatch(value) or len(value) > 19:
            _fail(f"HDF5 attribute {name} is not a canonical count")
        count = int(value)
    elif type(value) in (int, np.int64, np.uint64) and not isinstance(value, bool):
        count = int(value)
    else:
        _fail(f"HDF5 attribute {name} must be a count string or integer")
    if count != actual:
        _fail(f"HDF5 attribute {name}={count} disagrees with actual {actual}")
    return count


def _parse_case_setup(raw, patch_names):
    _check_text(raw, "case_setup_json", max_chars=_MAX_ATTR_CHARS)
    cfg = _strict_json(raw, "case_setup_json")
    if type(cfg) is not dict:
        _fail("case_setup_json must be a JSON object")
    source = cfg.get("source")
    if type(source) is not dict:
        _fail("case_setup_json source must be an object")
    case_name = source.get("case_name")
    if case_name is not None:
        _check_text(case_name, "source.case_name", allow_empty=True)
    materials = cfg.get("materials")
    if type(materials) is not list or len(materials) != 1:
        _fail("case_setup_json must contain exactly one material")
    material = materials[0]
    if type(material) is not dict:
        _fail("material must be an object")
    rho = _exact_number(material.get("density"), "material density")
    mu = _exact_number(material.get("dynamic_viscosity"), "dynamic viscosity")
    if rho <= 0 or mu <= 0:
        _fail("material density and viscosity must be positive")
    conditions = cfg.get("boundary_conditions")
    if type(conditions) is not list or not 1 <= len(conditions) <= 10_000:
        _fail("case_setup_json boundary_conditions must be a non-empty list")
    inlets = []
    for entry in conditions:
        if type(entry) is not dict:
            _fail("boundary condition must be an object")
        _check_text(entry.get("patch_name"), "boundary condition patch_name")
        if entry["patch_name"] == "inlet":
            inlets.append(entry)
    if len(inlets) != 1:
        _fail("case_setup_json must contain exactly one inlet condition")
    inlet = inlets[0]
    if "inlet" not in patch_names:
        _fail("inlet condition has no matching inlet boundary patch")
    velocity = _exact_number(inlet.get("velocity_magnitude"), "inlet velocity")
    if velocity <= 0:
        _fail("inlet velocity must be positive")
    scalars = inlet.get("sst_scalar_conditions", [])
    if type(scalars) is not list or len(scalars) > 1000:
        _fail("sst_scalar_conditions must be a list")
    cond = {}
    for entry in scalars:
        if type(entry) is not dict:
            _fail("SST scalar condition must be an object")
        field = _check_text(entry.get("field"), "SST scalar field")
        if field in cond:
            _fail(f"duplicate SST scalar condition for {field}")
        if "value" not in entry:
            _fail(f"SST scalar condition {field} has no value")
        cond[field] = _exact_number(entry["value"], f"SST scalar {field}")
    k = cond.get("k")
    omega = cond.get("omega")
    if k is not None and k < 0:
        _fail("inlet k must be non-negative")
    if omega is not None and omega <= 0:
        _fail("inlet omega must be positive")
    return cfg, case_name, rho, mu, velocity, k, omega


def read_case(path):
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
            owners = _read_dataset(f, "owner", "u", budget)
            patch_offsets = _read_dataset(f, "patch_face_offsets", "u", budget)
            patch_ids = _read_dataset(f, "patch_face_ids", "u", budget)
            attrs = dict(f.attrs)

    if points.ndim != 2 or points.shape[1] != 3 or len(points) == 0:
        _fail("points must have shape (n_points, 3) with n_points >= 1")
    points = points.astype(np.float64, copy=False)
    if not np.isfinite(points).all():
        _fail("points contain non-finite coordinates")
    n_points = len(points)
    _validate_csr(face_offsets, face_vertices, "face", 3)
    _validate_csr(cell_offsets, cell_faces, "cell", 4)
    n_faces = len(face_offsets) - 1
    n_cells = len(cell_offsets) - 1
    if owners.ndim != 1 or len(owners) != n_faces:
        _fail("owner must be 1-D with one entry per face")
    _validate_ids(face_vertices, n_points, "face_vertices", unique_within=face_offsets)
    _validate_ids(cell_faces, n_faces, "cell_faces", unique_within=cell_offsets)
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
    raw_patches = _check_text(
        attrs["boundary_patches"], "boundary_patches", max_chars=_MAX_ATTR_CHARS
    )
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
    names = []
    patch = {}
    for i, entry in enumerate(entries):
        parts = entry.split(":")
        if len(parts) != 4:
            _fail("boundary_patches entry must be name:first:count:type")
        name, first, count, patch_type = parts
        _check_text(name, "boundary patch name")
        if any(char.isspace() for char in name):
            _fail("boundary patch name contains whitespace")
        if name in patch:
            _fail(f"duplicate boundary patch {name}")
        for label, token in (("first", first), ("count", count), ("type", patch_type)):
            if not _CANONICAL_INT.fullmatch(token) or len(token) > 19:
                _fail(f"boundary patch {label} is not a canonical integer")
        if int(patch_type) > 7:
            _fail("boundary patch type is outside the producer range 0..7")
        start, stop = int(patch_offsets[i]), int(patch_offsets[i + 1])
        segment = patch_ids[start:stop]
        expected_first = int(segment[0]) if len(segment) else 0
        if int(first) != expected_first or int(count) != len(segment):
            _fail("boundary_patches first/count disagree with patch CSR datasets")
        names.append(name)
        patch[name] = segment

    n_cells_attr = _attr_count(attrs, "n_cells", n_cells)
    n_faces_attr = _attr_count(attrs, "n_faces", n_faces)
    source_format = attrs.get("source_format", "unknown")
    _check_text(source_format, "source_format", max_chars=256)
    mesh_hash = attrs.get("mesh_hash", "")
    if type(mesh_hash) is not str or (
        mesh_hash and not re.fullmatch(r"[0-9a-f]{16}", mesh_hash)
    ):
        _fail("mesh_hash must be a 16-digit lowercase hex string")
    if "case_setup_json" not in attrs:
        _fail("missing HDF5 attribute case_setup_json")
    cfg, case_name, rho, mu, velocity, k, omega = _parse_case_setup(
        attrs["case_setup_json"], set(names)
    )

    def face_center(fid):
        vertices = face_vertices[int(face_offsets[fid]) : int(face_offsets[fid + 1])]
        return points[vertices.astype(np.int64)].mean(axis=0)

    # Locate horizontal lower walls on both sides of the step.
    low_candidates = [
        name
        for name in names
        if name in ("upstream_wall", "downstream_wall", "lowerWall")
    ]
    if not low_candidates:
        _fail("no lower-wall boundary patch")
    lower = np.array(
        [face_center(int(fid)) for name in low_candidates for fid in patch[name]]
    )
    if len(lower) == 0:
        _fail("lower-wall boundary patches contain no faces")
    upstream = lower[(lower[:, 0] < -1e-10) & (np.abs(lower[:, 1] - H_REF) < 1e-5)]
    downstream = lower[(lower[:, 0] > 1e-10) & (np.abs(lower[:, 1]) < 1e-5)]
    if len(upstream) == 0 or len(downstream) == 0:
        _fail("cannot locate both horizontal lower walls")
    y_up = float(np.median(upstream[:, 1]))
    y_down = float(np.median(downstream[:, 1]))
    h = y_up - y_down
    if not h > 0:
        _fail("invalid step")
    top = float(points[:, 1].max())
    if not top > y_up:
        _fail("channel top is not above the upstream lower wall")
    # Independent geometrical proxy only (never a converged wall y+).
    d_first = []
    for name in low_candidates:
        for fid in patch[name]:
            fid = int(fid)
            fp = face_center(fid)
            if fp[0] <= 0 or abs(fp[1]) > 1e-8:
                continue
            owner = int(owners[fid])
            cell_face_ids = cell_faces[
                int(cell_offsets[owner]) : int(cell_offsets[owner + 1])
            ]
            unique = np.unique(
                np.concatenate(
                    [
                        face_vertices[int(face_offsets[j]) : int(face_offsets[j + 1])]
                        for j in cell_face_ids
                    ]
                )
            )
            cg = points[unique.astype(np.int64)].mean(axis=0)
            if not cg[1] > fp[1]:
                _fail("downstream first-cell centre is not above its wall face")
            d_first.append(float(cg[1] - fp[1]) / h)
    if not d_first:
        _fail("no downstream first-cell distances")
    nu = mu / rho
    nut_nu = k / (omega * nu) if k is not None and omega is not None else None
    result = {
        "case_file": str(path),
        "case_name": case_name,
        "n_cells": n_cells_attr,
        "n_faces": n_faces_attr,
        "source_format": source_format,
        "x_min_h": float(points[:, 0].min() / h),
        "x_max_h": float(points[:, 0].max() / h),
        "h_m": h,
        "y_upper_h": float((top - y_down) / h),
        "downstream_first_cell_d_over_h": {
            "min": min(d_first),
            "median": float(np.median(d_first)),
            "max": max(d_first),
            "method": "HDF5 owner-cell vertex mean to horizontal face; geometry only",
        },
        "h_upstream": float((top - y_up) / h),
        "h_downstream": float((top - y_down) / h),
        "expansion_ratio": float((top - y_down) / (top - y_up)),
        "rho": rho,
        "mu": mu,
        "nu": nu,
        "u_in": velocity,
        "re_h": float(velocity * h / nu),
        "k_in": k,
        "omega_in": omega,
        "nut_over_nu_in": nut_nu,
        "boundary_names": names,
        "mesh_fingerprint": mesh_hash,
        "case_setup": cfg,
    }
    for key, value in result.items():
        if type(value) is float and not math.isfinite(value):
            _fail(f"derived geometry value {key} is not finite")
    return result


def _validate_jsonable(value, label="case"):
    stack = [(value, 0)]
    while stack:
        item, depth = stack.pop()
        if depth > 100:
            _fail(f"{label} is too deeply nested")
        if item is None or type(item) in (bool, int, str):
            continue
        if type(item) is float:
            if not math.isfinite(item):
                _fail(f"{label} contains a non-finite number")
        elif type(item) is list:
            stack.extend((child, depth + 1) for child in item)
        elif type(item) is dict:
            if any(type(key) is not str for key in item):
                _fail(f"{label} contains a non-string key")
            stack.extend((child, depth + 1) for child in item.values())
        else:
            _fail(f"{label} contains a non-JSON value of type {type(item).__name__}")


def validate_one(case):
    if type(case) is not dict:
        _fail("case summary must be a dict")
    check = gate_reference_geometry(case)
    out = {k: v for k, v in case.items() if k != "case_setup"}
    _validate_jsonable(out)
    out["geometry_checks"] = check
    out["geometry_status"] = (
        "MATCHES_REFERENCE_DOMAIN"
        if check["pass_reference_domain"]
        else "NOT_REFERENCE_DOMAIN"
    )
    out["sst_wall_law_equivalence"] = "UNVERIFIED"
    out["native_full_linear_certificates"] = "MISSING"
    out["converged_physical_state"] = False
    out["physical_validation_authorized"] = False
    out["physical_validation_reason"] = (
        "Even correct geometry requires matched BCs, native wall laws, convergence and multi-grid V&V."
    )
    return out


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


def _atomic_write(path, data, forbidden=()):
    """Write bytes atomically, refusing symlink targets and input aliases."""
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


def _figure_bytes(fig):
    buffer = io.BytesIO()
    try:
        fig.savefig(buffer, dpi=200, format="png")
    finally:
        plt.close(fig)
    return buffer.getvalue()


def _validate_plot_cases(cases):
    if type(cases) is not list or not 1 <= len(cases) <= 100:
        _fail("cases must be a non-empty list")
    for case in cases:
        if type(case) is not dict:
            _fail("each case must be a dict")
        if type(case.get("n_cells")) is not int or case["n_cells"] <= 0:
            _fail("case n_cells must be a positive int")
        for key in ("x_min_h", "x_max_h", "h_upstream", "h_downstream"):
            _exact_number(case.get(key), f"case {key}")
        if not case["x_min_h"] < case["x_max_h"]:
            _fail("case x range is empty")
        if case["h_upstream"] <= 0 or case["h_downstream"] <= 0:
            _fail("case channel heights must be positive")
        for key in ("k_in", "omega_in", "nut_over_nu_in"):
            value = case.get(key)
            if value is not None and _exact_number(value, f"case {key}") < 0:
                _fail(f"case {key} must be non-negative")
        if case.get("omega_in") == 0:
            _fail("case omega_in must be positive when present")
    return cases


def _render_geometry(cases):
    _validate_plot_cases(cases)
    fig, ax = plt.subplots(figsize=(11.4, 5.5))
    # Actual measured HDF5 extents are represented as scaled channel profiles.
    # We use normalized step-aligned y=0 and upstream floor y=1 for both.
    colors = ["#b55e33", "#0a78a5", "#3d7a44", "#6b4fa1"]
    for n, case in enumerate(cases):
        c = colors[n % len(colors)]
        x0 = max(case["x_min_h"], -25)
        x1 = min(case["x_max_h"], 52)
        top = case["h_downstream"]
        label = (
            f"{case['n_cells']:,} cellules: top={top:g}H, amont={case['h_upstream']:g}H"
        )
        ax.plot([x0, 0, 0, x1], [1, 1, 0, 0], color=c, lw=2, alpha=0.9)
        ax.plot([x0, x1], [top, top], color=c, lw=2, alpha=0.9, label=label)
        ax.scatter([x0, x1], [top, top], color=c, s=20)
    ax.hlines(
        9,
        -25,
        52,
        linestyles="dotted",
        colors="black",
        linewidth=1.1,
        label="Référence exp. (top=9H)",
    )
    ax.axvline(0, color="gray", lw=0.7)
    ax.set(
        xlim=(-25, 52),
        ylim=(-0.8, 10.5),
        xlabel="x/H (fenêtre près de la marche)",
        ylabel="y/H (origine paroi aval)",
        title="Géométrie BFS mesurée dans les HDF5, comparée à la référence 8H→9H",
    )
    ax.set_aspect("auto")
    ax.grid(alpha=0.15)
    ax.legend(loc="lower left", fontsize=9)
    fig.tight_layout()
    geometry_png = _figure_bytes(fig)
    # Objective turbulence inlet contrast, two logarithmic panels.
    fig, axes = plt.subplots(1, 3, figsize=(12, 4.5))
    entries = [
        ("k entrée (m²/s²)", "k_in", K_REF),
        ("ω entrée (1/s)", "omega_in", OMEGA_REF),
        ("νt/ν entrée", "nut_over_nu_in", 0.009),
    ]
    for ax, (name, key, reference) in zip(axes, entries):
        labels = [f"CFDX {c['n_cells']}" for c in cases] + ["TH03 V4 / OpenFOAM"]
        vals = [float(c[key]) if c.get(key) is not None else np.nan for c in cases] + [
            reference
        ]
        ax.bar(
            labels,
            vals,
            color=[colors[i % len(colors)] for i in range(len(cases))] + ["#777777"],
        )
        ax.set_yscale("log")
        ax.set(title=name)
        ax.tick_params(axis="x", rotation=25)
        ax.grid(axis="y", alpha=0.2)
    fig.suptitle(
        "Conditions SST réellement écrites dans les HDF5 — ne pas confondre turbulence et géométrie"
    )
    fig.tight_layout()
    return geometry_png, _figure_bytes(fig)


def plot_geometry(cases, out):
    out = _check_output_dir(out)
    geometry_png, sst_png = _render_geometry(cases)
    _atomic_write(out / "13_geometrie_BFS152_vs_20540.png", geometry_png)
    _atomic_write(out / "14_contraste_entree_sst.png", sst_png)


_REJECTED_LINE = re.compile(
    rf"^CFDX nonlinear iteration (0|[1-9][0-9]{{0,9}}) rejected; "
    rf"retry=(0|[1-9][0-9]{{0,9}}) alpha_u=({_SIGNED_NUMBER}) "
    rf"alpha_p=({_SIGNED_NUMBER}) reason=(.*)$"
)
_PRESSURE_REASON = re.compile(
    rf"^solve_steady_incompressible: pressure-correction solve did not converge "
    rf"\(status=(0|[1-9][0-9]{{0,9}}), iterations=(0|[1-9][0-9]{{0,9}}), "
    rf"residual=({_UNSIGNED_NUMBER}), relative=({_UNSIGNED_NUMBER})\)$"
)


def pressure_failure_evidence(logfile, execution, relative_target=1e-11):
    """Read only genuine native pressure-rejection evidence, never certify a run."""
    target = _exact_number(relative_target, "relative_target")
    if target <= 0:
        _fail("relative_target must be positive")
    source = _read_bounded_text(logfile, "pressure log", _MAX_LOG_BYTES)
    trials = []
    seen_retries = set()
    for line in source.splitlines():
        if not line.startswith("CFDX nonlinear iteration "):
            continue
        match = _REJECTED_LINE.fullmatch(line)
        if match is None:
            _fail("malformed native nonlinear rejection line")
        iteration, retry, alpha_u, alpha_p, reason = match.groups()
        _exact_number(float(alpha_u), "alpha_u")
        _exact_number(float(alpha_p), "alpha_p")
        if "pressure-correction" not in reason:
            continue
        pressure = _PRESSURE_REASON.fullmatch(reason)
        if pressure is None:
            _fail("malformed native pressure-rejection reason")
        if int(iteration) != 1:
            _fail(
                "pressure-rejection evidence is only labelled for the first "
                "nonlinear iteration (zero accepted outer iterations)"
            )
        if int(retry) in seen_retries:
            _fail("duplicate native pressure-rejection retry")
        seen_retries.add(int(retry))
        status, iterations, residual, relative = pressure.groups()
        row = {
            "trial": len(trials) + 1,
            "status": int(status),
            "iterations": int(iterations),
            "residual_absolute": float(residual),
            "residual_relative": float(relative),
        }
        # SolverStatus: 0=CONVERGED, 1=MAX_ITER_REACHED, 2=DIVERGED,
        # 3=NOT_APPLICABLE. A converged status cannot be a rejection.
        if row["status"] not in (1, 2, 3):
            _fail("native pressure-rejection status is not a failure status")
        if not (
            math.isfinite(row["residual_absolute"])
            and math.isfinite(row["residual_relative"])
            and row["residual_relative"] > 0
            and row["residual_absolute"] >= 0
        ):
            _fail("nonfinite native pressure residual")
        trials.append(row)
        if len(trials) > 10_000:
            _fail("too many native pressure-rejection trials")
    if not trials:
        _fail("no native pressure-rejection evidence")
    execution_text = _read_bounded_text(
        execution, "pressure execution record", _MAX_EXECUTION_BYTES
    )
    execution_data = _strict_json(execution_text, "pressure execution record")
    if type(execution_data) is not dict:
        _fail("pressure execution record must be a JSON object")
    if (
        execution_data.get("converged") is not False
        or type(execution_data.get("process_exit_code")) is not int
        or execution_data["process_exit_code"] != 2
    ):
        _fail("unexpected physical solution status for pressure rejection")
    return {
        "schema": "CFDX-PRESSURE-FAIL-REPLAY/V78",
        "target_relative": target,
        "process_exit_code": 2,
        "outer_iterations_accepted": 0,
        "converged": False,
        "trials": trials,
        "min_relative": min(r["residual_relative"] for r in trials),
        "physical_validation_authorized": False,
    }


def _render_pressure_failures(evidence):
    if type(evidence) is not dict:
        _fail("pressure evidence must be a dict")
    trials = evidence.get("trials")
    if type(trials) is not list or not 1 <= len(trials) <= 10_000:
        _fail("pressure evidence trials must be a non-empty list")
    target = _exact_number(evidence.get("target_relative"), "target_relative")
    if target <= 0:
        _fail("target_relative must be positive")
    for index, row in enumerate(trials, 1):
        if type(row) is not dict or row.get("trial") != index:
            _fail("pressure evidence trials must be sequential")
        if type(row.get("trial")) is not int:
            _fail("pressure evidence trial must be an int")
        if _exact_number(row.get("residual_relative"), "residual_relative") <= 0:
            _fail("residual_relative must be positive")
    fig, ax = plt.subplots(figsize=(8.5, 4.4))
    y = [r["residual_relative"] for r in trials]
    ax.bar([r["trial"] for r in trials], y, color="#555e72")
    ax.axhline(
        target,
        color="#b43732",
        linestyle="--",
        label=f"Tolérance native {target:g}, inchangée",
    )
    ax.set(
        xlabel="Tentative de correction pression (première itération extérieure)",
        ylabel="Résidu linéaire relatif vrai",
        yscale="log",
        title=(
            f"CFDX : {len(trials)} correction(s) pression rejetée(s), 0 état accepté"
        ),
    )
    ax.set_xticks([r["trial"] for r in trials])
    ax.grid(axis="y", alpha=0.2)
    ax.legend(loc="upper right", fontsize=9)
    fig.tight_layout()
    return _figure_bytes(fig)


def plot_pressure_failures(evidence, out):
    out = _check_output_dir(out)
    _atomic_write(
        out / "17_bfs20540_echecs_pression_natifs.png",
        _render_pressure_failures(evidence),
    )


class _CliError(Exception):
    pass


class _Parser(argparse.ArgumentParser):
    def error(self, message):
        raise _CliError(message)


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
    absolute.mkdir(parents=True, exist_ok=True)
    return _check_output_dir(absolute)


def _input_identity(path):
    try:
        info = os.lstat(path)
    except OSError:
        return None
    return (info.st_dev, info.st_ino)


def main(argv=None):
    parser = _Parser(description=__doc__, allow_abbrev=False)
    parser.add_argument("case_h5", nargs="+", type=Path)
    parser.add_argument("--out-dir", type=Path, required=True)
    parser.add_argument("--pressure-log", type=Path)
    parser.add_argument("--pressure-execution", type=Path)
    try:
        raw_argv = list(sys.argv[1:] if argv is None else argv)
        if any(type(arg) is not str for arg in raw_argv):
            _fail("command-line arguments must be strings")
        for option in ("--out-dir", "--pressure-log", "--pressure-execution"):
            occurrences = sum(
                1 for arg in raw_argv if arg == option or arg.startswith(option + "=")
            )
            if occurrences > 1:
                _fail(f"duplicate option {option}")
        args = parser.parse_args(raw_argv)
        if bool(args.pressure_log) != bool(args.pressure_execution):
            _fail("provide both pressure log and execution record")
        seen_cases = set()
        for case_path in args.case_h5:
            key = os.path.abspath(case_path)
            identity = _input_identity(case_path)
            if key in seen_cases or (identity is not None and identity in seen_cases):
                _fail("duplicate case file")
            seen_cases.add(key)
            if identity is not None:
                seen_cases.add(identity)
        # Validate and render everything before creating the output
        # directory, so a failure leaves no partial output behind.
        cases = [validate_one(read_case(p)) for p in args.case_h5]
        data = {
            "schema": "CFDX-BFS-REFERENCE-COMPARABILITY/V78",
            "cases": cases,
            "source_reference": "NASA TMR 2DBFS: experiment 8H upstream, 9H downstream, Uref near x/H=-4",
            "geometry_only_not_physics": True,
        }
        outputs = [
            (
                "comparabilite_geometrie_v78.json",
                (json.dumps(data, indent=2, allow_nan=False) + "\n").encode(),
            )
        ]
        geometry_png, sst_png = _render_geometry(cases)
        outputs.append(("13_geometrie_BFS152_vs_20540.png", geometry_png))
        outputs.append(("14_contraste_entree_sst.png", sst_png))
        if args.pressure_log:
            evidence = pressure_failure_evidence(
                args.pressure_log, args.pressure_execution
            )
            outputs.append(
                (
                    "pression_native_20540_v78.json",
                    (json.dumps(evidence, indent=2, allow_nan=False) + "\n").encode(),
                )
            )
            outputs.append(
                (
                    "17_bfs20540_echecs_pression_natifs.png",
                    _render_pressure_failures(evidence),
                )
            )
        forbidden = {
            identity
            for identity in (
                [_input_identity(p) for p in args.case_h5]
                + [
                    _input_identity(p)
                    for p in (args.pressure_log, args.pressure_execution)
                    if p is not None
                ]
            )
            if identity is not None
        }
        out = _prepare_output_dir(args.out_dir)
        # Pre-check every target before writing any of them.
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
    for c in cases:

        def fmt(value):
            return "None" if value is None else f"{value:.5g}"

        print(
            f"{c['n_cells']}: {c['geometry_status']} "
            f"up={c['h_upstream']:.6g}H down={c['h_downstream']:.6g}H "
            f"k={fmt(c['k_in'])} omega={fmt(c['omega_in'])} "
            f"nut/nu={fmt(c['nut_over_nu_in'])} VALIDATED=0"
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
