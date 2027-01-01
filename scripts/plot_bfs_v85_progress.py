"""CFDX V85 diagnostic: physical-residual ledger + identical-scale VTU maps.

Uses PyVista when installed, or explicitly reports VTK fallback. Never treats
provisional states as converged. No inference of wall-Cf or reattachment from
Ux alone. Every accepted iteration is certified by the native COMMITTED marker.

Inputs fail closed: the native ledger must be producer-shaped, each scheduled committed
snapshot must have exactly one matching VTU on the same geometry, the HDF5
topology is validated before use, and outputs go to a fresh directory that is
removed again if anything fails (never overwritten, never through a symlink).
"""

from __future__ import annotations

import argparse
import csv
import importlib.util
import itertools
import json
import math
import os
import re
import shutil
import stat
import sys
from pathlib import Path

import h5py
import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.cm import ScalarMappable
from matplotlib.colors import Normalize

V83_SCRIPT = Path(__file__).resolve().parent / "plot_bfs_v83_pyvista.py"
spec = importlib.util.spec_from_file_location("cfdx_v83_vtk_pyvista", V83_SCRIPT)
if spec is None or spec.loader is None:
    raise ImportError(f"cannot load V83 base script: {V83_SCRIPT}")
base = importlib.util.module_from_spec(spec)
spec.loader.exec_module(base)

FIELDS = ("U", "U_global", "p_continuity", "k", "omega", "merit")
H_STEP = 0.0127
EXPECTED_CELLS = 20540
MAX_LOG_BYTES = 64 * 1024 * 1024
MAX_RECORDS = 1_000_000
_INT_RE = re.compile(r"(0|[1-9][0-9]*)\Z")
_FLOAT_RE = re.compile(r"[+-]?([0-9]+(\.[0-9]*)?|\.[0-9]+)([eE][+-]?[0-9]+)?\Z")
_REASON_RE = re.compile(r"[a-z0-9_]+\Z")
_VTU_RE = re.compile(r"result_(0|[1-9][0-9]*)\.vtu\Z")
_VTU_LOOSE_RE = re.compile(r"result_([0-9]+)\.vtu\Z")
_TRIAL_KEYS = {
    "iteration",
    "accepted",
    "baseline",
    "nonmonotone",
    "reason",
    "k_debt",
    "omega_debt",
    "qualified",
    *FIELDS,
}
_COMMIT_KEYS = {
    "iteration",
    "committed",
    "k_debt",
    "omega_debt",
    "converged",
    "qualified",
    *FIELDS,
}


def _parse_record(line, marker, keys):
    tokens = line.split(" ")
    if tokens[0] != marker or any(not t for t in tokens):
        raise ValueError(f"malformed {marker} record")
    row = {}
    for token in tokens[1:]:
        key, sep, value = token.partition("=")
        if not sep or not value or key in row:
            raise ValueError(f"malformed/duplicated field in {marker} record")
        row[key] = value
    if set(row) != keys:
        raise ValueError(f"{marker} record is not producer-shaped: {sorted(row)}")
    return row


def _int_field(row, key, minimum):
    if not _INT_RE.fullmatch(row[key]):
        raise ValueError(f"{key} is not a producer integer: {row[key]!r}")
    value = int(row[key])
    if value < minimum or value > 2**31 - 1:
        raise ValueError(f"{key} out of range: {value}")
    return value


def _flag_field(row, key):
    if row[key] not in ("0", "1"):
        raise ValueError(f"{key} is not a producer flag: {row[key]!r}")
    return row[key]


def _residuals(row):
    entry = {}
    for key in FIELDS:
        if not _FLOAT_RE.fullmatch(row[key]):
            raise ValueError(f"{key} is not a producer number: {row[key]!r}")
        value = float(row[key])
        if not math.isfinite(value) or value < 0:
            raise ValueError("Nonfinite/negative native physical residual")
        entry[key] = value
    return entry


def scan_ledger(path):
    data = base._read_bounded(path, "native log", MAX_LOG_BYTES)
    try:
        text = data.decode("utf-8")
    except UnicodeDecodeError as exc:
        raise ValueError("native log is not UTF-8") from exc
    trials = []
    numbers = []
    for raw in text.splitlines():
        if raw.strip() != raw and (
            "GLOBAL_PROGRESS_TRIAL_V85" in raw or "GLOBAL_PROGRESS_COMMITTED_V85" in raw
        ):
            raise ValueError("indented V85 record is not producer-shaped")
        if raw.startswith("GLOBAL_PROGRESS_TRIAL_V85"):
            row = _parse_record(raw, "GLOBAL_PROGRESS_TRIAL_V85", _TRIAL_KEYS)
            _int_field(row, "iteration", 1)
            for key in ("accepted", "baseline", "nonmonotone"):
                _flag_field(row, key)
            if _flag_field(row, "qualified") != "0":
                raise ValueError("qualified V85 trial is not a progress record")
            if not _REASON_RE.fullmatch(row["reason"]):
                raise ValueError(f"bad trial reason: {row['reason']!r}")
            _int_field(row, "k_debt", 0)
            _int_field(row, "omega_debt", 0)
            _residuals(row)
            trials.append(row)
        elif raw.startswith("GLOBAL_PROGRESS_COMMITTED_V85"):
            row = _parse_record(raw, "GLOBAL_PROGRESS_COMMITTED_V85", _COMMIT_KEYS)
            entry = {"iteration": _int_field(row, "iteration", 1)}
            entry.update(_residuals(row))
            if _int_field(row, "committed", 1) > entry["iteration"]:
                raise ValueError("committed count exceeds its iteration")
            _int_field(row, "k_debt", 0)
            _int_field(row, "omega_debt", 0)
            if _flag_field(row, "qualified") != "0" or (
                _flag_field(row, "converged") != "0"
            ):
                raise ValueError(
                    "This script requires nonconverged native provisional states"
                )
            numbers.append(entry)
        if len(trials) + len(numbers) > MAX_RECORDS:
            raise ValueError("native log has too many V85 records")
    if any(b["iteration"] <= a["iteration"] for a, b in itertools.pairwise(numbers)):
        raise ValueError("Non-increasing committed iteration records")
    return trials, numbers


def _dataset(group, name):
    link = group.get(name, getlink=True)
    if not isinstance(link, h5py.HardLink):
        raise ValueError(f"HDF5 {name} is missing or not a hard-linked dataset")  # noqa: TRY004
    obj = group[name]
    if not isinstance(obj, h5py.Dataset):
        raise ValueError(f"HDF5 {name} is not a dataset")  # noqa: TRY004
    if obj.size > base.MAX_MESH_ITEMS * 3:
        raise ValueError(f"HDF5 {name} is too large")
    return obj


def _int_array(group, name):
    obj = _dataset(group, name)
    if obj.dtype.kind not in "iu" or obj.ndim != 1:
        raise ValueError(f"HDF5 {name} must be a 1-D integer dataset")
    return np.asarray(obj[...], dtype=np.int64)


def _offsets(values, name, total):
    if values.size == 0 or values[0] != 0 or np.any(np.diff(values) < 0):
        raise ValueError(f"HDF5 {name} is not a monotone offset array")
    if values[-1] != total:
        raise ValueError(f"HDF5 {name} does not end at the item count")
    return values


def _mesh_points_and_centres(h5file):
    path = base._as_path(h5file, "HDF5 input")
    fd, _info = base._open_regular(path, "HDF5 input", base.MAX_INPUT_BYTES)
    try:
        with os.fdopen(fd, "rb") as handle, h5py.File(handle, "r") as f:
            pts_obj = _dataset(f, "points")
            if pts_obj.dtype.kind != "f" or pts_obj.ndim != 2 or pts_obj.shape[1] != 3:
                raise ValueError("HDF5 points must be an (n, 3) float dataset")
            if pts_obj.shape[0] == 0 or pts_obj.shape[0] > base.MAX_MESH_ITEMS:
                raise ValueError("HDF5 points count out of range")
            pts = np.asarray(pts_obj[...], dtype=np.float64)
            co = _int_array(f, "cell_offsets")
            cf = _int_array(f, "cell_faces")
            fo = _int_array(f, "face_offsets")
            fv = _int_array(f, "face_vertices")
    except ValueError:
        raise
    except Exception as exc:
        raise ValueError(f"HDF5 input is not readable: {path}") from exc
    if len(co) - 1 != EXPECTED_CELLS:
        raise ValueError("Expected exact 20540-cell qualification geometry")
    if not np.isfinite(pts).all() or not np.isfinite(pts / H_STEP).all():
        raise ValueError("HDF5 points are not finite")
    _offsets(co, "cell_offsets", len(cf))
    _offsets(fo, "face_offsets", len(fv))
    if np.any(np.diff(co) < 1) or np.any(np.diff(fo) < 1):
        raise ValueError("HDF5 cell/face without faces/vertices")
    if len(cf) and (cf.min() < 0 or cf.max() >= len(fo) - 1):
        raise ValueError("HDF5 cell_faces id out of range")
    if len(fv) and (fv.min() < 0 or fv.max() >= len(pts)):
        raise ValueError("HDF5 face_vertices id out of range")
    centres = np.empty((EXPECTED_CELLS, 3), np.float64)
    for i in range(EXPECTED_CELLS):
        faces = cf[co[i] : co[i + 1]]
        vertex = np.unique(np.concatenate([fv[fo[j] : fo[j + 1]] for j in faces]))
        if vertex.size < 3:
            raise ValueError("HDF5 cell has fewer than 3 distinct vertices")
        centres[i] = pts[vertex].mean(axis=0)
    if not np.isfinite(centres).all():
        raise ValueError("HDF5 cell centres are not finite")
    return pts, centres


def mesh_centres(h5file):
    return _mesh_points_and_centres(h5file)[1]


def _discover_vtu(cases, accepted_ids, iteration_limit=None):
    if not accepted_ids:
        raise ValueError("no committed snapshot candidates")
    last = max(accepted_ids)
    if iteration_limit is not None and (
        type(iteration_limit) is not int or not last <= iteration_limit <= 2**31 - 1
    ):
        raise ValueError("iteration limit is invalid or precedes a committed state")
    scheduled = {
        it for it in accepted_ids if it <= 10 or it % 10 == 0 or it == iteration_limit
    }
    # With no supplied limit, the last non-cadence snapshot is permitted
    # (it may be the configured final iteration), but cannot be required.
    optional_last = {last} if iteration_limit is None else set()
    allowed = scheduled | optional_last
    cases = base._as_path(cases, "states directory")
    try:
        info = os.lstat(cases)
    except OSError as exc:
        raise ValueError(f"states directory is not accessible: {cases}") from exc
    if not stat.S_ISDIR(info.st_mode):
        raise ValueError(f"states must be a real directory: {cases}")
    found = {}
    for entry in sorted(cases.iterdir(), key=lambda p: p.name):
        loose = _VTU_LOOSE_RE.fullmatch(entry.name)
        if loose is None:
            if entry.name.startswith("result_") and entry.name.endswith(".vtu"):
                raise ValueError(f"malformed VTU name in states: {entry.name}")
            continue
        iteration = int(loose.group(1))
        if iteration not in accepted_ids:
            continue
        if iteration not in allowed:
            raise ValueError(f"VTU {entry.name} is not a scheduled committed snapshot")
        if _VTU_RE.fullmatch(entry.name) is None or iteration in found:
            raise ValueError(f"duplicated/non-canonical VTU for iteration {iteration}")
        found[iteration] = entry
    missing = sorted(scheduled - set(found))
    if missing:
        raise RuntimeError(
            f"No VTU matches scheduled committed iteration(s) {missing}: "
            "will not plot a partial history"
        )
    if not found:
        raise RuntimeError("No matching committed snapshots to plot")
    return [found[i] for i in sorted(found)]


def _same_geometry(a, b):
    from vtk.util.numpy_support import vtk_to_numpy

    if a.GetNumberOfPoints() != b.GetNumberOfPoints():
        return False
    if a.GetNumberOfCells() != b.GetNumberOfCells():
        return False
    pa = np.asarray(vtk_to_numpy(a.GetPoints().GetData()), dtype=np.float64)
    pb = np.asarray(vtk_to_numpy(b.GetPoints().GetData()), dtype=np.float64)
    if not np.array_equal(pa, pb):
        return False

    # GetCellTypes() replaces the deprecated GetCellTypesArray() (VTK >= 9.6
    # warns); both return the per-cell type array when available.
    def cell_types(grid):
        try:
            # VTK 9.6+ exposes the per-cell array via this zero-argument overload.
            types = grid.GetCellTypes()
        except (AttributeError, TypeError):
            # Older VTK exposes a different one-argument GetCellTypes overload.
            types = None
        return types if types is not None else grid.GetCellTypesArray()

    types_a, types_b = cell_types(a), cell_types(b)
    if not np.array_equal(
        np.asarray(vtk_to_numpy(types_a)), np.asarray(vtk_to_numpy(types_b))
    ):
        return False
    ca = a.GetCells()
    cb = b.GetCells()
    if ca is None or cb is None:
        return False
    if hasattr(ca, "GetConnectivityArray") and hasattr(cb, "GetConnectivityArray"):
        # GetData() is deprecated in VTK >= 9.6; connectivity+offsets is the
        # same topology in the modern accessors.
        return bool(
            np.array_equal(
                np.asarray(vtk_to_numpy(ca.GetConnectivityArray())),
                np.asarray(vtk_to_numpy(cb.GetConnectivityArray())),
            )
            and np.array_equal(
                np.asarray(vtk_to_numpy(ca.GetOffsetsArray())),
                np.asarray(vtk_to_numpy(cb.GetOffsetsArray())),
            )
        )
    da = np.asarray(vtk_to_numpy(ca.GetData()))
    db = np.asarray(vtk_to_numpy(cb.GetData()))
    return bool(np.array_equal(da, db))


def _write_text(dest, text):
    temp = base._temp_sibling(dest, dest.suffix or ".tmp")
    try:
        temp.write_text(text, encoding="utf-8")
        base._publish(temp, dest, "output")
    finally:
        temp.unlink(missing_ok=True)


def _save_fig(fig, dest):
    temp = base._temp_sibling(dest, ".png")
    try:
        fig.savefig(temp, dpi=155, format="png")
        base._check_png_temp(temp, "figure output")
        base._publish(temp, dest, "figure output")
    finally:
        plt.close(fig)
        temp.unlink(missing_ok=True)


def make_figures(log, cases, h5, out, backend="auto", *, iteration_limit=None):
    if backend not in ("auto", "vtk", "pyvista"):
        raise ValueError(f"unknown backend: {backend!r}")
    log = base._as_path(log, "native log")
    h5 = base._as_path(h5, "HDF5 input")
    out = base._as_path(out, "output directory")
    if os.path.lexists(out):
        raise ValueError(f"output directory already exists, refusing: {out}")
    parent = out.parent if str(out.parent) else Path(".")
    try:
        parent_info = os.lstat(parent)
    except OSError as exc:
        raise ValueError(f"output parent does not exist: {parent}") from exc
    if not stat.S_ISDIR(parent_info.st_mode):
        raise ValueError(f"output parent is not a directory: {parent}")
    trials, rows = scan_ledger(log)
    if not rows:
        raise RuntimeError("No native V85 COMMITTED records: will not fabricate plots")
    accepted_ids = {r["iteration"] for r in rows}
    vtu_files = _discover_vtu(cases, accepted_ids, iteration_limit)
    if backend == "auto":
        backend = "pyvista" if importlib.util.find_spec("pyvista") else "vtk"
    from vtk.util.numpy_support import numpy_to_vtk

    states = []
    for file in vtu_files:
        grid, arrays = base.load_vtu(file)
        if grid.GetNumberOfCells() != EXPECTED_CELLS:
            raise ValueError("Wrong native mesh")
        if any(
            len(arrays[k]) != EXPECTED_CELLS for k in ("u_x", "u_y", "p", "k", "omega")
        ):
            raise ValueError("VTU field length does not match the mesh")
        iteration = int(file.stem.split("_")[-1])
        field_data = grid.GetFieldData()
        meta = field_data.GetArray("iteration") if field_data else None
        if meta is not None and (
            meta.GetNumberOfTuples() != 1
            or meta.GetNumberOfComponents() != 1
            or float(meta.GetTuple1(0)) != iteration
        ):
            raise ValueError(f"VTU iteration metadata does not match {file.name}")
        states.append((iteration, file, grid, arrays))
    for _i, _f, grid, _a in states[1:]:
        if not _same_geometry(states[0][2], grid):
            raise ValueError(
                "states do not share the same geometry/topology; "
                "refusing index-wise comparison"
            )
    h5_points, centres = _mesh_points_and_centres(h5)
    # The backflow mask comes from the HDF5 centres, so the HDF5 mesh must be
    # the VTU mesh (same points, same order; VTU points are already scaled by
    # 1/H in load_vtu). Producer VTU ASCII carries 12 significant digits.
    from vtk.util.numpy_support import vtk_to_numpy

    vtu_points = np.asarray(
        vtk_to_numpy(states[0][2].GetPoints().GetData()), dtype=np.float64
    )
    if vtu_points.shape != h5_points.shape or not np.allclose(
        vtu_points, h5_points / H_STEP, rtol=1e-9, atol=1e-9
    ):
        raise ValueError(
            "HDF5 geometry does not match the VTU states; "
            "refusing to apply its cell centres to another mesh"
        )
    x, y = centres[:, 0] / H_STEP, centres[:, 1] / H_STEP
    mask = (x >= 0) & (x <= 20) & (y >= 0) & (y <= 3)
    if not mask.any():
        raise ValueError("no HDF5 cell centre in the near-step window")
    stats = []
    for iteration, file, _grid, arr in states:
        ux, uy, pressure = arr["u_x"], arr["u_y"], arr["p"]
        recirc = ux < 0
        on = recirc & mask
        stats.append(
            {
                "iteration": iteration,
                "vtu": str(file),
                "sha256": base.checksum(file),
                "n_cells": len(ux),
                "negative_ux_cells": int(np.count_nonzero(recirc)),
                "backflow_fraction_near_step": float(np.mean(recirc[mask])),
                "backflow_x_min_H": float(x[on].min()) if on.any() else None,
                "backflow_x_max_H": float(x[on].max()) if on.any() else None,
                "ux_min": float(ux.min()),
                "ux_max": float(ux.max()),
                "uy_min": float(uy.min()),
                "uy_max": float(uy.max()),
                "pressure_min_pa": float(pressure.min()),
                "pressure_max_pa": float(pressure.max()),
                "k_max": float(arr["k"].max()),
                "omega_max": float(arr["omega"].max()),
                "raw_velocity_pressures_only": "provisional, not physically converged",
            }
        )
    # Consistent domain, cell fields, and scales are mandatory for comparisons.
    lim = base.color_limits([s[3] for s in states])
    lim["u_x"] = (min(-10.0, lim["u_x"][0]), lim["u_x"][1])
    near = (-2, 20, -0.2, 3.2)
    manifest = {
        "case": "BFS20540",
        "status": "provisional_not_converged",
        "actual_pyvista_execution": backend == "pyvista",
        "renderer": backend,
        "native_log": str(log),
        "native_log_sha256": base.checksum(log),
        "hdf5": str(h5),
        "hdf5_sha256": base.checksum(h5),
        "accepted_iterations": [r["iteration"] for r in rows],
        "plotted_iterations": [s[0] for s in states],
        "requested_iteration_limit": iteration_limit,
        "rejected_trials": sum(t.get("accepted") == "0" for t in trials),
        "states": stats,
        "scales": {k: list(v) for k, v in lim.items()},
        "maps": [],
        "limitations": [
            "No final V8 certificate",
            "No native wall friction Cf from these VTU fields",
            "Pressure exported is not verified static pressure/Cp",
            "Ux sign alone does not locate skin-friction reattachment",
            "No field comparison performed against an unaccepted candidate",
        ],
    }
    json.dumps(manifest, allow_nan=False)  # reject non-finite before writing

    if iteration_limit is None:
        manifest["limitations"].append(
            "Configured iteration limit not supplied; final off-cadence snapshot completeness is not verified"
        )

    def render(grid, field, limits, cmap, path):
        raw = base._temp_sibling(path, ".png")
        raw.unlink()  # renderer requires an absent destination
        try:
            if backend == "vtk":
                extent = base.render_vtk(
                    base._vtk_surface(grid), field, limits, cmap, near, raw, (1600, 370)
                )
            else:
                extent = base.render_pyvista(
                    grid, field, limits, cmap, near, raw, (1600, 370)
                )
            image = base._load_png(raw, "rendered map")
        finally:
            raw.unlink(missing_ok=True)
        fig = plt.figure(figsize=(13.3, 4.25), facecolor="white")
        try:
            ax = fig.add_axes((0.055, 0.23, 0.90, 0.57))
            ax.imshow(image, extent=extent, origin="upper")
            ax.set_xlim(near[0], near[1])
            ax.set_ylim(near[2], near[3])
            ax.set_aspect("auto")
            ax.plot([-2, 0, 0, 20], [1, 1, 0, 0], color="white", linewidth=1.5)
            ax.set_xlabel("x / H")
            ax.set_ylabel("y / H")
            fig.text(
                0.06, 0.92, path.stem.replace("_", " "), fontsize=14, weight="bold"
            )
            cax = fig.add_axes((0.25, 0.115, 0.52, 0.035))
            cb = fig.colorbar(
                ScalarMappable(norm=Normalize(*limits), cmap=cmap),
                cax=cax,
                orientation="horizontal",
            )
            cb.ax.tick_params(labelsize=9)
            fig.text(
                0.06,
                0.03,
                "CFDX natif · etat provisoire NON CONVERGE · echelle identique "
                "entre etats · moteur " + backend.upper(),
                fontsize=9,
            )
            temp = base._temp_sibling(path, ".png")
            try:
                fig.savefig(temp, dpi=135, format="png")
                base._check_png_temp(temp, "map output")
                base._publish(temp, path, "map output")
            finally:
                temp.unlink(missing_ok=True)
        finally:
            plt.close(fig)

    out.mkdir(parents=False, exist_ok=False)
    try:
        maps = []
        for i, _file, grid, _arr in states:
            for field, cmap in [("u_x", "RdBu_r"), ("p_kpa", "coolwarm")]:
                dest = out / f"carte_iter{i}_{field}.png"
                render(grid, field, lim[field], cmap, dest)
                maps.append(str(dest))
        if len(states) >= 2:
            a, b = states[0], states[-1]
            import vtk

            delta_grid = vtk.vtkUnstructuredGrid()
            delta_grid.DeepCopy(b[2])
            for name, key in [("delta_u_x", "u_x"), ("delta_p_kpa", "p_kpa")]:
                dv = b[3][key] - a[3][key]
                if not np.isfinite(dv).all():
                    raise ValueError("non-finite delta field")
                vmax = max(1e-12, float(np.abs(dv).max()))
                arr = numpy_to_vtk(np.ascontiguousarray(dv), deep=True)
                arr.SetName(name)
                delta_grid.GetCellData().AddArray(arr)
                p = out / f"carte_delta_iter{a[0]}_iter{b[0]}_{name}.png"
                render(delta_grid, name, (-vmax, vmax), "RdBu_r", p)
                maps.append(str(p))
        manifest["maps"] = maps
        # Only actual accepted, committed results (not any rejected probes).
        for filename, fieldnames, records in (
            ("native_accepted_history.csv", ["iteration", *FIELDS], rows),
            ("native_backflow_and_field_ranges.csv", list(stats[0]), stats),
        ):
            temp = base._temp_sibling(out / filename, ".csv")
            try:
                with temp.open("w", newline="", encoding="utf-8") as handle:
                    writer = csv.DictWriter(handle, fieldnames=fieldnames)
                    writer.writeheader()
                    writer.writerows(records)
                base._publish(temp, out / filename, "csv output")
            finally:
                temp.unlink(missing_ok=True)
        xx = [r["iteration"] for r in rows]
        fig, ax = plt.subplots(figsize=(10, 5))
        for field in ("U", "U_global", "k", "omega", "merit"):
            ax.plot(xx, [r[field] for r in rows], marker="o", label=field)
        ax.set_yscale("log")
        ax.set_xlabel("Iteration exterieure effectivement engagee")
        ax.set_ylabel("Residus physiques reels (echelles V8)")
        ax.set_title("BFS20540 · V85 · etats provisoires acceptes, pas de qualif.")
        ax.grid(True, which="both", alpha=0.25)
        ax.legend()
        fig.tight_layout()
        _save_fig(fig, out / "01_residus_physiques_acceptes.png")
        fig, ax = plt.subplots(figsize=(10, 4))
        ax.plot(
            [s["iteration"] for s in stats],
            [s["negative_ux_cells"] for s in stats],
            "o-",
            label="Ux < 0, cellules",
        )
        ax.set_xlabel("Iteration exterieure effectivement engagee")
        ax.set_ylabel("Nombre cellules Ux<0")
        ax.set_title(
            "Recirculation : diagnostic de signe, pas une mesure de recollement"
        )
        ax.grid(alpha=0.25)
        fig.tight_layout()
        _save_fig(fig, out / "02_apparition_contre_courant.png")
        _write_text(
            out / "manifest.json",
            json.dumps(manifest, indent=2, allow_nan=False) + "\n",
        )
    except BaseException:
        shutil.rmtree(out, ignore_errors=True)
        raise
    return manifest


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    parser.add_argument("--native-log", type=Path, required=True)
    parser.add_argument("--states", type=Path, required=True)
    parser.add_argument("--h5", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--backend", choices=("auto", "vtk", "pyvista"), default="auto")
    parser.add_argument(
        "--iteration-limit", type=int, help="Native configured outer iteration limit"
    )
    args = parser.parse_args(argv)
    try:
        manifest = make_figures(
            args.native_log,
            args.states,
            args.h5,
            args.output,
            args.backend,
            iteration_limit=args.iteration_limit,
        )
    except Exception as exc:  # noqa: BLE001 - CLI boundary, never a traceback
        print(f"error: {exc}", file=sys.stderr)
        return 2
    print(json.dumps(manifest, indent=2, allow_nan=False))
    return 0


if __name__ == "__main__":
    sys.exit(main())
