"""BFS20 540: honest cell-data maps from native CFDX VTU files.

PyVista is the preferred renderer; VTK is the explicitly labeled headless
fallback. Both use VTK's original cell data (never vtkCellCenters interpolation).
These maps are diagnostics, not evidence of physical qualification.

Inputs fail closed: VTU/manifest/image inputs must be bounded regular
non-symlink files read as a single snapshot, fixed color scales must come
from a producer-shaped manifest for the same case/height/inlet speed, and
outputs are never overwritten or written through a symlink.
"""

from __future__ import annotations

import argparse
import hashlib
import io
import json
import math
import os
import re
import stat
import sys
import tempfile
from pathlib import Path

import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import colors
from matplotlib.cm import ScalarMappable
from PIL import Image

H_DEFAULT = 0.0127
U_IN_DEFAULT = 44.2
EXPECTED_CELLS = 20540
MAX_INPUT_BYTES = 512 * 1024 * 1024
MAX_MANIFEST_BYTES = 1024 * 1024
MAX_IMAGE_BYTES = 64 * 1024 * 1024
MAX_IMAGE_PIXELS = 40_000_000
MAX_MESH_ITEMS = 5_000_000
MAX_TUPLES = 100_000_000
FIELDS = {
    "u_x": {"title": "Vitesse longitudinale", "unit": "m/s", "cmap": "turbo"},
    "u_y": {"title": "Vitesse transversale", "unit": "m/s", "cmap": "RdBu_r"},
    "u_mag": {"title": "Module de vitesse", "unit": "m/s", "cmap": "turbo"},
    "p_kpa": {
        "title": "Pression p exportée (relative)",
        "unit": "kPa",
        "cmap": "coolwarm",
    },
    "ux_deviation": {
        "title": "Écart Ux - vitesse d'entrée",
        "unit": "m/s",
        "cmap": "RdBu_r",
    },
    "k": {"title": "Énergie turbulente k", "unit": "m²/s²", "cmap": "viridis"},
    "omega_log": {"title": "log10(omega)", "unit": "log10(s⁻¹)", "cmap": "magma"},
}
_REQUIRED = ("u_x", "u_y", "p", "k", "omega")
_OPTIONAL = ("u_z", "nu_t")
_DERIVED = ("u_mag", "ux_deviation", "p_kpa", "omega_log")
_SHA256_RE = re.compile(r"[0-9a-f]{64}\Z")
_COUNT_RE = re.compile(rb'NumberOf(Points|Cells|Tuples)="([0-9]+)"')


def _is_real(value) -> bool:
    return isinstance(value, (int, float, np.integer, np.floating)) and not isinstance(
        value, bool
    )


def _finite(value, label: str) -> float:
    if not _is_real(value) or not math.isfinite(float(value)):
        raise ValueError(f"{label} must be a finite number")
    return float(value)


def _positive_finite(value, label: str) -> float:
    result = _finite(value, label)
    if result <= 0:
        raise ValueError(f"{label} must be finite and positive")
    return result


def _validate_text(value, label: str) -> str:
    if (
        not isinstance(value, str)
        or not value.strip()
        or len(value) > 200
        or any(ord(ch) < 32 or ord(ch) == 127 for ch in value)
    ):
        raise ValueError(f"{label} must be a non-empty single-line string")
    return value


def _validate_limits(limits, label: str = "color limits") -> tuple[float, float]:
    if not isinstance(limits, (tuple, list)) or len(limits) != 2:
        raise ValueError(f"{label} must be a (low, high) pair")
    lo = _finite(limits[0], f"{label} low")
    hi = _finite(limits[1], f"{label} high")
    if not lo < hi:
        raise ValueError(f"{label} must satisfy low < high")
    return (lo, hi)


def _validate_bounds(bounds) -> tuple[float, float, float, float]:
    if not isinstance(bounds, (tuple, list)) or len(bounds) != 4:
        raise ValueError("bounds must be (x_low, x_high, y_low, y_high)")
    xlo, xhi, ylo, yhi = (_finite(v, "bound") for v in bounds)
    if not xlo < xhi or not ylo < yhi:
        raise ValueError("bounds must satisfy low < high on both axes")
    return (xlo, xhi, ylo, yhi)


def _validate_window(window) -> tuple[int, int]:
    if not isinstance(window, (tuple, list)) or len(window) != 2:
        raise ValueError("window must be a (width, height) pair")
    dims = []
    for value in window:
        if isinstance(value, bool) or not isinstance(value, (int, np.integer)):
            raise ValueError("window dimensions are invalid")  # noqa: TRY004 - validation contract is ValueError
        if not 1 <= int(value) <= 20000:
            raise ValueError("window dimensions out of range")
        dims.append(int(value))
    if dims[0] * dims[1] > MAX_IMAGE_PIXELS:
        raise ValueError("window is too large")
    return (dims[0], dims[1])


def _as_path(value, label: str) -> Path:
    if not isinstance(value, (str, Path)) or not str(value):
        raise ValueError(f"{label} must be a non-empty path")
    return Path(value)


def _lstat_regular(path: Path, label: str, max_bytes: int | None = None):
    try:
        info = os.lstat(path)
    except OSError as exc:
        raise ValueError(f"{label} is not accessible: {path}") from exc
    if not stat.S_ISREG(info.st_mode):
        raise ValueError(f"{label} must be a regular non-symlink file: {path}")
    if max_bytes is not None and info.st_size > max_bytes:
        raise ValueError(f"{label} exceeds {max_bytes} bytes: {path}")
    return info


def _open_regular(path: Path, label: str, max_bytes: int | None = None):
    before = _lstat_regular(path, label, max_bytes)
    flags = os.O_RDONLY | getattr(os, "O_NOFOLLOW", 0) | getattr(os, "O_NONBLOCK", 0)
    try:
        fd = os.open(path, flags)
    except OSError as exc:
        raise ValueError(f"{label} is not accessible: {path}") from exc
    info = os.fstat(fd)
    if not stat.S_ISREG(info.st_mode) or (info.st_dev, info.st_ino) != (
        before.st_dev,
        before.st_ino,
    ):
        os.close(fd)
        raise ValueError(f"{label} changed while opening: {path}")
    return fd, info


def _read_bounded(path, label: str, max_bytes: int) -> bytes:
    path = _as_path(path, label)
    fd, info = _open_regular(path, label, max_bytes)
    chunks = []
    total = 0
    try:
        while True:
            block = os.read(fd, min(2**20, max_bytes + 1 - total))
            if not block:
                break
            chunks.append(block)
            total += len(block)
            if total > max_bytes:
                raise ValueError(f"{label} exceeds {max_bytes} bytes: {path}")
        after = os.fstat(fd)
    finally:
        os.close(fd)
    if total != info.st_size or after.st_size != info.st_size:
        raise ValueError(f"{label} changed while reading: {path}")
    return b"".join(chunks)


def checksum(path: Path) -> str:
    """SHA-256 of a bounded regular non-symlink file, streamed once."""
    path = _as_path(path, "checksum input")
    fd, info = _open_regular(path, "checksum input", MAX_INPUT_BYTES)
    digest = hashlib.sha256()
    total = 0
    try:
        while True:
            block = os.read(fd, 2**20)
            if not block:
                break
            total += len(block)
            if total > MAX_INPUT_BYTES:
                raise ValueError(
                    f"checksum input exceeds {MAX_INPUT_BYTES} bytes: {path}"
                )
            digest.update(block)
        after = os.fstat(fd)
    finally:
        os.close(fd)
    if total != info.st_size or after.st_size != info.st_size:
        raise ValueError(f"checksum input changed while reading: {path}")
    return digest.hexdigest()


def _require_absent_dest(path, label: str = "output") -> Path:
    path = _as_path(path, label)
    if os.path.lexists(path):
        raise ValueError(f"{label} already exists, refusing to overwrite: {path}")
    parent = path.parent if str(path.parent) else Path(".")
    try:
        info = os.lstat(parent)
    except OSError as exc:
        raise ValueError(f"{label} parent directory does not exist: {parent}") from exc
    if not stat.S_ISDIR(info.st_mode):
        raise ValueError(f"{label} parent is not a directory: {parent}")
    return path


def _publish(temp: Path, dest: Path, label: str = "output") -> None:
    """Move a freshly written temp file to dest without ever overwriting."""
    try:
        info = os.lstat(temp)
    except OSError as exc:
        raise ValueError(f"{label} was not produced: {dest}") from exc
    if not stat.S_ISREG(info.st_mode) or info.st_size == 0:
        raise ValueError(f"{label} was not produced as a non-empty file: {dest}")
    try:
        os.link(temp, dest)
    except FileExistsError as exc:
        raise ValueError(
            f"{label} already exists, refusing to overwrite: {dest}"
        ) from exc
    except OSError as exc:
        raise ValueError(f"cannot publish {label}: {dest}") from exc
    finally:
        temp.unlink(missing_ok=True)


def _temp_sibling(dest: Path, suffix: str) -> Path:
    fd, name = tempfile.mkstemp(
        dir=str(dest.parent), prefix=".cfdx-v83-", suffix=suffix
    )
    os.close(fd)
    return Path(name)


def _load_png(path, label: str = "image input"):
    data = _read_bounded(path, label, MAX_IMAGE_BYTES)
    try:
        with Image.open(io.BytesIO(data)) as image:
            if image.format != "PNG":
                raise ValueError(f"{label} must be a PNG produced by the renderer")
            if image.width * image.height > MAX_IMAGE_PIXELS:
                raise ValueError(f"{label} has too many pixels")
            image.load()
            return image.convert("RGB").copy()
    except ValueError:
        raise
    except Exception as exc:
        raise ValueError(f"{label} is not a readable PNG: {path}") from exc


def _strict_json(data: bytes, label: str):
    try:
        text = data.decode("utf-8")
    except UnicodeDecodeError as exc:
        raise ValueError(f"{label} is not UTF-8") from exc

    def no_duplicates(pairs):
        obj = {}
        for key, value in pairs:
            if key in obj:
                raise ValueError(f"{label} has a duplicated key: {key}")
            obj[key] = value
        return obj

    def no_constants(value):
        raise ValueError(f"{label} contains a non-JSON constant: {value}")

    try:
        return json.loads(
            text, object_pairs_hook=no_duplicates, parse_constant=no_constants
        )
    except ValueError as exc:
        if isinstance(exc, json.JSONDecodeError):
            raise ValueError(f"{label} cannot be parsed as JSON") from exc  # noqa: TRY004 - validation contract is ValueError
        raise


def load_fixed_scales(path, height, inlet_speed) -> dict[str, tuple[float, float]]:
    """Reuse color scales only from a producer-shaped V83 manifest."""
    height = _positive_finite(height, "H")
    inlet_speed = _positive_finite(inlet_speed, "inlet speed")
    data = _read_bounded(path, "fixed-scale manifest", MAX_MANIFEST_BYTES)
    manifest = _strict_json(data, "fixed-scale manifest")
    if not isinstance(manifest, dict):
        raise ValueError("fixed-scale manifest has the wrong shape")  # noqa: TRY004 - validation contract is ValueError
    required = {
        "source_vtu",
        "sha256",
        "case",
        "iteration",
        "status",
        "engine",
        "actual_pyvista_execution",
        "cells",
        "points",
        "step_height_m",
        "inlet_speed_m_per_s",
        "data_association",
        "negative_ux_cells",
        "ranges",
        "color_scales",
        "warnings",
        "maps",
    }
    optional = {"other_vtu", "other_sha256", "max_abs_difference_between_states"}
    if set(manifest) - required - optional or not required <= set(manifest):
        raise ValueError("fixed-scale manifest does not have the producer shape")
    if manifest["case"] != "BFS20540 V83":
        raise ValueError("fixed-scale manifest is not a BFS20540 V83 manifest")
    if manifest["status"] != "provisional_not_converged":
        raise ValueError("fixed-scale manifest status is not provisional V83")
    if manifest["data_association"] != "cell_data, no vtkCellCenters":
        raise ValueError("fixed-scale manifest data association mismatch")
    iteration = manifest["iteration"]
    if isinstance(iteration, bool) or iteration != 1:
        raise ValueError("fixed-scale manifest iteration must be 1")
    cells = manifest["cells"]
    if isinstance(cells, bool) or cells != EXPECTED_CELLS:
        raise ValueError("fixed-scale manifest cell count mismatch")
    points = manifest["points"]
    if isinstance(points, bool) or not isinstance(points, int) or points <= 0:
        raise ValueError("fixed-scale manifest point count is invalid")
    engine = manifest["engine"]
    if engine not in ("vtk", "pyvista"):
        raise ValueError("fixed-scale manifest engine is invalid")
    if manifest["actual_pyvista_execution"] is not (engine == "pyvista"):
        raise ValueError("fixed-scale manifest engine evidence is inconsistent")
    _validate_text(manifest["source_vtu"], "manifest source_vtu")
    if not isinstance(manifest["sha256"], str) or not _SHA256_RE.match(
        manifest["sha256"]
    ):
        raise ValueError("fixed-scale manifest sha256 is invalid")
    if _positive_finite(manifest["step_height_m"], "manifest H") != height:
        raise ValueError("fixed-scale manifest was produced with another H")
    if (
        _positive_finite(manifest["inlet_speed_m_per_s"], "manifest inlet speed")
        != inlet_speed
    ):
        raise ValueError("fixed-scale manifest was produced with another inlet speed")
    nneg = manifest["negative_ux_cells"]
    if (
        isinstance(nneg, bool)
        or not isinstance(nneg, int)
        or not 0 <= nneg <= EXPECTED_CELLS
    ):
        raise ValueError("fixed-scale manifest negative_ux_cells is invalid")
    if not isinstance(manifest["ranges"], dict):
        raise ValueError("fixed-scale manifest ranges are invalid")  # noqa: TRY004 - validation contract is ValueError
    for key in ("warnings", "maps"):
        value = manifest[key]
        if not isinstance(value, list) or not all(
            isinstance(item, str) for item in value
        ):
            raise ValueError(f"fixed-scale manifest {key} must be a string list")
    scales = manifest["color_scales"]
    if not isinstance(scales, dict) or set(scales) != set(FIELDS):
        raise ValueError("fixed-scale manifest color_scales fields mismatch")
    return {
        name: _validate_limits(scales[name], f"color scale {name}") for name in FIELDS
    }


def load_vtu(path: Path, h: float = H_DEFAULT, u_in: float = U_IN_DEFAULT):
    h = _positive_finite(h, "H")
    u_in = _positive_finite(u_in, "inlet speed")
    data = _read_bounded(path, "VTU input", MAX_INPUT_BYTES)
    if not data.strip():
        raise ValueError("Empty or unreadable VTU")
    upper = data.upper()
    if b"<!DOCTYPE" in upper or b"<!ENTITY" in upper:
        raise ValueError("VTU with DOCTYPE/ENTITY declarations is refused")
    totals = {b"Points": 0, b"Cells": 0, b"Tuples": 0}
    for kind, count in _COUNT_RE.findall(data):
        totals[kind] += int(count)
    if totals[b"Points"] > MAX_MESH_ITEMS or totals[b"Cells"] > MAX_MESH_ITEMS:
        raise ValueError("VTU declares too many points/cells")
    if totals[b"Tuples"] > MAX_TUPLES:
        raise ValueError("VTU declares too many data tuples")
    import vtk
    from vtk.util.numpy_support import numpy_to_vtk, vtk_to_numpy

    reader = vtk.vtkXMLUnstructuredGridReader()
    reader.ReadFromInputStringOn()
    if hasattr(reader, "SetBinaryInputString"):
        reader.SetBinaryInputString(data, len(data))
    else:
        reader.SetInputString(data)
    reader.Update()
    raw = reader.GetOutput()
    if raw is None or raw.GetNumberOfCells() == 0 or raw.GetNumberOfPoints() == 0:
        raise ValueError("Empty or unreadable VTU")
    n_cells = raw.GetNumberOfCells()
    if n_cells > MAX_MESH_ITEMS or raw.GetNumberOfPoints() > MAX_MESH_ITEMS:
        raise ValueError("VTU has too many points/cells")
    cell_data = raw.GetCellData()
    names = [cell_data.GetArrayName(i) for i in range(cell_data.GetNumberOfArrays())]
    for name in _REQUIRED + _OPTIONAL + _DERIVED:
        if names.count(name) > 1:
            raise ValueError(f"Duplicated native cell field: {name}")
    arrays = {}
    for name in _REQUIRED + _OPTIONAL:
        a = cell_data.GetArray(name)
        if a is None:
            if name in _REQUIRED:
                raise ValueError("Missing required native cell field: " + name)
            continue
        if a.GetNumberOfComponents() != 1 or a.GetNumberOfTuples() != n_cells:
            raise ValueError("Wrong shape field: " + name)
        v = np.array(vtk_to_numpy(a), dtype=np.float64, copy=True)
        if v.shape != (n_cells,) or not np.isfinite(v).all():
            raise ValueError("Non-finite/wrong shape field: " + name)
        arrays[name] = v
    if np.any(arrays["k"] < 0):
        raise ValueError("Negative turbulent kinetic energy k")
    if "nu_t" in arrays and np.any(arrays["nu_t"] < 0):
        raise ValueError("Negative turbulent viscosity nu_t")
    if np.any(arrays["omega"] <= 0):
        raise ValueError("Non-positive omega cannot be logged")
    ux, uy = arrays["u_x"], arrays["u_y"]
    uz = arrays.get("u_z", np.zeros_like(ux))
    with np.errstate(over="ignore", invalid="ignore", divide="ignore"):
        arrays["u_mag"] = np.hypot(np.hypot(ux, uy), uz)
        arrays["ux_deviation"] = ux - u_in
        arrays["p_kpa"] = arrays["p"] / 1000
        arrays["omega_log"] = np.log10(arrays["omega"])
    for name in _DERIVED:
        if not np.isfinite(arrays[name]).all():
            raise ValueError("Non-finite derived field: " + name)
        a = numpy_to_vtk(np.ascontiguousarray(arrays[name]), deep=True)
        a.SetName(name)
        raw.GetCellData().AddArray(a)
    pts = raw.GetPoints()
    if pts is None or pts.GetData() is None:
        raise ValueError("Missing mesh points")
    coords = np.array(vtk_to_numpy(pts.GetData()), dtype=np.float64, copy=True)
    if coords.shape != (raw.GetNumberOfPoints(), 3) or not np.isfinite(coords).all():
        raise ValueError("Non-finite/wrong shape mesh points")
    if not np.isfinite(coords / h).all():
        raise ValueError("Scaled mesh points are not finite")
    # Geometry is expressed as x/H, y/H, z/H in all graphics.
    transform = vtk.vtkTransform()
    transform.Scale(1.0 / h, 1.0 / h, 1.0 / h)
    tf = vtk.vtkTransformFilter()
    tf.SetTransform(transform)
    tf.SetInputData(raw)
    tf.Update()
    scaled = vtk.vtkUnstructuredGrid()
    scaled.DeepCopy(tf.GetOutput())
    if scaled.GetNumberOfCells() != n_cells:
        raise ValueError("VTU transform lost cells")
    return scaled, arrays


def _validated_field_arrays(arrays_list):
    if not isinstance(arrays_list, (list, tuple)) or not arrays_list:
        raise ValueError("at least one state is required for color limits")
    validated = []
    length = None
    for arrays in arrays_list:
        if not isinstance(arrays, dict):
            raise ValueError("state arrays are invalid")  # noqa: TRY004 - validation contract is ValueError
        state = {}
        for name in FIELDS:
            if name not in arrays:
                raise ValueError(f"missing field for color limits: {name}")
            raw = np.asarray(arrays[name])
            if raw.dtype.kind not in "fiu" or raw.ndim != 1 or raw.size == 0:
                raise ValueError(f"field {name} must be a non-empty 1-D array")
            values = np.asarray(raw, dtype=np.float64)
            if not np.isfinite(values).all():
                raise ValueError(f"field {name} is not finite")
            if length is None:
                length = values.size
            elif values.size != length:
                raise ValueError("states do not share the same cell count")
            state[name] = values
        validated.append(state)
    return validated


def color_limits(arrays_list):
    # One common scale is derived from ALL requested states, with conservative
    # display anchors. Negative longitudinal velocity is never clipped.
    states = _validated_field_arrays(arrays_list)

    def lo(name):
        return min(float(a[name].min()) for a in states)

    def hi(name):
        return max(float(a[name].max()) for a in states)

    uy_span = max(13.0, abs(lo("u_y")), abs(hi("u_y")))
    deviation_span = max(10.0, abs(lo("ux_deviation")), abs(hi("ux_deviation")))
    specs = {
        "u_x": (min(-10.0, lo("u_x")), max(55.0, hi("u_x"))),
        "u_y": (-uy_span, uy_span),
        "u_mag": (0.0, max(55.0, hi("u_mag"))),
        "p_kpa": (min(-30.0, lo("p_kpa")), max(0.0, hi("p_kpa"))),
        "ux_deviation": (-deviation_span, deviation_span),
        "omega_log": (min(2.0, lo("omega_log")), max(8.0, hi("omega_log"))),
        "k": (min(0.0, lo("k")), max(0.005, hi("k"))),
    }
    specs = {
        name: _validate_limits(pair, f"color scale {name}")
        for name, pair in specs.items()
    }
    # Fail closed if clipping could silently hide a physically important extreme.
    for name, (low, high) in specs.items():
        for arr in states:
            a = arr[name]
            if float(a.min()) < low - 1e-7 * max(1, abs(low)) or float(
                a.max()
            ) > high + 1e-7 * max(1, abs(high)):
                raise ValueError(
                    f"Field {name} outside fixed color scale [{low}, {high}], "
                    f"actual [{a.min()}, {a.max()}]"
                )
    return specs


def _vtk_surface(scaled):
    import vtk

    if scaled is None or scaled.GetNumberOfCells() == 0:
        raise ValueError("Empty mesh for surface extraction")
    filt = vtk.vtkDataSetSurfaceFilter()
    filt.SetInputData(scaled)
    filt.Update()
    poly = vtk.vtkPolyData()
    poly.DeepCopy(filt.GetOutput())
    if poly.GetNumberOfCells() == 0 or poly.GetCellData().GetArray("u_x") is None:
        raise ValueError("Surface filter lost cell arrays")
    return poly


def _frame(bounds, width, height):
    xlo, xhi, ylo, yhi = _validate_bounds(bounds)
    width, height = _validate_window((width, height))
    cx, cy = (xlo + xhi) / 2, (ylo + yhi) / 2
    half_h = max((yhi - ylo) / 2 * 1.05, (xhi - xlo) / (2 * (width / height)) * 1.05)
    half_w = half_h * width / height
    frame = (cx - half_w, cx + half_w, cy - half_h, cy + half_h, cx, cy, half_h)
    if not all(math.isfinite(v) for v in frame) or half_h <= 0:
        raise ValueError("frame geometry is not finite")
    return frame


def _lut_vtk(cmap, limits):
    import vtk

    if cmap not in matplotlib.colormaps:
        raise ValueError(f"unknown colormap: {cmap}")
    limits = _validate_limits(limits)
    cm = matplotlib.colormaps[cmap]
    lut = vtk.vtkLookupTable()
    lut.SetNumberOfTableValues(256)
    lut.SetTableRange(*limits)
    lut.Build()
    for i in range(256):
        rgba = cm(i / 255)
        lut.SetTableValue(i, *rgba)
    return lut


def _check_png_temp(temp: Path, label: str) -> None:
    _load_png(temp, label)


def render_vtk(surface, field, limits, cmap, bounds, out_path, window=(1900, 380)):
    import vtk

    _validate_text(field, "field")
    limits = _validate_limits(limits)
    bounds = _validate_bounds(bounds)
    width, height = _validate_window(window)
    if cmap not in matplotlib.colormaps:
        raise ValueError(f"unknown colormap: {cmap}")
    if surface is None or surface.GetCellData().GetArray(field) is None:
        raise ValueError(f"surface has no cell field: {field}")
    dest = _require_absent_dest(out_path, "render output")
    temp = _temp_sibling(dest, ".png")
    try:
        mapper = vtk.vtkPolyDataMapper()
        mapper.SetInputData(surface)
        mapper.SetScalarModeToUseCellFieldData()
        mapper.SelectColorArray(field)
        mapper.SetLookupTable(_lut_vtk(cmap, limits))
        mapper.UseLookupTableScalarRangeOn()
        mapper.SetScalarRange(*limits)
        mapper.ScalarVisibilityOn()
        actor = vtk.vtkActor()
        actor.SetMapper(mapper)
        actor.GetProperty().LightingOff()
        ren = vtk.vtkRenderer()
        ren.SetBackground(0.065, 0.095, 0.15)
        ren.AddActor(actor)
        window_vtk = vtk.vtkRenderWindow()
        window_vtk.OffScreenRenderingOn()
        window_vtk.SetSize(width, height)
        window_vtk.AddRenderer(ren)
        xmin, xmax, ymin, ymax, cx, cy, hh = _frame(bounds, width, height)
        cam = ren.GetActiveCamera()
        cam.SetFocalPoint(cx, cy, 0)
        cam.SetPosition(cx, cy, 100)
        cam.SetViewUp(0, 1, 0)
        cam.ParallelProjectionOn()
        cam.SetParallelScale(hh)
        ren.ResetCameraClippingRange()
        window_vtk.Render()
        img = vtk.vtkWindowToImageFilter()
        img.SetInput(window_vtk)
        img.Update()
        writer = vtk.vtkPNGWriter()
        writer.SetInputConnection(img.GetOutputPort())
        writer.SetFileName(str(temp))
        writer.Write()
        window_vtk.Finalize()
        _check_png_temp(temp, "render output")
        _publish(temp, dest, "render output")
    finally:
        temp.unlink(missing_ok=True)
    return (xmin, xmax, ymin, ymax)


def render_pyvista(scaled, field, limits, cmap, bounds, out_path, window=(1900, 380)):
    import pyvista as pv

    _validate_text(field, "field")
    limits = _validate_limits(limits)
    bounds = _validate_bounds(bounds)
    width, height = _validate_window(window)
    if cmap not in matplotlib.colormaps:
        raise ValueError(f"unknown colormap: {cmap}")
    if scaled is None or scaled.GetCellData().GetArray(field) is None:
        raise ValueError(f"mesh has no cell field: {field}")
    dest = _require_absent_dest(out_path, "render output")
    temp = _temp_sibling(dest, ".png")
    plotter = None
    try:
        # PyVista is the requested viewer. Native cell values are unchanged.
        grid = pv.wrap(scaled)
        surface = grid.extract_surface()
        if field not in surface.cell_data:
            raise ValueError(f"surface has no cell field: {field}")
        plotter = pv.Plotter(off_screen=True, window_size=(width, height))
        plotter.set_background("#101827")
        plotter.add_mesh(
            surface,
            scalars=field,
            preference="cell",
            cmap=cmap,
            clim=limits,
            show_scalar_bar=False,
            lighting=False,
        )
        xmin, xmax, ymin, ymax, cx, cy, hh = _frame(bounds, width, height)
        plotter.camera_position = [(cx, cy, 100), (cx, cy, 0), (0, 1, 0)]
        plotter.enable_parallel_projection()
        plotter.camera.parallel_scale = hh
        plotter.show(screenshot=str(temp), auto_close=True)
        plotter = None
        _check_png_temp(temp, "render output")
        _publish(temp, dest, "render output")
    finally:
        if plotter is not None:
            plotter.close()
        temp.unlink(missing_ok=True)
    return (xmin, xmax, ymin, ymax)


def compose(raw, extent, field, limits, label, out, h, u_in, nneg, kind, backend):
    if field not in FIELDS:
        raise ValueError(f"unknown field: {field}")
    extent = _validate_bounds(extent)
    limits = _validate_limits(limits)
    label = _validate_text(label, "label")
    kind = _validate_text(kind, "zone kind")
    if backend not in ("vtk", "pyvista"):
        raise ValueError(f"unknown backend: {backend}")
    h = _positive_finite(h, "H")
    u_in = _positive_finite(u_in, "inlet speed")
    if (
        isinstance(nneg, bool)
        or not isinstance(nneg, (int, np.integer))
        or not 0 <= int(nneg) <= EXPECTED_CELLS
    ):
        raise ValueError("negative Ux count out of range")
    nneg = int(nneg)
    dest = _require_absent_dest(out, "map output")
    image = _load_png(raw, "raw render")
    spec = FIELDS[field]
    fig = plt.figure(figsize=(15.5, 5.6), facecolor="#0b1220")
    temp = _temp_sibling(dest, ".png")
    try:
        ax = fig.add_axes([0.06, 0.24, 0.88, 0.53], facecolor="#101827")
        ax.imshow(image, extent=extent, origin="upper", interpolation="nearest")
        ax.set_xlim(extent[0], extent[1])
        ax.set_ylim(extent[2], extent[3])
        ax.set_aspect("equal", adjustable="box")
        # Draw the actual step outline (not streamlines) to make geometry legible.
        ax.plot(
            [extent[0], 0, 0, extent[1]],
            [1, 1, 0, 0],
            color="#f0f6fc",
            lw=1.7,
            zorder=5,
        )
        ax.set_xlabel("x/H — marche à x/H=0", color="#e2e8f0", fontsize=11)
        ax.set_ylabel("y/H — depuis la paroi aval", color="#e2e8f0", fontsize=11)
        ax.tick_params(colors="#cbd5e1", labelsize=9)
        for s in ax.spines.values():
            s.set_color("#64748b")
        fig.text(
            0.06,
            0.94,
            f"BFS 20 540  |  {spec['title']}",
            color="#e2e8f0",
            fontsize=19,
            weight="bold",
        )
        fig.text(
            0.06,
            0.89,
            f"CFDX V83 · {label} · itération 1 provisoire, NON CONVERGÉE · "
            f"rendu {backend.upper()}",
            color="#aabbd2",
            fontsize=10.5,
        )
        cm = matplotlib.colormaps[spec["cmap"]]
        norm = colors.Normalize(*limits)
        cax = fig.add_axes([0.19, 0.13, 0.65, 0.034])
        cb = fig.colorbar(
            ScalarMappable(norm=norm, cmap=cm), cax=cax, orientation="horizontal"
        )
        cb.ax.tick_params(colors="#e2e8f0", labelsize=10)
        cb.set_label(
            spec["unit"] + " · échelle fixe pour tous les états",
            color="#e2e8f0",
            fontsize=10,
        )
        tag = (
            f"Zone: {kind}    ·    Ux<0 : {nneg} / 20 540 cellules    ·    "
            f"Uentrée={u_in:g} m/s    ·    H={h:g} m"
        )
        fig.text(0.06, 0.035, tag, color="#94a3b8", fontsize=9)
        fig.savefig(temp, dpi=175, facecolor=fig.get_facecolor(), format="png")
        _check_png_temp(temp, "map output")
        _publish(temp, dest, "map output")
    finally:
        plt.close(fig)
        image.close()
        temp.unlink(missing_ok=True)


def write_sheet(images, out):
    if not isinstance(images, (list, tuple)) or len(images) != 4:
        raise ValueError("the 2x2 sheet requires exactly four images")
    dest = _require_absent_dest(out, "sheet output")
    selected = [_load_png(x, "sheet input") for x in images]
    temp = _temp_sibling(dest, ".png")
    try:
        # 2x2 sheet, separate panels remain available in full resolution.
        target_w = 1350
        target_h = 495
        canvas = Image.new("RGB", (target_w * 2, target_h * 2), (11, 18, 32))
        for i, im in enumerate(selected):
            im.thumbnail((target_w, target_h), Image.Resampling.LANCZOS)
            x = (i % 2) * target_w + (target_w - im.width) // 2
            y = (i // 2) * target_h + (target_h - im.height) // 2
            canvas.paste(im, (x, y))
        canvas.save(temp, format="PNG", optimize=True)
        canvas.close()
        _check_png_temp(temp, "sheet output")
        _publish(temp, dest, "sheet output")
    finally:
        for im in selected:
            im.close()
        temp.unlink(missing_ok=True)


def _mesh_points(mesh):
    from vtk.util.numpy_support import vtk_to_numpy

    return np.array(vtk_to_numpy(mesh.GetPoints().GetData()), dtype=np.float64)


def _check_iteration_metadata(mesh) -> None:
    field_data = mesh.GetFieldData()
    iteration = field_data.GetArray("iteration") if field_data else None
    if iteration is None:
        return
    if iteration.GetNumberOfTuples() != 1 or iteration.GetNumberOfComponents() != 1:
        raise ValueError("VTU iteration metadata is malformed")
    if float(iteration.GetTuple1(0)) != 1.0:
        raise ValueError(
            "VTU iteration metadata is not 1; refusing the V83 iteration-1 label"
        )


def _run(args) -> dict:
    label = _validate_text(args.label, "label")
    height = _positive_finite(args.height, "H")
    inlet_speed = _positive_finite(args.inlet_speed, "inlet speed")
    out_dir = _as_path(args.out_dir, "output directory")
    if os.path.lexists(out_dir):
        raise ValueError(
            f"output directory already exists, refusing to overwrite: {out_dir}"
        )
    parent = out_dir.parent if str(out_dir.parent) else Path(".")
    try:
        parent_info = os.lstat(parent)
    except OSError as exc:
        raise ValueError(f"output parent directory does not exist: {parent}") from exc
    if not stat.S_ISDIR(parent_info.st_mode):
        raise ValueError(f"output parent is not a directory: {parent}")
    inputs = [("VTU input", args.vtu)]
    if args.other_vtu is not None:
        inputs.append(("other VTU input", args.other_vtu))
    if args.fixed_scale_manifest is not None:
        inputs.append(("fixed-scale manifest", args.fixed_scale_manifest))
    identities = {}
    for input_label, path in inputs:
        info = _lstat_regular(_as_path(path, input_label), input_label)
        identity = (info.st_dev, info.st_ino)
        if identity in identities:
            raise ValueError(
                f"{input_label} is the same file as {identities[identity]}"
            )
        identities[identity] = input_label
    backend = args.backend
    if backend == "auto":
        import importlib.util

        backend = "pyvista" if importlib.util.find_spec("pyvista") else "vtk"
    if backend == "pyvista":
        import importlib.util

        if importlib.util.find_spec("pyvista") is None:
            raise ValueError(
                "PyVista absent: pip install pyvista ; ou utiliser --backend vtk"
            )
    mesh, arr = load_vtu(args.vtu, height, inlet_speed)
    if mesh.GetNumberOfCells() != EXPECTED_CELLS:
        raise ValueError(
            "Expected BFS20540; refuse to label another mesh as the qualification mesh"
        )
    _check_iteration_metadata(mesh)
    other_arr = None
    if args.other_vtu is not None:
        other_mesh, other_arr = load_vtu(args.other_vtu, height, inlet_speed)
        if other_mesh.GetNumberOfCells() != EXPECTED_CELLS:
            raise ValueError("Other state is not the BFS20540 mesh")
        if other_mesh.GetNumberOfPoints() != mesh.GetNumberOfPoints() or not (
            np.array_equal(_mesh_points(other_mesh), _mesh_points(mesh))
        ):
            raise ValueError(
                "Other state geometry differs; refusing an index-wise comparison"
            )
    limits = color_limits([arr] + ([other_arr] if other_arr is not None else []))
    if args.fixed_scale_manifest is not None:
        limits = load_fixed_scales(args.fixed_scale_manifest, height, inlet_speed)
        for field, (low, high) in limits.items():
            for state in [arr] + ([other_arr] if other_arr is not None else []):
                if float(state[field].min()) < low or float(state[field].max()) > high:
                    raise ValueError(
                        f"Field {field} exceeds fixed scale [{low}, {high}]. "
                        "Rerender all states with an expanded common scale."
                    )
    source_sha256 = checksum(args.vtu)
    other_sha256 = checksum(args.other_vtu) if args.other_vtu is not None else None
    surface = _vtk_surface(mesh) if backend == "vtk" else None
    zoom = (-5, 25, -0.2, 4.0)
    overview = (-20, 50, -0.2, 9.3)
    near_step = (-2, 10, -0.2, 2.5)
    maps = [
        ("u_x", "01_ux_zoom", zoom),
        ("u_y", "02_uy_zoom", zoom),
        ("u_mag", "03_speed_zoom", zoom),
        ("p_kpa", "04_pressure_zoom", zoom),
        ("u_mag", "05_speed_overview", overview),
        ("p_kpa", "06_pressure_overview", overview),
        ("ux_deviation", "07_deviation_ux_zoom", zoom),
        ("ux_deviation", "08_deviation_ux_near_step", near_step),
        ("p_kpa", "09_pressure_near_step", near_step),
        ("k", "10_k_near_step", near_step),
        ("omega_log", "11_omega_near_step", near_step),
    ]
    # All inputs are validated before the output directory is claimed.
    out_dir.mkdir()
    products = []
    nneg = int(np.sum(arr["u_x"] < 0))
    for field, filename, bounds in maps:
        raw = out_dir / (".raw_" + filename + ".png")
        func = render_vtk if backend == "vtk" else render_pyvista
        extent = func(
            surface if backend == "vtk" else mesh,
            field,
            limits[field],
            FIELDS[field]["cmap"],
            bounds,
            raw,
        )
        png = out_dir / (filename + ".png")
        compose(
            raw,
            extent,
            field,
            limits[field],
            label,
            png,
            height,
            inlet_speed,
            nneg,
            "canal et aval" if bounds == overview else "autour de la marche",
            backend,
        )
        raw.unlink()
        products.append(png)
    sheet = out_dir / "00_planche_cartographies_vitesse_pression.png"
    write_sheet(products[:4], sheet)
    if checksum(args.vtu) != source_sha256 or (
        other_sha256 is not None and checksum(args.other_vtu) != other_sha256
    ):
        raise ValueError("VTU input changed during rendering; no manifest written")
    warnings = [
        "Provisional V83 first iteration, not a physically validated BFS solution",
        "Pressure p is exported in Pa; not a validated Cp nor a wall pressure trace",
        "No temporal evolution can be inferred from a single VTU",
    ]
    if nneg == 0:
        warnings.append("No backflow (Ux < 0) in this accepted state")
    else:
        warnings.append(f"Backflow present: Ux < 0 in {nneg} cells")
    stats = {
        "source_vtu": str(args.vtu),
        "sha256": source_sha256,
        "case": "BFS20540 V83",
        "iteration": 1,
        "status": "provisional_not_converged",
        "engine": backend,
        "actual_pyvista_execution": backend == "pyvista",
        "cells": int(mesh.GetNumberOfCells()),
        "points": int(mesh.GetNumberOfPoints()),
        "step_height_m": height,
        "inlet_speed_m_per_s": inlet_speed,
        "data_association": "cell_data, no vtkCellCenters",
        "negative_ux_cells": nneg,
        "ranges": {
            name: {
                "min": float(v.min()),
                "max": float(v.max()),
                "median": float(np.median(v)),
            }
            for name, v in arr.items()
        },
        "color_scales": {k: list(v) for k, v in limits.items()},
        "warnings": warnings,
        "maps": [x.name for x in products] + [sheet.name],
    }
    if args.other_vtu is not None:
        stats["other_vtu"] = str(args.other_vtu)
        stats["other_sha256"] = other_sha256
        stats["max_abs_difference_between_states"] = {
            x: float(np.max(np.abs(arr[x] - other_arr[x])))
            for x in ["u_x", "u_y", "p", "k", "omega", "nu_t"]
            if x in arr and x in other_arr
        }
    payload = (
        json.dumps(stats, indent=2, ensure_ascii=False, allow_nan=False) + "\n"
    ).encode("utf-8")
    manifest_path = out_dir / "cartography_manifest.json"
    fd = os.open(
        manifest_path,
        os.O_WRONLY | os.O_CREAT | os.O_EXCL | getattr(os, "O_NOFOLLOW", 0),
        0o644,
    )
    try:
        os.write(fd, payload)
    finally:
        os.close(fd)
    return {
        "backend": backend,
        "images": len(products) + 1,
        "negative_Ux": stats["negative_ux_cells"],
        "diff": stats.get("max_abs_difference_between_states"),
    }


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--vtu", type=Path, required=True)
    parser.add_argument("--out-dir", type=Path, required=True)
    parser.add_argument("--backend", choices=("auto", "pyvista", "vtk"), default="auto")
    parser.add_argument("--height", type=float, default=H_DEFAULT)
    parser.add_argument("--inlet-speed", type=float, default=U_IN_DEFAULT)
    parser.add_argument("--label", default="SIMPLE / SST provisoire")
    parser.add_argument(
        "--other-vtu",
        type=Path,
        help="Optional second state for honest quantitative comparison",
    )
    parser.add_argument(
        "--fixed-scale-manifest",
        type=Path,
        help="Reuse color_scales from a prior manifest; abort if a value falls outside",
    )
    args = parser.parse_args(argv)
    try:
        summary = _run(args)
    except Exception as exc:  # noqa: BLE001 - CLI boundary, never a traceback
        print(f"error: {exc}", file=sys.stderr)
        return 2
    print(json.dumps(summary, indent=2, allow_nan=False))
    return 0


if __name__ == "__main__":
    sys.exit(main())
