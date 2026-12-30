#!/usr/bin/env python3
"""Independent, fail-closed TH-03 VTK postprocessor (diagnostic, not certification).

Reads CFDX ASCII .vtu outputs WITHOUT CFDX solver internals or VTK bindings.
Surfaces the first-cell velocity sign-change as a *proxy* for reattachment,
not as a certified wall shear Cf=0. The 6.26+/-0.10 reference (Driver &
Seegmiller) is NOT directly comparable to this surrogate/coarse mesh and
surrogate initial/inlet fields; no comparison automatically validates SST.
"""

from __future__ import annotations

import argparse
import json
import math
import os
import re
import stat
import sys
import xml.etree.ElementTree as ET
from pathlib import Path

import numpy as np

H = 0.0127
NU = 1.56e-5
U_NOMINAL = 44.2
RHO = 1.2
REFERENCE_EXPERIMENT = 6.26
REFERENCE_SIGMA = 0.10
REFERENCE_SSTM = 6.50

_MAX_FILE_BYTES = 2 * 1024**3
_MAX_PATH_CHARS = 4096
_MAX_POINTS = 100_000_000
_MAX_CELLS = 100_000_000
_MAX_CONNECTIVITY = 500_000_000
_MAX_HISTORY = 1_000_000
_MAX_ITERATIONS = 100_000_000
_MAX_TEXT_CHARS = 4096
_FLOAT_TOKEN = re.compile(
    r"[+-]?(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[eE][+-]?[0-9]+)?\Z"
)
_INT_TOKEN = re.compile(r"(?:0|[1-9][0-9]*)\Z")


def _checked_path(path: object, label: str = "path") -> str:
    if isinstance(path, (str, os.PathLike)):
        text = os.fspath(path)
        if type(text) is not str:
            raise ValueError(f"{label} must be a text path")
    else:
        raise TypeError(f"{label} must be a path")
    if not text or len(text) > _MAX_PATH_CHARS or "\x00" in text:
        raise ValueError(f"{label} must be a bounded non-empty path")
    if any(ord(ch) < 0x20 or ord(ch) == 0x7F for ch in text):
        raise ValueError(f"{label} must not contain control characters")
    return text


def _read_bounded(path: str) -> bytes:
    try:
        fd = os.open(path, os.O_RDONLY | getattr(os, "O_NONBLOCK", 0))
    except OSError as exc:
        raise ValueError(f"cannot open {path}: {exc.strerror or exc}") from None
    try:
        info = os.fstat(fd)
        if not stat.S_ISREG(info.st_mode):
            raise ValueError(f"{path} is not a regular file")
        if info.st_size > _MAX_FILE_BYTES:
            raise ValueError(f"{path} exceeds the {_MAX_FILE_BYTES}-byte cap")
        chunks: list[bytes] = []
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
        return data
    finally:
        os.close(fd)


def _canonical_count(raw: str | None, label: str, cap: int) -> int:
    if raw is None or not _INT_TOKEN.fullmatch(raw):
        raise ValueError(f"VTU {label} must be a canonical non-negative integer")
    value = int(raw)
    if value <= 0 or value > cap:
        raise ValueError(f"VTU {label} is out of bounds")
    return value


def _float_array(node: ET.Element | None, expected: int, label: str) -> np.ndarray:
    if node is None or node.get("format") != "ascii":
        raise ValueError(
            "V21 requires ASCII VTU arrays (do not silently misparse binary)"
        )
    if node.get("type") not in (None, "Float32", "Float64"):
        raise ValueError(f"VTU {label} must be a float array")
    tokens = (node.text or "").split()
    if len(tokens) != expected:
        raise ValueError(f"VTU {label} has {len(tokens)} values, expected {expected}")
    values = []
    for token in tokens:
        if not _FLOAT_TOKEN.fullmatch(token):
            raise ValueError(f"VTU {label} contains a malformed number")
        value = float(token)
        if not math.isfinite(value):
            raise ValueError("nonfinite VTU data")
        values.append(value)
    return np.asarray(values, dtype=float)


def _int_array(node: ET.Element | None, label: str) -> np.ndarray:
    if node is None or node.get("format") != "ascii":
        raise ValueError(
            "V21 requires ASCII VTU arrays (do not silently misparse binary)"
        )
    if node.get("type") not in (
        None,
        "Int32",
        "Int64",
        "UInt32",
        "UInt64",
        "IdType",
    ):
        raise ValueError(f"VTU {label} must be an integer array")
    tokens = (node.text or "").split()
    if len(tokens) > _MAX_CONNECTIVITY:
        raise ValueError(f"VTU {label} exceeds the connectivity cap")
    values = []
    for token in tokens:
        if not _INT_TOKEN.fullmatch(token):
            raise ValueError(f"VTU {label} contains a malformed integer")
        value = int(token)
        if value > _MAX_CONNECTIVITY:
            raise ValueError(f"VTU {label} value is out of bounds")
        values.append(value)
    return np.asarray(values, dtype=np.int64)


def _clean_name(raw: str | None, label: str) -> str:
    if (
        raw is None
        or not raw
        or len(raw) > 256
        or any(ord(ch) < 0x20 or ord(ch) == 0x7F for ch in raw)
    ):
        raise ValueError(f"VTU {label} has a missing or unclean Name")
    return raw


def read_ascii_vtu(
    path: Path,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, dict[str, np.ndarray]]:
    text_path = _checked_path(path, "VTU path")
    data = _read_bounded(text_path)
    lowered = data.lower()
    if b"<!doctype" in lowered or b"<!entity" in lowered:
        raise ValueError("VTU must not contain a DOCTYPE or ENTITY declaration")
    try:
        root = ET.fromstring(data)
    except ET.ParseError as exc:
        raise ValueError(f"cannot parse VTU XML: {exc}") from None
    pieces = root.findall(".//Piece")
    if len(pieces) != 1:
        raise ValueError("VTU must contain exactly one Piece")
    piece = pieces[0]
    n_points = _canonical_count(
        piece.get("NumberOfPoints"), "NumberOfPoints", _MAX_POINTS
    )
    n_cells = _canonical_count(piece.get("NumberOfCells"), "NumberOfCells", _MAX_CELLS)

    points_nodes = piece.findall("./Points/DataArray")
    if len(points_nodes) != 1:
        raise ValueError("VTU must contain exactly one Points DataArray")
    if points_nodes[0].get("NumberOfComponents") not in (None, "3"):
        raise ValueError("VTU points must have NumberOfComponents=3")
    points = _float_array(points_nodes[0], 3 * n_points, "points").reshape(-1, 3)

    cells = piece.find("./Cells")
    if cells is None:
        raise ValueError("VTU has no Cells")
    arrays: dict[str, ET.Element] = {}
    for node in cells.findall("DataArray"):
        name = _clean_name(node.get("Name"), "cell topology array")
        if name in arrays:
            raise ValueError(f"duplicate VTU cell topology array {name}")
        arrays[name] = node
    conn = _int_array(arrays.get("connectivity"), "connectivity")
    offsets = _int_array(arrays.get("offsets"), "offsets")
    if len(offsets) != n_cells or len(conn) == 0 or offsets[-1] != len(conn):
        raise ValueError("invalid VTU cell topology")
    if np.any(conn < 0) or np.any(conn >= n_points):
        raise ValueError("invalid connectivity")
    starts = np.concatenate(([0], offsets[:-1]))
    if np.any(offsets - starts < 3):
        raise ValueError("VTU cells must have at least three vertices")

    fields: dict[str, np.ndarray] = {}
    for node in piece.findall("./CellData/DataArray"):
        name = _clean_name(node.get("Name"), "cell field")
        if name in fields:
            raise ValueError(f"duplicate VTU cell field {name}")
        if node.get("NumberOfComponents") not in (None, "1"):
            raise ValueError(f"VTU cell field {name} must be scalar")
        fields[name] = _float_array(node, n_cells, f"cell field {name}")
    for name in ("p", "u_x", "u_y", "u_z"):
        if name not in fields:
            raise ValueError("missing/inconsistent VTU field " + name)

    centre = []
    bounds = []
    start = 0
    for end in offsets:
        vertices = points[conn[start:end]]
        if len(np.unique(conn[start:end])) != end - start:
            raise ValueError("VTU cell repeats a vertex")
        centre.append(vertices.mean(axis=0))
        bounds.append(
            [
                vertices[:, 0].min(),
                vertices[:, 0].max(),
                vertices[:, 1].min(),
                vertices[:, 1].max(),
            ]
        )
        start = int(end)
    return np.asarray(centre), np.asarray(bounds), points, fields


def _checked_samples(values: object, label: str) -> np.ndarray:
    if not isinstance(values, np.ndarray):
        raise TypeError(f"{label} must be a numpy array")
    if values.ndim != 1 or values.dtype.kind not in "fiu":
        raise ValueError(f"{label} must be a one-dimensional real array")
    result = values.astype(float, copy=False)
    if not np.isfinite(result).all():
        raise ValueError("nonfinite or inconsistent wall samples")
    return result


def wall_sign_change(x_over_h: np.ndarray, ux: np.ndarray) -> list[float]:
    """One-cell reattachment proxy: linear zero-crossing from Ux<0 to Ux>=0."""
    x = _checked_samples(x_over_h, "wall x coordinate")
    u = _checked_samples(ux, "wall Ux samples")
    if x.shape != u.shape:
        raise ValueError("nonfinite or inconsistent wall samples")
    if len(x) > 1 and np.any(x[1:] <= x[:-1]):
        raise ValueError("wall x coordinate must increase strictly")
    roots = []
    for j in range(1, len(x)):
        if u[j - 1] < 0 <= u[j]:
            scale = max(-u[j - 1], u[j])
            before = -u[j - 1] / scale
            fraction = before / (before + u[j] / scale)
            root = float(x[j - 1] * (1.0 - fraction) + x[j] * fraction)
            if not math.isfinite(root):
                raise ValueError("wall zero-crossing is not finite")
            roots.append(root)
    return roots


def _finite(value: float, label: str) -> float:
    result = float(value)
    if not math.isfinite(result):
        raise ValueError(f"{label} is not finite")
    return result


def _strict_json_object(pairs: list[tuple[str, object]]) -> dict:
    result: dict[str, object] = {}
    for key, value in pairs:
        if key in result:
            raise ValueError(f"duplicate convergence.json key {key}")
        result[key] = value
    return result


def _reject_json_constant(raw: str) -> object:
    raise ValueError(f"convergence.json contains non-strict constant {raw}")


def _convergence_summary(summary_path: str) -> dict:
    data = _read_bounded(summary_path)
    try:
        cfg = json.loads(
            data.decode("utf-8"),
            object_pairs_hook=_strict_json_object,
            parse_constant=_reject_json_constant,
        )
    except (UnicodeDecodeError, json.JSONDecodeError) as exc:
        raise ValueError(f"cannot parse convergence.json: {exc}") from None
    if not isinstance(cfg, dict):
        raise TypeError("convergence.json must contain a JSON object")
    converged = cfg.get("converged", False)
    if type(converged) is not bool:
        raise ValueError("convergence.json converged must be a boolean")
    iterations = cfg.get("iterations", 0)
    if type(iterations) is not int or not 0 <= iterations <= _MAX_ITERATIONS:
        raise ValueError("convergence.json iterations is out of bounds")
    reason = cfg.get("convergence_reason")
    if reason is not None and (
        type(reason) is not str
        or len(reason) > _MAX_TEXT_CHARS
        or any(ord(ch) < 0x20 or ord(ch) == 0x7F for ch in reason)
    ):
        raise ValueError("convergence.json reason must be clean bounded text")
    history = cfg.get("history", [])
    if not isinstance(history, list) or len(history) > _MAX_HISTORY:
        raise ValueError("convergence.json history must be a bounded array")
    for entry in history:
        if not isinstance(entry, dict):
            raise TypeError("convergence.json history entries must be objects")
        for key in (
            "momentum_equation_residual_rhs_relative",
            "continuity_normalized",
        ):
            value = entry.get(key)
            if value is not None and (
                type(value) not in (int, float) or not math.isfinite(value) or value < 0
            ):
                raise ValueError(f"convergence.json {key} must be finite and >= 0")
    last = history[-1] if history else {}
    return {
        "converged": converged,
        "iterations": iterations,
        "reason": reason,
        "last_momentum_rhs_relative": last.get(
            "momentum_equation_residual_rhs_relative"
        ),
        "last_continuity_normalized": last.get("continuity_normalized"),
    }


def diagnostic(path: Path, *, require_sst: bool = False) -> dict:
    if type(require_sst) is not bool:
        raise ValueError("require_sst must be a boolean")
    text_path = _checked_path(path, "VTU path")
    centres, bounds, _points, fields = read_ascii_vtu(Path(text_path))
    n = len(centres)
    wall = np.isclose(bounds[:, 2], 0, rtol=0, atol=1e-11) & (bounds[:, 0] >= -1e-11)
    wall_idx = np.where(wall)[0]
    wall_idx = wall_idx[np.argsort(centres[wall_idx, 0])]
    if len(wall_idx) == 0:
        raise ValueError("cannot identify lower wall after the step")
    xx = centres[wall_idx, 0] / H
    yy = centres[wall_idx, 1]
    ux = fields["u_x"][wall_idx]
    if np.any(yy <= 0) or not np.isfinite(xx).all():
        raise ValueError("invalid first-cell wall distance")
    roots = wall_sign_change(xx, ux)
    # One-point wall derivative, not a verified wall-traction reconstruction.
    with np.errstate(over="ignore", invalid="ignore", divide="ignore"):
        cf_proxy = (2.0 * NU / U_NOMINAL**2) * ux / yy
        downstream_p = float(fields["p"][wall_idx[-1]])
        dynamic = 0.5 * RHO * U_NOMINAL**2
        cp_shift_proxy = fields["p"][wall_idx] / dynamic - downstream_p / dynamic
        log_yplus = np.where(
            ux == 0,
            -np.inf,
            0.5 * (np.log(np.abs(ux)) + np.log(yy) - math.log(NU)),
        )
        yplus_viscous_proxy = np.exp(log_yplus)
        speed_max = float(np.hypot(fields["u_x"], fields["u_y"]).max())
        pressure_span = float(fields["p"].max() - fields["p"].min())
    for label, values in (
        ("wall Cf proxy", cf_proxy),
        ("wall Cp proxy", cp_shift_proxy),
        ("wall y+ proxy", yplus_viscous_proxy),
    ):
        if not np.isfinite(values).all():
            raise ValueError(f"{label} is not finite")
    _finite(speed_max, "maximum speed")
    _finite(pressure_span, "pressure span")
    # The experiment shifts Cp toward zero at x/H=40. The coarse mesh
    # does not include an exact wall sample at x/H=40: use its farthest
    # wall sample as a DIAGNOSTIC, not an experimental Cp comparison.
    output = {
        "file": text_path,
        "cells": n,
        "geometry_proxy": "first-cell vertex centroid; not finite-volume cell centroid on skewed cells",
        "reference": {
            "experiment_xr_h": REFERENCE_EXPERIMENT,
            "experiment_sigma": REFERENCE_SIGMA,
            "NASA_SSTm_quasi_steady_xr_h": REFERENCE_SSTM,
            "directly_comparable": False,
            "reason": "surrogate coarse mesh, different inlet profile and wall treatment, first-order upwind",
        },
        "n_wall_cells": len(wall_idx),
        "n_reversed_wall_cells": int((ux < 0).sum()),
        "near_wall_ux_zero_crossings_x_h_proxy": roots,
        "distance_to_experiment_x_h_proxy": _finite(
            roots[-1] - REFERENCE_EXPERIMENT, "distance to experiment"
        )
        if roots
        else None,
        "wall_cf_proxy_min": float(cf_proxy.min()),
        "wall_cf_proxy_max": float(cf_proxy.max()),
        "wall_cp_shift_proxy_min": float(cp_shift_proxy.min()),
        "wall_cp_shift_proxy_max": float(cp_shift_proxy.max()),
        "wall_cp_shift_proxy_min_at_x_h": float(xx[int(np.argmin(cp_shift_proxy))]),
        "wall_cp_shift_anchor_x_h": float(xx[-1]),
        "wall_cp_shift_anchor_p_pa": downstream_p,
        "wall_cp_note": "shifted by final lower-wall sample, not NASA experimental Cp alignment at x/H~40",
        "wall_yplus_viscous_proxy_min": float(yplus_viscous_proxy.min()),
        "wall_yplus_viscous_proxy_max": float(yplus_viscous_proxy.max()),
        "u_min_m_s": float(fields["u_x"].min()),
        "u_max_m_s": float(fields["u_x"].max()),
        "speed_max_m_s": speed_max,
        "pressure_span_pa": pressure_span,
        "near_wall_table": [
            {
                "cell": int(i),
                "x_h": float(x),
                "y_h": _finite(y / H, "wall y/H"),
                "u_x": float(u),
                "cf_proxy": float(c),
                "yplus_proxy": float(yp),
                "p_pa": float(fields["p"][i]),
                "cp_shift_proxy": float(cp),
            }
            for i, x, y, u, c, yp, cp in zip(
                wall_idx, xx, yy, ux, cf_proxy, yplus_viscous_proxy, cp_shift_proxy
            )
        ],
    }
    field_names = ("k", "omega", "nu_t", "wall_distance", "sst_strain_rate")
    if require_sst and not all(x in fields for x in field_names):
        raise ValueError("SST VTU fields not exported; must run V21 production solver")
    if all(x in fields for x in field_names):
        k = fields["k"]
        omega = fields["omega"]
        nu_t = fields["nu_t"]
        if (
            np.any(k < 0)
            or np.any(omega <= 0)
            or np.any(nu_t < 0)
            or np.any(fields["wall_distance"] < 0)
            or np.any(fields["sst_strain_rate"] < 0)
        ):
            raise ValueError("inadmissible SST state")
        with np.errstate(over="ignore", invalid="ignore"):
            nut_ratio = nu_t / NU
        if not np.isfinite(nut_ratio).all():
            raise ValueError("SST nu_t/nu is not finite")
        output["sst"] = {
            "k_min": float(k.min()),
            "k_max": float(k.max()),
            "omega_min": float(omega.min()),
            "omega_max": float(omega.max()),
            "nut_over_nu_max": float(nut_ratio.max()),
            "nut_over_nu_wall_max": float(nut_ratio[wall_idx].max()),
            "k_near_wall_max": float(k[wall_idx].max()),
        }
    summary_path = os.path.join(os.path.dirname(text_path), "convergence.json")
    if os.path.lexists(summary_path):
        output["convergence"] = _convergence_summary(summary_path)
    output["physical_qualification"] = "NOT_QUALIFIED"
    json.dumps(output, allow_nan=False)
    return output


def _write_exclusive(path: str, payload: bytes) -> None:
    try:
        fd = os.open(path, os.O_WRONLY | os.O_CREAT | os.O_EXCL, 0o666)
    except OSError as exc:
        raise ValueError(
            f"cannot create output {path}: {exc.strerror or exc}"
        ) from None
    try:
        view = memoryview(payload)
        while view:
            written = os.write(fd, view)
            view = view[written:]
        os.fsync(fd)
    finally:
        os.close(fd)


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("vtu", nargs="+", type=Path)
    ap.add_argument("--require-sst", action="store_true")
    ap.add_argument("--output", type=Path, required=True)
    args = ap.parse_args(argv)
    try:
        inputs = [_checked_path(p, "VTU path") for p in args.vtu]
        resolved = [os.path.realpath(p) for p in inputs]
        if len(set(resolved)) != len(resolved):
            raise ValueError("duplicate VTU input")
        output = _checked_path(args.output, "output path")
        if os.path.realpath(output) in resolved:
            raise ValueError("output must not overwrite a VTU input")
        records = [diagnostic(Path(p), require_sst=args.require_sst) for p in inputs]
        payload = (
            json.dumps({"results": records}, indent=2, allow_nan=False) + "\n"
        ).encode("utf-8")
        _write_exclusive(output, payload)
    except (TypeError, ValueError) as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 2
    for row in records:
        print(
            row["file"],
            "reattachment Ux proxy:",
            row["near_wall_ux_zero_crossings_x_h_proxy"],
            "momentum:",
            row.get("convergence", {}).get("last_momentum_rhs_relative"),
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
