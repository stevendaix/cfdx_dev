#!/usr/bin/env python3
"""Independent V22 TH-03 failure analysis. Never certifies an unconverged state.

This script measures spatial resolution, momentum hot spots, a sampled
limit-cycle signature, and two independent near-wall velocity reconstructions.
The reattachment estimates are NOT a substitute for mesh-converged wall Cf.

Inputs are validated fail-closed: malformed history JSON, coerced numbers
(bool/str/float cell indices), non-finite mesh or state values, and an
output path that would overwrite existing evidence are rejected with a
clean error instead of being silently reinterpreted.
"""

from __future__ import annotations

import argparse
import json
import math
import os
import stat
import sys
from collections import Counter
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from scripts.qualify_th03_v21 import NU, H, read_ascii_vtu, wall_sign_change

_MAX_FILE_BYTES = 2 * 1024**3
_MAX_PATH_CHARS = 4096
_MAX_HISTORY = 1_000_000
_RESIDUAL_FIELDS = (
    "momentum_equation_residual_rhs_relative",
    "continuity_normalized",
)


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


def _strict_json_object(pairs: list[tuple[str, object]]) -> dict:
    result: dict[str, object] = {}
    for key, value in pairs:
        if key in result:
            raise ValueError(f"duplicate history JSON key {key}")
        result[key] = value
    return result


def _reject_json_constant(raw: str) -> object:
    raise ValueError(f"history JSON contains non-strict constant {raw}")


def _write_exclusive(path: str, payload: bytes) -> None:
    try:
        fd = os.open(
            path,
            os.O_WRONLY | os.O_CREAT | os.O_EXCL | getattr(os, "O_NONBLOCK", 0),
            0o666,
        )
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


def _finite_number(value: object, label: str) -> float:
    if isinstance(value, (bool, np.bool_)) or (
        type(value) not in (int, float)
        and not isinstance(value, (np.integer, np.floating))
    ):
        raise TypeError(f"{label} must be a real number")
    result = float(value)
    if not math.isfinite(result):
        raise ValueError(f"{label} is not finite")
    return result


def _checked_array(values: object, label: str, columns: int | None) -> np.ndarray:
    if not isinstance(values, np.ndarray):
        raise TypeError(f"{label} must be a numpy array")
    if values.dtype.kind not in "fiu":
        raise ValueError(f"{label} must be a real numeric array")
    if columns is None:
        if values.ndim != 1:
            raise ValueError(f"{label} must be one-dimensional")
    elif values.ndim != 2 or values.shape[1] != columns:
        raise ValueError(f"{label} must have shape (n_cells, {columns})")
    if len(values) == 0:
        raise ValueError(f"{label} must not be empty")
    result = values.astype(float, copy=False)
    if not np.isfinite(result).all():
        raise ValueError(f"{label} contains non-finite values")
    return result


def _checked_mesh(centres: object, bounds: object) -> tuple[np.ndarray, np.ndarray]:
    checked_centres = _checked_array(centres, "cell centres", 3)
    checked_bounds = _checked_array(bounds, "cell bounds", 4)
    if len(checked_centres) != len(checked_bounds):
        raise ValueError("cell centres and bounds have different lengths")
    if np.any(checked_bounds[:, 1] <= checked_bounds[:, 0]) or np.any(
        checked_bounds[:, 3] <= checked_bounds[:, 2]
    ):
        raise ValueError("cell bounds must have positive x/y extent")
    return checked_centres, checked_bounds


def _checked_history(history: object) -> list[dict]:
    if not isinstance(history, list) or len(history) > _MAX_HISTORY:
        raise ValueError("history must be a bounded array")
    for entry in history:
        if not isinstance(entry, dict):
            raise TypeError("history entries must be objects")
        for key in _RESIDUAL_FIELDS:
            if key in entry:
                value = _finite_number(entry[key], f"history {key}")
                if value < 0:
                    raise ValueError(f"history {key} must be >= 0")
        if "momentum_residual_cell" in entry:
            cell = entry["momentum_residual_cell"]
            if type(cell) is not int or cell < 0:
                raise ValueError(
                    "history momentum_residual_cell must be a non-negative integer"
                )
    return history


def quadratic_wall_derivative(y1: float, u1: float, y2: float, u2: float) -> float:
    """Fit U_t(y)=a*y+b*y^2 through no-slip wall and two layer samples."""
    y1 = _finite_number(y1, "y1")
    u1 = _finite_number(u1, "u1")
    y2 = _finite_number(y2, "y2")
    u2 = _finite_number(u2, "u2")
    if y1 <= 0 or not (1.5 * y1 <= y2 <= 6 * y1):
        raise ValueError("ill-conditioned or non-finite quadratic wall stencil")
    result = ((u1 / y1) * y2 - (u2 / y2) * y1) / (y2 - y1)
    if not math.isfinite(result):
        raise ValueError("quadratic wall derivative is not finite")
    return float(result)


def periodicity(
    history: list[dict], *, field: str = "momentum_equation_residual_rhs_relative"
) -> dict:
    if (
        type(field) is not str
        or not field
        or len(field) > 256
        or any(ord(ch) < 0x20 or ord(ch) == 0x7F for ch in field)
    ):
        raise ValueError("periodicity field must be clean bounded text")
    checked = _checked_history(history)
    raw = [r.get(field) for r in checked][-60:]
    if len(raw) < 18 or any(value is None for value in raw):
        return {"status": "insufficient_data", "points": len(raw)}
    values = np.asarray(
        [_finite_number(value, f"history {field}") for value in raw], dtype=float
    )
    if np.any(values < 0):
        raise ValueError(f"history {field} must be >= 0")
    # Scale before differencing so huge-but-finite residuals cannot
    # overflow into NaN scores; the relative scores are unchanged.
    scale = float(np.max(values))
    if scale > 0:
        values = values / scale
    denominator = max(float(np.mean(values)), 1e-300)
    scores = {
        lag: float(np.sqrt(np.mean((values[lag:] - values[:-lag]) ** 2)) / denominator)
        for lag in range(1, min(12, len(values) // 3) + 1)
    }
    if not all(math.isfinite(score) for score in scores.values()):
        raise ValueError("periodicity scores are not finite")
    best = min(scores, key=scores.get)
    return {
        "status": "repeating_cycle_suspected"
        if scores[best] < 1e-3
        else "no_certified_cycle",
        "best_lag": best,
        "relative_rms_periodicity_error": scores[best],
        "scores_by_lag": {str(k): v for k, v in scores.items()},
        "points": len(values),
    }


def momentum_hotspots(
    history: list[dict], centres: np.ndarray, bounds: np.ndarray
) -> dict:
    checked_centres, checked_bounds = _checked_mesh(centres, bounds)
    counts: Counter[int] = Counter()
    for r in _checked_history(history):
        if "momentum_residual_cell" not in r:
            continue
        cell = r["momentum_residual_cell"]
        if cell >= len(checked_centres):
            raise ValueError("momentum residual cell index outside VTU mesh")
        counts[cell] += 1
    if not counts:
        return {"status": "missing_momentum_cell_history"}
    top = []
    for cell, hits in counts.most_common(10):
        dx = float((checked_bounds[cell, 1] - checked_bounds[cell, 0]) / H)
        dy = float((checked_bounds[cell, 3] - checked_bounds[cell, 2]) / H)
        if not (math.isfinite(dx) and math.isfinite(dy)) or dx <= 0 or dy <= 0:
            raise ValueError("invalid cell x/y geometry")
        x_over_h = float(checked_centres[cell, 0] / H)
        y_over_h = float(checked_centres[cell, 1] / H)
        aspect = max(dx / dy, dy / dx)
        if not all(math.isfinite(v) for v in (x_over_h, y_over_h, aspect)):
            raise ValueError("invalid cell x/y geometry")
        top.append(
            {
                "cell": cell,
                "count": hits,
                "x_over_h": x_over_h,
                "y_over_h": y_over_h,
                "dx_over_h": dx,
                "dy_over_h": dy,
                "bounding_box_aspect_ratio": aspect,
            }
        )
    up = sum(hits for cell, hits in counts.items() if checked_centres[cell, 0] < 0)
    n = sum(counts.values())
    return {"total_observations": n, "upstream_fraction": up / n, "top": top}


def compare_wall_reconstructions(
    centres: np.ndarray, bounds: np.ndarray, ux: np.ndarray
) -> dict:
    """Use only columns in the horizontal lower block: x/H in (0,8)."""
    checked_centres, checked_bounds = _checked_mesh(centres, bounds)
    checked_ux = _checked_array(ux, "Ux", None)
    if checked_ux.shape != (len(checked_centres),):
        raise ValueError("Ux vector has wrong size")
    candidates = np.where(
        (checked_centres[:, 0] > 0)
        & (checked_centres[:, 0] < 8 * H)
        & np.isclose(checked_bounds[:, 2], 0, atol=1e-10, rtol=0)
    )[0]
    rows = []
    for first in candidates:
        col = np.where(
            (np.abs(checked_bounds[:, 0] - checked_bounds[first, 0]) < 1e-10)
            & (np.abs(checked_bounds[:, 1] - checked_bounds[first, 1]) < 1e-10)
            & (checked_bounds[:, 2] >= -1e-10)
        )[0]
        col = col[np.argsort(checked_centres[col, 1])]
        if len(col) < 2 or col[0] != first:
            raise ValueError("missing second wall-normal cell; no silent fallback")
        second = int(col[1])
        y1, y2 = float(checked_centres[first, 1]), float(checked_centres[second, 1])
        with np.errstate(over="ignore", divide="ignore", invalid="ignore"):
            linear = float(checked_ux[first] / y1) if y1 != 0 else math.inf
        quadratic = quadratic_wall_derivative(
            y1, float(checked_ux[first]), y2, float(checked_ux[second])
        )
        row = {
            "x_over_h": float(checked_centres[first, 0] / H),
            "first_cell": int(first),
            "second_cell": second,
            "distance_ratio": y2 / y1,
            "linear_cf_proxy": 2 * NU * linear / 44.2**2,
            "quadratic_cf_proxy": 2 * NU * quadratic / 44.2**2,
            "ux_first": float(checked_ux[first]),
        }
        if not all(
            math.isfinite(row[key])
            for key in (
                "x_over_h",
                "distance_ratio",
                "linear_cf_proxy",
                "quadratic_cf_proxy",
            )
        ):
            raise ValueError("nonfinite near-wall reconstruction")
        rows.append(row)
    rows.sort(key=lambda r: r["x_over_h"])
    x = np.array([r["x_over_h"] for r in rows])
    a = np.array([r["linear_cf_proxy"] for r in rows])
    b = np.array([r["quadratic_cf_proxy"] for r in rows])
    if len(rows) < 3:
        raise ValueError("too few downstream wall stations")
    ra = wall_sign_change(x, a)
    rb = wall_sign_change(x, b)
    step = float(np.max(np.diff(x)))
    if not math.isfinite(step):
        raise ValueError("wall station spacing is not finite")
    return {
        "method": "two near-wall velocity extrapolations; NOT exact wall traction",
        "n_columns_0_to_8h": len(rows),
        "max_dx_between_centres_over_h": step,
        "linear_reattachment_x_over_h_proxy": ra,
        "quadratic_reattachment_x_over_h_proxy": rb,
        "delta_last_root_over_h": rb[-1] - ra[-1] if ra and rb else None,
        "experimental_half_width_over_h": 0.10,
        "resolution_smaller_than_experimental_half_width": step <= 0.10,
        "rows": rows,
    }


def upstream_reference_probe(centres: np.ndarray, ux: np.ndarray) -> dict:
    checked_centres = _checked_array(centres, "cell centres", 3)
    checked_ux = _checked_array(ux, "Ux", None)
    if checked_ux.shape != (len(checked_centres),):
        raise ValueError("Ux vector has wrong size")
    upstream = checked_centres[:, 0] < 0
    if not np.any(upstream):
        return {"status": "no_upstream_cells"}
    xs = np.unique(np.round(checked_centres[upstream, 0] / H, 7))
    if not np.isfinite(xs).all():
        raise ValueError("upstream station coordinates are not finite")
    nearest_x = float(xs[np.argmin(np.abs(xs + 4))])
    ids = np.where(np.abs(checked_centres[:, 0] / H - nearest_x) < 1e-5)[0]
    ids = ids[np.argsort(checked_centres[ids, 1])]
    # The lower upstream wall is at y/H=1 and the upper one at y/H=9.
    # These are simple samples; experimental upstream Uref and delta_99
    # must be compared using the same x/H=-4 location and normalization.
    mid = int(ids[np.argmin(abs(checked_centres[ids, 1] / H - 5))])
    result = {
        "target_x_over_h": -4.0,
        "nearest_sample_x_over_h": nearest_x,
        "station_offset_over_h": nearest_x + 4,
        "center_channel_u_x_at_nearest_sample_m_s": float(checked_ux[mid]),
        "n_cross_stream_cells": len(ids),
        "must_compare_full_upstream_profile": True,
    }
    if not all(
        math.isfinite(result[key])
        for key in (
            "nearest_sample_x_over_h",
            "station_offset_over_h",
            "center_channel_u_x_at_nearest_sample_m_s",
        )
    ):
        raise ValueError("upstream probe is not finite")
    return result


def _load_history(history_json: str) -> tuple[bool, list[dict]]:
    data = _read_bounded(history_json)
    try:
        cfg = json.loads(
            data.decode("utf-8"),
            object_pairs_hook=_strict_json_object,
            parse_constant=_reject_json_constant,
        )
    except (UnicodeDecodeError, json.JSONDecodeError) as exc:
        raise ValueError(f"cannot parse history JSON: {exc}") from None
    if not isinstance(cfg, dict):
        raise TypeError("history JSON must contain a JSON object")
    converged = cfg.get("converged", False)
    if type(converged) is not bool:
        raise ValueError("history JSON converged must be a boolean")
    return converged, _checked_history(cfg.get("history", []))


def analyse(vtu: Path, history_json: Path) -> dict:
    vtu_path = _checked_path(vtu, "VTU path")
    history_path = _checked_path(history_json, "history path")
    if os.path.realpath(vtu_path) == os.path.realpath(history_path):
        raise ValueError("VTU and history inputs must be different files")
    centres, bounds, _, fields = read_ascii_vtu(Path(vtu_path))
    converged, history = _load_history(history_path)
    wall = compare_wall_reconstructions(centres, bounds, fields["u_x"])
    hotspots = momentum_hotspots(history, centres, bounds)
    period = periodicity(history)
    report = {
        "source_vtu": vtu_path,
        "history_json": history_path,
        "reference": {
            "experiment_x_over_h": 6.26,
            "experimental_uncertainty_over_h": 0.10,
            "NASA_SSTm_quasisteady_x_over_h": 6.50,
            "experiment_uses_skin_friction_zero": True,
        },
        "convergence": {
            "solver_reported_converged": converged,
            "last_momentum_relative": history[-1].get(
                "momentum_equation_residual_rhs_relative"
            )
            if history
            else None,
            "last_continuity_normalized": history[-1].get("continuity_normalized")
            if history
            else None,
            "periodicity": period,
            "momentum_hotspots": hotspots,
        },
        "near_wall_reconstruction": wall,
        "upstream": upstream_reference_probe(centres, fields["u_x"]),
        "physical_qualification": "NOT_QUALIFIED",
        "limitations": [
            "state is not converged",
            "two layer wall shear is a diagnostic, not a verified face traction",
            "V21 uses first-order upwind momentum and surrogate mesh",
            "grid independence, y+, inlet profiles and Cp/Cf reference agreement not demonstrated",
        ],
    }
    json.dumps(report, allow_nan=False)
    return report


def main(argv: list[str] | None = None) -> int:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--vtu", type=Path, required=True)
    p.add_argument("--history", type=Path, required=True)
    p.add_argument("--output", type=Path, required=True)
    args = p.parse_args(argv)
    try:
        vtu_path = _checked_path(args.vtu, "VTU path")
        history_path = _checked_path(args.history, "history path")
        output = _checked_path(args.output, "output path")
        inputs = {os.path.realpath(vtu_path), os.path.realpath(history_path)}
        if len(inputs) != 2:
            raise ValueError("VTU and history inputs must be different files")
        if os.path.realpath(output) in inputs:
            raise ValueError("output must not overwrite an input")
        report = analyse(Path(vtu_path), Path(history_path))
        payload = (json.dumps(report, indent=2, allow_nan=False) + "\n").encode("utf-8")
        # Never overwrite: an existing output (including a symlink target)
        # is evidence, not a scratch file; the parent must already exist.
        _write_exclusive(output, payload)
    except (TypeError, ValueError) as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 2
    print(
        "momentum hotspot upstream fraction:",
        report["convergence"]["momentum_hotspots"].get("upstream_fraction"),
    )
    print(
        "cycle:",
        report["convergence"]["periodicity"]["status"],
        report["convergence"]["periodicity"].get("best_lag"),
    )
    print(
        "wall Cf-proxy roots:",
        report["near_wall_reconstruction"]["linear_reattachment_x_over_h_proxy"],
        report["near_wall_reconstruction"]["quadratic_reattachment_x_over_h_proxy"],
    )
    print("physical qualification:", report["physical_qualification"])
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
