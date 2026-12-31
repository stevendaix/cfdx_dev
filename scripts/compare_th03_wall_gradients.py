"""Independent first-order vs quadratic-normal BFS wall shear diagnostic.

Uses two aligned cell-centre samples and the exact no-slip value at a planar
horizontal wall. No pressure fitting, wall functions, or 3D unstructured
reconstruction: it deliberately *fails* outside this limited geometry.
The two-cell fit estimates sensitivity to reconstruction order, NOT a
qualified Cf, a published reattachment measurement, or a grid study.
"""

from __future__ import annotations

import argparse
import csv
import io
import itertools
import json
import math
import os
import re
import stat
import unicodedata
from collections import defaultdict
from pathlib import Path

try:
    from scripts.extract_th03_wall_diagnostics import (
        WallDiagnosticError,
        calculate_wall_diagnostics,
    )
except ImportError:
    from extract_th03_wall_diagnostics import (  # type: ignore[no-redef]
        WallDiagnosticError,
        calculate_wall_diagnostics,
    )

MAX_CSV_BYTES = 256 << 20
MAX_CSV_ROWS = 4_194_304
MAX_CSV_COLUMNS = 256
MAX_FIELD_CHARS = 8192
MAX_PATCH_CHARS = 256
_NUMBER_RE = re.compile(r"[+-]?(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[eE][+-]?[0-9]+)?")


class WallFitError(ValueError):
    pass


def _require(condition: bool, message: str) -> None:
    if not condition:
        raise WallFitError(message)


def _is_clean_text(value: object, max_chars: int) -> bool:
    return (
        type(value) is str
        and bool(value)
        and len(value) <= max_chars
        and value == value.strip()
        and not any(
            unicodedata.category(char) in {"Cc", "Cf", "Cs", "Zl", "Zp"}
            for char in value
        )
    )


def _finite_scalar(raw: object, name: str) -> float:
    """Exact int/float only: bool/str coercions never pass a gate."""
    _require(type(raw) in (int, float), f"{name}: nonnumeric value")
    try:
        value = float(raw)  # type: ignore[arg-type]
    except OverflowError as exc:
        raise WallFitError(f"{name}: numeric value out of range") from exc
    _require(math.isfinite(value), f"{name}: requires finite value")
    return value


def checked_float(value: str, name: str) -> float:
    """Strict decimal CSV field: no padding, underscores or unicode digits."""
    _require(
        type(value) is str and _NUMBER_RE.fullmatch(value) is not None,
        f"{name} must be a number",
    )
    result = float(value)
    _require(math.isfinite(result), f"{name} must be finite")
    return result


def _snapshot_csv(path: object, label: str) -> list[list[str]]:
    """Bounded regular-file snapshot via descriptor; never blocks on a FIFO."""
    try:
        resolved = os.fspath(path)  # type: ignore[arg-type]
    except TypeError as exc:
        raise WallFitError(f"{label}: invalid path") from exc
    _require(
        type(resolved) is str and 0 < len(resolved) <= 4096 and "\x00" not in resolved,
        f"{label}: invalid path",
    )
    try:
        descriptor = os.open(resolved, os.O_RDONLY | os.O_NONBLOCK)
    except OSError as exc:
        raise WallFitError(f"{label}: missing or unreadable file") from exc
    try:
        before = os.fstat(descriptor)
        _require(
            stat.S_ISREG(before.st_mode) and before.st_size <= MAX_CSV_BYTES,
            f"{label}: not a bounded regular file",
        )
        chunks: list[bytes] = []
        total = 0
        while True:
            chunk = os.read(descriptor, 1 << 20)
            if not chunk:
                break
            total += len(chunk)
            _require(total <= MAX_CSV_BYTES, f"{label}: file exceeds size bound")
            chunks.append(chunk)
        after = os.fstat(descriptor)
    except OSError as exc:
        raise WallFitError(f"{label}: unreadable file") from exc
    finally:
        os.close(descriptor)
    _require(
        (before.st_dev, before.st_ino, before.st_size, before.st_mtime_ns)
        == (after.st_dev, after.st_ino, after.st_size, after.st_mtime_ns)
        and total == before.st_size,
        f"{label}: file changed while being read",
    )
    try:
        text = b"".join(chunks).decode("utf-8")
    except UnicodeDecodeError as exc:
        raise WallFitError(f"{label}: not valid UTF-8") from exc
    try:
        rows = list(csv.reader(io.StringIO(text, newline="")))
    except csv.Error as exc:
        raise WallFitError(f"{label}: malformed CSV") from exc
    _require(len(rows) <= MAX_CSV_ROWS + 1, f"{label}: too many rows")
    return rows


def _table(
    path: object, label: str, needed: set[str], missing_message: str
) -> tuple[dict[str, int], list[list[str]]]:
    rows = _snapshot_csv(path, label)
    _require(bool(rows), missing_message)
    header, data = rows[0], rows[1:]
    _require(
        0 < len(header) <= MAX_CSV_COLUMNS
        and all(_is_clean_text(name, 128) for name in header)
        and len(set(header)) == len(header),
        f"{label}: invalid or duplicate header fields",
    )
    _require(needed.issubset(header) and bool(data), missing_message)
    for row in data:
        _require(
            len(row) == len(header)
            and all(len(field) <= MAX_FIELD_CHARS for field in row),
            f"{label}: row width or field size mismatch",
        )
    return {name: index for index, name in enumerate(header)}, data


def quadratic_dudn(d1: float, u1: float, d2: float, u2: float) -> float:
    """Wall derivative for U(0)=0, U(d)=a*d+b*d^2, 0<d1<d2."""
    d1 = _finite_scalar(d1, "first wall distance")
    u1 = _finite_scalar(u1, "first cell velocity")
    d2 = _finite_scalar(d2, "second wall distance")
    u2 = _finite_scalar(u2, "second cell velocity")
    _require(0 < d1 < d2, "singular/nonfinite quadratic wall-normal stencil")
    # Scaled form of (u1*d2^2 - u2*d1^2) / (d1*d2*(d2-d1)): the unscaled
    # products overflow/underflow long before the derivative itself does.
    ratio = d1 / d2
    result = (u1 - u2 * ratio * ratio) / (d1 * (1.0 - ratio))
    _require(math.isfinite(result), "nonfinite quadratic wall derivative")
    return result


def crossing(points: list[tuple[float, float]]) -> float:
    validated = []
    for point in points:
        _require(
            type(point) in (tuple, list) and len(point) == 2,
            "reattachment points must be (x, cf) pairs",
        )
        validated.append(
            (_finite_scalar(point[0], "station x"), _finite_scalar(point[1], "cf"))
        )
    ordered = sorted(validated)
    _require(
        all(b[0] > a[0] for a, b in itertools.pairwise(ordered)),
        "duplicate wall station x in reattachment profile",
    )
    roots = []
    for (xa, ca), (xb, cb) in itertools.pairwise(ordered):
        if ca < 0 < cb:
            # Scale before dividing and use a convex combination so huge
            # stations/Cf cannot overflow into an infinite or wrong root.
            scale = max(-ca, cb)
            weight = (-ca / scale) / ((-ca / scale) + (cb / scale))
            roots.append(xa * (1.0 - weight) + xb * weight)
    if len(roots) != 1:
        raise WallFitError(
            f"expected exactly one negative-positive reattachment, found {len(roots)}"
        )
    _require(math.isfinite(roots[0]), "reattachment crossing out of range")
    return roots[0]


def compare(
    face_csv: Path,
    cell_csv: Path,
    *,
    patch: str,
    density: float,
    viscosity: float,
    bulk_speed: float,
    step_height: float,
    step_x: float = 0.0,
) -> dict:
    _require(
        _is_clean_text(patch, MAX_PATCH_CHARS),
        "wall patch must be a clean nonempty name",
    )
    density = _finite_scalar(density, "density")
    viscosity = _finite_scalar(viscosity, "kinematic viscosity")
    bulk_speed = _finite_scalar(bulk_speed, "bulk speed")
    step_height = _finite_scalar(step_height, "step height")
    step_x = _finite_scalar(step_x, "step origin")
    _require(
        density > 0 and viscosity > 0 and bulk_speed != 0 and step_height > 0,
        "invalid physical normalization or fluid viscosity",
    )
    dynamic_viscosity = density * viscosity
    _require(
        math.isfinite(dynamic_viscosity) and dynamic_viscosity > 0,
        "dynamic viscosity out of range",
    )
    normalization = density * bulk_speed * bulk_speed
    _require(
        math.isfinite(normalization) and normalization > 0,
        "Cf normalization out of range",
    )
    try:
        _first_profile, first_root = calculate_wall_diagnostics(
            face_csv,
            patch=patch,
            density=density,
            bulk_speed=bulk_speed,
            step_height=step_height,
            step_x=step_x,
        )
    except WallDiagnosticError as exc:
        raise WallFitError(str(exc)) from exc
    cell_columns, cell_rows = _table(
        cell_csv,
        "cell CSV",
        {"x_m", "y_m", "z_m", "u_x_m_s"},
        "cell CSV is missing geometry or velocity",
    )
    samples = [
        tuple(
            checked_float(row[cell_columns[name]], name)
            for name in ("x_m", "y_m", "z_m", "u_x_m_s")
        )
        for row in cell_rows
    ]
    face_columns, face_rows = _table(
        face_csv,
        "face CSV",
        {
            "patch",
            "x_m",
            "y_m",
            "z_m",
            "area_x_m2",
            "area_y_m2",
            "area_z_m2",
            "area_m2",
            "wall_normal_distance_m",
            "wall_shear_x_Pa",
            "wall_shear_method",
        },
        "face CSV is missing geometry or wall shear",
    )
    # Area-weighted station sums, grouped exactly like the first-order
    # profile: spanwise faces at one x are one station, never successive
    # profile points that can invent a crossing at a duplicated x.
    stations: dict[float, list[float]] = defaultdict(lambda: [0.0] * 5)
    for row in face_rows:
        face_patch = row[face_columns["patch"]]
        _require(
            not any(
                unicodedata.category(char) in {"Cc", "Cf", "Cs", "Zl", "Zp"}
                for char in face_patch
            ),
            "face CSV: corrupted patch name",
        )
        if face_patch != patch:
            continue
        x, y, z, ax, ay, az, area, first_dist, tau1 = (
            checked_float(row[face_columns[name]], name)
            for name in (
                "x_m",
                "y_m",
                "z_m",
                "area_x_m2",
                "area_y_m2",
                "area_z_m2",
                "area_m2",
                "wall_normal_distance_m",
                "wall_shear_x_Pa",
            )
        )
        if (x - step_x) < 0:
            continue
        _require(first_dist > 0, "wall normal distance must be positive")
        if not (
            area > 0
            and ay < 0
            and abs(ax) / area < 1e-10
            and abs(az) / area < 1e-10
            and abs(ay / area + 1) < 1e-10
        ):
            raise WallFitError("not a planar horizontal outward-down wall face")
        tol = 1e-9 * max(step_height, abs(x), 1)
        aligned: dict[float, float] = {}
        for cx, cy, cz, ux in samples:
            if abs(cx - x) <= tol and abs(cz - z) <= tol and cy > y:
                distance = cy - y
                _require(
                    math.isfinite(distance) and distance > 0,
                    "cell centre distance out of range",
                )
                previous = aligned.setdefault(distance, ux)
                _require(
                    previous == ux,
                    "ambiguous duplicate cell centre at one wall distance",
                )
        candidate = sorted(aligned.items())
        if len(candidate) < 2:
            raise WallFitError("wall station lacks two vertically aligned cell centres")
        (d1, u1), (d2, u2) = candidate[:2]
        if abs(d1 - first_dist) > 1e-8 * max(1, first_dist):
            raise WallFitError("first cell does not match wall normal distance")
        first_shear = dynamic_viscosity * u1 / d1
        _require(math.isfinite(first_shear), "first-order wall shear out of range")
        if abs(first_shear - tau1) > 1e-7 * max(1, abs(tau1)):
            raise WallFitError("face shear and cell state do not agree at first order")
        tau2 = dynamic_viscosity * quadratic_dudn(d1, u1, d2, u2)
        _require(math.isfinite(tau2), "quadratic wall shear out of range")
        x_over_h = (x - step_x) / step_height
        _require(math.isfinite(x_over_h), "wall station position out of range")
        cf_first = 2 * tau1 / normalization
        cf_quadratic = 2 * tau2 / normalization
        _require(
            math.isfinite(cf_first) and math.isfinite(cf_quadratic),
            "wall station Cf out of range",
        )
        sums = stations[round(x_over_h, 12)]
        sums[0] += area
        sums[1] += area * cf_first
        sums[2] += area * cf_quadratic
        sums[3] += area * d1
        sums[4] += area * d2
    if len(stations) < 3:
        raise WallFitError("not enough downstream wall stations")
    data = []
    for x_over_h, sums in sorted(stations.items()):
        _require(
            all(math.isfinite(value) for value in sums) and sums[0] > 0,
            "wall station average out of range",
        )
        data.append(
            {
                "x": x_over_h,
                "cf_first": sums[1] / sums[0],
                "cf_quadratic": sums[2] / sums[0],
                "d1_m": sums[3] / sums[0],
                "d2_m": sums[4] / sums[0],
            }
        )
    quadratic_root = crossing([(p["x"], p["cf_quadratic"]) for p in data])
    return {
        "status": "DIAGNOSTIC_ONLY",
        "physical_qualification": "NOT_QUALIFIED",
        "first_order_reattachment_x_over_h": first_root,
        "quadratic_reattachment_x_over_h": quadratic_root,
        "reconstruction_spread_x_over_h": abs(first_root - quadratic_root),
        "quadratic_method": "two_cell_normal_quadratic_diagnostic",
        "n_wall_stations": len(data),
        "profiles": data,
    }


def main() -> int:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--face-csv", type=Path, required=True)
    p.add_argument("--cell-csv", type=Path, required=True)
    p.add_argument("--patch", default="downstream_wall")
    p.add_argument("--density", type=float, required=True)
    p.add_argument("--kinematic-viscosity", type=float, required=True)
    p.add_argument("--bulk-speed", type=float, required=True)
    p.add_argument("--step-height", type=float, required=True)
    p.add_argument("--output", type=Path, required=True)
    args = p.parse_args()
    created = False
    try:
        result = compare(
            args.face_csv,
            args.cell_csv,
            patch=args.patch,
            density=args.density,
            viscosity=args.kinematic_viscosity,
            bulk_speed=args.bulk_speed,
            step_height=args.step_height,
        )
        payload = json.dumps(result, indent=2, allow_nan=False) + "\n"
        args.output.parent.mkdir(parents=True, exist_ok=True)
        # Never overwrite: an existing output (including an input CSV or a
        # symlink target) is evidence, not a scratch file.
        descriptor = os.open(
            args.output,
            os.O_WRONLY | os.O_CREAT | os.O_EXCL | os.O_NONBLOCK,
            0o644,
        )
        created = True
        with os.fdopen(descriptor, "w", encoding="utf-8", newline="") as stream:
            stream.write(payload)
    except (OSError, WallFitError, ValueError) as exc:
        if created:
            try:
                args.output.unlink()
            except OSError:
                pass
        p.exit(2, f"TH-03 quadratic wall-fit diagnostics FAIL: {exc}\n")
    print(
        f"TH-03 Cf first-order x_r/h={result['first_order_reattachment_x_over_h']:.6g}; "
        f"quadratic x_r/h={result['quadratic_reattachment_x_over_h']:.6g} "
        "(diagnostic only)"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
