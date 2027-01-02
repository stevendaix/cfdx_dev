"""Fail-closed TH-03 resolved-wall SST prequalification from native CFDX output.

This audits numerical wall resolution only.  A passing y+ preflight is NOT
proof of turbulence accuracy, mesh convergence, or experimental validation.
"""

from __future__ import annotations

import argparse
import csv
import io
import json
import math
import os
import re
import stat
import unicodedata
from pathlib import Path

MAX_CSV_BYTES = 256 << 20
MAX_CSV_ROWS = 4_194_304
MAX_CSV_COLUMNS = 256
MAX_FIELD_CHARS = 8192
MAX_PATCHES = 1024
MAX_PATCH_CHARS = 256
_WALL_METHOD = "first_order_one_sided_diagnostic"
_NUMBER_RE = re.compile(r"[+-]?(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[eE][+-]?[0-9]+)?")
_ID_RE = re.compile(r"0|[1-9][0-9]{0,18}")


class WallResolutionError(ValueError):
    pass


def _require(condition: bool, message: str) -> None:
    if not condition:
        raise WallResolutionError(message)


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


def finite_positive(raw: object, name: str) -> float:
    """Exact int/float only: bool/str coercions never pass a gate."""
    _require(type(raw) in (int, float), f"{name}: nonnumeric value")
    try:
        value = float(raw)  # type: ignore[arg-type]
    except OverflowError as exc:
        raise WallResolutionError(f"{name}: numeric value out of range") from exc
    _require(
        math.isfinite(value) and value > 0.0,
        f"{name}: requires finite strictly positive value",
    )
    return value


def _csv_number(raw: str, name: str) -> float:
    """Strict decimal CSV field: no padding, underscores or unicode digits."""
    _require(
        type(raw) is str and _NUMBER_RE.fullmatch(raw) is not None,
        f"{name}: nonnumeric value",
    )
    value = float(raw)
    _require(math.isfinite(value), f"{name}: nonfinite value")
    return value


def _csv_id(raw: str, name: str) -> int:
    _require(
        type(raw) is str and _ID_RE.fullmatch(raw) is not None,
        f"{name}: invalid identifier",
    )
    value = int(raw)
    _require(value <= 2**63 - 1, f"{name}: identifier out of range")
    return value


def _snapshot_csv(path: object, label: str) -> list[list[str]]:
    """Bounded regular-file snapshot via descriptor; never blocks on a FIFO."""
    try:
        resolved = os.fspath(path)  # type: ignore[arg-type]
    except TypeError as exc:
        raise WallResolutionError(f"{label}: invalid path") from exc
    _require(
        type(resolved) is str and 0 < len(resolved) <= 4096 and "\x00" not in resolved,
        f"{label}: invalid path",
    )
    try:
        descriptor = os.open(resolved, os.O_RDONLY | os.O_NONBLOCK)
    except OSError as exc:
        raise WallResolutionError(f"{label}: missing or unreadable file") from exc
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
        raise WallResolutionError(f"{label}: unreadable file") from exc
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
        raise WallResolutionError(f"{label}: not valid UTF-8") from exc
    try:
        rows = list(csv.reader(io.StringIO(text, newline="")))
    except csv.Error as exc:
        raise WallResolutionError(f"{label}: malformed CSV") from exc
    _require(len(rows) <= MAX_CSV_ROWS + 1, f"{label}: too many rows")
    return rows


def _table(
    path: object, label: str, needed: set[str]
) -> tuple[dict[str, int], list[list[str]]]:
    rows = _snapshot_csv(path, label)
    _require(bool(rows), f"{label}: missing header")
    header, data = rows[0], rows[1:]
    _require(
        0 < len(header) <= MAX_CSV_COLUMNS
        and all(_is_clean_text(name, 128) for name in header)
        and len(set(header)) == len(header),
        f"{label}: invalid or duplicate header fields",
    )
    _require(needed.issubset(header), f"{label}: missing required fields")
    for row in data:
        _require(
            len(row) == len(header)
            and all(len(field) <= MAX_FIELD_CHARS for field in row),
            f"{label}: row width or field size mismatch",
        )
    return {name: index for index, name in enumerate(header)}, data


def audit(
    face_path: Path,
    cell_path: Path,
    *,
    wall_patches: tuple[str, ...],
    density: float,
    viscosity: float,
    max_y_plus: float = 1.0,
) -> dict:
    _require(
        type(wall_patches) is tuple
        and 0 < len(wall_patches) <= MAX_PATCHES
        and all(_is_clean_text(patch, MAX_PATCH_CHARS) for patch in wall_patches)
        and len(set(wall_patches)) == len(wall_patches),
        "wall patches must be distinct and nonempty",
    )
    density = finite_positive(density, "density")
    viscosity = finite_positive(viscosity, "molecular kinematic viscosity")
    max_y_plus = finite_positive(max_y_plus, "max acceptable estimated y+")

    cell_columns, cell_rows = _table(cell_path, "cell CSV", {"cell_id", "nu_t_m2_s"})
    cells: dict[int, float] = {}
    for row in cell_rows:
        owner = _csv_id(row[cell_columns["cell_id"]], "owner cell ID")
        value = _csv_number(row[cell_columns["nu_t_m2_s"]], "turbulent viscosity")
        _require(
            owner not in cells and value >= 0.0,
            "invalid, negative, or duplicate turbulent viscosity",
        )
        cells[owner] = value
    _require(bool(cells), "missing cells")

    face_columns, face_rows = _table(
        face_path,
        "face CSV",
        {
            "patch",
            "owner",
            "wall_normal_distance_m",
            "wall_shear_x_Pa",
            "wall_shear_y_Pa",
            "wall_shear_z_Pa",
            "wall_shear_method",
        },
    )
    requested = set(wall_patches)
    entries: list[dict] = []
    covered_patches: set[str] = set()
    for row in face_rows:
        patch = row[face_columns["patch"]]
        if patch not in requested:
            continue
        _require(
            row[face_columns["wall_shear_method"]] == _WALL_METHOD,
            "unqualified wall shear method",
        )
        owner = _csv_id(row[face_columns["owner"]], "owner")
        tau = [
            _csv_number(row[face_columns[key]], "stress components")
            for key in ("wall_shear_x_Pa", "wall_shear_y_Pa", "wall_shear_z_Pa")
        ]
        _require(owner in cells, "unknown owner cell")
        distance = _csv_number(
            row[face_columns["wall_normal_distance_m"]], "wall-normal distance"
        )
        _require(distance > 0.0, "wall-normal distance: requires positive value")
        ratio = cells[owner] / viscosity
        yplus = distance * math.sqrt(math.hypot(*tau) / density) / viscosity
        _require(
            math.isfinite(yplus) and math.isfinite(ratio),
            "wall-resolution estimate out of range",
        )
        # Declared cross-checks are optional only when the producer left the
        # field empty (e.g. owner ratio without SST); a present value must be
        # a strict nonnegative decimal consistent with the recomputation.
        if "wall_y_plus_estimate" in face_columns:
            raw = row[face_columns["wall_y_plus_estimate"]]
            if raw != "":
                declared = _csv_number(raw, "declared wall y+")
                _require(
                    declared >= 0.0 and abs(declared - yplus) <= 1e-7 * max(1.0, yplus),
                    "native wall y+ differs from shear-derived y+",
                )
        if "owner_nu_t_over_nu" in face_columns:
            raw = row[face_columns["owner_nu_t_over_nu"]]
            if raw != "":
                declared = _csv_number(raw, "declared owner nu_t/nu")
                _require(
                    declared >= 0.0
                    and abs(declared - ratio) <= 1e-7 * max(1.0, declared),
                    "native owner nu_t/nu inconsistent with cell fields",
                )
        covered_patches.add(patch)
        entries.append(
            {"patch": patch, "y_plus_estimate": yplus, "owner_nu_t_over_nu": ratio}
        )
    _require(bool(entries), "no matching wall faces")
    missing = sorted(requested - covered_patches)
    if missing:
        shown = ", ".join(missing[:8])
        suffix = f" (+{len(missing) - 8} more)" if len(missing) > 8 else ""
        raise WallResolutionError(f"missing requested wall patches: {shown}{suffix}")
    maximum = max(e["y_plus_estimate"] for e in entries)
    minimum = min(e["y_plus_estimate"] for e in entries)
    return {
        "case_id": "TH-03",
        "status": "PREFLIGHT_PASS" if maximum <= max_y_plus else "BLOCKED",
        "physical_qualification": "NOT_QUALIFIED",
        "wall_method": _WALL_METHOD,
        "n_faces": len(entries),
        "min_y_plus_estimate": minimum,
        "max_y_plus_estimate": maximum,
        "max_owner_nu_t_over_nu": max(e["owner_nu_t_over_nu"] for e in entries),
        "wall_y_plus_preflight_threshold": max_y_plus,
        "reason": (
            "resolved-wall SST y+ preflight only; full physical qualification still required"
            if maximum <= max_y_plus
            else "first-cell wall resolution fails the resolved-wall SST preflight"
        ),
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--face-csv", type=Path, required=True)
    parser.add_argument("--cell-csv", type=Path, required=True)
    parser.add_argument("--patch", action="append", required=True)
    parser.add_argument("--density", type=float, required=True)
    parser.add_argument("--kinematic-viscosity", type=float, required=True)
    parser.add_argument("--max-y-plus", type=float, default=1.0)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    try:
        result = audit(
            args.face_csv,
            args.cell_csv,
            wall_patches=tuple(args.patch),
            density=args.density,
            viscosity=args.kinematic_viscosity,
            max_y_plus=args.max_y_plus,
        )
        payload = json.dumps(result, indent=2, allow_nan=False) + "\n"
        # Never overwrite: an existing output (including an input CSV or a
        # symlink target) is evidence, not a scratch file.
        args.output.parent.mkdir(parents=True, exist_ok=True)
        descriptor = os.open(
            args.output,
            os.O_WRONLY | os.O_CREAT | os.O_EXCL | os.O_NONBLOCK,
            0o644,
        )
        try:
            with os.fdopen(descriptor, "w", encoding="utf-8") as stream:
                stream.write(payload)
        except BaseException:
            # Do not leave a partial report behind on write failure.
            try:
                args.output.unlink()
            except OSError:
                pass
            raise
    except (OSError, WallResolutionError, ValueError) as exc:
        parser.exit(2, f"TH-03 wall resolution preflight ERROR: {exc}\n")
    print(
        f"TH-03 wall {result['status']}: max y+ estimate="
        f"{result['max_y_plus_estimate']:.4g}; "
        f"max owner nu_t/nu={result['max_owner_nu_t_over_nu']:.4g}"
    )
    return 0 if result["status"] == "PREFLIGHT_PASS" else 2


if __name__ == "__main__":
    raise SystemExit(main())
