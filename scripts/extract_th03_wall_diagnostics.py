"""Extract diagnostic BFS Cf and reattachment from CFDX *native* face CSV.

This uses CFDX's explicitly first-order one-sided wall shear. It is a
mesh-sensitivity diagnostic and cannot by itself validate Driver--Seegmiller.
The reference-comparison oracle still requires full three-mesh evidence.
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

MAX_CSV_BYTES = 256 << 20
MAX_CSV_ROWS = 4_194_304
MAX_CSV_COLUMNS = 256
MAX_FIELD_CHARS = 8192
MAX_PATCH_CHARS = 256
_WALL_METHOD = "first_order_one_sided_diagnostic"
_NUMBER_RE = re.compile(r"[+-]?(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[eE][+-]?[0-9]+)?")


class WallDiagnosticError(ValueError):
    pass


def _require(condition: bool, message: str) -> None:
    if not condition:
        raise WallDiagnosticError(message)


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
        raise WallDiagnosticError(f"{name}: numeric value out of range") from exc
    _require(math.isfinite(value), f"{name}: requires finite value")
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


def _snapshot_csv(path: object, label: str) -> list[list[str]]:
    """Bounded regular-file snapshot via descriptor; never blocks on a FIFO."""
    try:
        resolved = os.fspath(path)  # type: ignore[arg-type]
    except TypeError as exc:
        raise WallDiagnosticError(f"{label}: invalid path") from exc
    _require(
        type(resolved) is str and 0 < len(resolved) <= 4096 and "\x00" not in resolved,
        f"{label}: invalid path",
    )
    try:
        descriptor = os.open(resolved, os.O_RDONLY | os.O_NONBLOCK)
    except OSError as exc:
        raise WallDiagnosticError(f"{label}: missing or unreadable file") from exc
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
        raise WallDiagnosticError(f"{label}: unreadable file") from exc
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
        raise WallDiagnosticError(f"{label}: not valid UTF-8") from exc
    try:
        rows = list(csv.reader(io.StringIO(text, newline="")))
    except csv.Error as exc:
        raise WallDiagnosticError(f"{label}: malformed CSV") from exc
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


def calculate_wall_diagnostics(
    face_csv: Path,
    *,
    patch: str,
    density: float,
    bulk_speed: float,
    step_height: float,
    step_x: float = 0.0,
) -> tuple[list[dict[str, float]], float]:
    _require(
        _is_clean_text(patch, MAX_PATCH_CHARS),
        "wall patch must be a clean nonempty name",
    )
    density = _finite_scalar(density, "density")
    bulk_speed = _finite_scalar(bulk_speed, "inlet speed")
    step_height = _finite_scalar(step_height, "step height")
    step_x = _finite_scalar(step_x, "step origin")
    _require(
        density > 0.0 and bulk_speed != 0.0 and step_height > 0.0,
        "invalid density, inlet speed, step height or step origin",
    )
    normalization = density * bulk_speed * bulk_speed
    _require(
        math.isfinite(normalization) and normalization > 0.0,
        "Cf normalization out of range",
    )
    columns, rows = _table(
        face_csv,
        "face CSV",
        {"patch", "x_m", "area_m2", "wall_shear_x_Pa", "wall_shear_method"},
    )
    grouped: dict[float, list[tuple[float, float]]] = defaultdict(list)
    for row in rows:
        face_patch = row[columns["patch"]]
        # The producer emits a quoted patch name or "" for interior faces.
        # A control/bidi character means the row is corrupted; never let it
        # silently drop a wall station by failing the patch match.
        _require(
            not any(
                unicodedata.category(char) in {"Cc", "Cf", "Cs", "Zl", "Zp"}
                for char in face_patch
            ),
            "face CSV: corrupted patch name",
        )
        if face_patch != patch:
            continue
        _require(
            row[columns["wall_shear_method"]] == _WALL_METHOD,
            "wall-shear reconstruction missing or not supported",
        )
        x = _csv_number(row[columns["x_m"]], "face position")
        area = _csv_number(row[columns["area_m2"]], "face area")
        shear = _csv_number(row[columns["wall_shear_x_Pa"]], "wall shear")
        _require(area > 0.0, "non-finite face position, area or shear")
        x_over_h = (x - step_x) / step_height
        _require(math.isfinite(x_over_h), "wall station position out of range")
        if x_over_h >= 0:
            # Group only faces at the same streamwise station. For an
            # unstructured wall this remains a raw-face diagnostic; a
            # production comparison needs explicit binning/error bounds.
            grouped[round(x_over_h, 12)].append((shear, area))
    _require(len(grouped) >= 3, "at least 3 downstream wall stations are mandatory")
    profiles = []
    for x, samples in sorted(grouped.items()):
        numerator = sum(s * a for s, a in samples)
        denominator = sum(a for _, a in samples)
        _require(
            math.isfinite(numerator)
            and math.isfinite(denominator)
            and denominator > 0.0,
            "wall station shear average out of range",
        )
        cf = 2.0 * (numerator / denominator) / normalization
        _require(math.isfinite(cf), "wall station Cf out of range")
        profiles.append({"x": x, "value": cf})
    crossings = []
    for previous, current in itertools.pairwise(profiles):
        # The separated zone has Cf<0; the first negative->positive
        # crossing is the definition. Zero-valued isolated wall samples
        # are not assumed to be positive (avoid accidental false root).
        if previous["value"] < 0 < current["value"]:
            xa, xb = previous["x"], current["x"]
            ca, cb = previous["value"], current["value"]
            crossings.append(xa - ca * (xb - xa) / (cb - ca))
    _require(
        len(crossings) == 1,
        f"expected one negative-to-positive Cf crossing, found {len(crossings)}",
    )
    _require(math.isfinite(crossings[0]), "reattachment crossing out of range")
    return profiles, crossings[0]


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--face-csv", required=True, type=Path)
    parser.add_argument("--patch", required=True)
    parser.add_argument("--density", required=True, type=float)
    parser.add_argument("--bulk-speed", required=True, type=float)
    parser.add_argument("--step-height", required=True, type=float)
    parser.add_argument("--step-x", type=float, default=0.0)
    parser.add_argument("--output-dir", required=True, type=Path)
    args = parser.parse_args()
    created: list[Path] = []
    try:
        profiles, root = calculate_wall_diagnostics(
            args.face_csv,
            patch=args.patch,
            density=args.density,
            bulk_speed=args.bulk_speed,
            step_height=args.step_height,
            step_x=args.step_x,
        )
        buffer = io.StringIO(newline="")
        writer = csv.DictWriter(buffer, fieldnames=("x", "value"))
        writer.writeheader()
        writer.writerows(profiles)
        payloads = (
            ("cf_diagnostic.csv", buffer.getvalue()),
            (
                "reattachment_diagnostic.json",
                json.dumps(
                    {
                        "case_id": "TH-03",
                        "reattachment_x_over_h": root,
                        "physical_qualification": "NOT_QUALIFIED",
                        "wall_shear_method": _WALL_METHOD,
                        "wall_face_stations": len(profiles),
                    },
                    indent=2,
                    allow_nan=False,
                )
                + "\n",
            ),
        )
        args.output_dir.mkdir(parents=True, exist_ok=True)
        for name, payload in payloads:
            path = args.output_dir / name
            # Never overwrite: an existing output (including the input CSV
            # or a symlink target) is evidence, not a scratch file.
            descriptor = os.open(
                path,
                os.O_WRONLY | os.O_CREAT | os.O_EXCL | os.O_NONBLOCK,
                0o644,
            )
            created.append(path)
            with os.fdopen(descriptor, "w", encoding="utf-8", newline="") as stream:
                stream.write(payload)
    except (OSError, WallDiagnosticError, ValueError) as error:
        # Do not leave a partial diagnostic pair behind on failure.
        for path in created:
            try:
                path.unlink()
            except OSError:
                pass
        parser.exit(2, f"TH-03 wall diagnostic FAIL: {error}\n")
    print(f"TH-03 first-order diagnostic x_r/h = {root:.6g} (NOT VALIDATED)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
