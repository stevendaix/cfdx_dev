"""Compare two converged NACA wall-face CSVs without claiming GCI.

This is a spatial attribution of changes in pressure/viscous forces.
A physical reference and a third converged grid are still mandatory.

Inputs are parsed strictly and fail-closed: only the producer form is
accepted. The producer (``test_naca0012_geometry.cpp``, gated by
``CFDX_NACA_FACE_PROFILES_CSV``) writes the exact header below, then one
row per airfoil face of the O-grid patch (``2*N+1`` faces, so exactly one
centreline face with ``y_over_c == 0``), with plain decimal face ids and
``std::setprecision(17)`` default-format doubles. Unknown, duplicated or
reordered columns, extra or missing values, non-canonical numeric tokens,
out-of-chord samples and duplicated face/geometry rows are rejected,
never credited. Force sums are evaluated exactly (``Fraction``), so
extreme-but-finite terms cannot overflow into a spurious pass or
non-standard JSON, and a result beyond float range fails closed. Each
CSV is read once as a bounded regular non-symlink file and the JSON
output is written atomically, never through a symlink or over an input.
``read_profile`` is shared with ``naca_wall_radial_comparison.py``, which
consumes the same producer CSVs.
"""

from __future__ import annotations

import argparse
import json
import math
import os
import re
import stat
import sys
import tempfile
from fractions import Fraction
from pathlib import Path

BINS = (
    (0, 0.05),
    (0.05, 0.10),
    (0.10, 0.25),
    (0.25, 0.50),
    (0.50, 0.75),
    (0.75, 0.90),
    (0.90, 1.001),
)
COLUMNS = (
    "face",
    "x_over_c",
    "y_over_c",
    "Cp",
    "Cf_tangent",
    "Cd_pressure_face",
    "Cd_viscous_face",
)

_HEADER = ",".join(COLUMNS)
_MAX_FILE_BYTES = 16 * 1024**2
_MAX_ROWS = 1_000_000
_MAX_PATH_CHARS = 4096
# Face ids are std::size_t mesh indices printed in plain decimal.
_FACE_TOKEN = re.compile(r"(?:0|[1-9][0-9]*)\Z")


def _checked_path(path: object) -> str:
    if isinstance(path, (str, os.PathLike)):
        text = os.fspath(path)
        if type(text) is not str:
            raise ValueError("path must be a text path")
    else:
        raise ValueError("path must be a path")  # noqa: TRY004 - uniform contract
    if not text or len(text) > _MAX_PATH_CHARS or "\x00" in text:
        raise ValueError("path must be a bounded non-empty path")
    if any(ord(char) < 0x20 or ord(char) == 0x7F for char in text):
        raise ValueError("path must not contain control characters")
    return text


def _read_bounded(path: str) -> tuple[bytes, tuple[int, int]]:
    """Read one bounded regular non-symlink file once; return bytes+identity."""
    flags = os.O_RDONLY | getattr(os, "O_NONBLOCK", 0) | getattr(os, "O_NOFOLLOW", 0)
    try:
        fd = os.open(path, flags)
    except OSError as exc:
        raise ValueError(f"cannot open {path}: {exc.strerror or exc}") from None
    try:
        info = os.fstat(fd)
        if not stat.S_ISREG(info.st_mode):
            raise ValueError(f"{path} is not a regular file")
        if info.st_size > _MAX_FILE_BYTES:
            raise ValueError(f"{path} exceeds the {_MAX_FILE_BYTES}-byte cap")
        chunks = []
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
        return data, (info.st_dev, info.st_ino)
    finally:
        os.close(fd)


def _parse_face(token: str) -> int:
    if len(token) > 20 or not _FACE_TOKEN.match(token):
        raise ValueError("non-canonical face id in profile")
    value = int(token)
    if value > 2**64 - 1:
        raise ValueError("non-canonical face id in profile")
    return value


def _parse_float(token: str, name: str) -> float:
    try:
        value = float(token)
    except ValueError:
        raise ValueError(f"non-canonical numeric token for {name}") from None
    if not math.isfinite(value):
        raise ValueError("insufficient or non-finite wall-face data")
    # The producer prints a double with std::setprecision(17) in default
    # (%g-style) format; only that exact spelling of a finite double can
    # occur. This rejects spaces, quotes, underscores, signs the producer
    # never emits, short round-trip spellings, and underflowing tokens
    # such as 1e-999 that float() would silently flush to zero.
    if format(value, ".17g") != token:
        raise ValueError(f"non-canonical numeric token for {name}")
    return value


def _parse_rows(text: str, path: str) -> list[dict]:
    if not text.endswith("\n") or "\r" in text or "\x00" in text:
        raise ValueError(f"bad NACA wall-profile schema in {path}")
    lines = text[:-1].split("\n")
    if not lines or lines[0] != _HEADER:
        raise ValueError(f"bad NACA wall-profile schema in {path}")
    raw = lines[1:]
    if len(raw) > _MAX_ROWS:
        raise ValueError("too many wall-face samples")
    # The O-grid patch has 2*N+1 faces; an even count or a missing/extra
    # centreline row means the file is not that topology.
    if len(raw) < 8 or len(raw) % 2 == 0:
        raise ValueError("insufficient or non-finite wall-face data")
    rows = []
    seen_faces = set()
    seen_geometry = set()
    centrelines = 0
    for line in raw:
        tokens = line.split(",")
        if len(tokens) != len(COLUMNS):
            raise ValueError(f"bad NACA wall-profile schema in {path}")
        face = _parse_face(tokens[0])
        vals = {
            key: _parse_float(token, key)
            for key, token in zip(COLUMNS[1:], tokens[1:], strict=True)
        }
        if face in seen_faces:
            raise ValueError("duplicate face id")
        seen_faces.add(face)
        if not 0.0 <= vals["x_over_c"] <= 1.0:
            raise ValueError("invalid x/c coordinate")
        geometry = (vals["x_over_c"], vals["y_over_c"])
        if geometry in seen_geometry:
            raise ValueError("duplicated wall face geometry")
        seen_geometry.add(geometry)
        if vals["y_over_c"] == 0.0:
            centrelines += 1
        rows.append({"face": face, **vals})
    if centrelines != 1:
        raise ValueError("insufficient or non-finite wall-face data")
    return rows


def read_profile(path: Path) -> list[dict]:
    text_path = _checked_path(path)
    data, _identity = _read_bounded(text_path)
    try:
        text = data.decode("utf-8")
    except UnicodeDecodeError:
        raise ValueError(f"bad NACA wall-profile schema in {text_path}") from None
    return _parse_rows(text, text_path)


def _checked_rows(rows: object, name: str) -> list[dict]:
    if type(rows) not in (list, tuple) or not rows:
        raise ValueError(f"{name} grid must be a non-empty list of rows")
    checked = []
    seen_faces = set()
    for row in rows:
        if type(row) is not dict or set(row) != set(COLUMNS):
            raise ValueError(f"{name} row does not have exactly the profile columns")
        face = row["face"]
        if type(face) is not int or face < 0:
            raise ValueError("duplicate face id")
        if face in seen_faces:
            raise ValueError("duplicate face id")
        seen_faces.add(face)
        vals = {}
        for key in COLUMNS[1:]:
            value = row[key]
            if type(value) not in (int, float) or not math.isfinite(value):
                raise ValueError("insufficient or non-finite wall-face data")
            vals[key] = float(value)
        if not 0.0 <= vals["x_over_c"] <= 1.0:
            raise ValueError("invalid x/c coordinate")
        checked.append({"face": face, **vals})
    return checked


def _exact_sum(rows: list[dict], key: str) -> Fraction:
    return sum((Fraction(row[key]) for row in rows), Fraction(0))


def _exact_float(value: Fraction) -> float:
    try:
        result = float(value)
    except OverflowError:
        raise ValueError("non-finite integrated force") from None
    if not math.isfinite(result):
        raise ValueError("non-finite integrated force")
    return result


def audit(coarse: list[dict], fine: list[dict]) -> dict:
    coarse = _checked_rows(coarse, "coarse")
    fine = _checked_rows(fine, "fine")
    if len(fine) <= len(coarse):
        raise ValueError("fine grid must have more wall faces")
    regions = []
    for lo, hi in BINS:
        c = [r for r in coarse if lo <= r["x_over_c"] < hi]
        f = [r for r in fine if lo <= r["x_over_c"] < hi]
        if not c or not f:
            raise ValueError("missing pressure/drag data in a chordwise region")
        cdp_c = _exact_sum(c, "Cd_pressure_face")
        cdp_f = _exact_sum(f, "Cd_pressure_face")
        cdv_c = _exact_sum(c, "Cd_viscous_face")
        cdv_f = _exact_sum(f, "Cd_viscous_face")
        regions.append(
            {
                "x_over_c": [lo, hi],
                "coarse_faces": len(c),
                "fine_faces": len(f),
                "cd_pressure_coarse": _exact_float(cdp_c),
                "cd_pressure_fine": _exact_float(cdp_f),
                "cd_viscous_coarse": _exact_float(cdv_c),
                "cd_viscous_fine": _exact_float(cdv_f),
                "delta_cd_pressure": _exact_float(cdp_f - cdp_c),
                "delta_cd_viscous": _exact_float(cdv_f - cdv_c),
            }
        )
    cdp_coarse = _exact_sum(coarse, "Cd_pressure_face")
    cdp_fine = _exact_sum(fine, "Cd_pressure_face")
    cdv_coarse = _exact_sum(coarse, "Cd_viscous_face")
    cdv_fine = _exact_sum(fine, "Cd_viscous_face")
    return {
        "status": "TWO_GRID_DIAGNOSTIC_NOT_QUALIFIED",
        "physical_reference_validation": "NOT_PERFORMED",
        "gci": "NOT_PERFORMED_NEEDS_CONVERGED_N256",
        "coarse_wall_faces": len(coarse),
        "fine_wall_faces": len(fine),
        "cd_coarse": _exact_float(cdp_coarse + cdv_coarse),
        "cd_fine": _exact_float(cdp_fine + cdv_fine),
        "cd_pressure_delta": _exact_float(cdp_fine - cdp_coarse),
        "cd_viscous_delta": _exact_float(cdv_fine - cdv_coarse),
        "cd_total_delta": _exact_float(
            (cdp_fine + cdv_fine) - (cdp_coarse + cdv_coarse)
        ),
        "cp_max_coarse": max(r["Cp"] for r in coarse),
        "cp_max_fine": max(r["Cp"] for r in fine),
        "regions": regions,
    }


def _check_output_target(target: Path, protected: set) -> None:
    if target.is_symlink():
        raise ValueError(f"output must not be a symlink: {target}")
    if target.exists():
        info = target.stat()
        if not stat.S_ISREG(info.st_mode):
            raise ValueError(f"output is not a regular file: {target}")
        if (info.st_dev, info.st_ino) in protected:
            raise ValueError("output must not overwrite an input profile")
    if str(target.resolve()) in protected:
        raise ValueError("output must not overwrite an input profile")
    if not target.parent.is_dir():
        raise ValueError(f"output directory does not exist: {target.parent}")


def _atomic_write(target: Path, payload: bytes) -> None:
    fd, tmp_name = tempfile.mkstemp(
        dir=target.parent, prefix=target.name + ".", suffix=".partial"
    )
    try:
        os.fchmod(fd, 0o644)
        with os.fdopen(fd, "wb") as stream:
            stream.write(payload)
        os.replace(tmp_name, target)
    except BaseException:
        Path(tmp_name).unlink(missing_ok=True)
        raise


def main(argv=None) -> int:
    argv = list(sys.argv[1:] if argv is None else argv)
    if any(type(token) is not str for token in argv):
        print("error: arguments must be text", file=sys.stderr)
        return 2
    seen = []
    for token in argv:
        if token == "--":
            break
        if token.startswith("--"):
            seen.append(token.split("=", 1)[0])
    if len(seen) != len(set(seen)):
        print("error: duplicate option", file=sys.stderr)
        return 2
    parser = argparse.ArgumentParser(allow_abbrev=False)
    parser.add_argument("--coarse", type=Path, required=True)
    parser.add_argument("--fine", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    try:
        args = parser.parse_args(argv)
    except SystemExit as exc:
        return int(exc.code or 0)
    try:
        coarse_path = _checked_path(args.coarse)
        fine_path = _checked_path(args.fine)
        _checked_path(args.output)
        protected = {
            str(Path(coarse_path).resolve()),
            str(Path(fine_path).resolve()),
        }
        for input_path in (coarse_path, fine_path):
            try:
                info = os.stat(input_path)
            except OSError:
                continue
            protected.add((info.st_dev, info.st_ino))
        _check_output_target(args.output, protected)
        result = audit(read_profile(args.coarse), read_profile(args.fine))
        content = json.dumps(result, indent=2, allow_nan=False) + "\n"
        _check_output_target(args.output, protected)
        _atomic_write(args.output, content.encode("utf-8"))
    except (ValueError, OSError) as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 2
    print("NACA_GRID_PRESSURE_AUDIT: TWO_GRID_DIAGNOSTIC_NOT_QUALIFIED")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
