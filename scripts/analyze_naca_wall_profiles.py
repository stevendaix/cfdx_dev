"""Check physical symmetry and force integration of zero-incidence NACA Cp/Cf.

This is a consistency gate, NOT an experimental aerodynamic reference.

Inputs are parsed strictly and fail-closed: only the producer form is
accepted. The producer (``test_naca0012_geometry.cpp``, gated by
``CFDX_NACA_FACE_PROFILES_CSV``) writes the exact header below, then one
row per airfoil face of the O-grid patch (``2*N+1`` faces, so exactly one
centreline face with ``y_over_c == 0`` between mirrored upper/lower
pairs), with plain decimal face ids and ``std::setprecision(17)``
default-format doubles. Unknown, duplicated or reordered columns, extra
or missing values, non-canonical numeric tokens, out-of-chord samples,
duplicated geometry, unpaired centreline rows and asymmetric per-face
force contributions are rejected, never credited. Force sums are
evaluated exactly (``Fraction``), so extreme-but-finite terms cannot
overflow into a spurious pass or non-standard JSON. The CSV is read once
as a bounded regular non-symlink file and the JSON output is written
atomically, never through a symlink or over the input.
"""

from __future__ import annotations

import argparse
import itertools
import json
import math
import os
import re
import stat
import sys
import tempfile
from fractions import Fraction
from pathlib import Path

FIELDS = (
    "face",
    "x_over_c",
    "y_over_c",
    "Cp",
    "Cf_tangent",
    "Cd_pressure_face",
    "Cd_viscous_face",
)

_HEADER = ",".join(FIELDS)
_MAX_FILE_BYTES = 16 * 1024**2
_MAX_ROWS = 1_000_000
_MAX_PATH_CHARS = 4096
# The inherited gate is 1e-5; a caller may tighten it or loosen it
# modestly for a coarse mesh, but not relax it into meaninglessness.
_MAX_SYMMETRY_TOLERANCE = 1e-2
# Face ids are std::size_t mesh indices printed in plain decimal.
_FACE_TOKEN = re.compile(r"(?:0|[1-9]\d*)\Z")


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
        raise ValueError("duplicated face or nonfinite profile")
    # The producer prints a double with std::setprecision(17) in default
    # (%g-style) format; only that exact spelling of a finite double can
    # occur. This rejects spaces, underscores, signs the producer never
    # emits, short round-trip spellings, and underflowing tokens such as
    # 1e-999 that float() would silently flush to zero.
    if format(value, ".17g") != token:
        raise ValueError(f"non-canonical numeric token for {name}")
    return value


def _checked_number(value: object, message: str) -> float:
    if type(value) not in (int, float) or not math.isfinite(value):
        raise ValueError(message)
    return float(value)


def _parse_rows(text: str) -> list[dict]:
    if not text.endswith("\n") or "\r" in text or "\x00" in text:
        raise ValueError("profile CSV is not in producer form")
    lines = text[:-1].split("\n")
    if not lines or lines[0] != _HEADER:
        raise ValueError("missing profile columns")
    raw = lines[1:]
    if len(raw) > _MAX_ROWS:
        raise ValueError("too many wall-face samples")
    if len(raw) < 32:
        raise ValueError("not enough wall-face samples")
    rows = []
    seen_faces = set()
    seen_geometry = set()
    for line in raw:
        tokens = line.split(",")
        if len(tokens) != len(FIELDS):
            raise ValueError("profile row does not have exactly the producer columns")
        face = _parse_face(tokens[0])
        vals = {
            key: _parse_float(token, key)
            for key, token in zip(FIELDS[1:], tokens[1:], strict=True)
        }
        if face in seen_faces:
            raise ValueError("duplicated face or nonfinite profile")
        seen_faces.add(face)
        if not 0.0 <= vals["x_over_c"] <= 1.0:
            raise ValueError("wall face x/c outside the chord")
        geometry = (vals["x_over_c"], vals["y_over_c"])
        if geometry in seen_geometry:
            raise ValueError("duplicated wall face geometry")
        seen_geometry.add(geometry)
        rows.append(vals)
    return rows


def _analyze_rows(
    rows: list[dict],
    expected_pressure: float | None,
    expected_viscous: float | None,
    symmetry_tolerance: float,
) -> dict:
    upper = sorted((r for r in rows if r["y_over_c"] > 0), key=lambda r: r["x_over_c"])
    lower = sorted((r for r in rows if r["y_over_c"] < 0), key=lambda r: r["x_over_c"])
    centreline = [r for r in rows if r["y_over_c"] == 0]
    # The O-grid producer emits 2*N+1 airfoil faces: mirrored pairs plus
    # exactly one centreline face. Zero or several y == 0 rows mean the
    # file is not that topology, and extra centreline rows would enter
    # the force sums with no symmetry counterpart.
    if len(centreline) != 1 or len(upper) != len(lower) or len(upper) < 12:
        raise ValueError("upper and lower surfaces are not paired")
    for side in (upper, lower):
        if any(b["x_over_c"] <= a["x_over_c"] for a, b in itertools.pairwise(side)):
            raise ValueError("wall face x/c does not pair")
    cp_err = 0.0
    cf_err = 0.0
    for a, b in zip(upper, lower, strict=True):
        if abs(a["x_over_c"] - b["x_over_c"]) > 1e-8:
            raise ValueError("wall face x/c does not pair")
        if abs(a["y_over_c"] + b["y_over_c"]) > 1e-8:
            raise ValueError("wall face y/c not symmetric")
        cp_err = max(cp_err, abs(a["Cp"] - b["Cp"]))
        cf_err = max(cf_err, abs(a["Cf_tangent"] - b["Cf_tangent"]))
        # At zero incidence the mirrored faces carry the same pressure and
        # viscous drag contributions; an asymmetric split would otherwise
        # hide inside a correct-looking total.
        if (
            abs(a["Cd_pressure_face"] - b["Cd_pressure_face"]) > symmetry_tolerance
            or abs(a["Cd_viscous_face"] - b["Cd_viscous_face"]) > symmetry_tolerance
        ):
            raise ValueError("Cd symmetry failed")
    if cp_err > symmetry_tolerance or cf_err > symmetry_tolerance:
        raise ValueError("Cp or Cf symmetry failed")
    # Exact sums: finite per-face terms can still overflow a float sum
    # into inf (and non-standard JSON); that is a rejection, not a pass.
    exact = {
        key: sum((Fraction(row[key]) for row in rows), Fraction(0))
        for key in ("Cd_pressure_face", "Cd_viscous_face")
    }
    totals = {}
    for key, total in exact.items():
        try:
            totals[key] = float(total)
        except OverflowError:
            raise ValueError("wall-integrated force is not finite") from None
        if not math.isfinite(totals[key]):
            raise ValueError("wall-integrated force is not finite")
    for key, expected in (
        ("Cd_pressure_face", expected_pressure),
        ("Cd_viscous_face", expected_viscous),
    ):
        if expected is None:
            continue
        computed = exact[key]
        wanted = Fraction(expected)
        tolerance = max(
            Fraction(2, 10**7) * max(abs(computed), abs(wanted)),
            Fraction(2, 10**9),
        )
        if abs(computed - wanted) > tolerance:
            raise ValueError("wall-integrated and reported force disagree")
    return {
        "status": "SYMMETRY_AND_FORCE_CONSISTENT",
        "physical_reference_validation": "NOT_PERFORMED",
        "faces": len(rows),
        "paired_faces_per_side": len(upper),
        "cp_max_pair_difference": cp_err,
        "cf_max_pair_difference": cf_err,
        "cd_pressure_face_integrated": totals["Cd_pressure_face"],
        "cd_viscous_face_integrated": totals["Cd_viscous_face"],
    }


def _checked_inputs(
    expected_pressure: object,
    expected_viscous: object,
    symmetry_tolerance: object,
) -> tuple[float | None, float | None, float]:
    tolerance = _checked_number(symmetry_tolerance, "invalid symmetry tolerance")
    if not 0 < tolerance <= _MAX_SYMMETRY_TOLERANCE:
        raise ValueError("invalid symmetry tolerance")
    checked = []
    for expected in (expected_pressure, expected_viscous):
        if expected is None:
            checked.append(None)
        else:
            checked.append(
                _checked_number(expected, "wall-integrated and reported force disagree")
            )
    return checked[0], checked[1], tolerance


def analyze(
    path: Path,
    expected_pressure: float | None = None,
    expected_viscous: float | None = None,
    symmetry_tolerance: float = 1e-5,
) -> dict:
    pressure, viscous, tolerance = _checked_inputs(
        expected_pressure, expected_viscous, symmetry_tolerance
    )
    data, _identity = _read_bounded(_checked_path(path))
    try:
        text = data.decode("utf-8")
    except UnicodeDecodeError:
        raise ValueError("profile CSV must be UTF-8") from None
    return _analyze_rows(_parse_rows(text), pressure, viscous, tolerance)


def _check_output_target(target: Path, protected: set) -> None:
    if target.is_symlink():
        raise ValueError(f"output must not be a symlink: {target}")
    if target.exists():
        info = target.stat()
        if not stat.S_ISREG(info.st_mode):
            raise ValueError(f"output is not a regular file: {target}")
        if (info.st_dev, info.st_ino) in protected:
            raise ValueError("output must not overwrite the profile CSV")
    if str(target.resolve()) in protected:
        raise ValueError("output must not overwrite the profile CSV")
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
    parser.add_argument("csv", type=Path)
    parser.add_argument("--cd-pressure", type=float)
    parser.add_argument("--cd-viscous", type=float)
    parser.add_argument("--output", type=Path)
    try:
        args = parser.parse_args(argv)
    except SystemExit as exc:
        return int(exc.code or 0)
    try:
        csv_path = _checked_path(args.csv)
        if args.output is not None:
            _checked_path(args.output)
        protected = {str(Path(csv_path).resolve())}
        try:
            info = os.stat(csv_path)
        except OSError:
            info = None
        if info is not None:
            protected.add((info.st_dev, info.st_ino))
        if args.output is not None:
            _check_output_target(args.output, protected)
        pressure, viscous, tolerance = _checked_inputs(
            args.cd_pressure, args.cd_viscous, 1e-5
        )
        data, identity = _read_bounded(csv_path)
        protected.add(identity)
        try:
            text = data.decode("utf-8")
        except UnicodeDecodeError:
            raise ValueError("profile CSV must be UTF-8") from None
        report = _analyze_rows(_parse_rows(text), pressure, viscous, tolerance)
        content = json.dumps(report, indent=2, allow_nan=False) + "\n"
        if args.output is not None:
            _check_output_target(args.output, protected)
            _atomic_write(args.output, content.encode("utf-8"))
    except (ValueError, OSError) as exc:
        print("NACA_WALL_PROFILE_CONTRACT: FAIL:", exc)
        return 1
    print(content, end="")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
