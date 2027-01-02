"""Independent NASA/TMR BFS observable comparisons; never infer validation from KSP success.

Reads *raw* Driver/Seegmiller experimental files from the TMR repository.
Expected: cf.exp.dat, cp.expnew.dat and profiles.exp.dat, copied without changes
from https://tmbwg.github.io/turbmodels/Backstep_validation/ .

The Tecplot ASCII form accepted here is the one the neighbouring
``bfs_comparison_plots_v76.py`` parser already enforces for the same raw
files: known header lines, ``zone`` declarations and data rows of exactly the
expected number of finite numbers (comma separators and ``D`` exponents
allowed). Anything else fails closed instead of being silently dropped, and
the reported SHA-256 covers the exact bytes that were parsed. The prediction
JSON has no producer in this repository, so its contract is the one this
module documents: exact fields, finite JSON numbers (never booleans or
numeric strings), strictly increasing sample coordinates and the documented
second-order wall-shear method label.

The result is DIAGNOSTIC_ONLY until a converged U,p,k,omega certificate,
three-grid GCI, faithful wall stresses and measured inlet Uref are proven.
Published profile data do not provide pointwise uncertainties: report errors,
never invent experimental uncertainty or an automatic physical PASS.
"""

from __future__ import annotations

import argparse
import bisect
import hashlib
import itertools
import json
import math
import os
import re
import stat
import sys
from pathlib import Path

SOURCE = "https://tmbwg.github.io/turbmodels/Backstep_validation/"
STATIONS = (-4.0, 1.0, 4.0, 6.0, 10.0)
NASA_FILES = ("cf.exp.dat", "cp.expnew.dat", "profiles.exp.dat")
CP_WALLS = ("bottom wall", "top wall")
CF_METHOD = "independent_second_order_wall_shear"

MAX_FILE_BYTES = 64 * 1024 * 1024
MAX_ROWS = 1_000_000
MAX_ZONES = 1024
MAX_PATH_CHARS = 4096

_FLOAT_RE = re.compile(r"[+-]?(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[eEdD][+-]?[0-9]+)?\Z")
_ZONE_TITLE_RE = re.compile(r'\bt\s*=\s*"([^"]*)"', re.IGNORECASE)
_STATION_RE = re.compile(
    r"x/H\s*=\s*(-?[0-9]+(?:\.[0-9]+)?)(?![0-9A-Za-z.])", re.IGNORECASE
)
_HEADER_RE = re.compile(r"[A-Za-z][A-Za-z0-9_]*\s*=")


class ComparisonError(ValueError):
    pass


def _clean_path(value: object, label: str) -> Path:
    if isinstance(value, Path):
        value = str(value)
    if type(value) is not str or not value or len(value) > MAX_PATH_CHARS:
        raise ComparisonError(f"{label}: invalid path")
    if any(ord(char) < 32 or ord(char) == 127 for char in value):
        raise ComparisonError(f"{label}: invalid path")
    return Path(value)


def _read_bytes(path: Path, label: str) -> bytes:
    """Read one bounded regular non-symlink file; never block on a FIFO."""
    try:
        descriptor = os.open(
            path, os.O_RDONLY | os.O_NOFOLLOW | getattr(os, "O_NONBLOCK", 0)
        )
    except OSError as exc:
        raise ComparisonError(
            f"{label} is missing, unreadable or a symlink: {path}"
        ) from exc
    chunks = []
    total = 0
    try:
        info = os.fstat(descriptor)
        if not stat.S_ISREG(info.st_mode):
            raise ComparisonError(f"{label} must be a regular file: {path}")
        if info.st_size > MAX_FILE_BYTES:
            raise ComparisonError(
                f"{label} exceeds the {MAX_FILE_BYTES}-byte size bound: {path}"
            )
        while True:
            chunk = os.read(descriptor, min(1024 * 1024, MAX_FILE_BYTES + 1 - total))
            if not chunk:
                break
            total += len(chunk)
            if total > MAX_FILE_BYTES:
                raise ComparisonError(f"{label} exceeds the size bound: {path}")
            chunks.append(chunk)
    finally:
        os.close(descriptor)
    return b"".join(chunks)


def _decode(data: bytes, label: str) -> str:
    try:
        text = data.decode("utf-8-sig")
    except UnicodeDecodeError as exc:
        raise ComparisonError(f"{label} is not UTF-8 text") from exc
    if any(
        (ord(char) < 32 and char not in "\t\r\n") or ord(char) == 127 for char in text
    ):
        raise ComparisonError(f"{label} contains control characters")
    return text


def _float_token(token: str, label: str) -> float:
    if len(token) > 64 or _FLOAT_RE.fullmatch(token) is None:
        raise ComparisonError(f"malformed {label} data row")
    value = float(token.replace("D", "E").replace("d", "E"))
    if not math.isfinite(value):
        raise ComparisonError(f"nonfinite {label} data row")
    mantissa = re.split(r"[eEdD]", token, maxsplit=1)[0]
    if value == 0.0 and any(char in "123456789" for char in mantissa):
        raise ComparisonError(f"underflowing {label} data row")
    return value + 0.0


def _parse_tecplot(
    data: bytes, label: str, columns: int
) -> list[tuple[str | None, list[list[float]]]]:
    """Parse Tecplot zones strictly; a malformed row is an error, not a skip."""
    zones: list[tuple[str | None, list[list[float]]]] = []
    current: list[list[float]] | None = None
    total_rows = 0
    for line in _decode(data, label).splitlines():
        stripped = line.strip()
        if not stripped or stripped.startswith("#"):
            continue
        lower = stripped.lower()
        if lower.startswith("zone") and (len(lower) == 4 or lower[4] in " \t,="):
            titles = _ZONE_TITLE_RE.findall(stripped)
            title_keys = len(re.findall(r"\bt\s*=", stripped, re.IGNORECASE))
            if (
                len(titles) > 1
                or title_keys != len(titles)
                or ('"' in stripped and not titles)
            ):
                raise ComparisonError(f"malformed {label} zone declaration")
            if len(zones) >= MAX_ZONES:
                raise ComparisonError(f"{label} has too many zones")
            current = []
            zones.append((titles[0] if titles else None, current))
            continue
        if (
            re.match(r"(?:variables|title|text)\b", lower)
            or _HEADER_RE.match(stripped)
            or stripped.startswith('"')
        ):
            continue
        tokens = stripped.replace(",", " ").split()
        if len(tokens) != columns:
            raise ComparisonError(
                f"malformed {label} data row (expected {columns} columns)"
            )
        values = [_float_token(token, label) for token in tokens]
        if current is None:
            current = []
            zones.append((None, current))
        total_rows += 1
        if total_rows > MAX_ROWS:
            raise ComparisonError(f"{label} exceeds the row bound")
        current.append(values)
    if not zones or any(not rows for _, rows in zones):
        raise ComparisonError(f"{label} contains an empty or missing zone")
    return zones


def _strictly_increasing(values: list[float]) -> bool:
    return all(b > a for a, b in itertools.pairwise(values))


def _parse_cf(data: bytes) -> list[dict]:
    zones = _parse_tecplot(data, "NASA Cf", 3)
    if len(zones) != 1:
        raise ComparisonError("NASA Cf file must contain exactly one zone")
    rows = []
    for x, cf, uncertainty in zones[0][1]:
        if uncertainty <= 0:
            raise ComparisonError("invalid NASA Cf uncertainty")
        rows.append({"x_h": x, "cf": cf, "sigma": uncertainty})
    if len(rows) < 10 or not _strictly_increasing([row["x_h"] for row in rows]):
        raise ComparisonError("NASA Cf file truncated or nonmonotone")
    return rows


def read_nasa_cf(path: Path) -> list[dict]:
    return _parse_cf(_read_bytes(_clean_path(path, "NASA Cf file"), "NASA Cf file"))


def _parse_cp(data: bytes) -> dict:
    groups: dict[str, list[dict]] = {}
    for title, zone_rows in _parse_tecplot(data, "NASA Cp", 3):
        wall = title.strip().lower() if title is not None else None
        if wall not in CP_WALLS:
            raise ComparisonError("unknown NASA Cp wall patch")
        if wall in groups:
            raise ComparisonError(f"duplicate NASA Cp zone {wall!r}")
        groups[wall] = [
            {"x_h": x, "cp_shifted": shifted, "cp_original": original}
            for x, shifted, original in zone_rows
        ]
    if set(groups) != set(CP_WALLS) or any(len(rows) < 5 for rows in groups.values()):
        raise ComparisonError("NASA Cp file incomplete")
    for wall, rows in groups.items():
        if not _strictly_increasing([row["x_h"] for row in rows]):
            raise ComparisonError(f"NASA Cp x/H is not strictly increasing: {wall}")
    return {wall: groups[wall] for wall in CP_WALLS}


def read_nasa_cp(path: Path) -> dict:
    return _parse_cp(_read_bytes(_clean_path(path, "NASA Cp file"), "NASA Cp file"))


def _parse_profiles(data: bytes) -> dict[float, list[dict]]:
    groups: dict[float, list[dict]] = {}
    for title, zone_rows in _parse_tecplot(data, "NASA profiles", 11):
        matches = _STATION_RE.findall(title) if title is not None else []
        if len(matches) != 1:
            raise ComparisonError("NASA profile zone has no unique x/H station")
        station = float(matches[0])
        if station in groups:
            raise ComparisonError("duplicate NASA profile station")
        rows = []
        for _, y, u, v, uu, vv, uv, *_ in zone_rows:
            if uu < 0 or vv < 0:
                raise ComparisonError(
                    "NASA profile normal Reynolds stresses must be nonnegative"
                )
            rows.append(
                {
                    "y_h": y,
                    "u_ref": u,
                    "v_ref": v,
                    "uu_ref2": uu / 1000.0,
                    "vv_ref2": vv / 1000.0,
                    "uv_ref2": uv / 1000.0,
                }
            )
        if not _strictly_increasing([row["y_h"] for row in rows]):
            raise ComparisonError(
                f"NASA profile y/H is not strictly increasing at x/H={station:g}"
            )
        groups[station] = rows
    if any(x not in groups or len(groups[x]) < 4 for x in STATIONS):
        raise ComparisonError("NASA profile stations absent or truncated")
    return groups


def read_nasa_profiles(path: Path) -> dict[float, list[dict]]:
    return _parse_profiles(
        _read_bytes(_clean_path(path, "NASA profiles file"), "NASA profiles file")
    )


def _number(value: object, label: str) -> float:
    if type(value) not in (int, float):
        raise ComparisonError(f"{label} must be a finite number")
    try:
        number = float(value)
    except OverflowError as exc:
        raise ComparisonError(f"{label} must be a finite number") from exc
    if not math.isfinite(number):
        raise ComparisonError(f"{label} must be a finite number")
    return number + 0.0


def _series(
    rows: object,
    coordinate: str,
    fields: tuple[str, ...],
    label: str,
    *,
    min_rows: int,
) -> list[dict[str, float]]:
    """Validate one exact sample series; coordinates must already increase."""
    if type(rows) is not list or not min_rows <= len(rows) <= MAX_ROWS:
        raise ComparisonError(f"{label} must be a list of at least {min_rows} samples")
    expected = {coordinate, *fields}
    series = []
    for row in rows:
        if type(row) is not dict or set(row) != expected:
            raise ComparisonError(
                f"{label} samples must carry exactly {sorted(expected)}"
            )
        series.append(
            {name: _number(row[name], f"{label} {name}") for name in expected}
        )
    if not _strictly_increasing([row[coordinate] for row in series]):
        raise ComparisonError(f"{label} {coordinate} is not strictly increasing")
    return series


def _interpolate(
    series: list[dict[str, float]], coordinate: str, value: str, at: float
) -> float:
    coords = [row[coordinate] for row in series]
    if not coords[0] <= at <= coords[-1]:
        raise ComparisonError("computed domain does not cover experimental station")
    index = bisect.bisect_right(coords, at) - 1
    if index >= len(series) - 1:
        return series[-1][value]
    a, b = series[index], series[index + 1]
    alpha = (at - a[coordinate]) / (b[coordinate] - a[coordinate])
    result = (1 - alpha) * a[value] + alpha * b[value]
    if not math.isfinite(result):
        raise ComparisonError("interpolation produced a nonfinite value")
    return result


def _finite(value: float, label: str) -> float:
    if not math.isfinite(value):
        raise ComparisonError(f"{label} is nonfinite for the supplied magnitudes")
    return value


def compare_cf(nasa: list[dict], predicted: list[dict]) -> dict:
    reference = _series(nasa, "x_h", ("cf", "sigma"), "NASA Cf", min_rows=1)
    if any(row["sigma"] <= 0 for row in reference):
        raise ComparisonError("invalid NASA Cf uncertainty")
    model = _series(predicted, "x_h", ("cf",), "predicted Cf", min_rows=2)
    z = []
    differences = []
    for datum in reference:
        delta = _finite(
            _interpolate(model, "x_h", "cf", datum["x_h"]) - datum["cf"],
            "Cf difference",
        )
        differences.append(delta)
        z.append(_finite(abs(delta) / datum["sigma"], "Cf sigma ratio"))
    return {
        "n": len(reference),
        "max_abs_experimental_sigma": max(z),
        "rms_experimental_sigma": _finite(
            math.hypot(*z) / math.sqrt(len(z)), "Cf rms sigma"
        ),
        "max_absolute_error": max(abs(v) for v in differences),
        "all_points_within_3_sigma": all(v <= 3 for v in z),
        "qualified": False,
    }


def compare_cp(nasa: dict, predicted: dict, convention: str) -> dict:
    # NASA publishes two Cp origins. A good-looking curve with the wrong
    # reference pressure is NOT an experimental agreement certificate.
    if convention not in ("original", "shifted"):
        raise ComparisonError(
            "Cp convention must identify original or shifted NASA pressure origin"
        )
    if type(nasa) is not dict or set(nasa) != set(CP_WALLS):
        raise ComparisonError("NASA Cp must contain exactly bottom wall and top wall")
    if type(predicted) is not dict or set(predicted) != set(CP_WALLS):
        raise ComparisonError(
            "predicted Cp must contain exactly bottom wall and top wall patches"
        )
    field = "cp_" + convention
    comparison = {}
    for wall in CP_WALLS:
        reference = _series(
            nasa[wall],
            "x_h",
            ("cp_shifted", "cp_original"),
            f"NASA Cp {wall}",
            min_rows=1,
        )
        model = _series(
            predicted[wall], "x_h", ("cp",), f"predicted Cp {wall}", min_rows=2
        )
        differences = [
            _finite(
                _interpolate(model, "x_h", "cp", point["x_h"]) - point[field],
                "Cp difference",
            )
            for point in reference
        ]
        comparison[wall] = {
            "n": len(reference),
            "max_abs_error": max(abs(delta) for delta in differences),
            "rms_error": _finite(
                math.hypot(*differences) / math.sqrt(len(differences)),
                "Cp rms error",
            ),
        }
    return {
        "pressure_origin": convention,
        "walls": comparison,
        "reference_pressures_may_not_be_swapped": True,
        "qualified": False,
    }


def compare_reattachment(predictions: dict) -> dict:
    if type(predictions) is not dict:
        raise ComparisonError("reattachment prediction must be an object")
    value = _number(predictions.get("reattachment_x_h"), "reattachment x/H")
    if predictions.get("reattachment_method") != "wall_shear_zero_crossing":
        raise ComparisonError(
            "reattachment must come from certified wall shear sign transition"
        )
    delta = value - 6.26
    return {
        "experimental_x_h": 6.26,
        "experimental_sigma": 0.10,
        "computed_x_h": value,
        "delta_x_h": delta,
        "within_experimental_band": abs(delta) <= 0.10,
        "qualified": False,
    }


def compare_profiles(nasa: dict[float, list[dict]], predicted: dict) -> dict:
    if type(nasa) is not dict or any(
        type(station) not in (int, float) or isinstance(station, bool)
        for station in nasa
    ):
        raise ComparisonError("NASA profiles must be keyed by x/H station")
    if type(predicted) is not dict or set(predicted) != {
        f"{station:g}" for station in STATIONS
    }:
        raise ComparisonError(
            "missing modeled profile: predicted profiles must carry exactly "
            "the NASA stations " + ", ".join(f"{station:g}" for station in STATIONS)
        )
    reference = {}
    for station, rows in nasa.items():
        series = _series(
            rows,
            "y_h",
            ("u_ref", "v_ref", "uu_ref2", "vv_ref2", "uv_ref2"),
            f"NASA profile x/H={station:g}",
            min_rows=1,
        )
        if any(row["uu_ref2"] < 0 or row["vv_ref2"] < 0 for row in series):
            raise ComparisonError(
                "NASA profile normal Reynolds stresses must be nonnegative"
            )
        reference[_number(station, "NASA profile station")] = series
    if any(station not in reference for station in STATIONS):
        raise ComparisonError("NASA profile stations absent or truncated")
    report = {}
    for station in STATIONS:
        key = f"{station:g}"
        model = _series(
            predicted[key],
            "y_h",
            ("u_ref", "v_ref", "uv_ref2"),
            f"modeled profile at x/H={key}",
            min_rows=2,
        )
        fields = {}
        for field in ("u_ref", "v_ref", "uv_ref2"):
            defects = [
                _finite(
                    _interpolate(model, "y_h", field, ref["y_h"]) - ref[field],
                    "profile difference",
                )
                for ref in reference[station]
            ]
            fields[field] = {
                "max_abs_error": max(abs(x) for x in defects),
                "rms_error": _finite(
                    math.hypot(*defects) / math.sqrt(len(defects)),
                    "profile rms error",
                ),
            }
        report[key] = fields
    return {
        "profiles": report,
        "pointwise_uncertainties_supplied": False,
        "automatic_profile_physical_pass": False,
    }


def audit_data(nasa_dir: Path, predictions: dict | None) -> dict:
    root = _clean_path(nasa_dir, "NASA directory")
    try:
        info = root.lstat()
    except OSError as exc:
        raise ComparisonError(f"NASA directory is missing: {root}") from exc
    if stat.S_ISLNK(info.st_mode) or not stat.S_ISDIR(info.st_mode):
        raise ComparisonError(f"NASA directory must be a real directory: {root}")
    if not all(os.path.lexists(root / name) for name in NASA_FILES):
        raise ComparisonError("NASA Cf/Cp/velocity-Reynolds raw files are all required")
    payloads = {
        name: _read_bytes(root / name, f"NASA file {name}") for name in NASA_FILES
    }
    cf = _parse_cf(payloads["cf.exp.dat"])
    cp = _parse_cp(payloads["cp.expnew.dat"])
    profiles = _parse_profiles(payloads["profiles.exp.dat"])
    output = {
        "schema": "CFDX-BFS-NASA-RAW/v16",
        "reference_root": SOURCE,
        "raw_sha256": {
            name: hashlib.sha256(payloads[name]).hexdigest() for name in NASA_FILES
        },
        "reattachment_exp_x_h": 6.26,
        "reattachment_exp_sigma": 0.10,
        "experimental_cf_points": len(cf),
        "experimental_cp_points": {k: len(v) for k, v in cp.items()},
        "experimental_profiles": {f"{k:g}": len(v) for k, v in profiles.items()},
        "physical_validation": "NOT_QUALIFIED",
    }
    if predictions is None:
        output["reason"] = "NO_CONVERGED_CFDX_RESULT_SUPPLIED"
        return output
    if (
        type(predictions) is not dict
        or any(type(key) is not str for key in predictions)
        or any(k not in predictions for k in ("cf", "cp", "profiles"))
    ):
        raise ComparisonError(
            "predicted Cf, Cp, velocity and Reynolds stress fields mandatory"
        )
    if predictions.get("cf_method") != CF_METHOD:
        raise ComparisonError(
            "first-order or undocumented wall shear cannot validate Cf; "
            f"cf_method must be {CF_METHOD!r}"
        )
    output["reattachment_diagnostic"] = compare_reattachment(predictions)
    output["cp_diagnostic"] = compare_cp(
        cp, predictions["cp"], predictions.get("cp_convention")
    )
    output["cf_diagnostic"] = compare_cf(cf, predictions["cf"])
    output["profile_diagnostic"] = compare_profiles(profiles, predictions["profiles"])
    # Even a coincidentally correct Cf cannot substitute 3-grid convergence,
    # provenance of reference velocity/Cp offset and independent nonlinear proof.
    output["reason"] = (
        "NASA_PROFILE_UNCERTAINTY_AND_THREE_GRID_CERTIFICATE_STILL_REQUIRED"
    )
    return output


def _load_prediction(path: Path) -> dict:
    payload = _read_bytes(path, "prediction JSON")
    if payload.startswith(b"\xef\xbb\xbf"):
        raise ComparisonError("prediction JSON must not carry a byte-order mark")
    text = _decode(payload, "prediction JSON")

    def object_pairs(pairs):
        result = {}
        for key, value in pairs:
            if key in result:
                raise ComparisonError(f"duplicate prediction JSON key {key!r}")
            result[key] = value
        return result

    def parse_float(token):
        value = float(token)
        mantissa = re.split(r"[eE]", token, maxsplit=1)[0]
        if not math.isfinite(value) or (
            value == 0.0 and any(char in "123456789" for char in mantissa)
        ):
            raise ComparisonError("prediction JSON numbers must be finite")
        return value

    def parse_constant(token):
        raise ComparisonError(f"prediction JSON constant {token} is not allowed")

    try:
        prediction = json.loads(
            text,
            object_pairs_hook=object_pairs,
            parse_float=parse_float,
            parse_constant=parse_constant,
        )
    except json.JSONDecodeError as exc:
        raise ComparisonError(f"prediction JSON is malformed: {exc}") from exc
    if type(prediction) is not dict:
        raise ComparisonError("prediction JSON must be an object, not null or a list")
    return prediction


def _check_output(path: Path, inputs: list[Path]) -> None:
    if os.path.abspath(path) in {os.path.abspath(item) for item in inputs}:
        raise ComparisonError("output must not overwrite an input file")
    ancestor = path.parent
    while True:
        try:
            info = ancestor.lstat()
        except FileNotFoundError:
            if ancestor.parent == ancestor:
                break
            ancestor = ancestor.parent
            continue
        except OSError as exc:
            raise ComparisonError("output ancestor is not accessible") from exc
        if stat.S_ISLNK(info.st_mode) or not stat.S_ISDIR(info.st_mode):
            raise ComparisonError("output ancestors must be real directories")
        break
    if os.path.lexists(path):
        info = path.lstat()
        if stat.S_ISLNK(info.st_mode) or not stat.S_ISREG(info.st_mode):
            raise ComparisonError("output must be a regular file, not a link")
        for item in inputs:
            try:
                other = item.lstat()
            except OSError:
                continue
            if (info.st_dev, info.st_ino) == (other.st_dev, other.st_ino):
                raise ComparisonError("output must not overwrite an input file")


def _write_output(path: Path, inputs: list[Path], report: dict) -> None:
    _check_output(path, inputs)
    path.parent.mkdir(parents=True, exist_ok=True)
    _check_output(path, inputs)
    payload = json.dumps(report, indent=2, allow_nan=False) + "\n"
    temporary = path.parent / f".{path.name}.tmp-{os.getpid()}"
    descriptor = os.open(
        temporary, os.O_WRONLY | os.O_CREAT | os.O_EXCL | os.O_NOFOLLOW, 0o644
    )
    try:
        with os.fdopen(descriptor, "w", encoding="utf-8") as stream:
            stream.write(payload)
            stream.flush()
            os.fsync(stream.fileno())
        _check_output(path, inputs)
        os.replace(temporary, path)
    except BaseException:
        try:
            temporary.unlink()
        except OSError:
            pass
        raise


def main(argv=None) -> int:
    if argv is not None and (
        type(argv) not in (list, tuple) or not all(type(item) is str for item in argv)
    ):
        print("qualify_bfs_nasa_fields_v16: invalid argument list", file=sys.stderr)
        return 2
    tokens = list(sys.argv[1:] if argv is None else argv)
    seen = set()
    for token in tokens:
        name = token.split("=", 1)[0]
        if name.startswith("--"):
            if name in seen:
                print(
                    f"qualify_bfs_nasa_fields_v16: duplicate option {name}",
                    file=sys.stderr,
                )
                return 2
            seen.add(name)
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    parser.add_argument("--nasa-dir", required=True)
    parser.add_argument("--prediction-json")
    parser.add_argument("--output", required=True)
    args = parser.parse_args(tokens)
    try:
        nasa_dir = _clean_path(args.nasa_dir, "NASA directory")
        output_path = _clean_path(args.output, "output")
        prediction_path = (
            _clean_path(args.prediction_json, "prediction JSON")
            if args.prediction_json
            else None
        )
    except ComparisonError as exc:
        print(f"qualify_bfs_nasa_fields_v16: {exc}", file=sys.stderr)
        return 2
    inputs = [nasa_dir / name for name in NASA_FILES]
    if prediction_path is not None:
        inputs.append(prediction_path)
    try:
        _check_output(output_path, inputs)
    except (ComparisonError, OSError) as exc:
        print(f"qualify_bfs_nasa_fields_v16: {exc}", file=sys.stderr)
        return 2
    try:
        prediction = (
            _load_prediction(prediction_path) if prediction_path is not None else None
        )
        report = audit_data(nasa_dir, prediction)
    except (
        ComparisonError,
        OSError,
        ValueError,
        TypeError,
        KeyError,
        IndexError,
        OverflowError,
        ZeroDivisionError,
    ) as exc:
        report = {
            "schema": "CFDX-BFS-NASA-RAW/v16",
            "physical_validation": "NOT_QUALIFIED",
            "reason": str(exc),
        }
    try:
        _write_output(output_path, inputs, report)
    except (ComparisonError, OSError, ValueError) as exc:
        print(f"qualify_bfs_nasa_fields_v16: {exc}", file=sys.stderr)
        return 2
    return 3  # no full physical certificate is implemented or fabricated


if __name__ == "__main__":
    raise SystemExit(main())
