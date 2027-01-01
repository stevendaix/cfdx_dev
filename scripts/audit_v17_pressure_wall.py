#!/usr/bin/env python3
"""CFDX V17: independent Rhie-Chow/patch and SST-wall evidence parser.

Reports diagnostics ONLY. It never emits a physical convergence certificate.
A converged local pressure solve does not establish global conservation.

Inputs are parsed strictly and fail-closed: only the producer forms are
accepted (C++ ``std::scientific`` marker lines from
``steady_incompressible_solver.h``, including the extra ``worst_x``/
``worst_y``, ``capped_cells`` and ``yplus_viscous_proxy_faces`` fields,
or the plain-decimal fixture form). Duplicate keys, unknown fields,
non-canonical numeric tokens and forged invariants (patch qualification,
negative norms, ``cell_linf`` above ``cell_l1``, face fluxes whose
magnitude differs from the owner flux, overflowing patch sums) are
rejected, never credited. Closure sums are accumulated exactly, so
extreme-but-finite fluxes cannot overflow into a spurious pass. The log
is read once as a bounded regular non-symlink file and the JSON output
is written atomically, never through a symlink or over the log.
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

_MAX_FILE_BYTES = 512 * 1024**2
_MAX_MARKER_LINES = 1_000_000
_MAX_PATH_CHARS = 4096
_TOL = Fraction(1, 10**10)
# Canonical numeric tokens: C++ scientific (``2.0000000000000e-01``) or
# plain decimal fixtures (``0.2``). A leading ``+``, underscores, leading
# zeros, ``.5`` and nan/inf spellings are not producer output.
_FLOAT_TOKEN = re.compile(r"-?(?:0|[1-9]\d*)(?:\.\d+)?(?:[eE][+-]?\d+)?\Z")
_INT_TOKEN = re.compile(r"(?:0|[1-9]\d*)\Z")
_NAME_TOKEN = re.compile(r"[A-Za-z0-9_][A-Za-z0-9_.-]*\Z")

# Producer field order per marker; optional fields may be absent (older
# fixture form) but no other field, order or duplicate is accepted.
_FIELDS = {
    "V17_FLUX_AUDIT": (
        "iteration",
        "cell_l1",
        "cell_linf",
        "cell_worst",
        "worst_x",
        "worst_y",
        "worst_div",
        "boundary_signed",
        "boundary_abs",
        "cell_signed",
        "topology_error",
        "rhie_chow_identity_linf",
        "qualified",
    ),
    "V17_FLUX_PATCH": (
        "iteration",
        "name",
        "faces",
        "signed",
        "absolute",
        "qualified",
    ),
    "V17_FLUX_FACE": (
        "iteration",
        "cell",
        "face",
        "patch",
        "outward",
        "owner_flux",
        "qualified",
    ),
    "V17_PRESSURE_CORRECTION": (
        "iteration",
        "corrector",
        "alpha_p",
        "before_l1",
        "after_l1",
        "before_linf",
        "after_linf",
        "reduction_ratio",
        "pressure_linear_relative",
        "qualified",
    ),
    "V17_PSEUDO_MOMENTUM": (
        "iteration",
        "cfl",
        "mass_min",
        "mass_max",
        "capped_cells",
        "physical_momentum_rhs_relative",
        "continuity",
        "qualified",
    ),
    "SST_WALL_DISCRETE_AUDIT": (
        "iteration",
        "faces",
        "d_min",
        "d_max",
        "lateral_normal_max",
        "omega_face_min",
        "omega_face_max",
        "nasa_firstcell_min",
        "nasa_firstcell_max",
        "owner_to_nasa60_min",
        "owner_to_nasa60_max",
        "yplus_viscous_proxy_faces",
        "yplus_viscous_proxy_min",
        "yplus_viscous_proxy_max",
        "qualified",
    ),
}
_OPTIONAL = {"worst_x", "worst_y", "capped_cells", "yplus_viscous_proxy_faces"}
_QUALIFIED_MESSAGES = {
    "V17_FLUX_AUDIT": "flux audit must not claim qualification",
    "V17_FLUX_PATCH": "flux patch must not claim qualification",
    "V17_FLUX_FACE": "face flux diagnostic must not claim qualification",
    "V17_PRESSURE_CORRECTION": "pressure-correction diagnostic cannot qualify",
    "V17_PSEUDO_MOMENTUM": "pseudo momentum cannot be marked qualified",
    "SST_WALL_DISCRETE_AUDIT": "invalid/unqualified wall audit",
}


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


def _parse_float(token: str, label: str) -> float:
    if not _FLOAT_TOKEN.match(token):
        if token.lstrip("-+").lower() in ("nan", "inf", "infinity"):
            raise ValueError(f"nonfinite {label}: {token!r}")
        raise ValueError(f"invalid {label} token: {token!r}")
    value = float(token)
    if not math.isfinite(value):
        raise ValueError(f"nonfinite {label}: {token!r}")
    if value == 0.0 and any(char in "123456789" for char in token):
        raise ValueError(f"{label} token underflows to zero: {token!r}")
    return value


def _parse_int(token: str, label: str) -> int:
    if not _INT_TOKEN.match(token):
        raise ValueError(f"invalid {label} token: {token!r}")
    return int(token)


def _parse_line(marker: str, line: str) -> dict[str, str]:
    tokens = line.split(" ")
    if tokens[0] != marker or any(not token for token in tokens):
        raise ValueError(f"malformed {marker} line")
    fields: dict[str, str] = {}
    order: list[str] = []
    for token in tokens[1:]:
        key, sep, value = token.partition("=")
        if not sep or not key or not value or key in fields:
            raise ValueError(f"malformed or duplicate field in {marker} line")
        fields[key] = value
        order.append(key)
    expected = _FIELDS[marker]
    required = [key for key in expected if key not in _OPTIONAL]
    if any(key not in fields for key in required):
        raise ValueError(f"missing field in {marker} line")
    if [key for key in expected if key in fields] != order:
        raise ValueError(f"unknown or out-of-order field in {marker} line")
    if fields["qualified"] != "0":
        raise ValueError(_QUALIFIED_MESSAGES[marker])
    return fields


def _iteration(fields: dict[str, str]) -> int:
    idx = _parse_int(fields["iteration"], "iteration")
    if idx < 1:
        raise ValueError("iteration must be positive")
    return idx


def _close(actual: Fraction, expected: Fraction, scale: Fraction) -> bool:
    return abs(actual - expected) <= _TOL * max(Fraction(1), scale)


def audit_log(path: Path) -> dict:
    text_path = _checked_path(path)
    data, _identity = _read_bounded(text_path)
    try:
        text = data.decode("utf-8")
    except UnicodeDecodeError:
        raise ValueError("log must be UTF-8") from None
    results: dict[int, dict] = {}
    wall: list[dict] = []
    wall_iterations: set[int] = set()
    pseudo: list[dict] = []
    pseudo_iterations: set[int] = set()
    cell_faces: dict[int, list[dict]] = {}
    face_ids: dict[int, set[int]] = {}
    pressure: list[dict] = []
    pressure_keys: set[tuple[int, int]] = set()
    marker_lines = 0
    for line in text.splitlines():
        marker = next(
            (
                name
                for name in _FIELDS
                if line == name
                or (line.startswith(name) and not line[len(name)].isalnum())
            ),
            None,
        )
        if marker is None:
            continue
        marker_lines += 1
        if marker_lines > _MAX_MARKER_LINES:
            raise ValueError("too many V17 marker lines")
        d = _parse_line(marker, line)
        if marker == "V17_FLUX_AUDIT":
            idx = _iteration(d)
            if idx in results:
                raise ValueError("duplicate flux audit iteration")
            data_row = {
                k: _parse_float(d[k], k)
                for k in (
                    "cell_l1",
                    "cell_linf",
                    "worst_div",
                    "boundary_signed",
                    "boundary_abs",
                    "cell_signed",
                    "topology_error",
                    "rhie_chow_identity_linf",
                )
            }
            for k in ("worst_x", "worst_y"):
                if k in d:
                    data_row[k] = _parse_float(d[k], k)
            data_row["cell_worst"] = _parse_int(d["cell_worst"], "cell_worst")
            if (
                data_row["cell_l1"] < 0
                or data_row["cell_linf"] < 0
                or data_row["cell_linf"] > data_row["cell_l1"]
                or abs(data_row["worst_div"]) != data_row["cell_linf"]
                or data_row["boundary_abs"] < 0
                or data_row["rhie_chow_identity_linf"] < 0
                or Fraction(data_row["boundary_abs"])
                < abs(Fraction(data_row["boundary_signed"]))
                - _TOL * max(Fraction(1), Fraction(data_row["boundary_abs"]))
            ):
                raise ValueError("invalid flux audit norms")
            data_row["patches"] = {}
            results[idx] = data_row
        elif marker == "V17_FLUX_PATCH":
            idx = _iteration(d)
            if idx not in results:
                raise ValueError("flux patch without parent audit")
            name = d["name"]
            if not _NAME_TOKEN.match(name) or name in results[idx]["patches"]:
                raise ValueError("invalid or duplicate flux patch name")
            signed = _parse_float(d["signed"], "signed")
            absolute = _parse_float(d["absolute"], "absolute")
            faces = _parse_int(d["faces"], "faces")
            if (
                faces < 1
                or absolute < 0
                or Fraction(absolute)
                < abs(Fraction(signed)) - _TOL * max(Fraction(1), Fraction(absolute))
            ):
                raise ValueError("invalid patch flux data")
            results[idx]["patches"][name] = {
                "faces": faces,
                "signed": signed,
                "absolute": absolute,
            }
        elif marker == "V17_FLUX_FACE":
            idx = _iteration(d)
            cell = _parse_int(d["cell"], "cell")
            face = _parse_int(d["face"], "face")
            if idx not in results or cell != results[idx]["cell_worst"]:
                raise ValueError("flux worst-cell face not aligned with audit")
            if face in face_ids.setdefault(idx, set()):
                raise ValueError("duplicate flux face")
            face_ids[idx].add(face)
            if not _NAME_TOKEN.match(d["patch"]):
                raise ValueError("invalid flux face patch name")
            outward = _parse_float(d["outward"], "outward")
            owner_flux = _parse_float(d["owner_flux"], "owner_flux")
            if abs(outward) != abs(owner_flux):
                raise ValueError("face outward flux magnitude != owner flux")
            cell_faces.setdefault(idx, []).append(
                {
                    "face": face,
                    "outward": outward,
                    "owner_flux": owner_flux,
                    "patch": d["patch"],
                }
            )
        elif marker == "V17_PRESSURE_CORRECTION":
            idx = _iteration(d)
            corrector = _parse_int(d["corrector"], "corrector")
            if (idx, corrector) in pressure_keys:
                raise ValueError("duplicate pressure-correction audit")
            pressure_keys.add((idx, corrector))
            sample = {
                k: _parse_float(d[k], k)
                for k in (
                    "alpha_p",
                    "before_l1",
                    "after_l1",
                    "before_linf",
                    "after_linf",
                    "reduction_ratio",
                    "pressure_linear_relative",
                )
            }
            sample["iteration"] = idx
            sample["corrector"] = corrector
            if (
                sample["alpha_p"] <= 0
                or sample["before_l1"] < 0
                or sample["after_l1"] < 0
                or sample["before_linf"] < 0
                or sample["after_linf"] < 0
                or sample["before_linf"] > sample["before_l1"]
                or sample["after_linf"] > sample["after_l1"]
                or sample["reduction_ratio"] < 0
                or sample["pressure_linear_relative"] < 0
            ):
                raise ValueError("invalid pressure-correction audit")
            ratio = Fraction(sample["after_l1"]) / max(
                Fraction(sample["before_l1"]), Fraction(1e-300)
            )
            if not _close(Fraction(sample["reduction_ratio"]), ratio, ratio):
                raise ValueError("pressure-correction ratio mismatch")
            pressure.append(sample)
        elif marker == "V17_PSEUDO_MOMENTUM":
            idx = _iteration(d)
            if idx in pseudo_iterations:
                raise ValueError("duplicate pseudo momentum audit")
            pseudo_iterations.add(idx)
            sample = {
                k: _parse_float(d[k], k)
                for k in (
                    "cfl",
                    "mass_min",
                    "mass_max",
                    "physical_momentum_rhs_relative",
                    "continuity",
                )
            }
            sample["iteration"] = idx
            if "capped_cells" in d:
                sample["capped_cells"] = _parse_int(d["capped_cells"], "capped_cells")
            if (
                not 0 < sample["mass_min"] <= sample["mass_max"]
                or sample["cfl"] <= 0
                or sample["physical_momentum_rhs_relative"] < 0
                or sample["continuity"] < 0
            ):
                raise ValueError("invalid pseudo momentum coefficient")
            pseudo.append(sample)
        elif marker == "SST_WALL_DISCRETE_AUDIT":
            idx = _iteration(d)
            if idx in wall_iterations:
                raise ValueError("duplicate wall audit iteration")
            wall_iterations.add(idx)
            w = {
                k: _parse_float(d[k], k)
                for k in (
                    "d_min",
                    "d_max",
                    "lateral_normal_max",
                    "omega_face_min",
                    "omega_face_max",
                    "nasa_firstcell_min",
                    "nasa_firstcell_max",
                    "owner_to_nasa60_min",
                    "owner_to_nasa60_max",
                    "yplus_viscous_proxy_min",
                    "yplus_viscous_proxy_max",
                )
            }
            w["iteration"] = idx
            w["faces"] = _parse_int(d["faces"], "faces")
            proxy_faces = None
            if "yplus_viscous_proxy_faces" in d:
                proxy_faces = _parse_int(
                    d["yplus_viscous_proxy_faces"], "yplus_viscous_proxy_faces"
                )
                w["yplus_viscous_proxy_faces"] = proxy_faces
            sentinel = (
                w["yplus_viscous_proxy_min"] == -1.0
                and w["yplus_viscous_proxy_max"] == -1.0
            )
            if proxy_faces == 0 and not sentinel:
                raise ValueError("wall proxy faces=0 requires -1 sentinel values")
            if proxy_faces and sentinel:
                raise ValueError("wall proxy faces>0 with -1 sentinel values")
            pairs_ok = all(
                w[lo] <= w[hi]
                for lo, hi in (
                    ("d_min", "d_max"),
                    ("omega_face_min", "omega_face_max"),
                    ("nasa_firstcell_min", "nasa_firstcell_max"),
                    ("owner_to_nasa60_min", "owner_to_nasa60_max"),
                )
            )
            if (
                w["faces"] < 1
                or w["d_min"] <= 0
                or not pairs_ok
                or w["lateral_normal_max"] < 0
                or w["omega_face_min"] < 0
                or w["nasa_firstcell_min"] < 0
                or w["owner_to_nasa60_min"] < 0
                or (
                    not sentinel
                    and not 0
                    <= w["yplus_viscous_proxy_min"]
                    <= w["yplus_viscous_proxy_max"]
                )
            ):
                raise ValueError("invalid/unqualified wall audit")
            w["_proxy"] = not sentinel
            wall.append(w)
    if not results:
        raise ValueError("no V17_FLUX_AUDIT: enable v17_flux_patch_audit")
    for i, d in results.items():
        if not d["patches"]:
            raise ValueError(f"no patch audit in iteration {i}")
        signed = sum(
            (Fraction(p["signed"]) for p in d["patches"].values()), Fraction(0)
        )
        absolute = sum(
            (Fraction(p["absolute"]) for p in d["patches"].values()), Fraction(0)
        )
        if not _close(signed, Fraction(d["boundary_signed"]), absolute):
            raise ValueError(f"patch signed flux does not close in iteration {i}")
        if not _close(absolute, Fraction(d["boundary_abs"]), absolute):
            raise ValueError(f"patch absolute flux does not close in iteration {i}")
        if not _close(
            Fraction(d["cell_signed"])
            - Fraction(d["boundary_signed"])
            - Fraction(d["topology_error"]),
            Fraction(0),
            absolute,
        ):
            raise ValueError(f"cell/patch flux topology mismatch in iteration {i}")
        if not _close(Fraction(d["topology_error"]), Fraction(0), absolute):
            raise ValueError(f"flux topology failure in iteration {i}")
    for i, samples in cell_faces.items():
        summed = sum((Fraction(f["outward"]) for f in samples), Fraction(0))
        if not _close(summed, Fraction(results[i]["worst_div"]), abs(summed)):
            raise ValueError("worst cell face fluxes do not close")
        results[i]["worst_cell_faces"] = samples
    last = results[max(results)]
    proxy_maxima = [x["yplus_viscous_proxy_max"] for x in wall if x.pop("_proxy")]
    return {
        "status": "DIAGNOSTIC_ONLY_NOT_QUALIFIED",
        "final_iteration": max(results),
        "n_flux_audits": len(results),
        "final_flux": last,
        "max_abs_topology_error": max(
            abs(r["topology_error"]) for r in results.values()
        ),
        "max_rhie_chow_reconstruction_error": max(
            r["rhie_chow_identity_linf"] for r in results.values()
        ),
        "pseudo": pseudo,
        "pressure_corrections": pressure,
        "wall": {
            "audits": len(wall),
            "last": wall[-1] if wall else None,
            "max_yplus_velocity_proxy": max(proxy_maxima, default=None),
            "physical_yplus_qualified": False,
            "note": "velocity-based proxy is NOT wall-shear-derived yplus",
        },
    }


def _check_output_target(target: Path, protected: set) -> None:
    if target.is_symlink():
        raise ValueError(f"output must not be a symlink: {target}")
    if target.exists():
        info = target.stat()
        if not stat.S_ISREG(info.st_mode):
            raise ValueError(f"output is not a regular file: {target}")
        if (info.st_dev, info.st_ino) in protected:
            raise ValueError("output must not overwrite the log file")
    if str(target.resolve()) in protected:
        raise ValueError("output must not overwrite the log file")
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
    seen = [token.split("=", 1)[0] for token in argv if token.startswith("--")]
    if len(seen) != len(set(seen)):
        print("error: duplicate option", file=sys.stderr)
        return 2
    ap = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    ap.add_argument("--log", type=Path, required=True)
    ap.add_argument("--output", type=Path, required=True)
    try:
        args = ap.parse_args(argv)
    except SystemExit as exc:
        return int(exc.code or 0)
    try:
        _checked_path(args.log)
        _checked_path(args.output)
        protected = {str(args.log.resolve())}
        try:
            info = os.stat(args.log)
        except OSError:
            info = None
        if info is not None:
            protected.add((info.st_dev, info.st_ino))
        _check_output_target(args.output, protected)
        output = audit_log(args.log)
        content = json.dumps(output, indent=2, allow_nan=False) + "\n"
        _check_output_target(args.output, protected)
        _atomic_write(args.output, content.encode("utf-8"))
    except (ValueError, OSError) as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 2
    print(
        json.dumps(
            {k: v for k, v in output.items() if k not in ("pseudo",)},
            indent=2,
            allow_nan=False,
        )
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
