"""Independent BFS SST hotspot audit on an accepted VTU cell snapshot.

No inference of nonlinear convergence or experimental agreement is made here.
The SST production limiter is evaluated from the returned cell k, omega,
nu_t and strain-rate; this is a local diagnostic, not a FV budget certificate.
Static pressure is p* - 2*rho*k/3 for CFDX SST pressure conventions.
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
import xml.etree.ElementTree as ET
from pathlib import Path

SCHEMA = "CFDX-BFS-SST-HOTSPOTS/v17"
FIELDS = ("k", "omega", "nu_t", "sst_strain_rate", "p", "u_x", "u_y", "u_z")
# VTU snapshots are far larger than logs; 1 GiB still bounds the read/parse.
MAX_VTU_BYTES = 1 << 30
MAX_CELLS = 100_000_000
MAX_POINTS = 100_000_000
MAX_TOP_N = 1_000_000
_CELL_ARRAYS = ("connectivity", "offsets", "types", "faces", "faceoffsets")
_FLOAT_TOKEN = re.compile(r"[+-]?(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[eE][+-]?[0-9]+)?")
_UINT_TOKEN = re.compile(r"0|[1-9][0-9]*")


def _parse_float_token(token: str) -> float:
    if _FLOAT_TOKEN.fullmatch(token) is None:
        raise ValueError(f"invalid VTU float token: {token!r}")
    value = float(token)
    if not math.isfinite(value):
        raise ValueError("VTU contains nonfinite array value")
    mantissa = re.split(r"[eE]", token, maxsplit=1)[0]
    if value == 0.0 and any(c in "123456789" for c in mantissa):
        raise ValueError("VTU float token underflows to zero")
    return value


def _check_array(tag: ET.Element, expected_type: str, components: int) -> None:
    if len(tag):
        raise ValueError("VTU DataArray must not contain child elements")
    if tag.get("format") != "ascii":
        raise ValueError("Only uncompressed ASCII VTU arrays can be audited")
    declared_type = tag.get("type")
    if declared_type is not None and declared_type != expected_type:
        raise ValueError(f"VTU DataArray type must be {expected_type}")
    declared_components = tag.get("NumberOfComponents")
    if declared_components is not None and declared_components != str(components):
        raise ValueError("VTU DataArray NumberOfComponents mismatch")


def _float_values(tag: ET.Element, components: int = 1) -> list[float]:
    _check_array(tag, "Float64", components)
    if tag.text is None:
        raise ValueError("VTU contains empty array")
    return [_parse_float_token(s) for s in tag.text.split()]


def _uint_values(tag: ET.Element, expected_type: str = "UInt64") -> list[int]:
    _check_array(tag, expected_type, 1)
    if tag.text is None:
        raise ValueError("VTU contains empty array")
    values = []
    for token in tag.text.split():
        if _UINT_TOKEN.fullmatch(token) is None or len(token) > 20:
            raise ValueError(f"invalid VTU unsigned integer token: {token!r}")
        value = int(token)
        if value > 2**64 - 1:
            raise ValueError("VTU unsigned integer token out of range")
        values.append(value)
    return values


def _count(piece: ET.Element, name: str, maximum: int) -> int:
    raw = piece.get(name)
    if raw is None or _UINT_TOKEN.fullmatch(raw) is None or len(raw) > 12:
        raise ValueError(f"VTU Piece {name} missing or malformed")
    value = int(raw)
    if not 1 <= value <= maximum:
        raise ValueError(f"VTU Piece {name} out of range")
    return value


def _single_section(piece: ET.Element, name: str) -> ET.Element:
    sections = piece.findall(f"./{name}")
    if len(sections) != 1:
        raise ValueError(f"VTU Piece must contain exactly one {name}")
    return sections[0]


def _named_arrays(section: ET.Element, section_name: str) -> dict[str, ET.Element]:
    arrays: dict[str, ET.Element] = {}
    for item in section:
        if item.tag != "DataArray":
            raise ValueError(f"VTU {section_name} contains a non-DataArray element")
        name = item.get("Name", "")
        if not name or name in arrays:
            raise ValueError(f"VTU {section_name} has a duplicate/unnamed array")
        arrays[name] = item
    return arrays


def _read_root(path: Path) -> ET.Element:
    if not isinstance(path, Path):
        raise TypeError("VTU path must be a Path")
    info = path.lstat()
    if stat.S_ISLNK(info.st_mode) or not stat.S_ISREG(info.st_mode):
        raise ValueError("VTU input must be a regular file, not a symlink/device")
    if info.st_size > MAX_VTU_BYTES:
        raise ValueError("VTU input exceeds the size cap")
    with path.open("rb") as handle:
        raw = handle.read(MAX_VTU_BYTES + 1)
    if len(raw) > MAX_VTU_BYTES:
        raise ValueError("VTU input exceeds the size cap")
    try:
        text = raw.decode("utf-8", errors="strict")
    except UnicodeDecodeError as exc:
        raise ValueError("VTU input is not strict UTF-8") from exc
    lowered = text.lower()
    if "<!doctype" in lowered or "<!entity" in lowered:
        raise ValueError("VTU DOCTYPE/entity declarations are not accepted")
    try:
        return ET.fromstring(text)
    except ET.ParseError as exc:
        raise ValueError(f"VTU input is not well-formed XML: {exc}") from exc


def read_vtu(path: Path) -> tuple[dict[str, list[float]], list[list[float]]]:
    root = _read_root(path)
    if root.tag != "VTKFile" or root.get("type", "UnstructuredGrid") != (
        "UnstructuredGrid"
    ):
        raise ValueError("VTU root must be VTKFile type=UnstructuredGrid")
    grids = [child for child in root if child.tag == "UnstructuredGrid"]
    if len(root) != 1 or len(grids) != 1:
        raise ValueError("VTU must contain exactly one UnstructuredGrid")
    grid = grids[0]
    if any(child.tag not in ("FieldData", "Piece") for child in grid):
        raise ValueError("VTU UnstructuredGrid contains an unexpected element")
    pieces = grid.findall("./Piece")
    if len(pieces) != 1:
        raise ValueError("VTU must contain exactly one Piece")
    piece = pieces[0]
    if any(
        child.tag not in ("Points", "Cells", "CellData", "PointData") for child in piece
    ):
        raise ValueError("VTU Piece contains an unexpected element")
    n = _count(piece, "NumberOfCells", MAX_CELLS)
    n_points = _count(piece, "NumberOfPoints", MAX_POINTS)

    cell_data = _named_arrays(_single_section(piece, "CellData"), "CellData")
    fields: dict[str, list[float]] = {}
    for name, item in cell_data.items():
        values = _float_values(item)
        if len(values) != n:
            raise ValueError("VTU cell field length does not match NumberOfCells")
        fields[name] = values
    if any(name not in fields for name in FIELDS):
        raise ValueError("VTU is missing a required SST cell field")

    points_section = _single_section(piece, "Points")
    point_arrays = list(points_section)
    if len(point_arrays) != 1 or point_arrays[0].tag != "DataArray":
        raise ValueError("VTU Points must contain exactly one DataArray")
    points_flat = _float_values(point_arrays[0], components=3)
    if len(points_flat) != 3 * n_points:
        raise ValueError("VTU point coordinates do not match NumberOfPoints")
    points = [points_flat[j : j + 3] for j in range(0, len(points_flat), 3)]

    cell_arrays = _named_arrays(_single_section(piece, "Cells"), "Cells")
    if any(name not in _CELL_ARRAYS for name in cell_arrays):
        raise ValueError("VTU Cells contains an unknown array")
    if "connectivity" not in cell_arrays or "offsets" not in cell_arrays:
        raise ValueError("VTU cell topology missing")
    indices = _uint_values(cell_arrays["connectivity"])
    offsets = _uint_values(cell_arrays["offsets"])
    if len(offsets) != n:
        raise ValueError("VTU cell offsets malformed")
    if "types" in cell_arrays:
        types = _uint_values(cell_arrays["types"], expected_type="UInt8")
        if len(types) != n or any(value > 255 for value in types):
            raise ValueError("VTU cell types malformed")
    if ("faces" in cell_arrays) != ("faceoffsets" in cell_arrays):
        raise ValueError("VTU faces/faceoffsets must appear together")
    if "faces" in cell_arrays:
        faces = _uint_values(cell_arrays["faces"])
        face_offsets = _uint_values(cell_arrays["faceoffsets"])
        # Producer writes cumulative end offsets: n values, no leading zero.
        if (
            len(face_offsets) != n
            or face_offsets[0] == 0
            or any(b <= a for a, b in itertools.pairwise(face_offsets))
            or face_offsets[-1] != len(faces)
        ):
            raise ValueError("VTU face offsets malformed")

    centers: list[list[float]] = []
    prev = 0
    for end in offsets:
        if end <= prev + 1 or end > len(indices):
            raise ValueError("VTU invalid offsets (cells need >= 2 points)")
        ids = indices[prev:end]
        if len(set(ids)) != len(ids) or any(i >= n_points for i in ids):
            raise ValueError("VTU invalid/duplicate point index in cell")
        try:
            center = [math.fsum(points[i][d] for i in ids) / len(ids) for d in range(3)]
        except OverflowError as exc:
            raise ValueError("VTU centroid overflow") from exc
        if not all(math.isfinite(v) for v in center):
            raise ValueError("VTU centroid is nonfinite")
        centers.append(center)
        prev = end
    if prev != len(indices):
        raise ValueError("VTU connectivity not fully accounted for")
    return fields, centers


def audit(
    path: Path,
    rho: float,
    nu: float,
    u_ref: float,
    k_inlet: float,
    production_limiter: float = 10.0,
    beta_star: float = 0.09,
    top_n: int = 8,
) -> dict:
    references = (rho, nu, u_ref, k_inlet, production_limiter, beta_star)
    if (
        any(
            type(v) not in (int, float) or not math.isfinite(v) or v <= 0
            for v in references
        )
        or type(top_n) is not int
        or not 1 <= top_n <= MAX_TOP_N
    ):
        raise ValueError("invalid physical reference parameters")
    q_ref = 0.5 * rho * u_ref * u_ref
    if not math.isfinite(q_ref) or q_ref <= 0:
        raise ValueError("reference dynamic pressure overflow/underflow")
    fields, centers = read_vtu(path)
    n = len(fields["k"])
    pstar = fields["p"]
    k = fields["k"]
    omega = fields["omega"]
    nut = fields["nu_t"]
    strain = fields["sst_strain_rate"]
    if any(
        v < 0 or (v == 0 and math.copysign(1.0, v) < 0)
        for name in ("k", "nu_t", "sst_strain_rate")
        for v in fields[name]
    ) or any(v <= 0 for v in omega):
        raise ValueError("invalid turbulence field in snapshot")

    def sample(i: int) -> dict:
        try:
            Pk_unlimited = rho * nut[i] * strain[i] ** 2
            Pk_limit = production_limiter * beta_star * rho * k[i] * omega[i]
            Pk = min(Pk_unlimited, Pk_limit)
            Dk = rho * beta_star * k[i] * omega[i]
            p_static = pstar[i] - 2 * rho * k[i] / 3
            result = {
                "cell": i,
                "centroid_m": centers[i],
                "k_m2_s2": k[i],
                "omega_s_inv": omega[i],
                "nut_m2_s": nut[i],
                "strain_s_inv": strain[i],
                "Pk_unlimited_W_m3": Pk_unlimited,
                "Pk_limited_W_m3": Pk,
                "k_destruction_W_m3": Dk,
                "net_k_source_W_m3": Pk - Dk,
                "production_limit_active": Pk_unlimited > Pk_limit,
                "production_to_destruction": Pk / Dk if Dk > 0 else None,
                "nut_to_nu": nut[i] / nu,
                "k_to_inlet": k[i] / k_inlet,
                "k_based_intensity_over_inlet_speed": math.sqrt(2 * k[i] / 3) / u_ref,
                "p_star_Pa": pstar[i],
                "p_static_Pa": p_static,
                "Cp_star_minus_Cp_static": (pstar[i] - p_static) / q_ref,
                "speed_m_s": math.sqrt(
                    sum(fields[d][i] ** 2 for d in ("u_x", "u_y", "u_z"))
                ),
            }
        except OverflowError as exc:
            raise ValueError("overflow in SST hotspot diagnostic") from exc
        if any(isinstance(v, float) and not math.isfinite(v) for v in result.values()):
            raise ValueError("overflow in SST hotspot diagnostic")
        return result

    tracked: dict[int, list[str]] = {}
    for name in ("k", "nu_t", "omega", "sst_strain_rate"):
        for i in sorted(range(n), key=lambda i: fields[name][i], reverse=True)[:top_n]:
            tracked.setdefault(i, []).append(name)
    cells = [dict(sample(i), ranked_in=tracked[i]) for i in sorted(tracked)]
    return {
        "schema": SCHEMA,
        "source": path.name,
        "cells": n,
        "status": "DIAGNOSTIC_ONLY_NOT_QUALIFIED",
        "pressure_convention": "p_static=p_star-(2/3)*rho*k; Cp requires experimental reference pressure offset",
        "reference": {
            "density_kg_m3": rho,
            "nu_m2_s": nu,
            "inlet_speed_m_s": u_ref,
            "inlet_k_m2_s2": k_inlet,
            "sst_production_limiter": production_limiter,
            "beta_star": beta_star,
        },
        "hotspots": cells,
        "notice": "Production and destruction are local SST estimates; no face flux balances or convergence proven.",
    }


def _cli_float(token: str) -> float:
    try:
        return _parse_float_token(token)
    except ValueError as exc:
        raise argparse.ArgumentTypeError(str(exc)) from exc


def _cli_top(token: str) -> int:
    if _UINT_TOKEN.fullmatch(token) is None or len(token) > 12:
        raise argparse.ArgumentTypeError(f"invalid --top value: {token!r}")
    return int(token)


_OPTIONS = (
    "--vtu",
    "--output",
    "--rho",
    "--nu",
    "--u-ref",
    "--k-inlet",
    "--production-limiter",
    "--beta-star",
    "--top",
)


def _write_output(output: Path, vtu: Path, text: str) -> None:
    if output.is_symlink():
        raise ValueError("output must not be a symlink")
    if output.exists() and vtu.exists() and os.path.samefile(output, vtu):
        raise ValueError("output must not overwrite the input VTU")
    if output.resolve() == vtu.resolve():
        raise ValueError("output must not overwrite the input VTU")
    output.parent.mkdir(parents=True, exist_ok=True)
    if output.is_symlink():
        raise ValueError("output must not be a symlink")
    fd, temporary = tempfile.mkstemp(
        dir=output.parent, prefix=f".{output.name}.", suffix=".tmp"
    )
    try:
        with os.fdopen(fd, "w", encoding="utf-8") as handle:
            handle.write(text)
            handle.flush()
            os.fsync(handle.fileno())
        os.replace(temporary, output)
    except BaseException:
        try:
            os.unlink(temporary)
        except OSError:
            pass
        raise


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    parser.add_argument("--vtu", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--rho", type=_cli_float, default=1.0)
    parser.add_argument("--nu", type=_cli_float, default=1.56e-5)
    parser.add_argument("--u-ref", type=_cli_float, default=44.2)
    parser.add_argument("--k-inlet", type=_cli_float, default=0.00109)
    parser.add_argument("--production-limiter", type=_cli_float, default=10.0)
    parser.add_argument("--beta-star", type=_cli_float, default=0.09)
    parser.add_argument("--top", type=_cli_top, default=8)
    arguments = list(sys.argv[1:] if argv is None else argv)
    seen: set[str] = set()
    for token in arguments:
        name = token.split("=", 1)[0]
        if name in _OPTIONS:
            if name in seen:
                print(f"error: duplicate option {name}", file=sys.stderr)
                return 2
            seen.add(name)
    try:
        args = parser.parse_args(arguments)
    except SystemExit as exc:
        return exc.code if isinstance(exc.code, int) else 2
    try:
        if args.output.is_symlink() or (
            args.output.exists()
            and args.vtu.exists()
            and os.path.samefile(args.output, args.vtu)
        ):
            raise ValueError("output must not overwrite the input VTU or a symlink")
        summary = audit(
            args.vtu,
            args.rho,
            args.nu,
            args.u_ref,
            args.k_inlet,
            args.production_limiter,
            args.beta_star,
            args.top,
        )
        _write_output(args.output, args.vtu, json.dumps(summary, indent=2) + "\n")
    except (ValueError, OSError) as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 2
    print(
        json.dumps(
            {
                "status": summary["status"],
                "cells": summary["cells"],
                "hotspots": len(summary["hotspots"]),
            },
            indent=2,
        )
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
