"""Audit CFDX BFS VTK cell fields without promoting an unconverged state.

This is a diagnostic of dimensional extrema and turbulence magnification, not
an experimental validation or a nonlinear residual certificate. Only the
ASCII VTU form emitted by ``src/cfdx/io/vtu/vtu_writer.cpp`` is accepted:
one UnstructuredGrid piece with Points, polyhedron Cells (connectivity,
offsets, types, faces, faceoffsets), CellData and optional FieldData /
PointData. The whole topology is rechecked so the audited fields provably
belong to the cells they claim to describe; no interpolation or fabricated
wall shear is used. Anything else fails closed instead of being partially
read, and the reported hash covers the exact bytes that were parsed.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
import re
import stat
import sys
import xml.etree.ElementTree as ET
from pathlib import Path

REQUIRED = ("k", "omega", "nu_t", "u_x", "u_y", "u_z", "p", "wall_distance")
_NONNEGATIVE = frozenset({"k", "nu_t", "omega", "wall_distance"})
_POSITIVE = frozenset({"omega", "wall_distance"})

MAX_VTU_BYTES = 512 * 1024 * 1024
MAX_CELLS = 10_000_000
MAX_POINTS = 10_000_000
MAX_PATH_CHARS = 4096

_INT_RE = re.compile(r"(?:0|[1-9][0-9]*)\Z")
_FLOAT_RE = re.compile(r"-?(?:0|[1-9][0-9]*)(?:\.[0-9]+)?(?:[eE][+-]?[0-9]+)?\Z")
_XML_DECL = b'<?xml version="1.0"?>'


def _clean_path(value: object, label: str) -> Path:
    if isinstance(value, Path):
        value = str(value)
    if type(value) is not str or not value or len(value) > MAX_PATH_CHARS:
        raise ValueError(f"{label}: invalid path")
    if any(ord(char) < 32 or ord(char) == 127 for char in value):
        raise ValueError(f"{label}: invalid path")
    return Path(value)


def _read_snapshot(path: Path) -> bytes:
    try:
        info = path.lstat()
    except OSError as exc:
        raise ValueError(f"VTU snapshot is missing or not accessible: {path}") from exc
    if stat.S_ISLNK(info.st_mode) or not stat.S_ISREG(info.st_mode):
        raise ValueError(f"VTU snapshot must be a regular file, not a link: {path}")
    if info.st_size > MAX_VTU_BYTES:
        raise ValueError(f"VTU snapshot exceeds the {MAX_VTU_BYTES}-byte bound: {path}")
    try:
        descriptor = os.open(path, os.O_RDONLY | os.O_NOFOLLOW | os.O_NONBLOCK)
    except OSError as exc:
        raise ValueError(f"VTU snapshot cannot be opened: {path}") from exc
    chunks = []
    total = 0
    try:
        opened = os.fstat(descriptor)
        if not stat.S_ISREG(opened.st_mode) or opened.st_size > MAX_VTU_BYTES:
            raise ValueError(f"VTU snapshot must be a bounded regular file: {path}")
        while True:
            chunk = os.read(descriptor, min(1024 * 1024, MAX_VTU_BYTES + 1 - total))
            if not chunk:
                break
            total += len(chunk)
            if total > MAX_VTU_BYTES:
                raise ValueError("VTU snapshot exceeds the size bound")
            chunks.append(chunk)
    finally:
        os.close(descriptor)
    return b"".join(chunks)


def _reference(name: str, value: object) -> float:
    if type(value) not in (int, float):
        raise ValueError(f"{name} must be finite and positive")
    try:
        number = float(value)
    except OverflowError as exc:
        raise ValueError(f"{name} must be finite and positive") from exc
    if not math.isfinite(number) or number <= 0:
        raise ValueError(f"{name} must be finite and positive")
    return number


def _int_token(token: str, label: str, low: int, high: int) -> int:
    if len(token) > 16 or _INT_RE.fullmatch(token) is None:
        raise ValueError(f"invalid {label} in VTU snapshot")
    value = int(token)
    if not low <= value <= high:
        raise ValueError(f"invalid {label} in VTU snapshot")
    return value


def _float_token(token: str, label: str, *, nonnegative: bool = False) -> float:
    if len(token) > 40 or _FLOAT_RE.fullmatch(token) is None:
        raise ValueError(f"invalid {label} in VTU snapshot")
    value = float(token)
    if not math.isfinite(value):
        raise ValueError(f"nonfinite {label} in VTU snapshot")
    if value == 0.0 and any(char in "123456789" for char in token):
        raise ValueError(f"underflowing {label} in VTU snapshot")
    if nonnegative and (value < 0 or (value == 0.0 and token.startswith("-"))):
        raise ValueError(f"invalid {label} in VTU snapshot")
    return value + 0.0


def _check_text(element: ET.Element, label: str) -> None:
    if element.text is not None and element.text.strip():
        raise ValueError(f"unexpected text in VTU {label}")
    for child in element:
        if child.tail is not None and child.tail.strip():
            raise ValueError(f"unexpected text in VTU {label}")


def _array(
    element: ET.Element,
    label: str,
    *,
    data_type: str,
    name: str | None,
    extra_attrs: dict[str, str] | None = None,
) -> list[str]:
    expected = {"type": data_type, "format": "ascii"}
    if name is not None:
        expected["Name"] = name
    if extra_attrs:
        expected.update(extra_attrs)
    attrs = dict(element.attrib)
    # The producer omits NumberOfComponents on scalar arrays; an explicit
    # "1" is the same contract, anything else is not.
    if attrs.get("NumberOfComponents") == "1" and "NumberOfComponents" not in expected:
        del attrs["NumberOfComponents"]
    if element.tag != "DataArray" or attrs != expected or len(element):
        raise ValueError(f"VTU {label} has the wrong form")
    return (element.text or "").split()


def _floats(
    element: ET.Element,
    label: str,
    count: int,
    *,
    name: str | None,
    extra_attrs: dict[str, str] | None = None,
    nonnegative: bool = False,
) -> list[float]:
    tokens = _array(
        element, label, data_type="Float64", name=name, extra_attrs=extra_attrs
    )
    if len(tokens) != count:
        raise ValueError(f"VTU {label} must carry exactly {count} values")
    return [_float_token(token, label, nonnegative=nonnegative) for token in tokens]


def _ints(element: ET.Element, label: str, *, data_type: str, name: str) -> list[int]:
    tokens = _array(element, label, data_type=data_type, name=name)
    return [_int_token(token, label, 0, 2**63 - 1) for token in tokens]


def _parse(data: bytes) -> tuple[int, dict[str, list[float]]]:
    if b"\x00" in data or data.startswith(b"\xef\xbb\xbf"):
        raise ValueError("VTU snapshot is not plain XML text")
    body = data.removeprefix(_XML_DECL)
    if b"<!DOCTYPE" in data or b"<!ENTITY" in data or b"<!--" in data or b"<?" in body:
        raise ValueError("VTU snapshot must not carry declarations or comments")
    try:
        root = ET.fromstring(data)
    except ET.ParseError as exc:
        raise ValueError("VTU snapshot is not well-formed XML") from exc
    if root.tag != "VTKFile" or root.attrib != {
        "type": "UnstructuredGrid",
        "version": "1.0",
        "byte_order": "LittleEndian",
        "header_type": "UInt64",
    }:
        raise ValueError("expected producer VTKFile UnstructuredGrid")
    _check_text(root, "VTKFile")
    grids = list(root)
    if len(grids) != 1 or grids[0].tag != "UnstructuredGrid" or grids[0].attrib:
        raise ValueError("exactly one UnstructuredGrid is required")
    grid = grids[0]
    _check_text(grid, "UnstructuredGrid")
    children = list(grid)
    if children and children[0].tag == "FieldData":
        _field_data(children[0])
        children = children[1:]
    if len(children) != 1 or children[0].tag != "Piece":
        raise ValueError("exactly one VTU piece is required")
    piece = children[0]
    if set(piece.attrib) != {"NumberOfPoints", "NumberOfCells"}:
        raise ValueError("VTU piece counts are missing or unexpected")
    points = _int_token(piece.attrib["NumberOfPoints"], "NumberOfPoints", 1, MAX_POINTS)
    cells = _int_token(piece.attrib["NumberOfCells"], "NumberOfCells", 1, MAX_CELLS)
    _check_text(piece, "Piece")
    sections = list(piece)
    tags = [section.tag for section in sections]
    if tags not in (
        ["Points", "Cells", "CellData"],
        ["Points", "Cells", "CellData", "PointData"],
    ):
        raise ValueError("VTU piece sections are missing or out of order")
    _points(sections[0], points)
    _cells(sections[1], points, cells)
    fields = _data_section(sections[2], "CellData", cells)
    if len(sections) == 4:
        _data_section(sections[3], "PointData", points)
    missing = [name for name in REQUIRED if name not in fields]
    if missing:
        raise ValueError("missing CFDX fields: " + ", ".join(missing))
    for name in _POSITIVE:
        if any(value <= 0 for value in fields[name]):
            raise ValueError("nonphysical turbulence field or wall distance")
    return cells, {name: fields[name] for name in REQUIRED}


def _field_data(element: ET.Element) -> None:
    if element.attrib:
        raise ValueError("VTU FieldData has the wrong form")
    _check_text(element, "FieldData")
    arrays = list(element)
    if len(arrays) != 2:
        raise ValueError("VTU FieldData must carry physical_time and iteration")
    _floats(
        arrays[0],
        "physical_time",
        1,
        name="physical_time",
        extra_attrs={"NumberOfTuples": "1"},
        nonnegative=True,
    )
    tokens = _array(
        arrays[1],
        "iteration",
        data_type="UInt64",
        name="iteration",
        extra_attrs={"NumberOfTuples": "1"},
    )
    if len(tokens) != 1:
        raise ValueError("VTU iteration must carry exactly one value")
    _int_token(tokens[0], "iteration", 0, 2**63 - 1)


def _points(element: ET.Element, points: int) -> None:
    if element.attrib:
        raise ValueError("VTU Points has the wrong form")
    _check_text(element, "Points")
    arrays = list(element)
    if len(arrays) != 1:
        raise ValueError("VTU Points must carry exactly one DataArray")
    _floats(
        arrays[0],
        "Points",
        3 * points,
        name=None,
        extra_attrs={"NumberOfComponents": "3"},
    )


def _cells(element: ET.Element, points: int, cells: int) -> None:
    if element.attrib:
        raise ValueError("VTU Cells has the wrong form")
    _check_text(element, "Cells")
    arrays = list(element)
    if len(arrays) != 5:
        raise ValueError("VTU Cells must carry the five polyhedron arrays")
    connectivity = _ints(
        arrays[0], "connectivity", data_type="UInt64", name="connectivity"
    )
    offsets = _ints(arrays[1], "offsets", data_type="UInt64", name="offsets")
    types = _ints(arrays[2], "types", data_type="UInt8", name="types")
    faces = _ints(arrays[3], "faces", data_type="UInt64", name="faces")
    faceoffsets = _ints(
        arrays[4], "faceoffsets", data_type="UInt64", name="faceoffsets"
    )
    if len(offsets) != cells or len(types) != cells or len(faceoffsets) != cells:
        raise ValueError("VTU Cells arrays do not match the cell count")
    if any(cell_type != 42 for cell_type in types):
        raise ValueError("VTU cells must be VTK polyhedra (type 42)")
    if any(point >= points for point in connectivity):
        raise ValueError("VTU connectivity references a missing point")
    previous_offset = 0
    previous_face_offset = 0
    for cell in range(cells):
        offset = offsets[cell]
        cell_points = connectivity[previous_offset:offset]
        if len(cell_points) < 4 or len(set(cell_points)) != len(cell_points):
            raise ValueError("VTU cell connectivity is degenerate or duplicated")
        face_offset = faceoffsets[cell]
        segment = faces[previous_face_offset:face_offset]
        _cell_faces(segment, set(cell_points), points)
        previous_offset = offset
        previous_face_offset = face_offset
    if previous_offset != len(connectivity) or previous_face_offset != len(faces):
        raise ValueError("VTU Cells offsets do not cover their arrays")


def _cell_faces(segment: list[int], cell_points: set[int], points: int) -> None:
    if not segment:
        raise ValueError("VTU cell faces are missing")
    face_count = segment[0]
    if face_count < 4:
        raise ValueError("VTU polyhedron must carry at least four faces")
    cursor = 1
    covered: set[int] = set()
    for _ in range(face_count):
        if cursor >= len(segment):
            raise ValueError("VTU cell faces are truncated")
        vertex_count = segment[cursor]
        cursor += 1
        if vertex_count < 3 or cursor + vertex_count > len(segment):
            raise ValueError("VTU cell face is degenerate or truncated")
        face = segment[cursor : cursor + vertex_count]
        cursor += vertex_count
        if (
            len(set(face)) != len(face)
            or any(point >= points for point in face)
            or not set(face) <= cell_points
        ):
            raise ValueError("VTU cell face does not belong to its cell")
        covered.update(face)
    if cursor != len(segment) or covered != cell_points:
        raise ValueError("VTU cell faces do not cover their cell")


def _data_section(
    element: ET.Element, label: str, count: int
) -> dict[str, list[float]]:
    if element.attrib:
        raise ValueError(f"VTU {label} has the wrong form")
    _check_text(element, label)
    fields: dict[str, list[float]] = {}
    for array in element:
        name = array.attrib.get("Name")
        if (
            not name
            or name in fields
            or any(ord(char) < 32 or ord(char) == 127 for char in name)
        ):
            raise ValueError(f"VTU {label} array names must be present and unique")
        fields[name] = _floats(
            array,
            f"{label} field {name}",
            count,
            name=name,
            nonnegative=label == "CellData" and name in _NONNEGATIVE,
        )
    return fields


def audit_vtu(
    path: Path, *, u_ref: float, molecular_nu: float, inlet_k: float, inlet_omega: float
) -> dict:
    reference = {
        "u_ref": _reference("u_ref", u_ref),
        "molecular_nu": _reference("molecular_nu", molecular_nu),
        "inlet_k": _reference("inlet_k", inlet_k),
        "inlet_omega": _reference("inlet_omega", inlet_omega),
    }
    data = _read_snapshot(_clean_path(path, "vtu"))
    cells, fields = _parse(data)
    speed = [
        math.hypot(fields["u_x"][i], fields["u_y"][i], fields["u_z"][i])
        for i in range(cells)
    ]
    if any(not math.isfinite(value) for value in speed):
        raise ValueError("overflowed velocity norm")

    def range_summary(values: list[float]) -> dict:
        high = max(range(len(values)), key=values.__getitem__)
        low = min(range(len(values)), key=values.__getitem__)
        return {
            "min": values[low],
            "min_cell": low,
            "max": values[high],
            "max_cell": high,
        }

    ranges = {name: range_summary(fields[name]) for name in REQUIRED}
    ranges["speed"] = range_summary(speed)
    kmax = ranges["k"]["max"]
    result = {
        "schema": "CFDX-BFS-CELL-FIELDS/v16",
        "snapshot_sha256": hashlib.sha256(data).hexdigest(),
        "cells": cells,
        "reference": {
            "u_ref_m_s": reference["u_ref"],
            "nu_m2_s": reference["molecular_nu"],
            "inlet_k_m2_s2": reference["inlet_k"],
            "inlet_omega_s_inv": reference["inlet_omega"],
        },
        "fields": ranges,
        "diagnostic_ratios": {
            "max_k_to_inlet_k": kmax / reference["inlet_k"],
            "max_omega_to_inlet_omega": ranges["omega"]["max"]
            / reference["inlet_omega"],
            "max_nu_t_to_nu": ranges["nu_t"]["max"] / reference["molecular_nu"],
            "max_speed_to_u_ref": ranges["speed"]["max"] / reference["u_ref"],
            "max_k_based_intensity_normalized_by_u_ref": math.sqrt(2.0 / 3.0)
            * (math.sqrt(kmax) / reference["u_ref"]),
            "negative_u_x_cells": sum(value < 0 for value in fields["u_x"]),
        },
        "algebraic_convergence": "NOT_CERTIFIED_BY_VTU",
        "physical_validation": "NOT_QUALIFIED",
        "reason": "requires committed U,p,k,omega conservation gates, native wall functions, 3-grid GCI and NASA Cf/Cp/profiles",
    }
    if any(
        not math.isfinite(value)
        for value in result["diagnostic_ratios"].values()
        if type(value) is float
    ):
        raise ValueError("dimensionless diagnostic overflow")
    return result


def _check_ancestors(path: Path, label: str) -> None:
    absolute = path if path.is_absolute() else Path.cwd() / path
    current = Path(absolute.anchor)
    for part in absolute.parts[1:-1]:
        current = current / part
        try:
            info = current.lstat()
        except FileNotFoundError:
            return
        except OSError as exc:
            raise ValueError(f"{label}: ancestor is not accessible") from exc
        if stat.S_ISLNK(info.st_mode) or not stat.S_ISDIR(info.st_mode):
            raise ValueError(f"{label}: ancestor must be a real directory")


def _write_output(path: Path, input_path: Path, payload: dict) -> None:
    if os.path.abspath(path) == os.path.abspath(input_path):
        raise ValueError("output must not overwrite the VTU snapshot")
    _check_ancestors(path, "output")
    if os.path.lexists(path):
        info = path.lstat()
        if stat.S_ISLNK(info.st_mode) or not stat.S_ISREG(info.st_mode):
            raise ValueError("output must be a regular file, not a link")
        try:
            input_info = input_path.lstat()
        except OSError:
            input_info = None
        if input_info is not None and (info.st_dev, info.st_ino) == (
            input_info.st_dev,
            input_info.st_ino,
        ):
            raise ValueError("output must not overwrite the VTU snapshot")
    path.parent.mkdir(parents=True, exist_ok=True)
    _check_ancestors(path, "output")
    temporary = path.parent / f".{path.name}.tmp-{os.getpid()}"
    descriptor = os.open(
        temporary, os.O_WRONLY | os.O_CREAT | os.O_EXCL | os.O_NOFOLLOW, 0o644
    )
    try:
        with os.fdopen(descriptor, "w", encoding="utf-8") as stream:
            stream.write(json.dumps(payload, indent=2, allow_nan=False) + "\n")
            stream.flush()
            os.fsync(stream.fileno())
        os.replace(temporary, path)
    except BaseException:
        try:
            temporary.unlink()
        except OSError:
            pass
        raise


class _Parser(argparse.ArgumentParser):
    def error(self, message):
        raise ValueError(message)


def _cli_float(token: str, label: str) -> float:
    return _float_token(token, label, nonnegative=True)


def main(argv=None) -> int:
    if argv is not None and (
        type(argv) not in (list, tuple) or not all(type(item) is str for item in argv)
    ):
        print(
            "BFS_UNQUALIFIED_FIELDS_V16_ERROR: invalid argument list", file=sys.stderr
        )
        return 2
    tokens = list(sys.argv[1:] if argv is None else argv)
    parser = _Parser(description=__doc__, allow_abbrev=False)
    parser.add_argument("--vtu", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--u-ref", required=True)
    parser.add_argument("--nu", required=True)
    parser.add_argument("--inlet-k", required=True)
    parser.add_argument("--inlet-omega", required=True)
    try:
        seen = set()
        for token in tokens:
            name = token.split("=", 1)[0]
            if name.startswith("--"):
                if name in seen:
                    raise ValueError(f"duplicate option {name}")
                seen.add(name)
        args = parser.parse_args(tokens)
        vtu_path = _clean_path(args.vtu, "vtu")
        output_path = _clean_path(args.output, "output")
        result = audit_vtu(
            vtu_path,
            u_ref=_cli_float(args.u_ref, "u_ref"),
            molecular_nu=_cli_float(args.nu, "nu"),
            inlet_k=_cli_float(args.inlet_k, "inlet_k"),
            inlet_omega=_cli_float(args.inlet_omega, "inlet_omega"),
        )
        _write_output(output_path, vtu_path, result)
        return 0
    except (ValueError, OSError) as exc:
        print(f"BFS_UNQUALIFIED_FIELDS_V16_ERROR: {exc}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
