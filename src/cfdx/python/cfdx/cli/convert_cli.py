"""CFDX Convert CLI - Python-side entry point for format conversion.

This module provides the Python-side conversion logic called by the C++ CLI.
It uses the unified converter API from cfdx.io.pipeline and writes the output
as a .cfdx.h5 file with proper schema.
"""

from __future__ import annotations

import json
import os
import sys
from pathlib import Path
from typing import Any

import h5py
import numpy as np

from cfdx.io.gap_analysis import Finding, GapAnalysis
from cfdx.io.interfaces import ConversionResult
from cfdx.io.pipeline import convert, get_available_adapters
from cfdx.io.schema import CFDX_SCHEMA_VERSION, CaseSetup, Severity


def _safe(text: object) -> str:
    """Render text for stderr even when it carries lone surrogates."""
    return str(text).encode("utf-8", "backslashreplace").decode("utf-8")


def _text(value: object, what: str, *, allow_empty: bool = False) -> str:
    if isinstance(value, os.PathLike):
        value = os.fspath(value)
    if not isinstance(value, str):
        raise ValueError(f"{what} must be text, got {type(value).__name__}")  # noqa: TRY004
    if not allow_empty and not value.strip():
        raise ValueError(f"{what} must not be empty")
    if any(ord(char) < 0x20 or ord(char) == 0x7F for char in value):
        raise ValueError(f"{what} contains control characters")
    try:
        value.encode("utf-8")
    except UnicodeEncodeError as exc:
        raise ValueError(f"{what} is not encodable as UTF-8") from exc
    return value


def _segment_name(value: object, what: str) -> str:
    """Validate a single HDF5 path segment (no nested-group surprises)."""
    name = _text(value, what)
    if name != name.strip() or "/" in name or name in (".", ".."):
        raise ValueError(f"{what} must be a single HDF5 name, got {name!r}")
    return name


def _path_arg(value: object, what: str) -> Path:
    text = _text(value, what)
    if "\x00" in text:  # covered by the control check, kept for clarity
        raise ValueError(f"{what} contains a NUL byte")
    return Path(text)


def _numeric_array(value: object, what: str) -> np.ndarray:
    if isinstance(value, np.ma.MaskedArray):
        raise ValueError(f"{what} must not be a masked array")  # noqa: TRY004
    try:
        array = np.asarray(value)
    except (TypeError, ValueError) as exc:
        raise ValueError(f"{what} must be a numeric array") from exc
    if array.dtype.kind not in "fiu":
        raise ValueError(f"{what} must contain real numbers, got dtype {array.dtype}")
    if array.dtype.kind == "f" and not bool(np.isfinite(array).all()):
        raise ValueError(f"{what} must contain only finite values")
    return array


def _validate_fields(
    value: object, what: str, *, vector: bool
) -> list[tuple[str, np.ndarray]]:
    if not isinstance(value, (list, tuple)):
        raise ValueError(f"{what} must be a list of (name, array) pairs")  # noqa: TRY004
    fields: list[tuple[str, np.ndarray]] = []
    seen: set[str] = set()
    for entry in value:
        if not isinstance(entry, (list, tuple)) or len(entry) != 2:
            raise ValueError(f"{what} entries must be (name, array) pairs")
        name = _segment_name(entry[0], f"{what} field name")
        if name in seen:
            raise ValueError(f"duplicate {what} field name: {name!r}")
        seen.add(name)
        array = _numeric_array(entry[1], f"{what} field {name!r}")
        if vector:
            if array.ndim != 2 or array.shape[1] not in (2, 3):
                raise ValueError(
                    f"vector field {name!r} must have shape (n, 2) or (n, 3)"
                )
        elif array.ndim != 1:
            raise ValueError(f"scalar field {name!r} must be one-dimensional")
        fields.append((name, array))
    return fields


def _validate_result(result: ConversionResult) -> dict[str, Any]:
    """Validate a conversion result fully, before any output is opened.

    A rejected result must leave a previous output file untouched, and a
    malformed result must fail with ``ValueError`` here rather than with a
    raw ``AttributeError`` halfway through the HDF5 write.
    """
    if not isinstance(result, ConversionResult):
        raise ValueError(  # noqa: TRY004
            f"result must be a ConversionResult, got {type(result).__name__}"
        )
    source = result.source
    solver = _text(getattr(source, "solver", None), "source solver", allow_empty=True)
    version = _text(
        getattr(source, "version", None), "source version", allow_empty=True
    )
    case_path = _text(
        getattr(source, "case_path", None), "source case path", allow_empty=True
    )

    points: np.ndarray | None = None
    cells: dict[str, np.ndarray] = {}
    mesh = result.mesh
    if mesh is not None:
        if not isinstance(mesh, dict):
            raise ValueError(f"mesh must be a dict or None, got {type(mesh).__name__}")
        if mesh:
            if mesh.get("points") is None:
                raise ValueError("mesh is present but has no points")
            raw_points = _numeric_array(mesh["points"], "mesh points")
            if raw_points.ndim != 2 or raw_points.shape[1] not in (2, 3):
                raise ValueError("mesh points must have shape (n, 2) or (n, 3)")
            points = raw_points.astype(np.float64, copy=False)
            raw_cells = mesh.get("cells", {})
            if raw_cells is None:
                raw_cells = {}
            if not isinstance(raw_cells, dict):
                raise ValueError("mesh cells must be a dict of cell-type arrays")
            for cell_type, connectivity in raw_cells.items():
                name = _segment_name(cell_type, "cell type")
                array = _numeric_array(connectivity, f"cells {name!r}")
                if array.dtype.kind not in "iu":
                    raise ValueError(f"cells {name!r} must contain integer indices")
                if array.ndim != 2 or array.shape[1] < 1:
                    raise ValueError(f"cells {name!r} must have shape (n, width)")
                if array.size and (
                    int(array.min()) < 0 or int(array.max()) >= len(points)
                ):
                    raise ValueError(
                        f"cells {name!r} reference points outside the mesh"
                    )
                cells[name] = array.astype(np.int64, copy=False)

    scalar_fields = _validate_fields(result.scalar_fields, "scalar", vector=False)
    vec_fields = _validate_fields(result.vec_fields, "vector", vector=True)

    setup_json: str | None = None
    setup_counts: dict[str, int] | None = None
    if result.setup is not None:
        if not isinstance(result.setup, CaseSetup):
            raise ValueError(
                f"setup must be a CaseSetup or None, got {type(result.setup).__name__}"
            )
        setup_json = json.dumps(result.setup.model_dump(mode="json"), allow_nan=False)
        setup_counts = {
            "boundary_patches": len(result.setup.boundary_conditions),
            "materials": len(result.setup.materials),
            "initial_conditions": 1 if result.setup.initial_condition else 0,
        }

    gap = result.gap_report
    if not isinstance(gap, GapAnalysis):
        raise ValueError(  # noqa: TRY004
            f"gap_report must be a GapAnalysis, got {type(gap).__name__}"
        )
    findings = []
    for finding in gap.findings:
        if not isinstance(finding, Finding) or not isinstance(
            finding.severity, Severity
        ):
            raise ValueError("gap_report findings must be Finding records")  # noqa: TRY004
        findings.append(
            {
                "feature": _text(finding.feature, "finding feature", allow_empty=True),
                "severity": finding.severity.value,
                "message": _text(finding.detail, "finding detail", allow_empty=True),
                "suggestion": _text(
                    finding.suggestion, "finding suggestion", allow_empty=True
                ),
            }
        )
    gap_counts = {
        "supported": gap.n_supported(),
        "approximated": gap.n_approximated(),
        "unsupported_nonblocking": gap.n_unsupported_nonblocking(),
        "unsupported_blocking": gap.n_unsupported_blocking(),
    }
    gap_json = json.dumps({**gap_counts, "findings": findings}, allow_nan=False)

    available: dict[str, list[str]] = {}
    if not isinstance(result.available_fields, dict):
        raise ValueError("available_fields must be a dict of field-name lists")  # noqa: TRY004
    for category, names in result.available_fields.items():
        category_name = _text(category, "available_fields category")
        if not isinstance(names, (list, tuple)):
            raise ValueError("available_fields values must be lists of names")  # noqa: TRY004
        available[category_name] = [
            _text(name, "available field name") for name in names
        ]

    return {
        "solver": solver,
        "version": version,
        "case_path": case_path,
        "points": points,
        "cells": cells,
        "scalar_fields": scalar_fields,
        "vec_fields": vec_fields,
        "setup_json": setup_json,
        "setup_counts": setup_counts,
        "gap_counts": gap_counts,
        "gap_json": gap_json,
        "blocking": gap.has_blocking(),
        "available_fields": available,
        "field_data_source": _text(
            result.field_data_source, "field_data_source", allow_empty=True
        ),
    }


def write_cfdx_h5(result: ConversionResult, output_path: Path) -> None:
    """Write ConversionResult to a CFDX HDF5 file.

    The result is validated completely before the output is opened, so a
    rejected result never truncates a previous output file.
    """
    data = _validate_result(result)
    output = _path_arg(output_path, "output path")
    if output.is_dir():
        raise IsADirectoryError(f"output path is a directory: {output}")
    if not output.parent.is_dir():
        raise FileNotFoundError(f"output directory does not exist: {output.parent}")

    with h5py.File(output, "w") as f:
        f.attrs["cfdx_version"] = CFDX_SCHEMA_VERSION
        f.attrs["source_format"] = data["solver"] or "unknown"
        f.attrs["source_version"] = data["version"]
        f.attrs["source_file"] = data["case_path"]

        points = data["points"]
        if points is not None:
            cells = data["cells"]
            mesh_grp = f.create_group("mesh/topology")
            mesh_grp.attrs["cell_count"] = sum(len(v) for v in cells.values())
            mesh_grp.attrs["point_count"] = int(points.shape[0])
            mesh_grp.attrs["dimension"] = int(points.shape[1])

            pts_ds = mesh_grp.create_dataset("points", data=points, compression="gzip")
            pts_ds.attrs["description"] = "Mesh vertex coordinates (x, y, z)"

            if cells:
                conn_grp = mesh_grp.create_group("connectivity")
                for cell_type, conn in cells.items():
                    conn_grp.create_dataset(cell_type, data=conn, compression="gzip")

        if data["scalar_fields"]:
            fields_grp = f.create_group("fields/scalar")
            for name, values in data["scalar_fields"]:
                fields_grp.create_dataset(name, data=values, compression="gzip")

        if data["vec_fields"]:
            vec_grp = f.create_group("fields/vector")
            for name, values in data["vec_fields"]:
                vec_grp.create_dataset(name, data=values, compression="gzip")

        if data["setup_json"] is not None:
            setup_grp = f.create_group("case_setup")
            setup_grp.attrs["json"] = data["setup_json"]

        gap_grp = f.create_group("gap_analysis")
        gap_grp.attrs["json"] = data["gap_json"]

        if data["available_fields"]:
            avail_grp = f.create_group("available_fields")
            for category, fields in data["available_fields"].items():
                avail_grp.attrs[category] = json.dumps(fields, allow_nan=False)

        if data["field_data_source"]:
            f.attrs["field_data_source"] = data["field_data_source"]


def build_summary(result: ConversionResult, output_path: Path) -> dict:
    """Build a JSON-serializable summary of the conversion."""
    data = _validate_result(result)
    output = _path_arg(output_path, "output path")
    summary: dict[str, Any] = {
        "source_format": data["solver"] or "unknown",
        "source_version": data["version"] or "unknown",
        "source_file": data["case_path"] or "unknown",
        "output_file": str(output),
        "success": not data["blocking"],
        "mesh": {},
        "fields": {
            "scalar": len(data["scalar_fields"]),
            "vector": len(data["vec_fields"]),
        },
        "gap_analysis": dict(data["gap_counts"]),
    }

    points = data["points"]
    if points is not None:
        cells = data["cells"]
        summary["mesh"] = {
            "points": int(points.shape[0]),
            "cells": sum(len(v) for v in cells.values()),
            "dimension": int(points.shape[1]),
            "cell_types": list(cells.keys()),
        }

    if data["scalar_fields"]:
        summary["fields"]["scalar_names"] = [name for name, _ in data["scalar_fields"]]
    if data["vec_fields"]:
        summary["fields"]["vector_names"] = [name for name, _ in data["vec_fields"]]

    if data["setup_counts"] is not None:
        summary["case_setup"] = dict(data["setup_counts"])

    return summary


def _check_source_output(source: object, output: object) -> tuple[Path, Path]:
    source_path = _path_arg(source, "source path")
    output_path = _path_arg(output, "output path")
    if output_path.is_dir():
        raise ValueError(f"output path is a directory: {output_path}")
    # Resolve without requiring existence so "a.h5" vs "./a.h5" is caught:
    # writing over the source would destroy the input being converted.
    if os.path.realpath(source_path) == os.path.realpath(output_path):
        raise ValueError("output path must differ from the source path")
    return source_path, output_path


def convert_cli(source: str, output: str) -> int:
    """Main conversion function called by C++ bridge."""
    try:
        source_path, output_path = _check_source_output(source, output)
    except ValueError as exc:
        print(f"Error: {_safe(exc)}", file=sys.stderr)
        return 1

    print(f"Converting {source_path} -> {output_path}", file=sys.stderr)

    try:
        result = convert(
            source_path,
            output_path=output_path.parent if output_path.parent != Path(".") else None,
        )
    except (ValueError, OSError) as e:
        print(f"Error: {_safe(e)}", file=sys.stderr)
        return 1
    except Exception as e:  # noqa: BLE001 - CLI entry point must report any failure
        print(f"Unexpected error during conversion: {_safe(e)}", file=sys.stderr)
        return 1

    try:
        data = _validate_result(result)
    except ValueError as e:
        print(f"Error: invalid conversion result: {_safe(e)}", file=sys.stderr)
        return 1

    if data["blocking"]:
        print("Conversion has blocking incompatibilities:", file=sys.stderr)
        for finding in result.gap_report.findings:
            if finding.severity == Severity.UNSUPPORTED_BLOCK:
                print(
                    f"  BLOCKING: {_safe(finding.feature)} - {_safe(finding.detail)}",
                    file=sys.stderr,
                )
        return 1

    try:
        write_cfdx_h5(result, output_path)
        summary = build_summary(result, output_path)
        print(json.dumps(summary, indent=2, allow_nan=False))
    except Exception as e:  # noqa: BLE001 - CLI entry point must report any failure
        print(f"Error writing output file: {_safe(e)}", file=sys.stderr)
        return 1

    return 0


def _walk_hdf5(src: h5py.File) -> list[tuple[str, str, Any]]:
    """Collect every link in the file, validating what a copy would need.

    ``visititems`` silently skips soft/external links and second hard-link
    paths, so walk the link graph explicitly instead.
    """
    entries: list[tuple[str, str, Any]] = []
    stack: list[tuple[h5py.Group, str]] = [(src, "")]
    while stack:
        group, prefix = stack.pop()
        for key in list(group):
            _text(key, "HDF5 link name")
            path = f"{prefix}{key}"
            link = group.get(key, getlink=True)
            if isinstance(link, h5py.SoftLink):
                entries.append((path, "soft", _text(link.path, "soft link target")))
            elif isinstance(link, h5py.ExternalLink):
                entries.append(
                    (
                        path,
                        "external",
                        (
                            _text(link.filename, "external link file"),
                            _text(link.path, "external link target"),
                        ),
                    )
                )
            elif isinstance(link, h5py.HardLink):
                obj = group[key]
                # Touch attributes now so an unreadable object fails the
                # preflight instead of the copy, after output truncation.
                list(obj.attrs.items())
                # Object IDs are not hashable; (fileno, addr) identifies the
                # underlying object across hard-link paths.
                info = h5py.h5o.get_info(obj.id)
                entries.append((path, "hard", (info.fileno, info.addr)))
                if isinstance(obj, h5py.Group):
                    stack.append((obj, f"{path}/"))
            else:  # pragma: no cover - h5py only returns the three link types
                raise ValueError(f"unsupported HDF5 link at {path!r}")  # noqa: TRY004
    return entries


def normalize_cli(source: str, output: str) -> int:
    """Normalize/re-export a CFDX file, preserving attributes and links."""
    try:
        source_path, output_path = _check_source_output(source, output)
    except ValueError as exc:
        print(f"Error: {_safe(exc)}", file=sys.stderr)
        return 1

    print(f"Normalizing {source_path} -> {output_path}", file=sys.stderr)

    try:
        # Preflight the whole link graph before opening (truncating) the
        # output, so a malformed source leaves a previous output intact.
        with h5py.File(source_path, "r") as src:
            list(src.attrs.items())
            entries = _walk_hdf5(src)

        with h5py.File(source_path, "r") as src, h5py.File(output_path, "w") as dst:
            for attr_name, attr_val in src.attrs.items():
                dst.attrs[attr_name] = attr_val

            copied: dict[Any, str] = {}
            # Parents before children: shallower paths first.
            for path, kind, payload in sorted(entries, key=lambda e: e[0].count("/")):
                parent_path, _, name = path.rpartition("/")
                parent = dst[parent_path] if parent_path else dst
                if kind == "soft":
                    parent[name] = h5py.SoftLink(payload)
                elif kind == "external":
                    parent[name] = h5py.ExternalLink(payload[0], payload[1])
                elif payload in copied:
                    # Second hard-link path to an already copied object.
                    parent[name] = dst[copied[payload]]
                else:
                    obj = src[path]
                    if isinstance(obj, h5py.Group):
                        new_group = parent.create_group(name)
                        for attr_name, attr_val in obj.attrs.items():
                            new_group.attrs[attr_name] = attr_val
                    else:
                        src.copy(path, parent, name=name)
                    copied[payload] = path

        summary = {
            "source_format": "CFDX",
            "source_file": str(source_path),
            "output_file": str(output_path),
            "success": True,
            "action": "normalized",
        }
        print(json.dumps(summary, indent=2, allow_nan=False))
        return 0
    except Exception as e:  # noqa: BLE001 - CLI entry point must report any failure
        print(f"Error normalizing CFDX file: {_safe(e)}", file=sys.stderr)
        return 1


_USAGE = """Usage: cfdx-convert <command> [args...]
Commands:
  convert <source> <output>  - Convert from external format to CFDX
  normalize <source> <output> - Normalize/re-export CFDX file
  list-adapters              - List available solver adapters"""


def main(argv: list[str] | None = None) -> int:
    args = argv if argv is not None else sys.argv[1:]

    if isinstance(args, (str, bytes)) or not isinstance(args, (list, tuple)):
        print("Error: argv must be a list of text arguments", file=sys.stderr)
        return 1
    if any(not isinstance(arg, str) for arg in args):
        print("Error: argv must be a list of text arguments", file=sys.stderr)
        return 1
    args = list(args)

    if not args or args[0] in ("-h", "--help", "help"):
        print(_USAGE, file=sys.stderr if not args else sys.stdout)
        return 1 if not args else 0

    cmd = args[0]

    if cmd == "list-adapters":
        if len(args) != 1:
            print("Usage: cfdx-convert list-adapters", file=sys.stderr)
            return 1
        adapters = get_available_adapters()
        print("Available solver adapters:")
        for a in adapters:
            print(f"  {a}")
        return 0

    if cmd == "convert":
        if len(args) != 3:
            print("Usage: cfdx-convert convert <source> <output>", file=sys.stderr)
            return 1

        source = args[1]
        output = args[2]

        if source.lower().endswith(".cfdx.h5"):
            return normalize_cli(source, output)

        return convert_cli(source, output)

    if cmd == "normalize":
        if len(args) != 3:
            print("Usage: cfdx-convert normalize <source> <output>", file=sys.stderr)
            return 1
        return normalize_cli(args[1], args[2])

    print(f"Unknown command: {_safe(cmd)}", file=sys.stderr)
    return 1


if __name__ == "__main__":
    sys.exit(main())
