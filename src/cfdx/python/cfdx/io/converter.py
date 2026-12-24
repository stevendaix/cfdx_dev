"""Unified CFDX conversion API.

This module is the single entry point for turning an external solver case into
the CFDX canonical representation.  It sits on top of the low-level solver
adapters in :mod:`cfdx.io.adapters` and normalises whatever those adapters
produce into one stable :class:`ConversionResult` shape:

    from cfdx.io.converter import get_converter, convert, ConversionResult

    converter = get_converter("fluent")
    result = converter.convert(source="case.cas.h5", output="case.cfdx.h5")

    result.case             # CaseSetup
    result.mesh             # mesh dict or None
    result.fields           # list of (name, array)
    result.boundaries       # list[BoundarySpec]
    result.materials        # list[MaterialSpec]
    result.solver_settings  # dict
    result.gap_analysis     # GapAnalysis
    result.success          # bool

Design rules:

* Adapters are never required to know about the canonical layout — this module
  adapts them, and wraps their exceptions into blocking gap findings.
* Nothing is ever silently dropped.  Whatever the source format does not carry
  is recorded in :class:`~cfdx.io.gap_analysis.GapAnalysis`.
* Adapters are stateful, therefore a fresh converter instance is created for
  every :func:`get_converter` call.
"""

from __future__ import annotations

import json
import os
import re
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

import numpy as np

from cfdx.io.gap_analysis import GapAnalysis, GapAnalysisReport
from cfdx.io.hdf5_writer import write_case_cfdx_h5
from cfdx.io.interfaces import ConversionResult as AdapterResult
from cfdx.io.interfaces import mesh_has_points
from cfdx.io.numerical_selection import (
    build_numerical_selection,
    validate_numerical_selection,
)
from cfdx.io.schema import (
    CFDX_SCHEMA_VERSION,
    BoundarySpec,
    CaseSetup,
    MaterialSpec,
    SourceInfo,
)

# --------------------------------------------------------------------------
# Validation helpers
# --------------------------------------------------------------------------


def _as_path(value: str | Path, name: str) -> Path:
    """Validate a path argument instead of stringifying arbitrary objects.

    ``Path(str(value))`` turned ``123`` into a directory named ``123``,
    ``""`` into the current directory (then auto-detected as an OpenFOAM
    case) and ``b"case.cas"`` into a file literally named ``b'case.cas'``.
    """
    if not isinstance(value, (str, os.PathLike)):
        raise TypeError(f"{name} must be a string or path, got {type(value).__name__}")
    raw = os.fspath(value)
    if isinstance(raw, bytes) or not isinstance(raw, str):
        raise TypeError(f"{name} must be a text path, not bytes")
    if not raw.strip():
        raise ValueError(f"{name} must not be empty")
    if "\x00" in raw:
        raise ValueError(f"{name} must not contain NUL")
    return Path(raw)


def _require_bool(value: bool, name: str) -> bool:
    if isinstance(value, (bool, np.bool_)):
        return bool(value)
    raise TypeError(f"{name} must be a bool, got {type(value).__name__}")


def _clean_text(value: object, name: str, *, allow_empty: bool = False) -> str:
    if not isinstance(value, str):
        raise TypeError(f"{name} must be a string, got {type(value).__name__}")
    if not allow_empty and not value.strip():
        raise ValueError(f"{name} must not be empty")
    if "\x00" in value:
        raise ValueError(f"{name} must not contain NUL")
    try:
        value.encode("utf-8")
    except UnicodeEncodeError as exc:
        raise ValueError(f"{name} must be encodable as UTF-8") from exc
    return value


def _safe_text(value: object) -> str:
    """Text for a gap finding: never let a surrogate crash report writing."""
    return str(value).encode("utf-8", "replace").decode("utf-8")


def _validate_field(name: object, data: object) -> tuple[str, np.ndarray]:
    """Validate one canonical field (name + real numeric array)."""
    name = _clean_text(name, "field name")
    if any(segment in ("", ".", "..") for segment in name.split("/")):
        raise ValueError(f"field name has an invalid path segment: {name!r}")
    if isinstance(data, np.ma.MaskedArray):
        # Writing the underlying buffer would silently publish the values
        # hidden under the mask.
        raise TypeError(f"field {name!r} is a masked array")
    try:
        arr = np.asarray(data)
    except (TypeError, ValueError) as exc:
        raise ValueError(f"field {name!r} is not an array: {exc}") from exc
    if arr.dtype.kind not in "fiu":
        # Complex data used to be written with the imaginary part silently
        # discarded; strings/bools/objects crashed deep inside h5py.
        raise ValueError(f"field {name!r} must be real numeric, got dtype {arr.dtype}")
    return name, arr


def _validate_fields(fields: object) -> list[tuple[str, np.ndarray]]:
    if not isinstance(fields, (list, tuple)):
        raise TypeError(
            f"fields must be a list of (name, array), got {type(fields).__name__}"
        )
    validated: list[tuple[str, np.ndarray]] = []
    seen: set[str] = set()
    for entry in fields:
        if not isinstance(entry, (list, tuple)) or len(entry) != 2:
            raise ValueError(f"field entry must be a (name, array) pair: {entry!r}")
        name, arr = _validate_field(entry[0], entry[1])
        if name in seen:
            raise ValueError(f"duplicate field name: {name!r}")
        seen.add(name)
        validated.append((name, arr))
    return validated


def _validate_typed_list(value: object, item_type: type, name: str) -> list:
    if not isinstance(value, (list, tuple)):
        raise TypeError(f"{name} must be a list, got {type(value).__name__}")
    items = list(value)
    for item in items:
        if not isinstance(item, item_type):
            raise TypeError(
                f"{name} entries must be {item_type.__name__}, "
                f"got {type(item).__name__}"
            )
    return items


# --------------------------------------------------------------------------
# Canonical result
# --------------------------------------------------------------------------


@dataclass
class ConversionResult:
    """Canonical CFDX representation of a converted solver case."""

    source: SourceInfo = field(default_factory=SourceInfo)
    case: CaseSetup | None = None
    mesh: dict | None = None
    fields: list[tuple[str, np.ndarray]] = field(default_factory=list)
    boundaries: list[BoundarySpec] = field(default_factory=list)
    materials: list[MaterialSpec] = field(default_factory=list)
    solver_settings: dict[str, Any] = field(default_factory=dict)
    gap_analysis: GapAnalysis = field(default_factory=GapAnalysis)
    output_path: str | None = None

    def __setattr__(self, name: str, value: object) -> None:
        # Validate on assignment as well as construction: adapters and
        # callers routinely assign result.fields/boundaries/output_path
        # after construction, and a malformed assignment used to surface
        # much later as an AttributeError inside summary()/write_result().
        if name == "source":
            if not isinstance(value, SourceInfo):
                raise TypeError("source must be a SourceInfo")
        elif name == "case":
            if value is not None and not isinstance(value, CaseSetup):
                raise TypeError("case must be a CaseSetup or None")
        elif name == "mesh":
            if value is not None and not isinstance(value, dict):
                raise TypeError("mesh must be a dict or None")
            value = dict(value) if isinstance(value, dict) else value
        elif name == "fields":
            value = _validate_fields(value)
        elif name == "boundaries":
            value = _validate_typed_list(value, BoundarySpec, "boundaries")
        elif name == "materials":
            value = _validate_typed_list(value, MaterialSpec, "materials")
        elif name == "solver_settings":
            if not isinstance(value, dict):
                raise TypeError("solver_settings must be a dict")
            for key in value:
                _clean_text(key, "solver_settings key")
            value = dict(value)
        elif name == "gap_analysis":
            if not isinstance(value, GapAnalysis):
                raise TypeError("gap_analysis must be a GapAnalysis")
        elif name == "output_path" and value is not None:
            value = _clean_text(value, "output_path")
        object.__setattr__(self, name, value)

    # -- convenience -------------------------------------------------------

    @property
    def success(self) -> bool:
        """True when no blocking incompatibility was recorded."""
        return not self.gap_analysis.has_blocking()

    @property
    def has_mesh(self) -> bool:
        return mesh_has_points(self.mesh)

    @property
    def field_names(self) -> list[str]:
        return [name for name, _ in self.fields]

    @property
    def boundary_names(self) -> list[str]:
        return [bc.patch_name for bc in self.boundaries]

    @property
    def material_names(self) -> list[str]:
        return [mat.name for mat in self.materials]

    def find_field(self, name: str) -> np.ndarray | None:
        if not isinstance(name, str):
            raise TypeError(f"field name must be a string, got {type(name).__name__}")
        for field_name, data in _validate_fields(self.fields):
            if field_name == name:
                return data
        return None

    def to_adapter_result(self) -> AdapterResult:
        """Convert back to the low-level adapter result shape.

        Used by the HDF5 writer, which consumes the ``cfdx.io.interfaces``
        flavour of the result.
        """
        if not isinstance(self.source, SourceInfo):
            raise TypeError("source must be a SourceInfo")
        if self.case is not None and not isinstance(self.case, CaseSetup):
            raise TypeError("case must be a CaseSetup or None")
        if not isinstance(self.gap_analysis, GapAnalysis):
            raise TypeError("gap_analysis must be a GapAnalysis")
        legacy = AdapterResult(source=self.source, setup=self.case)
        legacy.mesh = dict(self.mesh) if isinstance(self.mesh, dict) else self.mesh
        legacy.gap_report = self.gap_analysis
        legacy.scalar_fields = []
        legacy.vec_fields = []
        for name, arr in _validate_fields(self.fields):
            if arr.ndim >= 2:
                legacy.vec_fields.append((name, arr))
            else:
                legacy.scalar_fields.append((name, arr))
        return legacy

    def summary(self) -> dict:
        """JSON-serialisable summary of the conversion."""
        points = None
        n_cells = 0
        cell_types: list[str] = []
        mesh = self.mesh if isinstance(self.mesh, dict) else {}
        if mesh_has_points(mesh):
            pts = np.asarray(mesh["points"])
            points = int(pts.size // 3)
            cells = mesh.get("cells")
            if isinstance(cells, dict):
                cell_types = [k for k in cells if isinstance(k, str)]
                for value in cells.values():
                    try:
                        n_cells += len(value)  # type: ignore[arg-type]
                    except TypeError:
                        continue
            if not n_cells:
                declared = mesh.get("n_cells")
                if (
                    isinstance(declared, (int, np.integer))
                    and not isinstance(declared, (bool, np.bool_))
                    and declared > 0
                ):
                    n_cells = int(declared)

        gap = self.gap_analysis
        return {
            "solver": _safe_text(getattr(self.source, "solver", "")),
            "version": _safe_text(getattr(self.source, "version", "")),
            "format": _safe_text(getattr(self.source, "format", "")),
            "source": _safe_text(getattr(self.source, "case_path", "")),
            "output": self.output_path,
            "success": self.success,
            "mesh": {
                "points": points,
                "cells": n_cells,
                "cell_types": cell_types,
            },
            "fields": self.field_names,
            "boundaries": self.boundary_names,
            "materials": self.material_names,
            "gap_analysis": {
                "supported": gap.n_supported(),
                "approximated": gap.n_approximated(),
                "unsupported_nonblocking": gap.n_unsupported_nonblocking(),
                "unsupported_blocking": gap.n_unsupported_blocking(),
                "unavailable": gap.n_unavailable(),
                "total": len(gap.findings),
            },
        }


# --------------------------------------------------------------------------
# Normalisation helpers
# --------------------------------------------------------------------------

_SOLVER_SETTING_KEYS = (
    "physics_model",
    "turbulence_model",
    "energy_model",
    "multiphase_model",
    "radiation_model",
    "transient",
    "time_step",
    "end_time",
    "max_time_steps",
    "solver_mode",
    "units",
    "gravity_vector",
    "ref_length",
    "ref_density",
    "ref_velocity",
    "ref_temperature",
    "ref_pressure",
)


def _copy_gap(src: GapAnalysis, dst: GapAnalysis) -> None:
    from cfdx.io.schema import Severity

    if not isinstance(src, GapAnalysis):
        dst.unsupported_blocking(
            "adapter",
            "gap_report",
            f"Adapter returned a malformed gap report: {type(src).__name__}",
        )
        return
    for f in src.findings:
        try:
            severity = Severity(f.severity)
        except (ValueError, TypeError):
            severity = Severity.UNAVAILABLE
        # Sanitise text: a surrogate in an adapter message used to make
        # the gap reports unwritable as UTF-8 after conversion succeeded.
        dst.add(
            severity,
            _safe_text(f.category) or "unknown",
            _safe_text(f.feature) or "unknown",
            _safe_text(f.detail),
            _safe_text(f.suggestion),
        )


def _solver_settings(setup: CaseSetup | None, legacy: AdapterResult) -> dict[str, Any]:
    settings: dict[str, Any] = {}
    if setup is not None:
        for key in _SOLVER_SETTING_KEYS:
            settings[key] = getattr(setup, key)
        settings["numerics"] = setup.numerics.model_dump(mode="json")
        settings["initial_condition"] = setup.initial_condition.model_dump(mode="json")
        settings["mesh_info"] = setup.mesh_info.model_dump(mode="json")
    available = getattr(legacy, "available_fields", None)
    if isinstance(available, dict) and available:
        cleaned: dict[str, list[str]] = {}
        for key, value in available.items():
            if isinstance(key, str) and isinstance(value, (list, tuple)):
                cleaned[key] = [v for v in value if isinstance(v, str)]
        if cleaned:
            settings["available_fields"] = cleaned
    field_source = getattr(legacy, "field_data_source", "")
    if isinstance(field_source, str) and field_source:
        settings["field_data_source"] = _safe_text(field_source)
    return settings


def _record_missing_data(result: ConversionResult) -> None:
    """Record absent data in the gap analysis.

    A category already mentioned by the adapter is left alone so we do not
    duplicate findings; anything the adapter said nothing about is still
    recorded so nothing disappears silently.
    """
    gap = result.gap_analysis
    reported = {
        _safe_text(f.category).split("_")[0].split(".")[0].lower() for f in gap.findings
    }

    checks = (
        (
            "mesh",
            "mesh_geometry",
            result.has_mesh,
            "Source contains no readable mesh geometry",
        ),
        (
            "fields",
            "field_data",
            any(np.asarray(data).size for _name, data in result.fields)
            if isinstance(result.fields, (list, tuple))
            else False,
            "Source contains no field/solution data",
        ),
        (
            "material",
            "material_properties",
            bool(result.materials),
            "Source contains no material definitions; CFDX air defaults are implied",
        ),
        (
            "boundary",
            "boundary_conditions",
            bool(result.boundaries),
            "Source contains no boundary condition definitions",
        ),
    )

    for category, feature, present, detail in checks:
        if present or category in reported:
            continue
        gap.unavailable(category, feature, detail)


def _normalize(
    legacy: AdapterResult,
    path: Path,
    converter_name: str,
) -> ConversionResult:
    """Normalise an adapter result into the canonical :class:`ConversionResult`.

    Adapter output is untrusted: a malformed setup/mesh/field/gap report
    becomes a gap finding here instead of crashing normalisation, which
    would break the promise that adapter failures are recorded, not raised.
    """
    gap = GapAnalysis()
    setup = getattr(legacy, "setup", None)
    if setup is not None and not isinstance(setup, CaseSetup):
        gap.unsupported_blocking(
            "adapter",
            "case_setup",
            f"Adapter returned a malformed case setup: {type(setup).__name__}",
        )
        setup = None
    source = getattr(legacy, "source", None)
    if not isinstance(source, SourceInfo):
        if source is not None:
            gap.unsupported_blocking(
                "adapter",
                "source_info",
                f"Adapter returned malformed source info: {type(source).__name__}",
            )
        source = SourceInfo()
    for attr in ("solver", "version", "case_path", "case_name", "format"):
        value = getattr(source, attr, "")
        setattr(source, attr, _safe_text(value) if isinstance(value, str) else "")
    if not source.solver:
        source.solver = converter_name
    if not source.case_path:
        source.case_path = str(path)

    mesh = getattr(legacy, "mesh", None)
    if mesh is not None and not isinstance(mesh, dict):
        gap.unsupported_blocking(
            "adapter",
            "mesh",
            f"Adapter returned a malformed mesh: {type(mesh).__name__}",
        )
        mesh = None

    result = ConversionResult(source=source, case=setup, mesh=mesh, gap_analysis=gap)
    if setup is not None:
        result.boundaries = list(setup.boundary_conditions)
        result.materials = list(setup.materials)
        if not source.format:
            source.format = _safe_text(setup.source.format)
    fields: list[tuple[str, np.ndarray]] = []
    seen_fields: set[str] = set()
    for attr in ("scalar_fields", "vec_fields"):
        entries = getattr(legacy, attr, [])
        if not isinstance(entries, (list, tuple)):
            gap.unsupported_nonblocking(
                "adapter",
                attr,
                f"Adapter returned malformed {attr}: {type(entries).__name__}",
            )
            continue
        for entry in entries:
            try:
                if not isinstance(entry, (list, tuple)) or len(entry) != 2:
                    raise ValueError(f"not a (name, array) pair: {entry!r}")
                name, arr = _validate_field(entry[0], entry[1])
            except (TypeError, ValueError) as exc:
                gap.unsupported_nonblocking(
                    "fields",
                    "field_data",
                    f"Dropped malformed adapter field: {_safe_text(exc)}",
                )
                continue
            if name in seen_fields:
                gap.unsupported_nonblocking(
                    "fields",
                    "duplicate_field",
                    f"Dropped duplicate adapter field {name!r}; "
                    "the first occurrence was kept",
                )
                continue
            seen_fields.add(name)
            fields.append((name, arr))
    result.fields = fields
    result.solver_settings = _solver_settings(setup, legacy)

    if setup is not None:
        try:
            setup.numerics.selection = build_numerical_selection(setup.numerics)
            result.solver_settings["numerics"]["selection"] = (
                setup.numerics.selection.model_dump(mode="json")
            )
            selection_errors = validate_numerical_selection(setup.numerics)
        except Exception as exc:  # noqa: BLE001 - mutated setup is untrusted
            gap.unsupported_blocking(
                "numerics",
                "canonical_selection",
                f"Numerical selection failed: {type(exc).__name__}: {_safe_text(exc)}",
            )
            selection_errors = []
        for error in selection_errors:
            gap.unsupported_blocking(
                "numerics",
                "canonical_selection",
                _safe_text(error),
                "Add an explicit CFDX numerical registry mapping before conversion",
            )

    _copy_gap(getattr(legacy, "gap_report", None), gap)
    _record_missing_data(result)
    return result


# --------------------------------------------------------------------------
# HDF5 output
# --------------------------------------------------------------------------


def _gap_to_json(gap: GapAnalysis) -> str:
    return json.dumps(
        {
            "has_blocking": gap.has_blocking(),
            "summary": {
                "supported": gap.n_supported(),
                "approximated": gap.n_approximated(),
                "unsupported_nonblocking": gap.n_unsupported_nonblocking(),
                "unsupported_blocking": gap.n_unsupported_blocking(),
                "unavailable": gap.n_unavailable(),
                "total": len(gap.findings),
            },
            "findings": [
                {
                    "severity": f.severity.value,
                    "category": _safe_text(f.category),
                    "feature": _safe_text(f.feature),
                    "detail": _safe_text(f.detail),
                    "suggestion": _safe_text(f.suggestion),
                }
                for f in gap.findings
            ],
        }
    )


def _write_csr_h5(result: ConversionResult, output: Path, csr: dict) -> None:
    """Write a result whose mesh is already in CFDX CSR form."""
    import h5py

    with h5py.File(output, "w") as f:
        f.attrs["format_version"] = "1"
        f.attrs["schema_version"] = str(CFDX_SCHEMA_VERSION)
        f.attrs["cfdx_version"] = "0.7"
        f.attrs["source_solver"] = result.source.solver or "unknown"
        f.attrs["source_format"] = result.source.format or "unknown"
        f.attrs["source_version"] = result.source.version or "unknown"
        f.attrs["source_case_path"] = result.source.case_path or ""
        f.attrs["source_case_name"] = result.source.case_name or ""
        if result.case is not None:
            f.attrs["case_setup_json"] = json.dumps(
                result.case.model_dump(mode="json"), default=str
            )
        f.attrs["gap_report_json"] = _gap_to_json(result.gap_analysis)

        for name in (
            "points",
            "face_vertices",
            "face_offsets",
            "owner",
            "neighbour",
            "cell_faces",
            "cell_offsets",
        ):
            if name in csr and csr[name] is not None:
                f.create_dataset(name, data=np.asarray(csr[name]))
        f.attrs["mesh_topology"] = "cfdx-csr-v1"

        fields_grp = f.create_group("fields")
        if result.fields:
            sgrp = fields_grp.create_group("scalar")
            vgrp = fields_grp.create_group("vector")
            for name, arr in _validate_fields(result.fields):
                # Empty fields are written too: silently dropping them
                # broke the round-trip and the "nothing dropped" rule.
                # A "/" in the name creates nested groups, which the
                # reader traverses back into the same field name.
                if arr.ndim >= 2:
                    vgrp.create_dataset(name, data=arr.astype(np.float64))
                else:
                    sgrp.create_dataset(name, data=arr.astype(np.float64))


def _validate_writeable(result: ConversionResult) -> dict | None:
    """Validate everything write_result needs *before* opening the file.

    A duplicate/complex/masked/surrogate field used to fail halfway
    through the HDF5 write, leaving a partial container that looked
    like a successful conversion output.
    """
    if not isinstance(result, ConversionResult):
        raise TypeError(
            f"result must be a ConversionResult, got {type(result).__name__}"
        )
    _validate_fields(result.fields)
    if not isinstance(result.source, SourceInfo):
        raise TypeError("result.source must be a SourceInfo")
    if result.case is not None and not isinstance(result.case, CaseSetup):
        raise TypeError("result.case must be a CaseSetup or None")
    if not isinstance(result.gap_analysis, GapAnalysis):
        raise TypeError("result.gap_analysis must be a GapAnalysis")
    for attr in ("solver", "version", "case_path", "case_name", "format"):
        _clean_text(
            getattr(result.source, attr, ""), f"source.{attr}", allow_empty=True
        )
    if result.mesh is not None and not isinstance(result.mesh, dict):
        raise TypeError("result.mesh must be a dict or None")
    csr = (result.mesh or {}).get("cfdx_csr")
    if csr is not None and not isinstance(csr, dict):
        raise TypeError("result.mesh['cfdx_csr'] must be a dict or None")
    if isinstance(csr, dict):
        for name, value in csr.items():
            _clean_text(name, "cfdx_csr key")
            if value is None:
                continue
            if isinstance(value, np.ma.MaskedArray):
                raise TypeError(f"cfdx_csr[{name!r}] is a masked array")
            arr = np.asarray(value)
            if arr.dtype.kind not in "fiu":
                raise ValueError(
                    f"cfdx_csr[{name!r}] must be real numeric, got {arr.dtype}"
                )
    return csr if isinstance(csr, dict) and csr else None


def write_result(
    result: ConversionResult,
    output: str | Path,
    write_reports: bool = True,
) -> Path:
    """Write a canonical result to ``output`` (HDF5 by default)."""
    output = _as_path(output, "output")
    write_reports = _require_bool(write_reports, "write_reports")
    csr = _validate_writeable(result)
    if output.is_dir():
        raise ValueError(f"output is an existing directory: {output}")
    if output.parent.exists() and not output.parent.is_dir():
        raise ValueError(f"output parent is not a directory: {output.parent}")
    # Generate the reports before writing anything: a surrogate in a
    # finding used to crash after the HDF5 file (and one report) had
    # already been written, with output_path left unset.
    report_md = report_json = None
    if write_reports:
        report = GapAnalysisReport(result.gap_analysis)
        report_md = _safe_text(report.to_markdown())
        report_json = _safe_text(report.to_json())
    if output.parent and not output.parent.exists():
        output.parent.mkdir(parents=True, exist_ok=True)

    if csr:
        _write_csr_h5(result, output, csr)
    else:
        write_case_cfdx_h5(result.to_adapter_result(), output)
    result.output_path = str(output)

    if write_reports:
        stem = output.stem
        (output.parent / f"{stem}_gap_analysis.md").write_text(
            report_md, encoding="utf-8"
        )
        (output.parent / f"{stem}_gap_analysis.json").write_text(
            report_json, encoding="utf-8"
        )
    return output


# --------------------------------------------------------------------------
# Converters
# --------------------------------------------------------------------------


class SolverConverter:
    """Base class for all unified CFDX converters."""

    solver_name: str = "unknown"
    format_name: str = "unknown"
    extensions: tuple[str, ...] = ()
    accepts_directory: bool = False

    def convert(
        self,
        source: str | Path,
        output: str | Path | None = None,
        write_reports: bool = True,
    ) -> ConversionResult:
        """Convert ``source`` into the CFDX canonical representation.

        Args:
            source: Solver case file or case directory.
            output: Optional output file (``*.cfdx.h5`` by convention).
            write_reports: Write the Markdown/JSON gap analysis next to the output.
        """
        # Validate the output arguments before reading the source, so a
        # bad output path fails fast instead of after a long conversion.
        write_reports = _require_bool(write_reports, "write_reports")
        output_path = _as_path(output, "output") if output is not None else None
        result = self.read(source)
        if output_path is not None:
            write_result(result, output_path, write_reports=write_reports)
        return result

    def read(self, source: str | Path) -> ConversionResult:
        path = _as_path(source, "source")
        if not path.exists():
            result = ConversionResult(source=SourceInfo(solver=self.solver_name))
            result.gap_analysis.unsupported_blocking(
                "source", "source_path", f"Source path does not exist: {path}"
            )
            _record_missing_data(result)
            return result
        if path.is_dir() and not self.accepts_directory:
            result = ConversionResult(source=SourceInfo(solver=self.solver_name))
            result.gap_analysis.unsupported_blocking(
                "source",
                "source_path",
                f"{self.solver_name} conversion expects a file, got directory: {path}",
            )
            _record_missing_data(result)
            return result
        if not path.is_dir() and not path.is_file():
            # A FIFO/device/socket would block or misbehave in the
            # adapter's parser; it is not a solver case file.
            result = ConversionResult(source=SourceInfo(solver=self.solver_name))
            result.gap_analysis.unsupported_blocking(
                "source",
                "source_path",
                f"Source path is not a regular file: {path}",
            )
            _record_missing_data(result)
            return result
        return self._read(path)

    def _read(self, path: Path) -> ConversionResult:
        raise NotImplementedError

    def __repr__(self) -> str:  # pragma: no cover - debugging aid
        return f"<{type(self).__name__} solver={self.solver_name!r}>"


class AdapterConverter(SolverConverter):
    """Wraps a :class:`cfdx.io.interfaces.SolverAdapter` implementation."""

    adapter_class: type

    def _make_adapter(self):
        return self.adapter_class()

    def _read(self, path: Path) -> ConversionResult:
        legacy = AdapterResult(source=SourceInfo())
        try:
            adapter = self._make_adapter()
        except Exception as exc:  # noqa: BLE001 - recorded, not raised
            legacy.gap_report.unsupported_blocking(
                "adapter",
                "exception",
                f"{self.solver_name} adapter could not be created: "
                f"{type(exc).__name__}: {_safe_text(exc)}",
                "Report this as a bug with the source case attached",
            )
            return _normalize(legacy, path, self.solver_name)
        detect = getattr(adapter, "detect_source", None)
        if callable(detect):
            try:
                detect(str(path), legacy.source)
            except Exception as exc:  # noqa: BLE001 - detection is best-effort
                legacy.gap_report.unsupported_nonblocking(
                    "source",
                    "source_detection",
                    f"Source detection failed: {type(exc).__name__}: {_safe_text(exc)}",
                    "Provide the solver name explicitly via get_converter(<solver>)",
                )

        try:
            adapter.convert(str(path), legacy)
        except Exception as exc:  # noqa: BLE001 - adapter errors become gap findings
            # The adapter may have replaced the gap report with garbage
            # before raising; restore a usable one for the finding.
            if not isinstance(legacy.gap_report, GapAnalysis):
                legacy.gap_report = GapAnalysis()
            legacy.gap_report.unsupported_blocking(
                "adapter",
                "exception",
                f"{self.solver_name} adapter raised "
                f"{type(exc).__name__}: {_safe_text(exc)}",
                "Report this as a bug with the source case attached",
            )

        return _normalize(legacy, path, self.solver_name)


class FluentConverter(AdapterConverter):
    solver_name = "Fluent"
    format_name = "cas_dat"
    extensions = (".cas", ".dat", ".cas.h5", ".dat.h5", ".cas_h5")

    def _make_adapter(self):
        from cfdx.io.adapters.fluent import FluentAdapter

        return FluentAdapter()


class Su2Converter(AdapterConverter):
    solver_name = "SU2"
    format_name = "su2"
    extensions = (".su2", ".cfg")
    accepts_directory = True

    def _make_adapter(self):
        from cfdx.io.adapters.su2 import Su2Adapter

        return Su2Adapter()


class StarCcmConverter(AdapterConverter):
    solver_name = "STAR-CCM+"
    format_name = "sim"
    extensions = (".sim",)

    def _make_adapter(self):
        from cfdx.io.adapters.starccm import StarCCMAdapter

        return StarCCMAdapter()


class SaturneConverter(AdapterConverter):
    solver_name = "Code_Saturne"
    format_name = "saturne_xml_py"
    extensions = (".xml", ".py", ".med", ".cgns")
    accepts_directory = True

    def _make_adapter(self):
        from cfdx.io.adapters.saturne import SaturneAdapter

        return SaturneAdapter()


class OpenFoamConverter(AdapterConverter):
    solver_name = "OpenFOAM"
    format_name = "openfoam"
    extensions = ()
    accepts_directory = True

    def _make_adapter(self):
        from cfdx.io.adapters.openfoam import OpenFOAMAdapter

        return OpenFOAMAdapter()


class CfdxConverter(SolverConverter):
    """Reads/normalises an existing ``*.cfdx.h5`` file."""

    solver_name = "CFDX"
    format_name = "cfdx_h5"
    extensions = (".cfdx.h5",)

    def _read(self, path: Path) -> ConversionResult:
        import h5py

        result = ConversionResult(source=SourceInfo(solver="CFDX", format="cfdx_h5"))
        try:
            f = h5py.File(path, "r")
        except OSError as exc:
            result.gap_analysis.unsupported_blocking(
                "source",
                "hdf5_read",
                f"Cannot open CFDX HDF5 file {path}: {_safe_text(exc)}",
            )
            _record_missing_data(result)
            return result

        def text_attr(name: str, default: str = "") -> str:
            """Stored attribute as text; malformed values are reported.

            ``str(attrs.get(...))`` crashed on multi-element arrays
            (truth-value ambiguity) and turned numbers into provenance.
            """
            value = f.attrs.get(name)
            if value is None:
                return default
            if isinstance(value, bytes):
                return value.decode("utf-8", "replace")
            if isinstance(value, str):
                return _safe_text(value)
            if isinstance(value, np.ndarray) and value.size == 1:
                return text_attr_value(value.reshape(-1)[0], name, default)
            result.gap_analysis.unsupported_nonblocking(
                "schema",
                name,
                f"Stored attribute {name} is not text: {type(value).__name__}",
            )
            return default

        def text_attr_value(value: object, name: str, default: str) -> str:
            if isinstance(value, bytes):
                return value.decode("utf-8", "replace")
            if isinstance(value, str):
                return _safe_text(value)
            result.gap_analysis.unsupported_nonblocking(
                "schema",
                name,
                f"Stored attribute {name} is not text: {type(value).__name__}",
            )
            return default

        with f:
            result.source.solver = text_attr("source_solver", "CFDX") or "CFDX"
            result.source.format = text_attr("source_format", "cfdx_h5") or "cfdx_h5"
            result.source.version = text_attr("source_version")
            result.source.case_path = text_attr("source_case_path")
            result.source.case_name = text_attr("source_case_name")
            if not result.source.case_path:
                result.source.case_path = str(path)

            setup_json = text_attr("case_setup_json")
            if setup_json:
                try:
                    result.case = CaseSetup.model_validate_json(setup_json)
                except Exception as exc:  # noqa: BLE001 - stored setup is untrusted
                    result.gap_analysis.unsupported_nonblocking(
                        "schema",
                        "case_setup_json",
                        f"Cannot parse stored case setup: {_safe_text(exc)}",
                        "Re-convert from the original solver case",
                    )
            if result.case is not None:
                result.boundaries = list(result.case.boundary_conditions)
                result.materials = list(result.case.materials)
                result.solver_settings = _solver_settings(
                    result.case, AdapterResult(source=result.source)
                )

            gap_json = text_attr("gap_report_json")
            if gap_json:
                _load_gap_json(gap_json, result.gap_analysis)

            csr: dict[str, np.ndarray] = {}
            for name in (
                "points",
                "face_vertices",
                "face_offsets",
                "owner",
                "neighbour",
                "cell_faces",
                "cell_offsets",
            ):
                if name not in f:
                    continue
                node = f[name]
                if not isinstance(node, h5py.Dataset):
                    result.gap_analysis.unsupported_blocking(
                        "mesh",
                        "cfdx_csr",
                        f"Stored CSR entry {name} is not a dataset",
                        "Re-convert from the original solver case",
                    )
                    continue
                csr[name] = node[()]
            if "points" in csr:
                raw = np.asarray(csr["points"])
                points = None
                if raw.dtype.kind not in "fiu":
                    result.gap_analysis.unsupported_blocking(
                        "mesh",
                        "cfdx_csr_points",
                        f"Stored points are not real numeric: {raw.dtype}",
                        "Re-convert from the original solver case",
                    )
                elif (
                    raw.size == 0
                    or raw.size % 3 != 0
                    or (raw.ndim == 2 and raw.shape[1] != 3)
                    or raw.ndim > 2
                ):
                    result.gap_analysis.unsupported_blocking(
                        "mesh",
                        "cfdx_csr_points",
                        f"Stored points shape {raw.shape} is not (n, 3)",
                        "Re-convert from the original solver case",
                    )
                else:
                    points = raw.astype(np.float64).reshape(-1, 3)
                    if not np.all(np.isfinite(points)):
                        result.gap_analysis.unsupported_blocking(
                            "mesh",
                            "cfdx_csr_points",
                            "Stored points contain non-finite coordinates",
                            "Re-convert from the original solver case",
                        )
                        points = None
                if points is not None:
                    n_cells = 0
                    offsets = np.asarray(csr.get("cell_offsets", []))
                    if offsets.ndim == 1 and offsets.size > 1:
                        if (
                            offsets.dtype.kind not in "iu"
                            or offsets[0] != 0
                            or np.any(np.diff(offsets.astype(np.int64)) < 0)
                        ):
                            result.gap_analysis.unsupported_blocking(
                                "mesh",
                                "cfdx_csr_cell_offsets",
                                "Stored cell_offsets is not a non-decreasing "
                                "integer offset array starting at 0",
                                "Re-convert from the original solver case",
                            )
                        else:
                            n_cells = int(offsets.size - 1)
                    result.mesh = {
                        "points": points,
                        "cells": {},
                        "cfdx_csr": csr,
                        "n_cells": n_cells,
                    }

            fields: list[tuple[str, np.ndarray]] = []
            seen_fields: set[str] = set()

            def collect_fields(group: object, prefix: str = "") -> None:
                # A field name containing "/" is stored as nested
                # groups; traverse them back into the same name instead
                # of crashing on the group (our own writer produced
                # files the reader could not read back).
                if not isinstance(group, h5py.Group):
                    if prefix:
                        result.gap_analysis.unsupported_nonblocking(
                            "fields",
                            "field_data",
                            f"Stored fields entry {prefix!r} is not a group",
                        )
                    return
                for key in group:
                    node = group[key]
                    name = f"{prefix}{key}" if not prefix else f"{prefix}/{key}"
                    if isinstance(node, h5py.Group):
                        collect_fields(node, name)
                        continue
                    if not isinstance(node, h5py.Dataset):
                        continue
                    data = np.asarray(node[()])
                    try:
                        field_name, arr = _validate_field(name, data)
                    except (TypeError, ValueError) as exc:
                        result.gap_analysis.unsupported_nonblocking(
                            "fields",
                            "field_data",
                            f"Dropped stored field: {_safe_text(exc)}",
                        )
                        continue
                    if field_name in seen_fields:
                        result.gap_analysis.unsupported_nonblocking(
                            "fields",
                            "duplicate_field",
                            f"Dropped duplicate stored field {field_name!r}",
                        )
                        continue
                    seen_fields.add(field_name)
                    fields.append((field_name, arr))

            for kind in ("scalar", "vector"):
                collect_fields(f.get(f"fields/{kind}"))
            result.fields = fields

        result.gap_analysis.supported(
            "schema", "cfdx_h5", f"Normalised CFDX HDF5 container: {path.name}"
        )
        _record_missing_data(result)
        return result


def _load_gap_json(text: str, gap: GapAnalysis) -> None:
    """Load stored gap findings; malformed entries are reported, not fatal.

    The stored JSON is untrusted: deeply nested JSON raised
    RecursionError, non-text fields were stringified into findings
    (``"None"``, ``"[]"``) and a surrogate category made the reports
    unwritable.
    """
    from cfdx.io.schema import Severity

    try:
        data = json.loads(text)
    except (json.JSONDecodeError, RecursionError, ValueError) as exc:
        gap.unsupported_nonblocking(
            "schema",
            "gap_report_json",
            f"Cannot parse stored gap report: {_safe_text(exc)}",
        )
        return
    findings = data.get("findings", []) if isinstance(data, dict) else None
    if not isinstance(findings, list):
        gap.unsupported_nonblocking(
            "schema", "gap_report_json", "Stored gap report is not a findings object"
        )
        return
    malformed = 0
    for item in findings:
        if not isinstance(item, dict):
            malformed += 1
            continue
        values = {}
        valid = True
        for key in ("category", "feature", "detail", "suggestion"):
            value = item.get(key, "")
            if not isinstance(value, str):
                valid = False
                break
            try:
                values[key] = _clean_text(value, key, allow_empty=True)
            except ValueError:
                valid = False
                break
        if not valid:
            malformed += 1
            continue
        try:
            severity = Severity(item.get("severity", "unavailable"))
        except (ValueError, TypeError):
            severity = Severity.UNAVAILABLE
        gap.add(
            severity,
            values["category"] or "unknown",
            values["feature"] or "unknown",
            values["detail"],
            values["suggestion"],
        )
    if malformed:
        gap.unsupported_nonblocking(
            "schema",
            "gap_report_json",
            f"Dropped {malformed} malformed stored gap finding(s)",
        )


# --------------------------------------------------------------------------
# Registry
# --------------------------------------------------------------------------

_CONVERTER_REGISTRY: dict[str, type[SolverConverter]] = {
    "fluent": FluentConverter,
    "openfoam": OpenFoamConverter,
    "su2": Su2Converter,
    "starccm": StarCcmConverter,
    "saturne": SaturneConverter,
    "cfdx": CfdxConverter,
    "cfdx_h5": CfdxConverter,
    "cfdx_native": CfdxConverter,
}

_CONVERTER_ALIASES = {
    "ansys": "fluent",
    "ansys_fluent": "fluent",
    "open_foam": "openfoam",
    "foam": "openfoam",
    "su_2": "su2",
    "starccm+": "starccm",
    "star_ccm": "starccm",
    "star-ccm": "starccm",
    "starccm_plus": "starccm",
    "code_saturne": "saturne",
    "codesaturne": "saturne",
    "cfdx_hdf5": "cfdx",
}

_EXTENSION_MAP = {
    ".cas": "fluent",
    ".dat": "fluent",
    ".cas.h5": "fluent",
    ".dat.h5": "fluent",
    ".cas_h5": "fluent",
    ".dat_h5": "fluent",
    ".su2": "su2",
    ".cfg": "su2",
    ".sim": "starccm",
    ".xml": "saturne",
    ".py": "saturne",
    ".med": "saturne",
    ".cgns": "saturne",
    ".cfdx.h5": "cfdx",
    ".cfdx_h5": "cfdx",
}

_DIRECTORY_MARKERS = (
    (("constant", "polyMesh"), "openfoam"),
    (("system",), "openfoam"),
    (("mesh.su2",), "su2"),
    (("case.set",), "saturne"),
)


def available_converters() -> list[str]:
    """Names accepted by :func:`get_converter`."""
    return sorted(set(_CONVERTER_REGISTRY.keys()))


def register_converter(name: str, converter_class: type[SolverConverter]) -> None:
    """Register (or replace) a converter implementation."""
    name = _clean_text(name, "converter name").strip().lower()
    if not name:
        raise ValueError("converter name must not be empty")
    if not (
        isinstance(converter_class, type)
        and issubclass(converter_class, SolverConverter)
    ):
        raise TypeError(
            "converter_class must be a SolverConverter subclass, "
            f"got {converter_class!r}"
        )
    # Registering an alias name ("ansys") used to be silently shadowed
    # by the alias table in get_converter(); the registration wins.
    _CONVERTER_ALIASES.pop(name, None)
    _CONVERTER_REGISTRY[name] = converter_class


def get_converter(solver_name: str | type) -> SolverConverter:
    """Return a converter instance for ``solver_name``.

    Args:
        solver_name: ``"fluent"``, ``"openfoam"``, ``"su2"``, ``"starccm"``,
            ``"saturne"`` or ``"cfdx"`` (case-insensitive, aliases allowed).
            A :class:`SolverConverter` subclass or instance is also accepted.

    Raises:
        TypeError: when ``solver_name`` is not a string/converter.
        ValueError: when the solver is unknown.
    """
    if isinstance(solver_name, SolverConverter):
        return solver_name
    if isinstance(solver_name, type):
        if issubclass(solver_name, SolverConverter):
            return solver_name()
        raise TypeError(
            f"converter class must subclass SolverConverter: {solver_name!r}"
        )
    if not isinstance(solver_name, str):
        raise TypeError(
            "solver name must be a string, "
            f"got {type(solver_name).__name__}: {solver_name!r}"
        )
    key = solver_name.strip().lower()
    key = _CONVERTER_ALIASES.get(key, key)
    converter_class = _CONVERTER_REGISTRY.get(key)
    if converter_class is None:
        raise ValueError(
            f"Unknown solver converter: {solver_name!r}. "
            f"Available: {', '.join(available_converters())}"
        )
    return converter_class()


def detect_solver(source: str | Path) -> str | None:
    """Detect the converter key for ``source`` from extension or layout.

    Returns a registry key (``"fluent"``, ``"su2"``, ...) or ``None`` when the
    format cannot be determined.
    """
    path = _as_path(source, "source")
    name = path.name.lower()

    if path.is_dir():
        for markers, key in _DIRECTORY_MARKERS:
            if all((path / m).exists() for m in markers):
                return key
        # Case-insensitive extension scan: glob("*.su2") missed
        # MESH.SU2 on a case-sensitive filesystem and the directory
        # then defaulted to OpenFOAM.
        try:
            entries = [e for e in path.iterdir() if e.is_file()]
        except OSError:
            entries = []
        for suffix, key in (
            (".su2", "su2"),
            (".cas", "fluent"),
            (".sim", "starccm"),
            (".xml", "saturne"),
        ):
            if any(e.name.lower().endswith(suffix) for e in entries):
                return key
        for ext in sorted(_EXTENSION_MAP, key=len, reverse=True):
            if name.endswith(ext):
                return _EXTENSION_MAP[ext]
        return "openfoam"

    for ext in sorted(_EXTENSION_MAP, key=len, reverse=True):
        if name.endswith(ext):
            return _EXTENSION_MAP[ext]

    if path.suffix.lower() == ".h5":
        return "cfdx"

    return _sniff_content(path)


def _sniff_content(path: Path) -> str | None:
    """Content sniffing aligned with ``pipeline.detect_adapter``.

    The previous loose checks claimed SU2 for any file starting with
    ``%`` or mentioning ``NDIME=`` in prose, Saturne for
    ``<casestudy>`` and Fluent for any parenthesised text.
    """
    try:
        with path.open("rb") as f:
            head = f.read(4096).decode(errors="replace")
    except OSError:
        return None
    if re.search(r"\bNDIME\s*=\s*[23]\b", head) or re.search(
        r"^\s*(SOLVER|MATH_PROBLEM|MESH_FILENAME)\s*=", head, re.MULTILINE
    ):
        return "su2"
    if head.lstrip("\ufeff \t\r\n").startswith("(") and "COMPILED" in head:
        return "fluent"
    if re.search(r"<[Cc]ase[\s>]", head) or re.search(r"\bcase\.set\s*\(", head):
        return "saturne"
    return None


def convert(
    source: str | Path,
    output: str | Path | None = None,
    solver: str | None = None,
    write_reports: bool = True,
) -> ConversionResult:
    """Convert ``source`` to the CFDX canonical representation.

    The format is auto-detected unless ``solver`` is given.

    Args:
        source: Solver case file or case directory.
        output: Optional output file (``*.cfdx.h5`` by convention).
        solver: Force a specific converter name.
        write_reports: Write Markdown/JSON gap analysis next to the output.

    Raises:
        TypeError: when an argument has the wrong type.
        ValueError: when the format cannot be detected or the solver is unknown.
    """
    path = _as_path(source, "source")
    write_reports = _require_bool(write_reports, "write_reports")
    if output is not None:
        _as_path(output, "output")
    if solver is None:
        solver = detect_solver(path)
    if solver is None:
        raise ValueError(
            f"Cannot detect solver type for: {source}. "
            "Pass solver='fluent'|'openfoam'|'su2'|'starccm'|'saturne' explicitly."
        )
    converter = get_converter(solver)
    return converter.convert(path, output=output, write_reports=write_reports)


__all__ = [
    "AdapterConverter",
    "CfdxConverter",
    "ConversionResult",
    "FluentConverter",
    "OpenFoamConverter",
    "SaturneConverter",
    "SolverConverter",
    "StarCcmConverter",
    "Su2Converter",
    "available_converters",
    "convert",
    "detect_solver",
    "get_converter",
    "register_converter",
    "write_result",
]
