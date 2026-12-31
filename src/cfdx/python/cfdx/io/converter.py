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
import math
import os
import re
import unicodedata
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
    Severity,
    SourceInfo,
)

# --------------------------------------------------------------------------
# Validation helpers
# --------------------------------------------------------------------------

# Bounds aligned with the io schema/gap report (text 4096, detail 16384,
# collections 100_000) and the mesh-topology logical-size cap (100M
# elements): the canonical result is a bounded intermediate
# representation, and recording an adapter failure must never allocate
# or copy in proportion to a hostile message or collection.
_MAX_TEXT_CHARS = 4096
_MAX_DETAIL_CHARS = 16384
_MAX_PATH_CHARS = 4096
_MAX_SOLVER_CHARS = 256
_MAX_ITEMS = 100_000
_MAX_FINDINGS = 100_000
_MAX_FIELD_ELEMENTS = 100_000_000
_MAX_DEPTH = 32

_RESULT_FIELDS = frozenset(
    {
        "source",
        "case",
        "mesh",
        "fields",
        "boundaries",
        "materials",
        "solver_settings",
        "gap_analysis",
        "output_path",
    }
)


def _type_name(value: object) -> str:
    name = type(value).__name__
    if type(name) is str and len(name) <= 64 and name.isprintable():
        return name
    return "object"


def _as_path(value: str | Path, name: str) -> Path:
    """Validate a path argument instead of stringifying arbitrary objects.

    ``Path(str(value))`` turned ``123`` into a directory named ``123``,
    ``""`` into the current directory (then auto-detected as an OpenFOAM
    case) and ``b"case.cas"`` into a file literally named ``b'case.cas'``.
    Exact text only: a str subclass can hook ``strip()`` and a hostile
    ``__fspath__`` must surface as a clean TypeError.
    """
    if not isinstance(value, (str, os.PathLike)):
        raise TypeError(f"{name} must be a string or path, got {_type_name(value)}")
    try:
        raw = os.fspath(value)
    except Exception as exc:
        raise TypeError(f"{name} must be a text path, not {_type_name(value)}") from exc
    if type(raw) is not str:
        raise TypeError(f"{name} must be a text path, not bytes")
    if not raw.strip():
        raise ValueError(f"{name} must not be empty")
    if "\x00" in raw:
        raise ValueError(f"{name} must not contain NUL")
    if len(raw) > _MAX_PATH_CHARS:
        raise ValueError(f"{name} exceeds {_MAX_PATH_CHARS} characters")
    return Path(raw)


def _require_bool(value: bool, name: str) -> bool:
    if isinstance(value, (bool, np.bool_)):
        return bool(value)
    raise TypeError(f"{name} must be a bool, got {_type_name(value)}")


def _clean_text(
    value: object,
    name: str,
    *,
    allow_empty: bool = False,
    limit: int = _MAX_TEXT_CHARS,
) -> str:
    """Exact, bounded, clean text: no subclass hooks, no log forging."""
    if type(value) is not str:
        raise TypeError(f"{name} must be a string, got {_type_name(value)}")
    if len(value) > limit:
        raise ValueError(f"{name} exceeds {limit} characters")
    if not allow_empty and not value.strip():
        raise ValueError(f"{name} must not be empty")
    if any(
        unicodedata.category(char) in ("Cc", "Cf", "Cs", "Zl", "Zp") for char in value
    ):
        raise ValueError(f"{name} must not contain control or format characters")
    try:
        value.encode("utf-8")
    except UnicodeEncodeError as exc:
        raise ValueError(f"{name} must be encodable as UTF-8") from exc
    return value


def _path_text(value: object, name: str, *, allow_empty: bool = False) -> str:
    """Exact bounded path text (control characters are legal in names)."""
    if type(value) is not str:
        raise TypeError(f"{name} must be a string, got {_type_name(value)}")
    if len(value) > _MAX_PATH_CHARS:
        raise ValueError(f"{name} exceeds {_MAX_PATH_CHARS} characters")
    if not allow_empty and not value.strip():
        raise ValueError(f"{name} must not be empty")
    if "\x00" in value:
        raise ValueError(f"{name} must not contain NUL")
    try:
        value.encode("utf-8")
    except UnicodeEncodeError as exc:
        raise ValueError(f"{name} must be encodable as UTF-8") from exc
    return value


def _safe_text(value: object, limit: int = _MAX_TEXT_CHARS) -> str:
    """Bounded, terminal-safe text for a finding or summary field.

    Adapter exception messages are untrusted: ``str(exc)`` can itself
    raise, the message can be megabytes (which the gap report then
    rejects, crashing the very handler recording the failure), and raw
    control/bidi characters spoof the rendered report.
    """
    try:
        text = str(value)
    except Exception:  # noqa: BLE001 - untrusted __str__
        return f"<unprintable {_type_name(value)}>"
    if type(text) is not str:
        try:
            text = text.encode("utf-8", "replace").decode("utf-8")
        except Exception:  # noqa: BLE001 - hostile str subclass
            return f"<unprintable {_type_name(value)}>"
    text = text.encode("utf-8", "replace").decode("utf-8")
    escaped = "".join(
        char
        if char in "\n\t"
        or unicodedata.category(char) not in ("Cc", "Cf", "Cs", "Zl", "Zp")
        else f"\\u{ord(char):04x}"
        for char in text[:limit]
    )
    if len(text) > limit:
        escaped = escaped[: limit - 1] + "…"
    return escaped[:limit]


def _utf8_text(value: object) -> str:
    """Full text that can always be written as UTF-8 (reports)."""
    try:
        text = str(value)
    except Exception:  # noqa: BLE001 - untrusted __str__
        return f"<unprintable {_type_name(value)}>"
    return text.encode("utf-8", "replace").decode("utf-8")


def _record(
    gap: GapAnalysis,
    severity: Severity,
    category: str,
    feature: str,
    detail: str,
    suggestion: str = "",
) -> bool:
    """Record a finding; recording a failure must never itself fail.

    A gap report already at the findings cap (adapter duplicates, a
    stored report with 100k findings) used to make normalisation raise
    ValueError and lose the conversion result.  A blocking finding is
    fail-closed: the last finding is dropped to make room for it.
    """
    category = _safe_text(category).replace("\n", " ").replace("\t", " ").strip()
    feature = _safe_text(feature).replace("\n", " ").replace("\t", " ").strip()
    detail = _safe_text(detail, _MAX_DETAIL_CHARS)
    suggestion = _safe_text(suggestion)
    try:
        gap.add(
            severity,
            category or "unknown",
            feature or "unknown",
            detail,
            suggestion,
        )
        return True
    except Exception:  # noqa: BLE001 - recording must not fail
        if severity is not Severity.UNSUPPORTED_BLOCK:
            return False
    try:
        findings = gap._findings
        if findings:
            findings.pop()
        gap.add(
            severity,
            category or "unknown",
            feature or "unknown",
            detail,
            suggestion,
        )
        return True
    except Exception:  # noqa: BLE001 - truly unusable report
        return False


def _validate_field(name: object, data: object) -> tuple[str, np.ndarray]:
    """Validate one canonical field (name + real numeric array)."""
    name = _clean_text(name, "field name")
    if any(segment in ("", ".", "..") for segment in name.split("/")):
        raise ValueError("field name has an invalid path segment")
    if isinstance(data, np.ma.MaskedArray):
        # Writing the underlying buffer would silently publish the values
        # hidden under the mask.
        raise TypeError(f"field {name!r} is a masked array")
    if type(data) is np.ndarray:
        arr = data
    elif isinstance(data, np.ndarray):
        # Snapshot an array subclass into the base type (no hooks).
        arr = np.array(data, copy=False, subok=False)
    elif type(data) in (list, tuple):
        try:
            arr = np.asarray(data)
        except Exception as exc:
            raise ValueError(f"field {name!r} is not an array") from exc
    else:
        # A custom __array__ object can raise arbitrary errors (or lie
        # about its logical size) inside np.asarray.
        raise TypeError(f"field {name!r} must be an array, got {_type_name(data)}")
    if arr.size > _MAX_FIELD_ELEMENTS:
        raise ValueError(f"field {name!r} exceeds {_MAX_FIELD_ELEMENTS} elements")
    if arr.dtype.kind not in "fiu":
        # Complex data used to be written with the imaginary part silently
        # discarded; strings/bools/objects crashed deep inside h5py.
        raise ValueError(f"field {name!r} must be real numeric, got dtype {arr.dtype}")
    return name, arr


def _validate_fields(fields: object) -> list[tuple[str, np.ndarray]]:
    if type(fields) not in (list, tuple):
        raise TypeError(
            f"fields must be a list of (name, array), got {_type_name(fields)}"
        )
    if len(fields) > _MAX_ITEMS:
        raise ValueError(f"fields exceeds {_MAX_ITEMS} entries")
    validated: list[tuple[str, np.ndarray]] = []
    seen: set[str] = set()
    for entry in fields:
        if type(entry) not in (list, tuple) or len(entry) != 2:
            raise ValueError("field entry must be a (name, array) pair")
        name, arr = _validate_field(entry[0], entry[1])
        if name in seen:
            raise ValueError(f"duplicate field name: {name!r}")
        seen.add(name)
        validated.append((name, arr))
    return validated


def _validate_typed_list(value: object, item_type: type, name: str) -> list:
    if type(value) not in (list, tuple):
        raise TypeError(f"{name} must be a list, got {_type_name(value)}")
    if len(value) > _MAX_ITEMS:
        raise ValueError(f"{name} exceeds {_MAX_ITEMS} entries")
    items = list(value)
    for item in items:
        if not isinstance(item, item_type):
            raise TypeError(
                f"{name} entries must be {item_type.__name__}, got {_type_name(item)}"
            )
    return items


def _snapshot_setting(value: object, counter: list[int], depth: int = 0) -> object:
    """Deep-snapshot a JSON-like solver setting (exact types, bounded)."""
    counter[0] += 1
    if counter[0] > _MAX_ITEMS:
        raise ValueError(f"solver_settings exceeds {_MAX_ITEMS} entries")
    if depth > _MAX_DEPTH:
        raise ValueError("solver_settings is nested too deeply")
    if value is None or type(value) is bool:
        return value
    if type(value) is str:
        return _clean_text(value, "solver_settings value", allow_empty=True)
    if type(value) is int:
        if abs(value) > 2**63 - 1:
            raise ValueError("solver_settings integer is out of range")
        return value
    if type(value) is float:
        if not math.isfinite(value):
            raise ValueError("solver_settings value must be finite")
        return value
    if type(value) is dict:
        return {
            _clean_text(key, "solver_settings key"): _snapshot_setting(
                item, counter, depth + 1
            )
            for key, item in value.items()
        }
    if type(value) in (list, tuple):
        items = [_snapshot_setting(item, counter, depth + 1) for item in value]
        return items if type(value) is list else tuple(items)
    raise TypeError(f"solver_settings value must be JSON-like, got {_type_name(value)}")


def _validate_solver_settings(value: object) -> dict:
    if type(value) is not dict:
        raise TypeError(f"solver_settings must be a dict, got {_type_name(value)}")
    counter = [0]
    return {
        _clean_text(key, "solver_settings key"): _snapshot_setting(item, counter)
        for key, item in value.items()
    }


def _snapshot_mesh_value(value: object, counter: list[int], depth: int = 0) -> object:
    """Snapshot mesh containers; arrays/scalars are kept as-is."""
    if depth > _MAX_DEPTH:
        raise ValueError("mesh is nested too deeply")
    if type(value) is dict:
        counter[0] += len(value)
        if counter[0] > _MAX_ITEMS:
            raise ValueError(f"mesh exceeds {_MAX_ITEMS} container entries")
        snapshot = {}
        for key, item in value.items():
            if type(key) is str:
                key = _clean_text(key, "mesh key")
            elif type(key) is not int or abs(key) > 2**63 - 1:
                raise TypeError(f"mesh keys must be text, got {_type_name(key)}")
            snapshot[key] = _snapshot_mesh_value(item, counter, depth + 1)
        return snapshot
    if type(value) in (list, tuple):
        if len(value) > _MAX_FIELD_ELEMENTS:
            raise ValueError(f"mesh list exceeds {_MAX_FIELD_ELEMENTS} entries")
        counter[0] += 1
        if counter[0] > _MAX_ITEMS:
            raise ValueError(f"mesh exceeds {_MAX_ITEMS} container entries")
        items = [_snapshot_mesh_value(item, counter, depth + 1) for item in value]
        return items if type(value) is list else tuple(items)
    if isinstance(value, str) and type(value) is not str:
        raise TypeError("mesh text values must be exact str")
    if type(value) is str and len(value) > _MAX_TEXT_CHARS:
        raise ValueError(f"mesh text value exceeds {_MAX_TEXT_CHARS} characters")
    return value


def _validate_mesh(value: object) -> dict:
    if type(value) is not dict:
        raise TypeError(f"mesh must be a dict or None, got {_type_name(value)}")
    return _snapshot_mesh_value(value, [0])  # type: ignore[return-value]


def _snapshot_source(value: object) -> SourceInfo:
    if not isinstance(value, SourceInfo):
        raise TypeError(f"source must be a SourceInfo, got {_type_name(value)}")
    if type(value) is SourceInfo:
        return value
    # Snapshot a subclass into the exact type (property hooks).
    attrs = {}
    for attr in ("solver", "version", "case_path", "case_name", "format"):
        raw = getattr(value, attr, "")
        attrs[attr] = _safe_text(raw) if isinstance(raw, str) else ""
    return SourceInfo(**attrs)


def _snapshot_gap(value: object) -> GapAnalysis:
    if not isinstance(value, GapAnalysis):
        raise TypeError(f"gap_analysis must be a GapAnalysis, got {_type_name(value)}")
    if type(value) is GapAnalysis:
        return value
    try:
        findings = GapAnalysis._validated(value)
    except Exception as exc:
        raise TypeError("gap_analysis findings are not readable") from exc
    if len(findings) > _MAX_FINDINGS:
        raise ValueError(f"gap_analysis exceeds {_MAX_FINDINGS} findings")
    exact = GapAnalysis()
    exact._findings.extend(findings)
    return exact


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
        # Unknown attributes are rejected so a misspelled assignment
        # cannot silently drop data.
        if name not in _RESULT_FIELDS:
            shown = name if type(name) is str and len(name) <= 64 else "<field>"
            raise AttributeError(f"ConversionResult has no field {shown!r}")
        if name == "source":
            value = _snapshot_source(value)
        elif name == "case":
            if value is not None and not isinstance(value, CaseSetup):
                raise TypeError(
                    f"case must be a CaseSetup or None, got {_type_name(value)}"
                )
        elif name == "mesh":
            value = _validate_mesh(value) if value is not None else None
        elif name == "fields":
            value = _validate_fields(value)
        elif name == "boundaries":
            value = _validate_typed_list(value, BoundarySpec, "boundaries")
        elif name == "materials":
            value = _validate_typed_list(value, MaterialSpec, "materials")
        elif name == "solver_settings":
            value = _validate_solver_settings(value)
        elif name == "gap_analysis":
            value = _snapshot_gap(value)
        elif name == "output_path" and value is not None:
            value = _path_text(value, "output_path")
        object.__setattr__(self, name, value)

    # -- convenience -------------------------------------------------------

    @property
    def success(self) -> bool:
        """True when no blocking incompatibility was recorded."""
        gap = self.gap_analysis
        if type(gap) is not GapAnalysis:
            return False
        try:
            return not gap.has_blocking()
        except Exception:  # noqa: BLE001 - mutated report, fail closed
            return False

    @property
    def has_mesh(self) -> bool:
        return mesh_has_points(self.mesh)

    @property
    def field_names(self) -> list[str]:
        if type(self.fields) not in (list, tuple):
            return []
        return [
            name
            for entry in self.fields[:_MAX_ITEMS]
            if type(entry) in (list, tuple)
            and len(entry) == 2
            and type(entry[0]) is str
            and len(entry[0]) <= _MAX_TEXT_CHARS
            for name in (entry[0],)
        ]

    @property
    def boundary_names(self) -> list[str]:
        if type(self.boundaries) not in (list, tuple):
            return []
        return [
            bc.patch_name
            for bc in self.boundaries[:_MAX_ITEMS]
            if isinstance(bc, BoundarySpec)
            and type(bc.patch_name) is str
            and len(bc.patch_name) <= _MAX_TEXT_CHARS
        ]

    @property
    def material_names(self) -> list[str]:
        if type(self.materials) not in (list, tuple):
            return []
        return [
            mat.name
            for mat in self.materials[:_MAX_ITEMS]
            if isinstance(mat, MaterialSpec)
            and type(mat.name) is str
            and len(mat.name) <= _MAX_TEXT_CHARS
        ]

    def find_field(self, name: str) -> np.ndarray | None:
        name = _clean_text(name, "field name")
        for field_name, data in _validate_fields(self.fields):
            if field_name == name:
                return data
        return None

    def to_adapter_result(self) -> AdapterResult:
        """Convert back to the low-level adapter result shape.

        Used by the HDF5 writer, which consumes the ``cfdx.io.interfaces``
        flavour of the result.
        """
        source = _snapshot_source(self.source)
        if self.case is not None and not isinstance(self.case, CaseSetup):
            raise TypeError("case must be a CaseSetup or None")
        gap = _snapshot_gap(self.gap_analysis)
        legacy = AdapterResult(source=source, setup=self.case)
        legacy.mesh = _validate_mesh(self.mesh) if self.mesh is not None else None
        legacy.gap_report = gap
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
        mesh = self.mesh if type(self.mesh) is dict else {}
        if mesh_has_points(mesh):
            pts = mesh["points"]
            size = pts.size if type(pts) is np.ndarray else np.asarray(pts).size
            points = int(size // 3)
            cells = mesh.get("cells")
            if type(cells) is dict:
                for key, value in list(cells.items())[:_MAX_ITEMS]:
                    if type(key) is str and len(key) <= _MAX_TEXT_CHARS:
                        cell_types.append(key)
                    if type(value) in (list, tuple, dict):
                        n_cells += len(value)
                    elif type(value) is np.ndarray and value.ndim >= 1:
                        n_cells += int(value.shape[0])
            if not n_cells:
                declared = mesh.get("n_cells")
                if type(declared) is int and 0 < declared <= _MAX_FIELD_ELEMENTS:
                    n_cells = declared

        counts = {severity: 0 for severity in Severity}
        total = 0
        gap = self.gap_analysis
        if type(gap) is GapAnalysis:
            try:
                findings = gap._validated()
            except Exception:  # noqa: BLE001 - mutated report
                findings = ()
            for finding in findings[:_MAX_FINDINGS]:
                counts[finding.severity] += 1
                total += 1
        source = self.source if isinstance(self.source, SourceInfo) else None
        return {
            "solver": _safe_text(getattr(source, "solver", "")),
            "version": _safe_text(getattr(source, "version", "")),
            "format": _safe_text(getattr(source, "format", "")),
            "source": _safe_text(getattr(source, "case_path", "")),
            "output": (
                self.output_path
                if type(self.output_path) is str
                and len(self.output_path) <= _MAX_PATH_CHARS
                else None
            ),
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
                "supported": counts[Severity.SUPPORTED],
                "approximated": counts[Severity.APPROXIMATED],
                "unsupported_nonblocking": counts[Severity.UNSUPPORTED_NONBLOCK],
                "unsupported_blocking": counts[Severity.UNSUPPORTED_BLOCK],
                "unavailable": counts[Severity.UNAVAILABLE],
                "total": total,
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
    if not isinstance(src, GapAnalysis):
        _record(
            dst,
            Severity.UNSUPPORTED_BLOCK,
            "adapter",
            "gap_report",
            f"Adapter returned a malformed gap report: {_type_name(src)}",
        )
        return
    try:
        findings = GapAnalysis._validated(src)
    except Exception:  # noqa: BLE001 - mutated/subclass report
        findings = ()
        _record(
            dst,
            Severity.UNSUPPORTED_BLOCK,
            "adapter",
            "gap_report",
            "Adapter returned a malformed gap report: unreadable findings",
        )
    dropped = 0
    dropped_blocking = False
    for finding in findings:
        # Sanitise/bound text: a surrogate or megabyte message in an
        # adapter finding used to make the copied report unwritable or
        # crash on the findings cap after conversion succeeded.
        if not _record(
            dst,
            finding.severity,
            finding.category,
            finding.feature,
            finding.detail,
            finding.suggestion,
        ):
            dropped += 1
            dropped_blocking = dropped_blocking or (
                finding.severity is Severity.UNSUPPORTED_BLOCK
            )
    if dropped:
        _record(
            dst,
            Severity.UNSUPPORTED_BLOCK
            if dropped_blocking
            else Severity.UNSUPPORTED_NONBLOCK,
            "adapter",
            "gap_report",
            f"Dropped {dropped} adapter gap finding(s) at the "
            f"{_MAX_FINDINGS} findings cap",
        )


def _solver_settings(
    setup: CaseSetup | None,
    legacy: AdapterResult,
    gap: GapAnalysis | None = None,
) -> dict[str, Any]:
    settings: dict[str, Any] = {}
    if setup is not None:
        for key in _SOLVER_SETTING_KEYS:
            try:
                settings[key] = _snapshot_setting(getattr(setup, key), [0])
            except Exception:  # noqa: BLE001 - mutated setup is untrusted
                if gap is not None:
                    _record(
                        gap,
                        Severity.UNSUPPORTED_NONBLOCK,
                        "adapter",
                        "solver_settings",
                        f"Dropped malformed solver setting {key}",
                    )
        for key in ("numerics", "initial_condition", "mesh_info"):
            try:
                dumped = getattr(setup, key).model_dump(mode="json")
                settings[key] = _snapshot_setting(dumped, [0])
            except Exception:  # noqa: BLE001 - mutated setup is untrusted
                settings[key] = {}
                if gap is not None:
                    _record(
                        gap,
                        Severity.UNSUPPORTED_NONBLOCK,
                        "adapter",
                        "solver_settings",
                        f"Dropped malformed solver setting {key}",
                    )
    available = getattr(legacy, "available_fields", None)
    if type(available) is dict and available:
        cleaned: dict[str, list[str]] = {}
        total = 0
        for key, value in available.items():
            if total >= _MAX_ITEMS:
                break
            total += 1
            if type(key) is not str or type(value) not in (list, tuple):
                continue
            try:
                clean_key = _clean_text(key, "available_fields category")
            except (TypeError, ValueError):
                continue
            names: list[str] = []
            for item in value:
                if total >= _MAX_ITEMS:
                    break
                total += 1
                if type(item) is str:
                    try:
                        names.append(_clean_text(item, "available_fields name"))
                    except (TypeError, ValueError):
                        continue
            if names:
                cleaned[clean_key] = names
        if cleaned:
            settings["available_fields"] = cleaned
    field_source = getattr(legacy, "field_data_source", "")
    if type(field_source) is str and field_source:
        settings["field_data_source"] = _safe_text(field_source)
    return settings


def _record_missing_data(result: ConversionResult) -> None:
    """Record absent data in the gap analysis.

    A category already mentioned by the adapter is left alone so we do
    not duplicate findings; anything the adapter said nothing about is
    still recorded so nothing disappears silently.
    """
    gap = result.gap_analysis
    if type(gap) is not GapAnalysis:
        return
    try:
        findings = gap._validated()
    except Exception:  # noqa: BLE001 - mutated report
        findings = ()
    reported = {
        _safe_text(finding.category).split("_")[0].split(".")[0].lower()
        for finding in findings[:_MAX_FINDINGS]
    }

    def _has_field_data() -> bool:
        if type(result.fields) not in (list, tuple):
            return False
        for entry in result.fields[:_MAX_ITEMS]:
            if type(entry) not in (list, tuple) or len(entry) != 2:
                continue
            data = entry[1]
            if type(data) is np.ndarray and data.size:
                return True
            if type(data) in (list, tuple) and len(data):
                return True
        return False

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
            _has_field_data(),
            "Source contains no field/solution data",
        ),
        (
            "material",
            "material_properties",
            bool(result.materials)
            if type(result.materials) in (list, tuple)
            else False,
            "Source contains no material definitions; CFDX air defaults are implied",
        ),
        (
            "boundary",
            "boundary_conditions",
            bool(result.boundaries)
            if type(result.boundaries) in (list, tuple)
            else False,
            "Source contains no boundary condition definitions",
        ),
    )

    for category, feature, present, detail in checks:
        if present or category in reported:
            continue
        _record(gap, Severity.UNAVAILABLE, category, feature, detail)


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
        _record(
            gap,
            Severity.UNSUPPORTED_BLOCK,
            "adapter",
            "case_setup",
            f"Adapter returned a malformed case setup: {_type_name(setup)}",
        )
        setup = None
    source = getattr(legacy, "source", None)
    if not isinstance(source, SourceInfo):
        if source is not None:
            _record(
                gap,
                Severity.UNSUPPORTED_BLOCK,
                "adapter",
                "source_info",
                f"Adapter returned malformed source info: {_type_name(source)}",
            )
        source = SourceInfo()
    else:
        # Snapshot into the exact type with bounded provenance text; a
        # subclass property or megabyte solver name must not survive.
        source = _snapshot_source(source)
        for attr in ("solver", "version", "case_path", "case_name", "format"):
            value = getattr(source, attr, "")
            object.__setattr__(
                source, attr, _safe_text(value) if type(value) is str else ""
            )
    if not source.solver:
        object.__setattr__(
            source, "solver", _safe_text(converter_name, _MAX_SOLVER_CHARS)
        )
    if not source.case_path:
        object.__setattr__(source, "case_path", _safe_text(str(path)))

    mesh = getattr(legacy, "mesh", None)
    if mesh is not None:
        try:
            mesh = _validate_mesh(mesh)
        except (TypeError, ValueError):
            _record(
                gap,
                Severity.UNSUPPORTED_BLOCK,
                "adapter",
                "mesh",
                f"Adapter returned a malformed mesh: {_type_name(mesh)}",
            )
            mesh = None

    result = ConversionResult(source=source, case=setup, mesh=mesh, gap_analysis=gap)
    if setup is not None:
        for attr, item_type in (
            ("boundaries", BoundarySpec),
            ("materials", MaterialSpec),
        ):
            raw = getattr(
                setup,
                "boundary_conditions" if attr == "boundaries" else "materials",
                None,
            )
            if type(raw) not in (list, tuple):
                _record(
                    gap,
                    Severity.UNSUPPORTED_BLOCK,
                    "adapter",
                    "case_setup",
                    f"Adapter returned malformed {attr}: {_type_name(raw)}",
                )
                continue
            kept = []
            dropped = 0
            for item in raw[:_MAX_ITEMS]:
                if isinstance(item, item_type):
                    kept.append(item)
                else:
                    dropped += 1
            dropped += max(0, len(raw) - _MAX_ITEMS)
            if dropped:
                _record(
                    gap,
                    Severity.UNSUPPORTED_BLOCK,
                    "adapter",
                    "case_setup",
                    f"Dropped {dropped} malformed {attr} entr"
                    f"{'y' if dropped == 1 else 'ies'} from the adapter setup",
                )
            setattr(result, attr, kept)
        if not result.source.format:
            setup_format = getattr(getattr(setup, "source", None), "format", "")
            if type(setup_format) is str and setup_format:
                object.__setattr__(result.source, "format", _safe_text(setup_format))
    fields: list[tuple[str, np.ndarray]] = []
    seen_fields: set[str] = set()
    processed = 0
    excess = 0
    for attr in ("scalar_fields", "vec_fields"):
        entries = getattr(legacy, attr, [])
        if type(entries) not in (list, tuple):
            _record(
                gap,
                Severity.UNSUPPORTED_NONBLOCK,
                "adapter",
                attr,
                f"Adapter returned malformed {attr}: {_type_name(entries)}",
            )
            continue
        for entry in entries:
            if processed >= _MAX_ITEMS:
                excess += 1
                continue
            processed += 1
            try:
                if type(entry) not in (list, tuple) or len(entry) != 2:
                    raise ValueError("not a (name, array) pair")
                name, arr = _validate_field(entry[0], entry[1])
            except (TypeError, ValueError) as exc:
                _record(
                    gap,
                    Severity.UNSUPPORTED_NONBLOCK,
                    "fields",
                    "field_data",
                    f"Dropped malformed adapter field: {_safe_text(exc)}",
                )
                continue
            if name in seen_fields:
                _record(
                    gap,
                    Severity.UNSUPPORTED_NONBLOCK,
                    "fields",
                    "duplicate_field",
                    f"Dropped duplicate adapter field {name!r}; "
                    "the first occurrence was kept",
                )
                continue
            seen_fields.add(name)
            fields.append((name, arr))
    if excess:
        _record(
            gap,
            Severity.UNSUPPORTED_NONBLOCK,
            "fields",
            "field_data",
            f"Dropped {excess} adapter field(s) beyond the {_MAX_ITEMS} cap",
        )
    result.fields = fields
    try:
        result.solver_settings = _solver_settings(setup, legacy, gap)
    except (TypeError, ValueError):
        _record(
            gap,
            Severity.UNSUPPORTED_NONBLOCK,
            "adapter",
            "solver_settings",
            "Dropped malformed solver settings from the adapter",
        )
        result.solver_settings = {}

    if setup is not None:
        try:
            setup.numerics.selection = build_numerical_selection(setup.numerics)
            selection = _snapshot_setting(
                setup.numerics.selection.model_dump(mode="json"), [0]
            )
            numerics = result.solver_settings.get("numerics")
            if type(numerics) is dict:
                numerics["selection"] = selection
            selection_errors = validate_numerical_selection(setup.numerics)
            if type(selection_errors) not in (list, tuple):
                selection_errors = [selection_errors]
        except Exception as exc:  # noqa: BLE001 - mutated setup is untrusted
            _record(
                gap,
                Severity.UNSUPPORTED_BLOCK,
                "numerics",
                "canonical_selection",
                f"Numerical selection failed: {_type_name(exc)}: {_safe_text(exc)}",
            )
            selection_errors = []
        for error in list(selection_errors)[:_MAX_ITEMS]:
            _record(
                gap,
                Severity.UNSUPPORTED_BLOCK,
                "numerics",
                "canonical_selection",
                _safe_text(error, _MAX_DETAIL_CHARS),
                "Add an explicit CFDX numerical registry mapping before conversion",
            )

    _copy_gap(getattr(legacy, "gap_report", None), gap)
    _record_missing_data(result)
    return result


# --------------------------------------------------------------------------
# HDF5 output
# --------------------------------------------------------------------------


def _gap_to_json(gap: GapAnalysis) -> str:
    findings = gap._validated()
    if len(findings) > _MAX_FINDINGS:
        raise ValueError(f"gap_analysis exceeds {_MAX_FINDINGS} findings")
    counts = {severity: 0 for severity in Severity}
    for finding in findings:
        counts[finding.severity] += 1
    return json.dumps(
        {
            "has_blocking": counts[Severity.UNSUPPORTED_BLOCK] > 0,
            "summary": {
                "supported": counts[Severity.SUPPORTED],
                "approximated": counts[Severity.APPROXIMATED],
                "unsupported_nonblocking": counts[Severity.UNSUPPORTED_NONBLOCK],
                "unsupported_blocking": counts[Severity.UNSUPPORTED_BLOCK],
                "unavailable": counts[Severity.UNAVAILABLE],
                "total": len(findings),
            },
            "findings": [
                {
                    "severity": finding.severity.value,
                    "category": _safe_text(finding.category),
                    "feature": _safe_text(finding.feature),
                    "detail": _safe_text(finding.detail, _MAX_DETAIL_CHARS),
                    "suggestion": _safe_text(finding.suggestion),
                }
                for finding in findings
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
        f.attrs["source_solver"] = _safe_text(result.source.solver) or "unknown"
        f.attrs["source_format"] = _safe_text(result.source.format) or "unknown"
        f.attrs["source_version"] = _safe_text(result.source.version) or "unknown"
        f.attrs["source_case_path"] = _safe_text(result.source.case_path)
        f.attrs["source_case_name"] = _safe_text(result.source.case_name)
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
    like a successful conversion output.  State mutated after
    assignment (in-place appends, object.__setattr__) is revalidated
    here rather than trusted.
    """
    if not isinstance(result, ConversionResult):
        raise TypeError(f"result must be a ConversionResult, got {_type_name(result)}")
    _validate_fields(result.fields)
    _snapshot_source(result.source)
    if result.case is not None and not isinstance(result.case, CaseSetup):
        raise TypeError("result.case must be a CaseSetup or None")
    gap = _snapshot_gap(result.gap_analysis)
    try:
        findings = gap._validated()
    except Exception as exc:
        raise TypeError("result.gap_analysis findings are not readable") from exc
    if len(findings) > _MAX_FINDINGS:
        raise ValueError(f"gap_analysis exceeds {_MAX_FINDINGS} findings")
    _validate_typed_list(result.boundaries, BoundarySpec, "boundaries")
    _validate_typed_list(result.materials, MaterialSpec, "materials")
    _validate_solver_settings(result.solver_settings)
    if result.output_path is not None:
        _path_text(result.output_path, "output_path")
    for attr in ("solver", "version", "case_name", "format"):
        _clean_text(
            getattr(result.source, attr, ""), f"source.{attr}", allow_empty=True
        )
    _path_text(
        getattr(result.source, "case_path", ""), "source.case_path", allow_empty=True
    )
    mesh = _validate_mesh(result.mesh) if result.mesh is not None else None
    csr = (mesh or {}).get("cfdx_csr")
    if csr is not None and type(csr) is not dict:
        raise TypeError("result.mesh['cfdx_csr'] must be a dict or None")
    if type(csr) is dict:
        if len(csr) > _MAX_ITEMS:
            raise ValueError(f"cfdx_csr exceeds {_MAX_ITEMS} entries")
        for name, value in csr.items():
            _clean_text(name, "cfdx_csr key")
            if value is None:
                continue
            if isinstance(value, np.ma.MaskedArray):
                raise TypeError(f"cfdx_csr[{name!r}] is a masked array")
            if type(value) is np.ndarray:
                arr = value
            elif isinstance(value, np.ndarray):
                arr = np.array(value, copy=False, subok=False)
            elif type(value) in (list, tuple):
                try:
                    arr = np.asarray(value)
                except Exception as exc:
                    raise ValueError(f"cfdx_csr[{name!r}] is not an array") from exc
            else:
                raise TypeError(
                    f"cfdx_csr[{name!r}] must be an array, got {_type_name(value)}"
                )
            if arr.size > _MAX_FIELD_ELEMENTS:
                raise ValueError(
                    f"cfdx_csr[{name!r}] exceeds {_MAX_FIELD_ELEMENTS} elements"
                )
            if arr.dtype.kind not in "fiu":
                raise ValueError(
                    f"cfdx_csr[{name!r}] must be real numeric, got {arr.dtype}"
                )
    return csr if type(csr) is dict and csr else None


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
        report_md = _utf8_text(report.to_markdown())
        report_json = _utf8_text(report.to_json())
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
        source_path = _as_path(source, "source")
        if output_path is not None and (
            output_path.resolve() == source_path.resolve()
            or (
                output_path.exists()
                and source_path.exists()
                and output_path.samefile(source_path)
            )
        ):
            raise ValueError(f"output would overwrite the source case: {output_path}")
        result = self.read(source_path)
        if output_path is not None:
            write_result(result, output_path, write_reports=write_reports)
        return result

    def read(self, source: str | Path) -> ConversionResult:
        path = _as_path(source, "source")
        if not path.exists():
            result = ConversionResult(
                source=SourceInfo(
                    solver=_safe_text(self.solver_name, _MAX_SOLVER_CHARS)
                )
            )
            _record(
                result.gap_analysis,
                Severity.UNSUPPORTED_BLOCK,
                "source",
                "source_path",
                f"Source path does not exist: {path}",
            )
            _record_missing_data(result)
            return result
        if path.is_dir() and not self.accepts_directory:
            result = ConversionResult(
                source=SourceInfo(
                    solver=_safe_text(self.solver_name, _MAX_SOLVER_CHARS)
                )
            )
            _record(
                result.gap_analysis,
                Severity.UNSUPPORTED_BLOCK,
                "source",
                "source_path",
                f"{_safe_text(self.solver_name, _MAX_SOLVER_CHARS)} conversion expects a file, got directory: {path}",
            )
            _record_missing_data(result)
            return result
        if not path.is_dir() and not path.is_file():
            # A FIFO/device/socket would block or misbehave in the
            # adapter's parser; it is not a solver case file.
            result = ConversionResult(
                source=SourceInfo(
                    solver=_safe_text(self.solver_name, _MAX_SOLVER_CHARS)
                )
            )
            _record(
                result.gap_analysis,
                Severity.UNSUPPORTED_BLOCK,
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
            _record(
                legacy.gap_report,
                Severity.UNSUPPORTED_BLOCK,
                "adapter",
                "exception",
                f"{_safe_text(self.solver_name, _MAX_SOLVER_CHARS)} adapter "
                f"could not be created: {_type_name(exc)}: {_safe_text(exc, 8192)}",
                "Report this as a bug with the source case attached",
            )
            return _normalize(legacy, path, self.solver_name)
        detect = getattr(adapter, "detect_source", None)
        if callable(detect):
            try:
                detect(str(path), legacy.source)
            except Exception as exc:  # noqa: BLE001 - detection is best-effort
                if type(legacy.gap_report) is not GapAnalysis:
                    try:
                        legacy.gap_report = _snapshot_gap(legacy.gap_report)
                    except (TypeError, ValueError):
                        legacy.gap_report = GapAnalysis()
                _record(
                    legacy.gap_report,
                    Severity.UNSUPPORTED_NONBLOCK,
                    "source",
                    "source_detection",
                    f"Source detection failed: {_type_name(exc)}: "
                    f"{_safe_text(exc, 8192)}",
                    "Provide the solver name explicitly via get_converter(<solver>)",
                )

        try:
            adapter.convert(str(path), legacy)
        except Exception as exc:  # noqa: BLE001 - adapter errors become gap findings
            # The adapter may have replaced the gap report with garbage
            # before raising; restore a usable one for the finding.
            if type(legacy.gap_report) is not GapAnalysis:
                try:
                    legacy.gap_report = _snapshot_gap(legacy.gap_report)
                except (TypeError, ValueError):
                    legacy.gap_report = GapAnalysis()
            _record(
                legacy.gap_report,
                Severity.UNSUPPORTED_BLOCK,
                "adapter",
                "exception",
                f"{_safe_text(self.solver_name, _MAX_SOLVER_CHARS)} adapter "
                f"raised {_type_name(exc)}: {_safe_text(exc, 8192)}",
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
            _record(
                result.gap_analysis,
                Severity.UNSUPPORTED_BLOCK,
                "source",
                "hdf5_read",
                f"Cannot open CFDX HDF5 file {path}: {_safe_text(exc, 8192)}",
            )
            _record_missing_data(result)
            return result

        def text_attr(
            name: str, default: str = "", limit: int = _MAX_TEXT_CHARS
        ) -> str:
            """Stored attribute as text; malformed values are reported.

            ``str(attrs.get(...))`` crashed on multi-element arrays
            (truth-value ambiguity) and turned numbers into provenance.
            """
            value = f.attrs.get(name)
            if value is None:
                return default
            if isinstance(value, bytes):
                text = value.decode("utf-8", "replace")
                return text if len(text) <= limit else _safe_text(text, limit)
            if isinstance(value, str):
                return value if len(value) <= limit else _safe_text(value, limit)
            if isinstance(value, np.ndarray) and value.size == 1:
                return text_attr_value(value.reshape(-1)[0], name, default)
            _record(
                result.gap_analysis,
                Severity.UNSUPPORTED_NONBLOCK,
                "schema",
                name,
                f"Stored attribute {name} is not text: {type(value).__name__}",
            )
            return default

        def text_attr_value(value: object, name: str, default: str) -> str:
            if isinstance(value, bytes):
                return _safe_text(value.decode("utf-8", "replace"))
            if isinstance(value, str):
                return _safe_text(value)
            _record(
                result.gap_analysis,
                Severity.UNSUPPORTED_NONBLOCK,
                "schema",
                name,
                f"Stored attribute {name} is not text: {type(value).__name__}",
            )
            return default

        with f:
            object.__setattr__(
                result.source,
                "solver",
                _safe_text(text_attr("source_solver", "CFDX") or "CFDX"),
            )
            object.__setattr__(
                result.source,
                "format",
                _safe_text(text_attr("source_format", "cfdx_h5") or "cfdx_h5"),
            )
            object.__setattr__(
                result.source, "version", _safe_text(text_attr("source_version"))
            )
            object.__setattr__(
                result.source, "case_path", _safe_text(text_attr("source_case_path"))
            )
            object.__setattr__(
                result.source, "case_name", _safe_text(text_attr("source_case_name"))
            )
            if not result.source.case_path:
                object.__setattr__(result.source, "case_path", _safe_text(str(path)))

            setup_json = text_attr("case_setup_json", limit=16_777_216)
            if setup_json:
                try:
                    result.case = CaseSetup.model_validate_json(setup_json)
                except Exception as exc:  # noqa: BLE001 - stored setup is untrusted
                    _record(
                        result.gap_analysis,
                        Severity.UNSUPPORTED_NONBLOCK,
                        "schema",
                        "case_setup_json",
                        f"Cannot parse stored case setup: {_safe_text(exc, 8192)}",
                        "Re-convert from the original solver case",
                    )
            if result.case is not None:
                result.boundaries = list(result.case.boundary_conditions)
                result.materials = list(result.case.materials)
                result.solver_settings = _solver_settings(
                    result.case,
                    AdapterResult(source=result.source),
                    result.gap_analysis,
                )

            gap_json = text_attr("gap_report_json", limit=16_777_216)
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
                    _record(
                        result.gap_analysis,
                        Severity.UNSUPPORTED_BLOCK,
                        "mesh",
                        "cfdx_csr",
                        f"Stored CSR entry {name} is not a dataset",
                        "Re-convert from the original solver case",
                    )
                    continue
                if node.size > _MAX_FIELD_ELEMENTS or node.dtype.kind not in "fiu":
                    _record(
                        result.gap_analysis,
                        Severity.UNSUPPORTED_BLOCK,
                        "mesh",
                        "cfdx_csr",
                        f"Stored CSR entry {name} is not bounded real numeric data",
                        "Re-convert from the original solver case",
                    )
                    continue
                csr[name] = node[()]
            if "points" in csr:
                raw = np.asarray(csr["points"])
                points = None
                if raw.dtype.kind not in "fiu":
                    _record(
                        result.gap_analysis,
                        Severity.UNSUPPORTED_BLOCK,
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
                    _record(
                        result.gap_analysis,
                        Severity.UNSUPPORTED_BLOCK,
                        "mesh",
                        "cfdx_csr_points",
                        f"Stored points shape {raw.shape} is not (n, 3)",
                        "Re-convert from the original solver case",
                    )
                else:
                    points = raw.astype(np.float64).reshape(-1, 3)
                    if not np.all(np.isfinite(points)):
                        _record(
                            result.gap_analysis,
                            Severity.UNSUPPORTED_BLOCK,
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
                        cell_faces = csr.get("cell_faces")
                        if (
                            offsets.dtype.kind not in "iu"
                            or offsets[0] != 0
                            or int(offsets.max()) > 2**63 - 1
                            or np.any(np.diff(offsets.astype(np.int64)) < 0)
                            or (
                                isinstance(cell_faces, np.ndarray)
                                and int(offsets[-1]) > cell_faces.size
                            )
                        ):
                            _record(
                                result.gap_analysis,
                                Severity.UNSUPPORTED_BLOCK,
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

            def collect_fields(group: object, prefix: str = "", depth: int = 0) -> None:
                # A field name containing "/" is stored as nested
                # groups; traverse them back into the same name instead
                # of crashing on the group (our own writer produced
                # files the reader could not read back).
                if not isinstance(group, h5py.Group):
                    if prefix:
                        _record(
                            result.gap_analysis,
                            Severity.UNSUPPORTED_NONBLOCK,
                            "fields",
                            "field_data",
                            f"Stored fields entry {prefix!r} is not a group",
                        )
                    return
                if depth > _MAX_DEPTH:
                    _record(
                        result.gap_analysis,
                        Severity.UNSUPPORTED_NONBLOCK,
                        "fields",
                        "field_data",
                        "Stored fields are nested too deeply; excess dropped",
                    )
                    return
                for key in group:
                    if len(fields) + len(seen_fields) > _MAX_ITEMS:
                        return
                    node = group[key]
                    name = f"{prefix}{key}" if not prefix else f"{prefix}/{key}"
                    if len(name) > _MAX_TEXT_CHARS:
                        continue
                    if isinstance(node, h5py.Group):
                        collect_fields(node, name, depth + 1)
                        continue
                    if not isinstance(node, h5py.Dataset):
                        continue
                    if node.size > _MAX_FIELD_ELEMENTS:
                        _record(
                            result.gap_analysis,
                            Severity.UNSUPPORTED_NONBLOCK,
                            "fields",
                            "field_data",
                            f"Dropped oversized stored field {name!r}",
                        )
                        continue
                    data = np.asarray(node[()])
                    try:
                        field_name, arr = _validate_field(name, data)
                    except (TypeError, ValueError) as exc:
                        _record(
                            result.gap_analysis,
                            Severity.UNSUPPORTED_NONBLOCK,
                            "fields",
                            "field_data",
                            f"Dropped stored field: {_safe_text(exc)}",
                        )
                        continue
                    if field_name in seen_fields:
                        _record(
                            result.gap_analysis,
                            Severity.UNSUPPORTED_NONBLOCK,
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

        _record(
            result.gap_analysis,
            Severity.SUPPORTED,
            "schema",
            "cfdx_h5",
            f"Normalised CFDX HDF5 container: {path.name}",
        )
        _record_missing_data(result)
        return result


def _load_gap_json(text: str, gap: GapAnalysis) -> None:
    """Load stored gap findings; malformed entries are reported, not fatal.

    The stored JSON is untrusted: deeply nested JSON raised
    RecursionError, non-text fields were stringified into findings
    (``"None"``, ``"[]"``), a surrogate category made the reports
    unwritable, and a finding past the text/findings caps crashed the
    reader on the very report it was recording.
    """
    if type(text) is not str:
        _record(
            gap,
            Severity.UNSUPPORTED_NONBLOCK,
            "schema",
            "gap_report_json",
            "Stored gap report is not text",
        )
        return
    try:
        data = json.loads(text)
    except (json.JSONDecodeError, RecursionError, ValueError) as exc:
        _record(
            gap,
            Severity.UNSUPPORTED_NONBLOCK,
            "schema",
            "gap_report_json",
            f"Cannot parse stored gap report: {_safe_text(exc, 8192)}",
        )
        return
    findings = data.get("findings", []) if type(data) is dict else None
    if type(findings) is not list:
        _record(
            gap,
            Severity.UNSUPPORTED_NONBLOCK,
            "schema",
            "gap_report_json",
            "Stored gap report is not a findings object",
        )
        return
    malformed = 0
    dropped = 0
    dropped_blocking = False
    for item in findings:
        if type(item) is not dict:
            malformed += 1
            continue
        values = {}
        valid = True
        for key, limit in (
            ("category", _MAX_TEXT_CHARS),
            ("feature", _MAX_TEXT_CHARS),
            ("detail", _MAX_DETAIL_CHARS),
            ("suggestion", _MAX_TEXT_CHARS),
        ):
            value = item.get(key, "")
            if type(value) is not str:
                valid = False
                break
            try:
                value.encode("utf-8")
            except UnicodeEncodeError:
                valid = False
                break
            # Truncate to the finding bounds instead of dropping the
            # finding (a dropped blocking finding must not turn the
            # stored report into a success).
            values[key] = _safe_text(value, limit)
        if not valid:
            malformed += 1
            continue
        raw_severity = item.get("severity", "unavailable")
        try:
            severity = (
                Severity(raw_severity)
                if type(raw_severity) is str
                else Severity.UNAVAILABLE
            )
        except ValueError:
            severity = Severity.UNAVAILABLE
        if not _record(
            gap,
            severity,
            values["category"] or "unknown",
            values["feature"] or "unknown",
            values["detail"],
            values["suggestion"],
        ):
            dropped += 1
            dropped_blocking = dropped_blocking or (
                severity is Severity.UNSUPPORTED_BLOCK
            )
    if malformed:
        _record(
            gap,
            Severity.UNSUPPORTED_NONBLOCK,
            "schema",
            "gap_report_json",
            f"Dropped {malformed} malformed stored gap finding(s)",
        )
    if dropped:
        _record(
            gap,
            Severity.UNSUPPORTED_BLOCK
            if dropped_blocking
            else Severity.UNSUPPORTED_NONBLOCK,
            "schema",
            "gap_report_json",
            f"Dropped {dropped} stored gap finding(s) at the "
            f"{_MAX_FINDINGS} findings cap",
        )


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
    name = _clean_text(name, "converter name", limit=_MAX_SOLVER_CHARS).strip().lower()
    if not name:
        raise ValueError("converter name must not be empty")
    if not (
        isinstance(converter_class, type)
        and issubclass(converter_class, SolverConverter)
    ):
        raise TypeError(
            "converter_class must be a SolverConverter subclass, "
            f"got {_type_name(converter_class)}"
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
            "converter class must subclass SolverConverter, "
            f"got {_type_name(solver_name)}"
        )
    if type(solver_name) is not str:
        raise TypeError(f"solver name must be a string, got {_type_name(solver_name)}")
    key = solver_name.strip().lower()
    if len(key) > _MAX_SOLVER_CHARS:
        raise ValueError(
            f"Unknown solver converter: {_safe_text(key, _MAX_SOLVER_CHARS)!r}. "
            f"Available: {', '.join(available_converters())}"
        )
    key = _CONVERTER_ALIASES.get(key, key)
    converter_class = _CONVERTER_REGISTRY.get(key)
    if converter_class is None:
        raise ValueError(
            f"Unknown solver converter: {_safe_text(key, _MAX_SOLVER_CHARS)!r}. "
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
        found: set[str] = set()
        try:
            for index, entry in enumerate(path.iterdir()):
                if index >= _MAX_ITEMS:
                    break
                if not entry.is_file():
                    continue
                lowered = entry.name.lower()
                for suffix, key in (
                    (".su2", "su2"),
                    (".cas", "fluent"),
                    (".sim", "starccm"),
                    (".xml", "saturne"),
                ):
                    if lowered.endswith(suffix):
                        found.add(key)
        except OSError:
            found = set()
        for _suffix, key in (
            (".su2", "su2"),
            (".cas", "fluent"),
            (".sim", "starccm"),
            (".xml", "saturne"),
        ):
            if key in found:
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

    if path.exists() and not path.is_file():
        # A FIFO/device would block the content sniff indefinitely.
        return None
    return _sniff_content(path)


def _sniff_content(path: Path) -> str | None:
    """Content sniffing aligned with ``pipeline.detect_adapter``.

    The previous loose checks claimed SU2 for any file starting with
    ``%`` or mentioning ``NDIME=`` in prose, Saturne for
    ``<casestudy>`` and Fluent for any parenthesised text.
    """
    if not path.is_file():
        return None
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
            f"Cannot detect solver type for: {_safe_text(str(path))}. "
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
