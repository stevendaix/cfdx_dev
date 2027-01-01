"""Common interfaces for solver I/O converters.

Every external adapter implements SolverAdapter and produces a ConversionResult.
Adapters translate external solver data into the stable CFDX intermediate
representation (CaseSetup + mesh + fields + GapAnalysis report).

Corresponds to the C++ header:
  src/cfdx/io/cfdx_io/io_interface.h
"""

from __future__ import annotations

import unicodedata
from abc import ABC, abstractmethod
from dataclasses import dataclass, field
from os import PathLike, fspath
from pathlib import Path
from typing import Any

import numpy as np

from cfdx.io.gap_analysis import GapAnalysis
from cfdx.io.schema import CaseSetup, SourceInfo

# Bounds aligned with the io schema (text 4096, collections 100_000)
# and the mesh-topology logical-size cap (100M elements): an adapter
# result is a bounded intermediate representation, not a copy of an
# unbounded input, and validation must not allocate in proportion to
# a hostile logical size (e.g. a broadcast points array).
_MAX_TEXT_CHARS = 4096
_MAX_ITEMS = 100_000
_MAX_POINT_ELEMENTS = 100_000_000
_SCAN_BLOCK_ELEMENTS = 65_536

_FIELDS = frozenset(
    {
        "source",
        "mesh",
        "scalar_fields",
        "vec_fields",
        "setup",
        "gap_report",
        "available_fields",
        "field_data_source",
    }
)


def _type_name(value: object) -> str:
    name = type(value).__name__
    if type(name) is str and len(name) <= 64 and name.isprintable():
        return name
    return "object"


def _check_text(value: Any, label: str, *, allow_empty: bool = False) -> str:
    """Exact, bounded, clean text: no subclass hooks, no log forging.

    A str subclass can hook encode()/strip() and crash (or lie) long
    after assignment; control/format characters forge log and report
    lines; a lone surrogate crashes the UTF-8 HDF5/JSON write. The
    value itself is never echoed: it can be arbitrarily long.
    """
    if type(value) is not str:
        raise TypeError(f"{label} must be str, got {_type_name(value)}")
    if len(value) > _MAX_TEXT_CHARS:
        raise ValueError(f"{label} exceeds {_MAX_TEXT_CHARS} characters")
    if not value.strip() and not (allow_empty and value == ""):
        raise TypeError(f"{label} must be non-blank str")
    if any(unicodedata.category(char) in ("Cc", "Cf", "Zl", "Zp") for char in value):
        raise ValueError(f"{label} must not contain control or format characters")
    try:
        value.encode("utf-8")
    except UnicodeEncodeError as exc:
        raise ValueError(f"{label} is not UTF-8 encodable") from exc
    return value


def mesh_has_points(mesh: dict | None) -> bool:
    """Check that the mesh carries finite, real XYZ coordinates.

    Accept the same flat or (n, 3) layout as the HDF5 mesh writer, but
    do not claim that cells or connectivity have been validated.
    Fail closed (False, never raise) on hostile containers: a dict or
    list subclass, a masked array (np.asarray would silently drop
    the mask) or a custom ``__array__`` object is not a point cloud
    this predicate can trust. The finiteness scan is chunked and the
    logical size capped, so a broadcast array cannot force an
    allocation proportional to its logical size; longdouble values
    are checked in their own precision, not via a float64 cast that
    overflows finite coordinates to inf.
    """
    if type(mesh) is not dict:
        return False
    raw = mesh.get("points")
    try:
        if type(raw) is np.ndarray:
            points = raw
        elif type(raw) in (list, tuple):
            points = np.asarray(raw)
        else:
            return False
        if points.size == 0 or points.size > _MAX_POINT_ELEMENTS:
            return False
        if points.dtype.kind not in "fiu":
            return False
        if points.ndim == 1:
            if points.size % 3:
                return False
        elif points.ndim != 2 or points.shape[1] != 3:
            return False
        if points.dtype.kind in "iu":
            return True
        rows = max(1, _SCAN_BLOCK_ELEMENTS // 3)
        with np.errstate(over="ignore", invalid="ignore"):
            if points.ndim == 1:
                for start in range(0, points.size, _SCAN_BLOCK_ELEMENTS):
                    block = points[start : start + _SCAN_BLOCK_ELEMENTS]
                    if not np.all(np.isfinite(block)):
                        return False
            else:
                for start in range(0, points.shape[0], rows):
                    if not np.all(np.isfinite(points[start : start + rows])):
                        return False
        return True
    except Exception:  # noqa: BLE001 - hostile hook, fail closed
        return False


def _validate_fields(name: str, value: Any) -> list[tuple[str, Any]]:
    """Field lists are copied so the caller's list is never aliased."""
    if type(value) is not list:
        raise TypeError(f"{name} must be list, got {_type_name(value)}")
    if len(value) > _MAX_ITEMS:
        raise ValueError(f"{name} exceeds {_MAX_ITEMS} entries")
    fields: list[tuple[str, Any]] = []
    for item in value:
        if type(item) not in (tuple, list) or len(item) != 2:
            raise TypeError(f"{name} entries must be (name, data) pairs")
        field_name, data = item
        fields.append((_check_text(field_name, f"{name} field name"), data))
    return fields


def _validate_available_fields(value: Any) -> dict[str, list[str]]:
    if type(value) is not dict:
        raise TypeError(f"available_fields must be dict, got {_type_name(value)}")
    if len(value) > _MAX_ITEMS:
        raise ValueError(f"available_fields exceeds {_MAX_ITEMS} entries")
    available: dict[str, list[str]] = {}
    total = 0
    for category, names in value.items():
        category = _check_text(category, "available_fields category")
        if type(names) not in (list, tuple):
            raise TypeError("available_fields values must be a list of str")
        total += len(names)
        if total > _MAX_ITEMS:
            raise ValueError(f"available_fields exceeds {_MAX_ITEMS} entries")
        available[category] = [
            _check_text(item, "available_fields name") for item in names
        ]
    return available


@dataclass
class ConversionResult:
    """Everything an adapter produces after conversion.

    Adapters populate the result by assignment after construction, so
    the field invariants are enforced on every assignment, not only in
    ``__init__``: ``success``/``has_mesh`` must never crash on a
    ``gap_report=None`` stored by a faulty adapter. A GapAnalysis or
    mesh-dict subclass is snapshotted into the exact type on
    assignment (preserving validated findings): a subclass can hook
    has_blocking()/get() and crash or lie after validation, while
    the pipeline contract is that assignment itself does not fail
    for a subclass. Unknown attributes are rejected so a misspelled
    assignment cannot silently drop data.
    """

    source: SourceInfo
    mesh: dict | None = None  # dict with points/cells
    scalar_fields: list[tuple[str, np.ndarray]] = field(default_factory=list)
    vec_fields: list[tuple[str, np.ndarray]] = field(default_factory=list)
    setup: CaseSetup | None = None
    gap_report: GapAnalysis = field(default_factory=GapAnalysis)
    available_fields: dict[str, list[str]] = field(default_factory=dict)
    field_data_source: str = ""

    def __setattr__(self, name: str, value: Any) -> None:
        if name not in _FIELDS:
            shown = name if type(name) is str and len(name) <= 64 else "<field>"
            raise AttributeError(f"ConversionResult has no field {shown!r}")
        if name == "source":
            if not isinstance(value, SourceInfo):
                raise TypeError(f"source must be SourceInfo, got {_type_name(value)}")
        elif name == "mesh":
            if value is not None and not isinstance(value, dict):
                raise TypeError(f"mesh must be dict or None, got {_type_name(value)}")
            # Snapshot into an exact dict so a subclass get() hook or
            # later caller mutation cannot rewrite the result.
            if value is not None:
                try:
                    value = dict(value)
                except Exception as exc:
                    raise TypeError("mesh dict is not readable") from exc
        elif name in ("scalar_fields", "vec_fields"):
            value = _validate_fields(name, value)
        elif name == "setup":
            if value is not None and not isinstance(value, CaseSetup):
                raise TypeError(
                    f"setup must be CaseSetup or None, got {_type_name(value)}"
                )
        elif name == "gap_report":
            if not isinstance(value, GapAnalysis):
                raise TypeError(
                    f"gap_report must be GapAnalysis, got {_type_name(value)}"
                )
            if type(value) is not GapAnalysis:
                # Snapshot validated findings into the exact type,
                # bypassing any subclass hook (unbound call).
                try:
                    findings = GapAnalysis._validated(value)
                except Exception as exc:
                    raise TypeError("gap_report findings are not readable") from exc
                if len(findings) > _MAX_ITEMS:
                    raise ValueError(f"gap_report exceeds {_MAX_ITEMS} findings")
                exact = GapAnalysis()
                exact._findings.extend(findings)
                value = exact
        elif name == "available_fields":
            value = _validate_available_fields(value)
        elif name == "field_data_source":
            # Adapters have assigned a Path here before; normalise via
            # os.fspath (str() on a generic PathLike stores the object
            # repr, address included) instead of rejecting.
            if type(value) is not str and isinstance(value, PathLike):
                try:
                    value = fspath(value)
                except Exception as exc:
                    raise TypeError("field_data_source path is not readable") from exc
            value = _check_text(value, "field_data_source", allow_empty=True)
        object.__setattr__(self, name, value)

    @property
    def success(self) -> bool:
        return not self.gap_report.has_blocking()

    @property
    def has_mesh(self) -> bool:
        return mesh_has_points(self.mesh)


class SolverAdapter(ABC):
    """Abstract base class for all solver adapters.

    Each external solver provides a concrete adapter. Adapters never touch
    CFDX numerical-core internals; they only populate the common CFDX
    representation (mesh, CaseSetup, fields, GapAnalysis).
    """

    @property
    @abstractmethod
    def solver_name(self) -> str:
        """Return the solver name, e.g. 'Fluent'."""
        ...

    @property
    @abstractmethod
    def format_name(self) -> str:
        """Return the format name, e.g. 'cas_dat'."""
        ...

    @abstractmethod
    def convert(self, case_path: str | Path, result: ConversionResult) -> bool:
        """Parse the source files and populate result.

        Returns True if the conversion completed without blocking
        incompatibilities.
        """
        ...

    def import_results(self, results_path: str, result: ConversionResult) -> bool:
        """Optional: results-only import (after mesh already loaded)."""
        return False

    def detect_source(self, case_path: str, info: SourceInfo) -> bool:
        """Detect solver version and source info. Default: not implemented."""
        return False
