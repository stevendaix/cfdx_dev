"""Common interfaces for solver I/O converters.

Every external adapter implements SolverAdapter and produces a ConversionResult.
Adapters translate external solver data into the stable CFDX intermediate
representation (CaseSetup + mesh + fields + GapAnalysis report).

Corresponds to the C++ header:
  src/cfdx/io/cfdx_io/io_interface.h
"""

from __future__ import annotations

from abc import ABC, abstractmethod
from dataclasses import dataclass, field
from os import PathLike
from pathlib import Path
from typing import Any

import numpy as np

from cfdx.io.gap_analysis import GapAnalysis
from cfdx.io.schema import CaseSetup, SourceInfo


def mesh_has_points(mesh: dict | None) -> bool:
    """Check that the mesh carries finite, real XYZ coordinates.

    Accept the same flat or (n, 3) layout as the HDF5 mesh writer, but
    do not claim that cells or connectivity have been validated.
    """
    if not isinstance(mesh, dict):
        return False
    try:
        raw = mesh.get("points")
        # A masked coordinate is missing data, not a finite point:
        # np.asarray() would silently drop the mask.
        if np.ma.isMaskedArray(raw) and np.ma.is_masked(raw):
            return False
        points = np.asarray(raw)
        if points.size == 0 or points.dtype.kind not in "fiu":
            return False
        if points.ndim == 1:
            if points.size % 3:
                return False
        elif points.ndim != 2 or points.shape[1] != 3:
            return False
        with np.errstate(over="ignore", invalid="ignore"):
            return bool(np.all(np.isfinite(points.astype(np.float64, copy=False))))
    except (TypeError, ValueError, OverflowError):
        return False


def _validate_fields(name: str, value: Any) -> list[tuple[str, Any]]:
    """Field lists are copied so the caller's list is never aliased."""
    if not isinstance(value, list):
        raise TypeError(f"{name} must be list, got {type(value).__name__}")
    fields: list[tuple[str, Any]] = []
    for item in value:
        if not isinstance(item, (tuple, list)) or len(item) != 2:
            raise TypeError(f"{name} entries must be (name, data) pairs")
        field_name, data = item
        if not isinstance(field_name, str) or not field_name.strip():
            raise TypeError(f"{name} field names must be non-blank str")
        try:
            field_name.encode("utf-8")
        except UnicodeEncodeError as exc:
            raise ValueError(
                f"{name} field name is not UTF-8 encodable: {field_name!r}"
            ) from exc
        fields.append((field_name, data))
    return fields


def _validate_available_fields(value: Any) -> dict[str, list[str]]:
    if not isinstance(value, dict):
        raise TypeError(f"available_fields must be dict, got {type(value).__name__}")
    available: dict[str, list[str]] = {}
    for category, names in value.items():
        if not isinstance(category, str):
            raise TypeError("available_fields categories must be str")
        if not isinstance(names, (list, tuple)) or not all(
            isinstance(n, str) for n in names
        ):
            raise TypeError(f"available_fields[{category!r}] must be a list of str")
        # Serialised to JSON in the HDF5 attrs; reject lone surrogates
        # here instead of at write time.
        for text in (category, *names):
            try:
                text.encode("utf-8")
            except UnicodeEncodeError as exc:
                raise ValueError(
                    f"available_fields text is not UTF-8 encodable: {text!r}"
                ) from exc
        available[category] = list(names)
    return available


@dataclass
class ConversionResult:
    """Everything an adapter produces after conversion.

    Adapters populate the result by assignment after construction, so
    the field invariants are enforced on every assignment, not only in
    ``__init__``: ``success``/``has_mesh`` must never crash on a
    ``gap_report=None`` stored by a faulty adapter.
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
        if name == "source":
            if not isinstance(value, SourceInfo):
                raise TypeError(
                    f"source must be SourceInfo, got {type(value).__name__}"
                )
        elif name == "mesh":
            if value is not None and not isinstance(value, dict):
                raise TypeError(
                    f"mesh must be dict or None, got {type(value).__name__}"
                )
        elif name in ("scalar_fields", "vec_fields"):
            value = _validate_fields(name, value)
        elif name == "setup":
            if value is not None and not isinstance(value, CaseSetup):
                raise TypeError(
                    f"setup must be CaseSetup or None, got {type(value).__name__}"
                )
        elif name == "gap_report":
            if not isinstance(value, GapAnalysis):
                raise TypeError(
                    f"gap_report must be GapAnalysis, got {type(value).__name__}"
                )
        elif name == "available_fields":
            value = _validate_available_fields(value)
        elif name == "field_data_source":
            # Adapters have assigned a Path here before; the HDF5
            # writers str() it, so normalise instead of rejecting.
            if isinstance(value, PathLike):
                value = str(value)
            if not isinstance(value, str):
                raise TypeError(
                    f"field_data_source must be str, got {type(value).__name__}"
                )
            try:
                value.encode("utf-8")
            except UnicodeEncodeError as exc:
                raise ValueError(
                    f"field_data_source is not UTF-8 encodable: {value!r}"
                ) from exc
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
