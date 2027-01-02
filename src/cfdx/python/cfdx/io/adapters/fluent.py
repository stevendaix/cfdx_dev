"""Fluent legacy ASCII .cas/.dat adapter for CFDX I/O.

Parses the S-expression format used in Fluent legacy ASCII case files:
  - Section 1:  Header (string tags)
  - Section 2:  Nodes (coordinates)
  - Section 3:  Face nodes (connectivity, variable-length per face)
  - Section 4:  Faces (owner/neighbour cell per face)
  - Section 5:  Cells (cell-to-node connectivity)
  - Section 31: Boundary conditions (zone + BC type)
  - Section 39: Materials (name, density, viscosity, etc.)
  - Section 45: Cell zone conditions
  - Section 48: Model settings (turbulence, transient, schemes)

S-expr format: top-level `(id n_values ...data...)` groups; data may
span multiple lines. Nested parens are tracked for correctness.

Also supports HDF5-based .cas.h5 files via pyfluent's CaseFile reader
(no Fluent license required — uses h5py directly for mesh extraction).

.. warning::
    ``.cas.h5`` import is **surface / metadata only**.  The pyfluent
    ``CaseFile`` reader exposes 2-D face-zone (surface) connectivity and
    RP-variable metadata, but does NOT provide 3-D volumetric cell
    connectivity.  This adapter therefore imports surface vertices,
    boundary zones, materials, and physics metadata, but refuses to
    fabricate volume cells from surface connectivity.  Volumetric mesh
    topology is reported as ``unsupported_blocking`` in the gap report
    until proper volumetric reconstruction is demonstrated.  For full
    volumetric meshes, use the legacy ASCII ``.cas`` reader
    (``parse_cas``) or export to CGNS/VTK from Fluent.

Corresponds to the C++ header:
  src/cfdx/io/fluent/fluent_adapter.h
"""

from __future__ import annotations

import math
import os
import re
import stat
import unicodedata
import warnings
from pathlib import Path

import numpy as np

from cfdx.io.gap_analysis import GapAnalysis
from cfdx.io.interfaces import (
    ConversionResult,
    SolverAdapter,
    SourceInfo,
)
from cfdx.io.mapping_rules import MappingRules
from cfdx.io.schema import (
    BoundarySpec,
    CaseSetup,
    MaterialSpec,
)

# Bounds aligned with the neighbouring io modules (schema/converter:
# path/text 4096, collections 100_000, point/field elements
# 100_000_000). The .cas is a whole-file ASCII parse, so it gets a
# generous but finite byte cap instead of an unbounded read.
_MAX_PATH_CHARS = 4096
_MAX_TEXT_CHARS = 4096
_MAX_ITEMS = 100_000
_MAX_DIR_ENTRIES = 100_000
_MAX_CASE_FILE_BYTES = 512 * 1024 * 1024
_MAX_POINT_ELEMENTS = 100_000_000
_MAX_FIELD_ELEMENTS = 100_000_000
_MAX_TOKEN_CHARS = 128
_MAX_INT_DIGITS = 18
_MAX_GAP_FINDINGS = 99_980
_UNCLEAN_CATEGORIES = frozenset({"Cc", "Cf", "Cs", "Zl", "Zp"})
_PATH_TYPES = frozenset({Path, type(Path())})


def _type_name(value: object) -> str:
    name = type(value).__name__
    if type(name) is str and len(name) <= 64 and name.isprintable():
        return name
    return "object"


def _is_clean_text(raw: object, limit: int = _MAX_TEXT_CHARS) -> bool:
    """Text the setup schema can store and a report can print."""
    return (
        type(raw) is str
        and len(raw) <= limit
        and not any(unicodedata.category(char) in _UNCLEAN_CATEGORIES for char in raw)
    )


def _checked_path(path: str | Path, name: str = "case_path") -> Path:
    """Resolve a path argument exactly once, fail closed.

    Exact text only: ``str(123)``/``str(b'x')`` would silently turn a
    wrong-typed argument into a literal path, and a ``str`` subclass
    can hook the operations ``Path`` performs on it. ``~`` expansion
    is re-checked: the expanded path is what gets stored. The value
    is never echoed: it can be arbitrarily long.
    """
    if type(path) is str:
        raw = path
    elif isinstance(path, os.PathLike):
        try:
            raw = os.fspath(path)
        except Exception:  # noqa: BLE001 - hostile hook, fail closed
            raise TypeError(
                f"{name} must be a string or path, got {_type_name(path)}"
            ) from None
        if type(raw) is not str:
            raise TypeError(f"{name} must be a text path, not bytes")
    else:
        raise TypeError(f"{name} must be a string or path, got {_type_name(path)}")
    if not raw.strip():
        raise ValueError(f"{name} must not be empty")
    if len(raw) > _MAX_PATH_CHARS:
        raise ValueError(f"{name} exceeds {_MAX_PATH_CHARS} characters")
    if not _is_clean_text(raw, _MAX_PATH_CHARS):
        raise ValueError(f"{name} contains control or format characters")
    try:
        expanded = str(Path(raw).expanduser())
    except (OSError, RuntimeError):
        raise ValueError(f"{name} cannot be expanded") from None
    if len(expanded) > _MAX_PATH_CHARS or not _is_clean_text(expanded, _MAX_PATH_CHARS):
        raise ValueError(f"{name} is not representable in the case setup")
    return Path(expanded)


def _representable(path: Path) -> bool:
    """A derived path (suffix swapped, sibling name) that can be stored."""
    return _is_clean_text(str(path), _MAX_PATH_CHARS)


def _safe_name(name: str) -> str:
    """A path/name that can always enter a gap detail."""
    return "".join(
        char
        if unicodedata.category(char) not in _UNCLEAN_CATEGORIES
        else f"\\u{ord(char):04x}"
        for char in name
    )[:_MAX_TEXT_CHARS]


def _bounded_error(exc: BaseException) -> str:
    """Bounded, sanitised error text for gap details."""
    try:
        text = str(exc)
    except Exception:  # noqa: BLE001 - untrusted __str__
        text = _type_name(exc)
    cleaned = "".join(
        char
        if unicodedata.category(char) not in _UNCLEAN_CATEGORIES
        else f"\\u{ord(char):04x}"
        for char in text[:1024]
    )
    return cleaned if len(text) <= 1024 else cleaned[:1023] + "…"


def _record(gap: GapAnalysis, method: str, *args: str) -> bool:
    """Record a finding; recording must never itself crash the adapter.

    A gap report already at the findings cap (reused result, or tens
    of thousands of zones) used to make the recording raise
    ``ValueError`` and lose the conversion entirely.
    """
    try:
        getattr(gap, method)(*args)
    except (AttributeError, TypeError, ValueError):
        return False
    return True


def _probe(path: Path, method: str) -> bool:
    # A component longer than the filesystem limit raises
    # ENAMETOOLONG from stat instead of answering False.
    try:
        return bool(getattr(path, method)())
    except OSError:
        return False


def _read_bounded_text(path: Path, max_bytes: int, label: str) -> str:
    """Bounded regular-file text read, fail closed with ``ValueError``.

    Only regular files are read: opening a FIFO/device would block
    forever waiting for a writer (a FIFO ``.cas`` used to hang
    ``convert()``). The file is never loaded past ``max_bytes`` and
    must be valid UTF-8 (a BOM is tolerated): silently replacing
    undecodable bytes used to invent zone and material names.
    """
    if type(path) not in _PATH_TYPES:
        raise TypeError(f"{label} path must be a Path, got {_type_name(path)}")
    if not _probe(path, "is_file"):
        raise ValueError(
            f"Cannot read {label} {_safe_name(str(path))}: "
            "missing or not a regular file"
        )
    try:
        with path.open("rb") as stream:
            if not stat.S_ISREG(os.fstat(stream.fileno()).st_mode):
                raise ValueError(
                    f"Cannot read {label} {_safe_name(str(path))}: not a regular file"
                )
            raw = stream.read(max_bytes + 1)
    except OSError as exc:
        raise ValueError(
            f"Cannot read {label} {_safe_name(str(path))}: {_bounded_error(exc)}"
        ) from None
    if len(raw) > max_bytes:
        raise ValueError(f"{label} {_safe_name(str(path))} exceeds {max_bytes} bytes")
    try:
        return raw.decode("utf-8-sig")
    except UnicodeDecodeError:
        raise ValueError(
            f"{label} {_safe_name(str(path))} is not valid UTF-8 text"
        ) from None


def _scan_dir(path: Path, patterns: tuple[str, ...]) -> tuple[list[Path], bool]:
    """Bounded directory scan for candidate files, in pattern order.

    Returns ``(candidates, truncated)``. Only regular files with
    representable names are candidates: a FIFO ``*.cas`` used to be
    picked first and then block the read forever (hiding a valid
    sibling), and an unbounded glob over a hostile directory never
    terminated usefully.
    """
    grouped: dict[str, list[Path]] = {pattern: [] for pattern in patterns}
    truncated = False
    try:
        count = 0
        for entry in path.iterdir():
            count += 1
            if count > _MAX_DIR_ENTRIES:
                truncated = True
                break
            name = entry.name
            if not _is_clean_text(name):
                continue
            for pattern in patterns:
                if name.endswith(pattern[1:]) and len(name) > len(pattern) - 1:
                    if _representable(entry) and _probe(entry, "is_file"):
                        grouped[pattern].append(entry)
                    break
    except OSError:
        return [], truncated
    candidates: list[Path] = []
    for pattern in patterns:
        candidates.extend(sorted(grouped[pattern]))
    return candidates, truncated


def _checked_text(value: object, what: str) -> str:
    """A stored name/type: exact, bounded, clean, non-blank text.

    Checked here so a long/control-character zone or material name
    is a clean ``ValueError`` instead of a raw pydantic
    ``ValidationError`` echoing the unbounded input.
    """
    if type(value) is not str or not value.strip() or not _is_clean_text(value):
        raise ValueError(f"invalid Fluent {what}")
    return value


def _try_pyfluent() -> bool:
    """Check if pyfluent CaseFile reader is available (no license needed for .cas.h5)."""
    try:
        from ansys.fluent.core.filereader.case_file import CaseFile  # noqa: F401

        return True
    except ImportError:
        return False
    except AttributeError as exc:
        # An installed but ABI/API-incompatible PyFluent/ansys-units package
        # may fail during module initialization. Keep ASCII case support
        # importable; the dedicated dependency-compatibility test must still
        # fail on CI if PyFluent is installed but broken.
        warnings.warn(
            f"PyFluent installed but incompatible with its dependencies: {exc}",
            RuntimeWarning,
            stacklevel=2,
        )
        return False


def _rp_flag(rp_vars: dict, key: str) -> bool:
    # Only a real boolean True enables a model; a truthy string such
    # as "false" must not switch turbulence on.
    return rp_vars.get(key) is True


def _infer_turbulence_model(rp_vars: dict) -> str:
    """Infer Fluent turbulence model from RP variables."""
    if type(rp_vars) is not dict:
        raise TypeError("Fluent RP variables must be a dict")
    if _rp_flag(rp_vars, "rp-sa?"):
        return "sa"
    if _rp_flag(rp_vars, "rp-ke?"):
        if _rp_flag(rp_vars, "ke-realizable?"):
            return "ke-realizable-viscous"
        if _rp_flag(rp_vars, "rng-ke-on?"):
            return "rng-ke"
        return "ke-standard-viscous"
    if _rp_flag(rp_vars, "rp-kw?"):
        if _rp_flag(rp_vars, "kw-sst-on?"):
            return "k-omega-sst"
        if _rp_flag(rp_vars, "kw-bsl-on?"):
            return "bsl-ke"
        return "kw-standard-viscous"
    if _rp_flag(rp_vars, "rp-les?"):
        return "les"
    return "laminar"


def _infer_zone_type(name: str) -> str:
    """Infer Fluent boundary zone type from surface name.

    Token-based: "asymmetric" is not symmetry, and a wall token wins
    over inlet/outlet ("inlet_wall" is a wall).
    """
    if type(name) is not str:
        raise TypeError(f"surface name must be str, got {_type_name(name)}")
    tokens = [t for t in re.split(r"[^a-z0-9]+", name.lower()) if t]
    token_set = set(tokens)
    if "wall" in token_set:
        return "wall"
    if "inlet" in token_set:
        return "velocity-inlet"
    if "outlet" in token_set:
        return "pressure-outlet"
    if token_set & {"sym", "symmetry"}:
        return "symmetry"
    if "interior" in token_set:
        return "interior"
    if "periodic" in token_set:
        return "periodic"
    if "farfield" in token_set or {"far", "field"} <= token_set:
        return "pressure-far-field"
    return "wall"


def _rp_number(rp_vars: dict, key: str, default: float) -> float:
    if type(rp_vars) is not dict:
        raise TypeError("Fluent RP variables must be a dict")
    value = rp_vars.get(key, default)
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        raise TypeError(f"invalid Fluent RP variable {key}")
    result = float(value)
    if not math.isfinite(result):
        raise ValueError(f"invalid Fluent RP variable {key}")
    return result


# Fluent zone type → (zone_type_string, ZoneType)
_FLUENT_ZONE_TYPES: dict[int, str] = {
    0: "interior",
    1: "velocity-inlet",
    2: "pressure-inlet",
    3: "pressure-outlet",
    4: "wall",
    5: "symmetry",
    6: "periodic",
    7: "exterior",
    8: "internal",
    9: "mass-outflow",
    10: "pressure-far-field",
    11: "outlet-vent",
    12: "overset",
    13: "degenerate",
    14: "slip-wall",
}

# Section name → section ID
_FLUENT_SECTIONS: dict[int, str] = {
    1: "header",
    2: "nodes",
    3: "face_nodes",
    4: "faces",
    5: "cells",
    31: "boundary_zones",
    39: "materials",
    45: "cell_zone_conditions",
    48: "model_settings",
    64: "custom_functions",
}


class FluentAdapter(SolverAdapter):
    solver_name = "Fluent"
    format_name = "cas_dat"

    def __init__(self, rules: MappingRules | None = None) -> None:
        if rules is not None and type(rules) is not MappingRules:
            # A wrong-typed rules object used to be accepted here (a
            # falsy one silently replaced by the defaults); exact type
            # only, like the neighbouring adapters.
            raise TypeError(
                f"rules must be a MappingRules or None, got {_type_name(rules)}"
            )
        self.rules = rules if rules is not None else MappingRules.load_default()
        self._reset_state()

    def _reset_state(self) -> None:
        self.setup = CaseSetup(source=SourceInfo(solver="Fluent", format="cas_dat"))
        self._points: list[list[float]] = []
        self._face_nodes: list[list[int]] = []
        self._face_owner: list[int] = []
        self._face_neighbour: list[int] = []
        self._cell_nodes: list[list[int]] = []
        self._zones: list[dict] = []
        self._materials: list[dict] = []
        self._model_settings: list[str] = []

    def _checked_rules(self) -> None:
        if type(self.rules) is not MappingRules:
            raise TypeError(
                f"rules must be a MappingRules, got {_type_name(self.rules)}"
            )

    @staticmethod
    def _checked_result(result: ConversionResult) -> None:
        # Exact type only: a subclass can hook assignment and leak
        # its own error instead of recording the conversion.
        if type(result) is not ConversionResult:
            raise TypeError(
                f"result must be a ConversionResult, got {_type_name(result)}"
            )

    def detect_source(self, case_path: str | Path, info: SourceInfo) -> bool:
        if type(info) is not SourceInfo:
            raise TypeError(f"info must be a SourceInfo, got {_type_name(info)}")
        p = _checked_path(case_path)

        def claim_h5(h5: Path) -> bool:
            if not _representable(h5) or not _probe(h5, "is_file"):
                return False
            if not _try_pyfluent():
                return False
            case_name = (
                h5.name[: -len(".cas.h5")]
                if h5.name.lower().endswith(".cas.h5")
                else h5.name[: -len(".cas_h5")]
                if h5.name.lower().endswith(".cas_h5")
                else h5.stem
            )
            if not _is_clean_text(case_name) or not case_name.strip():
                return False
            if not _representable(h5.parent):
                return False
            info.solver = "Fluent"
            info.format = "cas_h5"
            info.case_path = str(h5.parent)
            info.case_name = case_name
            info.version = "hdf5"
            return True

        def derived(suffix: str) -> Path | None:
            try:
                candidate = p.with_suffix(suffix)
            except ValueError:
                return None
            return candidate if _representable(candidate) else None

        lower_name = p.name.lower()
        if lower_name.endswith((".cas.h5", ".cas_h5")):
            return claim_h5(p)
        scan_truncated = False
        if _probe(p, "is_dir"):
            h5_candidates, truncated_h5 = _scan_dir(p, ("*.cas.h5", "*.cas_h5"))
            for h5 in h5_candidates:
                if claim_h5(h5):
                    return True
            cas_candidates, truncated_cas = _scan_dir(p, ("*.cas", "*.CAS"))
            scan_truncated = truncated_h5 or truncated_cas
            cas_file = cas_candidates[0] if cas_candidates else p / "case.cas"
        elif _probe(p, "is_file") and p.suffix.lower() == ".cas":
            cas_file = p
        elif p.suffix.lower() in (".cas", ".dat"):
            cas_file = derived(".cas") or p
        else:
            cas_file = derived(".cas") or p
        if (
            scan_truncated
            or not _representable(cas_file)
            or not _probe(cas_file, "is_file")
        ):
            if _probe(p, "is_dir"):
                h5_candidates, _ = _scan_dir(p, ("*.cas.h5", "*.cas_h5"))
                for h5 in h5_candidates:
                    if claim_h5(h5):
                        return True
            else:
                h5_candidate = Path(str(p) + ".cas.h5")
                if claim_h5(h5_candidate):
                    return True
            return False
        try:
            with cas_file.open("rb") as f:
                if not stat.S_ISREG(os.fstat(f.fileno()).st_mode):
                    return False
                first = f.read(1024).decode("utf-8-sig", errors="replace")
        except OSError:
            return False
        stripped = first.lstrip(" \t\r\n\ufeff")
        if stripped.startswith("(") and (
            '"COMPILED"' in first or re.match(r"\(\s*\d+\b", stripped)
        ):
            if not _is_clean_text(cas_file.stem) or not cas_file.stem.strip():
                return False
            if not _representable(cas_file.parent):
                return False
            info.solver = "Fluent"
            info.format = "cas_dat"
            info.case_path = str(cas_file.parent)
            info.case_name = cas_file.stem
            info.version = "legacy_ascii"
            return True
        return False

    def convert(self, case_path: str | Path, result: ConversionResult) -> bool:
        self._checked_result(result)
        self._checked_rules()
        base = _checked_path(case_path)
        # A conversion never inherits setup/fields/mesh from a
        # previous conversion on the same adapter or result: stale
        # physics, fields and mesh used to survive a later conversion
        # (including a failed one) untouched.
        self._reset_state()
        result.setup = None
        result.source = SourceInfo(solver="Fluent", format="cas_dat")
        result.mesh = None
        result.scalar_fields = []
        result.vec_fields = []
        result.available_fields = {}
        result.field_data_source = ""

        cas_file = base
        dat_file = base
        h5_file: Path | None = None
        scan_truncated = False

        def derived(path: Path, suffix: str) -> Path:
            try:
                return path.with_suffix(suffix)
            except ValueError:
                return path

        if _probe(base, "is_file"):
            if base.name.lower().endswith((".cas.h5", ".cas_h5")):
                h5_file = base
                cas_file = base
            elif base.suffix.lower() == ".dat":
                cas_file = derived(base, ".cas")
                dat_file = base
            else:
                cas_file = base
                dat_file = derived(base, ".dat")
        elif _probe(base, "is_dir"):
            cas_candidates, truncated_cas = _scan_dir(base, ("*.cas", "*.CAS"))
            h5_candidates, truncated_h5 = _scan_dir(base, ("*.cas.h5", "*.cas_h5"))
            scan_truncated = truncated_cas or truncated_h5
            if cas_candidates:
                cas_file = cas_candidates[0]
                # Pair the .dat with the chosen .cas stem, never an
                # arbitrary first .dat from another case.
                dat_file = derived(cas_file, ".dat")
            elif h5_candidates:
                h5_file = h5_candidates[0]
                cas_file = h5_file
                dat_file = base / "case.dat"
            else:
                cas_file = base / "case.cas"
                dat_file = base / "case.dat"
        else:
            # Missing, FIFO or other non-regular path: derive the
            # sibling names and let the regular-file probes below
            # report the case as missing instead of opening it.
            cas_file = derived(base, ".cas")
            dat_file = derived(base, ".dat")
            h5_candidate = Path(str(base) + ".cas.h5")
            if not _probe(cas_file, "is_file") and _probe(h5_candidate, "is_file"):
                h5_file = h5_candidate

        if scan_truncated:
            _record(
                result.gap_report,
                "unsupported_blocking",
                "mesh",
                "fluent_cas",
                f"Fluent case directory scan truncated at {_MAX_DIR_ENTRIES} "
                f"entries: {_safe_name(str(base))}",
                "Point the conversion at the .cas file directly",
            )
            return False

        if h5_file is not None:
            mesh_ok = (
                self.parse_cas_h5(h5_file)
                if _representable(h5_file) and _probe(h5_file, "is_file")
                else False
            )
            if not mesh_ok:
                _record(
                    result.gap_report,
                    "unsupported_blocking",
                    "mesh",
                    "fluent_cas_h5",
                    f"Cannot parse Fluent .cas.h5 file: {_safe_name(str(h5_file))}",
                    "pyfluent CaseFile is available; see gap report for details",
                )
                return False
        else:
            try:
                mesh_ok = (
                    self.parse_cas(cas_file)
                    if _representable(cas_file) and _probe(cas_file, "is_file")
                    else False
                )
            except ValueError as exc:
                _record(
                    result.gap_report,
                    "unsupported_blocking",
                    "mesh",
                    "fluent_cas",
                    f"Cannot parse Fluent .cas file: {_safe_name(str(cas_file))}: "
                    f"{_bounded_error(exc)}",
                    "Ensure the file is a legacy ASCII Fluent .cas (not binary .cas.h5)",
                )
                return False
            if not mesh_ok:
                _record(
                    result.gap_report,
                    "unsupported_blocking",
                    "mesh",
                    "fluent_cas",
                    f"Cannot parse Fluent .cas file: {_safe_name(str(cas_file))}",
                    "Ensure the file is a legacy ASCII Fluent .cas (not binary .cas.h5)",
                )
                return False

        # Attempt results import — check for .dat.h5 alongside .cas.h5.
        # Only regular files: a FIFO .dat/.dat.h5 must never be opened.
        if h5_file is not None:
            stem = h5_file.name
            for suffix in (".cas.h5", ".cas_h5"):
                if stem.lower().endswith(suffix):
                    stem = stem[: -len(suffix)]
                    break
            h5_dat = h5_file.parent / f"{stem}.dat.h5"
            if _representable(h5_dat) and _probe(h5_dat, "is_file"):
                self.import_results(h5_dat, result)
            else:
                _record(
                    result.gap_report,
                    "unsupported_nonblocking",
                    "results",
                    "fluent_dat_h5",
                    "No .dat.h5 solution file found alongside .cas.h5",
                    "Copy the .dat.h5 file alongside the .cas.h5 for solution data import",
                )
        elif _representable(dat_file) and _probe(dat_file, "is_file"):
            self.import_results(dat_file, result)

        # Copies, not aliases: result.source used to be the adapter's
        # own object, so mutating the result rewrote adapter state.
        result.source = self.setup.source.model_copy(deep=True)
        result.setup = self.setup.model_copy(deep=True)

        # Build mesh dict — handle mixed cell types (tetra/hexa/prism/etc.)
        points_arr = (
            np.array(self._points, dtype=np.float64)
            if self._points
            else np.empty((0, 3))
        )
        cells: dict[str, np.ndarray] = {}
        if self._cell_nodes:
            type_map = {4: "tetra", 5: "pyramid", 6: "wedge", 8: "hexahedron"}
            by_type: dict[str, list[list[int]]] = {}
            skipped = 0
            for cell in self._cell_nodes:
                key = type_map.get(len(cell))
                if key:
                    by_type.setdefault(key, []).append(cell)
                else:
                    skipped += 1
            for key, cell_list in by_type.items():
                cells[key] = np.array(cell_list, dtype=np.int32)
            if skipped > 0:
                _record(
                    result.gap_report,
                    "approximated",
                    "mesh",
                    "polyhedral_cells",
                    f"Skipped {skipped} polyhedral/unknown cells",
                    "Use Fluent export to VTM or CGNS for polyhedral mesh support",
                )

        if self._points:
            result.mesh = {"points": points_arr, "cells": cells, "cell_data": {}}
            result.setup.mesh_info.n_vertices = len(self._points)
            result.setup.mesh_info.n_cells = len(self._cell_nodes)
            result.setup.mesh_info.n_faces = len(self._face_nodes)
            result.setup.mesh_info.dimension = (
                3 if any(len(p) >= 3 for p in self._points) else 2
            )

        self._populate_gap_report(result.gap_report)
        return not result.gap_report.has_blocking()

    def parse_cas(self, cas_file: str | Path) -> bool:
        self._checked_rules()
        path = _checked_path(cas_file, "cas_file")
        text = _read_bounded_text(path, _MAX_CASE_FILE_BYTES, "Fluent .cas file")
        sections = _parse_s_expressions(text)

        # Parse into locals and commit only on success: a malformed
        # file must not destroy the previous parse or leave a
        # half-parsed mesh/setup behind, and a fresh parse never
        # inherits stale physics/metadata from the previous case.
        points: list[list[float]] = []
        face_nodes: list[list[int]] = []
        face_owner: list[int] = []
        face_neighbour: list[int] = []
        cell_nodes: list[list[int]] = []
        zones: list[dict] = []
        materials: list[dict] = []
        model_settings: list[str] = []
        setup = CaseSetup(source=SourceInfo(solver="Fluent", format="cas_dat"))

        def strict_int(token: str, what: str) -> int:
            # Digit count is capped before int() so a hostile
            # 5 000-digit count is a clean parse error, not Python's
            # conversion-limit ValueError; token never echoed.
            digits = token[1:] if token[:1] in ("+", "-") else token
            if len(digits) > _MAX_INT_DIGITS or not re.fullmatch(r"[+-]?\d+", token):
                raise ValueError(f"invalid Fluent {what}")
            return int(token)

        def strict_float(token: str, what: str) -> float:
            if len(token) > _MAX_TOKEN_CHARS or not re.fullmatch(
                r"[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eEdD][+-]?\d+)?", token
            ):
                raise ValueError(f"invalid Fluent {what}")
            value = float(token.replace("D", "E").replace("d", "e"))
            if not math.isfinite(value):
                raise ValueError(f"invalid Fluent {what}")
            return value

        def node_ids(tokens: list[str], what: str) -> list[int]:
            # File ids are 1-based; 0 would become -1 and silently
            # wrap when indexing points downstream.
            ids = [strict_int(t, what) - 1 for t in tokens]
            if any(i < 0 for i in ids):
                raise ValueError(f"invalid Fluent {what}")
            if len(set(ids)) != len(ids):
                raise ValueError(f"degenerate Fluent {what}")
            return ids

        if len(sections) > _MAX_ITEMS:
            raise ValueError("too many Fluent sections")
        seen_sections: set[int] = set()
        for section_id, data_tokens in sections:
            if section_id in seen_sections:
                raise ValueError(f"duplicate Fluent section {section_id}")
            seen_sections.add(section_id)
            if section_id == 1:
                header = " ".join(data_tokens)
                if not _is_clean_text(header):
                    raise ValueError("invalid Fluent header")
                setup.source_metadata = {"header_tags": header}
            elif section_id == 2:
                if len(data_tokens) < 2:
                    raise ValueError("truncated Fluent node section header")
                n_nodes = strict_int(data_tokens[0], "node count")
                if n_nodes <= 0 or 3 * n_nodes > _MAX_POINT_ELEMENTS:
                    raise ValueError(f"invalid Fluent node count: {n_nodes}")
                coord_tokens = data_tokens[2:]
                if len(coord_tokens) != 3 * n_nodes:
                    # Truncated coordinates used to be padded with
                    # fabricated 0.0 values, extra ones ignored.
                    raise ValueError(
                        f"Fluent node section has {len(coord_tokens)} "
                        f"coordinates for {n_nodes} nodes"
                    )
                coords = [strict_float(t, "node coordinate") for t in coord_tokens]
                points = [coords[i * 3 : i * 3 + 3] for i in range(n_nodes)]
            elif section_id == 3:
                if len(data_tokens) < 2:
                    raise ValueError("truncated Fluent face-node section header")
                n_faces = strict_int(data_tokens[0], "face count")
                if n_faces < 0 or n_faces > _MAX_POINT_ELEMENTS:
                    raise ValueError(f"invalid Fluent face count: {n_faces}")
                i = 2
                for _ in range(n_faces):
                    if i >= len(data_tokens):
                        raise ValueError("truncated Fluent face-node section")
                    n_fn = strict_int(data_tokens[i], "face-node record size")
                    i += 1
                    if n_fn < 2 or n_fn > _MAX_ITEMS or i + n_fn > len(data_tokens):
                        raise ValueError(
                            f"invalid Fluent face-node record size: {n_fn}"
                        )
                    face_nodes.append(
                        node_ids(data_tokens[i : i + n_fn], "face node id")
                    )
                    i += n_fn
                if i != len(data_tokens):
                    raise ValueError("extra tokens in Fluent face-node section")
            elif section_id == 4:
                if len(data_tokens) < 2:
                    raise ValueError("truncated Fluent face section header")
                n_faces = strict_int(data_tokens[0], "face count")
                if n_faces < 0 or n_faces > _MAX_POINT_ELEMENTS:
                    raise ValueError(f"invalid Fluent face count: {n_faces}")
                i = 2
                for _ in range(n_faces):
                    if i >= len(data_tokens):
                        raise ValueError("truncated Fluent face section")
                    n_cells = strict_int(data_tokens[i], "face cell count")
                    i += 1
                    if n_cells not in (1, 2) or i + n_cells > len(data_tokens):
                        raise ValueError(f"invalid Fluent face cell count: {n_cells}")
                    owner = strict_int(data_tokens[i], "face owner") - 1
                    i += 1
                    if owner < 0:
                        raise ValueError("invalid Fluent face owner")
                    neighbour = -1
                    if n_cells == 2:
                        # Neighbour 0 in the file marks a boundary face.
                        neighbour = strict_int(data_tokens[i], "face neighbour") - 1
                        i += 1
                        if neighbour < -1 or neighbour == owner:
                            raise ValueError("invalid Fluent face neighbour")
                    face_owner.append(owner)
                    face_neighbour.append(neighbour)
                if i != len(data_tokens):
                    raise ValueError("extra tokens in Fluent face section")
            elif section_id == 5:
                if len(data_tokens) < 2:
                    raise ValueError("truncated Fluent cell section header")
                n_cells = strict_int(data_tokens[0], "cell count")
                if n_cells < 0 or n_cells > _MAX_POINT_ELEMENTS:
                    raise ValueError(f"invalid Fluent cell count: {n_cells}")
                i = 2
                for _ in range(n_cells):
                    if i >= len(data_tokens):
                        raise ValueError("truncated Fluent cell section")
                    n_cn = strict_int(data_tokens[i], "cell-node record size")
                    i += 1
                    if n_cn < 3 or n_cn > _MAX_ITEMS or i + n_cn > len(data_tokens):
                        raise ValueError(
                            f"invalid Fluent cell-node record size: {n_cn}"
                        )
                    cell_nodes.append(
                        node_ids(data_tokens[i : i + n_cn], "cell node id")
                    )
                    i += n_cn
                if i != len(data_tokens):
                    raise ValueError("extra tokens in Fluent cell section")
            elif section_id in (31, 45):
                min_fields = 6 if section_id == 31 else 5
                if len(data_tokens) < 2:
                    raise ValueError("truncated Fluent zone header")
                n_zones = strict_int(data_tokens[0], "zone count")
                fields_per_zone = strict_int(data_tokens[1], "zone field count")
                if (
                    n_zones < 0
                    or len(zones) + n_zones > _MAX_ITEMS
                    or fields_per_zone < min_fields
                    or fields_per_zone > _MAX_ITEMS
                ):
                    raise ValueError(
                        f"invalid Fluent zone header: {n_zones} zones, "
                        f"{fields_per_zone} fields"
                    )
                if len(data_tokens) != 2 + n_zones * fields_per_zone:
                    raise ValueError("malformed Fluent zone section size")
                zone_ids = {z["zone_id"] for z in zones}
                i = 2
                for _ in range(n_zones):
                    zone_id = strict_int(data_tokens[i], "zone id")
                    zone_name = _checked_text(
                        data_tokens[i + 1].strip('"'), "zone name"
                    )
                    node_type = _checked_text(data_tokens[i + 2], "zone node type")
                    elem_type = _checked_text(
                        data_tokens[i + 3].strip('"'), "zone element type"
                    )
                    n_elems = strict_int(data_tokens[i + 4], "zone element count")
                    if zone_id <= 0 or n_elems < 0 or n_elems > _MAX_POINT_ELEMENTS:
                        raise ValueError("invalid Fluent zone record")
                    if zone_id in zone_ids:
                        raise ValueError(f"duplicate Fluent zone id: {zone_id}")
                    zone_ids.add(zone_id)
                    zone: dict = {
                        "zone_id": zone_id,
                        "name": zone_name,
                        "node_type": node_type,
                        "element_type": elem_type,
                        "n_elements": n_elems,
                        "zone_type": elem_type if section_id == 31 else "cell",
                    }
                    if section_id == 31:
                        zone["zone_type_id"] = strict_int(
                            data_tokens[i + 5], "zone type id"
                        )
                    zones.append(zone)
                    i += fields_per_zone
            elif section_id == 39:
                if len(data_tokens) < 2:
                    raise ValueError("truncated Fluent material section header")
                n_mats = strict_int(data_tokens[0], "material count")
                if (
                    n_mats < 0
                    or n_mats > _MAX_ITEMS
                    or len(data_tokens) != 2 + 7 * n_mats
                ):
                    raise ValueError("malformed Fluent material section size")
                mat_names = {m["name"] for m in materials}
                i = 2
                for _ in range(n_mats):
                    mat_name = _checked_text(data_tokens[i].strip('"'), "material name")
                    mat_type = _checked_text(
                        data_tokens[i + 1].strip('"'), "material type"
                    )
                    density, viscosity, cond, cp, mw = (
                        strict_float(data_tokens[i + k], "material property")
                        for k in range(2, 7)
                    )
                    if density <= 0 or viscosity < 0 or cond < 0 or cp <= 0 or mw <= 0:
                        raise ValueError("invalid Fluent material properties")
                    if mat_name in mat_names:
                        raise ValueError("duplicate Fluent material")
                    mat_names.add(mat_name)
                    i += 7
                    materials.append(
                        {
                            "name": mat_name,
                            "type": mat_type,
                            "density": density,
                            "viscosity": viscosity,
                            "conductivity": cond,
                            "cp": cp,
                            "mw": mw,
                        }
                    )
            elif section_id == 48:
                if len(data_tokens) < 2:
                    raise ValueError("truncated Fluent model-settings header")
                if len(data_tokens) - 2 > _MAX_ITEMS:
                    raise ValueError("too many Fluent model settings")
                model_settings = list(data_tokens[2:])

        if not points:
            return False
        n_points = len(points)
        for what, records in (("face", face_nodes), ("cell", cell_nodes)):
            for record in records:
                if record and max(record) >= n_points:
                    raise ValueError(
                        f"Fluent {what} node id out of range "
                        f"({max(record)} >= {n_points} points)"
                    )
        if face_nodes and face_owner and len(face_nodes) != len(face_owner):
            raise ValueError(
                "Fluent face-node and face sections disagree on face count"
            )
        n_cells = len(cell_nodes)
        for owner, neighbour in zip(face_owner, face_neighbour):
            if n_cells and (owner >= n_cells or neighbour >= n_cells):
                raise ValueError(
                    f"Fluent face owner/neighbour out of range: "
                    f"{owner}/{neighbour} for {n_cells} cells"
                )

        setup.source.solver = "Fluent"
        setup.source.format = "cas_dat"
        setup.source.case_path = str(path)
        setup.source.case_name = _checked_text(path.stem, "case name")
        setup.source.version = "legacy_ascii"

        for mat in materials:
            setup.materials.append(
                MaterialSpec(
                    name=mat["name"],
                    density=mat["density"],
                    dynamic_viscosity=mat["viscosity"],
                    thermal_conductivity=mat["conductivity"],
                    specific_heat=mat["cp"],
                    molecular_weight=mat["mw"],
                    eos_model="ideal_gas" if mat["type"] == "constant" else "real_gas",
                )
            )

        for zone in zones:
            if zone.get("node_type") == "face":
                bc = BoundarySpec(
                    patch_name=zone["name"],
                    source_zone_name=zone["name"],
                    source_type_name=zone.get("zone_type", "unknown"),
                )
                bc.type = self.rules.map_boundary_type(zone.get("zone_type", ""))
                bc.value_type = self.rules.map_bc_value_type(zone.get("zone_type", ""))
                setup.boundary_conditions.append(bc)

        _parse_model_settings(model_settings, setup, self.rules)

        setup.mesh_info.n_vertices = len(points)
        setup.mesh_info.n_cells = len(cell_nodes)
        setup.mesh_info.n_faces = len(face_nodes)
        setup.mesh_info.dimension = 3

        self._points = points
        self._face_nodes = face_nodes
        self._face_owner = face_owner
        self._face_neighbour = face_neighbour
        self._cell_nodes = cell_nodes
        self._zones = zones
        self._materials = materials
        self._model_settings = model_settings
        self.setup = setup
        return True

    def parse_cas_h5(self, cas_h5_file: str | Path) -> bool:
        """Parse Fluent HDF5 case file (.cas.h5) using pyfluent CaseFile.

        .. warning::
            Surface / metadata import only — see module docstring.

            The CaseFile reader does NOT provide volumetric (3-D cell)
            connectivity.  This method imports surface vertices (shared
            nodes) and per-surface face-node connectivity, but does NOT
            fabricate volume cells.  ``self._cell_nodes`` is left empty.
        """
        self._checked_rules()
        path = _checked_path(cas_h5_file, "cas_h5_file")
        if not _probe(path, "is_file"):
            return False
        if not _try_pyfluent():
            return False

        try:
            from ansys.fluent.core.filereader.case_file import CaseFile
        except ImportError:
            return False

        try:
            reader = CaseFile(case_file_name=str(path))
        except Exception:  # noqa: BLE001 - pyfluent robustness (gap report)
            return False

        # Parse into locals and commit only on success: a failed
        # .cas.h5 parse must not destroy the previous parse or leave
        # a half-parsed surface mesh behind.
        points: list[list[float]] = []
        face_nodes: list[list[int]] = []
        zones: list[dict] = []
        setup = CaseSetup(source=SourceInfo(solver="Fluent", format="cas_h5"))
        try:
            mesh = reader.get_mesh()
            surface_ids = list(mesh.get_surface_ids())
            surface_names = list(mesh.get_surface_names())
            if len(surface_names) != len(surface_ids):
                raise ValueError("surface id/name count mismatch")
            if len(surface_ids) > _MAX_ITEMS:
                raise ValueError("too many Fluent surfaces")
            dim = reader.num_dimensions()
            if type(dim) is bool or dim not in (2, 3):
                raise ValueError("invalid Fluent dimension")
            dim = int(dim)

            def exact_int(value: object, what: str) -> int:
                if type(value) is bool or not isinstance(value, (int, np.integer)):
                    raise ValueError(f"invalid Fluent {what}")
                return int(value)

            # Deduplicate shared vertices across surfaces, remembering
            # each surface's local index -> global index mapping:
            # face connectivity refers to the surface-local ordering,
            # so storing it verbatim against the deduplicated points
            # pointed at the wrong vertices.
            seen: dict[tuple[float, ...], int] = {}
            local_to_global: list[list[int]] = []
            total_vertices = 0
            for sid in surface_ids:
                v = mesh.get_vertices(exact_int(sid, "surface id"))
                raw = np.asarray(v)
                if raw.dtype.kind not in "fiu" or raw.size % dim:
                    raise ValueError("invalid Fluent surface vertices")
                total_vertices += raw.size
                if total_vertices > _MAX_POINT_ELEMENTS:
                    raise ValueError("too many Fluent surface vertices")
                pts = np.asarray(v, dtype=np.float64).reshape(-1, dim)
                if not np.all(np.isfinite(pts)):
                    raise ValueError("non-finite Fluent surface vertex")
                mapping: list[int] = []
                for point in pts:
                    key = tuple(float(c) for c in point)
                    if key not in seen:
                        seen[key] = len(points)
                        pt_3d = [key[0], key[1], key[2] if dim == 3 else 0.0]
                        points.append(pt_3d)
                    mapping.append(seen[key])
                local_to_global.append(mapping)

            if not points:
                return False

            total_faces = 0
            for idx, sid in enumerate(surface_ids):
                sid_int = exact_int(sid, "surface id")
                name = _checked_text(surface_names[idx], "surface name")
                face_conn = list(mesh.get_connectivity(sid_int))
                if len(face_conn) > _MAX_POINT_ELEMENTS:
                    raise ValueError("too much Fluent surface connectivity")
                mapping = local_to_global[idx]
                n_faces = 0
                j = 0
                while j < len(face_conn):
                    n_fn = exact_int(face_conn[j], "surface face size")
                    j += 1
                    if n_fn < 2 or n_fn > _MAX_ITEMS or j + n_fn > len(face_conn):
                        raise ValueError(f"invalid Fluent surface face size: {n_fn}")
                    # pyfluent connectivity is 0-based surface-local
                    # (verified on mixing_elbow.cas.h5: max index is
                    # n_surface_points - 1 on every surface).
                    local_ids = [
                        exact_int(face_conn[j + k], "surface face node id")
                        for k in range(n_fn)
                    ]
                    j += n_fn
                    if any(i < 0 or i >= len(mapping) for i in local_ids):
                        raise ValueError("Fluent surface face node out of range")
                    global_ids = [mapping[i] for i in local_ids]
                    if len(set(global_ids)) != len(global_ids):
                        raise ValueError("degenerate Fluent surface face")
                    face_nodes.append(global_ids)
                    n_faces += 1
                    total_faces += 1
                    if total_faces > _MAX_POINT_ELEMENTS:
                        raise ValueError("too many Fluent surface faces")
                zones.append(
                    {
                        "zone_id": sid_int,
                        "name": name,
                        "node_type": "face",
                        "element_type": name,
                        "n_elements": n_faces,
                        "zone_type": _infer_zone_type(name),
                        "zone_type_id": 4,
                    }
                )

            setup.source.solver = "Fluent"
            setup.source.format = "cas_h5"
            setup.source.case_path = str(path)
            setup.source.case_name = _checked_text(
                path.name[: -len(".cas.h5")]
                if path.name.lower().endswith(".cas.h5")
                else path.name[: -len(".cas_h5")]
                if path.name.lower().endswith(".cas_h5")
                else path.stem,
                "case name",
            )
            setup.source.version = "hdf5"
            precision = _checked_text(str(reader.precision()), "precision")
            iter_count = exact_int(reader.iter_count(), "iteration count")
            setup.source_metadata = {
                "precision": precision,
                "num_dimensions": str(dim),
                "iter_count": str(iter_count),
            }

            rp_vars = reader.rp_vars()
            if type(rp_vars) is not dict:
                raise TypeError("Fluent RP variables must be a dict")
            turb_model = _infer_turbulence_model(rp_vars)
            mapped = self.rules.map_turbulence(turb_model)
            setup.turbulence_model = mapped if mapped else turb_model

            if _rp_flag(rp_vars, "pseudo-transient-formulation?"):
                setup.transient = True
                setup.solver_mode = "transient"
            else:
                setup.transient = False
                setup.solver_mode = "steady"

            _parse_rp_materials(rp_vars, setup)
            _extract_cas_h5_reference_values(rp_vars, setup)
            _parse_rp_boundary_conditions(rp_vars, setup, zones, self.rules)
        except Exception:  # noqa: BLE001 - pyfluent robustness (gap report)
            return False

        setup.mesh_info.n_vertices = len(points)
        setup.mesh_info.n_cells = 0
        setup.mesh_info.n_faces = sum(z.get("n_elements", 0) for z in zones)
        setup.mesh_info.dimension = dim
        self._points = points
        self._face_nodes = face_nodes
        self._face_owner = []
        self._face_neighbour = []
        self._cell_nodes = []
        self._zones = zones
        self._materials = []
        self._model_settings = []
        self.setup = setup
        return True

    def import_results(self, dat_file: str | Path, result: ConversionResult) -> bool:
        """Import Fluent .dat.h5 solution data via pyfluent FileSession (no license needed)."""
        # Validate before any mutation: a wrong-typed path/result
        # used to record findings (or crash) before being rejected.
        self._checked_result(result)
        path = _checked_path(dat_file, "dat_file")
        if not path.name.lower().endswith(".dat.h5"):
            _record(
                result.gap_report,
                "unsupported_nonblocking",
                "results",
                "fluent_dat",
                "Legacy ASCII .dat results are not parsed natively: "
                f"{_safe_name(str(path))}",
                "Export results as .dat.h5, .cgns, .vtk, or .plt via Fluent File \u2192 Export",
            )
            return False
        if not _representable(path) or not _probe(path, "is_file"):
            _record(
                result.gap_report,
                "unsupported_nonblocking",
                "results",
                "fluent_dat_h5",
                f"Fluent .dat.h5 file not found: {_safe_name(str(path))}",
                "Provide the .dat.h5 file alongside the .cas.h5",
            )
            return False
        if not _try_pyfluent():
            _record(
                result.gap_report,
                "unsupported_nonblocking",
                "results",
                "fluent_dat_h5",
                "pyfluent not installed; cannot read .dat.h5 solution data",
                "Install ansys-fluent-core for offline result import",
            )
            return False

        try:
            from ansys.fluent.core.file_session import FileSession
            from ansys.fluent.core.filereader.data_file import DataFile  # noqa: F401
        except ImportError:
            return False

        try:
            session = FileSession()
            case_file = self.setup.source.case_path
            session.read_case(case_file)
            session.read_data(str(path))
        except Exception as e:  # noqa: BLE001 - pyfluent robustness (gap report)
            _record(
                result.gap_report,
                "unsupported_nonblocking",
                "results",
                "fluent_dat_h5",
                f"Cannot read Fluent .dat.h5 file: {_bounded_error(e)}",
                "Ensure both .cas.h5 and .dat.h5 are from the same case",
            )
            return False

        # Collect into locals and mutate the result only once the
        # whole extraction succeeded: a failure halfway used to leave
        # partial fields/available_fields behind.
        scalar_field_map = {
            "SV_P": ("pressure", "Pa"),
            "SV_T": ("temperature", "K"),
            "SV_DENSITY": ("density", "kg/m3"),
            "SV_H": ("enthalpy", "J/kg"),
            "SV_K": ("turbulent_kinetic_energy", "m2/s2"),
            "SV_O": ("turbulent_dissipation_rate", "m2/s3"),
            "SV_EPS": ("turbulent_dissipation_rate", "m2/s3"),
            "SV_NUT": ("turbulent_viscosity", "Pa*s"),
            "SV_VISCOUS_MU": ("dynamic_viscosity", "Pa*s"),
        }
        vector_field_map = {
            ("SV_U", "SV_V", "SV_W"): ("velocity", "m/s"),
        }
        new_scalars: list[tuple[str, np.ndarray]] = []
        new_vectors: list[tuple[str, np.ndarray]] = []
        findings: list[tuple[str, str, str, str]] = []
        try:
            field_data = session.fields.field_data
            scalar_fields = field_data.scalar_fields()
            vector_fields = field_data.vector_fields()
            if type(scalar_fields) is not dict or type(vector_fields) is not dict:
                raise ValueError("invalid Fluent field catalogue")
            if len(scalar_fields) > _MAX_ITEMS or len(vector_fields) > _MAX_ITEMS:
                raise ValueError("too many Fluent fields")
            available = {
                "scalar": [_checked_text(k, "field name") for k in scalar_fields],
                "vector": [_checked_text(k, "field name") for k in vector_fields],
            }
            findings.append(
                (
                    "supported",
                    "fluent_dat_h5",
                    (
                        f"Extracted {len(scalar_fields)} scalar and "
                        f"{len(vector_fields)} vector fields via pyfluent FileSession"
                    ),
                    "",
                )
            )

            phases = session._data_file.get_phases()
            if not phases:
                _record(
                    result.gap_report,
                    "unsupported_nonblocking",
                    "results",
                    "no_phases",
                    "No phases found in .dat.h5 file",
                    "Check that the data file contains solution data",
                )
                return False
            if type(phases) not in (list, tuple) or len(phases) > _MAX_ITEMS:
                raise ValueError("invalid Fluent phase list")
            phase_name = _checked_text(phases[0], "phase name")

            try:
                cell_variables = session._data_file.get_cell_variables(phase_name)
            except Exception as e:  # noqa: BLE001 - pyfluent robustness
                findings.append(
                    (
                        "unsupported_nonblocking",
                        "cell_variables",
                        f"Cannot get cell variables: {_bounded_error(e)}",
                        "Data file may not contain cell-centered solution data",
                    )
                )
                cell_variables = []
            if type(cell_variables) not in (list, tuple, set, frozenset):
                raise ValueError("invalid Fluent cell variable list")
            if len(cell_variables) > _MAX_ITEMS:
                raise ValueError("too many Fluent cell variables")

            field_data_cells = session._data_file._field_data.get(phase_name, {}).get(
                "cells", {}
            )
            import h5py

            if type(field_data_cells) not in (dict, h5py.Group):
                raise ValueError("invalid Fluent cell field data")

            def checked_array(dataset: object, what: str) -> np.ndarray:
                # Actual Fluent HDF5 fields use a group of cell-ID ranges.
                # Only one contiguous, explicitly indexed range starting at
                # ID 1 is supported here; do not guess multi-zone ordering.
                if type(dataset) is h5py.Group:
                    if len(dataset) != 1 or "1" not in dataset:
                        raise ValueError(f"unsupported Fluent {what} cell segments")
                    dataset = dataset["1"]
                    if type(dataset) is not h5py.Dataset:
                        raise ValueError(f"invalid Fluent {what} cell dataset")
                    start = np.asarray(dataset.attrs.get("minId"))
                    end = np.asarray(dataset.attrs.get("maxId"))
                    if (
                        start.size != 1
                        or end.size != 1
                        or start.dtype.kind not in "iu"
                        or end.dtype.kind not in "iu"
                        or int(start.item()) != 1
                        or int(end.item()) != dataset.size
                    ):
                        raise ValueError(f"invalid Fluent {what} cell ID range")
                if type(dataset) is h5py.Dataset and (
                    dataset.ndim != 1
                    or dataset.size > _MAX_FIELD_ELEMENTS
                    or dataset.dtype.kind not in "fiu"
                ):
                    raise ValueError(f"invalid Fluent {what} dataset shape or size")
                data = np.asarray(dataset[:])  # type: ignore[index]
                if data.dtype.kind not in "fiu" or data.ndim != 1:
                    raise ValueError(f"invalid Fluent {what} data")
                if data.size > _MAX_FIELD_ELEMENTS:
                    raise ValueError(f"Fluent {what} field too large")
                arr = np.array(data, dtype=np.float64, copy=True)
                if not np.all(np.isfinite(arr)):
                    raise ValueError(f"non-finite Fluent {what} data")
                return arr

            for fluent_name, (cfdx_name, units) in scalar_field_map.items():
                if fluent_name in cell_variables:
                    try:
                        field_dataset = field_data_cells.get(fluent_name)
                        if field_dataset is not None:
                            arr = checked_array(field_dataset, cfdx_name)
                            if arr.size > 0:
                                # SV_O/SV_EPS share a CFDX name: last
                                # wins instead of duplicate fields.
                                new_scalars = [
                                    f for f in new_scalars if f[0] != cfdx_name
                                ]
                                new_scalars.append((cfdx_name, arr))
                                findings.append(
                                    (
                                        "supported",
                                        cfdx_name,
                                        (
                                            f"Imported cell field '{fluent_name}' -> "
                                            f"'{cfdx_name}' [{units}], {arr.size} cells"
                                        ),
                                        "",
                                    )
                                )
                    except Exception as e:  # noqa: BLE001 - pyfluent robustness
                        findings.append(
                            (
                                "approximated",
                                cfdx_name,
                                (
                                    f"Failed to import cell field '{fluent_name}': "
                                    f"{_bounded_error(e)}"
                                ),
                                "Field data may be corrupted or in unexpected format",
                            )
                        )

            for (fluent_u, fluent_v, fluent_w), (
                cfdx_name,
                units,
            ) in vector_field_map.items():
                if all(f in cell_variables for f in (fluent_u, fluent_v, fluent_w)):
                    try:
                        datasets = [
                            field_data_cells.get(f)
                            for f in (fluent_u, fluent_v, fluent_w)
                        ]
                        if all(d is not None for d in datasets):
                            components = [checked_array(d, cfdx_name) for d in datasets]
                            if (
                                components[0].size
                                == components[1].size
                                == components[2].size
                                and components[0].size > 0
                            ):
                                if 3 * components[0].size > _MAX_FIELD_ELEMENTS:
                                    raise ValueError("Fluent velocity field too large")
                                vec_data = np.column_stack(components).astype(
                                    np.float64
                                )
                                new_vectors.append((cfdx_name, vec_data))
                                findings.append(
                                    (
                                        "supported",
                                        cfdx_name,
                                        (
                                            f"Imported cell vector field "
                                            f"'{fluent_u}/{fluent_v}/{fluent_w}' -> "
                                            f"'{cfdx_name}' [{units}], "
                                            f"{components[0].size} cells"
                                        ),
                                        "",
                                    )
                                )
                    except Exception as e:  # noqa: BLE001 - pyfluent robustness
                        findings.append(
                            (
                                "approximated",
                                cfdx_name,
                                (
                                    f"Failed to import cell vector field "
                                    f"'{fluent_u}/{fluent_v}/{fluent_w}': "
                                    f"{_bounded_error(e)}"
                                ),
                                "Vector component data may be corrupted or mismatched",
                            )
                        )
        except Exception as e:  # noqa: BLE001 - pyfluent robustness (gap report)
            _record(
                result.gap_report,
                "unsupported_nonblocking",
                "results",
                "fluent_dat_h5",
                f"Cannot extract Fluent .dat.h5 fields: {_bounded_error(e)}",
                "Ensure both .cas.h5 and .dat.h5 are from the same case",
            )
            return False

        # Replace same-named existing fields, keep the rest; build
        # the replacement lists before mutating the result.
        try:
            merged_scalars = [
                f
                for f in result.scalar_fields
                if f[0] not in {name for name, _ in new_scalars}
            ]
            merged_vectors = [
                f
                for f in result.vec_fields
                if f[0] not in {name for name, _ in new_vectors}
            ]
        except (TypeError, ValueError, IndexError, KeyError):
            _record(
                result.gap_report,
                "unsupported_nonblocking",
                "results",
                "fluent_dat_h5",
                "Existing result fields are not readable",
                "Provide a fresh ConversionResult",
            )
            return False
        merged_scalars.extend(new_scalars)
        merged_vectors.extend(new_vectors)
        result.scalar_fields = merged_scalars
        result.vec_fields = merged_vectors
        result.available_fields = available
        result.field_data_source = str(path)
        for method, feature, detail, suggestion in findings:
            if method == "supported":
                _record(result.gap_report, method, "results", feature, detail)
            else:
                _record(
                    result.gap_report, method, "results", feature, detail, suggestion
                )
        return True

    def _populate_gap_report(self, gap: GapAnalysis) -> None:
        # Per-zone/material/BC findings are budgeted: up to 100 000
        # zones used to overflow the gap findings cap and crash
        # convert() while recording success.
        budget = [_MAX_GAP_FINDINGS]
        truncated = [0]

        def record(method: str, *args: str) -> None:
            if budget[0] <= 0:
                truncated[0] += 1
                return
            if _record(gap, method, *args):
                budget[0] -= 1
            else:
                truncated[0] += 1

        source_version = self.setup.source.version

        if source_version == "legacy_ascii" or source_version == "cas_dat":
            self._populate_gap_report_legacy(record)
        elif source_version == "hdf5" or source_version == "cas_h5":
            self._populate_gap_report_hdf5(record)
        else:
            record(
                "unsupported_blocking",
                "mesh",
                "unknown",
                f"Unknown source version: {_safe_name(str(source_version))}",
                "Use a valid Fluent case file or install pyfluent for .cas.h5 support",
            )

        if truncated[0]:
            _record(
                gap,
                "unsupported_nonblocking",
                "features",
                "gap_report_truncated",
                f"{truncated[0]} further Fluent finding(s) omitted: gap "
                "report budget reached",
                "Reduce zones/materials, or inspect the source file directly",
            )

    def _populate_gap_report_legacy(self, record) -> None:
        record(
            "supported",
            "mesh",
            "nodes",
            f"Parsed {len(self._points)} vertices from .cas",
        )
        record(
            "supported",
            "mesh",
            "face_nodes",
            f"Parsed {len(self._face_nodes)} face-node connectivities from .cas",
        )
        record(
            "supported",
            "mesh",
            "cells",
            f"Parsed {len(self._cell_nodes)} cells from .cas",
        )

        for zone in self._zones:
            record(
                "supported",
                "boundary_zone",
                zone.get("name", "?"),
                f"Detected zone '{zone.get('name', '?')}' type={zone.get('zone_type', 'unknown')}",
            )

        for mat in self._materials:
            record(
                "supported",
                "material",
                mat["name"],
                f"Parsed material '{mat['name']}' (ρ={mat['density']}, μ={mat['viscosity']})",
            )

        for bc in self.setup.boundary_conditions:
            record(
                "supported",
                "boundary_condition",
                bc.patch_name,
                f"Mapped Fluent zone '{bc.source_zone_name}' to {bc.type.value}",
            )

        record(
            "unsupported_nonblocking",
            "features",
            "binary_cas",
            "Binary .cas.h5 format not supported (only legacy ASCII .cas)",
            "Export as legacy ASCII: File → Export → Case...",
        )
        record(
            "unsupported_nonblocking",
            "features",
            "dpm",
            "Discrete Phase Model (DPM) particles not supported",
            "Use single-phase flow for CFDX conversion",
        )
        record(
            "unsupported_nonblocking",
            "features",
            "udfs",
            "UDFs and custom field functions not supported",
            "Pre-compute and export field values via Fluent surface or volume monitor",
        )
        record(
            "unsupported_nonblocking",
            "features",
            "multiphase",
            "Multiphase models (VOF/Mixture/Eulerian) not supported",
            "Use single-phase configuration for CFDX conversion",
        )
        record(
            "unsupported_nonblocking",
            "features",
            "sliding_mesh",
            "Sliding mesh and dynamic mesh not supported",
            "Use steady-state or static mesh for CFDX conversion",
        )
        record(
            "unsupported_nonblocking",
            "features",
            "results",
            "Fluent .dat results import requires meshio or neutral export; not parsed natively",
            "Export results as .cgns, .vtk, or .plt via Fluent File → Export",
        )

    def _populate_gap_report_hdf5(self, record) -> None:
        record(
            "supported",
            "mesh",
            "nodes",
            f"Parsed {len(self._points)} vertices from .cas.h5 via pyfluent CaseFile",
        )
        record(
            "unsupported_blocking",
            "mesh",
            "volume_topology",
            f"No volumetric cell connectivity available from .cas.h5 "
            f"(extracted {len(self._cell_nodes)} volume cells, {len(self._face_nodes)} surface faces only)",
            "For volumetric mesh import, use the legacy ASCII .cas reader (parse_cas) "
            "or export the mesh to CGNS/VTK from Fluent",
        )
        for zone in self._zones:
            record(
                "supported",
                "boundary_zone",
                zone.get("name", "?"),
                f"Detected zone '{zone.get('name', '?')}' type={zone.get('zone_type', 'unknown')}",
            )
        for mat in self.setup.materials:
            record(
                "supported",
                "material",
                mat.name,
                f"Parsed material '{mat.name}' (ρ={mat.density}, μ={mat.dynamic_viscosity})",
            )
        for bc in self.setup.boundary_conditions:
            record(
                "supported",
                "boundary_condition",
                bc.patch_name,
                f"Mapped Fluent zone '{bc.source_zone_name}' to {bc.type.value}",
            )
        record(
            "supported",
            "mesh",
            "pyfluent_reader",
            "pyfluent CaseFile reader provided offline access to HDF5 mesh data",
        )
        record(
            "supported",
            "physics",
            "turbulence",
            f"Inferred turbulence model: {self.setup.turbulence_model}",
        )
        record(
            "supported",
            "physics",
            "reference_values",
            "Extracted reference length, density, velocity, temperature, pressure",
        )
        record(
            "approximated",
            "features",
            "dpm",
            "Discrete Phase Model (DPM) particles not extracted from .cas.h5 (CaseFile mesh-only reader)",
            "Export DPM data separately via Fluent surface monitors or .cgns/.vtk export",
        )
        record(
            "approximated",
            "features",
            "udfs",
            "UDFs and custom field functions not available via CaseFile (mesh-only reader)",
            "Pre-compute and export field values via Fluent surface or volume monitor",
        )
        record(
            "unsupported_nonblocking",
            "features",
            "solution_data",
            "CaseFile reader provides mesh only; no .dat.h5 solution data extracted",
            "Use FileSession or export results as .cgns, .vtk, or .plt via Fluent File → Export",
        )
        record(
            "unsupported_nonblocking",
            "features",
            "multiphase",
            "Multiphase models (VOF/Mixture/Eulerian) not supported via CaseFile",
            "Use single-phase configuration for CFDX conversion",
        )
        record(
            "unsupported_nonblocking",
            "features",
            "sliding_mesh",
            "Sliding mesh and dynamic mesh not supported via CaseFile",
            "Use steady-state or static mesh for CFDX conversion",
        )
        record(
            "unsupported_nonblocking",
            "features",
            "results",
            "Fluent .dat.h5 results import requires FileSession (license needed); not parsed natively",
            "Export results as .cgns, .vtk, or .plt via Fluent File → Export",
        )


def _parse_s_expressions(text: str) -> list[tuple[int, list[str]]]:
    """Parse top-level S-expressions from Fluent .cas ASCII text.

    Returns a list of (section_id, [tokens]).
    Each section: `(id n_values tok1 tok2 ... )`
    Tokens are split on whitespace; string literals in double quotes are kept
    as single tokens.  Unbalanced parentheses, unterminated strings and
    non-numeric section ids raise ValueError instead of silently
    dropping the section.
    """
    if type(text) is not str:
        raise TypeError(f"text must be str, got {_type_name(text)}")
    sections: list[tuple[int, list[str]]] = []
    i = 0
    n = len(text)

    while i < n:
        c = text[i]
        if c in (" ", "\t", "\n", "\r", "\ufeff"):
            i += 1
            continue
        if c == ")":
            raise ValueError("unbalanced Fluent S-expression: stray ')'")
        if c != "(":
            raise ValueError("unexpected text outside Fluent section")
        if len(sections) >= _MAX_ITEMS:
            raise ValueError("too many Fluent sections")
        depth = 1
        i += 1
        tokens: list[str] = []
        while i < n and depth > 0:
            c = text[i]
            if c == "(":
                depth += 1
                if depth > _MAX_ITEMS:
                    raise ValueError("Fluent S-expression nested too deeply")
                i += 1
            elif c == ")":
                depth -= 1
                i += 1
            elif c == '"':
                j = i + 1
                chars: list[str] = []
                while j < n and text[j] != '"':
                    if text[j] == "\\" and j + 1 < n:
                        chars.append(text[j + 1])
                        j += 2
                    else:
                        chars.append(text[j])
                        j += 1
                if j >= n:
                    raise ValueError("unterminated string in Fluent section")
                tokens.append('"' + "".join(chars) + '"')
                i = j + 1
            elif c in (" ", "\t", "\n", "\r"):
                i += 1
            else:
                j = i
                while j < n and text[j] not in '()\t\n\r" ':
                    j += 1
                tokens.append(text[i:j])
                i = j
        if depth != 0:
            raise ValueError("unbalanced Fluent S-expression: missing ')'")
        if not tokens:
            raise ValueError("invalid Fluent section id")
        section_token = tokens[0]
        digits = section_token[1:] if section_token[:1] in ("+", "-") else section_token
        if len(digits) > _MAX_INT_DIGITS or not re.fullmatch(
            r"[+-]?\d+", section_token
        ):
            raise ValueError("invalid Fluent section id")
        sections.append((int(section_token), tokens[1:]))
    return sections


_MODEL_FLAG_KEYS = {
    "ke-realizable-viscous",
    "ke-standard-viscous",
    "kw-viscous",
    "mixing-length",
    "transition-to-turbulence",
    "simple",
}


def _parse_model_settings(
    settings: list[str], setup: CaseSetup, rules: MappingRules
) -> None:
    """Parse model settings tokens from Fluent section 48.

    Flag keys (turbulence model names, SIMPLE) carry no value and
    consume one token; treating them as key-value pairs shifted every
    following setting.  Numeric values must be finite and in range.
    """
    if type(settings) is not list or len(settings) > _MAX_ITEMS:
        raise TypeError("Fluent model settings must be a bounded list")
    if type(setup) is not CaseSetup:
        raise TypeError(f"setup must be a CaseSetup, got {_type_name(setup)}")
    if type(rules) is not MappingRules:
        raise TypeError(f"rules must be a MappingRules, got {_type_name(rules)}")
    for token in settings:
        if type(token) is not str:
            raise TypeError(
                f"Fluent model setting must be str, got {_type_name(token)}"
            )
    i = 0
    while i < len(settings):
        key = settings[i].lower()
        if key in _MODEL_FLAG_KEYS:
            if key == "simple":
                setup.numerics.coupled_solver = "SIMPLE"
            else:
                mapped = rules.map_turbulence(key)
                setup.turbulence_model = mapped if mapped else key
            i += 1
            continue
        if i + 1 >= len(settings):
            break
        val = settings[i + 1]
        i += 2
        if key == "transient-formulation":
            # Stored verbatim in solver_mode: a long/control value
            # used to surface as a raw pydantic ValidationError.
            setup.solver_mode = _checked_text(val, "transient formulation")
            setup.transient = not val.lower().startswith("steady")
        elif key in ("time-step", "end-time", "number-of-time-steps"):
            if len(val) > _MAX_TOKEN_CHARS or not re.fullmatch(
                r"[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eEdD][+-]?\d+)?", val
            ):
                raise ValueError(f"invalid Fluent model setting {key}")
            number = float(val.replace("D", "E").replace("d", "e"))
            if not math.isfinite(number):
                raise ValueError(f"invalid Fluent model setting {key}")
            if key == "time-step":
                if number <= 0:
                    raise ValueError("invalid Fluent time-step")
                setup.time_step = number
            elif key == "end-time":
                if number < 0:
                    raise ValueError("invalid Fluent end-time")
                setup.end_time = number
            else:
                if number < 0 or not number.is_integer():
                    raise ValueError("invalid Fluent number-of-time-steps")
                setup.max_time_steps = int(number)


def _checked_rp_text(value: object, what: str) -> str:
    # PyFluent's real Scheme reader returns Symbol(str) objects. Read
    # their underlying string without calling a subclass's __str__ or
    # accepting non-text coercions, then apply the same bounded validation.
    if isinstance(value, str):
        value = str.__str__(value)
    return _checked_text(value, what)


def _parse_rp_materials(rp_vars: dict, setup: CaseSetup) -> None:
    """Extract materials from Fluent RP variables (materials key)."""
    if type(rp_vars) is not dict:
        raise TypeError("Fluent RP variables must be a dict")
    if type(setup) is not CaseSetup:
        raise TypeError(f"setup must be a CaseSetup, got {_type_name(setup)}")
    materials_raw = rp_vars.get("materials")
    if materials_raw is None:
        return
    if type(materials_raw) is not list or len(materials_raw) > _MAX_ITEMS:
        raise ValueError("invalid Fluent RP materials")
    if len(setup.materials) + len(materials_raw) > _MAX_ITEMS:
        raise ValueError("too many Fluent RP materials")

    # Build into a local list and extend only on success: a bad
    # entry halfway used to leave earlier materials behind, and
    # wrong-typed names were silently str()-coerced ("123").
    new_materials: list[MaterialSpec] = []
    known_names = {m.name for m in setup.materials}
    for entry in materials_raw:
        if type(entry) is not list or len(entry) < 2 or len(entry) > _MAX_ITEMS:
            raise ValueError("invalid Fluent RP material entry")
        name = _checked_rp_text(entry[0], "RP material name")
        mat_type = _checked_rp_text(entry[1], "RP material type")
        if name in known_names:
            continue
        known_names.add(name)
        mat = MaterialSpec(name=name)
        # MaterialSpec defaults are 0.0 = unspecified (e.g. a solid has no
        # viscosity/molecular weight), so only properties actually present
        # in the file are range-checked; an explicit non-positive density,
        # specific heat or molecular weight is still rejected.
        provided: dict[str, float] = {}
        for prop in entry[2:]:
            if type(prop) not in (list, tuple) or len(prop) < 2:
                raise ValueError("invalid Fluent RP material property")
            pname = _checked_rp_text(prop[0], "RP material property name")
            if type(prop[1]) is tuple and len(prop[1]) == 2:
                model, value = prop[1]
                if (
                    model == "constant"
                    and isinstance(value, (int, float))
                    and not isinstance(value, bool)
                    and math.isfinite(float(value))
                ):
                    if pname == "density":
                        mat.density = float(value)
                    elif pname == "viscosity":
                        mat.dynamic_viscosity = float(value)
                    elif pname == "thermal-conductivity":
                        mat.thermal_conductivity = float(value)
                    elif pname == "specific-heat":
                        mat.specific_heat = float(value)
                    elif pname == "molecular-weight":
                        mat.molecular_weight = float(value)
                    else:
                        continue
                    provided[pname] = float(value)
        if (
            provided.get("density", 1.0) <= 0
            or provided.get("viscosity", 0.0) < 0
            or provided.get("thermal-conductivity", 0.0) < 0
            or provided.get("specific-heat", 1.0) <= 0
            or provided.get("molecular-weight", 1.0) <= 0
        ):
            raise ValueError("invalid Fluent RP material properties")
        mat.eos_model = "ideal_gas" if mat_type == "fluid" else "solid"
        new_materials.append(mat)
    setup.materials.extend(new_materials)


def _parse_rp_boundary_conditions(
    rp_vars: dict,
    setup: CaseSetup,
    zones: list[dict],
    rules: MappingRules | None = None,
) -> None:
    """Extract boundary condition info from RP variables and zones."""
    if type(rp_vars) is not dict:
        raise TypeError("Fluent RP variables must be a dict")
    if type(setup) is not CaseSetup:
        raise TypeError(f"setup must be a CaseSetup, got {_type_name(setup)}")
    if rules is not None and type(rules) is not MappingRules:
        raise TypeError(f"rules must be a MappingRules, got {_type_name(rules)}")
    if type(zones) is not list or len(zones) > _MAX_ITEMS:
        raise TypeError("Fluent zones must be a bounded list")
    rules = rules if rules is not None else MappingRules.load_default()
    new_bcs: list[BoundarySpec] = []
    for zone in zones:
        if type(zone) is not dict:
            raise ValueError("invalid Fluent zone")
        name = _checked_text(zone.get("name"), "zone name")
        zone_type = _checked_text(zone.get("zone_type"), "zone type")
        bc = BoundarySpec(
            patch_name=name,
            source_zone_name=name,
            source_type_name=zone_type,
        )
        bc.type = rules.map_boundary_type(zone_type)
        bc.value_type = rules.map_bc_value_type(zone_type)
        new_bcs.append(bc)
    if len(setup.boundary_conditions) + len(new_bcs) > _MAX_ITEMS:
        raise ValueError("too many Fluent boundary conditions")
    setup.boundary_conditions.extend(new_bcs)


def _extract_cas_h5_reference_values(rp_vars: dict, setup: CaseSetup) -> None:
    """Extract reference values, gravity, and solver settings from RP vars."""
    if type(rp_vars) is not dict:
        raise TypeError("Fluent RP variables must be a dict")
    setup.ref_length = _rp_number(rp_vars, "reference-length", 1.0)
    setup.ref_density = _rp_number(rp_vars, "reference-density", 1.0)
    setup.ref_velocity = _rp_number(rp_vars, "reference-velocity", 1.0)
    setup.ref_temperature = _rp_number(rp_vars, "reference-temperature", 293.15)
    setup.ref_pressure = _rp_number(rp_vars, "reference-pressure", 101325.0)
    # reference-pressure is a nondimensionalisation reference, not the
    # operating pressure: Fluent stores 0 for absolute-pressure
    # formulations (mixing_elbow.cas.h5, VMFL002), so 0 is legitimate.
    if (
        setup.ref_length <= 0
        or setup.ref_density <= 0
        or setup.ref_velocity < 0
        or setup.ref_temperature <= 0
        or setup.ref_pressure < 0
    ):
        raise ValueError("invalid Fluent reference values")

    if _rp_flag(rp_vars, "gravity?"):
        gx = _rp_number(rp_vars, "gravity/x", 0.0)
        gy = _rp_number(rp_vars, "gravity/y", 0.0)
        gz = _rp_number(rp_vars, "gravity/z", 0.0)
        setup.gravity_vector = f"{gx:.17g} {gy:.17g} {gz:.17g}"
    else:
        setup.gravity_vector = "0 0 0"

    setup.energy_model = "energy" if _rp_flag(rp_vars, "energy?") else "isothermal"

    if rp_vars.get("pressure/relax") is not None:
        relax = _rp_number(rp_vars, "pressure/relax", 0.3)
        if not 0.0 < relax <= 1.0:
            raise ValueError(f"invalid Fluent pressure/relax: {relax}")
        setup.numerics.under_relaxation_pressure = relax

    if rp_vars.get("piso/scheme") is not None or _rp_flag(rp_vars, "piso/coupling?"):
        setup.numerics.coupled_solver = "PISO"
    elif rp_vars.get("simplec/skew-iter") is not None:
        setup.numerics.coupled_solver = "SIMPLEC"
