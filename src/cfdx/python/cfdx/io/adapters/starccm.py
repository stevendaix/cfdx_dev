"""STAR-CCM+ (.sim) adapter for CFDX I/O.

Per issue #425: "Do not attempt unsupported direct parsing of proprietary
.sim databases. Require documented exports or licensed APIs where available.
Document exactly which export path was used."

This adapter performs a *safe, documented* scan of the .sim binary file:
  - Reads the file header to detect version and endianness
  - Scans for ASCII strings identifying boundary zones, materials, and
    physics models
  - Records every limitation in the GapAnalysis report

SUPPORTED: boundary zone name extraction, material name extraction,
physics model detection, mesh metadata (if present in header).

NOT SUPPORTED (documented in gap report):
  - Direct binary mesh topology reconstruction (faces, cells, owner/neighbour)
  - Field results import from .sim
  - UDFs and custom models

RECOMMENDED EXPORT PATH:
  Use documented exports: .plt (EnSight), .vtk, .cgns, .msh (Gmsh), or .su2.

Corresponds to the C++ header:
  src/cfdx/io/starccm/starccm_adapter.h
"""

from __future__ import annotations

import os
import re
import unicodedata
from collections.abc import Iterator
from pathlib import Path
from typing import BinaryIO

from cfdx.io.gap_analysis import GapAnalysis
from cfdx.io.interfaces import (
    ConversionResult,
    SolverAdapter,
    SourceInfo,
)
from cfdx.io.mapping_rules import MappingRules
from cfdx.io.schema import (
    BCType,
    BCValueType,
    BoundarySpec,
    CaseSetup,
    MaterialSpec,
)

# ASCII string patterns for physics detection. Matching is on word
# boundaries, never substrings: "unsteady" must not read as "steady",
# "particles" must not read as LES, "description" must not read as DES
# and "incompressible" must not read as "compressible". Acronyms
# (LES/DES/RSM/VOF) additionally require their uppercase spelling, so
# ordinary lowercase words containing them cannot trigger a model.
# "energy" is deliberately absent: an energy equation is not buoyancy.
_STARCCM_PHYSICS_PATTERNS: dict[str, str] = {
    "k-epsilon": "k_epsilon",
    "k-omega sst": "k_omega_sst",
    "k-omega": "k_omega_sst",
    "spalart-allmaras": "spalart_allmaras",
    "realizable ke": "realizable_ke",
    "laminar": "laminar",
    "LES": "LES",
    "DES": "DES",
    "RSM": "reynolds_stress",
    "Euler": "compressible_euler",
    "Navier-Stokes": "compressible_navier_stokes",
    "incompressible": "incompressible_laminar",
    "compressible": "compressible",
    "VOF": "vof",
    "Eulerian": "eulerian",
    "mixture": "mixture",
    "buoyancy": "buoyant",
    "transient": "transient",
    "unsteady": "transient",
    "steady": "steady",
}

_CASE_SENSITIVE_PATTERNS = frozenset({"LES", "DES", "RSM", "VOF"})

# Bounds aligned with the neighbouring io modules (schema/converter:
# path/text 4096, collections and gap findings 100_000). A .sim scan
# must stay a bounded intermediate representation: distinct zone names
# in a hostile or corrupted file cannot grow the setup past the schema
# cap, repeated detections are not retained, and the supported gap
# findings leave room for the truncation note and the blocking
# findings that must always be recorded.
_MAX_PATH_CHARS = 4096
_MAX_ZONES = 100_000
_MAX_GAP_SUPPORTED = 99_990
_MAX_CHUNK_SIZE = 16 * 1024 * 1024
_MAX_CANDIDATE_NAMES = 20
_UNCLEAN_CATEGORIES = frozenset({"Cc", "Cf", "Cs", "Zl", "Zp"})


def _type_name(value: object) -> str:
    name = type(value).__name__
    if type(name) is str and len(name) <= 64 and name.isprintable():
        return name
    return "object"


# Only these detections may set the turbulence model; a time mode
# ("steady"), a multiphase model ("vof") or a flow regime
# ("compressible") is not a turbulence model.
_TURBULENCE_PATTERNS: tuple[str, ...] = (
    "k-epsilon",
    "k-omega sst",
    "k-omega",
    "spalart-allmaras",
    "realizable ke",
    "LES",
    "DES",
    "RSM",
    "laminar",
)


def _physics_pattern_re(pattern: str) -> re.Pattern:
    flags = 0 if pattern in _CASE_SENSITIVE_PATTERNS else re.IGNORECASE
    return re.compile(r"(?<![A-Za-z])" + re.escape(pattern) + r"(?![A-Za-z])", flags)


# Boundary classification matches whole name tokens, never substrings:
# "seawall_inlet" and "wallpaper_inlet" are inlets, not walls, and
# "far-field"/"far_field" tokenize to ("far", "field").
_BOUNDARY_TYPE_PATTERNS: list[tuple[tuple[str, ...], BCType, BCValueType]] = [
    (("velocity", "inlet"), BCType.INLET, BCValueType.FIXED),
    (("pressure", "inlet"), BCType.INLET, BCValueType.FIXED),
    (("mass", "flow", "inlet"), BCType.INLET, BCValueType.FIXED),
    (("pressure", "outlet"), BCType.PRESSURE_OUTLET, BCValueType.OUTLET_PRESSURE),
    (("outlet",), BCType.OUTLET, BCValueType.ZERO_GRADIENT),
    (("wall",), BCType.WALL, BCValueType.WALL_NO_SLIP),
    # Generic inlet after wall so "inlet_wall" stays a wall while
    # "seawall_inlet" is no longer misread as one.
    (("inlet",), BCType.INLET, BCValueType.FIXED),
    (("symmetry",), BCType.SYMMETRY, BCValueType.ZERO_GRADIENT),
    (("periodic",), BCType.PERIODIC, BCValueType.MIXED),
    (("interface",), BCType.INTERFACE, BCValueType.MIXED),
    (("overset",), BCType.INTERFACE, BCValueType.MIXED),
    (("far", "field"), BCType.OUTLET, BCValueType.FIXED),
    (("farfield",), BCType.OUTLET, BCValueType.FIXED),
]

_ZONE_CANDIDATE_TOKENS = frozenset(
    {
        "wall",
        "inlet",
        "outlet",
        "far",
        "farfield",
        "symmetry",
        "interface",
        "periodic",
        "opening",
        "overset",
    }
)


def _name_tokens(name: str) -> list[str]:
    """Split a zone name into lowercase word tokens.

    Separators and camelCase boundaries both split, so
    "symmetryPlane" and "velocityInlet" tokenize like their
    underscore spellings instead of being missed entirely.
    """
    spaced = re.sub(r"(?<=[a-z0-9])(?=[A-Z])", " ", name)
    spaced = re.sub(r"(?<=[A-Z])(?=[A-Z][a-z])", " ", spaced)
    return [token for token in re.split(r"[^a-z]+", spaced.lower()) if token]


def _classify_zone(name: str, rules: MappingRules) -> tuple[BCType, BCValueType]:
    tokens = _name_tokens(name)
    for pattern, bc_type, bc_value_type in _BOUNDARY_TYPE_PATTERNS:
        width = len(pattern)
        if any(
            tuple(tokens[i : i + width]) == pattern
            for i in range(len(tokens) - width + 1)
        ):
            return bc_type, bc_value_type
    return rules.map_boundary_type(name), rules.map_bc_value_type(name)


def _is_clean_path_text(raw: str) -> bool:
    """Path text the setup schema can store and a report can print.

    Control/format/line-separator characters and lone surrogates are
    rejected by the schema's text contract, so accepting them here
    only moved the failure to a raw ``ValidationError`` when the
    resolved file was recorded (or a raw gap-report ``ValueError``
    when it was not found).
    """
    return (
        len(raw) <= _MAX_PATH_CHARS
        and bool(raw.strip())
        and not any(unicodedata.category(char) in _UNCLEAN_CATEGORIES for char in raw)
    )


def _checked_case_path(case_path: str | Path, name: str = "case_path") -> Path:
    """Resolve a path argument exactly once, fail closed.

    Exact text only: a ``str`` subclass can hook the operations
    ``Path`` performs on it, and a hostile ``__fspath__`` must surface
    as a clean ``TypeError``, never as whatever it raises.
    ``str(bytes)`` would silently turn b"/tmp/x.sim" into the literal
    path "b'/tmp/x.sim'"; reject non-path types instead. The value is
    never echoed: it can be arbitrarily long.
    """
    if type(case_path) is str:
        raw = case_path
    elif isinstance(case_path, os.PathLike):
        try:
            raw = os.fspath(case_path)
        except Exception:  # noqa: BLE001 - hostile hook, fail closed
            raise TypeError(
                f"{name} must be a string or path, got {_type_name(case_path)}"
            ) from None
        if type(raw) is not str:
            raise TypeError(f"{name} must be a text path, not bytes")
    else:
        raise TypeError(f"{name} must be a string or path, got {_type_name(case_path)}")
    if not raw.strip():
        raise ValueError(f"{name} must not be empty")
    if len(raw) > _MAX_PATH_CHARS:
        raise ValueError(f"{name} exceeds {_MAX_PATH_CHARS} characters")
    if not _is_clean_path_text(raw):
        raise ValueError(f"{name} contains control or format characters")
    return Path(raw)


def _safe_name(name: str) -> str:
    """A directory entry name that can always enter a gap detail."""
    return "".join(
        char
        if unicodedata.category(char) not in _UNCLEAN_CATEGORIES
        else f"\\u{ord(char):04x}"
        for char in name
    )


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


def _sim_candidates(directory: Path) -> list[Path]:
    try:
        entries = list(directory.iterdir())
    except OSError:
        return []
    candidates = []
    for entry in entries:
        try:
            is_file = entry.is_file()
        except OSError:
            is_file = False
        if is_file and entry.suffix.lower() == ".sim":
            candidates.append(entry)
    return sorted(candidates)


def _resolve_sim_file(
    case_path: str | Path,
) -> tuple[Path | None, str, list[Path]]:
    """Resolve a case path to its single .sim file.

    Returns ``(sim_file, status, candidates)`` with status one of
    ``"ok"``, ``"multiple"``, ``"none"``, ``"not_sim"``,
    ``"not_found"`` or ``"unrepresentable"`` (the single .sim found
    in a directory has a name the setup schema cannot store). The
    suffix match is case-insensitive (``.SIM`` is the same format, as
    pipeline detection already assumed), a directory holding exactly
    one .sim resolves to it, and an extensionless path resolves to a
    sibling ``<name>.sim``. A path with another solver's extension
    never resolves to a sibling .sim: claiming a Fluent ``.cas`` case
    as STAR-CCM+ because a .sim sits next to it would misidentify the
    source.
    """
    base = _checked_case_path(case_path)

    def _probe(method: str) -> bool:
        # A component longer than the filesystem limit raises
        # ENAMETOOLONG from stat instead of answering False.
        try:
            return bool(getattr(base, method)())
        except OSError:
            return False

    if _probe("is_file"):
        if base.suffix.lower() == ".sim":
            return base, "ok", [base]
        return None, "not_sim", []
    if _probe("is_dir"):
        candidates = _sim_candidates(base)
        if len(candidates) == 1:
            if not _is_clean_path_text(str(candidates[0])):
                return None, "unrepresentable", candidates
            return candidates[0], "ok", candidates
        if candidates:
            return None, "multiple", candidates
        return None, "none", []
    if _probe("exists"):
        return None, "not_sim", []
    if base.suffix.lower() == ".sim":
        return None, "not_found", []
    if base.suffix:
        return None, "not_sim", []
    parent = base.parent if str(base.parent) else Path(".")
    siblings = [
        candidate
        for candidate in _sim_candidates(parent)
        if candidate.stem == base.name
    ]
    if len(siblings) == 1:
        if not _is_clean_path_text(str(siblings[0])):
            return None, "unrepresentable", siblings
        return siblings[0], "ok", siblings
    if siblings:
        return None, "multiple", siblings
    return None, "none", []


class StarCCMAdapter(SolverAdapter):
    solver_name = "STAR-CCM+"
    format_name = "sim"

    def __init__(self, rules: MappingRules | None = None) -> None:
        if rules is not None and type(rules) is not MappingRules:
            # A wrong-typed rules object used to be accepted here and
            # crash mid-scan on the first unclassified zone; a falsy
            # one was silently replaced by the defaults. Exact type
            # only: a subclass can override the lookups and leak its
            # own error (or a wrong-typed mapping) mid-scan.
            raise TypeError(
                f"rules must be a MappingRules or None, got {_type_name(rules)}"
            )
        self.rules = rules if rules is not None else MappingRules.load_default()
        self._reset_state()

    def _reset_state(self) -> None:
        self.setup = CaseSetup(
            source=SourceInfo(solver="STAR-CCM+", format="sim", version="unknown")
        )
        self._zones: list[dict] = []
        self._materials: list[dict] = []
        self._physics: dict[str, str] = {}
        self._header_info: dict = {}
        self._all_strings: list[str] = []
        self._zones_truncated = False

    def detect_source(self, case_path: str, info: SourceInfo) -> bool:
        # Exact type only: a subclass can hook assignment and leak
        # its own error instead of recording the detection.
        if type(info) is not SourceInfo:
            raise TypeError(f"info must be a SourceInfo, got {_type_name(info)}")
        sim_file, status, _candidates = _resolve_sim_file(case_path)
        if status != "ok" or sim_file is None:
            return False
        info.solver = "STAR-CCM+"
        info.format = "sim"
        info.case_path = str(sim_file.parent)
        info.case_name = sim_file.stem
        info.version = "unknown"
        return True

    def convert(self, case_path: str | Path, result: ConversionResult) -> bool:
        # Exact type only, like detect_source's info.
        if type(result) is not ConversionResult:
            raise TypeError(
                f"result must be a ConversionResult, got {_type_name(result)}"
            )
        # Reset before resolving: a failed conversion after a
        # successful one must not leave the previous file's zones,
        # materials and setup visible on the adapter or the result.
        self._reset_state()
        base = _checked_case_path(case_path)
        result.setup = None
        result.source = SourceInfo(solver="STAR-CCM+", format="sim", version="unknown")
        sim_file, status, candidates = _resolve_sim_file(base)
        if status == "multiple":
            # Bounded, sanitised names: joining every candidate in a
            # large directory overflowed the gap detail limit (and a
            # surrogate name crashed recording the finding at all).
            shown = ", ".join(
                _safe_name(candidate.name)
                for candidate in candidates[:_MAX_CANDIDATE_NAMES]
            )
            if len(candidates) > _MAX_CANDIDATE_NAMES:
                shown += f", and {len(candidates) - _MAX_CANDIDATE_NAMES} more"
            _record(
                result.gap_report,
                "unsupported_blocking",
                "mesh",
                "starccm_sim",
                f"Multiple STAR-CCM+ .sim files in {base}: {shown}",
                "Pass the intended .sim file explicitly",
            )
            return False
        if status == "unrepresentable":
            _record(
                result.gap_report,
                "unsupported_blocking",
                "mesh",
                "starccm_sim",
                f"STAR-CCM+ .sim file name in {base} is not representable "
                "in the case setup (control, format or surrogate characters)",
                "Rename the .sim file and try again",
            )
            return False
        if status == "not_sim":
            _record(
                result.gap_report,
                "unsupported_blocking",
                "mesh",
                "starccm_sim",
                f"Not a STAR-CCM+ .sim file: {base}",
                "Provide a valid .sim file path",
            )
            return False
        if status != "ok" or sim_file is None:
            _record(
                result.gap_report,
                "unsupported_blocking",
                "mesh",
                "starccm_sim",
                f"No STAR-CCM+ .sim file found at: {base}",
                "Provide a valid .sim file path",
            )
            return False

        # Read and scan
        ok = self._scan_sim(str(sim_file))
        if not ok:
            _record(
                result.gap_report,
                "unsupported_blocking",
                "mesh",
                "starccm_sim",
                f"Cannot read STAR-CCM+ .sim file: {sim_file} (binary corruption or permissions)",
                "Verify file integrity and try again",
            )
            return False

        # Copies, not aliases: mutating the adapter (or reusing it)
        # must not rewrite a result already handed out.
        result.source = self.setup.source.model_copy(deep=True)
        result.setup = self.setup.model_copy(deep=True)

        # No mesh is populated — .sim binary topology is NOT
        # reconstructed. _populate_gap_report records that blocking
        # gap (once; it used to be added here as well, duplicating
        # the sim_topology finding), so a scanned .sim never converts
        # successfully, even if a full gap report could not record it.
        self._populate_gap_report(result.gap_report)
        return False

    def _scan_sim(self, sim_path: str) -> bool:
        # Reset per-scan state: reusing an adapter must not accumulate
        # zones, materials or boundary conditions from a previous file.
        self._reset_state()
        if type(self.rules) is not MappingRules:
            raise TypeError(
                f"rules must be a MappingRules, got {_type_name(self.rules)}"
            )
        sim_path = str(_checked_case_path(sim_path))
        try:
            with open(sim_path, "rb") as stream:
                try:
                    file_size = os.fstat(stream.fileno()).st_size
                    header = stream.read(64)
                    stream.seek(0)
                except OSError:
                    return False
                if file_size == 0:
                    return False
                self._header_info["file_size"] = file_size

                # STAR-CCM+ files start with a version marker such as
                # "STAR-CCM+ 19.02". Only that leading printable string
                # is the version: any "star" substring in the first
                # bytes (e.g. "restart") used to promote the whole
                # 64-byte blob, NULs and control bytes included, into
                # the version field.
                version_match = re.match(
                    rb"(?i)STAR(?:-CCM\+)?(?![A-Za-z])[ -~]*", header
                )
                if version_match:
                    version = version_match.group().decode("ascii").strip()
                    if version:
                        self.setup.source.version = version

                # Stream the scan: .sim files are routinely gigabytes,
                # so the file is never loaded whole and only strings
                # that produced a detection are retained.
                material_keywords = ("air", "water", "oxygen", "nitrogen", "fuel")
                compiled = [
                    (pattern, mapped, _physics_pattern_re(pattern))
                    for pattern, mapped in _STARCCM_PHYSICS_PATTERNS.items()
                ]
                seen_zones: set[str] = set()
                seen_materials: set[str] = set()
                try:
                    strings = _iter_ascii_strings(stream, min_len=3)
                    for raw_string in strings:
                        # Extracted strings may carry leading/trailing
                        # spaces from the binary layout; " air" is the
                        # air material and " wall" the wall zone.
                        text = raw_string.strip()
                        if not text:
                            continue
                        retained = False
                        # Match whole name tokens, not substrings
                        # ("seawall" is not a wall zone); "overset" is a
                        # candidate too, as the boundary-type table
                        # already maps it. Zones deduplicate
                        # case-insensitively, like materials:
                        # "Inlet_Wall"/"inlet_wall" are one zone, not
                        # two boundary conditions.
                        if (
                            re.match(r"^[A-Za-z_][\w\- ]{1,63}$", text)
                            and _ZONE_CANDIDATE_TOKENS.intersection(_name_tokens(text))
                            and text.lower() not in seen_zones
                        ):
                            if len(self._zones) >= _MAX_ZONES:
                                # Bounded setup: further distinct zones
                                # are reported as truncated, not stored
                                # (seen_zones stays bounded with them).
                                self._zones_truncated = True
                            else:
                                seen_zones.add(text.lower())
                                self._zones.append({"name": text})
                                retained = True
                        # Generic property words ("constant", "ideal",
                        # "real", "material") are not material names and
                        # must not be reported as detected materials.
                        if (
                            text.lower() in material_keywords
                            and len(text) < 32
                            and text.lower() not in seen_materials
                        ):
                            seen_materials.add(text.lower())
                            self._materials.append({"name": text})
                            retained = True
                        # Detect physics models (word boundaries, see
                        # pattern table). Every pattern in a string
                        # counts, except "k-omega" inside an explicit
                        # "k-omega sst" mention of the same string.
                        matched = {
                            pattern
                            for pattern, _mapped, regex in compiled
                            if regex.search(text)
                        }
                        if "k-omega sst" in matched:
                            matched.discard("k-omega")
                        for pattern, mapped, _regex in compiled:
                            # Only a first detection is retained: a file
                            # repeating "steady" a million times used to
                            # retain a million strings.
                            if pattern in matched and pattern not in self._physics:
                                self._physics[pattern] = mapped
                                retained = True
                        if retained and len(text) <= _MAX_PATH_CHARS:
                            self._all_strings.append(text)
                except OSError:
                    return False

        except OSError:
            return False

        # Build setup from detected info
        for z in self._zones:
            bc_type, bc_value_type = _classify_zone(z["name"], self.rules)
            self.setup.boundary_conditions.append(
                BoundarySpec(
                    patch_name=z["name"],
                    source_zone_name=z["name"],
                    type=bc_type,
                    value_type=bc_value_type,
                )
            )

        for m in self._materials:
            self.setup.materials.append(MaterialSpec(name=m["name"]))

        for pattern in _TURBULENCE_PATTERNS:
            if pattern in self._physics:
                self.setup.turbulence_model = self._physics[pattern]
                break

        if "transient" in self._physics or "unsteady" in self._physics:
            self.setup.transient = True
            self.setup.solver_mode = "transient"
        elif "steady" in self._physics:
            self.setup.solver_mode = "steady"

        self.setup.source.case_path = sim_path
        self.setup.source.case_name = Path(sim_path).stem
        return True

    def import_results(self, results_path: str, result: ConversionResult) -> bool:
        if type(result) is not ConversionResult:
            raise TypeError(
                f"result must be a ConversionResult, got {_type_name(result)}"
            )
        # Validate even though nothing is read: accepting any type
        # silently hid caller bugs (an int path "imported" as
        # unsupported instead of failing at the call site).
        _checked_case_path(results_path, "results_path")
        _record(
            result.gap_report,
            "unsupported_blocking",
            "results",
            "sim_results",
            "STAR-CCM+ .sim results cannot be directly parsed",
            "Export results via: Tools → Export → Results File (.enc, .plt, .vtk)",
        )
        return False

    def _populate_gap_report(self, gap: GapAnalysis) -> None:
        # Supported findings are budgeted and every recording is
        # fail-closed: tens of thousands of zones (two findings
        # each) used to crash on the gap findings cap, losing the
        # conversion and its blocking findings.
        budget = _MAX_GAP_SUPPORTED
        gap_truncated = False

        def supported(category: str, feature: str, detail: str) -> bool:
            nonlocal budget, gap_truncated
            if budget <= 0:
                gap_truncated = True
                return False
            if not _record(gap, "supported", category, feature, detail):
                gap_truncated = True
                return False
            budget -= 1
            return True

        recording = supported(
            "mesh",
            "header",
            f"Scanned STAR-CCM+ .sim header ({self._header_info.get('file_size', 0)} bytes)",
        )
        if recording:
            for z in self._zones:
                if not supported(
                    "boundary_zone",
                    z["name"],
                    f"Detected boundary zone '{z['name']}'",
                ):
                    recording = False
                    break
        if recording:
            for m in self._materials:
                if not supported(
                    "material", m["name"], f"Detected material '{m['name']}'"
                ):
                    recording = False
                    break
        if recording:
            for pattern, mapped in self._physics.items():
                if not supported(
                    "physics",
                    pattern,
                    f"Detected physics model '{pattern}' → '{mapped}'",
                ):
                    recording = False
                    break
        if recording:
            for bc in self.setup.boundary_conditions:
                if not supported(
                    "boundary_condition",
                    bc.patch_name,
                    f"Mapped STAR-CCM+ zone '{bc.source_zone_name}' to {bc.type.value}",
                ):
                    break

        if self._zones_truncated or gap_truncated:
            reasons = []
            if self._zones_truncated:
                reasons.append(
                    f"boundary zones beyond the {_MAX_ZONES} cap were not stored"
                )
            if gap_truncated:
                reasons.append(
                    "supported findings beyond the gap report cap were omitted"
                )
            _record(
                gap,
                "approximated",
                "boundary_zone",
                "zone_truncation",
                "STAR-CCM+ scan truncated: " + "; ".join(reasons),
                "Export the mesh via a documented format to recover every zone",
            )

        _record(
            gap,
            "unsupported_blocking",
            "mesh",
            "sim_topology",
            "STAR-CCM+ .sim binary mesh topology (faces, cells, owner/neighbour) not reconstructed",
            "Export mesh via: File → Export → Mesh (.plt, .cgns, .vtk, or .msh)",
        )
        _record(
            gap,
            "unsupported_blocking",
            "results",
            "field_data",
            "STAR-CCM+ .sim field results cannot be directly parsed",
            "Export results via: Tools → Export → Results File (.enc, .plt, .vtk)",
        )
        _record(
            gap,
            "unsupported_nonblocking",
            "features",
            "udfs",
            "User-Defined Functions (UDFs) and custom models not detectable",
            "Document UDFs manually and verify in CFDX setup",
        )
        _record(
            gap,
            "unsupported_nonblocking",
            "features",
            "overset",
            "Overset (chimera) mesh information not extractable from .sim",
            "Export overset mesh via documented EnSight or VTK export",
        )


def _checked_min_len(min_len: int) -> int:
    # Exact int only, never echoed: a subclass can hook __lt__ /
    # __index__ / __repr__ (a lying 0-as-3 used to make the pattern
    # match empty strings, a hostile one leaked its own error).
    if type(min_len) is not int or min_len < 1:
        raise ValueError(
            f"min_len must be a positive integer, got {_type_name(min_len)}"
        )
    return min_len


def _extract_ascii_strings(data: bytes, min_len: int = 4) -> list[str]:
    """Extract printable ASCII strings from binary data."""
    checked = _checked_min_len(min_len)
    if type(data) is memoryview:
        try:
            byte_view = data.format in (None, "B", "b", "c") and data.ndim == 1
            raw = data.tobytes() if byte_view else b""
        except ValueError:  # released memoryview
            raise TypeError(
                "data must be bytes-like, got released memoryview"
            ) from None
        if not byte_view:
            raise TypeError("data must be a byte memoryview")
    elif type(data) in (bytes, bytearray):
        raw = bytes(data)
    else:
        raise TypeError(f"data must be bytes-like, got {_type_name(data)}")
    # Filter by length instead of a {min_len,} quantifier: a huge
    # min_len overflowed the regex compiler instead of matching none.
    return [
        match.group().decode("ascii")
        for match in re.finditer(rb"[\x20-\x7e]+", raw)
        if match.end() - match.start() >= checked
    ]


def _iter_ascii_strings(
    stream: BinaryIO, min_len: int = 4, chunk_size: int = 1 << 20
) -> Iterator[str]:
    """Yield printable ASCII strings from a binary stream.

    Equivalent to :func:`_extract_ascii_strings` on the whole content
    without loading it: a printable run split across chunks is
    carried over. A run longer than a chunk is yielded in segments
    with a 128-byte overlap so a short pattern crossing a segment
    boundary is still seen whole in one segment; zone and material
    names are far shorter than a segment, so segmentation cannot
    invent or lose a name.
    """
    _checked_min_len(min_len)
    if type(chunk_size) is not int or not 256 <= chunk_size <= _MAX_CHUNK_SIZE:
        raise ValueError(
            f"chunk_size must be an integer in [256, {_MAX_CHUNK_SIZE}], "
            f"got {_type_name(chunk_size)}"
        )
    run_pattern = re.compile(rb"[\x20-\x7e]+")
    carry = b""
    while True:
        try:
            chunk = stream.read(chunk_size)
        except Exception:  # noqa: BLE001 - hostile stream, fail closed
            raise TypeError("stream is not readable") from None
        if type(chunk) is not bytes:
            raise TypeError(f"stream.read must return bytes, got {_type_name(chunk)}")
        if not chunk:
            break
        if len(chunk) > chunk_size:
            raise TypeError("stream.read returned more than requested")
        data = carry + chunk
        matches = list(run_pattern.finditer(data))
        carry = b""
        if matches and matches[-1].end() == len(data):
            # The trailing run may continue in the next chunk. Only
            # segment it once the segment itself reaches min_len: a
            # run longer than the chunk used to be dropped piece by
            # piece when min_len exceeded the chunk size.
            carry = matches[-1].group()
            matches = matches[:-1]
            if len(carry) > max(chunk_size, min_len + 128):
                segment, carry = carry[:-128], carry[-128:]
                if len(segment) >= min_len:
                    yield segment.decode("ascii")
        for match in matches:
            if match.end() - match.start() >= min_len:
                yield match.group().decode("ascii")
    if len(carry) >= min_len:
        yield carry.decode("ascii")
