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


def _checked_case_path(case_path: str | Path) -> Path:
    # str(bytes) would silently turn b"/tmp/x.sim" into the literal
    # path "b'/tmp/x.sim'"; reject non-path types instead.
    if not isinstance(case_path, (str, Path)):
        raise TypeError(
            f"case_path must be a string or Path, got {type(case_path).__name__}"
        )
    if isinstance(case_path, str) and not case_path:
        raise ValueError("case_path must not be empty")
    return Path(case_path)


def _sim_candidates(directory: Path) -> list[Path]:
    try:
        entries = list(directory.iterdir())
    except OSError:
        return []
    return sorted(
        entry for entry in entries if entry.is_file() and entry.suffix.lower() == ".sim"
    )


def _resolve_sim_file(
    case_path: str | Path,
) -> tuple[Path | None, str, list[Path]]:
    """Resolve a case path to its single .sim file.

    Returns ``(sim_file, status, candidates)`` with status one of
    ``"ok"``, ``"multiple"``, ``"none"``, ``"not_sim"`` or
    ``"not_found"``. The suffix match is case-insensitive (``.SIM``
    is the same format, as pipeline detection already assumed), a
    directory holding exactly one .sim resolves to it, and an
    extensionless path resolves to a sibling ``<name>.sim``. A path
    with another solver's extension never resolves to a sibling .sim:
    claiming a Fluent ``.cas`` case as STAR-CCM+ because a .sim sits
    next to it would misidentify the source.
    """
    base = _checked_case_path(case_path)
    if base.is_file():
        if base.suffix.lower() == ".sim":
            return base, "ok", [base]
        return None, "not_sim", []
    if base.is_dir():
        candidates = _sim_candidates(base)
        if len(candidates) == 1:
            return candidates[0], "ok", candidates
        if candidates:
            return None, "multiple", candidates
        return None, "none", []
    if base.exists():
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
        return siblings[0], "ok", siblings
    if siblings:
        return None, "multiple", siblings
    return None, "none", []


class StarCCMAdapter(SolverAdapter):
    solver_name = "STAR-CCM+"
    format_name = "sim"

    def __init__(self, rules: MappingRules | None = None) -> None:
        if rules is not None and not isinstance(rules, MappingRules):
            # A wrong-typed rules object used to be accepted here and
            # crash mid-scan on the first unclassified zone; a falsy
            # one was silently replaced by the defaults.
            raise TypeError(
                f"rules must be a MappingRules or None, got {type(rules).__name__}"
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

    def detect_source(self, case_path: str, info: SourceInfo) -> bool:
        if not isinstance(info, SourceInfo):
            raise TypeError(f"info must be a SourceInfo, got {type(info).__name__}")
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
        if not isinstance(result, ConversionResult):
            raise TypeError(
                f"result must be a ConversionResult, got {type(result).__name__}"
            )
        # Reset before resolving: a failed conversion after a
        # successful one must not leave the previous file's zones,
        # materials and setup visible on the adapter.
        self._reset_state()
        base = _checked_case_path(case_path)
        sim_file, status, candidates = _resolve_sim_file(base)
        if status == "multiple":
            result.gap_report.unsupported_blocking(
                "mesh",
                "starccm_sim",
                f"Multiple STAR-CCM+ .sim files in {base}: "
                + ", ".join(candidate.name for candidate in candidates),
                "Pass the intended .sim file explicitly",
            )
            return False
        if status == "not_sim":
            result.gap_report.unsupported_blocking(
                "mesh",
                "starccm_sim",
                f"Not a STAR-CCM+ .sim file: {base}",
                "Provide a valid .sim file path",
            )
            return False
        if status != "ok" or sim_file is None:
            result.gap_report.unsupported_blocking(
                "mesh",
                "starccm_sim",
                f"No STAR-CCM+ .sim file found at: {base}",
                "Provide a valid .sim file path",
            )
            return False

        # Read and scan
        ok = self._scan_sim(str(sim_file))
        if not ok:
            result.gap_report.unsupported_blocking(
                "mesh",
                "starccm_sim",
                f"Cannot read STAR-CCM+ .sim file: {sim_file} (binary corruption or permissions)",
                "Verify file integrity and try again",
            )
            return False

        result.source = self.setup.source
        result.setup = self.setup.model_copy(deep=True)

        # No mesh is populated — .sim binary topology is NOT
        # reconstructed. _populate_gap_report records that blocking
        # gap (once; it used to be added here as well, duplicating
        # the sim_topology finding).
        self._populate_gap_report(result.gap_report)
        return not result.gap_report.has_blocking()

    def _scan_sim(self, sim_path: str) -> bool:
        # Reset per-scan state: reusing an adapter must not accumulate
        # zones, materials or boundary conditions from a previous file.
        self._reset_state()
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
                            if pattern in matched:
                                self._physics[pattern] = mapped
                                retained = True
                        if retained:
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
        if not isinstance(result, ConversionResult):
            raise TypeError(
                f"result must be a ConversionResult, got {type(result).__name__}"
            )
        result.gap_report.unsupported_blocking(
            "results",
            "sim_results",
            "STAR-CCM+ .sim results cannot be directly parsed",
            "Export results via: Tools → Export → Results File (.enc, .plt, .vtk)",
        )
        return False

    def _populate_gap_report(self, gap: GapAnalysis) -> None:
        gap.supported(
            "mesh",
            "header",
            f"Scanned STAR-CCM+ .sim header ({self._header_info.get('file_size', 0)} bytes)",
        )

        for z in self._zones:
            gap.supported(
                "boundary_zone", z["name"], f"Detected boundary zone '{z['name']}'"
            )

        for m in self._materials:
            gap.supported("material", m["name"], f"Detected material '{m['name']}'")

        for pattern, mapped in self._physics.items():
            gap.supported(
                "physics", pattern, f"Detected physics model '{pattern}' → '{mapped}'"
            )

        for bc in self.setup.boundary_conditions:
            gap.supported(
                "boundary_condition",
                bc.patch_name,
                f"Mapped STAR-CCM+ zone '{bc.source_zone_name}' to {bc.type.value}",
            )

        gap.unsupported_blocking(
            "mesh",
            "sim_topology",
            "STAR-CCM+ .sim binary mesh topology (faces, cells, owner/neighbour) not reconstructed",
            "Export mesh via: File → Export → Mesh (.plt, .cgns, .vtk, or .msh)",
        )
        gap.unsupported_blocking(
            "results",
            "field_data",
            "STAR-CCM+ .sim field results cannot be directly parsed",
            "Export results via: Tools → Export → Results File (.enc, .plt, .vtk)",
        )
        gap.unsupported_nonblocking(
            "features",
            "udfs",
            "User-Defined Functions (UDFs) and custom models not detectable",
            "Document UDFs manually and verify in CFDX setup",
        )
        gap.unsupported_nonblocking(
            "features",
            "overset",
            "Overset (chimera) mesh information not extractable from .sim",
            "Export overset mesh via documented EnSight or VTK export",
        )


def _checked_min_len(min_len: int) -> int:
    if isinstance(min_len, bool) or not isinstance(min_len, int) or min_len < 1:
        raise ValueError(f"min_len must be a positive integer, got {min_len!r}")
    return min_len


def _extract_ascii_strings(data: bytes, min_len: int = 4) -> list[str]:
    """Extract printable ASCII strings from binary data."""
    if not isinstance(data, (bytes, bytearray, memoryview)):
        raise TypeError(f"data must be bytes-like, got {type(data).__name__}")
    pattern = re.compile(rb"[\x20-\x7e]{%d,}" % _checked_min_len(min_len))
    return [m.group().decode("ascii") for m in pattern.finditer(bytes(data))]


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
    if (
        isinstance(chunk_size, bool)
        or not isinstance(chunk_size, int)
        or chunk_size < 256
    ):
        raise ValueError(f"chunk_size must be an integer >= 256, got {chunk_size!r}")
    run_pattern = re.compile(rb"[\x20-\x7e]+")
    carry = b""
    while True:
        chunk = stream.read(chunk_size)
        if not chunk:
            break
        data = carry + chunk
        matches = list(run_pattern.finditer(data))
        carry = b""
        if matches and matches[-1].end() == len(data):
            # The trailing run may continue in the next chunk.
            carry = matches[-1].group()
            matches = matches[:-1]
            if len(carry) > chunk_size:
                segment, carry = carry[:-128], carry[-128:]
                if len(segment) >= min_len:
                    yield segment.decode("ascii")
        for match in matches:
            if match.end() - match.start() >= min_len:
                yield match.group().decode("ascii")
    if len(carry) >= min_len:
        yield carry.decode("ascii")
