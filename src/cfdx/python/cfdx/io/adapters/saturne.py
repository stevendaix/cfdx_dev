"""Code_Saturne adapter for CFDX I/O.

Parses Code_Saturne case files:
  - XML case setup (.xml) — decomposition of physics, BCs, materials
  - Python case definition (.py) — case.set() calls
  - MED/CGNS/EnSight/VTK result exports (detected, not parsed for mesh)

ARCHITECTURAL NOTE (per issue #425):
  "Evaluate XML/Python setup extraction"
  "Support documented neutral mesh/result exports such as MED/CGNS/EnSight/VTK"

This adapter:
  - Parses the Code_Saturne XML case file for physics model, BCs, materials
  - Performs SYNTACTIC EXTRACTION of Python case scripts (see the note below)
  - Recognises when a neutral mesh export (MED/CGNS/VTK) is present
  - Documents all limitations in the GapAnalysis

IMPORTANT — SYNTACTIC EXTRACTION vs VALIDATED SETUP MAPPING:
  `parse_python_setup()` is a *syntactic extractor*, not a validated setup
  mapper. It recognises one narrow syntactic shape:

      case.set("<literal key>", "<literal value>")

  and nothing else. A Code_Saturne case script is ordinary Python, so a real
  script can express the same setting in ways this adapter cannot resolve:

    - intermediate variables   ``ref = "k-epsilon"; case.set("model", ref)``
    - computed/concatenated     ``case.set("n", str(4 * mesh.n_cells))``
    - function calls            ``case.set("period", period(0.1, 2.0))``
    - dictionaries              ``params = {...}; case.set("d", params)``
    - loops                     ``for p in walls: case.set(p, "wall")``
    - imports / module state    ``from user_usr import *; cs_ = ...``
    - conditional logic         ``if REYNOLDS > 1e5: case.set(...)``

  Anything that is not a two-string-literal `case.set()` call is therefore
  *silently skipped*. Absence of an extracted entry means "not recognised",
  NOT "not set in the case". The parser deliberately does not attempt to
  evaluate the script; `self._python_extraction` records what was seen so the
  GapAnalysis can report partial, unvalidated coverage.

Corresponds to the C++ header:
  src/cfdx/io/saturne/saturne_adapter.h
"""

from __future__ import annotations

import ast
import io
import json
import math
import os
import re
import tokenize
import unicodedata
from collections import deque
from pathlib import Path
from xml.etree import ElementTree as ET

import numpy as np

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

# Bounds aligned with the neighbouring io modules (schema/converter:
# path/text 4096, collections and gap findings 100_000, mapping-rules
# file 16 MiB, pipeline cell blocks 256, interfaces point elements
# 100M). A setup file or directory scan must stay a bounded
# intermediate representation: distinct entries/BCs/materials/exports
# in a hostile or corrupted input cannot grow the setup past the
# schema cap, and the supported gap findings leave room for the
# truncation note and the blocking findings that must always be
# recorded (or, when the report is already full, for the return value
# to carry the blocking outcome on its own).
_MAX_PATH_CHARS = 4096
_MAX_TEXT_CHARS = 4096
_MAX_ITEMS = 100_000
_MAX_FILE_BYTES = 16 * 1024 * 1024
_MAX_DIR_ENTRIES = 100_000
_MAX_XML_ELEMENTS = 100_000
_MAX_XML_DEPTH = 10_000
_MAX_GAP_SUPPORTED = 99_980
_MAX_CANDIDATE_NAMES = 20
_MAX_CELL_BLOCKS = 256
_MAX_POINT_ELEMENTS = 100_000_000
_MAX_FIELD_ELEMENTS = 100_000_000
_SCAN_BLOCK_ELEMENTS = 65_536
_UNCLEAN_CATEGORIES = frozenset({"Cc", "Cf", "Cs", "Zl", "Zp"})


def _type_name(value: object) -> str:
    name = type(value).__name__
    if type(name) is str and len(name) <= 64 and name.isprintable():
        return name
    return "object"


def _is_clean_text(raw: object, limit: int = _MAX_TEXT_CHARS) -> bool:
    """Text the setup schema can store and a report can print.

    Control/format/line-separator characters and lone surrogates are
    rejected by the schema's text contract, so accepting them here
    only moved the failure to a raw ``ValidationError`` when the value
    was recorded (or a raw gap-report ``ValueError`` when it was not).
    """
    return (
        type(raw) is str
        and len(raw) <= limit
        and not any(unicodedata.category(char) in _UNCLEAN_CATEGORIES for char in raw)
    )


def _checked_path(path: str | Path, name: str = "case_path") -> Path:
    """Resolve a path argument exactly once, fail closed.

    Exact text only: a ``str`` subclass can hook the operations
    ``Path`` performs on it, and a hostile ``__fspath__`` must surface
    as a clean ``TypeError``, never as whatever it raises.
    ``str(bytes)`` would silently turn b"/tmp/case.xml" into the
    literal path "b'/tmp/case.xml'"; reject non-path types instead.
    ``~`` expansion is preserved from the historical behaviour, then
    re-checked: the expanded path is what gets stored. The value is
    never echoed: it can be arbitrarily long.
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


def _safe_name(name: str) -> str:
    """A directory entry name that can always enter a gap detail."""
    return "".join(
        char
        if unicodedata.category(char) not in _UNCLEAN_CATEGORIES
        else f"\\u{ord(char):04x}"
        for char in name
    )[:_MAX_TEXT_CHARS]


def _bounded_error(exc: BaseException) -> str:
    """Bounded, sanitised error text for metadata and gap details.

    Parser errors embed the offending input (a 20 000-digit density
    used to overflow the gap detail limit and crash ``convert()``
    while recording why the file was rejected).
    """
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
    of thousands of BCs) used to make the recording raise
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


def _read_bounded_file(path: Path) -> tuple[bytes | None, str]:
    """Bounded regular-file read: ``(raw, "ok")`` or ``(None, status)``.

    Only regular files are read: opening a FIFO/device would block
    forever waiting for a writer. Status is one of ``"missing"``
    (absent or not a regular file), ``"oversized"`` or
    ``"unreadable"``.
    """
    if not _probe(path, "is_file"):
        return None, "missing"
    try:
        with path.open("rb") as stream:
            raw = stream.read(_MAX_FILE_BYTES + 1)
    except OSError:
        return None, "unreadable"
    if len(raw) > _MAX_FILE_BYTES:
        return None, "oversized"
    return raw, "ok"


def _shown_names(names: list[str]) -> str:
    """Bounded, sanitised name list for a gap detail."""
    shown = ", ".join(_safe_name(name) for name in names[:_MAX_CANDIDATE_NAMES])
    if len(names) > _MAX_CANDIDATE_NAMES:
        shown += f", and {len(names) - _MAX_CANDIDATE_NAMES} more"
    return shown


# XML element name → (section, field) for Code_Saturne
_SATURNE_XML_MAP: dict[str, tuple[str, str]] = {
    "physics_model": ("physics", "physics_model"),
    "turbulence_model": ("physics", "turbulence_model"),
    "energy_model": ("physics", "energy_model"),
    "heat_transfer": ("physics", "energy_model"),
    "multiphase_model": ("physics", "multiphase_model"),
    "transient": ("physics", "transient"),
    "time_step": ("physics", "time_step"),
    "end_time": ("physics", "end_time"),
}


# Python constructs that a Code_Saturne case script may legitimately use to
# express a setting, but that `parse_python_setup()` CANNOT resolve. Their
# presence downgrades the extraction status from "literal_only" to "partial".
# These are counted for reporting only — no attempt is made to evaluate them.
_PYTHON_UNRESOLVABLE_PATTERNS: dict[str, re.Pattern] = {
    "import": re.compile(r"^\s*(?:from\s+\S+\s+import|import\s+\S+)", re.MULTILINE),
    "function_def": re.compile(r"^\s*def\s+\w+\s*\(", re.MULTILINE),
    "for_loop": re.compile(r"^\s*for\s+\w+.*:", re.MULTILINE),
    "while_loop": re.compile(r"^\s*while\s+.*:", re.MULTILINE),
    "conditional": re.compile(r"^\s*(?:if|elif)\s+.*:", re.MULTILINE),
    "dict_literal": re.compile(r"=\s*\{[^{}]*\}"),
    "function_call_value": re.compile(
        r"case\.set\(\s*[\"'][^\"']+[\"']\s*,\s*[\"'][^\"']+[\"']\s*,\s*[^\"')]"
    ),
    "variable_value": re.compile(
        r"case\.set\(\s*[\"'][^\"']+[\"']\s*,\s*(?![\"'])[A-Za-z_]"
    ),
    "f_string": re.compile(r"\bf[\"']"),
    "call_expression": re.compile(r"=\s*[A-Za-z_]\w*\([^\n]*\)"),
}

# Code_Saturne exports this adapter recognises.
_SATURNE_RESULT_EXTS: frozenset[str] = frozenset(
    {".med", ".cgns", ".vtk", ".vtu", ".case", ".geo", ".scl"}
)
# Subset of the above whose field data can ACTUALLY be read (via meshio).
# The rest are detect-only: presence is recorded, contents are not parsed.
_SATURNE_READABLE_RESULT_EXTS: frozenset[str] = frozenset({".vtk", ".vtu"})


def _material_property(attrib: dict, name: str) -> float:
    """Parse a material property attribute.

    Missing/empty means unspecified (0.0, per the schema convention);
    a present value must be a finite, non-negative number.
    """
    raw = (attrib.get(name) or "").strip()
    if not raw:
        return 0.0
    # Never echo an unbounded value into the error: it used to flow
    # into source_metadata and overflow the gap detail limit.
    shown = f": {raw!r}" if len(raw) <= 64 and _is_clean_text(raw) else ""
    if len(raw) > _MAX_TEXT_CHARS:
        raise ValueError(f"invalid Code_Saturne material {name}{shown}")
    try:
        value = float(raw)
    except ValueError:
        raise ValueError(f"invalid Code_Saturne material {name}{shown}") from None
    if not math.isfinite(value) or value < 0.0:
        raise ValueError(f"invalid Code_Saturne material {name}{shown}")
    return value


_TRUE_WORDS = frozenset({"yes", "true", "on", "1"})
_FALSE_WORDS = frozenset({"no", "false", "off", "0"})


def _parse_bool_word(raw: str) -> bool | None:
    """Parse a boolean word; None when the word is not a boolean at all."""
    word = raw.strip().lower()
    if word in _TRUE_WORDS:
        return True
    if word in _FALSE_WORDS:
        return False
    return None


def _type_tokens(raw: str) -> list[str]:
    """Split a BC type/name into lowercase word tokens (camelCase aware)."""
    spaced = re.sub(r"(?<=[a-z0-9])(?=[A-Z])", " ", raw)
    return [tok for tok in re.split(r"[^A-Za-z]+", spaced.lower()) if tok]


def _classify_bc_type(raw: str) -> tuple[BCType, BCValueType] | None:
    """Classify a Code_Saturne BC type by whole tokens, never substrings.

    Substring matching classified ``asymmetric`` as symmetry, ``wallpaper``
    as wall and ``farm`` as far-field. ``inlet_wall`` stays a wall: a wall
    token wins over inlet/outlet tokens.
    """
    tokens = _type_tokens(raw)
    token_set = set(tokens)
    if "wall" in token_set:
        return BCType.WALL, BCValueType.WALL_NO_SLIP
    if "symmetry" in token_set or "sym" in token_set:
        return BCType.SYMMETRY, BCValueType.ZERO_GRADIENT
    if "inlet" in token_set or "input" in token_set:
        return BCType.INLET, BCValueType.FIXED
    if "outlet" in token_set or "output" in token_set:
        return BCType.OUTLET, BCValueType.ZERO_GRADIENT
    if "farfield" in token_set or {"far", "field"} <= token_set:
        return BCType.OUTLET, BCValueType.FIXED
    return None


class SaturneAdapter(SolverAdapter):
    solver_name = "Code_Saturne"
    format_name = "saturne_xml_py"

    def __init__(self, rules: MappingRules | None = None) -> None:
        if rules is not None and type(rules) is not MappingRules:
            # A wrong-typed rules object used to be accepted here and
            # crash mid-parse on the first lookup; a falsy one was
            # silently replaced by the defaults. Exact type only: a
            # subclass can override the lookups and leak its own
            # error mid-parse.
            raise TypeError(
                f"rules must be a MappingRules or None, got {_type_name(rules)}"
            )
        self.rules = rules if rules is not None else MappingRules.load_default()
        self._reset_state()

    def _reset_state(self) -> None:
        self.setup = CaseSetup(
            source=SourceInfo(solver="Code_Saturne", format="saturne_xml_py")
        )
        self._entries: list[dict] = []
        self._neutral_files: list[str] = []
        self._neutral_unclean = 0
        self._scan_truncated = False
        # Status of the Python setup extraction. "status" is always one of:
        #   "not_attempted" — no Python case file was present
        #   "partial"        — literal case.set() calls were extracted, but the
        #                      script contains constructs this adapter cannot
        #                      resolve (see _PYTHON_UNRESOLVABLE_PATTERNS)
        #   "literal_only"   — every case.set() call seen used two string
        #                      literals; still NOT a validated mapping
        self._python_extraction: dict = {
            "status": "not_attempted",
            "entries": 0,
            "unresolved": {},
        }

    def _checked_rules(self) -> None:
        # Rules replaced after construction are re-checked, not
        # trusted: a subclass lookup used to leak its own error
        # mid-parse instead of failing at the call site.
        if type(self.rules) is not MappingRules:
            raise TypeError(
                f"rules must be a MappingRules, got {_type_name(self.rules)}"
            )

    def _checked_setup(self) -> None:
        if type(self.setup) is not CaseSetup:
            raise TypeError(f"setup must be a CaseSetup, got {_type_name(self.setup)}")

    @staticmethod
    def _checked_result(result: ConversionResult) -> None:
        # Exact type only: a subclass can hook assignment and leak
        # its own error instead of recording the conversion.
        if type(result) is not ConversionResult:
            raise TypeError(
                f"result must be a ConversionResult, got {_type_name(result)}"
            )

    def _scan_directory(self, directory: Path) -> dict:
        """One bounded pass over a case directory.

        Examines at most ``_MAX_DIR_ENTRIES`` entries (the converter's
        directory-scan cap) and collects only what the adapter needs:
        sorted .xml/.py candidates and clean neutral exports.
        Unrepresentable neutral names are counted, not stored: their
        path could never enter the setup or a gap detail. A truncated
        or unreadable scan is flagged so ``convert()`` can fail
        closed instead of silently picking from a partial listing.
        """
        candidates: list[Path] = []
        neutral: list[str] = []
        neutral_unclean = 0
        truncated = False
        try:
            entries = directory.iterdir()
            for index, entry in enumerate(entries):
                if index >= _MAX_DIR_ENTRIES:
                    truncated = True
                    break
                if not _probe(entry, "is_file"):
                    continue
                suffix = entry.suffix.lower()
                if suffix in (".xml", ".py"):
                    candidates.append(entry)
                elif suffix in _SATURNE_RESULT_EXTS:
                    if _is_clean_text(str(entry), _MAX_PATH_CHARS):
                        if len(neutral) < _MAX_ITEMS:
                            neutral.append(str(entry))
                    else:
                        neutral_unclean += 1
        except OSError:
            truncated = True
        candidates.sort(key=str)
        neutral.sort()
        return {
            "candidates": candidates,
            "neutral": neutral,
            "neutral_unclean": neutral_unclean,
            "truncated": truncated,
        }

    def detect_source(self, case_path: str | Path, info: SourceInfo) -> bool:
        if type(info) is not SourceInfo:
            raise TypeError(f"info must be a SourceInfo, got {_type_name(info)}")
        p = _checked_path(case_path)
        candidates: list[Path] = []
        if _probe(p, "is_file"):
            candidates.append(p)
        elif _probe(p, "is_dir"):
            candidates = self._scan_directory(p)["candidates"]
        else:
            for suffix in (".xml", ".py"):
                sibling = Path(str(p) + suffix)
                if _is_clean_text(str(sibling), _MAX_PATH_CHARS) and _probe(
                    sibling, "is_file"
                ):
                    candidates.append(sibling)

        for cand in candidates:
            suffix = cand.suffix.lower()
            if suffix not in (".xml", ".py"):
                continue
            if not _is_clean_text(str(cand), _MAX_PATH_CHARS):
                # A candidate whose name the setup cannot store is
                # skipped, not crashed on; a clean sibling can still
                # identify the case.
                continue
            try:
                with cand.open("rb") as f:
                    head = f.read(512).decode(errors="replace")
            except OSError:
                continue
            # Require an actual Code_Saturne marker: a bare "saturne" or
            # "cs_" substring claimed HTML pages and unrelated scripts,
            # and "<case" matched "<caseStudy>".
            if suffix == ".xml":
                matched = bool(
                    re.search(r"<\s*Case(?=[\s>/])", head)
                    or re.search(r"code[_ ]saturne", head, re.IGNORECASE)
                )
            else:
                matched = bool(
                    re.search(r"(?<![\w.])case\.set\s*\(", head)
                    or re.search(r"code[_ ]saturne", head, re.IGNORECASE)
                )
            if matched:
                info.solver = "Code_Saturne"
                info.format = "saturne_xml_py"
                info.case_path = str(cand.parent)
                info.case_name = cand.stem
                info.version = "unknown"
                return True
        return False

    def convert(self, case_path: str | Path, result: ConversionResult) -> bool:
        self._checked_result(result)
        self._checked_rules()
        base = _checked_path(case_path)
        # A conversion never inherits entries/BCs/materials from a
        # previous parse or conversion on the same adapter instance,
        # and never leaves a previous result's fields/mesh visible.
        self._reset_state()
        result.setup = None
        result.source = SourceInfo(
            solver="Code_Saturne", format="saturne_xml_py", version="unknown"
        )
        result.mesh = None
        result.scalar_fields = []
        result.vec_fields = []
        result.available_fields = {}
        result.field_data_source = ""

        xml_file: Path | None = None
        py_file: Path | None = None
        neutral_dir: Path | None = None
        scan: dict | None = None

        if _probe(base, "is_file"):
            if base.suffix.lower() == ".xml":
                xml_file = base
            elif base.suffix.lower() == ".py":
                py_file = base
            neutral_dir = base.parent
        elif _probe(base, "is_dir"):
            # Sorted, case-insensitive candidates: the same
            # deterministic choice detect_source() makes, not
            # filesystem glob order. One bounded pass also collects
            # the neutral exports.
            scan = self._scan_directory(base)
            xml_candidates = [
                f for f in scan["candidates"] if f.suffix.lower() == ".xml"
            ]
            py_candidates = [f for f in scan["candidates"] if f.suffix.lower() == ".py"]
            xml_file = xml_candidates[0] if xml_candidates else None
            py_file = py_candidates[0] if py_candidates else None
        elif base.suffix.lower() == ".xml":
            xml_file = base
        elif base.suffix.lower() == ".py":
            py_file = base
        else:
            # Mirror detect_source(): append, never replace the suffix.
            for suffix in (".xml", ".py"):
                sibling = Path(str(base) + suffix)
                if not _is_clean_text(str(sibling), _MAX_PATH_CHARS):
                    continue
                if suffix == ".xml":
                    xml_file = sibling
                else:
                    py_file = sibling
            # A sibling setup file sits next to its neutral exports,
            # exactly like an explicitly named case file.
            if (xml_file is not None and _probe(xml_file, "is_file")) or (
                py_file is not None and _probe(py_file, "is_file")
            ):
                neutral_dir = base.parent

        if scan is None and neutral_dir is not None:
            scan = self._scan_directory(neutral_dir)
        if scan is not None:
            self._neutral_files = scan["neutral"]
            self._neutral_unclean = scan["neutral_unclean"]
            self._scan_truncated = scan["truncated"]

        blocking = False
        gap = result.gap_report

        if self._scan_truncated:
            # The deterministic xml/py choice and the neutral list
            # cannot be guaranteed from a partial listing.
            blocking = True
            _record(
                gap,
                "unsupported_blocking",
                "config",
                "saturne_scan",
                f"Case directory scan truncated at {_MAX_DIR_ENTRIES} "
                "entries (or unreadable); setup and neutral-export "
                "selection cannot be guaranteed",
                "Pass the intended .xml/.py case file explicitly",
            )

        # Parse XML
        if xml_file is not None and not _is_clean_text(str(xml_file), _MAX_PATH_CHARS):
            blocking = True
            _record(
                gap,
                "unsupported_blocking",
                "config",
                "saturne_xml",
                "Code_Saturne XML setup file name is not representable "
                f"in the case setup: {_safe_name(xml_file.name)}",
                "Rename the XML setup file and re-run the conversion",
            )
        elif xml_file is not None and _probe(xml_file, "exists"):
            if not self.parse_xml_setup(str(xml_file)):
                # A present-but-invalid XML setup must not silently degrade
                # to invented physics/materials with a successful convert().
                blocking = True
                _record(
                    gap,
                    "unsupported_blocking",
                    "config",
                    "saturne_xml",
                    f"Cannot parse Code_Saturne XML setup file: {xml_file}: "
                    f"{self.setup.source_metadata.get('xml_parse_error', 'invalid XML')}",
                    "Fix the XML setup file (well-formed XML, finite non-negative "
                    "material density/viscosity) and re-run the conversion",
                )
        else:
            _record(
                gap,
                "unsupported_nonblocking",
                "config",
                "saturne_xml",
                f"No Code_Saturne XML setup file found at {xml_file}",
                "Code_Saturne XML setup is optional; physics will be approximated",
            )

        # Parse Python
        if py_file is not None and not _is_clean_text(str(py_file), _MAX_PATH_CHARS):
            blocking = True
            _record(
                gap,
                "unsupported_blocking",
                "config",
                "saturne_py",
                "Code_Saturne Python setup file name is not "
                f"representable in the case setup: {_safe_name(py_file.name)}",
                "Rename the Python setup file and re-run the conversion",
            )
        elif py_file is not None and _probe(py_file, "exists"):
            if not self.parse_python_setup(str(py_file)):
                blocking = True
                _record(
                    gap,
                    "unsupported_blocking",
                    "config",
                    "saturne_py",
                    f"Cannot read Code_Saturne Python setup file: {py_file}",
                    "Verify the case script is readable and re-run the conversion",
                )
        else:
            _record(
                gap,
                "unsupported_nonblocking",
                "config",
                "saturne_py",
                f"No Code_Saturne Python setup file found at {py_file}",
                "Code_Saturne Python setup is optional; some BCs may be approximated",
            )

        # Copies, not aliases: mutating the adapter (or reusing it)
        # must not rewrite a result already handed out.
        result.source = self.setup.source.model_copy(deep=True)
        result.setup = self.setup.model_copy(deep=True)

        # Mesh: only reported when a neutral export is available. Detection is
        # not parsing — no mesh geometry is read during convert(). The
        # missing-export blocking finding is recorded once, by
        # _populate_gap_report(); ``blocking`` here carries it even
        # when a full gap report cannot record it.
        if self._neutral_files:
            _record(
                gap,
                "approximated",
                "mesh",
                "neutral_export",
                f"Detected {len(self._neutral_files)} neutral mesh export(s) "
                f"({_shown_names(self._neutral_files)}); file presence only, "
                "mesh not read",
                "Call import_results() on a readable export (.vtk/.vtu) to load mesh and field data",
            )
        else:
            blocking = True
        if self._neutral_unclean:
            _record(
                gap,
                "unsupported_nonblocking",
                "mesh",
                "neutral_export",
                f"{self._neutral_unclean} neutral export(s) have names "
                "that are not representable in the case setup and were "
                "not recorded",
                "Rename the neutral export(s) and re-run the conversion",
            )

        blocking = self._populate_gap_report(gap) or blocking
        try:
            recorded_blocking = gap.has_blocking()
        except Exception:  # noqa: BLE001 - corrupted report, fail closed
            recorded_blocking = True
        return not blocking and not recorded_blocking

        return not result.gap_report.has_blocking()

    def _reset_xml_state(self) -> None:
        """Drop everything a previous XML parse contributed."""
        self._entries = [e for e in self._entries if e["section"] == "python"]
        self.setup.boundary_conditions = []
        self.setup.materials = []
        self.setup.source_metadata.pop("xml_parse_error", None)

    def _apply_physics(self, *, xml_strict: bool) -> list[str]:
        """Rebuild physics fields from XML then Python entries, from defaults.

        Rebuilding (instead of only overwriting recognised keys) means a
        re-parse can never leave stale physics from the previous file.
        Invalid XML values raise ``ValueError`` when ``xml_strict``;
        invalid Python values are returned as unresolved keys and skipped.
        Conflicting duplicate XML keys raise; conflicting duplicate Python
        keys are skipped as ambiguous (never silent last-wins).
        """
        defaults = CaseSetup(
            source=SourceInfo(solver="Code_Saturne", format="saturne_xml_py")
        )
        self.setup.physics_model = defaults.physics_model
        self.setup.turbulence_model = defaults.turbulence_model
        self.setup.energy_model = defaults.energy_model
        self.setup.transient = defaults.transient
        self.setup.solver_mode = defaults.solver_mode
        self.setup.time_step = defaults.time_step
        self.setup.end_time = defaults.end_time

        invalid_python: list[str] = []
        for section in ("physics", "python"):
            entries = [e for e in self._entries if e["section"] == section]
            by_key: dict[str, list[str]] = {}
            for entry in entries:
                by_key.setdefault(entry["key"].strip().lower(), []).append(
                    entry["value"].strip()
                )
            for key, values in by_key.items():
                distinct = {v.lower() for v in values if v}
                if not distinct:
                    continue
                if len(distinct) > 1:
                    if section == "physics" and xml_strict:
                        raise ValueError(
                            f"conflicting Code_Saturne XML values for {key}: "
                            f"{sorted(distinct)}"
                        )
                    if section == "python":
                        invalid_python.append(key)
                    continue
                value = values[0]
                val_lower = value.lower()
                strict = section == "physics" and xml_strict

                def reject(
                    message: str, _strict=strict, _section=section, _key=key
                ) -> None:
                    if _strict:
                        raise ValueError(message)
                    if _section == "python":
                        invalid_python.append(_key)

                if key == "physics_model" or (section == "python" and "physics" in key):
                    if "incompressible" in val_lower:
                        self.setup.physics_model = "incompressible_laminar"
                    elif "navier" in val_lower:
                        self.setup.physics_model = "compressible_navier_stokes"
                    elif "euler" in val_lower:
                        self.setup.physics_model = "compressible_euler"
                    else:
                        reject(f"unrecognised Code_Saturne physics_model: {value!r}")
                elif key == "turbulence_model" or (
                    section == "python" and ("turbulence" in key or "keps" in key)
                ):
                    mapped = self.rules.map_turbulence(value)
                    self.setup.turbulence_model = mapped if mapped else val_lower
                elif key in ("energy_model", "heat_transfer") or (
                    section == "python" and ("energy" in key or "heat" in key)
                ):
                    parsed = _parse_bool_word(value)
                    if parsed is None:
                        reject(f"invalid Code_Saturne {key}: {value!r}")
                    else:
                        self.setup.energy_model = "buoyant" if parsed else "isothermal"
                elif key == "transient" or (section == "python" and "transient" in key):
                    parsed = _parse_bool_word(value)
                    if parsed is None:
                        reject(f"invalid Code_Saturne transient: {value!r}")
                    else:
                        self.setup.transient = parsed
                        self.setup.solver_mode = "transient" if parsed else "steady"
                elif key in ("time_step", "end_time"):
                    try:
                        number = float(value)
                    except ValueError:
                        number = math.nan
                    if (
                        not math.isfinite(number)
                        or number < 0.0
                        or (key == "time_step" and number == 0.0)
                    ):
                        reject(f"invalid Code_Saturne {key}: {value!r}")
                    elif key == "time_step":
                        self.setup.time_step = number
                    else:
                        self.setup.end_time = number
        return invalid_python

    def _fail_xml(self, message: str) -> bool:
        """Reject the XML file leaving no half-parsed setup behind."""
        self._reset_xml_state()
        self._apply_physics(xml_strict=False)
        self.setup.source_metadata = {
            **self.setup.source_metadata,
            "xml_parse_error": message,
        }
        return False

    def parse_xml_setup(self, xml_file: str | Path) -> bool:
        self._checked_rules()
        self._checked_setup()
        path = _checked_path(xml_file, "xml_file")
        # Replacing (not appending to) the previous XML state: a failed
        # re-parse must not leave the previous file's BCs/materials live.
        self._reset_xml_state()
        raw, status = _read_bounded_file(path)
        if raw is None:
            if status == "oversized":
                return self._fail_xml(f"XML setup file exceeds {_MAX_FILE_BYTES} bytes")
            return self._fail_xml("invalid XML structure: cannot read file")

        seen_bc_names: set[str] = set()
        seen_material_names: set[str] = set()

        def _add_entry(key: str, value: str, attributes: dict) -> None:
            value = value.strip()
            if not _is_clean_text(value):
                raise ValueError(
                    f"Code_Saturne XML value for {key} is not "
                    "representable in the case setup"
                )
            if len(self._entries) >= _MAX_ITEMS:
                raise ValueError(f"Code_Saturne XML setup exceeds {_MAX_ITEMS} entries")
            self._entries.append(
                {
                    "key": key,
                    "value": value,
                    "section": _SATURNE_XML_MAP[key][0],
                    "attributes": attributes,
                }
            )

        def _start(elem: ET.Element) -> None:
            tag = elem.tag.split("}")[-1].lower() if type(elem.tag) is str else ""
            # Attribute names are matched case-insensitively; conflicting
            # case variants of the same attribute are an error, not a coin
            # flip over dict order.
            attrib: dict[str, str] = {}
            for attr_name, attr_val in elem.attrib.items():
                lowered = attr_name.lower()
                if lowered in attrib and attrib[lowered] != attr_val:
                    raise ValueError(
                        f"conflicting Code_Saturne XML attribute {lowered}"
                    )
                attrib[lowered] = attr_val

            # Only mapped attributes are retained on entries: copying
            # every attribute of every element made the retained state
            # proportional to irrelevant input text.
            mapped_attrib = {
                name: attrib[name].strip()
                for name in attrib
                if name in _SATURNE_XML_MAP
            }
            for attr_name, attr_val in mapped_attrib.items():
                _add_entry(attr_name, attr_val, dict(mapped_attrib))

            if tag in ("boundary", "boundary_condition"):
                name = (attrib.get("name") or attrib.get("marker") or "").strip()
                if not name:
                    raise ValueError("Code_Saturne boundary condition without a name")
                if not _is_clean_text(name):
                    raise ValueError(
                        "Code_Saturne boundary condition name is not "
                        "representable in the case setup"
                    )
                if name.lower() in seen_bc_names:
                    raise ValueError(
                        f"duplicate Code_Saturne boundary condition {name!r}"
                    )
                if len(self.setup.boundary_conditions) >= _MAX_ITEMS:
                    raise ValueError(
                        f"Code_Saturne XML setup exceeds {_MAX_ITEMS} "
                        "boundary conditions"
                    )
                seen_bc_names.add(name.lower())
                type_raw = (attrib.get("type") or attrib.get("bc_type") or "").strip()
                if not _is_clean_text(type_raw):
                    raise ValueError(
                        "Code_Saturne boundary condition type is not "
                        "representable in the case setup"
                    )
                bc = BoundarySpec(
                    patch_name=name,
                    source_zone_name=name,
                    source_type_name=type_raw,
                )
                mapped = self.rules.map_boundary_type(type_raw.lower())
                bc.type = mapped
                bc.value_type = self.rules.map_bc_value_type(type_raw.lower())
                classified = _classify_bc_type(type_raw)
                if classified is not None:
                    bc.type, bc.value_type = classified
                self.setup.boundary_conditions.append(bc)

            # Materials. A missing/empty property stays 0.0
            # ("unspecified" in the schema) instead of inventing air; a
            # present property must be finite and non-negative.
            # ``dynamic_viscosity`` is accepted as an alias of ``viscosity``
            # instead of being silently dropped to 0.0.
            if tag in ("material", "fluid"):
                name = (attrib.get("name") or "fluid").strip() or "fluid"
                if not _is_clean_text(name):
                    raise ValueError(
                        "Code_Saturne material name is not representable "
                        "in the case setup"
                    )
                if name.lower() in seen_material_names:
                    raise ValueError(f"duplicate Code_Saturne material {name!r}")
                if len(self.setup.materials) >= _MAX_ITEMS:
                    raise ValueError(
                        f"Code_Saturne XML setup exceeds {_MAX_ITEMS} materials"
                    )
                seen_material_names.add(name.lower())
                viscosity = _material_property(attrib, "viscosity")
                alias = _material_property(attrib, "dynamic_viscosity")
                if viscosity and alias and viscosity != alias:
                    raise ValueError(
                        f"conflicting Code_Saturne material viscosity for "
                        f"{name!r}: {viscosity} vs {alias}"
                    )
                mat = MaterialSpec(
                    name=name,
                    density=_material_property(attrib, "density"),
                    dynamic_viscosity=viscosity or alias,
                )
                self.setup.materials.append(mat)

        def _end(elem: ET.Element) -> None:
            tag = elem.tag.split("}")[-1].lower() if type(elem.tag) is str else ""
            if tag in _SATURNE_XML_MAP:
                _add_entry(tag, elem.text or "", {})

        # Streaming parse with cleared elements: building the whole
        # tree (and walking it recursively) made retained memory and
        # stack depth proportional to a hostile file — deeply nested
        # XML used to crash with a raw RecursionError. Element count
        # and depth are capped; expat's own entity-amplification
        # limit rejects billion-laughs inputs as parse errors.
        depth = 0
        elements = 0
        try:
            context = ET.iterparse(io.BytesIO(raw), events=("start", "end"))
            for event, elem in context:
                if event == "start":
                    depth += 1
                    elements += 1
                    if depth > _MAX_XML_DEPTH:
                        raise ValueError(
                            f"Code_Saturne XML nesting exceeds {_MAX_XML_DEPTH} levels"
                        )
                    if elements > _MAX_XML_ELEMENTS:
                        raise ValueError(
                            f"Code_Saturne XML setup exceeds "
                            f"{_MAX_XML_ELEMENTS} elements"
                        )
                    _start(elem)
                else:
                    _end(elem)
                    depth -= 1
                    elem.clear()
            self._apply_physics(xml_strict=True)
        except ET.ParseError as exc:
            return self._fail_xml(f"invalid XML structure: {_bounded_error(exc)}")
        except (ValueError, RecursionError) as exc:
            # A rejected file leaves no half-parsed setup behind.
            return self._fail_xml(_bounded_error(exc))

        self.setup.source.case_path = str(path)
        self.setup.source.case_name = path.stem
        return True

    def _record_python_extraction(self) -> None:
        self.setup.source_metadata = {
            **self.setup.source_metadata,
            "python_extraction": json.dumps(self._python_extraction, sort_keys=True),
        }

    def parse_python_setup(self, py_file: str | Path) -> bool:
        """Syntactically extract literal ``case.set()`` calls from a case script.

        This is *syntactic extraction only*, not a validated setup mapping: the
        script is never executed and non-literal arguments are never evaluated.
        Tokenising (instead of regexing raw text) means ``case.set(...)``
        inside a comment or a string literal is not extracted, and
        ``mycase.set(...)`` is not mistaken for ``case.set(...)``.
        See the module docstring for the full statement of the limitation and
        ``_PYTHON_UNRESOLVABLE_PATTERNS`` for what gets skipped.
        """
        self._checked_rules()
        self._checked_setup()
        path = _checked_path(py_file, "py_file")
        # Replacing the previous Python state, as in parse_xml_setup().
        self._entries = [e for e in self._entries if e["section"] != "python"]
        raw, status = _read_bounded_file(path)
        if raw is None:
            oversized = status == "oversized"
            self._python_extraction = {
                "status": "partial" if oversized else "not_attempted",
                "entries": 0,
                "unresolved": {"oversized_script": 1} if oversized else {},
                "unresolved_case_set_calls": 0,
                "file": str(path),
            }
            self._record_python_extraction()
            self._apply_physics(xml_strict=False)
            return False
        # Universal newlines, as read_text() used to provide.
        text = raw.decode(errors="replace").replace("\r\n", "\n").replace("\r", "\n")

        def _literal(tok: tokenize.TokenInfo) -> str | None:
            if tok.type == tokenize.STRING:
                try:
                    value = ast.literal_eval(tok.string)
                except (SyntaxError, ValueError):
                    return None
                return value if isinstance(value, str) else None
            if tok.type == tokenize.NUMBER:
                return tok.string
            if tok.type == tokenize.NAME and tok.string in (
                "True",
                "False",
                "None",
            ):
                return tok.string.lower()
            return None

        extracted: list[dict] = []
        dropped = 0
        all_set_calls = 0
        entry_budget = max(0, _MAX_ITEMS - len(self._entries))

        # Count unresolvable constructs in code only: blank out comments
        # and string literals so their contents cannot inflate the
        # counts. Segments are joined once; the previous per-character
        # list copy made retained memory several times the file size.
        lines = text.splitlines(keepends=True)
        line_offsets = []
        offset = 0
        for line in lines:
            line_offsets.append(offset)
            offset += len(line)

        def _offset(row: int, col: int) -> int:
            if row - 1 >= len(line_offsets):
                return len(text)
            return min(line_offsets[row - 1] + col, len(text))

        code_segments: list[str] = []
        blanked_up_to = 0

        def _blank(tok: tokenize.TokenInfo) -> None:
            nonlocal blanked_up_to
            start = _offset(*tok.start)
            end = _offset(*tok.end)
            if start < blanked_up_to:
                return
            code_segments.append(text[blanked_up_to:start])
            code_segments.append(re.sub(r"[^\n]", " ", text[start:end]))
            blanked_up_to = end

        # Streaming significant-token scan with a bounded pending
        # window: materialising every token of a large script made
        # retained memory proportional to the token count. The
        # recognised shape is case.set(<str literal>, <literal>);
        # on a mismatch the pending tokens after the first are
        # reprocessed, so a nested case.set() is still seen.
        queue: deque[tokenize.TokenInfo] = deque()
        pending: list[tokenize.TokenInfo] = []
        prev_string = ""

        def _abandon() -> None:
            nonlocal pending, prev_string
            if pending:
                prev_string = pending[0].string
                queue.extendleft(reversed(pending[1:]))
            pending = []

        def _feed(tok: tokenize.TokenInfo) -> None:
            nonlocal all_set_calls, dropped, pending, prev_string
            if not pending:
                if (
                    tok.type == tokenize.NAME
                    and tok.string == "case"
                    and prev_string != "."
                ):
                    pending.append(tok)
                prev_string = tok.string
                return
            pending.append(tok)
            if len(pending) == 2:
                if tok.string != ".":
                    _abandon()
                return
            if len(pending) == 3:
                if tok.type == tokenize.NAME and tok.string == "set":
                    all_set_calls += 1
                else:
                    _abandon()
                return
            shape_ok = (
                (len(pending) == 4 and tok.string == "(")
                or (len(pending) == 5 and tok.type == tokenize.STRING)
                or (len(pending) == 6 and tok.string == ",")
                or len(pending) == 7
                or (len(pending) == 8 and tok.string == ")")
            )
            if not shape_ok:
                _abandon()
                return
            if len(pending) < 8:
                return
            key = _literal(pending[4])
            value = _literal(pending[6])
            if (
                key is not None
                and value is not None
                and key.strip()
                and _is_clean_text(key.strip())
                and _is_clean_text(value.strip())
            ):
                if len(extracted) < entry_budget:
                    extracted.append(
                        {
                            "key": key.strip(),
                            "value": value.strip(),
                            "section": "python",
                            "attributes": {},
                        }
                    )
                else:
                    dropped += 1
            # Consumed whole, extracted or not: an oversized/unclean
            # literal is an unresolved call, never assigned.
            pending = []
            prev_string = ")"

        try:
            for tok in tokenize.generate_tokens(io.StringIO(text).readline):
                if tok.type in (tokenize.COMMENT, tokenize.STRING):
                    _blank(tok)
                if tok.type in (
                    tokenize.COMMENT,
                    tokenize.NL,
                    tokenize.NEWLINE,
                    tokenize.INDENT,
                    tokenize.DEDENT,
                    tokenize.ENCODING if hasattr(tokenize, "ENCODING") else -1,
                    tokenize.ENDMARKER,
                ):
                    continue
                queue.append(tok)
                while queue:
                    _feed(queue.popleft())
        except (tokenize.TokenError, SyntaxError, ValueError) as exc:
            self._python_extraction = {
                "status": "partial",
                "entries": 0,
                "unresolved": {"unparseable_script": 1},
                "unresolved_case_set_calls": 0,
                "file": str(path),
                "error": _bounded_error(exc),
            }
            self._record_python_extraction()
            self._apply_physics(xml_strict=False)
            return False

        code_segments.append(text[blanked_up_to:])
        code_only = "".join(code_segments)

        self._entries.extend(extracted)
        unresolved_calls = max(0, all_set_calls - len(extracted) - dropped)

        unresolved: dict[str, int] = {}
        for label, pattern in _PYTHON_UNRESOLVABLE_PATTERNS.items():
            n = len(pattern.findall(code_only))
            if n:
                unresolved[label] = n
        if dropped:
            unresolved["entries_truncated"] = dropped

        invalid_keys = self._apply_physics(xml_strict=False)
        if invalid_keys:
            unresolved["invalid_or_conflicting_value"] = len(invalid_keys)

        status = "partial" if (unresolved or unresolved_calls) else "literal_only"
        self._python_extraction = {
            "status": status,
            "entries": len(extracted),
            "unresolved": unresolved,
            "unresolved_case_set_calls": unresolved_calls,
            "file": str(path),
        }
        self._record_python_extraction()
        self.setup.source.case_path = str(path)
        self.setup.source.case_name = path.stem
        return True

    @staticmethod
    def _finite_as_float64(arr: np.ndarray) -> bool:
        """Finite when stored as float64, checked in bounded blocks.

        A longdouble coordinate beyond float64 range used to be
        rejected by the cast; checking in its own precision would
        silently store inf downstream. The block cast keeps the
        check from allocating a second copy of a large array.
        """
        if arr.dtype.kind in "iu":
            return True
        flat = arr.reshape(-1)
        with np.errstate(over="ignore", invalid="ignore"):
            for start in range(0, flat.size, _SCAN_BLOCK_ELEMENTS):
                block = flat[start : start + _SCAN_BLOCK_ELEMENTS]
                if not np.all(np.isfinite(block.astype(np.float64))):
                    return False
        return True

    def import_results(
        self, results_path: str | Path, result: ConversionResult
    ) -> bool:
        """Import field data from a Code_Saturne neutral result export.

        Returns True ONLY when field data was actually read into
        ``result.scalar_fields`` / ``result.vec_fields``. Merely noticing that a
        neutral export exists is not a successful import, so the detect-only
        formats record a GapAnalysis finding and return False.
        """
        self._checked_result(result)
        rp = _checked_path(results_path, "results_path")
        suffix = rp.suffix.lower()
        gap = result.gap_report

        if suffix not in _SATURNE_RESULT_EXTS:
            _record(
                gap,
                "unsupported_nonblocking",
                "results",
                "saturne_results",
                f"Code_Saturne results file format '{suffix}' not supported: {rp}",
                f"Use a neutral export format: {', '.join(sorted(_SATURNE_RESULT_EXTS))}",
            )
            return False

        if not _probe(rp, "is_file"):
            _record(
                gap,
                "unsupported_nonblocking",
                "results",
                "saturne_results",
                f"Code_Saturne results file does not exist or is not a "
                f"regular file: {rp}",
                "Verify the export path and re-export from Code_Saturne",
            )
            return False

        if suffix not in _SATURNE_READABLE_RESULT_EXTS:
            _record(
                gap,
                "unsupported_nonblocking",
                "results",
                f"neutral_{suffix[1:]}",
                f"Detected Code_Saturne results in neutral format ({suffix}) but no reader "
                f"is wired up: presence was recorded, no field data was read",
                f"Re-export as a readable format ({', '.join(sorted(_SATURNE_READABLE_RESULT_EXTS))}), "
                f"or convert the {suffix[1:].upper()} file with an external tool first",
            )
            return False

        try:
            import meshio
        except ImportError:
            _record(
                gap,
                "unsupported_nonblocking",
                "results",
                f"neutral_{suffix[1:]}",
                f"Code_Saturne results in {suffix} require the optional 'meshio' dependency, "
                "which is not installed; no field data was read",
                "Install meshio (pip install meshio) and re-run the import",
            )
            return False

        try:
            mesh = meshio.read(str(rp))
        except (Exception, SystemExit) as e:  # noqa: BLE001 - meshio raises arbitrary errors
            # meshio's internal readers call sys.exit(1) on an unreadable file,
            # so SystemExit must be caught here or it kills the whole CLI.
            reason = (
                "meshio could not parse the file"
                if isinstance(e, SystemExit)
                else _bounded_error(e)
            )
            _record(
                gap,
                "unsupported_nonblocking",
                "results",
                f"neutral_{suffix[1:]}",
                f"Failed to read Code_Saturne results from {rp}: {reason}",
                "Re-export the results from Code_Saturne, or use another conversion tool",
            )
            return False

        def _reject(detail: str) -> bool:
            _record(
                gap,
                "unsupported_nonblocking",
                "results",
                f"neutral_{suffix[1:]}",
                detail,
                "Re-export the results from Code_Saturne",
            )
            return False

        # Validate everything before mutating the result: non-finite or
        # length-mismatched fields and out-of-range connectivity used to be
        # imported verbatim, and a re-import duplicated every field.
        # Exact ndarrays only: a masked array would silently drop its
        # mask through np.asarray, and a list/object array is not
        # meshio output this adapter can trust.
        points = getattr(mesh, "points", None)
        if (
            type(points) is not np.ndarray
            or points.ndim != 2
            or points.shape[1] != 3
            or points.shape[0] == 0
            or points.size > _MAX_POINT_ELEMENTS
            or points.dtype.kind not in "fiu"
            or not self._finite_as_float64(points)
        ):
            return _reject(
                f"Read {rp} but its points are not finite XYZ "
                "coordinates; no field data imported"
            )
        n_points = len(points)

        raw_cells = getattr(mesh, "cells", None)
        if type(raw_cells) is not list or len(raw_cells) > _MAX_CELL_BLOCKS:
            return _reject(
                f"Read {rp} but its cell blocks are not a bounded list; "
                "no field data imported"
            )
        cells: dict[str, np.ndarray] = {}
        cell_elements = 0
        for cell_block in raw_cells:
            cell_type = getattr(cell_block, "type", None)
            data = getattr(cell_block, "data", None)
            if (
                type(cell_type) is not str
                or not cell_type
                or len(cell_type) > 64
                or not cell_type.isascii()
                or not cell_type.isprintable()
                or " " in cell_type
                or type(data) is not np.ndarray
                or data.ndim != 2
                or data.shape[1] == 0
                or data.dtype.kind not in "iu"
            ):
                return _reject(
                    f"Read {rp} but a cell block is not bounded 2-D "
                    "integer connectivity; no field data imported"
                )
            cell_elements += data.size
            if cell_elements > _MAX_POINT_ELEMENTS:
                return _reject(
                    f"Read {rp} but its connectivity exceeds "
                    f"{_MAX_POINT_ELEMENTS} elements; no field data imported"
                )
            if data.size and (int(data.min()) < 0 or int(data.max()) >= n_points):
                return _reject(
                    f"Read {rp} but cell block {cell_type!r} "
                    "references points outside the mesh; no field data imported"
                )
            if cell_type in cells and data.size:
                # Merge repeated blocks of one type instead of keeping
                # only the last one.
                cells[cell_type] = np.concatenate([cells[cell_type], data])
            else:
                cells.setdefault(cell_type, data.copy())

        point_data = getattr(mesh, "point_data", None)
        if type(point_data) is not dict:
            return _reject(
                f"Read {rp} but its point data is not a mapping; no field data imported"
            )

        scalars: list[tuple[str, np.ndarray]] = []
        vecs: list[tuple[str, np.ndarray]] = []
        rejected: list[str] = []
        rejected_count = 0
        field_elements = 0

        def _note_rejected(name: object) -> None:
            nonlocal rejected_count
            rejected_count += 1
            if len(rejected) < _MAX_CANDIDATE_NAMES:
                rejected.append(
                    _safe_name(name) if type(name) is str else _type_name(name)
                )

        for index, (name, data) in enumerate(point_data.items()):
            if index >= _MAX_ITEMS or len(scalars) + len(vecs) >= _MAX_ITEMS:
                _note_rejected(name)
                continue
            if (
                type(name) is not str
                or not name.strip()
                or not _is_clean_text(name)
                or type(data) is not np.ndarray
                or data.dtype.kind not in "fiu"
                or len(data) != n_points
                or not (
                    data.ndim == 1 or (data.ndim == 2 and data.shape[1] in (1, 2, 3))
                )
                or field_elements + data.size > _MAX_FIELD_ELEMENTS
                or not self._finite_as_float64(data)
            ):
                # Unrepresentable names (oversized/control) are
                # rejected like non-finite fields: storing them used
                # to crash on the result field validation instead.
                _note_rejected(name)
                continue
            arr = data.astype(np.float64)
            field_elements += data.size
            if arr.ndim == 1:
                scalars.append((name, arr))
            elif arr.shape[1] == 1:
                scalars.append((name, arr[:, 0]))
            else:
                vecs.append((name, arr))

        if rejected_count:
            shown = ", ".join(rejected)
            if rejected_count > len(rejected):
                shown += f", and {rejected_count - len(rejected)} more"
            _record(
                gap,
                "unsupported_nonblocking",
                "results",
                f"neutral_{suffix[1:]}",
                f"Rejected non-finite, non-numeric, unrepresentable or "
                f"length-mismatched field(s) from {rp}: {shown}",
                "Re-export the results from Code_Saturne",
            )
        if not scalars and not vecs:
            return _reject(
                f"Read {rp} but found no usable point data fields; "
                "no field data imported"
            )

        # Existing fields are validated before any mutation: a
        # corrupted field list must not half-import.
        for existing in (result.scalar_fields, result.vec_fields):
            if type(existing) is not list or len(existing) > _MAX_ITEMS:
                return _reject(
                    "Existing result fields are not a bounded list; "
                    "no field data imported"
                )
            for item in existing:
                if (
                    type(item) not in (tuple, list)
                    or len(item) != 2
                    or type(item[0]) is not str
                    or not item[0].strip()
                    or not _is_clean_text(item[0])
                ):
                    return _reject(
                        "Existing result fields are malformed; no field data imported"
                    )

        available = result.available_fields
        if type(available) is not dict or len(available) > _MAX_ITEMS:
            return _reject(
                "Existing available_fields is not a bounded mapping; "
                "no field data imported"
            )
        for category, names in available.items():
            if (
                type(category) is not str
                or not category.strip()
                or not _is_clean_text(category)
                or type(names) not in (list, tuple)
                or len(names) > _MAX_ITEMS
                or any(
                    type(name) is not str
                    or not name.strip()
                    or not _is_clean_text(name)
                    for name in names
                )
            ):
                return _reject(
                    "Existing available_fields is malformed; no field data imported"
                )

        imported_names = {n for n, _ in scalars} | {n for n, _ in vecs}
        kept_scalars = [
            (n, v) for n, v in result.scalar_fields if n not in imported_names
        ]
        kept_vecs = [(n, v) for n, v in result.vec_fields if n not in imported_names]
        # The combined field lists stay within the result cap:
        # excess imported fields are dropped from the end, reported
        # through the rejected-fields finding above on re-import.
        capacity = _MAX_ITEMS - len(kept_scalars) - len(kept_vecs)
        if capacity < 0:
            return _reject(
                "Existing result fields already exceed the field cap; "
                "no field data imported"
            )
        while len(scalars) + len(vecs) > capacity:
            if vecs:
                vecs.pop()
            else:
                scalars.pop()
        if not scalars and not vecs:
            return _reject(
                f"Read {rp} but the result field cap leaves no room; "
                "no field data imported"
            )

        try:
            result.scalar_fields = kept_scalars + scalars
            result.vec_fields = kept_vecs + vecs
            result.available_fields = {
                **result.available_fields,
                "scalar": [n for n, _ in result.scalar_fields],
                "vector": [n for n, _ in result.vec_fields],
            }
            result.field_data_source = str(rp)
            if result.mesh is None:
                result.mesh = {"points": points.copy(), "cells": cells}
        except (TypeError, ValueError):
            return _reject(
                f"Read {rp} but its fields are not representable in "
                "the result; no field data imported"
            )

        _record(
            gap,
            "supported",
            "results",
            f"neutral_{suffix[1:]}",
            f"Read {len(scalars)} scalar and {len(vecs)} vector field(s) from {rp}",
        )
        return True

    @property
    def readable_neutral_exports(self) -> list[str]:
        """Detected neutral exports whose field data can actually be read."""
        if type(self._neutral_files) is not list:
            return []
        return [
            f
            for f in self._neutral_files
            if type(f) is str
            and _is_clean_text(f, _MAX_PATH_CHARS)
            and Path(f).suffix.lower() in _SATURNE_READABLE_RESULT_EXTS
        ]

    def _populate_gap_report(self, gap: GapAnalysis) -> bool:
        """Record setup findings; return True when mesh import blocks.

        Supported findings are budgeted and every recording is
        fail-closed: tens of thousands of entries/BCs/materials used
        to crash on the gap findings cap, losing the conversion and
        its blocking findings.
        """
        if type(gap) is not GapAnalysis:
            raise TypeError(f"gap must be a GapAnalysis, got {_type_name(gap)}")
        budget = _MAX_GAP_SUPPORTED
        truncated = False

        def supported(category: str, feature: str, detail: str) -> bool:
            nonlocal budget, truncated
            if budget <= 0:
                truncated = True
                return False
            if not _record(gap, "supported", category, feature, detail):
                truncated = True
                return False
            budget -= 1
            return True

        xml_entries = [e for e in self._entries if e["section"] != "python"]

        if xml_entries:
            supported(
                "config",
                "saturne_xml",
                f"Code_Saturne XML setup parsed ({len(xml_entries)} recognised element(s)/attribute(s))",
            )
        else:
            _record(
                gap,
                "unsupported_nonblocking",
                "config",
                "saturne_xml",
                "No Code_Saturne XML setup entries were recognised",
                "Provide the XML case file, or map physics/BCs manually in the CFDX setup",
            )

        self._report_python_extraction(gap)

        recording = True
        for entry in self._entries:
            if entry["section"] == "python":
                # Syntactic extraction is reported as approximated above,
                # never as supported per-entry parsing.
                continue
            if not supported(
                "config",
                entry["key"],
                f"Parsed '{entry['key']}' = '{entry['value']}' from setup",
            ):
                recording = False
                break

        if recording:
            for bc in self.setup.boundary_conditions:
                if not supported(
                    "boundary_condition",
                    bc.patch_name,
                    f"Mapped Code_Saturne BC '{bc.source_zone_name}' to {bc.type.value}",
                ):
                    recording = False
                    break

        if recording:
            for mat in self.setup.materials:
                if not supported(
                    "material",
                    mat.name,
                    f"Parsed material '{mat.name}' (ρ={mat.density})",
                ):
                    recording = False
                    break

        if self._neutral_files:
            for nf in self._neutral_files:
                if not _record(
                    gap,
                    "approximated",
                    "mesh",
                    "neutral_export",
                    f"Detected neutral export: {nf} (presence only, contents not read)",
                ):
                    truncated = True
                    break
            _record(
                gap,
                "unsupported_nonblocking",
                "results",
                "neutral_field_data",
                "Neutral exports were detected but no field data was read; "
                f"readable formats are {', '.join(sorted(_SATURNE_READABLE_RESULT_EXTS))}",
                "Call import_results() with a .vtk/.vtu export to populate field data",
            )
            blocking = False
        else:
            _record(
                gap,
                "unsupported_blocking",
                "mesh",
                "neutral_mesh",
                "No neutral mesh export (MED/CGNS/VTK/EnSight) found",
                "Export mesh via: Computation → Export → Select format (MED, CGNS, VTK, EnSight)",
            )
            blocking = True

        if truncated:
            _record(
                gap,
                "approximated",
                "config",
                "gap_truncation",
                "Supported findings beyond the gap report cap were omitted",
                "The setup itself is complete; only per-item findings were truncated",
            )
        return blocking

    def _report_python_extraction(self, gap: GapAnalysis) -> None:
        """Report the Python setup extraction as partial, never as full support."""
        ex = self._python_extraction
        status = ex["status"]

        if status == "not_attempted":
            _record(
                gap,
                "unsupported_nonblocking",
                "config",
                "saturne_py",
                "No Code_Saturne Python case script was found or parsed",
                "Provide the case .py file, or set up boundaries/physics manually",
            )
            return

        detail = (
            f"Syntactic extraction only: {ex['entries']} literal case.set() call(s) "
            f"recognised in {ex.get('file', 'the case script')}. This is NOT a validated "
            f"setup mapping — the script is never executed."
        )

        if status == "literal_only":
            _record(
                gap,
                "approximated",
                "config",
                "saturne_py",
                detail
                + " No unresolvable constructs were detected, but the mapping remains unvalidated.",
            )
            return

        reasons = ", ".join(f"{k}×{v}" for k, v in sorted(ex["unresolved"].items()))
        missed = ex.get("unresolved_case_set_calls", 0)
        _record(
            gap,
            "approximated",
            "config",
            "saturne_py",
            detail + f" Unresolvable constructs found ({reasons}); "
            f"{missed} case.set() call(s) with non-literal arguments were skipped entirely.",
        )
        _record(
            gap,
            "unsupported_nonblocking",
            "features",
            "python_scripting",
            "Code_Saturne Python scripting is only syntactically scanned. Settings expressed as "
            "intermediate variables, expressions, function calls, dictionaries, loops, imports or "
            "computed values are not extracted and cannot be distinguished from unset settings.",
            "Review the case script manually and confirm every boundary and physics option in the CFDX setup",
        )
        _record(
            gap,
            "unsupported_nonblocking",
            "features",
            "user_subscripts",
            "User subroutines (.usr files) not supported",
            "Verify user subroutines are translated to CFDX equivalent models",
        )
        _record(
            gap,
            "unsupported_nonblocking",
            "features",
            "multiphase_advanced",
            "Advanced multiphase models (lift, turbulent dispersion, etc.) may not fully translate",
            "Review multiphase model settings in CFDX setup",
        )
        _record(
            gap,
            "unsupported_nonblocking",
            "features",
            "radiation",
            "Code_Saturne radiation models not mapped",
            "Configure radiation manually in CFDX if required",
        )
        _record(
            gap,
            "unsupported_nonblocking",
            "features",
            "anisotropy",
            "Anisotropic conductivity and permeability tensors not supported",
            "Review material anisotropy in CFDX setup",
        )
