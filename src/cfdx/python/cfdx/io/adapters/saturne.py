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
import re
import tokenize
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
    try:
        value = float(raw)
    except ValueError:
        raise ValueError(f"invalid Code_Saturne material {name}: {raw!r}") from None
    if not math.isfinite(value) or value < 0.0:
        raise ValueError(f"invalid Code_Saturne material {name}: {raw!r}")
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
        self.rules = rules or MappingRules.load_default()
        self.setup = CaseSetup(
            source=SourceInfo(solver="Code_Saturne", format="saturne_xml_py")
        )
        self._entries: list[dict] = []
        self._neutral_files: list[str] = []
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

    def detect_source(self, case_path: str, info: SourceInfo) -> bool:
        p = Path(str(case_path)).expanduser()
        candidates: list[Path] = []
        if p.is_file():
            candidates.append(p)
        elif p.is_dir():
            candidates = sorted(
                f
                for f in p.iterdir()
                if f.is_file() and f.suffix.lower() in (".xml", ".py")
            )
        else:
            for f in (p, Path(str(p) + ".xml"), Path(str(p) + ".py")):
                if f.is_file():
                    candidates.append(f)

        for cand in candidates:
            suffix = cand.suffix.lower()
            if suffix not in (".xml", ".py"):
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
        # A conversion never inherits entries/BCs/materials from a previous
        # parse or conversion on the same adapter instance.
        self.setup = CaseSetup(
            source=SourceInfo(solver="Code_Saturne", format="saturne_xml_py")
        )
        self._entries = []
        self._neutral_files = []
        self._python_extraction = {
            "status": "not_attempted",
            "entries": 0,
            "unresolved": {},
        }
        base = Path(str(case_path)).expanduser()
        xml_file: Path | None = None
        py_file: Path | None = None

        if base.is_file():
            if base.suffix.lower() == ".xml":
                xml_file = base
            elif base.suffix.lower() == ".py":
                py_file = base
        elif base.is_dir():
            # Sorted, case-insensitive candidates: the same deterministic
            # choice detect_source() makes, not filesystem glob order.
            files = sorted(f for f in base.iterdir() if f.is_file())
            xml_candidates = [f for f in files if f.suffix.lower() == ".xml"]
            py_candidates = [f for f in files if f.suffix.lower() == ".py"]
            xml_file = xml_candidates[0] if xml_candidates else None
            py_file = py_candidates[0] if py_candidates else None
        elif base.suffix.lower() == ".xml":
            xml_file = base
        elif base.suffix.lower() == ".py":
            py_file = base
        else:
            # Mirror detect_source(): append, never replace the suffix.
            xml_file = Path(str(base) + ".xml")
            py_file = Path(str(base) + ".py")

        # Parse XML
        if xml_file and xml_file.exists():
            if not self.parse_xml_setup(str(xml_file)):
                # A present-but-invalid XML setup must not silently degrade
                # to invented physics/materials with a successful convert().
                result.gap_report.unsupported_blocking(
                    "config",
                    "saturne_xml",
                    f"Cannot parse Code_Saturne XML setup file: {xml_file}: "
                    f"{self.setup.source_metadata.get('xml_parse_error', 'invalid XML')}",
                    "Fix the XML setup file (well-formed XML, finite non-negative "
                    "material density/viscosity) and re-run the conversion",
                )
        else:
            result.gap_report.unsupported_nonblocking(
                "config",
                "saturne_xml",
                f"No Code_Saturne XML setup file found at {xml_file}",
                "Code_Saturne XML setup is optional; physics will be approximated",
            )

        # Parse Python
        if py_file and py_file.exists():
            if not self.parse_python_setup(str(py_file)):
                result.gap_report.unsupported_blocking(
                    "config",
                    "saturne_py",
                    f"Cannot read Code_Saturne Python setup file: {py_file}",
                    "Verify the case script is readable and re-run the conversion",
                )
        else:
            result.gap_report.unsupported_nonblocking(
                "config",
                "saturne_py",
                f"No Code_Saturne Python setup file found at {py_file}",
                "Code_Saturne Python setup is optional; some BCs may be approximated",
            )

        # Detect neutral mesh exports
        self._detect_neutral_exports(base)

        result.source = self.setup.source
        result.setup = self.setup.model_copy(deep=True)

        # Mesh: only reported when a neutral export is available. Detection is
        # not parsing — no mesh geometry is read during convert().
        if self._neutral_files:
            result.gap_report.approximated(
                "mesh",
                "neutral_export",
                f"Detected {len(self._neutral_files)} neutral mesh export(s) "
                f"({', '.join(self._neutral_files)}); file presence only, mesh not read",
                "Call import_results() on a readable export (.vtk/.vtu) to load mesh and field data",
            )
        else:
            result.gap_report.unsupported_blocking(
                "mesh",
                "neutral_mesh",
                "No neutral mesh export (MED/CGNS/VTK/EnSight) found for Code_Saturne mesh import",
                "Export mesh via: Computation → Export → Select format (MED, CGNS, VTK, EnSight)",
            )

        self._populate_gap_report(result.gap_report)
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

    def parse_xml_setup(self, xml_file: str) -> bool:
        # Replacing (not appending to) the previous XML state: a failed
        # re-parse must not leave the previous file's BCs/materials live.
        self._reset_xml_state()
        try:
            tree = ET.parse(xml_file)
        except (ET.ParseError, OSError) as exc:
            self._apply_physics(xml_strict=False)
            self.setup.source_metadata = {
                **self.setup.source_metadata,
                "xml_parse_error": f"invalid XML structure: {exc}",
            }
            return False

        root = tree.getroot()
        seen_bc_names: set[str] = set()
        seen_material_names: set[str] = set()

        def _walk(elem: ET.Element) -> None:
            tag = elem.tag.split("}")[-1].lower()
            text = (elem.text or "").strip()
            # Attribute names are matched case-insensitively; conflicting
            # case variants of the same attribute are an error, not a coin
            # flip over dict order.
            attrib: dict[str, str] = {}
            for attr_name, attr_val in elem.attrib.items():
                lowered = attr_name.lower()
                if lowered in attrib and attrib[lowered] != attr_val:
                    raise ValueError(
                        f"conflicting Code_Saturne XML attribute {lowered}: "
                        f"{attrib[lowered]!r} vs {attr_val!r}"
                    )
                attrib[lowered] = attr_val

            for attr_name, attr_val in attrib.items():
                if attr_name in _SATURNE_XML_MAP:
                    sec, _field = _SATURNE_XML_MAP[attr_name]
                    self._entries.append(
                        {
                            "key": attr_name,
                            "value": attr_val.strip(),
                            "section": sec,
                            "attributes": dict(attrib),
                        }
                    )

            if tag in _SATURNE_XML_MAP:
                sec, _field = _SATURNE_XML_MAP[tag]
                self._entries.append(
                    {
                        "key": tag,
                        "value": text,
                        "section": sec,
                        "attributes": dict(attrib),
                    }
                )

            if tag in ("boundary", "boundary_condition"):
                name = (attrib.get("name") or attrib.get("marker") or "").strip()
                if not name:
                    raise ValueError("Code_Saturne boundary condition without a name")
                if name.lower() in seen_bc_names:
                    raise ValueError(
                        f"duplicate Code_Saturne boundary condition {name!r}"
                    )
                seen_bc_names.add(name.lower())
                type_raw = (attrib.get("type") or attrib.get("bc_type") or "").strip()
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
                if name.lower() in seen_material_names:
                    raise ValueError(f"duplicate Code_Saturne material {name!r}")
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

            for child in elem:
                _walk(child)

        try:
            _walk(root)
            self._apply_physics(xml_strict=True)
        except ValueError as exc:
            # A rejected file leaves no half-parsed setup behind.
            self._reset_xml_state()
            self._apply_physics(xml_strict=False)
            self.setup.source_metadata = {
                **self.setup.source_metadata,
                "xml_parse_error": str(exc),
            }
            return False

        self.setup.source.case_path = xml_file
        self.setup.source.case_name = Path(xml_file).stem
        return True

    def parse_python_setup(self, py_file: str) -> bool:
        """Syntactically extract literal ``case.set()`` calls from a case script.

        This is *syntactic extraction only*, not a validated setup mapping: the
        script is never executed and non-literal arguments are never evaluated.
        Tokenising (instead of regexing raw text) means ``case.set(...)``
        inside a comment or a string literal is not extracted, and
        ``mycase.set(...)`` is not mistaken for ``case.set(...)``.
        See the module docstring for the full statement of the limitation and
        ``_PYTHON_UNRESOLVABLE_PATTERNS`` for what gets skipped.
        """
        # Replacing the previous Python state, as in parse_xml_setup().
        self._entries = [e for e in self._entries if e["section"] != "python"]
        try:
            text = Path(py_file).read_text(errors="replace")
        except OSError:
            self._python_extraction = {
                "status": "not_attempted",
                "entries": 0,
                "unresolved": {},
                "unresolved_case_set_calls": 0,
                "file": str(py_file),
            }
            self.setup.source_metadata = {
                **self.setup.source_metadata,
                "python_extraction": json.dumps(
                    self._python_extraction, sort_keys=True
                ),
            }
            self._apply_physics(xml_strict=False)
            return False

        try:
            tokens = list(tokenize.generate_tokens(io.StringIO(text).readline))
        except (tokenize.TokenError, SyntaxError, ValueError) as exc:
            self._python_extraction = {
                "status": "partial",
                "entries": 0,
                "unresolved": {"unparseable_script": 1},
                "unresolved_case_set_calls": 0,
                "file": str(py_file),
                "error": str(exc),
            }
            self.setup.source_metadata = {
                **self.setup.source_metadata,
                "python_extraction": json.dumps(
                    self._python_extraction, sort_keys=True
                ),
            }
            self._apply_physics(xml_strict=False)
            return False

        significant = [
            tok
            for tok in tokens
            if tok.type
            not in (
                tokenize.COMMENT,
                tokenize.NL,
                tokenize.NEWLINE,
                tokenize.INDENT,
                tokenize.DEDENT,
                tokenize.ENCODING if hasattr(tokenize, "ENCODING") else -1,
            )
        ]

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
        all_set_calls = 0
        i = 0
        while i < len(significant):
            tok = significant[i]
            is_case_set = (
                tok.type == tokenize.NAME
                and tok.string == "case"
                and i + 2 < len(significant)
                and significant[i + 1].string == "."
                and significant[i + 2].type == tokenize.NAME
                and significant[i + 2].string == "set"
                and not (i > 0 and significant[i - 1].string == ".")
            )
            if not is_case_set:
                i += 1
                continue
            all_set_calls += 1
            # The recognised shape: case.set(<str literal>, <literal>)
            shape = significant[i + 3 : i + 8]
            if (
                len(shape) == 5
                and shape[0].string == "("
                and shape[1].type == tokenize.STRING
                and shape[2].string == ","
                and shape[4].string == ")"
            ):
                key = _literal(shape[1])
                value = _literal(shape[3])
                if key is not None and value is not None and key.strip():
                    extracted.append(
                        {
                            "key": key.strip(),
                            "value": value.strip() if isinstance(value, str) else value,
                            "section": "python",
                            "attributes": {},
                        }
                    )
                    i += 8
                    continue
            i += 3

        self._entries.extend(extracted)
        unresolved_calls = max(0, all_set_calls - len(extracted))

        # Count unresolvable constructs in code only: blank out comments
        # and string literals so their contents cannot inflate the counts.
        code_chars = list(text)
        lines = text.splitlines(keepends=True)
        line_offsets = []
        offset = 0
        for line in lines:
            line_offsets.append(offset)
            offset += len(line)
        for tok in tokens:
            if tok.type in (tokenize.COMMENT, tokenize.STRING):
                (srow, scol), (erow, ecol) = tok.start, tok.end
                for row in range(srow, erow + 1):
                    if row - 1 >= len(line_offsets):
                        continue
                    start_col = scol if row == srow else 0
                    end_col = ecol if row == erow else len(lines[row - 1])
                    base = line_offsets[row - 1]
                    for pos in range(base + start_col, base + end_col):
                        if pos < len(code_chars) and code_chars[pos] != "\n":
                            code_chars[pos] = " "
        code_only = "".join(code_chars)

        unresolved: dict[str, int] = {}
        for label, pattern in _PYTHON_UNRESOLVABLE_PATTERNS.items():
            n = len(pattern.findall(code_only))
            if n:
                unresolved[label] = n

        invalid_keys = self._apply_physics(xml_strict=False)
        if invalid_keys:
            unresolved["invalid_or_conflicting_value"] = len(invalid_keys)

        status = "partial" if (unresolved or unresolved_calls) else "literal_only"
        self._python_extraction = {
            "status": status,
            "entries": len(extracted),
            "unresolved": unresolved,
            "unresolved_case_set_calls": unresolved_calls,
            "file": str(py_file),
        }
        self.setup.source_metadata = {
            **self.setup.source_metadata,
            "python_extraction": json.dumps(self._python_extraction, sort_keys=True),
        }
        self.setup.source.case_path = py_file
        self.setup.source.case_name = Path(py_file).stem
        return True

    def import_results(self, results_path: str, result: ConversionResult) -> bool:
        """Import field data from a Code_Saturne neutral result export.

        Returns True ONLY when field data was actually read into
        ``result.scalar_fields`` / ``result.vec_fields``. Merely noticing that a
        neutral export exists is not a successful import, so the detect-only
        formats record a GapAnalysis finding and return False.
        """
        rp = Path(str(results_path)).expanduser()
        suffix = rp.suffix.lower()

        if suffix not in _SATURNE_RESULT_EXTS:
            result.gap_report.unsupported_nonblocking(
                "results",
                "saturne_results",
                f"Code_Saturne results file format '{suffix}' not supported: {results_path}",
                f"Use a neutral export format: {', '.join(sorted(_SATURNE_RESULT_EXTS))}",
            )
            return False

        if not rp.is_file():
            result.gap_report.unsupported_nonblocking(
                "results",
                "saturne_results",
                f"Code_Saturne results file does not exist: {results_path}",
                "Verify the export path and re-export from Code_Saturne",
            )
            return False

        if suffix not in _SATURNE_READABLE_RESULT_EXTS:
            result.gap_report.unsupported_nonblocking(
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
            result.gap_report.unsupported_nonblocking(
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
                else str(e)
            )
            result.gap_report.unsupported_nonblocking(
                "results",
                f"neutral_{suffix[1:]}",
                f"Failed to read Code_Saturne results from {results_path}: {reason}",
                "Re-export the results from Code_Saturne, or use another conversion tool",
            )
            return False

        # Validate everything before mutating the result: non-finite or
        # length-mismatched fields and out-of-range connectivity used to be
        # imported verbatim, and a re-import duplicated every field.
        points = (
            np.asarray(mesh.points)
            if getattr(mesh, "points", None) is not None
            else None
        )
        if (
            points is None
            or points.ndim != 2
            or points.shape[1] != 3
            or points.dtype.kind not in "fiu"
            or not np.all(np.isfinite(points.astype(np.float64)))
        ):
            result.gap_report.unsupported_nonblocking(
                "results",
                f"neutral_{suffix[1:]}",
                f"Read {results_path} but its points are not finite XYZ "
                "coordinates; no field data imported",
                "Re-export the results from Code_Saturne",
            )
            return False
        n_points = len(points)

        cells: dict[str, np.ndarray] = {}
        for cell_block in mesh.cells or []:
            data = np.asarray(cell_block.data)
            if data.size and (
                data.dtype.kind not in "iu"
                or int(data.min()) < 0
                or int(data.max()) >= n_points
            ):
                result.gap_report.unsupported_nonblocking(
                    "results",
                    f"neutral_{suffix[1:]}",
                    f"Read {results_path} but cell block {cell_block.type!r} "
                    "references points outside the mesh; no field data imported",
                    "Re-export the results from Code_Saturne",
                )
                return False
            if cell_block.type in cells and data.size:
                # Merge repeated blocks of one type instead of keeping
                # only the last one.
                cells[cell_block.type] = np.concatenate([cells[cell_block.type], data])
            else:
                cells.setdefault(cell_block.type, data)

        scalars: list[tuple[str, np.ndarray]] = []
        vecs: list[tuple[str, np.ndarray]] = []
        rejected: list[str] = []
        for name, data in (mesh.point_data or {}).items():
            arr = np.asarray(data)
            if arr.dtype.kind not in "fiu" or len(arr) != n_points:
                rejected.append(name)
                continue
            arr = arr.astype(np.float64)
            if not np.all(np.isfinite(arr)):
                rejected.append(name)
                continue
            if arr.ndim == 1:
                scalars.append((name, arr))
            elif arr.ndim == 2 and arr.shape[1] == 1:
                scalars.append((name, arr[:, 0]))
            elif arr.ndim == 2 and arr.shape[1] in (2, 3):
                vecs.append((name, arr))
            else:
                rejected.append(name)

        if rejected:
            result.gap_report.unsupported_nonblocking(
                "results",
                f"neutral_{suffix[1:]}",
                f"Rejected non-finite, non-numeric or length-mismatched "
                f"field(s) from {results_path}: {', '.join(sorted(rejected))}",
                "Re-export the results from Code_Saturne",
            )
        if not scalars and not vecs:
            result.gap_report.unsupported_nonblocking(
                "results",
                f"neutral_{suffix[1:]}",
                f"Read {results_path} but found no usable point data fields; no field data imported",
                "Ensure the export includes solution fields (velocity, pressure, ...)",
            )
            return False

        imported_names = {n for n, _ in scalars} | {n for n, _ in vecs}
        result.scalar_fields = [
            (n, v) for n, v in result.scalar_fields if n not in imported_names
        ] + scalars
        result.vec_fields = [
            (n, v) for n, v in result.vec_fields if n not in imported_names
        ] + vecs
        result.available_fields = {
            **result.available_fields,
            "scalar": [n for n, _ in result.scalar_fields],
            "vector": [n for n, _ in result.vec_fields],
        }
        result.field_data_source = str(rp)
        if result.mesh is None:
            result.mesh = {"points": points, "cells": cells}

        result.gap_report.supported(
            "results",
            f"neutral_{suffix[1:]}",
            f"Read {len(scalars)} scalar and {len(vecs)} vector field(s) from {results_path}",
        )
        return True

    @property
    def readable_neutral_exports(self) -> list[str]:
        """Detected neutral exports whose field data can actually be read."""
        return [
            f
            for f in self._neutral_files
            if Path(f).suffix.lower() in _SATURNE_READABLE_RESULT_EXTS
        ]

    def _detect_neutral_exports(self, base: Path) -> None:
        # A case file (.xml/.py) sits next to its neutral exports, exactly
        # like a case directory contains them: scan the containing
        # directory in both cases. Only regular files count (a directory
        # named ``mesh.vtk`` is not an export) and the suffix match is
        # case-insensitive, as in import_results().
        if base.is_dir():
            search_dir = base
        elif base.is_file():
            search_dir = base.parent
        else:
            self._neutral_files = []
            return
        try:
            entries = list(search_dir.iterdir())
        except OSError:
            entries = []
        self._neutral_files = sorted(
            str(f)
            for f in entries
            if f.is_file() and f.suffix.lower() in _SATURNE_RESULT_EXTS
        )

    def _populate_gap_report(self, gap: GapAnalysis) -> None:
        xml_entries = [e for e in self._entries if e["section"] != "python"]

        if xml_entries:
            gap.supported(
                "config",
                "saturne_xml",
                f"Code_Saturne XML setup parsed ({len(xml_entries)} recognised element(s)/attribute(s))",
            )
        else:
            gap.unsupported_nonblocking(
                "config",
                "saturne_xml",
                "No Code_Saturne XML setup entries were recognised",
                "Provide the XML case file, or map physics/BCs manually in the CFDX setup",
            )

        self._report_python_extraction(gap)

        for entry in self._entries:
            if entry["section"] == "python":
                # Syntactic extraction is reported as approximated above,
                # never as supported per-entry parsing.
                continue
            gap.supported(
                "config",
                entry["key"],
                f"Parsed '{entry['key']}' = '{entry['value']}' from setup",
            )

        for bc in self.setup.boundary_conditions:
            gap.supported(
                "boundary_condition",
                bc.patch_name,
                f"Mapped Code_Saturne BC '{bc.source_zone_name}' to {bc.type.value}",
            )

        for mat in self.setup.materials:
            gap.supported(
                "material", mat.name, f"Parsed material '{mat.name}' (ρ={mat.density})"
            )

        if self._neutral_files:
            for nf in self._neutral_files:
                gap.approximated(
                    "mesh",
                    "neutral_export",
                    f"Detected neutral export: {nf} (presence only, contents not read)",
                )
            gap.unsupported_nonblocking(
                "results",
                "neutral_field_data",
                "Neutral exports were detected but no field data was read; "
                f"readable formats are {', '.join(sorted(_SATURNE_READABLE_RESULT_EXTS))}",
                "Call import_results() with a .vtk/.vtu export to populate field data",
            )
        else:
            gap.unsupported_blocking(
                "mesh",
                "neutral_mesh",
                "No neutral mesh export (MED/CGNS/VTK/EnSight) found",
                "Export mesh via: Computation → Export → Select format (MED, CGNS, VTK, EnSight)",
            )

    def _report_python_extraction(self, gap: GapAnalysis) -> None:
        """Report the Python setup extraction as partial, never as full support."""
        ex = self._python_extraction
        status = ex["status"]

        if status == "not_attempted":
            gap.unsupported_nonblocking(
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
            gap.approximated(
                "config",
                "saturne_py",
                detail
                + " No unresolvable constructs were detected, but the mapping remains unvalidated.",
            )
            return

        reasons = ", ".join(f"{k}×{v}" for k, v in sorted(ex["unresolved"].items()))
        missed = ex.get("unresolved_case_set_calls", 0)
        gap.approximated(
            "config",
            "saturne_py",
            detail + f" Unresolvable constructs found ({reasons}); "
            f"{missed} case.set() call(s) with non-literal arguments were skipped entirely.",
        )
        gap.unsupported_nonblocking(
            "features",
            "python_scripting",
            "Code_Saturne Python scripting is only syntactically scanned. Settings expressed as "
            "intermediate variables, expressions, function calls, dictionaries, loops, imports or "
            "computed values are not extracted and cannot be distinguished from unset settings.",
            "Review the case script manually and confirm every boundary and physics option in the CFDX setup",
        )
        gap.unsupported_nonblocking(
            "features",
            "user_subscripts",
            "User subroutines (.usr files) not supported",
            "Verify user subroutines are translated to CFDX equivalent models",
        )
        gap.unsupported_nonblocking(
            "features",
            "multiphase_advanced",
            "Advanced multiphase models (lift, turbulent dispersion, etc.) may not fully translate",
            "Review multiphase model settings in CFDX setup",
        )
        gap.unsupported_nonblocking(
            "features",
            "radiation",
            "Code_Saturne radiation models not mapped",
            "Configure radiation manually in CFDX if required",
        )
        gap.unsupported_nonblocking(
            "features",
            "anisotropy",
            "Anisotropic conductivity and permeability tensors not supported",
            "Review material anisotropy in CFDX setup",
        )
