"""OpenFOAM case directory adapter for CFDX I/O.

Parses OpenFOAM case directory structure:
  - constant/polyMesh/points, faces, owner, neighbour, boundary
  - 0/ field files (U, p, T, etc.)

Corresponds to the C++ header:
  src/cfdx/io/openfoam/openfoam_importer.h
"""

from __future__ import annotations

import json
import math
import os
import re
import stat
import unicodedata
from pathlib import Path

import numpy as np

from cfdx.io.gap_analysis import GapAnalysis
from cfdx.io.interfaces import ConversionResult, SolverAdapter
from cfdx.io.mapping_rules import MappingRules
from cfdx.io.schema import BCType, BCValueType, BoundarySpec, CaseSetup, SourceInfo

_FIELD_DIMS = {"scalar": 1, "vector": 3, "symmTensor": 6, "tensor": 9}

# Bounds aligned with the neighbouring io modules (schema/converter:
# path/text 4096, collections 100_000, field/point elements
# 100_000_000). Mesh and field files are whole-file ASCII parses, so
# they get a generous but finite byte cap instead of an unbounded
# read; setup dictionaries and boundary files are small text and get
# the 16 MiB cap the other adapters use.
_MAX_PATH_CHARS = 4096
_MAX_TEXT_CHARS = 4096
_MAX_ITEMS = 100_000
_MAX_DIR_ENTRIES = 100_000
_MAX_MESH_FILE_BYTES = 512 * 1024 * 1024
_MAX_FIELD_FILE_BYTES = 512 * 1024 * 1024
_MAX_TEXT_FILE_BYTES = 16 * 1024 * 1024
_MAX_METADATA_CHARS = 16 * 1024 * 1024
_MAX_POINT_ELEMENTS = 100_000_000
_MAX_FIELD_ELEMENTS = 100_000_000
_MAX_TOKEN_CHARS = 128
_MAX_INT_DIGITS = 18
_UNCLEAN_CATEGORIES = frozenset({"Cc", "Cf", "Cs", "Zl", "Zp"})
_PATH_TYPES = frozenset({Path, type(Path())})
_NUMBER_RE = re.compile(r"[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?")
_INT_RE = re.compile(r"-?\d+")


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
    ``str(bytes)``/``str(123)`` would silently turn a wrong-typed
    argument into a literal path; reject non-path types instead.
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
    """Bounded, sanitised error text for gap details.

    Parser errors embed the offending input (a 20 000-digit count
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
    of thousands of fields) used to make the recording raise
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
    forever waiting for a writer (a FIFO ``points`` file used to hang
    ``convert()``). The file is never loaded past ``max_bytes``.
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
        return raw.decode("utf-8")
    except UnicodeDecodeError:
        raise ValueError(
            f"{label} {_safe_name(str(path))} is not valid UTF-8 text"
        ) from None


def _parse_int_token(token: str) -> int | None:
    """Exact bounded integer token; ``None`` when malformed.

    Digit count is capped before ``int()`` so a hostile 5 000-digit
    count is a clean parse error, not Python's conversion-limit
    ``ValueError`` echoing the token length into a gap detail.
    """
    if len(token) > _MAX_INT_DIGITS or not _INT_RE.fullmatch(token):
        return None
    return int(token)


def _parse_float_token(token: str) -> float | None:
    """Exact bounded finite float token; ``None`` when malformed.

    ``float()`` alone accepts Python spellings OpenFOAM never writes
    (``1_0``, ``nan``, ``inf``) and silently reinterpreted them.
    """
    if len(token) > _MAX_TOKEN_CHARS or not _NUMBER_RE.fullmatch(token):
        return None
    value = float(token)
    return value if math.isfinite(value) else None


def _strip_comments(content: str) -> str:
    content = re.sub(r"/\*.*?\*/", " ", content, flags=re.DOTALL)
    return re.sub(r"//[^\n]*", " ", content)


def _extract_foam_block(content: str):
    """Extract the first parenthesised list block from a FoamFile ascii file.

    Returns ``(block, count)`` where ``block`` is the comment-stripped text
    inside the block and ``count`` is the integer written just before the
    opening parenthesis (``None`` when absent).  Returns ``(None, None)``
    when no complete list block is present.  Trailing content after the
    block (beyond ``;``) is malformed, not silently ignored: a second
    list after ``owner`` used to be dropped without a word.
    """
    if type(content) is not str:
        raise TypeError(f"content must be a string, got {_type_name(content)}")
    if len(content) > _MAX_MESH_FILE_BYTES:
        raise ValueError(f"OpenFOAM list content exceeds {_MAX_MESH_FILE_BYTES} bytes")
    content = _strip_comments(content)
    start = content.find("(")
    if start < 0:
        return None, None

    depth = 0
    end = -1
    for i in range(start, len(content)):
        ch = content[i]
        if ch == "(":
            depth += 1
        elif ch == ")":
            depth -= 1
            if depth == 0:
                end = i
                break
    if end < 0:
        return None, None
    if content[end + 1 :].strip(" \t\r\n;"):
        raise ValueError("Trailing content after OpenFOAM list block")

    count = None
    prefix_match = re.search(r"(?<![\w.])(-?\d+)\s*$", content[:start])
    if prefix_match:
        count = _parse_int_token(prefix_match.group(1))
        if count is None:
            raise ValueError("OpenFOAM list declares an out-of-range count")

    return content[start + 1 : end], count


def _extract_foam_list(content: str):
    """Extract the first parenthesised list block from a FoamFile ascii file.

    Returns ``(lines, count)`` where ``lines`` are the comment-stripped,
    non-empty lines inside the block and ``count`` is the integer written just
    before the opening parenthesis (``None`` when absent).  Returns
    ``(None, None)`` when no list block is present.
    """
    block, count = _extract_foam_block(content)
    if block is None:
        return None, None
    lines = [line.strip() for line in block.splitlines() if line.strip()]
    return lines, count


def _check_declared_count(kind: str, count: int | None, parsed: int) -> None:
    if count is not None and count != parsed:
        raise ValueError(
            f"OpenFOAM {kind} declares {count} entries but {parsed} were parsed"
        )


def _validated_dictionaries(value: object) -> dict:
    """Deep-copy reader dictionaries only if they are bounded JSON-like data.

    The native reader returns ``{relative_path: {key: value}}`` with
    JSON-compatible values. Anything else (a wrong-typed mapping, a
    hostile ``__str__`` reached through ``json.dumps(default=str)``, a
    non-finite float serialising as invalid JSON, unbounded nesting)
    is rejected so the caller falls back to preserving the raw text.
    """
    budget = [1_000_000]

    def clean(item: object, depth: int) -> object:
        budget[0] -= 1
        if budget[0] < 0 or depth > 64:
            raise ValueError("OpenFOAM dictionaries exceed the size bound")
        if item is None or type(item) is bool:
            return item
        if type(item) is int:
            # The reader preserves big integers exactly and JSON
            # carries them; only unbounded digit counts are rejected.
            if abs(item) >= 10**19:
                raise ValueError("OpenFOAM dictionary integer is out of range")
            return item
        if type(item) is float:
            if not math.isfinite(item):
                raise ValueError("OpenFOAM dictionary number is not finite")
            return item
        if type(item) is str:
            # Quoted dictionary strings may carry tab/newline; other
            # control/format characters and surrogates may not.
            if len(item) > _MAX_TEXT_CHARS or any(
                unicodedata.category(char) in _UNCLEAN_CATEGORIES
                and char not in " \t\n\r"
                for char in item
            ):
                raise ValueError("OpenFOAM dictionary text is not representable")
            return item
        if type(item) is list:
            if len(item) > _MAX_ITEMS:
                raise ValueError("OpenFOAM dictionary list exceeds the size bound")
            return [clean(entry, depth + 1) for entry in item]
        if type(item) is dict:
            if len(item) > _MAX_ITEMS:
                raise ValueError("OpenFOAM dictionary exceeds the size bound")
            copied = {}
            for key, entry in item.items():
                if not _is_clean_text(key) or not key.strip():
                    raise ValueError("OpenFOAM dictionary key is not representable")
                copied[key] = clean(entry, depth + 1)
            return copied
        raise ValueError(
            f"OpenFOAM dictionary value is not JSON-like: {_type_name(item)}"
        )

    if type(value) is not dict or len(value) > _MAX_ITEMS:
        raise ValueError("OpenFOAM dictionaries are not a bounded mapping")
    dictionaries = {}
    for relative, entries in value.items():
        if not _is_clean_text(relative) or type(entries) is not dict:
            raise ValueError("OpenFOAM dictionaries are not a bounded mapping")
        dictionaries[relative] = clean(entries, 0)
    return dictionaries


def _metadata_json(value: object) -> str | None:
    """Bounded JSON for source metadata; ``None`` when it does not fit."""
    text = json.dumps(value, sort_keys=True)
    return text if len(text) <= _MAX_METADATA_CHARS else None


def _field_values_array(raw: object) -> np.ndarray | None:
    """Exact numeric field values as a copied float64 array, or ``None``.

    ``np.asarray(..., dtype=float64)`` alone coerced booleans and
    numeric strings (``[True]`` imported as 1.0, ``["1.5"]`` as 1.5)
    and leaked whatever a hostile ``__array__`` raised. Only exact
    numeric arrays and exact int/float lists (what the native reader
    and its tests produce) are accepted.
    """
    if type(raw) is np.ndarray:
        if raw.dtype.kind not in "fiu" or raw.size > _MAX_FIELD_ELEMENTS:
            return None
        return np.array(raw, dtype=np.float64, copy=True)
    if type(raw) not in (list, tuple):
        return None
    budget = [_MAX_FIELD_ELEMENTS]

    def check(item: object, depth: int) -> bool:
        if type(item) in (list, tuple):
            if depth >= 2:
                return False
            return all(check(entry, depth + 1) for entry in item)
        budget[0] -= 1
        if budget[0] < 0:
            return False
        if type(item) is int:
            return abs(item) <= 2**53
        return type(item) is float

    if not check(raw, 0):
        return None
    try:
        return np.asarray(raw, dtype=np.float64)
    except (TypeError, ValueError, OverflowError):
        return None


class OpenFOAMAdapter(SolverAdapter):
    solver_name = "OpenFOAM"
    format_name = "openfoam"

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
        self.setup = CaseSetup(source=SourceInfo(solver="OpenFOAM", format="openfoam"))
        self._boundary_patches: list = []
        self._mesh_points: np.ndarray | None = None
        self._mesh_parse_error = "unknown parser error"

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

    def detect_source(self, case_path: str, info: SourceInfo) -> bool:
        """An OpenFOAM case is a directory holding constant/polyMesh/."""
        if type(info) is not SourceInfo:
            raise TypeError(f"info must be a SourceInfo, got {_type_name(info)}")
        path = _checked_path(case_path)
        if _probe(path, "is_dir") and _probe(path / "constant" / "polyMesh", "is_dir"):
            info.solver = "OpenFOAM"
            info.format = "openfoam"
            info.case_path = str(path)
            info.case_name = path.name
            info.version = "unknown"
            return True
        return False

    def convert(self, case_path: str | Path, result: ConversionResult) -> bool:
        self._checked_result(result)
        self._checked_rules()
        path = _checked_path(case_path)
        # A conversion never inherits BCs/setup/fields from a previous
        # conversion on the same adapter or result: stale scalar/vec
        # fields, available_fields and mesh used to survive a later
        # conversion (including a failed one) untouched.
        self._reset_state()
        result.setup = None
        result.source = SourceInfo(solver="OpenFOAM", format="openfoam")
        result.mesh = None
        result.scalar_fields = []
        result.vec_fields = []
        result.available_fields = {}
        result.field_data_source = ""

        if not _probe(path, "is_dir"):
            _record(
                result.gap_report,
                "unsupported_blocking",
                "case_path",
                "openfoam_case_directory",
                f"OpenFOAM case must be a directory: {path}",
            )
            return False

        poly_mesh = path / "constant" / "polyMesh"
        if not _probe(poly_mesh, "is_dir"):
            _record(
                result.gap_report,
                "unsupported_blocking",
                "case_path",
                "openfoam_polymesh",
                f"Missing constant/polyMesh directory: {poly_mesh}",
            )
            return False

        # Parse mesh
        points, cells = self._parse_mesh(poly_mesh)
        if points is None or cells is None:
            _record(
                result.gap_report,
                "unsupported_blocking",
                "mesh",
                "openfoam_polymesh_parse",
                "Failed to parse OpenFOAM mesh: "
                f"{_bounded_error(ValueError(self._mesh_parse_error))}",
            )
            return False

        # Copies, not aliases: result.mesh["points"], the CSR points
        # and the adapter's points used to be one array, so mutating
        # the result rewrote the topology handed to the HDF5 writer.
        result.mesh = {"points": points.copy(), **cells}
        cfdx_csr = cells.get("cfdx_csr", {})
        if cfdx_csr:
            self.setup.mesh_info.n_vertices = int(cfdx_csr["n_points"])
            self.setup.mesh_info.n_faces = int(cfdx_csr["n_faces"])
            self.setup.mesh_info.n_cells = int(cfdx_csr["n_cells"])
            self.setup.mesh_info.n_boundary_faces = int(
                np.count_nonzero(np.asarray(cfdx_csr["neighbour"]) < 0)
            )
            self.setup.mesh_info.n_internal_faces = (
                self.setup.mesh_info.n_faces - self.setup.mesh_info.n_boundary_faces
            )
            self.setup.mesh_info.n_patches = len(
                cfdx_csr.get("boundary_patch_assignment", [])
            )
            self.setup.mesh_info.has_polyhedral = True
            self.setup.mesh_info.cell_types = ["polyhedron"]
        _record(
            result.gap_report,
            "supported",
            "mesh",
            "native OpenFOAM polyhedral CSR topology",
        )

        # Parse boundary conditions
        try:
            self._parse_boundary(poly_mesh, result)
        except (OSError, ValueError, TypeError) as exc:
            _record(
                result.gap_report,
                "unsupported_blocking",
                "boundary",
                "openfoam_boundary_parse",
                f"Failed to parse OpenFOAM boundary: {_bounded_error(exc)}",
            )
            return False
        _record(result.gap_report, "supported", "boundary", "boundary patches")

        # Parse fields from 0/ directory
        zero_dir = path / "0"
        if _probe(zero_dir, "is_dir"):
            n_parsed = self._parse_fields(zero_dir, result)
            if n_parsed:
                _record(
                    result.gap_report,
                    "supported",
                    "fields",
                    "0/ directory fields",
                    f"{n_parsed} field(s) parsed",
                )
            else:
                _record(
                    result.gap_report,
                    "unavailable",
                    "fields",
                    "zero_directory",
                    f"No readable fields in {zero_dir}",
                )
        else:
            _record(
                result.gap_report,
                "unavailable",
                "fields",
                "zero_directory",
                "0/ directory not found",
            )

        self._translate_setup_dictionaries(path, result)
        if any(name == "T" for name, _ in result.scalar_fields):
            self.setup.energy_model = "energy"

        # Deep copies, as in the other adapters: result.setup/source
        # must not alias adapter state or the caller's SourceInfo
        # (which convert() used to mutate in place).
        self.setup.source.case_path = str(path)
        self.setup.source.case_name = path.name
        result.setup = self.setup.model_copy(deep=True)
        result.source = self.setup.source.model_copy(deep=True)

        return result.success

    def _translate_setup_dictionaries(
        self, case_path: Path, result: ConversionResult
    ) -> None:
        """Preserve setup dictionaries and map only explicitly supported controls."""
        from cfdx.io.openfoam_case_reader import read_openfoam_dictionaries

        try:
            dictionaries = _validated_dictionaries(
                read_openfoam_dictionaries(case_path)
            )
        except (
            OSError,
            ValueError,
            TypeError,
            KeyError,
            IndexError,
            UnicodeError,
            OverflowError,
            RecursionError,
            RuntimeError,
        ) as exc:
            # Keep source configuration recoverable when a dictionary uses
            # syntax outside the native parser's supported ASCII subset.
            # Raw reads are bounded regular files: an unbounded
            # read_text() here loaded a hostile dictionary whole.
            raw_dictionaries = {}
            for relative in (
                "system/controlDict",
                "system/fvSchemes",
                "system/fvSolution",
                "system/fvOptions",
                "constant/transportProperties",
                "constant/physicalProperties",
                "constant/thermophysicalProperties",
                "constant/turbulenceProperties",
                "constant/radiationProperties",
                "constant/g",
            ):
                try:
                    raw_dictionaries[relative] = _read_bounded_text(
                        case_path / relative,
                        _MAX_TEXT_FILE_BYTES,
                        "OpenFOAM dictionary",
                    )
                except (TypeError, ValueError):
                    continue
            raw_json = _metadata_json(raw_dictionaries)
            if raw_json is not None:
                self.setup.source_metadata["openfoam_raw_dictionaries_json"] = raw_json
            _record(
                result.gap_report,
                "unsupported_nonblocking",
                "configuration",
                "openfoam_dictionary_parser",
                "Setup dictionaries were preserved as raw text but not "
                f"parsed: {_bounded_error(exc)}",
                "The native parser supports common ASCII dictionaries; "
                "inspect preserved raw text for unsupported syntax.",
            )
            return

        dictionaries_json = _metadata_json(dictionaries)
        if dictionaries_json is not None:
            self.setup.source_metadata["openfoam_dictionaries_json"] = dictionaries_json
        else:
            _record(
                result.gap_report,
                "unsupported_nonblocking",
                "configuration",
                "openfoam_dictionaries_too_large",
                "Parsed OpenFOAM setup dictionaries exceed the metadata "
                "size bound and were not preserved as JSON.",
            )

        def as_dict(value: object) -> dict:
            return value if type(value) is dict else {}

        def clean_setting(value: object) -> str:
            # Only exact clean text may enter the setup: str() on an
            # arbitrary value stored object reprs, and overlong or
            # control-character model names crashed convert() with a
            # raw schema ValidationError.
            if _is_clean_text(value):
                return value.strip()
            return ""

        control = as_dict(dictionaries.get("system/controlDict", {}))
        application = clean_setting(control.get("application", ""))
        if application:
            self.setup.source_metadata["openfoam_application"] = application

        def numeric_setting(mapping: dict, key: str) -> float | None:
            value = mapping.get(key)
            # bool is an int subclass: deltaT=true is not a time step.
            if type(value) is int:
                if abs(value) > 2**53:
                    return None
                number = float(value)
            elif type(value) is float:
                number = value
            elif type(value) is str:
                parsed = _parse_float_token(value.strip())
                if parsed is None:
                    return None
                number = parsed
            else:
                return None
            # nan/inf used to land in the setup (endTime=nan) or crash the
            # max_time_steps conversion below (endTime=inf); a huge int
            # deltaT crashed float() with OverflowError.
            return number if math.isfinite(number) else None

        delta_t = numeric_setting(control, "deltaT")
        end_time = numeric_setting(control, "endTime")
        if delta_t is not None and delta_t > 0:
            self.setup.time_step = delta_t
        if end_time is not None and end_time >= 0:
            self.setup.end_time = end_time

        fv_schemes = as_dict(dictionaries.get("system/fvSchemes", {}))
        ddt_schemes = as_dict(fv_schemes.get("ddtSchemes", {}))
        ddt_default = clean_setting(ddt_schemes.get("default", "")).lower()
        if ddt_default:
            self.setup.transient = ddt_default != "steadystate"
            self.setup.solver_mode = "transient" if self.setup.transient else "steady"
        elif application.lower() in {
            "pimplefoam",
            "icofoam",
            "interfoam",
            "rhopimplefoam",
            "rhointerfoam",
            "reactingfoam",
            "buoyantpimplefoam",
        }:
            self.setup.transient = True
            self.setup.solver_mode = "transient"

        if (
            self.setup.transient
            and self.setup.time_step > 0
            and self.setup.end_time > 0
        ):
            ratio = self.setup.end_time / self.setup.time_step
            if math.isfinite(ratio) and ratio <= 2**63 - 1:
                self.setup.max_time_steps = int(ratio)

        turbulence = as_dict(dictionaries.get("constant/turbulenceProperties", {}))
        simulation_type = clean_setting(turbulence.get("simulationType", ""))
        if simulation_type.lower() == "laminar":
            self.setup.turbulence_model = "laminar"
        elif simulation_type.upper() in {"RAS", "LES"}:
            # Case-insensitive key lookup, and a non-dict model entry is
            # ignored instead of crashing convert() with AttributeError.
            wanted = simulation_type.upper()
            model_dict = {}
            for key, value in turbulence.items():
                if type(key) is str and key.upper() == wanted:
                    model_dict = as_dict(value)
                    break
            model_name = clean_setting(
                model_dict.get(
                    "model",
                    model_dict.get("RASModel", model_dict.get("LESModel", "")),
                )
            )
            if model_name:
                self.setup.turbulence_model = model_name

        radiation = as_dict(dictionaries.get("constant/radiationProperties", {}))
        radiation_model = clean_setting(radiation.get("radiationModel"))
        if radiation_model:
            self.setup.radiation_model = radiation_model

        for key in ("system/fvSchemes", "system/fvSolution"):
            if key in dictionaries:
                settings_json = _metadata_json(dictionaries[key])
                if settings_json is not None:
                    self.setup.numerics.raw_settings[f"openfoam.{key}"] = settings_json

        if any(
            key in dictionaries for key in ("system/fvSchemes", "system/fvSolution")
        ):
            _record(
                result.gap_report,
                "unsupported_nonblocking",
                "numerics",
                "openfoam_numerics_not_fully_mapped",
                "fvSchemes and fvSolution were preserved, but are not yet "
                "translated to equivalent CFDX numerical registry selections.",
            )
        _record(
            result.gap_report,
            "supported",
            "configuration",
            "openfoam_dictionary_snapshot",
            f"Preserved {len(dictionaries)} parsed OpenFOAM setup dictionaries.",
        )

    def import_results(self, results_path: str, result: ConversionResult) -> bool:
        """Import cell-centred scalar/vector fields from an OpenFOAM time.

        The latest numeric time directory is selected. The native parser supports
        ASCII OpenFOAM fields and reports binary or unsupported syntax explicitly.
        """
        self._checked_result(result)
        self._checked_rules()
        path = _checked_path(results_path, "results_path")
        if not _probe(path, "is_dir"):
            _record(
                result.gap_report,
                "unsupported_blocking",
                "results",
                "openfoam_results_path",
                f"OpenFOAM results path must be a case directory: {path}",
            )
            return False

        try:
            from cfdx.io.openfoam_case_reader import (
                read_openfoam_time_fields,
            )

            owner_file = path / "constant" / "polyMesh" / "owner"
            if _probe(owner_file, "is_file"):
                owner = self._parse_label_list(owner_file)
                if owner and min(owner) < 0:
                    raise ValueError("OpenFOAM owner list contains a negative cell")
                # An empty owner list is a zero-cell mesh, not an
                # unknown cell count: any field size used to import.
                cell_count = max(owner) + 1 if owner else 0
            elif _probe(owner_file, "exists"):
                raise ValueError(
                    f"Cannot read OpenFOAM label list {owner_file}: not a regular file"
                )
            else:
                cell_count = None
            fields = read_openfoam_time_fields(path, "latest", cell_count=cell_count)
        except (
            OSError,
            ValueError,
            TypeError,
            KeyError,
            IndexError,
            UnicodeError,
            OverflowError,
            RecursionError,
            RuntimeError,
        ) as exc:
            _record(
                result.gap_report,
                "unsupported_blocking",
                "results",
                "openfoam_results_read",
                _bounded_error(exc),
            )
            return False

        if type(fields) is not dict or len(fields) > _MAX_ITEMS:
            _record(
                result.gap_report,
                "unsupported_blocking",
                "results",
                "openfoam_results_read",
                "OpenFOAM time fields are not a bounded mapping",
            )
            return False
        if not fields:
            _record(
                result.gap_report,
                "unavailable",
                "results",
                "openfoam_empty_time",
                f"No readable fields found in the latest time directory of {path}",
            )
            return False

        # Validate the structure of every field before touching the
        # result: clearing the previous fields first destroyed them
        # when nothing importable followed, and wrong-typed names,
        # classes, times or values crashed or imported verbatim.
        latest_time: float | None = None
        for name, field_data in fields.items():
            if (
                not _is_clean_text(name)
                or not name.strip()
                or type(field_data) is not dict
                or not {"time", "class", "internal"} <= set(field_data)
            ):
                _record(
                    result.gap_report,
                    "unsupported_blocking",
                    "results",
                    "openfoam_results_read",
                    "OpenFOAM time field entry is malformed",
                )
                return False
            source_class = field_data["class"]
            if not _is_clean_text(source_class) or not re.fullmatch(
                r"[A-Za-z][A-Za-z0-9_]*", source_class
            ):
                _record(
                    result.gap_report,
                    "unsupported_blocking",
                    "results",
                    "openfoam_results_read",
                    "OpenFOAM time field class is malformed",
                )
                return False
            raw_time = field_data["time"]
            if type(raw_time) is int:
                if abs(raw_time) > 2**53:
                    raw_time = None
                else:
                    raw_time = float(raw_time)
            if type(raw_time) is not float or not math.isfinite(raw_time):
                _record(
                    result.gap_report,
                    "unsupported_blocking",
                    "results",
                    "openfoam_results_read",
                    "Latest OpenFOAM time is not a finite number",
                )
                return False
            if latest_time is None:
                latest_time = raw_time
            elif raw_time != latest_time:
                _record(
                    result.gap_report,
                    "unsupported_blocking",
                    "results",
                    "openfoam_results_read",
                    "OpenFOAM time fields do not share one time",
                )
                return False
        time_key = f"{latest_time:g}"

        new_scalars: list[tuple[str, np.ndarray]] = []
        new_vecs: list[tuple[str, np.ndarray]] = []
        for name, field_data in fields.items():
            source_class = field_data["class"]
            # Surface fields and point fields have different locations and
            # cannot be placed in CFDX's cell-centred field arrays.
            if not source_class.startswith("vol"):
                _record(
                    result.gap_report,
                    "unsupported_nonblocking",
                    "results",
                    name,
                    f"Field class {source_class} is not a volume field; "
                    "values were not imported.",
                )
                continue
            values = _field_values_array(field_data["internal"])
            if values is None or not np.all(np.isfinite(values)):
                _record(
                    result.gap_report,
                    "unsupported_nonblocking",
                    "results",
                    name,
                    "Field values are not finite numbers; values were not imported.",
                )
                continue

            if source_class.endswith("ScalarField"):
                if values.ndim != 1:
                    _record(
                        result.gap_report,
                        "unsupported_nonblocking",
                        "results",
                        name,
                        "Expected a cell-centred scalar array; got shape "
                        f"{values.shape}.",
                    )
                    continue
                if cell_count is not None and values.size != cell_count:
                    _record(
                        result.gap_report,
                        "unsupported_nonblocking",
                        "results",
                        name,
                        f"Field has {values.size} values but mesh has "
                        f"{cell_count} cells.",
                    )
                    continue
                new_scalars.append((name, values))
            elif source_class.endswith("VectorField"):
                if values.ndim == 1 and values.size == 3:
                    values = values.reshape(1, 3).copy()
                if values.ndim != 2 or values.shape[1] != 3:
                    _record(
                        result.gap_report,
                        "unsupported_nonblocking",
                        "results",
                        name,
                        "Expected a cell-centred 3-component vector array; "
                        f"got shape {values.shape}.",
                    )
                    continue
                if cell_count is not None and values.shape[0] != cell_count:
                    _record(
                        result.gap_report,
                        "unsupported_nonblocking",
                        "results",
                        name,
                        f"Field has {values.shape[0]} vectors but mesh has "
                        f"{cell_count} cells.",
                    )
                    continue
                new_vecs.append((name, values))
            else:
                _record(
                    result.gap_report,
                    "unsupported_nonblocking",
                    "results",
                    name,
                    f"Field class {source_class} is not yet representable "
                    "in ConversionResult.",
                    "Tensor and other field types remain available in the "
                    "source OpenFOAM case.",
                )

        imported = len(new_scalars) + len(new_vecs)
        if not imported:
            _record(
                result.gap_report,
                "unavailable",
                "results",
                "openfoam_no_supported_fields",
                "No scalar/vector volume fields could be imported from "
                f"time {time_key}.",
            )
            return False

        # Existing available_fields is copied, never mutated in place,
        # and validated before any assignment so a malformed existing
        # mapping cannot leave the result half-imported.
        available = result.available_fields
        if type(available) is not dict or len(available) > _MAX_ITEMS:
            _record(
                result.gap_report,
                "unsupported_blocking",
                "results",
                "openfoam_results_read",
                "Existing available_fields is not a bounded mapping; "
                "no field data imported",
            )
            return False
        new_available: dict[str, list[str]] = {}
        total_names = 0
        for category, names in available.items():
            if (
                not _is_clean_text(category)
                or not category.strip()
                or type(names) not in (list, tuple)
                or len(names) > _MAX_ITEMS
                or any(
                    not _is_clean_text(entry) or not entry.strip() for entry in names
                )
            ):
                _record(
                    result.gap_report,
                    "unsupported_blocking",
                    "results",
                    "openfoam_results_read",
                    "Existing available_fields is malformed; no field data imported",
                )
                return False
            new_available[category] = list(names)
            total_names += len(names)
        if total_names + len(fields) > _MAX_ITEMS:
            _record(
                result.gap_report,
                "unsupported_blocking",
                "results",
                "openfoam_results_read",
                "Available fields would exceed the field cap; no field data imported",
            )
            return False
        new_available[time_key] = sorted(fields)

        # Latest-time data supersedes any initial values parsed from 0/.
        result.scalar_fields = new_scalars
        result.vec_fields = new_vecs
        result.available_fields = new_available
        result.field_data_source = f"OpenFOAM time {time_key}"
        _record(
            result.gap_report,
            "supported",
            "results",
            "openfoam_time_fields",
            f"Imported {imported} scalar/vector volume field(s) from time {time_key}.",
        )
        return True

    def _parse_mesh(self, poly_mesh: Path) -> tuple[np.ndarray | None, dict | None]:
        """Parse OpenFOAM polyMesh files."""
        if type(poly_mesh) not in _PATH_TYPES:
            raise TypeError(f"poly_mesh must be a Path, got {_type_name(poly_mesh)}")
        try:
            for list_name in ("points", "faces", "owner", "neighbour"):
                list_path = poly_mesh / list_name
                if _probe(list_path, "is_file"):
                    try:
                        with list_path.open("rb") as stream:
                            header = stream.read(4096).decode("ascii", errors="ignore")
                    except OSError:
                        continue
                    if re.search(r"\bformat\s+binary\s*;", _strip_comments(header)):
                        raise ValueError(
                            "Binary OpenFOAM polyMesh file is not supported: "
                            f"{list_path}"
                        )
            # Parse points
            points = self._parse_points(poly_mesh / "points")
            if points is None:
                return None, None
            self._mesh_points = points

            # Parse faces
            faces = self._parse_faces(poly_mesh / "faces")
            if faces is None:
                return None, None

            # Parse owner/neighbour/boundary. A missing file is an
            # explicit error naming the file, not "unknown parser error".
            owner = self._parse_label_list(poly_mesh / "owner")
            neighbour = self._parse_label_list(poly_mesh / "neighbour")
            patches = self._parse_boundary_file(poly_mesh / "boundary")
            self._boundary_patches = patches

            # Build cell connectivity from owner/neighbour
            cells = self._build_cells_from_faces(faces, owner, neighbour, patches)

            return points, cells

        except (
            OSError,
            ValueError,
            TypeError,
            IndexError,
            KeyError,
            UnicodeError,
            OverflowError,
            RecursionError,
        ) as e:
            self._mesh_parse_error = _bounded_error(e)
            return None, None

    @staticmethod
    def _mesh_text(path: Path, label: str) -> str:
        content = _read_bounded_text(path, _MAX_MESH_FILE_BYTES, label)
        if re.search(r"\bformat\s+binary\s*;", _strip_comments(content[:8192])):
            raise ValueError(
                "Binary OpenFOAM polyMesh is not supported by the native Python reader"
            )
        return content

    def _parse_points(self, points_file: Path) -> np.ndarray | None:
        """Parse an ASCII OpenFOAM points list.

        Every entry must be a parenthesised triple of finite coordinates and
        the parsed count must match the declared list size: silently dropping
        a malformed point would shift every subsequent vertex index.
        """
        content = self._mesh_text(points_file, "OpenFOAM points list")
        block, count = _extract_foam_block(content)
        if block is None:
            raise ValueError(f"No points list found in {points_file}")
        if count is not None and (count < 0 or count * 3 > _MAX_POINT_ELEMENTS):
            raise ValueError(
                f"OpenFOAM points list declares {count} points, beyond "
                "the supported bound"
            )

        entry_pattern = re.compile(r"(?:vector\s*)?\(([^()]*)\)")
        if entry_pattern.sub(" ", block).strip(" \t\r\n;"):
            raise ValueError(f"Malformed entry in OpenFOAM points list {points_file}")

        points = []
        for match in entry_pattern.finditer(block):
            if (len(points) + 1) * 3 > _MAX_POINT_ELEMENTS:
                raise ValueError("OpenFOAM points list exceeds the supported bound")
            coords = match.group(1).replace(",", " ").split()
            if len(coords) != 3:
                raise ValueError(
                    f"OpenFOAM point {len(points)} has {len(coords)} coordinates, "
                    "expected 3"
                )
            point = [_parse_float_token(coord) for coord in coords]
            if any(value is None for value in point):
                raise ValueError(
                    f"OpenFOAM point {len(points)} has a malformed or "
                    f"non-finite coordinate: {match.group(1).strip()[:80]!r}"
                )
            points.append(point)

        _check_declared_count("points list", count, len(points))
        if not points:
            raise ValueError(f"OpenFOAM points list in {points_file} is empty")
        return np.array(points, dtype=np.float64)

    def _parse_faces(self, faces_file: Path) -> list | None:
        """Parse OpenFOAM faces file.

        Handles both the compact ``4(0 1 2 3)`` form written by OpenFOAM and
        the parenthesised ``(0 1 2 3)`` form.
        """
        content = self._mesh_text(faces_file, "OpenFOAM faces list")
        block, count = _extract_foam_block(content)
        if block is None:
            raise ValueError(f"No faces list found in {faces_file}")
        if count is not None and (count < 0 or count > _MAX_FIELD_ELEMENTS):
            raise ValueError(
                f"OpenFOAM faces list declares {count} faces, beyond "
                "the supported bound"
            )

        entry_pattern = re.compile(r"(\d*)\s*\(([^()]*)\)")
        if entry_pattern.sub(" ", block).strip(" \t\r\n;"):
            raise ValueError(f"Malformed entry in OpenFOAM faces list {faces_file}")

        faces = []
        total_vertices = 0
        for match in entry_pattern.finditer(block):
            tokens = match.group(2).replace(",", " ").split()
            indices = [_parse_int_token(token) for token in tokens]
            if any(index is None for index in indices):
                raise ValueError(
                    f"OpenFOAM face {len(faces)} has a non-integer vertex "
                    f"index: {match.group(2).strip()[:80]!r}"
                )
            if match.group(1):
                declared = _parse_int_token(match.group(1))
                if declared is None or declared != len(indices):
                    raise ValueError(
                        f"OpenFOAM face {len(faces)} declares "
                        f"{match.group(1)[:20]} vertices but lists "
                        f"{len(indices)}"
                    )
            if len(indices) < 3:
                raise ValueError(
                    f"OpenFOAM face {len(faces)} has fewer than three vertices"
                )
            if any(vertex < 0 for vertex in indices):
                raise ValueError(
                    f"OpenFOAM face {len(faces)} has a negative vertex index"
                )
            if len(set(indices)) != len(indices):
                raise ValueError(f"OpenFOAM face {len(faces)} repeats a vertex index")
            total_vertices += len(indices)
            if total_vertices > _MAX_FIELD_ELEMENTS:
                raise ValueError("OpenFOAM faces list exceeds the supported bound")
            faces.append(indices)

        _check_declared_count("faces list", count, len(faces))
        if not faces:
            raise ValueError(f"OpenFOAM faces list in {faces_file} is empty")
        return faces

    def _parse_label_list(self, label_file: Path) -> list:
        """Parse OpenFOAM label list (owner, neighbour).

        A missing/unreadable file and malformed content both raise
        ``ValueError`` naming the file, so the caller can report the
        actual problem instead of a generic parser error.
        """
        content = self._mesh_text(label_file, "OpenFOAM label list")
        block, count = _extract_foam_block(content)
        if block is None:
            raise ValueError(f"No label list found in {label_file}")
        if count is not None and (count < 0 or count > _MAX_FIELD_ELEMENTS):
            raise ValueError(
                f"OpenFOAM label list {label_file.name} declares {count} "
                "entries, beyond the supported bound"
            )

        labels = []
        for token in block.replace(";", " ").split():
            label = _parse_int_token(token)
            if label is None:
                raise ValueError(
                    f"OpenFOAM label list {label_file} has a non-integer "
                    f"entry: {token[:80]!r}"
                )
            labels.append(label)
            if len(labels) > _MAX_FIELD_ELEMENTS:
                raise ValueError(
                    f"OpenFOAM label list {label_file.name} exceeds the supported bound"
                )

        _check_declared_count(f"label list {label_file.name}", count, len(labels))
        return labels

    def _parse_boundary_file(self, boundary_file: Path) -> list:
        """Parse named OpenFOAM boundary patches and their face ranges."""
        content = _read_bounded_text(
            boundary_file, _MAX_TEXT_FILE_BYTES, "OpenFOAM boundary file"
        )
        if re.search(r"\bformat\s+binary\s*;", _strip_comments(content[:8192])):
            raise ValueError(
                "Binary OpenFOAM boundary file is not supported by the "
                "native Python reader"
            )
        block, count = _extract_foam_block(content)
        if block is None:
            raise ValueError(f"No boundary patch list found in {boundary_file}")
        if count is not None and (count < 0 or count > _MAX_ITEMS):
            raise ValueError(
                f"OpenFOAM boundary patch list declares {count} patches, "
                "beyond the supported bound"
            )
        patch_pattern = re.compile(
            r"([A-Za-z_][A-Za-z0-9_.-]*)\s*\{([^}]*)\}", re.DOTALL
        )
        # Anything in the list that is not a patch entry is malformed,
        # not silently skipped.
        if patch_pattern.sub(" ", block).strip(" \t\r\n;"):
            raise ValueError(
                f"Malformed entry in OpenFOAM boundary patch list {boundary_file}"
            )
        patches = []
        for match in patch_pattern.finditer(block):
            if len(patches) >= _MAX_ITEMS:
                raise ValueError(
                    "OpenFOAM boundary patch list exceeds the supported bound"
                )
            name, body = match.groups()
            # A patch name the setup cannot store used to crash
            # convert() with a raw schema ValidationError when the
            # boundary conditions were built.
            if not _is_clean_text(name):
                raise ValueError(
                    "OpenFOAM boundary patch name is not representable "
                    "in the case setup"
                )
            values: dict[str, str] = {}
            for key, pattern in (
                ("type", r"\btype\s+([^;]+);"),
                ("nFaces", r"\bnFaces\s+([^;]+);"),
                ("startFace", r"\bstartFace\s+([^;]+);"),
            ):
                found = re.findall(pattern, body)
                if len(found) > 1:
                    raise ValueError(
                        f"OpenFOAM boundary patch {name!r} declares {key} "
                        f"{len(found)} times"
                    )
                if found:
                    values[key] = found[0].strip()
            if set(values) != {"type", "nFaces", "startFace"}:
                raise ValueError(
                    f"OpenFOAM boundary patch {name!r} is missing type, "
                    "nFaces or startFace"
                )
            if not re.fullmatch(r"[A-Za-z][A-Za-z0-9_.-]*", values["type"]) or (
                not _is_clean_text(values["type"])
            ):
                raise ValueError(
                    f"OpenFOAM boundary patch {name!r} has invalid type "
                    f"{values['type'][:80]!r}"
                )
            n_faces = _parse_int_token(values["nFaces"])
            start_face = _parse_int_token(values["startFace"])
            if n_faces is None or start_face is None:
                raise ValueError(
                    f"OpenFOAM boundary patch {name!r} has non-integer "
                    f"nFaces={values['nFaces'][:80]!r} or "
                    f"startFace={values['startFace'][:80]!r}"
                )
            if n_faces < 0 or start_face < 0:
                raise ValueError(
                    f"OpenFOAM boundary patch {name!r} has negative "
                    f"nFaces={n_faces} or startFace={start_face}"
                )
            if any(patch["name"] == name for patch in patches):
                raise ValueError(f"Duplicate OpenFOAM boundary patch {name!r}")
            patches.append(
                {
                    "name": name,
                    "type": values["type"],
                    "n_faces": n_faces,
                    "start_face": start_face,
                }
            )
        _check_declared_count("boundary patch list", count, len(patches))
        return patches

    def _build_cells_from_faces(self, faces, owner, neighbour, patches):
        """Build native CFDX face/cell CSR topology from OpenFOAM polyMesh.

        OpenFOAM already stores the exact polyhedral topology as faces, owner,
        neighbour, and boundary patch ranges. Preserve that topology directly;
        do not pretend boundary surface triangles are volume cells.
        """

        # Exact containers/elements only: bool or __index__-hooked
        # labels and subclassed lists used to flow into the CSR
        # arrays (or leak their own errors) unchecked.
        def exact_int_list(value: object, label: str) -> list:
            if type(value) is not list or len(value) > _MAX_FIELD_ELEMENTS:
                raise ValueError(f"OpenFOAM {label} is not a bounded list")
            if any(type(entry) is not int for entry in value):
                raise ValueError(f"OpenFOAM {label} contains a non-integer entry")
            return value

        if type(faces) is not list or len(faces) > _MAX_FIELD_ELEMENTS:
            raise ValueError("OpenFOAM faces is not a bounded list")
        for face in faces:
            exact_int_list(face, "face")
        owner = exact_int_list(owner, "owner list")
        neighbour = exact_int_list(neighbour, "neighbour list")
        if type(patches) is not list or len(patches) > _MAX_ITEMS:
            raise ValueError("OpenFOAM boundary patches is not a bounded list")
        for patch in patches:
            if (
                type(patch) is not dict
                or not _is_clean_text(patch.get("name"))
                or not _is_clean_text(patch.get("type"))
                or type(patch.get("n_faces")) is not int
                or type(patch.get("start_face")) is not int
            ):
                raise ValueError("OpenFOAM boundary patch entry is malformed")
        points = self._mesh_points
        if (
            type(points) is not np.ndarray
            or points.dtype != np.float64
            or points.ndim != 2
            or points.shape[1] != 3
            or points.size > _MAX_POINT_ELEMENTS
            or not np.all(np.isfinite(points))
        ):
            raise ValueError("OpenFOAM mesh points are not a finite (n, 3) array")

        if len(owner) != len(faces):
            raise ValueError(
                f"owner has {len(owner)} entries but faces has {len(faces)}"
            )
        if len(neighbour) > len(faces):
            raise ValueError(
                f"neighbour has {len(neighbour)} entries but faces has {len(faces)}"
            )
        if any(cell < 0 for cell in owner):
            raise ValueError("OpenFOAM owner list contains a negative cell")
        if any(cell < 0 for cell in neighbour):
            raise ValueError("OpenFOAM neighbour list contains a negative cell")
        for face_id, neighbour_cell in enumerate(neighbour):
            if neighbour_cell == owner[face_id]:
                raise ValueError(
                    f"OpenFOAM face {face_id} has the same owner and neighbour "
                    f"cell {neighbour_cell}"
                )

        n_faces = len(faces)
        neighbour_full = np.full(n_faces, -1, dtype=np.int64)
        if neighbour:
            neighbour_full[: len(neighbour)] = np.asarray(neighbour, dtype=np.int64)

        max_cell = max(
            max(owner, default=-1),
            int(np.max(neighbour_full)) if np.any(neighbour_full >= 0) else -1,
        )
        n_cells = max_cell + 1
        if n_cells <= 0:
            raise ValueError("OpenFOAM mesh contains no cells")
        # Every cell owns at least one face incidence and there are at
        # most two incidences per face, so a larger cell count is
        # malformed. Checking before allocating cell_faces turns a
        # hostile owner id (e.g. 10**8) into an error, not a MemoryError.
        if n_cells > 2 * len(faces):
            raise ValueError(
                f"OpenFOAM mesh declares {n_cells} cells for "
                f"{len(faces)} faces, which is impossible"
            )

        cell_faces: list[list[int]] = [[] for _ in range(n_cells)]
        for face_id, owner_cell in enumerate(owner):
            if owner_cell < 0 or owner_cell >= n_cells:
                raise ValueError(f"Invalid owner cell {owner_cell} for face {face_id}")
            cell_faces[owner_cell].append(face_id)
            neighbour_cell = int(neighbour_full[face_id])
            if neighbour_cell >= 0:
                if neighbour_cell >= n_cells:
                    raise ValueError(
                        f"Invalid neighbour cell {neighbour_cell} for face {face_id}"
                    )
                cell_faces[neighbour_cell].append(face_id)

        face_offsets = np.zeros(n_faces + 1, dtype=np.uint64)
        face_vertex_ids: list[int] = []
        for face_id, face in enumerate(faces):
            if len(face) < 3:
                raise ValueError(
                    f"OpenFOAM face {face_id} has fewer than three vertices"
                )
            if len(set(face)) != len(face):
                raise ValueError(f"OpenFOAM face {face_id} repeats a vertex index")
            if any(vertex < 0 or vertex >= len(points) for vertex in face):
                raise ValueError(f"Invalid vertex index in OpenFOAM face {face_id}")
            face_vertex_ids.extend(face)
            if len(face_vertex_ids) > _MAX_FIELD_ELEMENTS:
                raise ValueError("OpenFOAM faces exceed the supported bound")
            face_offsets[face_id + 1] = len(face_vertex_ids)

        cell_offsets = np.zeros(n_cells + 1, dtype=np.uint64)
        cell_face_ids: list[int] = []
        for cell_id, cell_face_list in enumerate(cell_faces):
            if not cell_face_list:
                raise ValueError(f"OpenFOAM cell {cell_id} has no faces")
            cell_face_ids.extend(cell_face_list)
            cell_offsets[cell_id + 1] = len(cell_face_ids)

        patch_assignment = []
        seen_patch_names = set()
        for patch in patches:
            if patch["name"] in seen_patch_names:
                raise ValueError(f"Duplicate OpenFOAM boundary patch {patch['name']!r}")
            seen_patch_names.add(patch["name"])
            first = patch["start_face"]
            count = patch["n_faces"]
            stop = first + count
            if first < len(neighbour) or first < 0 or count < 0 or stop > n_faces:
                raise ValueError(
                    f"Invalid boundary range for patch {patch['name']!r}: "
                    f"startFace={first}, nFaces={count}"
                )
            patch_assignment.append(
                {
                    "name": patch["name"],
                    "type": patch["type"],
                    "face_ids": list(range(first, stop)),
                }
            )

        boundary_face_ids = set(np.flatnonzero(neighbour_full < 0).tolist())
        assigned_face_ids = {
            face_id for patch in patch_assignment for face_id in patch["face_ids"]
        }
        if sum(len(patch["face_ids"]) for patch in patch_assignment) != len(
            assigned_face_ids
        ):
            raise ValueError("OpenFOAM boundary patch ranges overlap")
        if assigned_face_ids != boundary_face_ids:
            missing = sorted(boundary_face_ids - assigned_face_ids)
            extra = sorted(assigned_face_ids - boundary_face_ids)
            raise ValueError(
                "OpenFOAM boundary patch ranges do not cover exactly the boundary "
                f"faces (missing={missing[:8]}, extra={extra[:8]})"
            )

        cfdx_csr = {
            # Copy: the CSR points must not alias the adapter/result
            # points array (see convert()).
            "points": points.copy(),
            "face_vertices": np.asarray(face_vertex_ids, dtype=np.uint64),
            "face_offsets": face_offsets,
            "owner": np.asarray(owner, dtype=np.uint64),
            "neighbour": neighbour_full,
            "cell_faces": np.asarray(cell_face_ids, dtype=np.uint64),
            "cell_offsets": cell_offsets,
            "n_points": len(points),
            "n_faces": n_faces,
            "n_cells": n_cells,
            "boundary_patch_assignment": patch_assignment,
        }

        # Keep a surface-only representation for lightweight VTK export. The
        # HDF5 writer must use cfdx_csr above for actual solver topology.
        triangles = []
        for face in faces:
            for index in range(1, len(face) - 1):
                triangles.append([face[0], face[index], face[index + 1]])
        surface_cells = (
            {"triangle": np.asarray(triangles, dtype=np.int64)} if triangles else {}
        )

        return {"cells": surface_cells, "cfdx_csr": cfdx_csr}

    def _parse_boundary(self, poly_mesh: Path, result: ConversionResult):
        """Add the boundary patches parsed with the mesh to the setup."""
        patches = self._boundary_patches or self._parse_boundary_file(
            poly_mesh / "boundary"
        )
        if type(patches) is not list or len(patches) > _MAX_ITEMS:
            raise ValueError("OpenFOAM boundary patches is not a bounded list")
        for patch in patches:
            if (
                type(patch) is not dict
                or not _is_clean_text(patch.get("name"))
                or not _is_clean_text(patch.get("type"))
            ):
                raise ValueError("OpenFOAM boundary patch entry is malformed")
            bc_type, bc_value = self._map_patch_bc(patch["type"])
            self.setup.boundary_conditions.append(
                BoundarySpec(
                    patch_name=patch["name"],
                    type=bc_type,
                    value_type=bc_value,
                    source_zone_name=patch["name"],
                    source_type_name=patch["type"],
                )
            )

    def _map_patch_type(self, of_type: str) -> BCType:
        """Map an OpenFOAM patch type to a BCType."""
        return self._map_patch_bc(of_type)[0]

    def _map_patch_bc(self, of_type: str) -> tuple[BCType, BCValueType]:
        """Map an OpenFOAM patch type to (BCType, BCValueType)."""
        if type(of_type) is not str:
            raise TypeError(f"patch type must be a string, got {_type_name(of_type)}")
        if not _is_clean_text(of_type):
            raise ValueError("patch type is not representable in the case setup")
        mapping = {
            "patch": (BCType.UNKNOWN, BCValueType.UNKNOWN),
            "wall": (BCType.WALL, BCValueType.WALL_NO_SLIP),
            "inlet": (BCType.INLET, BCValueType.FIXED),
            "outlet": (BCType.OUTLET, BCValueType.ZERO_GRADIENT),
            "inletoutlet": (BCType.OUTLET, BCValueType.MIXED),
            "outletinlet": (BCType.INLET, BCValueType.MIXED),
            "pressureinletoutletvelocity": (
                BCType.PRESSURE_OUTLET,
                BCValueType.OUTLET_PRESSURE,
            ),
            "pressureoutlet": (BCType.PRESSURE_OUTLET, BCValueType.OUTLET_PRESSURE),
            "symmetry": (BCType.SYMMETRY, BCValueType.ZERO_GRADIENT),
            "symmetryplane": (BCType.SYMMETRY, BCValueType.ZERO_GRADIENT),
            "cyclic": (BCType.PERIODIC, BCValueType.ZERO_GRADIENT),
            "cyclicami": (BCType.PERIODIC, BCValueType.ZERO_GRADIENT),
            "wedge": (BCType.EMPTY, BCValueType.ZERO_GRADIENT),
            "processor": (BCType.INTERNAL, BCValueType.ZERO_GRADIENT),
            "empty": (BCType.EMPTY, BCValueType.ZERO_GRADIENT),
        }
        return mapping.get(of_type.lower(), (BCType.UNKNOWN, BCValueType.UNKNOWN))

    def _parse_fields(self, zero_dir: Path, result: ConversionResult) -> int:
        """Import supported scalar/vector volume fields from the initial time."""
        if type(zero_dir) not in _PATH_TYPES:
            raise TypeError(f"zero_dir must be a Path, got {_type_name(zero_dir)}")
        # Bounded scan: an unbounded sorted(iterdir()) materialised
        # every entry of a hostile 0/ directory, and an unreadable
        # directory crashed convert() with a raw OSError.
        entries: list[Path] = []
        truncated = False
        try:
            for index, entry in enumerate(zero_dir.iterdir()):
                if index >= _MAX_DIR_ENTRIES:
                    truncated = True
                    break
                entries.append(entry)
        except OSError as exc:
            _record(
                result.gap_report,
                "unavailable",
                "fields",
                "zero_directory",
                f"Cannot list 0/ directory: {_bounded_error(exc)}",
            )
            return 0
        entries.sort(key=lambda entry: entry.name)
        if truncated:
            _record(
                result.gap_report,
                "unsupported_nonblocking",
                "fields",
                "zero_directory",
                f"0/ directory scan truncated at {_MAX_DIR_ENTRIES} "
                "entries; remaining field files were not examined.",
            )

        parsed = 0
        cell_count = self.setup.mesh_info.n_cells
        for field_file in entries:
            if field_file.name.startswith("."):
                continue
            if _probe(field_file, "is_dir"):
                # Subdirectories (the standard 0/uniform/) hold no
                # field files for this adapter.
                continue
            if not _probe(field_file, "is_file"):
                # FIFOs/devices are never opened; a named
                # non-regular entry is reported, not silently skipped.
                _record(
                    result.gap_report,
                    "unavailable",
                    "fields",
                    _safe_name(field_file.name),
                    "Field entry is not a regular file; not read.",
                )
                continue
            if not _is_clean_text(field_file.name):
                _record(
                    result.gap_report,
                    "unsupported_nonblocking",
                    "fields",
                    _safe_name(field_file.name),
                    "Field file name is not representable in the case "
                    "setup; values were not imported.",
                )
                continue
            if len(result.scalar_fields) + len(result.vec_fields) >= _MAX_ITEMS:
                _record(
                    result.gap_report,
                    "unsupported_nonblocking",
                    "fields",
                    "zero_directory",
                    f"Field count truncated at {_MAX_ITEMS} fields.",
                )
                break
            try:
                content = _read_bounded_text(
                    field_file, _MAX_FIELD_FILE_BYTES, "OpenFOAM field file"
                )
            except ValueError as exc:
                _record(
                    result.gap_report,
                    "unavailable",
                    "fields",
                    field_file.name,
                    f"Cannot read field file: {_bounded_error(exc)}",
                )
                continue

            # Comments must not supply the class or the internalField:
            # a commented-out "internalField uniform 999;" used to win
            # over the real entry.
            content = _strip_comments(content)
            class_matches = re.findall(r"\bclass\s+([A-Za-z0-9_]+)\s*;", content)
            if len(class_matches) > 1:
                _record(
                    result.gap_report,
                    "unsupported_nonblocking",
                    "fields",
                    field_file.name,
                    "Field file declares its class more than once.",
                )
                continue
            source_class = class_matches[0] if class_matches else ""
            if source_class not in {"volScalarField", "volVectorField"}:
                _record(
                    result.gap_report,
                    "unsupported_nonblocking",
                    "fields",
                    field_file.name,
                    f"Field class {source_class or 'unknown'} is not imported "
                    "as a cell-centred scalar/vector field.",
                    "Only volScalarField and volVectorField are currently supported.",
                )
                continue

            internal_matches = list(
                re.finditer(r"\binternalField\s+([^;]+);", content, re.DOTALL)
            )
            if len(internal_matches) > 1:
                _record(
                    result.gap_report,
                    "unsupported_nonblocking",
                    "fields",
                    field_file.name,
                    "Field file declares internalField more than once.",
                )
                continue
            match = internal_matches[0] if internal_matches else None
            if not match:
                _record(
                    result.gap_report,
                    "unavailable",
                    "fields",
                    field_file.name,
                    "No internalField entry found (boundary-only or "
                    "unsupported syntax)",
                )
                continue

            name = field_file.name
            parsed_value = self._parse_field_value_kind(match.group(1))
            if parsed_value is None:
                _record(
                    result.gap_report,
                    "unsupported_nonblocking",
                    "fields",
                    name,
                    "Unsupported internalField syntax: "
                    f"{' '.join(match.group(1).split())[:80]}",
                    "Use a uniform or nonuniform List<scalar/vector> internalField.",
                )
                continue
            parsed_field, kind, is_uniform = parsed_value
            # The declared value kind must match the field class: a
            # uniform vector in a volScalarField used to import as
            # three scalar values whenever the mesh had three cells.
            expected_kind = "scalar" if source_class == "volScalarField" else "vector"
            if kind is not None and kind != expected_kind:
                _record(
                    result.gap_report,
                    "unsupported_nonblocking",
                    "fields",
                    name,
                    f"Field class {source_class} holds {kind} values; "
                    "values were not imported.",
                )
                continue
            if is_uniform and parsed_field.size != _FIELD_DIMS[expected_kind]:
                _record(
                    result.gap_report,
                    "unsupported_nonblocking",
                    "fields",
                    name,
                    f"Uniform {expected_kind} field holds "
                    f"{parsed_field.size} values; values were not imported.",
                )
                continue

            if source_class == "volScalarField":
                if parsed_field.ndim != 1:
                    _record(
                        result.gap_report,
                        "unsupported_nonblocking",
                        "fields",
                        name,
                        f"Expected scalar values; got shape {parsed_field.shape}.",
                    )
                    continue
                if is_uniform and parsed_field.size == 1 and cell_count > 1:
                    if cell_count > _MAX_FIELD_ELEMENTS:
                        _record(
                            result.gap_report,
                            "unsupported_nonblocking",
                            "fields",
                            name,
                            "Field exceeds the supported bound.",
                        )
                        continue
                    parsed_field = np.full(
                        cell_count, parsed_field[0], dtype=np.float64
                    )
                elif cell_count and parsed_field.size != cell_count:
                    _record(
                        result.gap_report,
                        "unsupported_nonblocking",
                        "fields",
                        name,
                        f"Field has {parsed_field.size} values but mesh has "
                        f"{cell_count} cells.",
                    )
                    continue
                result.scalar_fields = [
                    (n, v) for n, v in result.scalar_fields if n != name
                ]
                result.scalar_fields.append((name, parsed_field))
            else:
                if is_uniform and parsed_field.shape == (3,) and cell_count > 0:
                    if cell_count * 3 > _MAX_FIELD_ELEMENTS:
                        _record(
                            result.gap_report,
                            "unsupported_nonblocking",
                            "fields",
                            name,
                            "Field exceeds the supported bound.",
                        )
                        continue
                    parsed_field = np.broadcast_to(parsed_field, (cell_count, 3)).copy()
                if (
                    parsed_field.ndim != 2
                    or parsed_field.shape[1] != 3
                    or (cell_count and parsed_field.shape[0] != cell_count)
                ):
                    _record(
                        result.gap_report,
                        "unsupported_nonblocking",
                        "fields",
                        name,
                        f"Expected {cell_count} three-component vectors; got "
                        f"shape {parsed_field.shape}.",
                    )
                    continue
                result.vec_fields = [(n, v) for n, v in result.vec_fields if n != name]
                result.vec_fields.append((name, parsed_field))
            parsed += 1

        return parsed

    def _parse_field_value(self, text: str) -> np.ndarray | None:
        """Parse an OpenFOAM internalField value into a numpy array."""
        parsed = self._parse_field_value_kind(text)
        return None if parsed is None else parsed[0]

    def _parse_field_value_kind(
        self, text: str
    ) -> tuple[np.ndarray, str | None, bool] | None:
        """Parse an internalField value with its declared kind/uniformity."""
        if type(text) is not str:
            raise TypeError(f"field value must be a string, got {_type_name(text)}")
        if len(text) > _MAX_FIELD_FILE_BYTES:
            raise ValueError(f"field value exceeds {_MAX_FIELD_FILE_BYTES} characters")
        text = _strip_comments(text).strip()
        if not text:
            return None

        uniform = re.match(r"^uniform\s+(.+?)\s*$", text, re.DOTALL)
        if uniform:
            body = uniform.group(1).strip()
            parenthesised = re.fullmatch(r"\(([^()]*)\)", body, re.DOTALL)
            if parenthesised:
                tokens = parenthesised.group(1).replace(",", " ").split()
            elif "(" in body or ")" in body:
                return None
            else:
                tokens = body.replace(",", " ").split()
            values = [_parse_float_token(token) for token in tokens]
            # Only scalar/vector volume fields reach this parser.
            if len(values) not in (1, 3) or any(v is None for v in values):
                return None
            kind = "scalar" if len(values) == 1 else "vector"
            return np.array(values, dtype=np.float64), kind, True

        nonuniform = re.match(r"^nonuniform\s+(.*)$", text, re.DOTALL)
        body = nonuniform.group(1) if nonuniform else text

        block = re.match(
            r"^(?:List<(\w+)>|(\w+))\s*(\d+)?\s*\((.*)\)\s*$", body, re.DOTALL
        )
        if not block:
            return None
        kind = block.group(1) or block.group(2)
        dims = _FIELD_DIMS.get(kind)
        if dims is None:
            return None

        entries = [e for e in re.split(r"[()]", block.group(4)) if e.strip()]
        values: list[float] = []
        for entry in entries:
            tokens = entry.replace(",", " ").split()
            # Parenthesised entries must each carry exactly one value
            # (a scalar list of vectors must not be reinterpreted as
            # more scalars); a single flat entry is split by dimension.
            if len(entries) > 1 and len(tokens) != dims:
                return None
            for token in tokens:
                value = _parse_float_token(token)
                if value is None:
                    return None
                values.append(value)
                if len(values) > _MAX_FIELD_ELEMENTS:
                    return None
        if not values or len(values) % dims != 0:
            return None
        if block.group(3) is not None:
            declared = _parse_int_token(block.group(3))
            if declared is None or declared != len(values) // dims:
                return None
        arr = np.array(values, dtype=np.float64)
        return (arr if dims == 1 else arr.reshape(-1, dims)), kind, False
