"""Native, dependency-free reader for common OpenFOAM ASCII case files.

The reader intentionally supports a documented subset of OpenFOAM syntax. It
never guesses binary payloads as text: unsupported encodings raise a clear
error and remain available in the original case directory.
"""

from __future__ import annotations

import math
import os
import re
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import numpy as np


@dataclass(frozen=True)
class OpenFOAMFieldSummary:
    """Metadata for a field available at one OpenFOAM time."""

    name: str
    dimensions: tuple[int, ...] | None
    boundary_types: dict[str, str]


@dataclass(frozen=True)
class OpenFOAMTimeSummary:
    """Fields available in a time directory."""

    name: str
    time: float
    fields: tuple[OpenFOAMFieldSummary, ...]


@dataclass(frozen=True)
class OpenFOAMCaseSummary:
    """Discoverable configuration and result metadata for a case."""

    path: Path
    application: str | None
    times: tuple[OpenFOAMTimeSummary, ...]
    dictionaries: tuple[str, ...]


_TOKEN_RE = re.compile(
    r'"(?:\\.|[^"\\])*"|\'(?:\\.|[^\'\\])*\'|[A-Za-z_][A-Za-z0-9_.]*\([^(){};]*\)|[{}();\[\]]|[^\s{}();\[\]]+'
)
_COMMENT_RE = re.compile(
    r'"(?:\\.|[^"\\])*"|\'(?:\\.|[^\'\\])*\'|//[^\n]*|/\*.*?\*/', re.DOTALL
)
_NUMERIC_RE = re.compile(
    r"^[+-]?(?:(?:[0-9]+(?:\.[0-9]*)?)|(?:\.[0-9]+))(?:[eE][+-]?[0-9]+)?$"
)
# Time directory names and time arguments use the same strict ASCII decimal
# syntax: float() also accepts "nan", "inf", "1_0", surrounding whitespace
# and non-ASCII digits, none of which name an OpenFOAM time directory.
_TIME_RE = re.compile(r"^[+-]?(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[eE][+-]?[0-9]+)?$")
_MAX_DEPTH = 64


def _strip_comments(text: str) -> str:
    """Remove comments without altering comment-like text inside quotes."""

    def replace(match: re.Match[str]) -> str:
        token = match.group(0)
        if token.startswith(('"', "'")):
            return token
        return " " * len(token)

    return _COMMENT_RE.sub(replace, text)


def _tokens(text: str) -> list[str]:
    """Tokenize the ASCII subset used by OpenFOAM dictionaries and fields."""
    cleaned = _strip_comments(text)
    if re.search(r"\bformat\s+binary\s*;", cleaned):
        raise ValueError(
            "Binary OpenFOAM files are not supported by the native Python reader"
        )
    if re.search(r"(?m)^\s*#", cleaned):
        raise ValueError(
            "OpenFOAM preprocessor directives are not supported by the native "
            "Python reader"
        )
    return _TOKEN_RE.findall(cleaned)


_ESCAPES = {"n": "\n", "t": "\t", "r": "\r", "\\": "\\", '"': '"', "'": "'"}


def _atom(token: str) -> Any:
    if token[:1] in {'"', "'"}:
        if len(token) < 2 or token[-1] != token[0]:
            raise ValueError(f"Unterminated quoted string in OpenFOAM file: {token!r}")
        body = token[1:-1]
        return re.sub(
            r"\\(.)",
            lambda match: _ESCAPES.get(match.group(1), match.group(1)),
            body,
        )
    if _NUMERIC_RE.match(token):
        if not any(c in token.lower() for c in (".", "e")):
            # Parse integers exactly; going through float would silently
            # round values beyond 2**53.
            return int(token)
        value = float(token)
        if not math.isfinite(value):
            raise ValueError(f"Numeric value out of range: {token!r}")
        return value
    if token in {"true", "false"}:
        return token == "true"
    return token


def _parse_group(
    tokens: list[str], index: int, depth: int = 0
) -> tuple[list[Any], int]:
    """Parse a parenthesized list and return the next token index."""
    if index >= len(tokens) or tokens[index] not in {"(", "["}:
        raise ValueError("Expected a list delimiter while parsing OpenFOAM list")
    if depth > _MAX_DEPTH:
        raise ValueError("OpenFOAM list nesting is too deep")
    closing = ")" if tokens[index] == "(" else "]"
    values: list[Any] = []
    index += 1
    while index < len(tokens) and tokens[index] != closing:
        if tokens[index] in {"(", "["}:
            nested, index = _parse_group(tokens, index, depth + 1)
            values.append(nested)
        elif tokens[index] in {"{", "}", ";", ")", "]"}:
            raise ValueError(f"Unexpected token {tokens[index]!r} in OpenFOAM list")
        else:
            values.append(_atom(tokens[index]))
            index += 1
    if index >= len(tokens):
        raise ValueError("Unterminated OpenFOAM list")
    return values, index + 1


def _value(tokens: list[str]) -> Any:
    if not tokens:
        return None
    if tokens[0] in {"(", "["}:
        parsed, next_index = _parse_group(tokens, 0)
        if next_index == len(tokens):
            return parsed
    if len(tokens) == 1:
        return _atom(tokens[0])
    if tokens[0] == "uniform":
        if len(tokens) > 1 and tokens[1] == "(":
            vector, next_index = _parse_group(tokens, 1)
            if next_index == len(tokens):
                return {"uniform": vector}
        if len(tokens) == 2:
            return {"uniform": _atom(tokens[1])}
    return " ".join(str(_atom(token)) for token in tokens)


def _parse_dictionary_tokens(
    tokens: list[str], index: int = 0, *, nested: bool = False, depth: int = 0
) -> tuple[dict[str, Any], int]:
    if depth > _MAX_DEPTH:
        raise ValueError("OpenFOAM dictionary nesting is too deep")
    result: dict[str, Any] = {}
    while index < len(tokens):
        if tokens[index] == "}":
            if not nested:
                raise ValueError("Unexpected '}' in OpenFOAM dictionary")
            return result, index + 1
        if tokens[index] in {"{", ")", ";"}:
            raise ValueError(
                f"Unexpected token {tokens[index]!r} in OpenFOAM dictionary"
            )
        key_atom = _atom(tokens[index])
        if not isinstance(key_atom, str):
            raise ValueError(  # noqa: TRY004
                f"OpenFOAM dictionary key must be a word, got {tokens[index]!r}"
            )
        key = key_atom
        if key in result:
            # Keeping the last value silently discards the earlier entry
            # (a duplicated boundary patch or dimensions line changed the
            # case without any signal).
            raise ValueError(f"Duplicate OpenFOAM dictionary key {key!r}")
        index += 1
        if index < len(tokens) and tokens[index] == "{":
            child, index = _parse_dictionary_tokens(
                tokens, index + 1, nested=True, depth=depth + 1
            )
            result[key] = child
            if index < len(tokens) and tokens[index] == ";":
                index += 1
            continue

        value_tokens: list[str] = []
        depth = 0
        while index < len(tokens):
            token = tokens[index]
            if token in {"(", "["}:
                depth += 1
            elif token in {")", "]"}:
                depth -= 1
                if depth < 0:
                    raise ValueError(
                        f"Unmatched closing list delimiter in value for {key!r}"
                    )
            if token == ";" and depth == 0:
                index += 1
                break
            if token == "}" and depth == 0:
                # Some OpenFOAM entries omit the trailing semicolon.
                break
            value_tokens.append(token)
            index += 1
        if "{" in value_tokens or "}" in value_tokens:
            raise ValueError(f"Malformed value for OpenFOAM key {key!r}")
        result[key] = _value(value_tokens)
    if nested:
        raise ValueError("Unterminated OpenFOAM dictionary block")
    return result, index


def _foamfile_split(tokens: list[str], path: Path) -> tuple[dict[str, Any], list[str]]:
    """Split a leading ``FoamFile { ... }`` header from the body tokens."""
    if tokens[:1] != ["FoamFile"]:
        return {}, tokens
    if len(tokens) < 2 or tokens[1] != "{":
        raise ValueError(f"Malformed FoamFile header in {path}: expected '{{'")
    depth = 0
    index = 1
    while index < len(tokens):
        if tokens[index] == "{":
            depth += 1
        elif tokens[index] == "}":
            depth -= 1
            if depth == 0:
                break
        index += 1
    if depth != 0:
        raise ValueError(f"Unterminated FoamFile header in {path}")
    header, _ = _parse_dictionary_tokens(tokens[2:index])
    return header, tokens[index + 1 :]


def _read_dictionary_file(path: Path) -> dict[str, Any]:
    try:
        text = path.read_text(encoding="utf-8")
    except UnicodeDecodeError as exc:
        raise ValueError(f"Not an ASCII OpenFOAM dictionary: {path}") from exc
    tokens = _tokens(text)
    # The FoamFile header is file metadata, not user entries.
    _, body = _foamfile_split(tokens, path)
    parsed, _ = _parse_dictionary_tokens(body)
    return parsed


def _time_directories(path: Path) -> list[tuple[float, Path]]:
    times: list[tuple[float, Path]] = []
    for child in path.iterdir():
        if not child.is_dir():
            continue
        if not _TIME_RE.match(child.name):
            continue
        value = float(child.name)
        if math.isfinite(value):
            times.append((value, child))
    return sorted(times, key=lambda item: (item[0], item[1].name))


def _case_path(case_path: str | Path) -> Path:
    if isinstance(case_path, bool) or not isinstance(case_path, (str, os.PathLike)):
        raise TypeError(
            f"case_path must be a string or path, got {type(case_path).__name__}"
        )
    if isinstance(case_path, str) and not case_path:
        raise ValueError("case_path must not be empty")
    path = Path(case_path).expanduser().resolve()
    if not path.is_dir():
        raise NotADirectoryError(f"OpenFOAM case directory does not exist: {path}")
    return path


def _select_time(path: Path, time: str | float) -> tuple[float, Path]:
    """Resolve ``time`` to one time directory, rejecting ambiguous matches.

    Two directories naming the same time (``1`` and ``1.0``) used to be
    picked between by filesystem iteration order.
    """
    directories = _time_directories(path)
    if isinstance(time, str) and time == "latest":
        if not directories:
            raise ValueError(f"No numeric OpenFOAM time directories found in {path}")
        time_value = directories[-1][0]
    else:
        if isinstance(time, bool) or not isinstance(time, (int, float, str)):
            raise TypeError(
                f"time must be 'latest', a number or a numeric string, "
                f"got {type(time).__name__}"
            )
        if isinstance(time, str):
            if not _TIME_RE.match(time):
                raise ValueError(f"Invalid OpenFOAM time {time!r}")
            time_value = float(time)
        else:
            time_value = float(time)
        if not math.isfinite(time_value):
            raise ValueError(f"Invalid OpenFOAM time {time!r}")
    matches = [item for item in directories if item[0] == time_value]
    if not matches:
        raise FileNotFoundError(f"OpenFOAM time directory {time!r} not found in {path}")
    if len(matches) > 1:
        names = ", ".join(item[1].name for item in matches)
        raise ValueError(
            f"Ambiguous OpenFOAM time {time_value:g}: directories {names} "
            "name the same time"
        )
    return matches[0]


def _validated_cell_count(cell_count: int | None) -> int | None:
    if cell_count is None:
        return None
    if isinstance(cell_count, bool) or not isinstance(cell_count, (int, np.integer)):
        raise TypeError(f"cell_count must be an integer or None, got {cell_count!r}")
    if cell_count < 0:
        raise ValueError(f"cell_count must not be negative, got {cell_count}")
    return int(cell_count)


def _numeric_array(parsed: Any, path: Path) -> np.ndarray:
    """Convert parsed field values, rejecting non-numeric or ragged data."""
    stack = [parsed]
    while stack:
        value = stack.pop()
        if isinstance(value, list):
            stack.extend(value)
        elif isinstance(value, bool) or not isinstance(value, (int, float)):
            raise ValueError(  # noqa: TRY004 - malformed files are ValueError here
                f"Non-numeric internalField value {value!r} in {path}"
            )
        elif isinstance(value, int) and abs(value) > 2**53:
            # float64 cannot represent it exactly; converting would silently
            # round the field value (and huge integers overflow outright).
            raise ValueError(
                f"internalField value {value} in {path} is too large to "
                "represent exactly"
            )
        elif not math.isfinite(value):
            raise ValueError(f"Non-finite internalField value {value!r} in {path}")
    try:
        return np.asarray(parsed, dtype=np.float64)
    except (ValueError, OverflowError) as exc:
        raise ValueError(f"Malformed internalField values in {path}: {exc}") from exc


def _read_field_file(path: Path, *, cell_count: int | None = None) -> dict[str, Any]:
    with path.open("rb") as stream:
        prefix = stream.read(4096).decode("ascii", errors="ignore")
    if re.search(r"\bformat\s+binary\s*;", _strip_comments(prefix)):
        raise ValueError(
            "Binary OpenFOAM files are not supported by the native Python reader"
        )
    try:
        text = path.read_text(encoding="utf-8")
    except UnicodeDecodeError as exc:
        raise ValueError(f"Not an ASCII OpenFOAM field file: {path}") from exc
    tokens = _tokens(text)
    if not tokens or tokens[0] != "FoamFile":
        raise ValueError(f"Missing FoamFile header in {path}")
    foam_header, body = _foamfile_split(tokens, path)
    source_class = foam_header.get("class")
    if not isinstance(source_class, str) or not re.fullmatch(
        r"[A-Za-z][A-Za-z0-9_]*", source_class
    ):
        raise ValueError(f"Missing or malformed FoamFile class in {path}")
    header_format = foam_header.get("format")
    if header_format is not None and header_format != "ascii":
        # Also catches a quoted format ("binary") the token scan misses.
        raise ValueError(
            f"Unsupported FoamFile format {header_format!r} in {path}; "
            "only ascii is supported by the native Python reader"
        )
    entries, _ = _parse_dictionary_tokens(body)
    dimensions_raw = entries.get("dimensions")
    if dimensions_raw is None:
        dimensions = ()
    elif (
        isinstance(dimensions_raw, list)
        and len(dimensions_raw) == 7
        and all(
            isinstance(v, int) and not isinstance(v, bool) and abs(v) <= 1000
            for v in dimensions_raw
        )
    ):
        dimensions = tuple(dimensions_raw)
    else:
        raise ValueError(f"Malformed dimensions in {path}: {dimensions_raw!r}")

    # Only a top-level internalField counts; one nested in boundaryField
    # must not be mistaken for the field values, and duplicates are an
    # error rather than silently keeping the first.
    internal_tokens: list[str] | None = None
    brace_depth = 0
    for i, token in enumerate(body):
        if token == "{":
            brace_depth += 1
        elif token == "}":
            brace_depth -= 1
        elif token == "internalField" and brace_depth == 0:
            if internal_tokens is not None:
                raise ValueError(f"Duplicate internalField in {path}")
            end = i + 1
            depth = 0
            while end < len(body):
                if body[end] == "(":
                    depth += 1
                elif body[end] == ")":
                    depth -= 1
                elif body[end] == ";" and depth == 0:
                    break
                end += 1
            internal_tokens = body[i + 1 : end]
    if internal_tokens is None:
        raise ValueError(f"Missing internalField in {path}")

    uniform = bool(internal_tokens and internal_tokens[0] == "uniform")
    if uniform:
        values_tokens = internal_tokens[1:]
        if values_tokens and values_tokens[0] == "(":
            parsed_values, next_index = _parse_group(values_tokens, 0)
            if next_index != len(values_tokens) or not parsed_values:
                raise ValueError(f"Malformed uniform internalField in {path}")
            raw = _numeric_array(parsed_values, path)
        elif len(values_tokens) == 1:
            raw = _numeric_array(_atom(values_tokens[0]), path)
        else:
            raise ValueError(f"Malformed uniform internalField in {path}")
        if cell_count is not None:
            raw = np.broadcast_to(raw, (cell_count,) + raw.shape).copy()
    elif internal_tokens and internal_tokens[0] == "nonuniform":
        # nonuniform List<type> <count> ( ... ), with nothing before the
        # declared count or after the closing parenthesis, and the count
        # must match the number of entries actually present.
        rest = internal_tokens[1:]
        if rest and re.fullmatch(r"List<[^<>]+>", rest[0]):
            rest = rest[1:]
        if len(rest) < 2 or rest[1] != "(":
            raise ValueError(f"Unsupported internalField encoding in {path}")
        declared = _atom(rest[0])
        if isinstance(declared, bool) or not isinstance(declared, int) or declared < 0:
            raise ValueError(f"Malformed nonuniform count in {path}: {rest[0]!r}")
        parsed_values, next_index = _parse_group(rest, 1)
        if next_index != len(rest):
            raise ValueError(f"Malformed nonuniform internalField in {path}")
        if len(parsed_values) != declared:
            raise ValueError(
                f"nonuniform internalField in {path} declares {declared} "
                f"values but contains {len(parsed_values)}"
            )
        raw = _numeric_array(parsed_values, path)
    else:
        raise ValueError(f"Unsupported internalField encoding in {path}")

    if (
        cell_count is not None
        and source_class.startswith("vol")
        and (raw.ndim == 0 or raw.shape[0] != cell_count)
    ):
        actual_count = 1 if raw.ndim == 0 else raw.shape[0]
        raise ValueError(
            f"Volume field {path.name} has {actual_count} values, "
            f"but the mesh has {cell_count} cells"
        )

    boundary: dict[str, Any] = {}
    boundary_fields = entries.get("boundaryField", {})
    if not isinstance(boundary_fields, dict):
        # Silently treating this as "no boundary conditions" loses every
        # patch in the file.
        raise ValueError(f"Malformed boundaryField in {path}: {boundary_fields!r}")  # noqa: TRY004
    for patch, condition in boundary_fields.items():
        if not isinstance(condition, dict):
            raise ValueError(  # noqa: TRY004
                f"Malformed boundary condition for patch {patch!r} in {path}"
            )
        condition_type = condition.get("type")
        if condition_type is not None and not isinstance(condition_type, str):
            raise ValueError(
                f"Malformed boundary type for patch {patch!r} in {path}: "
                f"{condition_type!r}"
            )
        boundary[patch] = condition

    return {
        "name": path.name,
        "class": source_class,
        "time": 0.0,
        "dimensions": dimensions,
        "internal": raw,
        "boundary": boundary,
        "uniform": uniform,
    }


def inspect_openfoam_case(case_path: str | Path) -> OpenFOAMCaseSummary:
    """Inspect dictionaries, numeric time directories, and field metadata."""
    path = _case_path(case_path)

    control_path = path / "system" / "controlDict"
    application = None
    if control_path.is_file():
        raw_application = _read_dictionary_file(control_path).get("application")
        if raw_application is not None:
            if not isinstance(raw_application, str) or not raw_application:
                raise ValueError(
                    f"Malformed application in {control_path}: {raw_application!r}"
                )
            application = raw_application

    dictionary_paths: list[str] = []
    for folder in ("system", "constant"):
        root = path / folder
        if root.is_dir():
            dictionary_paths.extend(
                str(item.relative_to(path))
                for item in sorted(root.rglob("*"))
                if item.is_file() and not item.name.startswith(".")
            )

    time_summaries = []
    for value, directory in _time_directories(path):
        summaries = []
        for file_path in sorted(directory.iterdir()):
            if not file_path.is_file() or file_path.name.startswith("."):
                continue
            try:
                data = _read_field_file(file_path)
            except (
                OSError,
                ValueError,
                TypeError,
                IndexError,
                UnicodeError,
                OverflowError,
                RecursionError,
            ):
                continue
            summaries.append(
                OpenFOAMFieldSummary(
                    name=file_path.name,
                    dimensions=data["dimensions"] or None,
                    boundary_types={
                        patch: condition["type"]
                        for patch, condition in data["boundary"].items()
                        if condition.get("type") is not None
                    },
                )
            )
        time_summaries.append(
            OpenFOAMTimeSummary(
                name=directory.name,
                time=value,
                fields=tuple(summaries),
            )
        )
    return OpenFOAMCaseSummary(
        path=path,
        application=application,
        times=tuple(time_summaries),
        dictionaries=tuple(dictionary_paths),
    )


def read_openfoam_field(
    case_path: str | Path, time: str | float, field_name: str
) -> dict[str, Any]:
    """Read a single field's internal and boundary values from an ASCII case."""
    path = _case_path(case_path)
    if (
        not isinstance(field_name, str)
        or not field_name
        or field_name in {".", ".."}
        or "/" in field_name
        or "\\" in field_name
        or "\x00" in field_name
    ):
        # A name with a separator used to escape the selected time
        # directory (e.g. "../1/p" read another time's field while
        # reporting the requested time).
        raise ValueError(f"Invalid OpenFOAM field name {field_name!r}")
    time_value, directory = _select_time(path, time)
    field_path = directory / field_name
    if not field_path.is_file():
        raise FileNotFoundError(f"OpenFOAM field file not found: {field_path}")
    data = _read_field_file(field_path)
    data["time"] = time_value
    return data


def read_openfoam_time_fields(
    case_path: str | Path,
    time: str | float = "latest",
    *,
    cell_count: int | None = None,
) -> dict[str, dict[str, Any]]:
    """Read all ASCII field files from a selected time directory.

    Uniform scalar/vector fields are expanded to cell_count when supplied.
    Tensor and non-volume fields are retained as source data for explicit gap
    reporting by the adapter; they are never coerced to scalar/vector fields.
    """
    path = _case_path(case_path)
    cell_count = _validated_cell_count(cell_count)
    time_value, directory = _select_time(path, time)

    fields: dict[str, dict[str, Any]] = {}
    for field_path in sorted(directory.iterdir()):
        if not field_path.is_file() or field_path.name.startswith("."):
            continue
        try:
            data = _read_field_file(field_path, cell_count=cell_count)
        except (
            OSError,
            ValueError,
            TypeError,
            IndexError,
            UnicodeError,
            OverflowError,
            RecursionError,
        ) as exc:
            raise ValueError(
                f"Cannot decode field {field_path.name} at time {directory.name}: {exc}"
            ) from exc
        data["time"] = time_value
        fields[field_path.name] = data
    return fields


def read_openfoam_dictionaries(case_path: str | Path) -> dict[str, Any]:
    """Parse known OpenFOAM setup dictionaries into JSON-compatible values."""
    path = _case_path(case_path)
    candidates = (
        "system/controlDict",
        "system/fvSchemes",
        "system/fvSolution",
        "system/fvOptions",
        "system/fvConstraints",
        "system/decomposeParDict",
        "constant/transportProperties",
        "constant/physicalProperties",
        "constant/thermophysicalProperties",
        "constant/turbulenceProperties",
        "constant/momentumTransport",
        "constant/radiationProperties",
        "constant/g",
    )
    dictionaries: dict[str, Any] = {}
    for relative in candidates:
        file_path = path / relative
        if file_path.is_file():
            try:
                dictionaries[relative] = _read_dictionary_file(file_path)
            except (OSError, ValueError, TypeError, UnicodeError) as exc:
                raise ValueError(
                    f"Cannot parse OpenFOAM dictionary {relative}: {exc}"
                ) from exc
    return dictionaries
