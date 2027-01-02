"""Native, dependency-free reader for common OpenFOAM ASCII case files.

The reader intentionally supports a documented subset of OpenFOAM syntax. It
never guesses binary payloads as text: unsupported encodings raise a clear
error and remain available in the original case directory.

Reads are bounded and fail closed, aligned with the neighbouring io
adapters: exact path/text arguments (4096 characters, ``~`` re-checked),
regular files only (a FIFO is never opened blocking), dictionary files
capped at 16 MiB and field files at 512 MiB, directory scans capped at
100 000 entries, text values at 4096 characters, collections at 100 000
items and field elements at 100 000 000. A present but non-regular
dictionary or field is an error, never silently skipped.
"""

from __future__ import annotations

import math
import os
import re
import stat
import unicodedata
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import numpy as np

_MAX_PATH_CHARS = 4096
_MAX_TEXT_CHARS = 4096
_MAX_ITEMS = 100_000
_MAX_DIR_ENTRIES = 100_000
_MAX_DICTIONARY_FILE_BYTES = 16 * 1024 * 1024
_MAX_FIELD_FILE_BYTES = 512 * 1024 * 1024
_MAX_FIELD_ELEMENTS = 100_000_000
_MAX_DICTIONARY_TOKENS = 1_000_000
_MAX_FIELD_TOKENS = 110_000_000
_MAX_VALUE_TOKENS = 1_000_000
_MAX_TOKEN_CHARS = 128
_MAX_INT_DIGITS = 19
_UNCLEAN_CATEGORIES = frozenset({"Cc", "Cf", "Cs", "Zl", "Zp"})
_PATH_TYPES = frozenset({Path, type(Path())})


def _type_name(value: object) -> str:
    name = type(value).__name__
    if type(name) is str and len(name) <= 64 and name.isprintable():
        return name
    return "object"


def _is_clean_text(raw: object, limit: int = _MAX_TEXT_CHARS) -> bool:
    """Exact text the setup schema can store and a report can print."""
    return (
        type(raw) is str
        and len(raw) <= limit
        and not any(unicodedata.category(char) in _UNCLEAN_CATEGORIES for char in raw)
    )


def _is_value_text(raw: str) -> bool:
    """Dictionary string value: tab/newline allowed, other controls not."""
    return len(raw) <= _MAX_TEXT_CHARS and not any(
        unicodedata.category(char) in _UNCLEAN_CATEGORIES and char not in "\t\n\r"
        for char in raw
    )


def _safe_name(name: str) -> str:
    """A filesystem name that can always enter an error message."""
    return "".join(
        char
        if unicodedata.category(char) not in _UNCLEAN_CATEGORIES
        else f"\\u{ord(char):04x}"
        for char in name
    )[:_MAX_TEXT_CHARS]


def _bounded_error(exc: BaseException) -> str:
    try:
        text = str(exc)
    except Exception:  # noqa: BLE001 - untrusted __str__
        text = _type_name(exc)
    cleaned = _safe_name(text[:1024])
    return cleaned if len(text) <= 1024 else cleaned[:1023] + "…"


@dataclass(frozen=True)
class OpenFOAMFieldSummary:
    """Metadata for a field available at one OpenFOAM time."""

    name: str
    dimensions: tuple[int, ...] | None
    boundary_types: dict[str, str]

    def __post_init__(self) -> None:
        if (
            not _is_clean_text(self.name)
            or not self.name.strip()
            or "/" in self.name
            or "\\" in self.name
        ):
            raise ValueError("field summary name must be clean bounded text")
        if self.dimensions is not None and (
            type(self.dimensions) is not tuple
            or len(self.dimensions) != 7
            or any(
                type(value) is not int or abs(value) > 1000 for value in self.dimensions
            )
        ):
            raise ValueError("field summary dimensions must be 7 bounded integers")
        if (
            type(self.boundary_types) is not dict
            or len(self.boundary_types) > _MAX_ITEMS
        ):
            raise TypeError("field summary boundary_types must be a bounded dict")
        copied = {}
        for patch, condition_type in self.boundary_types.items():
            if (
                not _is_clean_text(patch)
                or not patch.strip()
                or not _is_clean_text(condition_type)
                or not condition_type.strip()
            ):
                raise ValueError(
                    "field summary boundary types must be clean bounded text"
                )
            copied[patch] = condition_type
        # Frozen only stops attribute assignment; copy the mapping so a
        # caller mutating its dict cannot rewrite the summary.
        object.__setattr__(self, "boundary_types", copied)


@dataclass(frozen=True)
class OpenFOAMTimeSummary:
    """Fields available in a time directory."""

    name: str
    time: float
    fields: tuple[OpenFOAMFieldSummary, ...]

    def __post_init__(self) -> None:
        if not _is_clean_text(self.name) or not self.name.strip():
            raise ValueError("time summary name must be clean bounded text")
        if type(self.time) not in (int, float) or not math.isfinite(self.time):
            raise ValueError("time summary time must be a finite number")
        object.__setattr__(self, "time", float(self.time))
        if (
            type(self.fields) is not tuple
            or len(self.fields) > _MAX_ITEMS
            or any(type(field) is not OpenFOAMFieldSummary for field in self.fields)
        ):
            raise TypeError("time summary fields must be a bounded tuple of summaries")


@dataclass(frozen=True)
class OpenFOAMCaseSummary:
    """Discoverable configuration and result metadata for a case."""

    path: Path
    application: str | None
    times: tuple[OpenFOAMTimeSummary, ...]
    dictionaries: tuple[str, ...]

    def __post_init__(self) -> None:
        if type(self.path) not in _PATH_TYPES or not _is_clean_text(
            str(self.path), _MAX_PATH_CHARS
        ):
            raise TypeError("case summary path must be a bounded clean Path")
        if self.application is not None and (
            not _is_clean_text(self.application) or not self.application.strip()
        ):
            raise ValueError("case summary application must be clean bounded text")
        if (
            type(self.times) is not tuple
            or len(self.times) > _MAX_ITEMS
            or any(type(item) is not OpenFOAMTimeSummary for item in self.times)
        ):
            raise TypeError("case summary times must be a bounded tuple of summaries")
        if (
            type(self.dictionaries) is not tuple
            or len(self.dictionaries) > _MAX_ITEMS
            or any(
                not _is_clean_text(item) or not item.strip()
                for item in self.dictionaries
            )
        ):
            raise TypeError("case summary dictionaries must be bounded clean text")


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
        # One space, not len(token) spaces: preserving positions is not
        # needed and duplicated a whole-file comment in memory.
        return " "

    return _COMMENT_RE.sub(replace, text)


def _tokens(text: str, max_tokens: int) -> list[str]:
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
    tokens: list[str] = []
    for match in _TOKEN_RE.finditer(cleaned):
        tokens.append(match.group(0))
        if len(tokens) > max_tokens:
            raise ValueError(f"OpenFOAM file exceeds {max_tokens} tokens")
    return tokens


_ESCAPES = {"n": "\n", "t": "\t", "r": "\r", "\\": "\\", '"': '"', "'": "'"}


def _atom(token: str) -> Any:
    if token[:1] in {'"', "'"}:
        if len(token) < 2 or token[-1] != token[0]:
            raise ValueError("Unterminated quoted string in OpenFOAM file")
        body = token[1:-1]
        value = re.sub(
            r"\\(.)",
            lambda match: _ESCAPES.get(match.group(1), match.group(1)),
            body,
            flags=re.DOTALL,
        )
        if not _is_value_text(value):
            raise ValueError("OpenFOAM text value is not bounded clean text")
        return value
    if _NUMERIC_RE.match(token):
        if len(token) > _MAX_TOKEN_CHARS:
            raise ValueError("Numeric token in OpenFOAM file is too long")
        if not any(c in token.lower() for c in (".", "e")):
            # Parse integers exactly; going through float would silently
            # round values beyond 2**53. Digit count is capped first so
            # a hostile 5 000-digit count is a clean parse error, not
            # Python's conversion-limit error. 19 digits covers the
            # signed 64-bit labels OpenFOAM writes.
            if len(token.lstrip("+-")) > _MAX_INT_DIGITS:
                raise ValueError("Integer value in OpenFOAM file is out of range")
            return int(token)
        value = float(token)
        if not math.isfinite(value):
            raise ValueError("Numeric value in OpenFOAM file is out of range")
        return value
    if token in {"true", "false"}:
        return token == "true"
    if not _is_value_text(token):
        raise ValueError("OpenFOAM text value is not bounded clean text")
    return token


def _parse_group(
    tokens: list[str],
    index: int,
    depth: int = 0,
    max_items: int = _MAX_ITEMS,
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
        if len(values) >= max_items:
            raise ValueError(f"OpenFOAM list exceeds {max_items} items")
        if tokens[index] in {"(", "["}:
            nested, index = _parse_group(tokens, index, depth + 1, max_items)
            values.append(nested)
        elif tokens[index] in {"{", "}", ";", ")", "]"}:
            raise ValueError("Unexpected token in OpenFOAM list")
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
    parts: list[str] = []
    total = 0
    for token in tokens:
        part = str(_atom(token))
        total += len(part) + 1
        if total > _MAX_TEXT_CHARS:
            raise ValueError("OpenFOAM text value is not bounded clean text")
        parts.append(part)
    return " ".join(parts)


def _parse_dictionary_tokens(
    tokens: list[str],
    index: int = 0,
    *,
    nested: bool = False,
    depth: int = 0,
    skip_value_keys: frozenset[str] = frozenset(),
) -> tuple[dict[str, Any], int]:
    if depth > _MAX_DEPTH:
        raise ValueError("OpenFOAM dictionary nesting is too deep")
    result: dict[str, Any] = {}
    while index < len(tokens):
        if tokens[index] == "}":
            if not nested:
                raise ValueError("Unexpected '}' in OpenFOAM dictionary")
            return result, index + 1
        if tokens[index] in {"{", ")", "]", ";", "(", "["}:
            raise ValueError("Unexpected token in OpenFOAM dictionary")
        key_atom = _atom(tokens[index])
        if not isinstance(key_atom, str):
            raise ValueError(  # noqa: TRY004
                "OpenFOAM dictionary key must be a word"
            )
        key = key_atom
        if not _is_clean_text(key) or not key.strip():
            raise ValueError("OpenFOAM dictionary key is not bounded clean text")
        if key in result:
            # Keeping the last value silently discards the earlier entry
            # (a duplicated boundary patch or dimensions line changed the
            # case without any signal).
            raise ValueError(
                f"Duplicate OpenFOAM dictionary key {_safe_name(key)[:200]!r}"
            )
        if len(result) >= _MAX_ITEMS:
            raise ValueError(f"OpenFOAM dictionary exceeds {_MAX_ITEMS} entries")
        index += 1
        if index < len(tokens) and tokens[index] == "{":
            child, index = _parse_dictionary_tokens(
                tokens, index + 1, nested=True, depth=depth + 1
            )
            result[key] = child
            if index < len(tokens) and tokens[index] == ";":
                index += 1
            continue

        # Entries whose raw tokens are read separately (a field's
        # internalField) are scanned but not stored: storing them used
        # to join every field value into one giant string.
        skip = not nested and key in skip_value_keys
        value_tokens: list[str] = []
        # Not named ``depth``: shadowing the nesting depth here reset it
        # to the parenthesis depth after every value entry, so a block
        # preceded by a value at each level nested without bound.
        paren_depth = 0
        brace_depth = 0
        while index < len(tokens):
            token = tokens[index]
            if token in {"(", "["}:
                paren_depth += 1
            elif token in {")", "]"}:
                paren_depth -= 1
                if paren_depth < 0:
                    raise ValueError("Unmatched closing list delimiter in value")
            elif token == "{":
                brace_depth += 1
            elif token == "}":
                if brace_depth == 0 and paren_depth == 0:
                    # Some OpenFOAM entries omit the trailing semicolon.
                    break
                brace_depth -= 1
            if token == ";" and paren_depth == 0 and brace_depth == 0:
                index += 1
                break
            if not skip:
                if len(value_tokens) >= _MAX_VALUE_TOKENS:
                    raise ValueError(
                        f"OpenFOAM entry value exceeds {_MAX_VALUE_TOKENS} tokens"
                    )
                value_tokens.append(token)
            index += 1
        if "{" in value_tokens or "}" in value_tokens:
            raise ValueError("Malformed value in OpenFOAM dictionary")
        result[key] = None if skip else _value(value_tokens)
    if nested:
        raise ValueError("Unterminated OpenFOAM dictionary block")
    return result, index


def _foamfile_split(tokens: list[str], path: Path) -> tuple[dict[str, Any], list[str]]:
    """Split a leading ``FoamFile { ... }`` header from the body tokens."""
    if tokens[:1] != ["FoamFile"]:
        return {}, tokens
    if len(tokens) < 2 or tokens[1] != "{":
        raise ValueError(
            f"Malformed FoamFile header in {_safe_name(str(path))}: expected '{{'"
        )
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
        raise ValueError(f"Unterminated FoamFile header in {_safe_name(str(path))}")
    header, _ = _parse_dictionary_tokens(tokens[2:index])
    return header, tokens[index + 1 :]


def _probe(path: Path, method: str) -> bool:
    # A component longer than the filesystem limit raises
    # ENAMETOOLONG from stat instead of answering False.
    try:
        return bool(getattr(path, method)())
    except (OSError, ValueError):
        return False


def _present(path: Path) -> bool:
    """True when something is there, even a FIFO or broken symlink."""
    try:
        return os.path.lexists(path)
    except (OSError, ValueError):
        return False


def _read_bounded_text(path: Path, max_bytes: int, label: str) -> str:
    """Bounded regular-file text read, fail closed with ``ValueError``.

    Only regular files are read: opening a FIFO/device would block
    forever waiting for a writer. ``O_NONBLOCK`` keeps even a race
    (regular file swapped for a FIFO after a check) from blocking;
    the ``fstat`` then rejects anything non-regular.
    """
    if type(path) not in _PATH_TYPES:
        raise TypeError(f"{label} path must be a Path, got {_type_name(path)}")
    try:
        descriptor = os.open(
            path,
            os.O_RDONLY | getattr(os, "O_NONBLOCK", 0) | getattr(os, "O_CLOEXEC", 0),
        )
    except OSError as exc:
        raise ValueError(
            f"Cannot read {label} {_safe_name(str(path))}: "
            f"{exc.strerror or _type_name(exc)}"
        ) from None
    try:
        if not stat.S_ISREG(os.fstat(descriptor).st_mode):
            raise ValueError(
                f"Cannot read {label} {_safe_name(str(path))}: not a regular file"
            )
        with os.fdopen(descriptor, "rb") as stream:
            descriptor = -1
            raw = stream.read(max_bytes + 1)
    except OSError as exc:
        raise ValueError(
            f"Cannot read {label} {_safe_name(str(path))}: "
            f"{exc.strerror or _type_name(exc)}"
        ) from None
    finally:
        if descriptor >= 0:
            os.close(descriptor)
    if len(raw) > max_bytes:
        raise ValueError(f"{label} {_safe_name(str(path))} exceeds {max_bytes} bytes")
    try:
        # A UTF-8 BOM is tolerated, as in the neighbouring adapters.
        return raw.decode("utf-8-sig" if raw.startswith(b"\xef\xbb\xbf") else "utf-8")
    except UnicodeDecodeError:
        raise ValueError(
            f"{label} {_safe_name(str(path))} is not valid UTF-8 text"
        ) from None


def _read_dictionary_file(path: Path) -> dict[str, Any]:
    text = _read_bounded_text(path, _MAX_DICTIONARY_FILE_BYTES, "OpenFOAM dictionary")
    tokens = _tokens(text, _MAX_DICTIONARY_TOKENS)
    # The FoamFile header is file metadata, not user entries.
    header, body = _foamfile_split(tokens, path)
    header_format = header.get("format")
    if header_format is not None and header_format != "ascii":
        raise ValueError(
            f"Unsupported FoamFile format in {_safe_name(str(path))}; "
            "only ascii is supported by the native Python reader"
        )
    parsed, _ = _parse_dictionary_tokens(body)
    return parsed


def _scan_entries(path: Path, label: str) -> list[Path]:
    """Sorted directory entries, capped fail-closed."""
    entries: list[Path] = []
    try:
        with os.scandir(path) as iterator:
            for entry in iterator:
                entries.append(Path(entry.path))
                if len(entries) > _MAX_DIR_ENTRIES:
                    raise ValueError(
                        f"{label} {_safe_name(str(path))} exceeds "
                        f"{_MAX_DIR_ENTRIES} entries"
                    )
    except OSError as exc:
        raise ValueError(
            f"Cannot scan {label} {_safe_name(str(path))}: "
            f"{exc.strerror or _type_name(exc)}"
        ) from None
    return sorted(entries, key=lambda item: item.name)


def _time_directories(path: Path) -> list[tuple[float, Path]]:
    times: list[tuple[float, Path]] = []
    for child in _scan_entries(path, "OpenFOAM case directory"):
        if not _probe(child, "is_dir"):
            continue
        if len(child.name) > _MAX_TOKEN_CHARS or not _TIME_RE.match(child.name):
            continue
        value = float(child.name)
        if math.isfinite(value):
            times.append((value, child))
    return sorted(times, key=lambda item: (item[0], item[1].name))


def _case_path(case_path: str | Path) -> Path:
    """Resolve a case path argument exactly once, fail closed.

    Exact text only: a ``str`` subclass can hook the operations
    ``Path`` performs on it, a hostile ``__fspath__`` must surface as
    a clean ``TypeError``, and ``Path("")`` used to mean the current
    directory while ``""`` was rejected. ``~`` expansion is preserved
    and re-checked, as is the resolved path that gets stored.
    """
    if type(case_path) is str:
        raw = case_path
    elif isinstance(case_path, os.PathLike):
        try:
            raw = os.fspath(case_path)
        except Exception:  # noqa: BLE001 - hostile hook, fail closed
            raise TypeError(
                f"case_path must be a string or path, got {_type_name(case_path)}"
            ) from None
        if type(raw) is not str:
            raise TypeError("case_path must be a text path, not bytes")
    else:
        raise TypeError(
            f"case_path must be a string or path, got {_type_name(case_path)}"
        )
    if not raw.strip():
        raise ValueError("case_path must not be empty")
    if len(raw) > _MAX_PATH_CHARS:
        raise ValueError(f"case_path exceeds {_MAX_PATH_CHARS} characters")
    if not _is_clean_text(raw, _MAX_PATH_CHARS):
        raise ValueError("case_path contains control or format characters")
    try:
        expanded = str(Path(raw).expanduser())
        resolved = Path(expanded).resolve()
    except (OSError, RuntimeError):
        raise ValueError("case_path cannot be resolved") from None
    if len(expanded) > _MAX_PATH_CHARS or not _is_clean_text(expanded, _MAX_PATH_CHARS):
        raise ValueError("case_path is not representable")
    if not _is_clean_text(str(resolved), _MAX_PATH_CHARS):
        raise ValueError("case_path is not representable")
    if not _probe(resolved, "is_dir"):
        raise NotADirectoryError(
            f"OpenFOAM case directory does not exist: {_safe_name(str(resolved))}"
        )
    return resolved


def _select_time(path: Path, time: str | float) -> tuple[float, Path]:
    """Resolve ``time`` to one time directory, rejecting ambiguous matches.

    Two directories naming the same time (``1`` and ``1.0``) used to be
    picked between by filesystem iteration order.
    """
    if type(time) is str and time == "latest":
        directories = _time_directories(path)
        if not directories:
            raise ValueError(
                f"No numeric OpenFOAM time directories found in {_safe_name(str(path))}"
            )
        time_value = directories[-1][0]
    else:
        if type(time) is str:
            if len(time) > _MAX_TOKEN_CHARS or not _TIME_RE.match(time):
                raise ValueError("Invalid OpenFOAM time")
            time_value = float(time)
        elif type(time) in (int, float) or isinstance(time, (np.integer, np.floating)):
            if isinstance(time, (bool, np.bool_)):
                raise TypeError("time must be 'latest', a number or a numeric string")
            try:
                time_value = float(time)
            except (OverflowError, ValueError):
                raise ValueError("Invalid OpenFOAM time") from None
        else:
            raise TypeError(
                f"time must be 'latest', a number or a numeric string, "
                f"got {_type_name(time)}"
            )
        if not math.isfinite(time_value):
            raise ValueError("Invalid OpenFOAM time")
        directories = _time_directories(path)
    matches = [item for item in directories if item[0] == time_value]
    if not matches:
        raise FileNotFoundError(
            f"OpenFOAM time directory {time_value:g} not found in "
            f"{_safe_name(str(path))}"
        )
    if len(matches) > 1:
        names = ", ".join(_safe_name(item[1].name) for item in matches[:5])
        raise ValueError(
            f"Ambiguous OpenFOAM time {time_value:g}: {len(matches)} directories "
            f"({names}) name the same time"
        )
    return matches[0]


def _validated_cell_count(cell_count: int | None) -> int | None:
    if cell_count is None:
        return None
    if type(cell_count) is not int and not isinstance(cell_count, np.integer):
        raise TypeError(
            f"cell_count must be an integer or None, got {_type_name(cell_count)}"
        )
    if isinstance(cell_count, (bool, np.bool_)):
        raise TypeError("cell_count must be an integer or None, got bool")
    value = int(cell_count)
    if value < 0:
        raise ValueError("cell_count must not be negative")
    if value > _MAX_FIELD_ELEMENTS:
        # Expanding a uniform field to an unbounded count used to die
        # in a bare MemoryError inside broadcast_to.
        raise ValueError(f"cell_count exceeds {_MAX_FIELD_ELEMENTS}")
    return value


def _numeric_array(parsed: Any, path: Path) -> np.ndarray:
    """Convert parsed field values, rejecting non-numeric or ragged data."""
    count = 0
    stack = [parsed]
    while stack:
        value = stack.pop()
        if isinstance(value, list):
            stack.extend(value)
        elif isinstance(value, bool) or not isinstance(value, (int, float)):
            raise ValueError(  # noqa: TRY004 - malformed files are ValueError here
                f"Non-numeric internalField value in {_safe_name(str(path))}"
            )
        elif isinstance(value, int) and abs(value) > 2**53:
            # float64 cannot represent it exactly; converting would silently
            # round the field value (and huge integers overflow outright).
            raise ValueError(
                f"internalField value in {_safe_name(str(path))} is too large "
                "to represent exactly"
            )
        elif not math.isfinite(value):
            raise ValueError(
                f"Non-finite internalField value in {_safe_name(str(path))}"
            )
        else:
            count += 1
            if count > _MAX_FIELD_ELEMENTS:
                raise ValueError(
                    f"internalField in {_safe_name(str(path))} exceeds "
                    f"{_MAX_FIELD_ELEMENTS} elements"
                )
    try:
        return np.asarray(parsed, dtype=np.float64)
    except (ValueError, OverflowError) as exc:
        raise ValueError(
            f"Malformed internalField values in {_safe_name(str(path))}: "
            f"{_bounded_error(exc)}"
        ) from None


def _copy_value(value: Any) -> Any:
    if type(value) is dict:
        return {key: _copy_value(item) for key, item in value.items()}
    if type(value) is list:
        return [_copy_value(item) for item in value]
    return value


def _internal_field_tokens(body: list[str], path: Path) -> list[str]:
    """Raw value tokens of the top-level ``internalField`` entry.

    Only an entry key counts: an ``internalField`` mentioned as another
    entry's value (``note internalField uniform 9;``) or inside a list
    used to be read as the field values.
    """
    internal_tokens: list[str] | None = None
    brace_depth = 0
    paren_depth = 0
    expect_key = True
    index = 0
    while index < len(body):
        token = body[index]
        if brace_depth == 0 and paren_depth == 0 and expect_key:
            if token == ";":
                index += 1
                continue
            if token == "internalField":
                if internal_tokens is not None:
                    raise ValueError(
                        f"Duplicate internalField in {_safe_name(str(path))}"
                    )
                end = index + 1
                depth = 0
                while end < len(body):
                    if body[end] in {"(", "["}:
                        depth += 1
                    elif body[end] in {")", "]"}:
                        depth -= 1
                    elif body[end] == ";" and depth == 0:
                        break
                    end += 1
                internal_tokens = body[index + 1 : end]
                index = end
                expect_key = True
                continue
            expect_key = False
        if token == "{":
            brace_depth += 1
        elif token == "}":
            brace_depth -= 1
            if brace_depth == 0:
                expect_key = True
        elif token in {"(", "["}:
            paren_depth += 1
        elif token in {")", "]"}:
            paren_depth -= 1
        elif token == ";" and brace_depth == 0 and paren_depth == 0:
            expect_key = True
        index += 1
    if internal_tokens is None:
        raise ValueError(f"Missing internalField in {_safe_name(str(path))}")
    return internal_tokens


def _read_field_file(path: Path, *, cell_count: int | None = None) -> dict[str, Any]:
    if (
        not _is_clean_text(path.name)
        or not path.name.strip()
        or "/" in path.name
        or "\\" in path.name
    ):
        raise ValueError(
            f"OpenFOAM field name is not bounded clean text: {_safe_name(path.name)}"
        )
    text = _read_bounded_text(path, _MAX_FIELD_FILE_BYTES, "OpenFOAM field file")
    tokens = _tokens(text, _MAX_FIELD_TOKENS)
    if not tokens or tokens[0] != "FoamFile":
        raise ValueError(f"Missing FoamFile header in {_safe_name(str(path))}")
    foam_header, body = _foamfile_split(tokens, path)
    source_class = foam_header.get("class")
    if not isinstance(source_class, str) or not re.fullmatch(
        r"[A-Za-z][A-Za-z0-9_]*", source_class
    ):
        raise ValueError(
            f"Missing or malformed FoamFile class in {_safe_name(str(path))}"
        )
    header_format = foam_header.get("format")
    if header_format is not None and header_format != "ascii":
        # Also catches a quoted format ("binary") the token scan misses.
        raise ValueError(
            f"Unsupported FoamFile format in {_safe_name(str(path))}; "
            "only ascii is supported by the native Python reader"
        )
    entries, _ = _parse_dictionary_tokens(
        body, skip_value_keys=frozenset({"internalField"})
    )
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
        raise ValueError(f"Malformed dimensions in {_safe_name(str(path))}")

    internal_tokens = _internal_field_tokens(body, path)

    uniform = bool(internal_tokens and internal_tokens[0] == "uniform")
    if uniform:
        values_tokens = internal_tokens[1:]
        if values_tokens and values_tokens[0] == "(":
            parsed_values, next_index = _parse_group(
                values_tokens, 0, max_items=_MAX_FIELD_ELEMENTS
            )
            if next_index != len(values_tokens) or not parsed_values:
                raise ValueError(
                    f"Malformed uniform internalField in {_safe_name(str(path))}"
                )
            raw = _numeric_array(parsed_values, path)
        elif len(values_tokens) == 1:
            raw = _numeric_array(_atom(values_tokens[0]), path)
        else:
            raise ValueError(
                f"Malformed uniform internalField in {_safe_name(str(path))}"
            )
        if cell_count is not None:
            if raw.size and cell_count > _MAX_FIELD_ELEMENTS // raw.size:
                raise ValueError(
                    f"Uniform internalField expansion in {_safe_name(str(path))} "
                    f"exceeds {_MAX_FIELD_ELEMENTS} elements"
                )
            raw = np.broadcast_to(raw, (cell_count,) + raw.shape).copy()
    elif internal_tokens and internal_tokens[0] == "nonuniform":
        # nonuniform List<type> <count> ( ... ), with nothing before the
        # declared count or after the closing parenthesis, and the count
        # must match the number of entries actually present.
        rest = internal_tokens[1:]
        if rest and re.fullmatch(r"List<[^<>]+>", rest[0]):
            rest = rest[1:]
        if len(rest) < 2 or rest[1] != "(":
            raise ValueError(
                f"Unsupported internalField encoding in {_safe_name(str(path))}"
            )
        declared = _atom(rest[0])
        if (
            isinstance(declared, bool)
            or not isinstance(declared, int)
            or declared < 0
            or declared > _MAX_FIELD_ELEMENTS
        ):
            raise ValueError(f"Malformed nonuniform count in {_safe_name(str(path))}")
        parsed_values, next_index = _parse_group(rest, 1, max_items=_MAX_FIELD_ELEMENTS)
        if next_index != len(rest):
            raise ValueError(
                f"Malformed nonuniform internalField in {_safe_name(str(path))}"
            )
        if len(parsed_values) != declared:
            raise ValueError(
                f"nonuniform internalField in {_safe_name(str(path))} declares "
                f"{declared} values but contains {len(parsed_values)}"
            )
        raw = _numeric_array(parsed_values, path)
    else:
        raise ValueError(
            f"Unsupported internalField encoding in {_safe_name(str(path))}"
        )

    if (
        cell_count is not None
        and source_class.startswith("vol")
        and (raw.ndim == 0 or raw.shape[0] != cell_count)
    ):
        actual_count = 1 if raw.ndim == 0 else raw.shape[0]
        raise ValueError(
            f"Volume field {_safe_name(path.name)} has {actual_count} values, "
            f"but the mesh has {cell_count} cells"
        )

    boundary: dict[str, Any] = {}
    boundary_fields = entries.get("boundaryField", {})
    if not isinstance(boundary_fields, dict):
        # Silently treating this as "no boundary conditions" loses every
        # patch in the file.
        raise ValueError(  # noqa: TRY004
            f"Malformed boundaryField in {_safe_name(str(path))}"
        )
    for patch, condition in boundary_fields.items():
        if not isinstance(condition, dict):
            raise ValueError(  # noqa: TRY004
                f"Malformed boundary condition for patch {_safe_name(patch)[:200]!r} "
                f"in {_safe_name(str(path))}"
            )
        condition_type = condition.get("type")
        if condition_type is not None and (
            not _is_clean_text(condition_type) or not condition_type.strip()
        ):
            raise ValueError(
                f"Malformed boundary type for patch {_safe_name(patch)[:200]!r} "
                f"in {_safe_name(str(path))}"
            )
        boundary[patch] = _copy_value(condition)

    return {
        "name": path.name,
        "class": source_class,
        "time": 0.0,
        "dimensions": dimensions,
        "internal": raw,
        "boundary": boundary,
        "uniform": uniform,
    }


def _dictionary_paths(path: Path) -> tuple[str, ...]:
    """Dictionary files under system/ and constant/, scan capped."""
    found: list[str] = []
    visited = 0
    for folder in ("system", "constant"):
        root = path / folder
        if not _present(root):
            continue
        if not _probe(root, "is_dir"):
            raise ValueError(
                f"OpenFOAM {folder} is not a directory: {_safe_name(str(root))}"
            )
        stack = [root]
        while stack:
            directory = stack.pop()
            for entry in _scan_entries(directory, "OpenFOAM dictionary directory"):
                visited += 1
                if visited > _MAX_DIR_ENTRIES:
                    raise ValueError(
                        f"OpenFOAM dictionary scan exceeds {_MAX_DIR_ENTRIES} entries"
                    )
                if _probe(entry, "is_dir") and not _probe(entry, "is_symlink"):
                    stack.append(entry)
                elif _probe(entry, "is_file") and not entry.name.startswith("."):
                    relative = str(entry.relative_to(path))
                    if not _is_clean_text(relative) or not relative.strip():
                        raise ValueError(
                            "OpenFOAM dictionary path is not bounded clean text: "
                            f"{_safe_name(relative)}"
                        )
                    found.append(relative)
    return tuple(sorted(found))


def inspect_openfoam_case(case_path: str | Path) -> OpenFOAMCaseSummary:
    """Inspect dictionaries, numeric time directories, and field metadata."""
    path = _case_path(case_path)

    control_path = path / "system" / "controlDict"
    application = None
    if _present(control_path):
        # Present but non-regular/malformed is an error, as a malformed
        # controlDict already was; only an absent one means no application.
        raw_application = _read_dictionary_file(control_path).get("application")
        if raw_application is not None:
            if (
                not _is_clean_text(raw_application)
                or not raw_application.strip()
                or any(char.isspace() for char in raw_application)
            ):
                raise ValueError(
                    f"Malformed application in {_safe_name(str(control_path))}"
                )
            application = raw_application

    dictionary_paths = _dictionary_paths(path)

    time_summaries = []
    for value, directory in _time_directories(path):
        summaries = []
        for file_path in _scan_entries(directory, "OpenFOAM time directory"):
            if not _probe(file_path, "is_file") or file_path.name.startswith("."):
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
        dictionaries=dictionary_paths,
    )


def read_openfoam_field(
    case_path: str | Path, time: str | float, field_name: str
) -> dict[str, Any]:
    """Read a single field's internal and boundary values from an ASCII case."""
    path = _case_path(case_path)
    if (
        not _is_clean_text(field_name)
        or not field_name.strip()
        or field_name in {".", ".."}
        or "/" in field_name
        or "\\" in field_name
    ):
        # A name with a separator used to escape the selected time
        # directory (e.g. "../1/p" read another time's field while
        # reporting the requested time).
        raise ValueError("Invalid OpenFOAM field name")
    time_value, directory = _select_time(path, time)
    field_path = directory / field_name
    if not _present(field_path):
        raise FileNotFoundError(
            f"OpenFOAM field file not found: {_safe_name(str(field_path))}"
        )
    # Present but non-regular (FIFO, broken symlink) is a clean error
    # from the bounded read, never a blocking open or a silent miss.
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
    for field_path in _scan_entries(directory, "OpenFOAM time directory"):
        if field_path.name.startswith("."):
            continue
        if _probe(field_path, "is_dir"):
            # Sub-directories (0/uniform/, ...) are not fields.
            continue
        if not _probe(field_path, "is_file"):
            # A present FIFO/broken symlink used to be silently dropped
            # while a malformed regular field raised.
            raise ValueError(
                f"Cannot decode field {_safe_name(field_path.name)} at time "
                f"{_safe_name(directory.name)}: not a regular file"
            )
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
                f"Cannot decode field {_safe_name(field_path.name)} at time "
                f"{_safe_name(directory.name)}: {_bounded_error(exc)}"
            ) from None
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
        if _present(file_path):
            try:
                dictionaries[relative] = _read_dictionary_file(file_path)
            except (OSError, ValueError, TypeError, UnicodeError) as exc:
                raise ValueError(
                    f"Cannot parse OpenFOAM dictionary {relative}: "
                    f"{_bounded_error(exc)}"
                ) from None
    return dictionaries
