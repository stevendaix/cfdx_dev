"""Reject explicit proof placeholders and local axioms in CFDX Lean sources.

The guard scans the root module ``formal/lean/CFDX.lean`` and every
``.lean`` file under ``formal/lean/CFDX/``.  Comments and string literals
are masked before scanning, so mentioning a forbidden word in prose or in
a string is not a violation, while code inside string interpolation is
still scanned.  This is a narrow policy check, not a complete Lean audit:
it rejects the ``sorry``/``admit`` placeholders, direct use of the
``sorryAx`` axiom they elaborate to, and any ``axiom`` declaration token
in code, however it is preceded (attributes, modifiers, ``set_option``).
"""

from __future__ import annotations

import argparse
import os
import re
import stat
import sys
from collections.abc import Sequence
from pathlib import Path

LEAN_ROOT = Path(__file__).resolve().parents[1] / "formal" / "lean"
SOURCE_ROOT = LEAN_ROOT / "CFDX"
ROOT_MODULE = LEAN_ROOT / "CFDX.lean"

MAX_FILE_BYTES = 4 * 1024 * 1024
MAX_FILES = 10_000
MAX_TOTAL_BYTES = 64 * 1024 * 1024
MAX_DEPTH = 64

# Lean identifiers may contain primes, so `admit'` is a different name.
FORBIDDEN = {
    "sorry": re.compile(r"(?<![\w'])sorry(?![\w'])"),
    "sorryAx": re.compile(r"(?<![\w'])sorryAx(?![\w'])"),
    "admit": re.compile(r"(?<![\w'])admit(?![\w'])"),
    "axiom declaration": re.compile(r"(?<![\w'])axiom(?![\w'])"),
}

_INTERPOLATED_PREFIX = re.compile(r"[^\W\d][\w']*!\"")
_RAW_PREFIX = re.compile(r"r(#*)\"")
_CHAR_LITERAL = re.compile(r"'(?:\\(?:u\{[0-9a-fA-F]+\}|.)|[^'\\\n])'", re.DOTALL)


class GuardError(Exception):
    """A source tree problem that must fail the check closed."""


def _mask(chars: list[str], start: int, end: int) -> None:
    for index in range(start, end):
        if chars[index] not in "\n\r":
            chars[index] = " "


def _is_ident_char(char: str) -> bool:
    return char == "_" or char == "'" or char.isalnum()


def _is_ident_start(char: str) -> bool:
    return char == "_" or char.isalpha()


def _mask_non_code(source: str) -> str:
    """Blank out comments and string text, preserving offsets and lines.

    Code inside interpolated strings (``s!"... {code} ..."``) stays
    visible.  Raises ValueError on an unterminated comment or string.
    """
    chars = list(source)
    length = len(source)
    # Stack frames: ["code", brace_depth, in_interpolation] or
    # ["string", raw_hash_count_or_None, interpolated].
    stack: list[list[object]] = [["code", 0, False]]
    index = 0
    while index < length:
        frame = stack[-1]
        char = source[index]
        if frame[0] == "string":
            raw_hashes = frame[1]
            if raw_hashes is not None:
                terminator = '"' + "#" * int(raw_hashes)  # type: ignore[arg-type]
                if source.startswith(terminator, index):
                    _mask(chars, index, index + len(terminator))
                    stack.pop()
                    index += len(terminator)
                else:
                    _mask(chars, index, index + 1)
                    index += 1
                continue
            if char == "\\":
                _mask(chars, index, min(index + 2, length))
                index += 2
            elif char == '"':
                _mask(chars, index, index + 1)
                stack.pop()
                index += 1
            elif char == "{" and frame[2]:
                _mask(chars, index, index + 1)
                stack.append(["code", 0, True])
                index += 1
            else:
                _mask(chars, index, index + 1)
                index += 1
            continue

        # Code frame.
        if source.startswith("--", index):
            end = source.find("\n", index)
            if end == -1:
                end = length
            _mask(chars, index, end)
            index = end
        elif source.startswith("/-", index):
            depth = 1
            cursor = index + 2
            while cursor < length and depth:
                if source.startswith("/-", cursor):
                    depth += 1
                    cursor += 2
                elif source.startswith("-/", cursor):
                    depth -= 1
                    cursor += 2
                else:
                    cursor += 1
            if depth:
                raise ValueError("unterminated block comment")
            _mask(chars, index, cursor)
            index = cursor
        elif char == '"':
            _mask(chars, index, index + 1)
            stack.append(["string", None, False])
            index += 1
        elif char == "{" and frame[2]:
            frame[1] = int(frame[1]) + 1  # type: ignore[arg-type]
            index += 1
        elif char == "}" and frame[2]:
            if int(frame[1]) == 0:  # type: ignore[arg-type]
                _mask(chars, index, index + 1)
                stack.pop()
            else:
                frame[1] = int(frame[1]) - 1  # type: ignore[arg-type]
            index += 1
        elif char == "'" and (index == 0 or not _is_ident_char(source[index - 1])):
            match = _CHAR_LITERAL.match(source, index)
            if match:
                _mask(chars, index, match.end())
                index = match.end()
            else:
                index += 1
        elif _is_ident_start(char):
            interpolated = _INTERPOLATED_PREFIX.match(source, index)
            raw = _RAW_PREFIX.match(source, index) if char == "r" else None
            previous_ok = index == 0 or not (
                _is_ident_char(source[index - 1]) or source[index - 1] == "."
            )
            if interpolated and previous_ok:
                _mask(chars, index, interpolated.end())
                stack.append(["string", None, True])
                index = interpolated.end()
            elif raw and previous_ok:
                _mask(chars, index, raw.end())
                stack.append(["string", len(raw.group(1)), False])
                index = raw.end()
            else:
                index += 1
        else:
            index += 1

    if len(stack) != 1:
        raise ValueError("unterminated string literal")
    return "".join(chars)


def find_violations(source: str, display_path: str) -> list[str]:
    """Return policy violations found in one Lean source string."""
    code = _mask_non_code(source)
    found: list[tuple[int, str]] = []
    for label, pattern in FORBIDDEN.items():
        for match in pattern.finditer(code):
            found.append((match.start(), label))
    found.sort()
    return [
        f"{display_path}:{source.count(chr(10), 0, start) + 1}: {label}"
        for start, label in found
    ]


def _display(path: Path) -> str:
    return path.relative_to(LEAN_ROOT.parent.parent).as_posix()


def _read_source(path: Path) -> str:
    display = _display(path)
    try:
        info = path.lstat()
    except OSError as exc:
        raise GuardError(f"{display}: cannot stat source: {exc.strerror}") from exc
    if stat.S_ISLNK(info.st_mode):
        raise GuardError(f"{display}: symlink source refused")
    if not stat.S_ISREG(info.st_mode):
        raise GuardError(f"{display}: not a regular file")
    if info.st_size > MAX_FILE_BYTES:
        raise GuardError(f"{display}: source exceeds {MAX_FILE_BYTES} bytes")
    flags = os.O_RDONLY | getattr(os, "O_NOFOLLOW", 0)
    try:
        descriptor = os.open(path, flags)
    except OSError as exc:
        raise GuardError(f"{display}: cannot open source: {exc.strerror}") from exc
    try:
        opened = os.fstat(descriptor)
        if not stat.S_ISREG(opened.st_mode) or opened.st_size > MAX_FILE_BYTES:
            raise GuardError(f"{display}: source changed while opening")
        chunks: list[bytes] = []
        remaining = MAX_FILE_BYTES + 1
        while remaining > 0:
            chunk = os.read(descriptor, min(remaining, 1024 * 1024))
            if not chunk:
                break
            chunks.append(chunk)
            remaining -= len(chunk)
    finally:
        os.close(descriptor)
    data = b"".join(chunks)
    if len(data) > MAX_FILE_BYTES:
        raise GuardError(f"{display}: source exceeds {MAX_FILE_BYTES} bytes")
    if b"\x00" in data:
        raise GuardError(f"{display}: NUL byte in source")
    try:
        return data.decode("utf-8")
    except UnicodeDecodeError as exc:
        raise GuardError(f"{display}: source is not valid UTF-8") from exc


def _collect_sources() -> list[Path]:
    if not ROOT_MODULE.exists() and not ROOT_MODULE.is_symlink():
        raise GuardError(f"{_display(ROOT_MODULE)}: root module not found")
    try:
        root_info = SOURCE_ROOT.lstat()
    except OSError as exc:
        raise GuardError(
            f"{_display(SOURCE_ROOT)}: source directory not found"
        ) from exc
    if stat.S_ISLNK(root_info.st_mode) or not stat.S_ISDIR(root_info.st_mode):
        raise GuardError(f"{_display(SOURCE_ROOT)}: not a real directory")

    sources: list[Path] = [ROOT_MODULE]
    pending: list[tuple[Path, int]] = [(SOURCE_ROOT, 0)]
    while pending:
        directory, depth = pending.pop()
        if depth > MAX_DEPTH:
            raise GuardError(f"{_display(directory)}: directory nesting too deep")
        try:
            with os.scandir(directory) as entries:
                ordered = sorted(entries, key=lambda entry: entry.name)
        except OSError as exc:
            raise GuardError(
                f"{_display(directory)}: cannot list directory: {exc.strerror}"
            ) from exc
        for entry in ordered:
            path = Path(entry.path)
            if entry.is_symlink():
                raise GuardError(f"{_display(path)}: symlink refused")
            if entry.is_dir(follow_symlinks=False):
                if entry.name.endswith(".lean"):
                    raise GuardError(f"{_display(path)}: directory named *.lean")
                pending.append((path, depth + 1))
            elif entry.name.endswith(".lean"):
                sources.append(path)
                if len(sources) > MAX_FILES:
                    raise GuardError(f"more than {MAX_FILES} Lean sources")
    if len(sources) == 1:
        raise GuardError(f"{_display(SOURCE_ROOT)}: no Lean sources found")
    return sorted(sources)


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description=(
            "Reject sorry/admit/sorryAx placeholders and axiom declarations "
            "in the CFDX Lean sources (formal/lean/CFDX.lean and "
            "formal/lean/CFDX/**/*.lean)."
        ),
        allow_abbrev=False,
        add_help=False,
    )
    parser.add_argument(
        "-h", "--help", action="store_true", help="show this help message and exit"
    )
    args = parser.parse_args(argv)
    if args.help:
        parser.print_help()
        return 0

    violations: list[str] = []
    total_bytes = 0
    try:
        for path in _collect_sources():
            source = _read_source(path)
            total_bytes += len(source.encode("utf-8"))
            if total_bytes > MAX_TOTAL_BYTES:
                raise GuardError(f"Lean sources exceed {MAX_TOTAL_BYTES} bytes")
            try:
                violations.extend(find_violations(source, _display(path)))
            except ValueError as exc:
                raise GuardError(f"{_display(path)}: {exc}") from exc
    except GuardError as exc:
        print(f"Lean source placeholder check failed: {exc}", file=sys.stderr)
        return 1

    if violations:
        print("Forbidden unproved declarations/placeholders found:")
        print("\n".join(violations))
        return 1

    print("Lean source placeholder check passed.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
