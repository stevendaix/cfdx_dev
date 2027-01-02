"""Reject deferred CFDX harness registrations without a run_all() call.

This narrow static guard recognizes two-argument run_case registrations from
common/test_harness.h: a literal or computed name plus a lambda or a plain
callable name. Local numerical helpers named run_case (other arities),
comments, string literals, macro definitions, and literal-disabled (#if 0)
blocks are not test registrations or executions. It complements execution; it
does not prove that an arbitrary call is reachable or that an oracle is sound.

The guard fails closed: a scan that finds no registration, a malformed
source, or an unreadable/aliased input file is an error (exit 2), never a
vacuous pass.
"""

from __future__ import annotations

import argparse
import os
import re
import stat
import sys
from pathlib import Path

MAX_SOURCE_BYTES = 4 * 1024 * 1024
MAX_SOURCE_FILES = 10_000
MAX_TOTAL_BYTES = 64 * 1024 * 1024
MAX_DEPTH = 32
HARNESS_INCLUDE = "common/test_harness.h"
# Keywords that may directly precede a genuine run_all() call expression.
_CALL_PREFIX_KEYWORDS = frozenset(
    {"return", "if", "while", "for", "switch", "case", "sizeof", "throw"}
)
_IDENTIFIER = re.compile(r"(?:[A-Za-z_]|[^\x00-\x7f])\w*")
_NUMBER = re.compile(r"[0-9][0-9A-Za-z_.']*(?:[eEpP][+-][0-9A-Za-z_.']*)?")
_RAW_DELIMITER = re.compile(r"[^ \t()\\\"]{0,16}")


class GuardError(ValueError):
    """A source or scan problem that must not pass silently."""


def _splice_lines(source: str) -> str:
    # Translation phase 2: a backslash immediately before a newline splices
    # the lines, including inside // comments.
    return source.replace("\\\r\n", "").replace("\\\n", "").replace("\\\r", "")


def _tokens(source: str) -> list[tuple[str, str, int]]:
    """Tokenize C++ source as (kind, value, line); reject unterminated text."""
    source = _splice_lines(source)
    tokens: list[tuple[str, str, int]] = []
    i, line, size = 0, 1, len(source)
    while i < size:
        char = source[i]
        if char in " \t\r\f\v\ufeff":
            i += 1
        elif char == "\n":
            line += 1
            i += 1
        elif source.startswith("//", i):
            end = source.find("\n", i + 2)
            i = size if end < 0 else end
        elif source.startswith("/*", i):
            end = source.find("*/", i + 2)
            if end < 0:
                raise GuardError(f"line {line}: unterminated block comment")
            line += source.count("\n", i, end + 2)
            i = end + 2
        elif source.startswith('R"', i):
            opening = source.find("(", i + 2, i + 19)
            delimiter = source[i + 2 : opening] if opening >= 0 else ""
            if opening < 0 or _RAW_DELIMITER.fullmatch(delimiter) is None:
                raise GuardError(f"line {line}: invalid raw string literal")
            closing = ")" + delimiter + '"'
            end = source.find(closing, opening + 1)
            if end < 0:
                raise GuardError(f"line {line}: unterminated raw string literal")
            end += len(closing)
            tokens.append(("string", source[i:end], line))
            line += source.count("\n", i, end)
            i = end
        elif char in "\"'":
            kind = "string" if char == '"' else "char"
            start, start_line = i, line
            i += 1
            while i < size and source[i] != char and source[i] != "\n":
                i += 2 if source[i] == "\\" else 1
            if i >= size or source[i] != char:
                raise GuardError(f"line {start_line}: unterminated {kind} literal")
            i += 1
            tokens.append((kind, source[start:i], start_line))
        elif char.isdigit():
            match = _NUMBER.match(source, i)
            assert match is not None
            tokens.append(("number", match.group(0), line))
            i = match.end()
        elif char.isalpha() or char == "_":
            match = _IDENTIFIER.match(source, i)
            if match is None:
                raise GuardError(f"line {line}: invalid identifier")
            tokens.append(("identifier", match.group(0), line))
            i = match.end()
        else:
            tokens.append(("punctuation", char, line))
            i += 1
    return tokens


def cpp_tokens(source: str) -> list[tuple[str, str]]:
    return [(kind, value) for kind, value, _line in _tokens(source)]


def _active_code(tokens: list[tuple[str, str, int]]) -> tuple[list, bool]:
    """Drop preprocessor directives and literal-disabled blocks.

    Returns the remaining tokens and whether the harness header is included
    (quoted or angle form) outside a literal-disabled block. Conditional
    expressions other than a bare 0/1 keep both branches: this guard cannot
    evaluate them, and registrations there still need an execution.
    """
    code: list[tuple[str, str, int]] = []
    uses_harness = False
    # Frames: [parent_active, branch_active (None = unknown), taken, seen_else]
    stack: list[list] = []

    def active() -> bool:
        return all(frame[1] is not False for frame in stack)

    def literal_branch(directive: list[str]) -> bool | None:
        rest = directive[2:]
        if len(rest) != 1:
            return None
        return {"0": False, "1": True}.get(rest[0])

    index = 0
    while index < len(tokens):
        _kind, value, line = tokens[index]
        at_line_start = index == 0 or tokens[index - 1][2] != line
        if not (value == "#" and at_line_start):
            if active():
                code.append(tokens[index])
            index += 1
            continue
        end = index
        while end < len(tokens) and tokens[end][2] == line:
            end += 1
        directive = [token[1] for token in tokens[index:end]]
        name = directive[1] if len(directive) > 1 else ""
        if name in ("if", "ifdef", "ifndef"):
            branch = literal_branch(directive) if name == "if" else None
            parent = active()
            if not parent:
                branch = False
            stack.append([parent, branch, branch is True, False])
        elif name in ("elif", "else"):
            if not stack or stack[-1][3]:
                raise GuardError(f"line {line}: #{name} without matching #if")
            frame = stack[-1]
            if not frame[0] or frame[2]:
                frame[1] = False
            elif name == "else":
                frame[1] = True if frame[1] is False else None
            elif frame[1] is False:
                frame[1] = literal_branch(directive)
                frame[2] = frame[1] is True
            # Unknown previous branch: keep this branch too.
            if name == "else":
                frame[3] = True
        elif name == "endif":
            if not stack:
                raise GuardError(f"line {line}: #endif without matching #if")
            stack.pop()
        elif name == "include" and active():
            values = [token[1] for token in tokens[index + 2 : end]]
            if values == [f'"{HARNESS_INCLUDE}"'] or values == [
                "<",
                "common",
                "/",
                "test_harness",
                ".",
                "h",
                ">",
            ]:
                uses_harness = True
        index = end
    if stack:
        raise GuardError("unterminated conditional directive (#if without #endif)")
    return code, uses_harness


def _call_arguments(
    code: list[tuple[str, str, int]], opening: int
) -> list[list[tuple[str, str, int]]] | None:
    """Split a parenthesized argument list; None if it never closes."""
    arguments: list[list[tuple[str, str, int]]] = [[]]
    depth = 0
    for token in code[opening:]:
        value = token[1]
        if value in "([{":
            depth += 1
            if depth > 1:
                arguments[-1].append(token)
        elif value in ")]}":
            depth -= 1
            if depth == 0:
                return arguments
            arguments[-1].append(token)
        elif value == "," and depth == 1:
            arguments.append([])
        else:
            arguments[-1].append(token)
    return None


def _is_name_argument(argument: list[tuple[str, str, int]]) -> bool:
    if not argument:
        return False
    kind, value, _line = argument[0]
    if kind == "string":
        return True
    # A variable or std::string(...) name, but not a parameter declaration
    # such as `const std::string& name`.
    return kind == "identifier" and value != "const"


def _is_callable_argument(argument: list[tuple[str, str, int]]) -> bool:
    if not argument:
        return False
    values = [token[1] for token in argument]
    if values[0] == "[":
        return True
    if values[0] == "&":
        values = values[1:]
    # A plain or qualified callable name: ident (:: ident)*
    if not values or len(values) % 2 == 0:
        return False
    return all(
        token[0] == "identifier" if position % 2 == 0 else token[1] == "::"
        for position, token in enumerate(argument[len(argument) - len(values) :])
    )


def _is_member_access(code: list[tuple[str, str, int]], index: int) -> bool:
    if index == 0:
        return False
    if code[index - 1][1] == ".":
        return True
    return index >= 2 and [token[1] for token in code[index - 2 : index]] == [
        "-",
        ">",
    ]


def inspect_source(source: str) -> tuple[int, bool]:
    code, uses_harness = _active_code(_tokens(source))
    if not uses_harness:
        return 0, False
    registrations = 0
    executes = False
    for index, (kind, value, line) in enumerate(code):
        if kind != "identifier" or _is_member_access(code, index):
            continue
        following = [token[1] for token in code[index + 1 : index + 3]]
        if value == "run_case" and following[:1] == ["("]:
            arguments = _call_arguments(code, index + 1)
            if arguments is None:
                raise GuardError(f"line {line}: unterminated run_case call")
            if (
                len(arguments) == 2
                and _is_name_argument(arguments[0])
                and _is_callable_argument(arguments[1])
            ):
                registrations += 1
        elif value == "run_all" and following == ["(", ")"]:
            previous = code[index - 1] if index else None
            declared = (
                previous is not None
                and previous[0] == "identifier"
                and previous[1] not in _CALL_PREFIX_KEYWORDS
            )
            if not declared:
                executes = True
    return registrations, registrations > 0 and not executes


def self_test() -> None:
    prefix = '#include "common/test_harness.h"\n'
    registration = 'int main() { run_case("example", [] { fail(); }); return 0; }'
    cases = [
        (prefix + registration, (1, True)),
        (prefix + registration.replace("return 0", "return run_all()"), (1, False)),
        (prefix + '// run_case("ignored", [] {});\n', (0, False)),
        (
            prefix + 'const char *x = R"tag(run_case("ignored", [] {});)tag";',
            (0, False),
        ),
        (
            prefix
            + "double run_case(int n) { return n; } int main() { run_case(16); }",
            (0, False),
        ),
        (
            prefix + registration + '// run_all()\nconst char *x="run_all()";',
            (1, True),
        ),
        (
            prefix + 'void check() {}\nint main() { run_case("example", check); }',
            (1, True),
        ),
        (
            prefix + 'int main() { run_case("phase_" + suffix, [suffix] {}); }',
            (1, True),
        ),
        (
            prefix
            + 'int main() { run_case("bench", 1, 2); '
            + registration.split("{ ", 1)[1],
            (1, True),
        ),
        ("#include <common/test_harness.h>\n" + registration, (1, True)),
        (prefix + "#define RUN_EVERYTHING run_all()\n" + registration, (1, True)),
        (
            prefix
            + registration
            + "\n#if 0\nint unused() { return run_all(); }\n#endif\n",
            (1, True),
        ),
        (prefix + "int run_all();\n" + registration, (1, True)),
        (
            prefix
            + 'int main() { run_case("example", [] {}); return other.run_all(); }',
            (1, True),
        ),
        (
            prefix + "int main() { int n = 1'000; " + registration.split("{ ", 1)[1],
            (1, True),
        ),
    ]
    for source, expected in cases:
        actual = inspect_source(source)
        if actual != expected:
            raise GuardError(
                f"self-test failed: expected {expected}, got {actual} for {source!r}"
            )
    print(f"Harness guard self-tests: {len(cases)} passed")


def _read_source(path: Path, seen_inodes: set[tuple[int, int]]) -> str:
    try:
        descriptor = os.open(path, os.O_RDONLY | os.O_NOFOLLOW | os.O_NONBLOCK)
    except OSError as error:
        raise GuardError(f"{path}: cannot open ({error.strerror or error})") from error
    try:
        info = os.fstat(descriptor)
        if not stat.S_ISREG(info.st_mode):
            raise GuardError(f"{path}: not a regular file")
        if info.st_size > MAX_SOURCE_BYTES:
            raise GuardError(f"{path}: exceeds {MAX_SOURCE_BYTES} bytes")
        identity = (info.st_dev, info.st_ino)
        if identity in seen_inodes:
            raise GuardError(f"{path}: duplicate of an already scanned file")
        seen_inodes.add(identity)
        chunks = []
        remaining = MAX_SOURCE_BYTES + 1
        while remaining > 0:
            chunk = os.read(descriptor, min(remaining, 65536))
            if not chunk:
                break
            chunks.append(chunk)
            remaining -= len(chunk)
        data = b"".join(chunks)
    finally:
        os.close(descriptor)
    if len(data) > MAX_SOURCE_BYTES:
        raise GuardError(f"{path}: exceeds {MAX_SOURCE_BYTES} bytes")
    if b"\x00" in data:
        raise GuardError(f"{path}: contains a NUL byte")
    try:
        return data.decode("utf-8-sig")
    except UnicodeDecodeError as error:
        raise GuardError(f"{path}: not valid UTF-8 ({error})") from error


def _collect_sources(tests_dir: Path) -> list[Path]:
    sources: list[Path] = []

    def visit(directory: Path, depth: int) -> None:
        if depth > MAX_DEPTH:
            raise GuardError(f"{directory}: directory nesting too deep")
        try:
            with os.scandir(directory) as entries:
                ordered = sorted(entries, key=lambda entry: entry.name)
        except OSError as error:
            raise GuardError(
                f"{directory}: cannot list ({error.strerror or error})"
            ) from error
        for entry in ordered:
            path = Path(entry.path)
            if entry.is_symlink():
                if entry.name.endswith(".cpp") or entry.is_dir(follow_symlinks=True):
                    raise GuardError(f"{path}: symbolic links are not scanned")
                continue
            if entry.is_dir(follow_symlinks=False):
                if entry.name.endswith(".cpp"):
                    raise GuardError(f"{path}: directory named like a source file")
                visit(path, depth + 1)
            elif entry.name.endswith(".cpp"):
                sources.append(path)
                if len(sources) > MAX_SOURCE_FILES:
                    raise GuardError(f"more than {MAX_SOURCE_FILES} source files")

    visit(tests_dir, 0)
    return sorted(sources)


class _OnceAction(argparse.Action):
    def __call__(self, parser, namespace, values, option_string=None):
        if getattr(namespace, self.dest) is not None:
            raise argparse.ArgumentError(
                self, f"argument {option_string}: not allowed more than once"
            )
        if self.nargs == 0:
            setattr(namespace, self.dest, True)
        else:
            setattr(namespace, self.dest, values)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    parser.add_argument("--root", action=_OnceAction, type=Path, default=None)
    parser.add_argument("--self-test", action=_OnceAction, nargs=0, default=None)
    args = parser.parse_args(argv)
    root = args.root if args.root is not None else Path(__file__).resolve().parents[1]
    try:
        if args.self_test:
            self_test()
        if not root.is_dir():
            raise GuardError(f"{root}: not a directory")
        tests_dir = root / "tests"
        if tests_dir.is_symlink() or not tests_dir.is_dir():
            raise GuardError(f"{tests_dir}: not a directory")
        sources = _collect_sources(tests_dir)
        if not sources:
            raise GuardError(f"{tests_dir}: no .cpp source files found")
        files, cases, missing = 0, 0, []
        seen_inodes: set[tuple[int, int]] = set()
        total_bytes = 0
        for path in sources:
            source = _read_source(path, seen_inodes)
            total_bytes += len(source.encode("utf-8"))
            if total_bytes > MAX_TOTAL_BYTES:
                raise GuardError(f"scanned sources exceed {MAX_TOTAL_BYTES} bytes")
            try:
                count, absent = inspect_source(source)
            except GuardError as error:
                raise GuardError(f"{path.relative_to(root)}: {error}") from error
            if count:
                files += 1
                cases += count
            if absent:
                missing.append((path.relative_to(root), count))
        if cases == 0:
            raise GuardError(
                f"{tests_dir}: no harness registrations found; refusing to pass"
            )
    except GuardError as error:
        print(f"error: {error}", file=sys.stderr)
        return 2
    for path, count in missing:
        print(f"FAIL: {path}: {count} deferred case(s) but no run_all() call")
    print(
        f"Harness execution guard: {files} files, {cases} registered cases, "
        f"{len(missing)} missing executions"
    )
    return 1 if missing else 0


if __name__ == "__main__":
    raise SystemExit(main())
