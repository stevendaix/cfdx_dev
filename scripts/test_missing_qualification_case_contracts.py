"""Contract test for the non-VMFL qualification cases.

The test checks the qualification contracts from the repository root, not the
current CTest working directory. Each case contract must carry exactly one
non-empty ``Reference:``, ``Required evidence:`` and ``**Current status:**``
section, in that order, outside HTML comments and fenced code blocks.
"""

import os
import re
import stat
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
CASES = {
    "EXT-NACA0012": "docs/validation/EXT-NACA0012_QUALIFICATION_CASE.md",
    "INT-CHANNEL": "docs/validation/INT-CHANNEL_QUALIFICATION_CASE.md",
    "SEP-BFS": "docs/validation/SEP-BFS_QUALIFICATION_CASE.md",
    "TUR-FLATPLATE": "docs/validation/TUR-FLATPLATE_QUALIFICATION_CASE.md",
    "TUR-CHANNEL": "docs/validation/TUR-CHANNEL_QUALIFICATION_CASE.md",
    "TUR-NACA0012": "docs/validation/TUR-NACA0012_QUALIFICATION_CASE.md",
}
REQUIRED = ("Reference:", "Required evidence:", "**Current status:**")
MAX_CASE_BYTES = 1024 * 1024
USAGE = "usage: test_missing_qualification_case_contracts.py [--help]"


def _read_case(path: Path) -> str:
    """Read one case contract, bounded and without following symlinks."""
    flags = os.O_RDONLY | getattr(os, "O_NOFOLLOW", 0) | getattr(os, "O_NONBLOCK", 0)
    fd = os.open(path, flags)
    try:
        if not stat.S_ISREG(os.fstat(fd).st_mode):
            raise ValueError("not a regular file")
        chunks = []
        remaining = MAX_CASE_BYTES + 1
        while remaining > 0:
            chunk = os.read(fd, min(65536, remaining))
            if not chunk:
                break
            chunks.append(chunk)
            remaining -= len(chunk)
    finally:
        os.close(fd)
    data = b"".join(chunks)
    if len(data) > MAX_CASE_BYTES:
        raise ValueError(f"exceeds {MAX_CASE_BYTES} bytes")
    if b"\x00" in data:
        raise ValueError("contains a NUL byte")
    return data.decode("utf-8")  # strict: UnicodeDecodeError is a failure


def _visible_lines(content: str) -> list[str]:
    """Drop HTML comments and fenced code blocks, preserving line order."""
    content = re.sub(r"<!--.*?-->", "", content, flags=re.DOTALL)
    lines = []
    fence = None
    for line in content.splitlines():
        match = re.match(r"\s*(```+|~~~+)", line)
        if match:
            marker = match.group(1)[0]
            if fence is None:
                fence = marker
            elif fence == marker:
                fence = None
            lines.append("")
            continue
        lines.append("" if fence is not None else line)
    return lines


def _check_case(ident: str, filename: str) -> list[str]:
    path = ROOT / filename
    try:
        content = _read_case(path)
    except FileNotFoundError:
        return [f"{ident}: missing case contract {filename}"]
    except (OSError, ValueError) as exc:
        return [f"{ident}: unreadable case contract {filename}: {exc}"]
    lines = _visible_lines(content)
    failures = []
    positions = []
    for marker in REQUIRED:
        pattern = re.compile(r"#{0,6}\s*" + re.escape(marker) + r"(.*)$")
        hits = [
            (index, match.group(1))
            for index, line in enumerate(lines)
            if (match := pattern.match(line.strip()))
        ]
        if not hits:
            failures.append(f"{ident}: missing contract section {marker!r}")
            positions.append(None)
            continue
        if len(hits) > 1:
            failures.append(f"{ident}: duplicated contract section {marker!r}")
        index, rest = hits[0]
        positions.append(index)
        body = rest.strip()
        if not body:
            for following in lines[index + 1 :]:
                stripped = following.strip()
                if not stripped:
                    continue
                if stripped.startswith("#") or any(
                    re.match(r"#{0,6}\s*" + re.escape(other), stripped)
                    for other in REQUIRED
                ):
                    break
                body = stripped
                break
        if not body:
            failures.append(f"{ident}: empty contract section {marker!r}")
    known = [position for position in positions if position is not None]
    if known != sorted(known):
        failures.append(f"{ident}: contract sections out of order")
    return failures


def main(argv: list[str] | None = None) -> int:
    args = sys.argv[1:] if argv is None else argv
    if args in (["--help"], ["-h"]):
        print(USAGE)
        return 0
    if args:
        print(USAGE, file=sys.stderr)
        return 2
    failures = []
    for ident, filename in CASES.items():
        case_failures = _check_case(ident, filename)
        failures.extend(case_failures)
        status = "FAIL" if case_failures else "PASS"
        print(f"QUALIFICATION_CASE_CONTRACT: {ident}: {status}")
    if failures:
        print("QUALIFICATION_CASE_CONTRACT: FAIL")
        for failure in failures:
            print("  -", failure)
        return 1
    print("QUALIFICATION_CASE_CONTRACT: PASS")
    return 0


if __name__ == "__main__":
    try:
        raise SystemExit(main())
    except BrokenPipeError:
        sys.exit(1)
