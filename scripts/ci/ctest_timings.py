"""Report the longest executed tests from CTest JUnit without hiding failures.

Inputs are validated fail-closed: the JUnit evidence must have exactly the
shape CTest ``--output-junit`` writes (one ``<testsuite>`` root, direct
``<testcase>`` children, canonical name/time/status), and the expected-names
file the shape ctest_shard.py / qualification.py write (one name per line,
LF terminated). Malformed evidence is an error (exit 2), never a guessed or
partial report. The summary and the coverage check read one bounded snapshot
of each file, so they can never disagree about what was executed.
"""

from __future__ import annotations

import argparse
import json
import math
import os
import re
import stat
import sys
import tempfile
import xml.etree.ElementTree as ET
from pathlib import Path

MAX_JUNIT_BYTES = 64 * 1024 * 1024
MAX_NAMES_BYTES = 16 * 1024 * 1024
MAX_CASES = 100_000
MAX_NAME_LENGTH = 1024
# Seven days: far above every TIMEOUT in this repository (max 5400 s), low
# enough that the summed durations can never overflow to a non-finite total.
MAX_SECONDS = 604_800.0

_ELAPSED_RE = re.compile(r"(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[eE][+-]?[0-9]+)?")
_COUNT_RE = re.compile(r"0|[1-9][0-9]{0,9}")
_RESULT_TAGS = ("failure", "error", "skipped")
_CASE_CHILDREN = frozenset((*_RESULT_TAGS, "properties", "system-out", "system-err"))


def _valid_name(value: object) -> str:
    if (
        not isinstance(value, str)
        or not value
        or len(value) > MAX_NAME_LENGTH
        or value.strip() != value
        or any(ord(ch) < 0x20 or ord(ch) == 0x7F for ch in value)
    ):
        raise ValueError(f"invalid test name: {value!r}")
    return value


def _read_regular(path: Path, limit: int, what: str) -> bytes:
    """Read one bounded snapshot of a regular, non-symlink file."""
    try:
        info = path.lstat()
    except OSError as error:
        raise ValueError(f"missing {what}: {path}") from error
    if stat.S_ISLNK(info.st_mode) or not stat.S_ISREG(info.st_mode):
        raise ValueError(f"{what} is not a regular file: {path}")
    if info.st_size > limit:
        raise ValueError(f"{what} is too large: {path}")
    with path.open("rb") as stream:
        raw = stream.read(limit + 1)
    if len(raw) > limit:
        raise ValueError(f"{what} is too large: {path}")
    return raw


def testcase_status(case: ET.Element) -> str:
    results = [child.tag for child in case if child.tag in _RESULT_TAGS]
    if len(results) > 1:
        raise ValueError("testcase has multiple result elements")
    result = results[0] if results else None
    # CTest emits status="run" on success, "fail" with a <failure/> child,
    # "notrun" with a <skipped/> child and "disabled" with no result child.
    # A minimal JUnit record can omit status; an explicit unrecognized state
    # is not evidence of execution. A status contradicting its result child
    # is malformed evidence, not a state to guess at.
    match case.get("status"):
        case None:
            return result.upper() if result else "PASS"
        case "run":
            if result is not None:
                raise ValueError("testcase status=run contradicts its result")
            return "PASS"
        case "fail":
            if result not in (None, "failure"):
                raise ValueError("testcase status=fail contradicts its result")
            return "FAILURE"
        case "notrun" | "skipped":
            if result not in (None, "skipped"):
                raise ValueError("testcase status=notrun contradicts its result")
            return "SKIPPED"
        case "disabled":
            if result is not None:
                raise ValueError("testcase status=disabled contradicts its result")
            return "SKIPPED"
        case _:
            return result.upper() if result else "UNKNOWN"


def _reject_doctype(raw: bytes, path: Path) -> None:
    """Refuse a DOCTYPE in the prolog: CTest never writes one, and internal
    entities would let a small file expand into a huge document."""
    text = raw.decode("utf-8", errors="replace").lstrip("\ufeff \t\r\n")
    while text.startswith(("<?", "<!--")):
        end = text.find("?>" if text.startswith("<?") else "-->")
        if end < 0:
            return  # the XML parser reports the malformed prolog itself
        text = text[end + 2 if text.startswith("<?") else end + 3 :].lstrip()
    if text.startswith("<!DOCTYPE"):
        raise ValueError(f"DOCTYPE is not CTest JUnit evidence: {path}")


def _parse_junit(path: Path) -> list[dict]:
    raw = _read_regular(path, MAX_JUNIT_BYTES, "CTest JUnit evidence")
    if not raw:
        raise ValueError(f"missing or empty CTest JUnit evidence: {path}")
    _reject_doctype(raw, path)
    try:
        root = ET.fromstring(raw)
    except ET.ParseError as error:
        raise ValueError(f"invalid CTest JUnit XML in {path}: {error}") from error
    if root.tag != "testsuite":
        raise ValueError(f"CTest JUnit root is not <testsuite> in {path}")
    cases = list(root)
    if any(case.tag != "testcase" for case in cases):
        raise ValueError(f"unexpected element in CTest JUnit {path}")
    if not cases:
        raise ValueError(f"no testcase in CTest JUnit: {path}")
    if len(cases) > MAX_CASES:
        raise ValueError(f"too many testcases in CTest JUnit: {path}")
    # A testcase or result element nested inside system-out/properties is
    # not executed evidence; its presence means the file is not CTest output.
    nested = sum(1 for _ in root.iter("testcase")) - len(cases)
    nested += sum(1 for tag in _RESULT_TAGS for _ in root.iter(tag)) - sum(
        1 for case in cases for child in case if child.tag in _RESULT_TAGS
    )
    if nested:
        raise ValueError(f"nested testcase/result in CTest JUnit {path}")
    declared = root.get("tests")
    if declared is not None and (
        not _COUNT_RE.fullmatch(declared) or int(declared) != len(cases)
    ):
        raise ValueError(f"testsuite tests={declared!r} disagrees with {path}")
    records = []
    for case in cases:
        if any(child.tag not in _CASE_CHILDREN for child in case):
            raise ValueError(f"unexpected testcase child in CTest JUnit {path}")
        try:
            name = _valid_name(case.get("name"))
            status = testcase_status(case)
        except ValueError as error:
            raise ValueError(f"{error} in {path}") from error
        raw_time = case.get("time")
        if raw_time is None or not _ELAPSED_RE.fullmatch(raw_time):
            raise ValueError(f"invalid elapsed time in {path}")
        seconds = float(raw_time)
        if not math.isfinite(seconds) or seconds > MAX_SECONDS:
            raise ValueError(f"invalid elapsed time in {path}")
        records.append(
            {
                "name": name,
                "seconds": seconds,
                "status": status,
                "file": str(path),
            }
        )
    return records


def _records(paths: list[Path]) -> list[dict]:
    if not paths:
        raise ValueError("no CTest JUnit evidence supplied")
    records: list[dict] = []
    seen: set[str] = set()
    for path in paths:
        for record in _parse_junit(path):
            if record["name"] in seen:
                raise ValueError(
                    f"duplicate testcase {record['name']!r} in CTest JUnit evidence"
                )
            seen.add(record["name"])
            records.append(record)
    if len(records) > MAX_CASES:
        raise ValueError("too many testcases in CTest JUnit evidence")
    return records


def _summary(records: list[dict]) -> dict:
    return {
        "executed": len(records),
        "failed_or_skipped": [r for r in records if r["status"] != "PASS"],
        "sum_test_seconds": round(sum(r["seconds"] for r in records), 3),
        "slowest": sorted(records, key=lambda r: r["seconds"], reverse=True)[:20],
    }


def summarize(paths: list[Path]) -> dict:
    return _summary(_records(paths))


def _read_names(path: Path) -> list[str]:
    raw = _read_regular(path, MAX_NAMES_BYTES, "expected-names file")
    try:
        text = raw.decode("utf-8")
    except UnicodeDecodeError as error:
        raise ValueError(f"expected-names file is not valid UTF-8: {path}") from error
    if not text.endswith("\n") or "\r" in text:
        raise ValueError(f"expected-names file is not LF-terminated lines: {path}")
    names = [_valid_name(line) for line in text[:-1].split("\n")]
    if len(names) > MAX_CASES:
        raise ValueError(f"too many expected names in {path}")
    if len(set(names)) != len(names):
        raise ValueError(f"duplicate expected name in {path}")
    return names


def _check_writable_target(path: Path, inputs: list[Path], what: str) -> None:
    """Refuse to write through a symlink/FIFO or over an input file."""
    resolved = path.resolve()
    if any(resolved == source.resolve() for source in inputs):
        raise ValueError(f"{what} would overwrite an input file: {path}")
    if os.path.lexists(path):
        info = path.lstat()
        if stat.S_ISLNK(info.st_mode) or not stat.S_ISREG(info.st_mode):
            raise ValueError(f"refusing to write {what} to non-regular file: {path}")


def _write_output(path: Path, result: dict) -> None:
    parent = path.parent
    if os.path.lexists(parent):
        info = parent.lstat()
        if stat.S_ISLNK(info.st_mode) or not stat.S_ISDIR(info.st_mode):
            raise ValueError(f"output parent is not a directory: {parent}")
    else:
        parent.mkdir(parents=True)
    text = json.dumps(result, indent=2, allow_nan=False) + "\n"
    handle, temporary = tempfile.mkstemp(
        dir=parent, prefix=f".{path.name}.", suffix=".tmp"
    )
    try:
        with os.fdopen(handle, "w", encoding="utf-8") as stream:
            stream.write(text)
        os.replace(temporary, path)
    except BaseException:
        try:
            os.unlink(temporary)
        except OSError:
            pass
        raise


def _append_summary(path: Path, result: dict) -> None:
    lines = [
        "\n### CFDX CTest duration breakdown\n\n",
        "| Test | Wall time (s) | Status |\n|---|---:|---|\n",
    ]
    for test in result["slowest"][:12]:
        name = (
            test["name"].replace("\\", "\\\\").replace("|", "\\|").replace("`", "\\`")
        )
        lines.append(f"| `{name}` | {test['seconds']:.3f} | {test['status']} |\n")
    lines.append("\n*Sum of test durations is not elapsed CI job time.*\n")
    handle = os.open(
        path, os.O_WRONLY | os.O_APPEND | os.O_CREAT | os.O_NOFOLLOW, 0o644
    )
    try:
        if not stat.S_ISREG(os.fstat(handle).st_mode):
            raise ValueError(f"step summary is not a regular file: {path}")
        os.write(handle, "".join(lines).encode("utf-8"))
    finally:
        os.close(handle)


class _SingleAction(argparse.Action):
    """Scalar option that may be given at most once."""

    def __call__(self, parser, namespace, values, option_string=None):
        if getattr(namespace, self.dest) is not None:
            raise argparse.ArgumentError(
                self, f"{option_string} may be given only once"
            )
        setattr(namespace, self.dest, values)


def _path_arg(value: str) -> Path:
    if not value or "\x00" in value:
        raise argparse.ArgumentTypeError("path must not be empty")
    return Path(value)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    parser.add_argument("junit", nargs="+", type=_path_arg)
    parser.add_argument("--output", type=_path_arg, action=_SingleAction)
    parser.add_argument("--require-names-file", type=_path_arg, action=_SingleAction)
    args = parser.parse_args(argv)
    inputs = list(args.junit)
    if args.require_names_file:
        inputs.append(args.require_names_file)
    summary_path: Path | None = None
    try:
        records = _records(args.junit)
        result = _summary(records)
        if args.require_names_file:
            expected = _read_names(args.require_names_file)
            counts = dict.fromkeys(expected, 0)
            incomplete = []
            unexpected = []
            for record in records:
                name = record["name"]
                if name not in counts:
                    unexpected.append(name)
                    continue
                counts[name] += 1
                if record["status"] != "PASS":
                    incomplete.append(name)
            missing_or_duplicate = sorted(
                name for name, count in counts.items() if count != 1
            )
            if missing_or_duplicate or incomplete or unexpected:
                print(
                    "Fail-closed CTest JUnit coverage violation: "
                    f"missing/duplicate={missing_or_duplicate}, "
                    f"failing/skipped={sorted(incomplete)}, "
                    f"unexpected={sorted(unexpected)}",
                    file=sys.stderr,
                )
                return 2
        if args.output:
            _check_writable_target(args.output, inputs, "timings output")
        # GitHub automatically displays this in the Job summary. It is only a
        # diagnostic; the CTest exit status remains the source of pass/fail
        # truth. Validate the target before writing anything.
        summary = os.environ.get("GITHUB_STEP_SUMMARY")
        summary_path = Path(summary) if summary else None
        if summary_path is not None:
            _check_writable_target(
                summary_path,
                [*inputs, *([args.output] if args.output else [])],
                "step summary",
            )
        if args.output:
            _write_output(args.output, result)
    except (ValueError, OSError) as error:
        print(f"Cannot report CTest timings: {error}", file=sys.stderr)
        return 2
    print(
        f"CTest recorded {result['executed']} tests, "
        f"sum of individual test wall times={result['sum_test_seconds']:.1f}s"
    )
    for test in result["slowest"][:12]:
        print(f"  {test['seconds']:8.1f}s {test['status']:8s} {test['name']}")
    if summary_path is not None:
        try:
            _append_summary(summary_path, result)
        except (ValueError, OSError) as error:
            print(f"Cannot report CTest timings: {error}", file=sys.stderr)
            return 2
    return 0  # the actual test run's exit code is the authoritative gate


if __name__ == "__main__":
    raise SystemExit(main())
