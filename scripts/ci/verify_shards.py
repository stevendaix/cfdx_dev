"""Fail-closed aggregate evidence check for the split total-validation CTest suite.

This examines downloaded GitHub Actions artifacts, *not* a fresh local CTest
manifest: every shard must report the same deterministic plan and run every
assigned acceptance test exactly once with a passing (non-skipped) result.
CTest fixture setup tests outside the planned label may run on several workers.

The plan must have exactly the shape ``scripts/ci/ctest_shard.py`` writes and
the JUnit files exactly the shape CTest ``--output-junit`` writes; anything
else is malformed evidence, never a guessed or partial pass.  Each evidence
file is read once as a bounded snapshot of a regular, non-symlink file.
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
from collections import Counter
from pathlib import Path

MAX_LANES = 1024
MAX_NAME_LENGTH = 1024
MAX_CASES = 100_000
MAX_MANIFEST_BYTES = 16 * 1024 * 1024
MAX_NAMES_BYTES = 16 * 1024 * 1024
MAX_JUNIT_BYTES = 64 * 1024 * 1024
MAX_ARTIFACT_ENTRIES = 200_000
# Seven days: far above every TIMEOUT in this repository (max 5400 s), low
# enough that lane weights and durations can never overflow to non-finite.
MAX_SECONDS = 604_800.0

_LABEL_RE = re.compile(r"[A-Za-z0-9_-]{1,64}")
_LANES_RE = re.compile(r"[1-9][0-9]{0,9}")
_COUNT_RE = re.compile(r"0|[1-9][0-9]{0,9}")
_ELAPSED_RE = re.compile(r"(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[eE][+-]?[0-9]+)?")
_ARTIFACT_PREFIX = "cfdx-total-validation-long-evidence-"
_PLAN_KEYS = frozenset(
    {"suite_label", "total_selected", "number_of_lanes", "cost_policy", "lanes"}
)
_LANE_KEYS = frozenset({"index", "test_count", "planning_weight", "tests"})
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


def _exact_int(value: object) -> bool:
    return isinstance(value, int) and not isinstance(value, bool)


def _require_directory(path: Path, what: str) -> None:
    try:
        info = path.lstat()
    except OSError as error:
        raise ValueError(f"missing {what}: {path}") from error
    if stat.S_ISLNK(info.st_mode) or not stat.S_ISDIR(info.st_mode):
        raise ValueError(f"{what} is not a directory: {path}")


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


def exactly_one(folder: Path, name: str) -> Path:
    """Find the single file called ``name`` below ``folder``.

    Symlinked directories are never descended into, so evidence planted
    behind a link is missing evidence, not evidence.  The walk is bounded
    so a hostile artifact cannot keep the verifier busy forever.
    """
    matches: list[Path] = []
    visited = 0
    for dirpath, dirnames, filenames in os.walk(folder, followlinks=False):
        visited += len(dirnames) + len(filenames)
        if visited > MAX_ARTIFACT_ENTRIES:
            raise ValueError(f"artifact directory too large: {folder}")
        dirnames.sort()
        if name in filenames or name in dirnames:
            matches.append(Path(dirpath) / name)
    if len(matches) != 1:
        raise ValueError(
            f"expected exactly one {name} in {folder}; found {len(matches)}"
        )
    return matches[0]


def _no_duplicate_keys(pairs: list) -> dict:
    result = {}
    for key, value in pairs:
        if key in result:
            raise ValueError(f"duplicate JSON key in plan: {key!r}")
        result[key] = value
    return result


def _reject_constant(value: str) -> None:
    raise ValueError(f"non-finite JSON constant in plan: {value}")


def _validate_plan(plan: object, label: str, lanes: int) -> dict:
    """Require exactly the manifest shape ctest_shard.py writes."""
    if not isinstance(plan, dict) or set(plan) != _PLAN_KEYS:
        raise ValueError("plan does not have the ctest_shard manifest shape")
    if plan["suite_label"] != label:
        raise ValueError("plan suite label does not match the requested label")
    if not _exact_int(plan["number_of_lanes"]) or plan["number_of_lanes"] != lanes:
        raise ValueError("plan lane count does not match the requested lanes")
    if not isinstance(plan["cost_policy"], str) or not plan["cost_policy"]:
        raise ValueError("plan cost policy is invalid")
    plan_lanes = plan["lanes"]
    if not isinstance(plan_lanes, list) or len(plan_lanes) != lanes:
        raise ValueError("plan lanes do not match the requested lane count")
    seen: set[str] = set()
    for index, lane in enumerate(plan_lanes):
        if not isinstance(lane, dict) or set(lane) != _LANE_KEYS:
            raise ValueError(f"plan lane {index} does not have the manifest shape")
        if not _exact_int(lane["index"]) or lane["index"] != index:
            raise ValueError(f"plan lane {index} has an invalid index")
        names = lane["tests"]
        if not isinstance(names, list) or not names:
            raise ValueError(f"plan lane {index} is empty")
        names = [_valid_name(name) for name in names]
        if names != sorted(names) or len(set(names)) != len(names):
            raise ValueError(f"plan lane {index} test list is not sorted and unique")
        if not _exact_int(lane["test_count"]) or lane["test_count"] != len(names):
            raise ValueError(f"plan lane {index} test count is inconsistent")
        if seen.intersection(names):
            raise ValueError("plan assigns a test to more than one lane")
        seen.update(names)
        weight = lane["planning_weight"]
        if (
            isinstance(weight, bool)
            or not isinstance(weight, (int, float))
            or not math.isfinite(weight)
            or not 0 <= weight <= MAX_SECONDS
        ):
            raise ValueError(f"plan lane {index} has an invalid planning weight")
    if not _exact_int(plan["total_selected"]) or plan["total_selected"] != len(seen):
        raise ValueError("plan total does not match its lanes")
    return plan


def _read_plan(path: Path, label: str, lanes: int) -> dict:
    raw = _read_regular(path, MAX_MANIFEST_BYTES, "shard plan manifest")
    try:
        text = raw.decode("utf-8")
    except UnicodeDecodeError as error:
        raise ValueError(f"shard plan manifest is not valid UTF-8: {path}") from error
    try:
        plan = json.loads(
            text,
            object_pairs_hook=_no_duplicate_keys,
            parse_constant=_reject_constant,
        )
    except json.JSONDecodeError as error:
        raise ValueError(f"invalid shard plan manifest {path}: {error}") from error
    return _validate_plan(plan, label, lanes)


def _read_names(path: Path) -> list[str]:
    raw = _read_regular(path, MAX_NAMES_BYTES, "selected-test file")
    try:
        text = raw.decode("utf-8")
    except UnicodeDecodeError as error:
        raise ValueError(f"selected-test file is not valid UTF-8: {path}") from error
    if not text.endswith("\n") or "\r" in text:
        raise ValueError(f"selected-test file is not LF-terminated lines: {path}")
    names = [_valid_name(line) for line in text[:-1].split("\n")]
    if len(names) > MAX_CASES:
        raise ValueError(f"too many selected tests in {path}")
    return names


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


def _read_junit(path: Path, index: int) -> dict[str, float]:
    """Return {test name: seconds} for one shard, all passing exactly once."""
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
        raise ValueError(f"no CTest JUnit test cases for shard {index}")
    if len(cases) > MAX_CASES:
        raise ValueError(f"too many testcases in CTest JUnit {path}")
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
    durations: dict[str, float] = {}
    for case in cases:
        if any(child.tag not in _CASE_CHILDREN for child in case):
            raise ValueError(f"unexpected testcase child in CTest JUnit {path}")
        name = _valid_name(case.get("name"))
        if name in durations:
            raise ValueError(f"duplicate testcase {name!r} on shard {index}")
        for result in _RESULT_TAGS:
            if case.find(result) is not None:
                raise ValueError(f"non-passing test: {name} on shard {index}: {result}")
        # CTest uses "run" for an executed passing case. Keep accepting
        # minimal JUnit, but never treat an explicit non-run state as PASS.
        status = case.get("status")
        if status not in (None, "run"):
            raise ValueError(
                f"non-passing test: {name} on shard {index}: status={status!r}"
            )
        raw_time = case.get("time")
        if raw_time is None or not _ELAPSED_RE.fullmatch(raw_time):
            raise ValueError(f"invalid elapsed time for {name} in {path}")
        duration = float(raw_time)
        if not math.isfinite(duration) or duration > MAX_SECONDS:
            raise ValueError(f"invalid elapsed time for {name}: {duration}")
        durations[name] = duration
    return durations


def verify(root: Path, label: str, lanes: int) -> dict:
    if not _exact_int(lanes) or not 1 <= lanes <= MAX_LANES:
        raise ValueError("shard count must be a positive integer")
    if not isinstance(label, str) or not _LABEL_RE.fullmatch(label):
        raise ValueError(f"invalid suite label: {label!r}")
    if not isinstance(root, Path):
        raise ValueError("artifact root must be a path")  # noqa: TRY004 - uniform fail-closed contract
    _require_directory(root, "artifact directory")
    # A stale or extra shard artifact beside the expected ones means the
    # downloaded evidence is not the campaign being verified.
    for entry in root.iterdir():
        if entry.name.startswith(_ARTIFACT_PREFIX):
            suffix = entry.name[len(_ARTIFACT_PREFIX) :]
            if not _COUNT_RE.fullmatch(suffix) or int(suffix) >= lanes:
                raise ValueError(f"unexpected shard artifact: {entry}")

    canonical = None
    executed = Counter()
    extra = set()
    durations: dict[str, float] = {}
    for index in range(lanes):
        artifact = root / f"{_ARTIFACT_PREFIX}{index}"
        _require_directory(artifact, f"long-test artifact for shard {index}")
        plan = _read_plan(exactly_one(artifact, f"{label}-manifest.json"), label, lanes)
        if canonical is None:
            canonical = plan
        elif canonical != plan:
            raise ValueError("shards did not use the same test manifest")

        assigned = plan["lanes"][index]["tests"]
        test_names = exactly_one(artifact, f"{label}-shard-{index}.txt")
        if _read_names(test_names) != assigned:
            raise ValueError(f"shard {index} plan and selected-test file differ")

        own = _read_junit(exactly_one(artifact, f"ctest-long-{index}.xml"), index)
        for name in assigned:
            if name not in own:
                raise ValueError(
                    f"shard {index} expected one execution of {name}, got 0"
                )
            executed[name] += 1
            durations[name] = own[name]
        planned = {name for lane in plan["lanes"] for name in lane["tests"]}
        unexpected_long = set(own) & (planned - set(assigned))
        if unexpected_long:
            raise ValueError(
                f"long tests from wrong shard {index}: {sorted(unexpected_long)}"
            )
        extra.update(set(own) - set(assigned))

    assert canonical is not None
    expected = Counter(name for shard in canonical["lanes"] for name in shard["tests"])
    if executed != expected:
        raise ValueError("aggregate long-test coverage incomplete or duplicated")
    return {
        "status": "PASS",
        "label": label,
        "shards": lanes,
        "long_tests_completed": len(expected),
        "fixture_or_auxiliary_tests": sorted(extra),
        "top_long_durations_seconds": [
            {"name": n, "seconds": durations[n]}
            for n in sorted(expected, key=lambda n: (-durations[n], n))[:15]
        ],
    }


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


def _label_arg(value: str) -> str:
    if not _LABEL_RE.fullmatch(value):
        raise argparse.ArgumentTypeError(f"invalid suite label: {value!r}")
    return value


def _lanes_arg(value: str) -> int:
    if not _LANES_RE.fullmatch(value):
        raise argparse.ArgumentTypeError(f"invalid shard count: {value!r}")
    return int(value)


def _write_output(path: Path, root: Path, report: dict) -> None:
    """Write the summary atomically, never over the evidence it summarizes."""
    resolved_root = root.resolve()
    resolved = path.resolve()
    if resolved == resolved_root or resolved_root in resolved.parents:
        raise ValueError(f"output would overwrite shard evidence: {path}")
    if os.path.lexists(path):
        info = path.lstat()
        if stat.S_ISLNK(info.st_mode) or not stat.S_ISREG(info.st_mode):
            raise ValueError(f"refusing to write output to non-regular file: {path}")
    parent = path.parent
    if os.path.lexists(parent):
        info = parent.lstat()
        if stat.S_ISLNK(info.st_mode) or not stat.S_ISDIR(info.st_mode):
            raise ValueError(f"output parent is not a directory: {parent}")
    else:
        parent.mkdir(parents=True)
    text = json.dumps(report, indent=2, allow_nan=False) + "\n"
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


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    parser.add_argument("--root", required=True, type=_path_arg, action=_SingleAction)
    parser.add_argument("--lanes", required=True, type=_lanes_arg, action=_SingleAction)
    parser.add_argument("--label", type=_label_arg, default=None, action=_SingleAction)
    parser.add_argument("--output", type=_path_arg, action=_SingleAction)
    args = parser.parse_args(argv)
    label = args.label if args.label is not None else "long"
    try:
        report = verify(args.root, label, args.lanes)
        if args.output:
            _write_output(args.output, args.root, report)
    except (ValueError, OSError) as exc:
        print(f"FAIL-CLOSED CTest shard verification: {exc}", file=sys.stderr)
        return 2
    print(
        f"Verified all {report['long_tests_completed']} long CTest checks "
        f"in {report['shards']} shards"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
