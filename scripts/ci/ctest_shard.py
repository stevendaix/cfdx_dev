"""Deterministic, fail-closed CTest lane planner (stdlib only).

The CTest JSON manifest is the source of truth; no test names are hand-copied
into lane configuration. Each selected test is assigned to exactly one lane.
CTest DEPENDS links between selected tests remain in the same lane. Required
fixture setup/cleanup tests are added automatically by CTest when selected
with -R, exactly as in an unsharded invocation.

Weights are *planning hints*, not elapsed-time measurements: prefer the CTest
cost file if supplied, otherwise fall back to configured TIMEOUT upper bounds.
This script never reduces solver budgets, physical acceptance gates or test
TIMEOUT values.

Inputs are validated fail-closed: a malformed manifest, cost file or CLI
invocation is an error (exit 2), never a silently smaller or guessed plan.
"""

from __future__ import annotations

import argparse
import json
import math
import os
import re
import stat
import subprocess
import sys
import tempfile
from collections import defaultdict
from pathlib import Path

CTEST_TIMEOUT_SECONDS = 120.0
MAX_MANIFEST_BYTES = 64 * 1024 * 1024
MAX_COST_BYTES = 16 * 1024 * 1024
MAX_TESTS = 100_000
MAX_LANES = 1024
MAX_NAME_LENGTH = 1024
# Seven days: far above every TIMEOUT in this repository (max 5400 s), low
# enough that lane weight sums can never overflow to a non-finite manifest.
MAX_PLANNING_WEIGHT = 604_800.0

_LABEL_RE = re.compile(r"[A-Za-z0-9_-]{1,64}")
_COUNT_RE = re.compile(r"[1-9][0-9]{0,9}")
_ELAPSED_RE = re.compile(r"(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[eE][+-]?[0-9]+)?")
_ARRAY_PROPERTIES = (
    "LABELS",
    "DEPENDS",
    "FIXTURES_SETUP",
    "FIXTURES_REQUIRED",
    "FIXTURES_CLEANUP",
)


def _valid_name(value: object, what: str = "test name") -> str:
    if (
        not isinstance(value, str)
        or not value
        or len(value) > MAX_NAME_LENGTH
        or value.strip() != value
        or any(ord(ch) < 0x20 or ord(ch) == 0x7F for ch in value)
    ):
        raise ValueError(f"invalid {what}: {value!r}")
    return value


def properties(test: dict) -> dict:
    raw = test.get("properties", [])
    if not isinstance(raw, list):
        raise ValueError(f"properties of {test.get('name')!r} are not a list")  # noqa: TRY004 - uniform fail-closed contract
    result: dict = {}
    for item in raw:
        if not isinstance(item, dict) or "name" not in item or "value" not in item:
            raise ValueError(f"malformed property of {test.get('name')!r}: {item!r}")
        name = _valid_name(item["name"], "property name")
        if name in result:
            raise ValueError(f"duplicate property {name} for test {test.get('name')!r}")
        result[name] = item["value"]
    return result


def array(value: object) -> list[str]:
    if value is None:
        return []
    if isinstance(value, str):
        if value == "":
            return []
        parts = value.split(";")
    elif isinstance(value, list):
        parts = value
    else:
        raise ValueError(f"expected a list of strings, got {value!r}")  # noqa: TRY004 - uniform fail-closed contract
    return [_valid_name(part, "property value") for part in parts]


def _cmake_boolean(value: object) -> bool:
    if isinstance(value, bool):
        return value
    if isinstance(value, int) and value in (0, 1):
        return bool(value)
    if isinstance(value, str):
        lowered = value.lower()
        if lowered in ("1", "on", "yes", "true", "y"):
            return True
        if lowered in ("0", "off", "no", "false", "n", "ignore", "notfound", "") or (
            lowered.endswith("-notfound")
        ):
            return False
    raise ValueError(f"invalid DISABLED property value: {value!r}")


def _weight(value: object, what: str) -> float:
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        raise ValueError(f"invalid {what}: {value!r}")  # noqa: TRY004 - uniform fail-closed contract
    result = float(value)
    if not math.isfinite(result) or not 0 < result <= MAX_PLANNING_WEIGHT:
        raise ValueError(f"invalid {what}: {value!r}")
    return result


def _validate_tests(tests: object) -> list[dict]:
    if not isinstance(tests, list):
        raise ValueError("CTest manifest tests are not a list")  # noqa: TRY004 - uniform fail-closed contract
    if len(tests) > MAX_TESTS:
        raise ValueError(f"CTest manifest has too many tests: {len(tests)}")
    seen: set[str] = set()
    for test in tests:
        if not isinstance(test, dict):
            raise ValueError(f"CTest manifest test is not an object: {test!r}")  # noqa: TRY004 - uniform fail-closed contract
        name = _valid_name(test.get("name"))
        if name in seen:
            raise ValueError("CTest has duplicate test names")
        seen.add(name)
        props = properties(test)
        for key in _ARRAY_PROPERTIES:
            if key in props:
                array(props[key])
        if "DISABLED" in props:
            _cmake_boolean(props["DISABLED"])
        if "TIMEOUT" in props:
            _weight(props["TIMEOUT"], f"TIMEOUT of {name}")
    return tests


def _strict_json(text: str) -> object:
    def no_duplicates(pairs: list) -> dict:
        result = {}
        for key, value in pairs:
            if key in result:
                raise ValueError(f"duplicate key in CTest manifest: {key!r}")
            result[key] = value
        return result

    def no_constant(value: str) -> object:
        raise ValueError(f"non-finite constant in CTest manifest: {value}")

    return json.loads(text, object_pairs_hook=no_duplicates, parse_constant=no_constant)


def load_manifest(build_dir: Path) -> list[dict]:
    try:
        info = build_dir.lstat()
    except OSError as error:
        raise ValueError(f"not a CTest build directory: {build_dir}") from error
    if stat.S_ISLNK(info.st_mode) or not stat.S_ISDIR(info.st_mode):
        raise ValueError(f"not a CTest build directory: {build_dir}")
    testfile = build_dir / "CTestTestfile.cmake"
    try:
        info = testfile.lstat()
    except OSError as error:
        raise ValueError(f"not a CTest build directory: {build_dir}") from error
    if stat.S_ISLNK(info.st_mode) or not stat.S_ISREG(info.st_mode):
        raise ValueError(f"not a CTest build directory: {build_dir}")
    try:
        result = subprocess.run(
            ["ctest", "--test-dir", str(build_dir.resolve()), "--show-only=json-v1"],
            stdin=subprocess.DEVNULL,
            capture_output=True,
            timeout=CTEST_TIMEOUT_SECONDS,
            check=False,
        )
    except subprocess.TimeoutExpired as error:
        raise ValueError(
            f"ctest --show-only timed out after {CTEST_TIMEOUT_SECONDS:g}s"
        ) from error
    if result.returncode != 0:
        detail = result.stderr.decode("utf-8", errors="replace").strip()[-500:]
        raise ValueError(
            f"ctest --show-only failed with exit {result.returncode}: {detail}"
        )
    if len(result.stdout) > MAX_MANIFEST_BYTES:
        raise ValueError("CTest manifest is too large")
    try:
        document = _strict_json(result.stdout.decode("utf-8"))
    except (UnicodeDecodeError, json.JSONDecodeError) as error:
        raise ValueError(f"ctest --show-only returned invalid JSON: {error}") from error
    if not isinstance(document, dict) or "tests" not in document:
        raise ValueError("CTest manifest has no tests list")
    if document.get("kind", "ctestInfo") != "ctestInfo":
        raise ValueError(f"unexpected CTest manifest kind: {document.get('kind')!r}")
    version = document.get("version")
    if version is not None and (
        not isinstance(version, dict) or version.get("major") != 1
    ):
        raise ValueError(f"unsupported CTest manifest version: {version!r}")
    return _validate_tests(document["tests"])


def costs_from_ctest(path: Path | None) -> dict[str, float]:
    """Read CTestCostData.txt (name, previous run count, mean elapsed seconds).

    ``None`` means no cost data was requested. An explicitly supplied path
    must be a regular, non-symlink file with exactly the format CTest
    writes; anything else is an error rather than a silent fallback.
    """
    if path is None:
        return {}
    try:
        info = path.lstat()
    except OSError as error:
        raise ValueError(f"cost data file not found: {path}") from error
    if stat.S_ISLNK(info.st_mode) or not stat.S_ISREG(info.st_mode):
        raise ValueError(f"cost data is not a regular file: {path}")
    if info.st_size > MAX_COST_BYTES:
        raise ValueError(f"cost data file is too large: {path}")
    with path.open("rb") as stream:
        raw = stream.read(MAX_COST_BYTES + 1)
    if len(raw) > MAX_COST_BYTES:
        raise ValueError(f"cost data file is too large: {path}")
    try:
        text = raw.decode("utf-8")
    except UnicodeDecodeError as error:
        raise ValueError(f"cost data is not valid UTF-8: {path}") from error
    if not text:
        raise ValueError(f"cost data file is empty: {path}")
    costs: dict[str, float] = {}
    for line in text.splitlines():
        if line == "---":
            break
        parts = line.split()
        if len(parts) != 3:
            raise ValueError(f"malformed cost data line: {line!r}")
        name, count, elapsed = parts
        _valid_name(name, "cost data test name")
        if name in costs:
            raise ValueError(f"duplicate cost data entry: {name}")
        if not _COUNT_RE.fullmatch(count):
            raise ValueError(f"malformed cost data run count: {line!r}")
        if not _ELAPSED_RE.fullmatch(elapsed):
            raise ValueError(f"malformed cost data elapsed time: {line!r}")
        costs[name] = _weight(float(elapsed), f"cost data elapsed for {name}")
    else:
        # CTest always terminates the entries with a --- separator line.
        raise ValueError(f"cost data file has no --- separator: {path}")
    return costs


def build_plan(
    tests: list[dict],
    label: str,
    lanes: int,
    required_tests: tuple[str, ...] = (),
    measured_costs: dict[str, float] | None = None,
) -> dict:
    if isinstance(lanes, bool) or not isinstance(lanes, int):
        raise ValueError("lanes must be an integer")  # noqa: TRY004 - uniform fail-closed contract
    if lanes < 1:
        raise ValueError("lanes must be positive")
    if lanes > MAX_LANES:
        raise ValueError(f"lanes must not exceed {MAX_LANES}")
    if not isinstance(label, str) or not _LABEL_RE.fullmatch(label):
        raise ValueError("invalid CTest label")
    if not isinstance(required_tests, (tuple, list)):
        raise ValueError("required tests must be a tuple of names")  # noqa: TRY004 - uniform fail-closed contract
    required = [_valid_name(name, "required test name") for name in required_tests]
    if len(required) != len(set(required)):
        raise ValueError("duplicate required test")
    if measured_costs is None:
        measured_costs = {}
    if not isinstance(measured_costs, dict):
        raise ValueError("measured costs must be a dict")  # noqa: TRY004 - uniform fail-closed contract
    measured = {
        _valid_name(name, "measured cost test name"): _weight(
            value, f"measured cost for {name}"
        )
        for name, value in measured_costs.items()
    }
    tests = _validate_tests(tests)
    by_name = {t["name"]: t for t in tests}
    props_by_name = {name: properties(test) for name, test in by_name.items()}

    def disabled(name: str) -> bool:
        return _cmake_boolean(props_by_name[name].get("DISABLED", False))

    selected = {
        name: test
        for name, test in by_name.items()
        if label in array(props_by_name[name].get("LABELS"))
    }
    if len(selected) < lanes:
        raise ValueError(
            f"label {label!r} selects only {len(selected)} tests for {lanes} lanes"
        )
    for name in required:
        if name not in selected:
            raise ValueError(f"required {label} test missing: {name}")
    for name in selected:
        if disabled(name):
            raise ValueError(f"disabled {label} test would be silently skipped: {name}")
        # CTest JSON omits command when a target has not been built yet.
        # Execution checks belong to CTest itself, not the planner.

    # Every fixture a selected test requires must have an enabled setup
    # producer somewhere in the manifest, transitively: CTest only
    # auto-includes producers that exist, so a missing one would run the
    # requiring test without its fixture instead of failing here.
    producers: dict[str, list[str]] = defaultdict(list)
    for name, props in props_by_name.items():
        for fixture in array(props.get("FIXTURES_SETUP")):
            producers[fixture].append(name)
    queue = list(selected)
    checked: set[str] = set()
    while queue:
        name = queue.pop()
        if name in checked:
            continue
        checked.add(name)
        for fixture in array(props_by_name[name].get("FIXTURES_REQUIRED")):
            enabled = [p for p in producers.get(fixture, []) if not disabled(p)]
            if not enabled:
                raise ValueError(
                    f"{name} requires fixture {fixture!r} with no enabled "
                    "FIXTURES_SETUP producer"
                )
            queue.extend(enabled)

    parent = {name: name for name in selected}

    def root(name: str) -> str:
        while parent[name] != name:
            parent[name] = parent[parent[name]]
            name = parent[name]
        return name

    def union(a: str, b: str) -> None:
        pa, pb = root(a), root(b)
        if pa != pb:
            parent[max(pa, pb)] = min(pa, pb)

    for name in selected:
        for dependency in array(props_by_name[name].get("DEPENDS")):
            if dependency not in by_name:
                raise ValueError(f"{name} depends on missing test {dependency}")
            if dependency in selected:
                union(name, dependency)
            else:
                # CTest auto-includes a fixture producer when a requiring test
                # is selected. An arbitrary cross-suite DEPENDS is not run by
                # CTest -R; fail rather than silently lose that prerequisite.
                required_fixtures = set(
                    array(props_by_name[name].get("FIXTURES_REQUIRED"))
                )
                setup = set(array(props_by_name[dependency].get("FIXTURES_SETUP")))
                if not required_fixtures.intersection(setup):
                    raise ValueError(
                        f"{name} has dependency outside {label} suite: {dependency}"
                    )
                if disabled(dependency) and not any(
                    not disabled(producer)
                    for fixture in required_fixtures.intersection(setup)
                    for producer in producers.get(fixture, [])
                    if producer != dependency
                ):
                    raise ValueError(
                        f"{name} depends on disabled fixture producer {dependency}"
                    )

    groups: dict[str, list[str]] = defaultdict(list)
    for name in selected:
        groups[root(name)].append(name)

    def weight(name: str) -> float:
        if name in measured:
            return measured[name]
        timeout = props_by_name[name].get("TIMEOUT")
        if timeout is not None:
            return _weight(timeout, f"TIMEOUT of {name}")
        return 180.0  # heuristic only, not a measured duration

    grouped = [
        (sum(weight(n) for n in names), sorted(names)) for names in groups.values()
    ]
    grouped.sort(key=lambda pair: (-pair[0], pair[1]))
    assigned: list[list[str]] = [[] for _ in range(lanes)]
    totals = [0.0] * lanes
    for cost, names in grouped:
        lane = min(range(lanes), key=lambda i: (totals[i], len(assigned[i]), i))
        assigned[lane].extend(names)
        totals[lane] += cost

    flat = [name for lane in assigned for name in lane]
    if set(flat) != set(selected) or len(flat) != len(selected):
        raise ValueError("FAIL-CLOSED: lane coverage missing or duplicated tests")
    if any(not names for names in assigned):
        raise ValueError("FAIL-CLOSED: empty lane would produce a false-green job")
    if not all(math.isfinite(total) for total in totals):
        raise ValueError("FAIL-CLOSED: non-finite planning weight")
    return {
        "suite_label": label,
        "total_selected": len(selected),
        "number_of_lanes": lanes,
        "cost_policy": "observed CTestCostData when present, otherwise TIMEOUT upper bound / 180s heuristic; not a runtime estimate",
        "lanes": [
            {
                "index": i,
                "test_count": len(names),
                "planning_weight": round(totals[i], 3),
                "tests": sorted(names),
            }
            for i, names in enumerate(assigned)
        ],
    }


def _validate_plan(plan: dict) -> None:
    if not isinstance(plan, dict):
        raise ValueError("plan is not an object")  # noqa: TRY004 - uniform fail-closed contract
    label = plan.get("suite_label")
    if not isinstance(label, str) or not _LABEL_RE.fullmatch(label):
        raise ValueError("plan has an invalid suite label")
    lanes = plan.get("lanes")
    if not isinstance(lanes, list) or not 1 <= len(lanes) <= MAX_LANES:
        raise ValueError("plan has an invalid lane list")
    if plan.get("number_of_lanes") != len(lanes):
        raise ValueError("plan lane count does not match its lanes")
    seen: set[str] = set()
    for index, lane in enumerate(lanes):
        if not isinstance(lane, dict) or lane.get("index") != index:
            raise ValueError(f"plan lane {index} has an invalid index")
        names = lane.get("tests")
        if not isinstance(names, list) or not names:
            raise ValueError(f"plan lane {index} is empty")
        names = [_valid_name(name) for name in names]
        if names != sorted(names) or lane.get("test_count") != len(names):
            raise ValueError(f"plan lane {index} test list is inconsistent")
        if seen.intersection(names):
            raise ValueError("plan assigns a test to more than one lane")
        seen.update(names)
        weight = lane.get("planning_weight")
        if (
            isinstance(weight, bool)
            or not isinstance(weight, (int, float))
            or not math.isfinite(weight)
            or weight < 0
        ):
            raise ValueError(f"plan lane {index} has an invalid planning weight")
    if plan.get("total_selected") != len(seen):
        raise ValueError("plan total does not match its lanes")


def write_plan(plan: dict, output: Path) -> None:
    _validate_plan(plan)
    if os.path.lexists(output):
        info = output.lstat()
        if stat.S_ISLNK(info.st_mode) or not stat.S_ISDIR(info.st_mode):
            raise ValueError(f"output is not a directory: {output}")
    else:
        output.mkdir(parents=True)
    label = plan["suite_label"]
    contents: dict[str, str] = {}
    for lane in plan["lanes"]:
        names = lane["tests"]
        contents[f"{label}-shard-{lane['index']}.txt"] = "\n".join(names) + "\n"
        # Compatible with CTest 3.28 on ubuntu-24.04; --tests-from-file needs
        # CTest 3.29+, so we use an anchored, escaped -R regex instead.
        contents[f"{label}-shard-{lane['index']}.regex"] = (
            "^(" + "|".join(re.escape(name) for name in names) + ")$\n"
        )
    contents[f"{label}-manifest.json"] = (
        json.dumps(plan, indent=2, ensure_ascii=True, allow_nan=False) + "\n"
    )
    # Refuse stale shard files from an earlier, larger plan: they would be
    # uploaded as evidence for lanes this plan does not have.
    for existing in output.iterdir():
        if existing.name in contents:
            continue
        if re.fullmatch(rf"{re.escape(label)}-shard-.+\.(?:txt|regex)", existing.name):
            raise ValueError(f"stale shard file in output directory: {existing}")
    # Preflight every target before writing anything: rerunning into the
    # same directory may replace regular files, but never follows a
    # symlink, FIFO or other non-regular file planted at a target path.
    for filename in contents:
        target = output / filename
        if os.path.lexists(target):
            info = target.lstat()
            if stat.S_ISLNK(info.st_mode) or not stat.S_ISREG(info.st_mode):
                raise ValueError(f"refusing to overwrite non-regular file: {target}")
    for filename, text in contents.items():
        target = output / filename
        handle, temporary = tempfile.mkstemp(
            dir=output, prefix=f".{filename}.", suffix=".tmp"
        )
        try:
            with os.fdopen(handle, "w", encoding="utf-8") as stream:
                stream.write(text)
            os.replace(temporary, target)
        except BaseException:
            try:
                os.unlink(temporary)
            except OSError:
                pass
            raise


class _SingleAction(argparse.Action):
    """Scalar option that may be given at most once."""

    def __call__(self, parser, namespace, values, option_string=None):
        if getattr(namespace, self.dest) is not None:
            raise argparse.ArgumentError(
                self, f"{option_string} may be given only once"
            )
        setattr(namespace, self.dest, values)


class _RequiredTestAction(argparse.Action):
    def __call__(self, parser, namespace, values, option_string=None):
        current = getattr(namespace, self.dest)
        if current is None:
            current = []
            setattr(namespace, self.dest, current)
        if values in current:
            raise argparse.ArgumentError(self, f"duplicate --required-test: {values}")
        current.append(values)


def _path_arg(value: str) -> Path:
    if not value or "\x00" in value:
        raise argparse.ArgumentTypeError("path must not be empty")
    return Path(value)


def _text_arg(value: str) -> str:
    try:
        return _valid_name(value, "argument")
    except ValueError as error:
        raise argparse.ArgumentTypeError(str(error)) from error


def _lanes_arg(value: str) -> int:
    if not re.fullmatch(r"0|[1-9][0-9]{0,9}", value):
        raise argparse.ArgumentTypeError(f"invalid lane count: {value!r}")
    return int(value)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    parser.add_argument(
        "--build-dir", type=_path_arg, required=True, action=_SingleAction
    )
    parser.add_argument("--label", type=_text_arg, default=None, action=_SingleAction)
    parser.add_argument("--lanes", type=_lanes_arg, default=None, action=_SingleAction)
    parser.add_argument(
        "--output-dir", type=_path_arg, required=True, action=_SingleAction
    )
    parser.add_argument(
        "--required-test", type=_text_arg, action=_RequiredTestAction, default=None
    )
    parser.add_argument(
        "--cost-data", type=_path_arg, default=None, action=_SingleAction
    )
    args = parser.parse_args(argv)
    label = "long" if args.label is None else args.label
    lanes = 4 if args.lanes is None else args.lanes
    try:
        tests = load_manifest(args.build_dir)
        costs = costs_from_ctest(args.cost_data)
        plan = build_plan(
            tests,
            label,
            lanes,
            required_tests=tuple(args.required_test or ()),
            measured_costs=costs,
        )
        write_plan(plan, args.output_dir)
    except (OSError, ValueError, KeyError, subprocess.SubprocessError) as error:
        print(f"CTest shard planning FAILED: {error}", file=sys.stderr)
        return 2
    print(
        f"Fail-closed {label} coverage: {plan['total_selected']} tests in {lanes} lanes"
    )
    for lane in plan["lanes"]:
        print(
            f"  shard {lane['index']}: {lane['test_count']} tests; "
            f"planning weight={lane['planning_weight']:.1f} (NOT measured seconds)"
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
