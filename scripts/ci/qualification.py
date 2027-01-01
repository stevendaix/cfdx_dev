"""Single fail-closed entrypoint for CFDX CTest qualification profiles.

Only orchestrates existing tests; never edits physics thresholds or promotes
physical qualification from the passing status of a contract-only test.

Inputs are validated fail-closed: a malformed catalog, CTest manifest, PR
event or CLI invocation is an error (exit 2), never a silently smaller,
guessed or fake-green selection.
"""

from __future__ import annotations

import argparse
import json
import os
import re
import stat
import subprocess
import sys
import tempfile
from pathlib import Path
from typing import Any

HERE = Path(__file__).resolve().parent
CATALOG = HERE / "qualification_profiles.json"

MAX_CATALOG_BYTES = 1024 * 1024
MAX_MANIFEST_BYTES = 64 * 1024 * 1024
MAX_EVENT_BYTES = 16 * 1024 * 1024
MAX_PROFILES = 256
MAX_TESTS = 100_000
MAX_NAME_LENGTH = 1024
MAX_REGEX_LENGTH = 4096
MAX_PARALLEL = 1024
CTEST_TIMEOUT_SECONDS = 120.0

_PROFILE_ID_RE = re.compile(r"[a-z](?:[a-z0-9-]*[a-z0-9])?")
_RESERVED_PROFILES = frozenset({"total", "none"})
_PROFILE_KEYS = frozenset(
    {
        "id",
        "label",
        "description",
        "quick",
        "quick_targets",
        "extended_regex",
        "required_extended",
    }
)
_ARRAY_PROPERTIES = (
    "LABELS",
    "DEPENDS",
    "FIXTURES_SETUP",
    "FIXTURES_REQUIRED",
    "FIXTURES_CLEANUP",
)
_PARALLEL_RE = re.compile(r"[1-9][0-9]{0,3}")


class QualificationError(ValueError):
    pass


def _valid_name(value: object, what: str = "test name") -> str:
    if (
        not isinstance(value, str)
        or not value
        or len(value) > MAX_NAME_LENGTH
        or value.strip() != value
        or value.startswith("-")
        or ";" in value
        or any(ord(ch) < 0x20 or ord(ch) == 0x7F for ch in value)
    ):
        raise QualificationError(f"invalid {what}: {value!r}")
    return value


def _read_regular(path: Path, limit: int, what: str) -> bytes:
    try:
        info = path.lstat()
    except OSError as error:
        raise QualificationError(f"missing {what}: {path}") from error
    if stat.S_ISLNK(info.st_mode) or not stat.S_ISREG(info.st_mode):
        raise QualificationError(f"{what} is not a regular file: {path}")
    if info.st_size > limit:
        raise QualificationError(f"{what} is too large: {path}")
    try:
        with path.open("rb") as stream:
            raw = stream.read(limit + 1)
    except OSError as error:
        raise QualificationError(f"cannot read {what}: {path}: {error}") from error
    if len(raw) > limit:
        raise QualificationError(f"{what} is too large: {path}")
    return raw


def _strict_json(raw: bytes, what: str) -> Any:
    def no_duplicates(pairs: list) -> dict:
        result = {}
        for key, value in pairs:
            if key in result:
                raise QualificationError(f"duplicate key in {what}: {key!r}")
            result[key] = value
        return result

    def no_constant(value: str) -> Any:
        raise QualificationError(f"non-finite constant in {what}: {value}")

    try:
        return json.loads(
            raw.decode("utf-8"),
            object_pairs_hook=no_duplicates,
            parse_constant=no_constant,
        )
    except QualificationError:
        raise
    except (UnicodeDecodeError, json.JSONDecodeError) as error:
        raise QualificationError(f"invalid JSON in {what}: {error}") from error


def _validate_profile(profile: object) -> dict[str, Any]:
    if not isinstance(profile, dict) or set(profile) != _PROFILE_KEYS:
        raise QualificationError(f"invalid profile object: {profile!r}")
    name = profile["id"]
    label = profile["label"]
    if (
        not isinstance(name, str)
        or not _PROFILE_ID_RE.fullmatch(name)
        or name in _RESERVED_PROFILES
    ):
        raise QualificationError(f"invalid profile id: {name!r}")
    if label != f"qualification:{name}" or len(label) > 50:
        raise QualificationError(f"duplicate/invalid label for profile: {name}")
    for key in ("quick", "quick_targets", "required_extended"):
        items = profile[key]
        if not isinstance(items, list) or len(items) > MAX_TESTS:
            raise QualificationError(f"invalid {key} in profile {name}")
        for item in items:
            _valid_name(item, f"{key} entry in profile {name}")
        if len(items) != len(set(items)):
            raise QualificationError(f"duplicate {key} in profile {name}")
    if not profile["quick"] or not profile["quick_targets"]:
        raise QualificationError(f"empty quick profile: {name}")
    description = profile["description"]
    if (
        not isinstance(description, str)
        or not 1 <= len(description) <= 100
        or description != description.strip()
        or any(ord(c) < 32 or 127 <= ord(c) < 160 for c in description)
    ):
        # The description becomes the GitHub label description, capped
        # at 100 characters; it is also emitted as one TSV field.
        raise QualificationError(
            f"invalid description in profile: {name} "
            "(1-100 characters, no surrounding whitespace or controls)"
        )
    pattern = profile["extended_regex"]
    if (
        not isinstance(pattern, str)
        or not 2 <= len(pattern) <= MAX_REGEX_LENGTH
        or not pattern.startswith("^")
        or any(ord(c) < 0x20 or ord(c) == 0x7F for c in pattern)
    ):
        raise QualificationError(f"invalid extended_regex in profile {name}")
    try:
        re.compile(pattern)
    except re.error as error:
        raise QualificationError(
            f"invalid extended_regex in profile {name}: {error}"
        ) from error
    return profile


def read_catalog(path: Path = CATALOG) -> dict[str, dict[str, Any]]:
    data = _strict_json(
        _read_regular(Path(path), MAX_CATALOG_BYTES, "qualification catalog"),
        "qualification catalog",
    )
    if (
        not isinstance(data, dict)
        or set(data) != {"schema", "profiles"}
        or type(data["schema"]) is not int
        or data["schema"] != 1
        or not isinstance(data["profiles"], list)
        or not 1 <= len(data["profiles"]) <= MAX_PROFILES
    ):
        raise QualificationError("invalid qualification catalog schema")
    result: dict[str, dict[str, Any]] = {}
    labels: set[str] = set()
    for raw_profile in data["profiles"]:
        profile = _validate_profile(raw_profile)
        name = profile["id"]
        if name in result or profile["label"] in labels:
            raise QualificationError(f"duplicate/invalid label for profile: {name}")
        result[name] = profile
        labels.add(profile["label"])
    return result


def props(test: dict[str, Any]) -> dict[str, Any]:
    if not isinstance(test, dict):
        raise QualificationError(f"CTest manifest test is not an object: {test!r}")
    raw = test.get("properties", [])
    if not isinstance(raw, list):
        raise QualificationError(f"properties of {test.get('name')!r} are not a list")
    result: dict[str, Any] = {}
    for item in raw:
        if not isinstance(item, dict) or "name" not in item or "value" not in item:
            raise QualificationError(
                f"malformed property of {test.get('name')!r}: {item!r}"
            )
        name = item["name"]
        if (
            not isinstance(name, str)
            or not name
            or len(name) > MAX_NAME_LENGTH
            or any(ord(ch) < 0x20 or ord(ch) == 0x7F for ch in name)
        ):
            raise QualificationError(f"invalid property name: {name!r}")
        if name in result:
            raise QualificationError(
                f"duplicate property {name} for test {test.get('name')!r}"
            )
        result[name] = item["value"]
    return result


def values(obj: Any) -> list[str]:
    if obj is None:
        return []
    if isinstance(obj, str):
        if obj == "":
            return []
        parts = obj.split(";")
    elif isinstance(obj, list):
        parts = obj
    else:
        raise QualificationError(f"invalid CTest property shape: {obj!r}")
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
    raise QualificationError(f"invalid DISABLED property value: {value!r}")


def _validate_tests(tests: object) -> list[dict[str, Any]]:
    if not isinstance(tests, list) or not tests:
        raise QualificationError(
            "CTest manifest is absent/empty; configure with CFDX_BUILD_TESTS=ON"
        )
    if len(tests) > MAX_TESTS:
        raise QualificationError(f"CTest manifest has too many tests: {len(tests)}")
    seen: set[str] = set()
    for test in tests:
        if not isinstance(test, dict):
            raise QualificationError(f"CTest manifest test is not an object: {test!r}")
        name = _valid_name(test.get("name"))
        if name in seen:
            raise QualificationError("CTest manifest contains duplicate test names")
        seen.add(name)
        properties = props(test)
        for key in _ARRAY_PROPERTIES:
            if key in properties:
                values(properties[key])
        if "DISABLED" in properties:
            _cmake_boolean(properties["DISABLED"])
    return tests


def _validate_build_dir(build_dir: Path, *, require_ctest: bool) -> Path:
    build_dir = Path(build_dir)
    try:
        info = build_dir.lstat()
    except OSError as error:
        raise QualificationError(f"not a build directory: {build_dir}") from error
    if stat.S_ISLNK(info.st_mode) or not stat.S_ISDIR(info.st_mode):
        raise QualificationError(f"not a build directory: {build_dir}")
    if require_ctest:
        testfile = build_dir / "CTestTestfile.cmake"
        try:
            info = testfile.lstat()
        except OSError as error:
            raise QualificationError(
                f"not a CTest build directory: {build_dir}"
            ) from error
        if stat.S_ISLNK(info.st_mode) or not stat.S_ISREG(info.st_mode):
            raise QualificationError(f"not a CTest build directory: {build_dir}")
    return build_dir.absolute()


def read_manifest(
    build_dir: Path, manifest_file: Path | None = None
) -> list[dict[str, Any]]:
    if manifest_file is not None:
        data = _strict_json(
            _read_regular(Path(manifest_file), MAX_MANIFEST_BYTES, "CTest manifest"),
            "CTest manifest",
        )
    else:
        build_dir = _validate_build_dir(build_dir, require_ctest=True)
        try:
            result = subprocess.run(
                ["ctest", "--test-dir", str(build_dir), "--show-only=json-v1"],
                stdin=subprocess.DEVNULL,
                capture_output=True,
                timeout=CTEST_TIMEOUT_SECONDS,
                check=False,
            )
        except subprocess.TimeoutExpired as error:
            raise QualificationError(
                f"ctest --show-only timed out after {CTEST_TIMEOUT_SECONDS:g}s"
            ) from error
        except OSError as error:
            raise QualificationError(
                f"cannot run ctest --show-only: {error}"
            ) from error
        if result.returncode != 0:
            detail = result.stderr.decode("utf-8", errors="replace").strip()[-500:]
            raise QualificationError(
                f"ctest --show-only failed with exit {result.returncode}: {detail}"
            )
        if len(result.stdout) > MAX_MANIFEST_BYTES:
            raise QualificationError("CTest manifest is too large")
        data = _strict_json(result.stdout, "CTest manifest")
    if not isinstance(data, dict) or "tests" not in data:
        raise QualificationError("CTest manifest has no tests list")
    if data.get("kind", "ctestInfo") != "ctestInfo":
        raise QualificationError(
            f"unexpected CTest manifest kind: {data.get('kind')!r}"
        )
    version = data.get("version")
    if version is not None and (
        not isinstance(version, dict)
        or type(version.get("major")) is not int
        or version.get("major") != 1
    ):
        raise QualificationError(f"unsupported CTest manifest version: {version!r}")
    return _validate_tests(data["tests"])


def plan_profile(
    tests: list[dict[str, Any]],
    name: str,
    scope: str,
    catalog: dict[str, dict[str, Any]],
) -> dict[str, Any]:
    if not isinstance(catalog, dict) or name not in catalog:
        raise QualificationError(f"unknown qualification profile {name!r}")
    if scope not in ("quick", "extended"):
        raise QualificationError(f"unknown qualification scope {scope!r}")
    profile = _validate_profile(catalog[name])
    if profile["id"] != name:
        raise QualificationError(f"catalog key/profile id mismatch: {name!r}")
    tests = _validate_tests(tests)
    by_name = {t["name"]: t for t in tests}
    anchor_names = list(profile["quick"])
    if scope == "extended":
        expression = re.compile(profile["extended_regex"])
        primary = set(anchor_names) | {n for n in by_name if expression.search(n)}
        for needed in profile["required_extended"]:
            if needed not in primary:
                raise QualificationError(
                    f"extended profile {name} does not select mandatory {needed}"
                )
        anchor_names.extend(profile["required_extended"])
    else:
        primary = set(anchor_names)

    missing = [n for n in anchor_names if n not in by_name]
    if missing:
        raise QualificationError(
            f"required qualification tests missing from CTest: {missing}"
        )
    if not primary:
        raise QualificationError(f"profile {name} selects no tests")

    setup: dict[str, set[str]] = {}
    cleanup: dict[str, set[str]] = {}
    for t in tests:
        properties = props(t)
        for fixture in values(properties.get("FIXTURES_SETUP")):
            setup.setdefault(fixture, set()).add(t["name"])
        for fixture in values(properties.get("FIXTURES_CLEANUP")):
            cleanup.setdefault(fixture, set()).add(t["name"])

    selected = set(primary)
    pending = list(primary)
    while pending:
        current = pending.pop()
        if current not in by_name:
            raise QualificationError(
                f"qualification prerequisite not registered: {current}"
            )
        p = props(by_name[current])
        if "DISABLED" in p and _cmake_boolean(p["DISABLED"]):
            raise QualificationError(
                f"disabled qualification must not be counted as passing: {current}"
            )
        if scope == "quick" and "long" in values(p.get("LABELS")):
            raise QualificationError(
                f"quick profile {name} includes a long test: {current}"
            )
        required = set(values(p.get("DEPENDS")))
        if current in required:
            raise QualificationError(f"{current} depends on itself")
        for fixture in values(p.get("FIXTURES_REQUIRED")):
            producers = setup.get(fixture, set()) - {current}
            if not producers:
                raise QualificationError(
                    f"{current} requires missing fixture producer: {fixture}"
                )
            required.update(producers)
            # CTest auto-adds fixture cleanup tests to a -R selection; select
            # them explicitly so the plan and the JUnit coverage agree.
            required.update(cleanup.get(fixture, set()))
        for requirement in required:
            if requirement not in by_name:
                raise QualificationError(
                    f"{current} depends on missing test: {requirement}"
                )
            if requirement not in selected:
                selected.add(requirement)
                pending.append(requirement)

    # A DEPENDS cycle among selected tests can never be ordered by CTest.
    graph = {
        n: [d for d in values(props(by_name[n]).get("DEPENDS")) if d in selected]
        for n in selected
    }
    state: dict[str, int] = {}
    for root in sorted(graph):
        if state.get(root, 0) != 0:
            continue
        stack = [(root, iter(graph[root]))]
        state[root] = 1
        while stack:
            node, deps = stack[-1]
            advanced = False
            for dep in deps:
                if state.get(dep) == 1:
                    raise QualificationError(f"CTest DEPENDS cycle involving {dep}")
                if state.get(dep, 0) == 0:
                    state[dep] = 1
                    stack.append((dep, iter(graph[dep])))
                    advanced = True
                    break
            if not advanced:
                state[node] = 2
                stack.pop()

    names = sorted(selected)
    return {
        "schema": 1,
        "profile": name,
        "scope": scope,
        "description": profile["description"],
        "primary_tests": sorted(primary),
        "prerequisites": sorted(selected - primary),
        "selected_tests": names,
        "test_count": len(names),
        "includes_long": any(
            "long" in values(props(by_name[n]).get("LABELS")) for n in names
        ),
        "scope_warning": (
            "CTest profile only; passing does not certify reference physical accuracy. "
            "The total workflow additionally runs wall-distance N128, thermal/E2E, "
            "cross-shard coverage and physical-report gates."
        ),
    }


def _validate_output_dir(directory: Path) -> Path:
    directory = Path(directory).absolute()
    existing = directory
    while not existing.exists() and not existing.is_symlink():
        if existing.parent == existing:
            break
        existing = existing.parent
    # Reject a symlink anywhere in the existing ancestry: plan evidence must
    # land in the directory the caller named, not wherever a link points.
    probe = existing
    while True:
        if probe.is_symlink():
            raise QualificationError(f"output directory traverses a symlink: {probe}")
        if probe.parent == probe:
            break
        probe = probe.parent
    if existing.exists() and not existing.is_dir():
        raise QualificationError(f"output directory is not a directory: {existing}")
    directory.mkdir(parents=True, exist_ok=True)
    if directory.is_symlink() or not directory.is_dir():
        raise QualificationError(f"output directory is not a directory: {directory}")
    return directory


def save_plan(plan: dict[str, Any], directory: Path) -> None:
    if not isinstance(plan, dict):
        raise QualificationError(f"invalid plan: {plan!r}")
    names = plan.get("selected_tests")
    if not isinstance(names, list) or not names:
        raise QualificationError("plan selects no tests")
    for entry in names:
        _valid_name(entry, "selected test")
    if len(names) != len(set(names)):
        raise QualificationError("plan contains duplicate selected tests")
    try:
        plan_text = json.dumps(plan, indent=2) + "\n"
    except (TypeError, ValueError) as error:
        raise QualificationError(f"plan is not JSON serializable: {error}") from error
    directory = _validate_output_dir(directory)
    outputs = {
        "plan.json": plan_text,
        "tests.txt": "\n".join(names) + "\n",
        "tests.regex": "^(" + "|".join(re.escape(n) for n in names) + ")$\n",
    }
    for filename in outputs:
        target = directory / filename
        if target.is_symlink() or (target.exists() and not target.is_file()):
            raise QualificationError(f"plan output is not a regular file: {target}")
    temporaries: list[Path] = []
    try:
        staged: list[tuple[Path, Path]] = []
        for filename, text in outputs.items():
            handle, temp_name = tempfile.mkstemp(dir=directory, prefix=".plan-")
            temporaries.append(Path(temp_name))
            with os.fdopen(handle, "w", encoding="utf-8") as stream:
                stream.write(text)
            staged.append((Path(temp_name), directory / filename))
        for temp_path, target in staged:
            os.replace(temp_path, target)
    except OSError as error:
        raise QualificationError(
            f"cannot write plan in {directory}: {error}"
        ) from error
    finally:
        for temp_path in temporaries:
            temp_path.unlink(missing_ok=True)


def _append_text(path: Path, text: str, what: str) -> None:
    path = Path(path)
    if path.is_symlink() or (path.exists() and not path.is_file()):
        raise QualificationError(f"{what} is not a regular file: {path}")
    parent = path.absolute().parent
    if parent.is_symlink() or not parent.is_dir():
        raise QualificationError(f"{what} parent is not a directory: {parent}")
    try:
        with path.open("a", encoding="utf-8") as stream:
            stream.write(text)
    except OSError as error:
        raise QualificationError(f"cannot append to {what} {path}: {error}") from error


def _summary_append(text: str) -> None:
    path = os.environ.get("GITHUB_STEP_SUMMARY")
    if path:
        _append_text(Path(path), text, "GitHub step summary")


def result_summary(plan: dict[str, Any], mode: str) -> None:
    print(
        f"CFDX {mode}: {plan['profile']} ({plan['scope']}) - {plan['test_count']} CTest tests"
    )
    print(
        f"  primary: {len(plan['primary_tests'])}; prerequisites: {len(plan['prerequisites'])}"
    )
    print(f"  includes long tests: {plan['includes_long']}")
    print(f"  {plan['scope_warning']}")
    for n in plan["selected_tests"]:
        print(f"  - {n}")
    _summary_append(
        f"\n### CFDX qualification: `{plan['profile']}` / `{plan['scope']}`\n\n"
        f"Selected CTest: **{plan['test_count']}** (prerequisites: "
        f"{len(plan['prerequisites'])}, long: "
        f"{'yes' if plan['includes_long'] else 'no'}).\n\n"
        f"> {plan['scope_warning']}\n\n"
    )


def resolve(
    event_name: str,
    event: dict[str, Any],
    manual_profile: str,
    manual_scope: str,
    catalog: dict[str, dict[str, Any]],
) -> tuple[str, str, str]:
    if not isinstance(catalog, dict) or not catalog:
        raise QualificationError("invalid qualification catalog")
    if event_name == "workflow_dispatch":
        if manual_profile not in catalog and manual_profile != "total":
            raise QualificationError(f"unknown manual profile: {manual_profile}")
        if manual_scope not in ("quick", "extended"):
            raise QualificationError(f"invalid manual scope: {manual_scope}")
        return manual_profile, manual_scope, "manual selection"
    if event_name == "pull_request":
        if not isinstance(event, dict):
            raise QualificationError("invalid pull_request event")
        pr = event.get("pull_request")
        if not isinstance(pr, dict) or not isinstance(pr.get("labels"), list):
            raise QualificationError(
                "pull_request event has no labels list; refusing to guess 'none'"
            )
        labels: set[str] = set()
        for item in pr["labels"]:
            if not isinstance(item, dict) or not isinstance(item.get("name"), str):
                raise QualificationError(f"invalid PR label entry: {item!r}")
            labels.add(item["name"])
        active = sorted(labels & {p["label"] for p in catalog.values()})
        if "validation-total" in labels:
            return "none", "none", "full validation owns this PR (validation-total)"
        if len(active) > 1:
            raise QualificationError(
                f"multiple qualification labels; keep one: {active}"
            )
        if not active:
            return "none", "none", "no qualification label on PR"
        return active[0].removeprefix("qualification:"), "extended", "opt-in PR label"
    raise QualificationError(f"unsupported event: {event_name}")


def write_output(name: str, scope: str, reason: str, output: Path | None) -> None:
    if not isinstance(name, str) or not _PROFILE_ID_RE.fullmatch(name):
        raise QualificationError(f"invalid profile name for output: {name!r}")
    if scope not in ("quick", "extended", "none"):
        raise QualificationError(f"invalid scope for output: {scope!r}")
    if not isinstance(reason, str) or any(
        ord(c) < 0x20 or ord(c) == 0x7F for c in reason
    ):
        raise QualificationError(f"invalid resolution reason: {reason!r}")
    print(f"CFDX profile resolution: {name} / {scope} ({reason})")
    if output:
        _append_text(Path(output), f"profile={name}\nscope={scope}\n", "GitHub output")
    _summary_append(
        f"\nCFDX qualification activation: **{name}** ({scope}) - {reason}.\n"
    )


_OPTIONS = (
    "--catalog",
    "--tsv",
    "--event-name",
    "--event-file",
    "--manual-profile",
    "--manual-scope",
    "--github-output",
    "--profile",
    "--scope",
    "--build-dir",
    "--output-dir",
    "--parallel",
    "--manifest",
)


def _reject_duplicate_options(argv: list[str]) -> None:
    for option in _OPTIONS:
        count = sum(
            1 for token in argv if token == option or token.startswith(option + "=")
        )
        if count > 1:
            raise QualificationError(f"{option} may be given only once")


def _parse_parallel(raw: str | None) -> int:
    if raw is None:
        return 3
    if not _PARALLEL_RE.fullmatch(raw) or int(raw) > MAX_PARALLEL:
        raise QualificationError(
            f"parallel must be an integer in [1, {MAX_PARALLEL}]: {raw!r}"
        )
    return int(raw)


def _status_code(status: int) -> int:
    if status == 0:
        return 0
    if status < 0:  # killed by a signal
        return 1
    return min(status, 255)


def cli(argv: list[str] | None = None) -> int:
    argv = list(sys.argv[1:] if argv is None else argv)
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    parser.add_argument("--catalog", type=Path, default=CATALOG)
    sub = parser.add_subparsers(dest="command", required=True)
    sub.add_parser(
        "list",
        help="list available qualification profiles and PR labels",
        allow_abbrev=False,
    )
    labels = sub.add_parser(
        "labels", help="emit labels for one-time GitHub setup", allow_abbrev=False
    )
    labels.add_argument(
        "--tsv", action="store_true", help="name, description TSV for gh label create"
    )
    res = sub.add_parser(
        "resolve",
        help="resolve manual dispatch or PR qualification label",
        allow_abbrev=False,
    )
    res.add_argument("--event-name", required=True)
    res.add_argument("--event-file", type=Path)
    res.add_argument("--manual-profile", default="naca")
    res.add_argument("--manual-scope", default="quick")
    res.add_argument("--github-output", type=Path)
    for kind in ("plan", "build", "run"):
        p = sub.add_parser(kind, allow_abbrev=False)
        p.add_argument("--profile", required=True)
        p.add_argument("--scope", choices=("quick", "extended"), default="quick")
        p.add_argument("--build-dir", type=Path, required=True)
        p.add_argument("--output-dir", type=Path)
        p.add_argument("--parallel", default=None)
        p.add_argument("--manifest", type=Path, help="offline planning/tests only")
    args = parser.parse_args(argv)
    try:
        _reject_duplicate_options(argv)
        catalog = read_catalog(args.catalog)
        if args.command == "list":
            print("CFDX qualification profiles (quick / extended CTest):")
            for name, profile in catalog.items():
                print(f"  {name:14s} {profile['label']:30s} {profile['description']}")
            print(
                "  total          validation-total               entire canonical CI workflow"
            )
            print("Note: extended CTest is not the total physical qualification.")
            return 0
        if args.command == "labels":
            for profile in catalog.values():
                if args.tsv:
                    print(profile["label"] + "\t" + profile["description"])
                else:
                    print(profile["label"])
            return 0
        if args.command == "resolve":
            if args.event_name == "pull_request" and not args.event_file:
                raise QualificationError(
                    "pull_request resolution requires --event-file"
                )
            event = (
                _strict_json(
                    _read_regular(args.event_file, MAX_EVENT_BYTES, "event file"),
                    "event file",
                )
                if args.event_file
                else {}
            )
            if not isinstance(event, dict):
                raise QualificationError("event file is not a JSON object")
            name, scope, reason = resolve(
                args.event_name,
                event,
                args.manual_profile,
                args.manual_scope,
                catalog,
            )
            write_output(name, scope, reason, args.github_output)
            return 0
        if args.profile == "total":
            raise QualificationError(
                "total must run via cfdx-validation.yml, not a partial CTest selection"
            )
        if args.profile not in catalog:
            raise QualificationError(f"unknown qualification profile {args.profile!r}")
        if args.command == "plan" and args.parallel is not None:
            raise QualificationError("--parallel is meaningless for plan")
        if args.command == "build" and args.manifest:
            raise QualificationError("--manifest is meaningless for build")
        if args.command == "build" and args.output_dir:
            raise QualificationError("--output-dir is meaningless for build")
        if args.command == "run" and args.manifest:
            raise QualificationError(
                "--manifest is for offline planning only, not execution"
            )
        parallel = _parse_parallel(args.parallel)
        build_dir = (
            _validate_build_dir(
                args.build_dir,
                require_ctest=args.command == "plan" and not args.manifest,
            )
            if not (args.command == "plan" and args.manifest)
            else args.build_dir.absolute()
        )
        out = (
            args.output_dir.absolute()
            if args.output_dir
            else build_dir / "qualification" / f"{args.profile}-{args.scope}"
        )
        if args.command == "build":
            # Quick mode intentionally builds only listed executables; extended
            # mode builds everything because some Python tests launch other tools.
            command = [
                "cmake",
                "--build",
                str(build_dir),
                "--parallel",
                str(parallel),
            ]
            if args.scope == "quick":
                command += ["--target", *catalog[args.profile]["quick_targets"]]
            print("Build: " + " ".join(command), flush=True)
            return _status_code(subprocess.call(command))
        tests = read_manifest(build_dir, args.manifest)
        plan = plan_profile(tests, args.profile, args.scope, catalog)
        save_plan(plan, out)
        result_summary(plan, args.command)
        if args.command == "plan":
            return 0
        junit = out / "ctest.xml"
        timing = out / "timings.json"
        # This invocation owns these generated outputs. An interrupted or
        # empty rerun must not inherit successful evidence from a prior run.
        for evidence in (junit, timing):
            if evidence.is_symlink() or evidence.is_file():
                evidence.unlink()
            elif evidence.exists():
                raise QualificationError(
                    f"evidence path is not a regular file: {evidence}"
                )
        command = [
            "ctest",
            "--test-dir",
            str(build_dir),
            "-R",
            "^(" + "|".join(re.escape(n) for n in plan["selected_tests"]) + ")$",
            "--no-tests=error",
            "--parallel",
            str(parallel),
            "--output-on-failure",
            "--output-junit",
            str(junit),
        ]
        print("Execute selected CTest tests with JUnit evidence", flush=True)
        status = subprocess.call(command)
        # Always validate evidence even when CTest failed or crashed; the
        # original exit status remains authoritative and is never hidden.
        if timing.is_symlink():
            timing.unlink()
        elif timing.exists() and not timing.is_file():
            print(
                f"QUALIFICATION FAIL: ctest={status} coverage=evidence-path",
                file=sys.stderr,
            )
            return 1
        coverage = subprocess.call(
            [
                sys.executable,
                str(HERE / "ctest_timings.py"),
                str(junit),
                "--require-names-file",
                str(out / "tests.txt"),
                "--output",
                str(timing),
            ]
        )
        if status != 0 or coverage != 0:
            print(
                f"QUALIFICATION FAIL: ctest={status} coverage={coverage}",
                file=sys.stderr,
            )
            return 1
        print(f"QUALIFICATION PASS (CTest scope only): {args.profile} / {args.scope}")
        return 0
    except (QualificationError, OSError) as exc:
        print(f"CFDX qualification FAIL-CLOSED: {exc}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    raise SystemExit(cli())
