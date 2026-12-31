"""Local CFDX preflight; never a substitute for protected merge checks."""

from __future__ import annotations

import argparse
import fcntl
import hashlib
import json
import math
import os
import re
import shutil
import signal
import subprocess
import sys
import tempfile
import time
import xml.etree.ElementTree as ET
from pathlib import Path

PROFILES = ("knowledge", "policy", "release", "sanitizers", "targeted")


def suite(root, directory, pattern):
    if not any((root / directory).glob(pattern)):
        raise ValueError(f"missing test suite: {directory}/{pattern}")
    return [
        sys.executable,
        str(Path(__file__).with_name("strict_unittest.py")),
        directory,
        pattern,
    ]


def compiler_cache_flags():
    launcher = shutil.which("ccache") or ""
    return [
        f"-DCMAKE_{language}_COMPILER_LAUNCHER={launcher}" for language in ("C", "CXX")
    ]


def plan(root, build, profile, jobs, changed, args=None, evidence=None):
    py = [p for p in changed if p.endswith(".py") and (root / p).is_file()]
    commands = []
    if py:
        commands.extend(
            [
                ["ruff", "check", "--", *py],
                ["ruff", "format", "--check", "--", *py],
            ]
        )
    if profile == "knowledge":
        commands.append(suite(root, "tools/knowledge", "test_*.py"))
        if (root / ".ai/mcp/test_knowledge_server.py").is_file():
            commands.append([sys.executable, ".ai/mcp/test_knowledge_server.py"])
    elif profile == "policy":
        commands.append([sys.executable, "scripts/ci/ci_policy.py"])
        for pattern in ("test_ctest_*.py", "test_ci_*.py"):
            commands.append(suite(root, "tests/python", pattern))
    elif profile in ("release", "sanitizers"):
        kind = "Release" if profile == "release" else "DebugSanitizers"
        excluded = (
            "long" if profile == "release" else "long|benchmark|campaign|sanitizer-slow"
        )
        commands.extend(
            [
                [
                    "cmake",
                    "-S",
                    str(root),
                    "-B",
                    str(build),
                    "-G",
                    "Ninja",
                    f"-DCMAKE_BUILD_TYPE={kind}",
                    "-DCFDX_BUILD_TESTS=ON",
                    "-DCFDX_ENABLE_LONG_VALIDATION=OFF",
                    f"-DCMAKE_UNITY_BUILD={'ON' if profile == 'sanitizers' else 'OFF'}",
                    *compiler_cache_flags(),
                ],
                ["cmake", "--build", str(build), "--parallel", str(jobs)],
                [
                    "ctest",
                    "--test-dir",
                    str(build),
                    "-LE",
                    excluded,
                    "--output-on-failure",
                    "--no-tests=error",
                    "--parallel",
                    str(jobs),
                    "--output-junit",
                    str(evidence / "ctest.xml"),
                ],
            ]
        )
    elif profile == "targeted":
        commands.extend(targeted_plan(root, build, evidence, args))
    else:
        raise ValueError("unknown profile")
    return commands


def targeted_plan(root, build, evidence, args):
    """Use the existing domain catalog or explicit targets and CTest names."""
    mpi = args.mpi
    configure = [
        "cmake",
        "-S",
        str(root),
        "-B",
        str(build),
        "-G",
        "Ninja",
        "-DCMAKE_BUILD_TYPE=Release",
        "-DCFDX_BUILD_TESTS=ON",
        "-DCFDX_ENABLE_LONG_VALIDATION=ON",
        "-DCFDX_BUILD_PYTHON=OFF",
        f"-DCFDX_ENABLE_MPI={mpi}",
        f"-DCFDX_ENABLE_PARALLEL_HDF5={mpi}",
        f"-DCFDX_USE_HDF5_SERIAL={'OFF' if mpi == 'ON' else 'ON'}",
        "-DCMAKE_EXPORT_COMPILE_COMMANDS=ON",
        "-DCMAKE_UNITY_BUILD=OFF",
        f"-DPython3_EXECUTABLE={sys.executable}",
        *compiler_cache_flags(),
    ]
    commands = [configure]
    if args.domain:
        for step in ("plan", "build", "run"):
            commands.append(
                [
                    sys.executable,
                    "scripts/ci/qualification.py",
                    step,
                    "--profile",
                    args.domain,
                    "--scope",
                    args.scope,
                    "--build-dir",
                    str(build),
                    "--output-dir",
                    str(evidence),
                    "--parallel",
                    str(args.jobs),
                ]
            )
        return commands
    regex = "^(" + "|".join(map(re.escape, args.test)) + ")$"
    junit = evidence / "ctest.xml"
    commands.extend(
        [
            [
                "cmake",
                "--build",
                str(build),
                "--parallel",
                str(args.jobs),
                "--target",
                *args.target,
            ],
            [
                "ctest",
                "--test-dir",
                str(build),
                "-R",
                regex,
                "--no-tests=error",
                "--output-on-failure",
                "--parallel",
                str(args.jobs),
                "--output-junit",
                str(junit),
            ],
            [
                sys.executable,
                "scripts/ci/ctest_timings.py",
                str(junit),
                "--require-names-file",
                str(evidence / "tests.txt"),
                "--output",
                str(evidence / "timings.json"),
            ],
        ]
    )
    return commands


def git(root, *args):
    return subprocess.check_output(["git", "-C", str(root), *args], text=True)


def snapshot(root):
    # A clean porcelain status is insufficient if tracked paths are marked
    # assume-unchanged or skip-worktree (including sparse checkouts).
    status = git(
        root,
        "status",
        "--porcelain",
        "--untracked-files=all",
        "--ignore-submodules=none",
    )
    entries = git(root, "ls-files", "-v", "-z").split("\0")
    hidden = [
        entry for entry in entries if entry and (entry[0].islower() or entry[0] == "S")
    ]
    if hidden:
        status += f"Git index hides {len(hidden)} tracked paths\n"
    return git(root, "rev-parse", "HEAD").strip(), status


def execute(root, commands, timeout, inventory=None):
    # CPython can reuse ignored bytecode across clean commits with identical
    # source size and mtime. A per-run prefix isolates reads as well as writes.
    with tempfile.TemporaryDirectory(prefix="cfdx-local-ci-") as pycache:
        return _execute(root, commands, timeout, pycache, inventory)


def _execute(root, commands, timeout, pycache, inventory=None):
    results = []
    env = dict(
        os.environ,
        PYTHONPYCACHEPREFIX=pycache,
        ASAN_OPTIONS="detect_leaks=1:halt_on_error=1",
        UBSAN_OPTIONS="halt_on_error=1",
    )
    for cmd in commands:
        started = time.monotonic()
        print("+", repr(cmd), flush=True)
        try:
            if inventory is not None and cmd[0] == "ctest" and "--output-junit" in cmd:
                build, profile, selection_path = inventory
                native_inventory(root, build, profile, timeout, selection_path)
            with subprocess.Popen(
                cmd, cwd=root, env=env, start_new_session=True
            ) as proc:
                try:
                    code = proc.wait(timeout=timeout)
                except subprocess.TimeoutExpired:
                    os.killpg(proc.pid, signal.SIGKILL)
                    proc.wait()
                    code = 124
                except KeyboardInterrupt:
                    os.killpg(proc.pid, signal.SIGKILL)
                    proc.wait()
                    raise
        except OSError:
            code = 127
        except subprocess.TimeoutExpired:
            code = 124
        except (ValueError, subprocess.SubprocessError):
            code = 1
        results.append(
            {
                "command": cmd,
                "exit_code": code,
                "seconds": round(time.monotonic() - started, 3),
            }
        )
        if code:
            break
    return results


def native_inventory(root, build, profile, timeout, path):
    """Record the exact CTest selection, including disabled/skipped cases."""
    excluded = (
        "long" if profile == "release" else "long|benchmark|campaign|sanitizer-slow"
    )
    result = subprocess.run(
        ["ctest", "--test-dir", str(build), "-LE", excluded, "--show-only=json-v1"],
        cwd=root,
        capture_output=True,
        check=True,
        timeout=timeout,
    )
    names = inventory_names(result.stdout)
    path.write_bytes(result.stdout)
    return names


def inventory_names(content):
    document = json.loads(content)
    if not isinstance(document, dict) or document.get("kind") != "ctestInfo":
        raise ValueError("unexpected CTest inventory")
    tests = document.get("tests")
    if not isinstance(tests, list) or not tests:
        raise ValueError("missing CTest selection")
    names = set()
    for test in tests:
        name = test.get("name") if isinstance(test, dict) else None
        if not isinstance(name, str) or not name.strip() or name in names:
            raise ValueError("invalid or duplicate CTest inventory name")
        names.add(name)
    return names


def native_evidence(path, expected_names=None):
    """Count executed CTest cases only from structurally consistent evidence."""
    try:
        root = ET.parse(path).getroot()
    except (OSError, ET.ParseError) as exc:
        return {"error": str(exc)}
    counts = {"passed": 0, "skipped": 0, "invalid": 0}
    suites = [root] if root.tag == "testsuite" else root.findall("testsuite")
    if root.tag not in ("testsuite", "testsuites") or not suites:
        return {**counts, "invalid": 1}
    cases = [case for suite in suites for case in suite.findall("testcase")]
    if cases != root.findall(".//testcase"):
        return {**counts, "invalid": 1}
    names = set()
    terminal_tags = {"failure", "error", "skipped"}
    direct_markers = {
        child for case in cases for child in case if child.tag in terminal_tags
    }
    if any(
        element.tag in terminal_tags and element not in direct_markers
        for element in root.iter()
    ):
        counts["invalid"] += 1

    def check_counts(element, observed):
        for key, actual in observed.items():
            value = element.get(key)
            if value is not None and (
                not re.fullmatch(r"[0-9]+", value)
                or (value.lstrip("0") or "0") != str(actual)
            ):
                counts["invalid"] += 1

    def elapsed_valid(element):
        try:
            seconds = float(element.get("time", "0"))
        except ValueError:
            return False
        return math.isfinite(seconds) and seconds >= 0

    totals = {"tests": 0, "failures": 0, "errors": 0, "skipped": 0, "disabled": 0}
    for suite in suites:
        observed = {"tests": 0, "failures": 0, "errors": 0, "skipped": 0, "disabled": 0}
        if not elapsed_valid(suite):
            counts["invalid"] += 1
        for case in suite.findall("testcase"):
            observed["tests"] += 1
            name = case.get("name", "")
            state = case.get("status")
            failed = case.find("failure") is not None
            error = case.find("error") is not None
            skip_markers = case.findall("skipped")
            skipped = bool(skip_markers)
            if len(skip_markers) > 1 or (skipped and state != "notrun"):
                counts["invalid"] += 1
            if failed:
                observed["failures"] += 1
            if error:
                observed["errors"] += 1
            if state == "disabled":
                observed["disabled"] += 1
            elif state == "notrun" or skipped:
                observed["skipped"] += 1
            if (
                not name.strip()
                or name in names
                or not elapsed_valid(case)
                or failed
                or error
            ):
                counts["invalid"] += 1
            elif state in ("notrun", "disabled") or skipped:
                counts["skipped"] += 1
            elif state == "run":
                counts["passed"] += 1
            else:
                counts["invalid"] += 1
            names.add(name)
        check_counts(suite, observed)
        for key, value in observed.items():
            totals[key] += value
    if root.tag == "testsuites":
        check_counts(root, totals)
        if not elapsed_valid(root):
            counts["invalid"] += 1
    if expected_names is not None:
        missing = expected_names - names
        extra = names - expected_names
        counts.update(
            inventory_count=len(expected_names),
            missing_count=len(missing),
            extra_count=len(extra),
        )
        counts["invalid"] += len(missing) + len(extra)
    return counts


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("profile", choices=PROFILES)
    parser.add_argument(
        "--root", type=Path, default=Path(__file__).resolve().parents[2]
    )
    parser.add_argument("--base", required=True, help="local baseline commit/ref")
    parser.add_argument(
        "--work-dir", required=True, type=Path, help="external workspace"
    )
    parser.add_argument("--jobs", type=int, default=2)
    parser.add_argument("--timeout", type=int, default=1800, help="per command seconds")
    parser.add_argument("--plan", action="store_true", help="print commands only")
    parser.add_argument("--domain", help="existing CFDX qualification profile")
    parser.add_argument("--scope", choices=("quick", "extended"), default="quick")
    parser.add_argument("--target", action="append")
    parser.add_argument("--test", action="append")
    parser.add_argument("--mpi", choices=("ON", "OFF"), default="ON")
    args = parser.parse_args()
    if args.profile == "targeted":
        if args.domain == "total":
            parser.error("total remains the canonical validation workflow")
        if args.domain:
            if args.target or args.test:
                parser.error("choose a domain OR explicit targets and test names")
        elif not args.target or not args.test or args.scope != "quick":
            parser.error(
                "targeted requires a domain or targets plus tests in quick scope"
            )
        for names in (args.target or [], args.test or []):
            if len(set(names)) != len(names) or any(
                not re.fullmatch(r"[A-Za-z0-9_][A-Za-z0-9_.+-]*", n) for n in names
            ):
                parser.error("duplicate or invalid target/test name")
    elif (
        args.domain
        or args.target
        or args.test
        or args.scope != "quick"
        or args.mpi != "ON"
    ):
        parser.error("domain/target/test/scope/mpi options require targeted profile")
    root = args.root.resolve()
    work = args.work_dir.resolve()
    if not 1 <= args.jobs <= 16 or not 1 <= args.timeout <= 14400:
        parser.error("invalid jobs/timeout")
    if work == root or root in work.parents:
        parser.error("work directory must be outside repository")
    if args.base.startswith("-"):
        parser.error("invalid baseline ref")
    if Path(git(root, "rev-parse", "--show-toplevel").strip()).resolve() != root:
        parser.error("root must be the repository root")
    head, dirty = snapshot(root)
    if dirty:
        parser.error(
            "full clean checkout required for SHA-bound evidence; commit changes "
            "and clear index flags that hide tracked files"
        )
    base = git(root, "rev-parse", "--verify", args.base + "^{commit}").strip()
    if not re.fullmatch(r"[0-9a-f]{40,64}", base):
        parser.error("invalid baseline SHA")
    changed = git(
        root, "diff", "--name-only", "--no-renames", "-z", base + "..." + head, "--"
    ).split("\0")
    run_id = f"{head}-{args.profile}-{time.time_ns()}"
    artifact_dir = work / run_id
    # Ninja can reuse stale objects if restored source mtimes are unchanged.
    # Bind compiled build trees to the checkout path and exact source commit.
    checkout_key = hashlib.sha256(os.fsencode(root)).hexdigest()[:16]
    profile_key = args.profile
    if profile_key == "targeted":
        profile_key = f"targeted-mpi-{args.mpi.lower()}"
    build = work / "builds" / checkout_key / head / profile_key
    commands = plan(root, build, args.profile, args.jobs, changed, args, artifact_dir)
    if args.plan:
        print(json.dumps({"status": "PLAN_ONLY", "commands": commands}, indent=2))
        return 0
    work.mkdir(parents=True, exist_ok=True)
    with (work / ".local-ci.lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        if snapshot(root) != (head, ""):
            parser.error("checkout changed while preparing run")
        artifact_dir.mkdir()
        if args.test:
            (artifact_dir / "tests.txt").write_text(
                "\n".join(args.test) + "\n", encoding="utf-8"
            )
        report = work / (run_id + ".json")
        selection_path = artifact_dir / "ctest-selection.json"
        inventory = (
            (build, args.profile, selection_path)
            if args.profile in ("release", "sanitizers")
            else None
        )
        results = execute(root, commands, args.timeout, inventory)
        unchanged = snapshot(root) == (head, "")
        passed = (
            unchanged
            and len(results) == len(commands)
            and all(r["exit_code"] == 0 for r in results)
        )
        native = None
        if args.profile in ("release", "sanitizers"):
            if passed:
                try:
                    names = inventory_names(selection_path.read_bytes())
                    native = native_evidence(artifact_dir / "ctest.xml", names)
                except (OSError, ValueError, subprocess.SubprocessError) as error:
                    native = {"error": type(error).__name__, "inventory_valid": False}
                unchanged = snapshot(root) == (head, "")
            else:
                native = native_evidence(artifact_dir / "ctest.xml")
            passed = (
                passed
                and unchanged
                and native.get("passed", 0) > 0
                and not native["invalid"]
            )
        evidence = {
            "schema": 1,
            "kind": "local_preflight_only",
            "head": head,
            "base": base,
            "profile": args.profile,
            "domain": args.domain,
            "scope": args.scope,
            "targets": args.target,
            "tests": args.test,
            "mpi": args.mpi if args.profile == "targeted" else None,
            "artifacts": str(artifact_dir),
            "status": "PASS" if passed else "FAIL",
            "source_unchanged": unchanged,
            "native_evidence": native,
            "steps": results,
            "expected_steps": len(commands),
        }
        with report.open("x", encoding="utf-8") as file:
            json.dump(evidence, file, indent=2)
        print(report)
    return 0 if passed else 1


if __name__ == "__main__":
    raise SystemExit(main())
