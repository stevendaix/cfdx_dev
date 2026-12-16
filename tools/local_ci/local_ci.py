"""Local CFDX preflight; never a substitute for protected merge checks."""

from __future__ import annotations

import argparse
import fcntl
import json
import os
import re
import signal
import subprocess
import sys
import time
from pathlib import Path

PROFILES = ("knowledge", "policy", "release", "sanitizers")


def suite(root, directory, pattern):
    if not any((root / directory).glob(pattern)):
        raise ValueError(f"missing test suite: {directory}/{pattern}")
    return [
        sys.executable,
        "-m",
        "unittest",
        "discover",
        "-s",
        directory,
        "-p",
        pattern,
        "-v",
    ]


def plan(root, build, profile, jobs, changed):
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
                    str(build / "local-ci.xml"),
                ],
            ]
        )
    else:
        raise ValueError("unknown profile")
    return commands


def git(root, *args):
    return subprocess.check_output(["git", "-C", str(root), *args], text=True)


def snapshot(root):
    return (
        git(root, "rev-parse", "HEAD").strip(),
        git(root, "status", "--porcelain", "--untracked-files=all"),
    )


def execute(root, commands, timeout):
    results = []
    env = dict(
        os.environ,
        ASAN_OPTIONS="detect_leaks=1:halt_on_error=1",
        UBSAN_OPTIONS="halt_on_error=1",
    )
    for cmd in commands:
        started = time.monotonic()
        print("+", repr(cmd), flush=True)
        try:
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


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("profile", choices=PROFILES)
    parser.add_argument("--root", type=Path, default=Path(__file__).resolve().parents[2])
    parser.add_argument("--base", required=True, help="local baseline commit/ref")
    parser.add_argument("--work-dir", required=True, type=Path, help="external workspace")
    parser.add_argument("--jobs", type=int, default=2)
    parser.add_argument("--timeout", type=int, default=1800, help="per command seconds")
    parser.add_argument("--plan", action="store_true", help="print commands only")
    args = parser.parse_args()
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
        parser.error("commit changes locally before generating SHA-bound evidence")
    base = git(root, "rev-parse", "--verify", args.base + "^{commit}").strip()
    if not re.fullmatch(r"[0-9a-f]{40,64}", base):
        parser.error("invalid baseline SHA")
    changed = git(
        root, "diff", "--name-only", "--no-renames", "-z", base + "..." + head, "--"
    ).split("\0")
    commands = plan(root, work / args.profile, args.profile, args.jobs, changed)
    if args.plan:
        print(json.dumps({"status": "PLAN_ONLY", "commands": commands}, indent=2))
        return 0
    work.mkdir(parents=True, exist_ok=True)
    with (work / ".local-ci.lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        if snapshot(root) != (head, ""):
            parser.error("checkout changed while preparing run")
        report = work / f"{head}-{args.profile}-{time.time_ns()}.json"
        results = execute(root, commands, args.timeout)
        unchanged = snapshot(root) == (head, "")
        passed = (
            unchanged
            and len(results) == len(commands)
            and all(r["exit_code"] == 0 for r in results)
        )
        evidence = {
            "schema": 1,
            "kind": "local_preflight_only",
            "head": head,
            "base": base,
            "profile": args.profile,
            "status": "PASS" if passed else "FAIL",
            "source_unchanged": unchanged,
            "steps": results,
            "expected_steps": len(commands),
        }
        with report.open("x", encoding="utf-8") as file:
            json.dump(evidence, file, indent=2)
        print(report)
    return 0 if passed else 1


if __name__ == "__main__":
    raise SystemExit(main())
