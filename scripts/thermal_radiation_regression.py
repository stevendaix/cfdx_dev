#!/usr/bin/env python3
"""Run and summarize the complete CFDX thermal/radiation regression campaign."""

from __future__ import annotations

import argparse
import json
import re
import subprocess
from pathlib import Path

SUITES = [
    ("thermophysical_models", "test_thermophysical_models_vv"),
    ("thermal_solver", "test_thermal_vv"),
    ("radiation_solver", "test_radiation_vv"),
    ("s2s_radiation", "test_s2s_radiation_vv"),
    ("model_matrix", "test_thermal_radiation_model_matrix"),
    ("regression_core", "test_thermal_radiation_regression"),
    ("thermal_challenge", "test_thermal_challenge_vv"),
]
RESULT_RE = re.compile(
    r"^[ \t]*Results:[ \t]+([0-9]+) passed, ([0-9]+) failed[ \t]*$", re.MULTILINE
)
CASE_RE = re.compile(r"^[ \t]*(PASS|FAIL):[ \t]+(\S[^\r\n]*)$", re.MULTILINE)
CASE_PREFIX_RE = re.compile(r"^[ \t]*(?:PASS|FAIL):", re.MULTILINE)
RESULT_PREFIX_RE = re.compile(r"^[ \t]*Results:", re.MULTILINE)
MARKER_RE = re.compile(
    r"^(?:THERMAL_RESIDUAL|RADIATION_RESIDUAL|THERMAL_RADIATION_RESIDUAL|"
    r"THERMAL_CHALLENGE|THERMAL_POWER_STUDY|RADIATION_EQUILIBRIUM):.*$",
    re.MULTILINE,
)
REG_RE = re.compile(r"^THERMAL_RADIATION_REGRESSION:.*$", re.MULTILINE)

REQUIRED = {
    "thermophysical_models": ("THERMAL_RESIDUAL:",),
    "thermal_solver": ("THERMAL_RESIDUAL:",),
    "radiation_solver": ("RADIATION_RESIDUAL:",),
    "s2s_radiation": ("RADIATION_RESIDUAL:",),
    "model_matrix": ("THERMAL_RESIDUAL:", "RADIATION_RESIDUAL:"),
    "regression_core": ("THERMAL_RADIATION_REGRESSION:",),
    "thermal_challenge": (
        "THERMAL_CHALLENGE:",
        "THERMAL_POWER_STUDY:",
        "THERMAL_RESIDUAL:",
        "THERMAL_RADIATION_RESIDUAL:",
        "RADIATION_RESIDUAL:",
        "RADIATION_EQUILIBRIUM:",
    ),
}


def run_suite(build_dir, name, executable, log_dir):
    exe = build_dir / executable
    log = log_dir / (name + ".log")
    if not exe.exists():
        log.write_text("ERROR: missing executable " + str(exe) + "\n", encoding="utf-8")
        return {
            "suite": name,
            "returncode": 127,
            "passed": 0,
            "failed": 1,
            "markers": [],
            "log": str(log),
            "error": "missing executable",
        }
    try:
        # Keep the existing working-directory convention, but make the
        # executable path independent of that directory for nested builds.
        p = subprocess.run(
            [str(exe.absolute())],
            cwd=build_dir.parent,
            text=True,
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            check=False,
        )
    except OSError as exc:
        # A failed launch is evidence of a failed suite, not a reason to
        # discard the report for the other suites.
        log.write_text(f"ERROR: cannot launch {exe}: {exc}\n", encoding="utf-8")
        return {
            "suite": name,
            "returncode": 126,
            "passed": 0,
            "failed": 1,
            "summary_verified": False,
            "cases": [],
            "markers": [],
            "log": str(log),
            "error": "cannot launch executable",
        }
    log.write_text(p.stdout, encoding="utf-8")
    summaries = list(RESULT_RE.finditer(p.stdout))
    cases = list(CASE_RE.finditer(p.stdout))
    pass_cases = [m.group(2) for m in cases if m.group(1) == "PASS"]
    fail_cases = [m.group(2) for m in cases if m.group(1) == "FAIL"]
    passed = len(pass_cases)
    failed = len(fail_cases)
    summary_verified = (
        len(summaries) == 1
        and len(RESULT_PREFIX_RE.findall(p.stdout)) == 1
        and len(CASE_PREFIX_RE.findall(p.stdout)) == len(cases)
        and passed > 0
        and all(m.end() <= summaries[0].start() for m in cases)
        and tuple(map(int, summaries[0].groups())) == (passed, failed)
    )
    return {
        "suite": name,
        "returncode": p.returncode,
        "passed": passed,
        "failed": failed,
        "summary_verified": summary_verified,
        "cases": pass_cases + ["FAIL: " + x for x in fail_cases],
        "markers": MARKER_RE.findall(p.stdout) + REG_RE.findall(p.stdout),
        "log": str(log),
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--build-dir", type=Path, required=True)
    ap.add_argument("--output-dir", type=Path, required=True)
    a = ap.parse_args()
    a.output_dir.mkdir(parents=True, exist_ok=True)
    results = [run_suite(a.build_dir, n, e, a.output_dir) for n, e in SUITES]
    for r in results:
        required = REQUIRED[r["suite"]]
        r["missing_markers"] = [
            x for x in required if not any(m.startswith(x) for m in r["markers"])
        ]
        r["status"] = (
            "PASS"
            if r["returncode"] == 0
            and r["failed"] == 0
            and r.get("summary_verified", False)
            and not r["missing_markers"]
            else "FAIL"
        )
    status = "PASS" if all(r["status"] == "PASS" for r in results) else "FAIL"
    summary = {
        "status": status,
        "suite_count": len(results),
        "total_passed": sum(r["passed"] for r in results),
        "total_failed": sum(r["failed"] for r in results),
        "suites": results,
        "policy": {
            "analytical_oracles_are_executable_gates": True,
            "solver_returncode_must_be_zero": True,
            "required_diagnostics_must_be_present": True,
            "native_summary_must_match_case_records": True,
            "historical_baseline_not_assumed": True,
        },
    }
    (a.output_dir / "thermal-radiation-regression.json").write_text(
        json.dumps(summary, indent=2) + "\n", encoding="utf-8"
    )
    lines = [
        "# CFDX Thermal/Radiation Regression Report",
        "",
        "**Status:** " + status,
        "**Suites:** " + str(len(results)),
        "**Cases passed:** " + str(summary["total_passed"]),
        "**Cases failed:** " + str(summary["total_failed"]),
        "",
        "| Suite | Status | Passed | Failed | Missing diagnostics |",
        "|---|---|---:|---:|---|",
    ]
    for r in results:
        lines.append(
            "| "
            + r["suite"]
            + " | "
            + r["status"]
            + " | "
            + str(r["passed"])
            + " | "
            + str(r["failed"])
            + " | "
            + (", ".join(r["missing_markers"]) or "none")
            + " |"
        )
    lines += ["", "## Residual / balance diagnostics", ""]
    for r in results:
        lines.append("### " + r["suite"])
        if r["markers"]:
            lines.extend("- " + m for m in r["markers"])
        else:
            lines.append("- none")
    lines += [
        "",
        "## Gate",
        "",
        "FAIL = non-zero executable, failed test case, incomplete summary, or missing diagnostics.",
        "Analytical expectations remain inside the executable tests; no historical numerical baseline is assumed.",
    ]
    (a.output_dir / "thermal-radiation-regression.md").write_text(
        "\n".join(lines) + "\n", encoding="utf-8"
    )
    print(
        "THERMAL_RADIATION_REGRESSION: status="
        + status
        + " suites="
        + str(len(results))
        + " passed="
        + str(summary["total_passed"])
        + " failed="
        + str(summary["total_failed"])
    )
    for r in results:
        print(
            "THERMAL_RADIATION_REGRESSION: suite="
            + r["suite"]
            + " status="
            + r["status"]
            + " passed="
            + str(r["passed"])
            + " failed="
            + str(r["failed"])
        )
    return 0 if status == "PASS" else 1


if __name__ == "__main__":
    raise SystemExit(main())
