#!/usr/bin/env python3
"""Run and summarize the complete CFDX thermal/radiation regression campaign."""

from __future__ import annotations

import argparse
import json
import re
import subprocess
from collections import Counter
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


# Required native case identities from the existing 52-case campaign.
# New unique cases may be added; removing or renaming an existing
# qualified case requires an explicit review of this registry.
REQUIRED_CASES = {
    "thermophysical_models": (
        "thermophysical_vv_analytic_linear",
        "thermophysical_vv_table_exact_linear",
        "boussinesq_validity_vv",
        "hybrid_shielding_vv",
    ),
    "thermal_solver": (
        "thermal_1d_conduction_linear_profile",
        "thermal_uniform_generation_conduction_balance",
        "thermal_convection_transports_enthalpy",
    ),
    "radiation_solver": (
        "radiation_p1_isothermal_cavity_exact_equilibrium",
        "radiation_gray_surface_exchange_analytic",
        "radiation_diffuse_gray_reflection_identity",
        "radiation_p1_source_has_full_solid_angle",
        "radiation_p1_helper_rejects_nonfinite_inputs",
        "radiation_p1_helper_rejects_unrepresentable_output",
    ),
    "s2s_radiation": (
        "s2s_two_surface_gray_radiosity_analytic",
        "s2s_ambient_irradiation_uses_open_view_fraction",
        "s2s_view_factor_validation",
        "s2s_centroid_geometry_rejects_nonfinite_inputs",
        "s2s_centroid_geometry_preserves_reciprocity_and_limits",
        "s2s_monte_carlo_visibility_and_blocking",
        "s2s_triangle_kernel_rejects_nonfinite_geometry",
        "s2s_model_selector",
    ),
    "model_matrix": (
        "thermo_scalar_property_all_models",
        "thermo_density_all_models",
        "thermo_enthalpy_linear_cp_analytic",
        "radiation_rosseland_model",
        "radiation_p1_model",
        "radiation_dom_isotropic_quadrature",
        "radiation_model_selector_all_regimes",
    ),
    "regression_core": (
        "thermal_scalar_models_reference_points",
        "thermal_table_and_bounds_regression",
        "thermal_density_models_regression",
        "thermal_enthalpy_models_regression",
        "thermal_enthalpy_linear_extrapolation",
        "thermal_invalid_input_guards",
        "radiation_blackbody_and_gray_surface",
        "radiation_p1_source_equilibrium_and_sign",
        "radiation_rosseland_and_p1_coefficients",
        "radiation_selector_thresholds_and_surface_modes",
        "radiation_dom_moments",
        "radiation_view_factor_reciprocity_and_closure",
        "radiation_view_factor_estimator_preserves_reciprocity",
        "s2s_radiosity_energy_balance",
        "s2s_external_irradiation_power_balance",
        "radiation_invalid_input_guards",
    ),
    "thermal_challenge": (
        "thermal_multicell_analytical_conduction",
        "thermal_mms_quadratic_refinement",
        "thermal_volumetric_generation_refinement",
        "thermal_volumetric_power_sweep",
        "thermal_cht_interface_conservation",
        "radiation_uniform_thermal_equilibrium",
        "thermal_radiation_coupled_conservation",
        "radiation_SN_angular_moment_validation",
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
    try:
        output = p.stdout.decode("utf-8")
    except UnicodeDecodeError:
        log.write_text(
            "ERROR: native output is not valid UTF-8\n"
            + p.stdout.decode("utf-8", errors="replace"),
            encoding="utf-8",
        )
        return {
            "suite": name,
            "returncode": p.returncode,
            "passed": 0,
            "failed": 1,
            "summary_verified": False,
            "cases": [],
            "markers": [],
            "log": str(log),
            "error": "invalid native output encoding",
        }
    # Match the universal-newline behavior of the former text-mode read.
    output = output.replace("\r\n", "\n").replace("\r", "\n")
    log.write_text(output, encoding="utf-8")
    summaries = list(RESULT_RE.finditer(output))
    cases = list(CASE_RE.finditer(output))
    pass_cases = [m.group(2) for m in cases if m.group(1) == "PASS"]
    fail_cases = [m.group(2) for m in cases if m.group(1) == "FAIL"]
    passed = len(pass_cases)
    failed = len(fail_cases)
    summary_verified = (
        len(summaries) == 1
        and len(RESULT_PREFIX_RE.findall(output)) == 1
        and len(CASE_PREFIX_RE.findall(output)) == len(cases)
        and passed > 0
        and all(m.end() <= summaries[0].start() for m in cases)
        and tuple((digits.lstrip("0") or "0") for digits in summaries[0].groups())
        == (str(passed), str(failed))
    )
    return {
        "suite": name,
        "returncode": p.returncode,
        "passed": passed,
        "failed": failed,
        "summary_verified": summary_verified,
        "cases": pass_cases + ["FAIL: " + x for x in fail_cases],
        # A marker without diagnostic content, or emitted after the final
        # report, cannot prove that the declared native campaign ran.
        "markers": [
            m.group(0)
            for regex in (MARKER_RE, REG_RE)
            for m in regex.finditer(output)
            if summaries
            and m.end() <= summaries[0].start()
            and m.group(0).partition(":")[2].strip()
        ],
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
        # A self-consistent summary is insufficient if an expected case
        # disappeared or one case was reported more than once.
        passed_names = Counter(
            case.strip() for case in r.get("cases", []) if not case.startswith("FAIL: ")
        )
        r["missing_cases"] = [
            case for case in REQUIRED_CASES[r["suite"]] if case not in passed_names
        ]
        r["duplicate_cases"] = sorted(
            case for case, count in passed_names.items() if count > 1
        )
        r["status"] = (
            "PASS"
            if r["returncode"] == 0
            and r["failed"] == 0
            and r.get("summary_verified", False)
            and not r["missing_markers"]
            and not r["missing_cases"]
            and not r["duplicate_cases"]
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
            "required_case_identities_must_be_present_once": True,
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
        "| Suite | Status | Passed | Failed | Missing diagnostics | Missing cases | Duplicate cases |",
        "|---|---|---:|---:|---|---|---|",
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
            + " | "
            + (", ".join(r["missing_cases"]) or "none")
            + " | "
            + (", ".join(r["duplicate_cases"]) or "none")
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
        "FAIL = non-zero executable, failed test case, incomplete summary, missing/duplicate case identities, or missing diagnostics.",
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
