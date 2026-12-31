"""Validate frozen thermohydraulic benchmark reference contracts.

This is a reference/metadata CI, not a CFDX solver qualification. Physical
validation remains BLOCKED until a production turbulence/energy path exists
and solver results are compared with the pinned reference data.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
import re
import stat
import sys
import unicodedata
from pathlib import Path
from typing import Any
from urllib.parse import urlsplit

ROOT = Path(__file__).resolve().parents[1]
CASE_DIR = ROOT / "docs/validation/14-benchmarks/09-thermohydraulics"
CASE_IDS = ("TH-01", "TH-03", "TH-07", "TH-08")
_MAX_CONTRACT_BYTES = 1 << 20
_MAX_TEXT_CHARS = 8192
_TOP_LEVEL_KEYS = {
    "TH-01": {
        "schema_version",
        "case_id",
        "title",
        "reference",
        "physics",
        "qoi",
        "model_scope",
        "verification",
        "status",
    },
    "TH-03": {
        "schema_version",
        "case_id",
        "title",
        "reference",
        "physics",
        "qoi",
        "boundary_conditions",
        "models",
        "verification",
        "status",
    },
    "TH-07": {
        "schema_version",
        "case_id",
        "title",
        "reference",
        "physics",
        "reference_targets",
        "qoi",
        "statistics",
        "status",
    },
    "TH-08": {
        "schema_version",
        "case_id",
        "title",
        "reference",
        "physics",
        "measurement_uncertainty",
        "qoi",
        "campaign_split",
        "model_scope",
        "verification",
        "status",
    },
}


def require(condition: bool, message: str) -> None:
    if not condition:
        raise ValueError(message)


def _is_clean_text(value: object) -> bool:
    return (
        type(value) is str
        and bool(value)
        and value == value.strip()
        and len(value) <= _MAX_TEXT_CHARS
        and not any(
            unicodedata.category(char) in {"Cc", "Cf", "Cs", "Zl", "Zp"}
            for char in value
        )
    )


def _validate_structure(
    value: Any, case_id: str, depth: int, budget: list[int]
) -> None:
    budget[0] -= 1
    require(budget[0] >= 0 and depth <= 32, f"{case_id}: contract structure too large")
    if isinstance(value, dict):
        require(bool(value), f"{case_id}: empty object in contract")
        for key, item in value.items():
            require(_is_clean_text(key), f"{case_id}: invalid key in contract")
            _validate_structure(item, case_id, depth + 1, budget)
    elif isinstance(value, list):
        require(bool(value), f"{case_id}: empty list in contract")
        for item in value:
            _validate_structure(item, case_id, depth + 1, budget)
    elif isinstance(value, str):
        require(_is_clean_text(value), f"{case_id}: invalid text in contract")
    elif type(value) is int:
        require(abs(value) <= 2**63 - 1, f"{case_id}: integer out of range")
    elif type(value) is float:
        require(math.isfinite(value), f"{case_id}: non-finite number in contract")
    elif value is not None:
        # No boolean (or other JSON type) exists in the frozen contracts.
        raise ValueError(f"{case_id}: unsupported value type in contract")


def _reject_constant(value: str) -> Any:
    raise ValueError(f"non-strict JSON constant {value}")


def _object_no_duplicates(pairs: list[tuple[str, Any]]) -> dict[str, Any]:
    result: dict[str, Any] = {}
    for key, value in pairs:
        if key in result:
            raise ValueError("duplicate JSON key in contract")
        result[key] = value
    return result


def _read_contract(path: Path, case_id: str) -> tuple[dict[str, Any], bytes]:
    try:
        descriptor = os.open(path, os.O_RDONLY | os.O_NONBLOCK)
    except OSError as error:
        raise ValueError(f"{case_id}: contract is not readable") from error
    try:
        before = os.fstat(descriptor)
        require(
            stat.S_ISREG(before.st_mode) and before.st_size <= _MAX_CONTRACT_BYTES,
            f"{case_id}: contract is not a bounded regular file",
        )
        chunks = []
        remaining = _MAX_CONTRACT_BYTES + 1
        while remaining > 0:
            chunk = os.read(descriptor, min(65536, remaining))
            if not chunk:
                break
            chunks.append(chunk)
            remaining -= len(chunk)
        after = os.fstat(descriptor)
    except OSError as error:
        raise ValueError(f"{case_id}: contract is not readable") from error
    finally:
        os.close(descriptor)
    raw = b"".join(chunks)
    require(
        len(raw) <= _MAX_CONTRACT_BYTES
        and (before.st_ino, before.st_size, before.st_mtime_ns)
        == (after.st_ino, after.st_size, after.st_mtime_ns)
        and len(raw) == after.st_size,
        f"{case_id}: contract changed while reading",
    )
    try:
        data = json.loads(
            raw.decode("utf-8"),
            object_pairs_hook=_object_no_duplicates,
            parse_constant=_reject_constant,
        )
    except (UnicodeDecodeError, json.JSONDecodeError, RecursionError) as error:
        raise ValueError(f"{case_id}: contract is not strict JSON") from error
    require(type(data) is dict, f"{case_id}: contract must be a JSON object")
    _validate_structure(data, case_id, 0, [100_000])
    return data, raw


def _mapping(value: Any, case_id: str, label: str) -> dict[str, Any]:
    require(
        type(value) is dict and bool(value), f"{case_id}: {label} must be an object"
    )
    return value


def _number(value: Any, case_id: str, label: str) -> float:
    require(
        type(value) in (int, float) and math.isfinite(value),
        f"{case_id}: {label} must be a finite number",
    )
    return float(value)


def _int_list(value: Any, case_id: str, label: str) -> list[int]:
    require(
        type(value) is list and all(type(item) is int for item in value),
        f"{case_id}: {label} must be a list of integers",
    )
    return value


def _number_list(value: Any, case_id: str, label: str) -> list[float]:
    require(type(value) is list, f"{case_id}: {label} must be a list of numbers")
    return [_number(item, case_id, label) for item in value]


def close(actual: Any, expected: float, *, atol: float = 1.0e-6) -> bool:
    # Callers pass contract values through _number first; computed values are
    # plain floats. A non-number here is a contract error, not a TypeError.
    if type(actual) not in (int, float) or not math.isfinite(actual):
        return False
    return math.isclose(actual, expected, rel_tol=0.0, abs_tol=atol)


def validate_case(case_id: str) -> dict[str, Any]:
    require(case_id in CASE_IDS, "unknown thermohydraulic case")
    path = CASE_DIR / f"{case_id}.json"
    data, raw = _read_contract(path, case_id)
    require(
        set(data) == _TOP_LEVEL_KEYS[case_id],
        f"{case_id}: top-level keys do not match the frozen contract",
    )
    require(
        type(data["schema_version"]) is int and data["schema_version"] == 1,
        f"{case_id}: unsupported schema_version",
    )
    require(data["case_id"] == case_id, f"{case_id}: case_id mismatch")
    require(_is_clean_text(data["title"]), f"{case_id}: missing title")
    reference = _mapping(data["reference"], case_id, "reference")
    _mapping(data["physics"], case_id, "physics")
    _mapping(data["qoi"], case_id, "qoi")
    status = _mapping(data["status"], case_id, "status")
    require(_is_clean_text(reference.get("citation")), f"{case_id}: missing citation")
    primary_url = reference.get("primary_url")
    require(_is_clean_text(primary_url), f"{case_id}: missing primary source")
    parsed_url = urlsplit(primary_url)
    require(
        parsed_url.scheme == "https"
        and bool(parsed_url.hostname)
        and parsed_url.username is None
        and parsed_url.password is None,
        f"{case_id}: primary source must be a credential-free https URL",
    )
    require(
        set(status) == {"contract", "physical_validation", "reason"},
        f"{case_id}: status keys do not match the frozen contract",
    )
    require(
        status["contract"] == "READY_FOR_CONTRACT_CI",
        f"{case_id}: contract must be explicitly ready for contract CI",
    )
    require(
        type(status["physical_validation"]) is str
        and re.fullmatch(r"BLOCKED_[A-Z0-9_]+", status["physical_validation"])
        is not None,
        f"{case_id}: physical validation must remain fail-closed/blocked",
    )
    require(_is_clean_text(status["reason"]), f"{case_id}: missing blocked reason")

    derived: dict[str, Any] = {}
    if case_id == "TH-01":
        physics = data["physics"]
        require(
            _int_list(physics.get("re_tau_targets"), case_id, "re_tau_targets")
            == [180, 395, 590],
            "TH-01: Re_tau matrix mismatch",
        )
        require(
            _int_list(
                physics.get("re_tau_nominal_targets"),
                case_id,
                "re_tau_nominal_targets",
            )
            == [180, 395, 590],
            "TH-01: nominal Re_tau labels mismatch",
        )
        require(
            data["reference"].get("datasets") == ["chan180", "chan395", "chan590"],
            "TH-01: missing DNS datasets",
        )
        require(
            data["reference"]["data_url"]
            == "https://turbulence.oden.utexas.edu/data/MKM/",
            "TH-01: official DNS data portal mismatch",
        )
        require(
            data["reference"]["profile_files"]
            == [
                f"chan{re}/profiles/chan{re}.{ext}"
                for re in (180, 395, 590)
                for ext in ("means", "reystress")
            ],
            "TH-01: official MKM relative profile paths mismatch",
        )
        require(
            data["reference"].get("data_contents")
            == [
                "mean profiles",
                "Reynolds-stress profiles",
                "skewness and flatness",
                "Reynolds-stress and TKE budgets",
                "spectra",
                "two-point correlations",
                "velocity and pressure PDFs",
            ],
            "TH-01: incomplete DNS data inventory",
        )
        require(
            type(physics.get("forcing")) is str
            and "constant mass flux" in physics["forcing"],
            "TH-01: forcing convention must match Moser DNS",
        )
        derived["re_tau_cases"] = physics["re_tau_targets"]
        reference_cases = physics.get("reference_cases")
        require(
            type(reference_cases) is list
            and all(type(entry) is dict for entry in reference_cases),
            "TH-01: reference_cases must be a list of objects",
        )
        actual = [
            _number(entry.get("re_tau_actual"), case_id, "re_tau_actual")
            for entry in reference_cases
        ]
        require(
            actual == [178.12, 392.24, 587.19],
            "TH-01: actual DNS Re_tau values mismatch",
        )
        require(
            [entry.get("spectral_grid") for entry in reference_cases]
            == ["128x129x128", "256x193x192", "384x257x384"],
            "TH-01: DNS spectral grid inventory mismatch",
        )
        derived["actual_re_tau"] = actual
        derived["profile_files"] = data["reference"]["profile_files"]
        derived["profile_note"] = (
            "chan180.means header gives 178.12; nominal label is 180"
        )
        derived["solver_validation"] = (
            "BLOCKED: RANS/LES production coupling and exact DNS data ingestion"
        )

    elif case_id == "TH-03":
        physics = data["physics"]
        geom = physics["geometry"]
        flow = physics["flow"]
        inlet = physics["inlet_boundary_layer_at_x_over_h_minus4"]
        require(close(geom["step_height_m"], 0.0127), "TH-03: step height mismatch")
        require(
            close(geom["expansion_ratio"], 1.125), "TH-03: expansion ratio mismatch"
        )
        require(
            type(flow.get("reynolds_step")) is int and flow["reynolds_step"] == 37500,
            "TH-03: Re_h mismatch",
        )
        require(
            close(flow["velocity_reference_m_s"], 44.2, atol=1e-9),
            "TH-03: U_ref mismatch",
        )
        require(close(inlet["delta_m"], 0.019), "TH-03: inlet delta mismatch")
        require(
            close(inlet["displacement_thickness_m"], 0.0027),
            "TH-03: delta-star mismatch",
        )
        require(close(inlet["momentum_thickness_m"], 0.0019), "TH-03: theta mismatch")
        require(
            close(data["qoi"]["uncertainty"]["mean_velocity_relative"], 0.015),
            "TH-03: mean-velocity uncertainty mismatch",
        )
        require(
            close(data["qoi"]["uncertainty"]["reynolds_stress_relative"], 0.12),
            "TH-03: Reynolds-stress uncertainty mismatch",
        )
        require(
            close(data["qoi"]["uncertainty"]["pressure_coefficient_absolute"], 0.0002),
            "TH-03: pressure-coefficient uncertainty mismatch",
        )
        require(
            close(data["qoi"]["reference_targets"]["reattachment_x_over_h"], 6.26),
            "TH-03: reattachment reference mismatch",
        )
        require(
            close(
                data["qoi"]["reference_targets"]["reattachment_uncertainty_absolute"],
                0.10,
            ),
            "TH-03: reattachment uncertainty mismatch",
        )
        derived["reattachment_x_over_h"] = 6.26
        derived["reattachment_uncertainty"] = 0.10
        # Independently recompute Re_h from the dimensional inputs, and H1.
        viscosity = _number(
            flow.get("kinematic_viscosity_m2_s"), case_id, "kinematic_viscosity_m2_s"
        )
        require(viscosity > 0.0, "TH-03: kinematic viscosity must be positive")
        require(
            _number(inlet.get("momentum_thickness_m"), case_id, "momentum_thickness_m")
            > 0.0,
            "TH-03: momentum thickness must be positive",
        )
        computed_re = flow["velocity_reference_m_s"] * geom["step_height_m"] / viscosity
        require(
            close(computed_re, float(flow["reynolds_step"]), atol=0.1),
            f"TH-03: inconsistent Re_h versus nu/U/h ({computed_re})",
        )
        computed_shape = (
            inlet["displacement_thickness_m"] / inlet["momentum_thickness_m"]
        )
        require(
            close(
                computed_shape,
                _number(inlet.get("shape_factor"), case_id, "shape_factor"),
                atol=0.01,
            ),
            "TH-03: inlet H1 != delta*/theta",
        )
        derived["reference_reynolds"] = computed_re
        derived["inlet_shape_factor_from_thicknesses"] = computed_shape
        derived["implied_kinematic_viscosity_m2_s"] = flow["kinematic_viscosity_m2_s"]
        derived["reattachment_gate"] = (
            "zero crossing of tau_w/Cf from negative to positive; value loaded from CMP32 data, not guessed"
        )

    elif case_id == "TH-07":
        dim = data["physics"]["dimensionless"]
        require(
            type(dim.get("bulk_reynolds")) is int and dim["bulk_reynolds"] == 4328,
            "TH-07: bulk Reynolds number mismatch",
        )
        require(close(dim["prandtl"], 0.71), "TH-07: Prandtl number mismatch")
        require(
            _int_list(dim.get("grashof_cases"), case_id, "grashof_cases")
            == [0, 640000, 950000, 1600000],
            "TH-07: Grashof matrix mismatch",
        )
        re_b = float(dim["bulk_reynolds"])
        gr_values = [float(v) for v in dim["grashof_cases"]]
        ri_values = _number_list(
            dim.get("richardson_cases"), case_id, "richardson_cases"
        )
        calculated = [g / (re_b * re_b) for g in gr_values]
        require(
            len(calculated) == len(ri_values), "TH-07: Richardson list length mismatch"
        )
        for index, (actual, expected) in enumerate(
            zip(calculated, ri_values, strict=True)
        ):
            require(
                close(actual, expected, atol=5.0e-7),
                f"TH-07: Ri mismatch at Gr index {index}: {actual} != {expected}",
            )
        targets = data["reference_targets"]["wall_shear_stress_mean"]
        require(
            close(targets["Gr_6.4e5"]["heated"], 0.0047),
            "TH-07: heated-wall tau mismatch",
        )
        require(
            close(targets["Gr_6.4e5"]["cooled"], 0.0041),
            "TH-07: cooled-wall tau mismatch",
        )
        require(
            close(targets["Gr_1.6e6"]["heated"], 0.0059),
            "TH-07: high-Gr heated tau mismatch",
        )
        require(
            close(targets["Gr_1.6e6"]["cooled"], 0.0039),
            "TH-07: high-Gr cooled tau mismatch",
        )
        require(
            close(data["physics"]["geometry"]["channel_height_over_delta"], 1.0),
            "TH-07: channel gap normalization mismatch",
        )
        derived["richardson_numbers"] = calculated
        derived["reference_bulk_reynolds"] = re_b
        derived["reference_prandtl"] = dim["prandtl"]
        # Check the actual DNS table rather than comparing only hard-coded
        # copies of the wall-shear values. Re_tau scales with sqrt(tau_wall).
        friction = data["reference_targets"]["friction_reynolds"]
        baseline_re = _number(
            friction["Gr_0"].get("global"), case_id, "friction global"
        )
        require(
            close(baseline_re, 284.02, atol=0.005),
            "TH-07: incorrect isothermal friction Reynolds baseline",
        )
        baseline_tau = _number(
            targets["Gr_0"].get("reference_isothermal"),
            case_id,
            "reference_isothermal",
        )
        require(
            baseline_tau > 0.0 and baseline_re > 0.0, "TH-07: invalid base wall shear"
        )
        percent_changes = {}
        for name, gr in (
            ("Gr_6.4e5", 640000),
            ("Gr_9.5e5", 950000),
            ("Gr_1.6e6", 1600000),
        ):
            tabulated = friction[name]
            pair = targets[name]
            heated = _number(tabulated.get("heated"), case_id, "heated friction")
            cooled = _number(tabulated.get("cooled"), case_id, "cooled friction")
            global_re = _number(tabulated.get("global"), case_id, "global friction")
            require(cooled > 0.0, "TH-07: cooled friction must be positive")
            expected_global = math.sqrt((heated * heated + cooled * cooled) / 2)
            require(
                close(global_re, expected_global, atol=0.02),
                f"TH-07: global Re_tau is not consistent at Gr={gr}",
            )
            measured_ratio = _number(
                pair.get("heated"), case_id, "heated shear"
            ) / _number(pair.get("cooled"), case_id, "cooled shear")
            expected_ratio = (heated / cooled) ** 2
            require(
                math.isclose(measured_ratio, expected_ratio, rel_tol=0.05),
                f"TH-07: shear ratios disagree with friction Re at Gr={gr}",
            )
            percent_changes[str(gr)] = {
                "heated_friction_re_change_percent": 100 * (heated / baseline_re - 1),
                "cooled_friction_re_change_percent": 100 * (cooled / baseline_re - 1),
                "heated_shear_change_percent_from_rounded_table": 100
                * (
                    _number(pair.get("heated"), case_id, "heated shear") / baseline_tau
                    - 1
                ),
                "cooled_shear_change_percent_from_rounded_table": 100
                * (
                    _number(pair.get("cooled"), case_id, "cooled shear") / baseline_tau
                    - 1
                ),
            }
        derived["corrected_wall_changes"] = percent_changes
        expected_width = [3.80, 3.85, 3.90, 4.10]
        require(
            _number_list(
                data["reference_targets"]["grid_reference"].get("mean_cell_width_star"),
                case_id,
                "mean_cell_width_star",
            )
            == expected_width,
            "TH-07: reference grid mean spacing mismatch",
        )

    elif case_id == "TH-08":
        physics = data["physics"]
        inlets = physics["inlets"]
        main = _mapping(inlets.get("main_cold"), case_id, "main_cold inlet")
        branch = _mapping(inlets.get("branch_hot"), case_id, "branch_hot inlet")
        for inlet in (main, branch):
            require(
                _number(inlet.get("diameter_m"), case_id, "diameter_m") > 0.0,
                "TH-08: inlet diameter must be positive",
            )
            require(
                _number(
                    inlet.get("volumetric_flow_m3_s"), case_id, "volumetric_flow_m3_s"
                )
                > 0.0,
                "TH-08: inlet volumetric flow must be positive",
            )
            _number(inlet.get("temperature_C"), case_id, "temperature_C")
        main_u = main["volumetric_flow_m3_s"] / (
            math.pi * main["diameter_m"] ** 2 / 4.0
        )
        branch_u = branch["volumetric_flow_m3_s"] / (
            math.pi * branch["diameter_m"] ** 2 / 4.0
        )
        require(
            close(main_u, physics["derived"]["bulk_velocity_main_m_s"], atol=2.0e-7),
            "TH-08: main bulk velocity mismatch",
        )
        require(
            close(
                branch_u, physics["derived"]["bulk_velocity_branch_m_s"], atol=2.0e-7
            ),
            "TH-08: branch bulk velocity mismatch",
        )
        require(
            close(branch["temperature_C"] - main["temperature_C"], 17.0),
            "TH-08: inlet delta-T mismatch",
        )
        require(
            close(physics["derived"]["mixed_temperature_star_fully_mixed"], 0.38),
            "TH-08: fully mixed T* target mismatch",
        )
        require(
            _number(
                data["qoi"]["frequency"].get("reported_temperature_spectral_peak_Hz"),
                case_id,
                "reported_temperature_spectral_peak_Hz",
            )
            == 3.5,
            "TH-08: reported spectral peak mismatch",
        )
        require(
            data["measurement_uncertainty"]["normalized_mean_temperature_absolute"]
            == 0.03,
            "TH-08: normalized temperature uncertainty mismatch",
        )
        require(
            _number_list(
                data["qoi"]["velocity_stations"].get("ldv_downstream_x_over_D"),
                case_id,
                "ldv_downstream_x_over_D",
            )
            == [2.6, 6.6],
            "TH-08: LDV station matrix mismatch",
        )
        require(
            _number_list(
                data["qoi"]["velocity_stations"].get("piv_downstream_x_over_D"),
                case_id,
                "piv_downstream_x_over_D",
            )
            == [1.6, 2.6, 3.6, 4.6],
            "TH-08: PIV station matrix mismatch",
        )
        require(
            close(data["measurement_uncertainty"]["temperature_rms_relative"], 0.08),
            "TH-08: RMS temperature uncertainty mismatch",
        )
        derived["bulk_velocity_main_m_s"] = main_u
        derived["bulk_velocity_branch_m_s"] = branch_u
        volume_weighted = branch["volumetric_flow_m3_s"] / (
            main["volumetric_flow_m3_s"] + branch["volumetric_flow_m3_s"]
        )
        require(
            close(
                physics["derived"]["flow_ratio_main_over_branch"],
                main["volumetric_flow_m3_s"] / branch["volumetric_flow_m3_s"],
            ),
            "TH-08: main/branch volume-flow ratio mismatch",
        )
        require(
            close(
                physics["derived"][
                    "constant_property_volume_weighted_temperature_star"
                ],
                volume_weighted,
            ),
            "TH-08: constant-property volume mixing fraction mismatch",
        )
        require(
            close(
                physics["derived"]["delta_temperature_K"],
                branch["temperature_C"] - main["temperature_C"],
            ),
            "TH-08: inlet temperature difference mismatch",
        )
        derived["fully_mixed_temperature_star_published"] = 0.38
        derived["constant_property_volume_mixing_star"] = volume_weighted
        derived["reference_minus_constant_property_mixing"] = 0.38 - volume_weighted
        derived["mixing_note"] = (
            "0.38 is the value in OECD/NEA 2011 p.48, not the 0.40 "
            "equal-property volume-weighted inlet estimate; verify properties "
            "and mass/enthalpy balance before solver qualification"
        )

    return {
        "case_id": case_id,
        "contract_status": "PASS",
        "physical_validation_status": "BLOCKED_NOT_A_SOLVER_RUN",
        "reference": data["reference"]["citation"],
        "derived_checks": derived,
        "source_file": str(path.relative_to(ROOT)),
        "contract_sha256": hashlib.sha256(raw).hexdigest(),
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case", choices=CASE_IDS, action="append")
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    selected = args.case or list(CASE_IDS)
    if len(set(selected)) != len(selected):
        parser.error("each --case may be given only once")
    try:
        results = [validate_case(case_id) for case_id in selected]
        report = {
            "schema_version": 1,
            "scope": "reference-contract integrity and dimensionless-number checks only",
            "not_a_solver_validation": True,
            "cases": results,
        }
        rendered = json.dumps(report, indent=2) + "\n"
        if args.output:
            output = args.output.resolve()
            protected = {Path(__file__).resolve()} | {
                (CASE_DIR / f"{case_id}.json").resolve() for case_id in CASE_IDS
            }
            require(
                output not in protected
                and not any(
                    output.exists() and os.path.samefile(output, item)
                    for item in protected
                    if item.exists()
                ),
                "output must not overwrite a reference contract or this script",
            )
            require(
                not output.exists() or output.is_file(),
                "output must be a regular file path",
            )
            output.parent.mkdir(parents=True, exist_ok=True)
            output.write_text(rendered, encoding="utf-8")
    except (
        ValueError,
        OSError,
        KeyError,
        TypeError,
        ZeroDivisionError,
        OverflowError,
    ) as error:
        print(f"FAIL: {error}", file=sys.stderr)
        return 1
    print(rendered, end="")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
