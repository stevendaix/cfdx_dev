"""Fail-closed postprocessor for independently referenced TH-01/03/07/08 CFDX runs.

This program deliberately DOES NOT run the solver. The input must contain actual
production CFDX outputs at three mesh levels, with independently sourced,
SHA-256-pinned reference profiles. With no solver evidence the physical status
is INCOMPLETE, never PASS. See the benchmark README for the input contract.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import os
import re
import stat
import unicodedata
from pathlib import Path
from typing import Any
from urllib.parse import urlsplit

ROOT = Path(__file__).resolve().parents[1]
CONTRACTS = ROOT / "docs/validation/14-benchmarks/09-thermohydraulics"
CASES = ("TH-01", "TH-03", "TH-07", "TH-08")
SCENARIOS = {
    "TH-01": ("Re_tau_180", "Re_tau_395", "Re_tau_590"),
    "TH-03": ("Re_h_37500",),
    "TH-07": ("Gr_0", "Gr_640000", "Gr_950000", "Gr_1600000"),
    "TH-08": ("isothermal", "non_isothermal"),
}
# Quantities required in a steady mean-field qualification. These are NOT the
# complete DNS/LES fluctuation gates; only a time-resolved run can claim those.
PROFILE_NAMES = {
    "TH-01": {
        s: ("u_plus", "reynolds_uv_plus", "total_shear_plus")
        for s in SCENARIOS["TH-01"]
    },
    "TH-03": {"Re_h_37500": ("cf", "cp", "u_mean")},
    "TH-07": {s: ("u_mean", "temperature_mean") for s in SCENARIOS["TH-07"]},
    "TH-08": {
        "isothermal": ("u_mean",),
        "non_isothermal": ("u_mean", "temperature_mean"),
    },
}
# Predeclared numerical limits, NOT post-fit to CFDX data. These only establish
# readiness for meaningful physical comparison, not model-form validation.
MAX_MASS_IMBALANCE = 1.0e-4
MAX_ENERGY_IMBALANCE = 1.0e-3
MAX_TRUE_RESIDUAL = 1.0e-6
MAX_PROFILE_WEIGHTED_RMS = 2.0
MAX_PROFILE_WEIGHTED_PEAK = 5.0
MAX_MESH_QOI_DRIFT = 0.05
MAX_PROFILE_MESH_DRIFT = 0.05
# Canonical exported normalizations. A mixing of dimensional and wall units
# can produce an apparently excellent numerical fit with meaningless values.
PROFILE_UNITS = {
    "TH-01": {
        "u_plus": "U/u_tau",
        "reynolds_uv_plus": "-uv/u_tau^2",
        "total_shear_plus": "tau/tau_wall",
    },
    "TH-03": {"cf": "Cf", "cp": "Cp", "u_mean": "U/Uref"},
    "TH-07": {"u_mean": "U/Ub", "temperature_mean": "Theta"},
    "TH-08": {"u_mean": "U/Ub", "temperature_mean": "Tstar"},
}


# Bounded, fail-closed evidence surface. Real profile CSVs and native JSON
# artifacts are far below these caps; solver-owned CSV artifacts are only
# hash-streamed, never loaded whole.
MAX_JSON_BYTES = 1 << 20
MAX_PROFILE_CSV_BYTES = 16 << 20
MAX_HASHED_FILE_BYTES = 1 << 30
MAX_PROFILE_ROWS = 100_000
MAX_RUNS_PER_SCENARIO = 32
MAX_PROFILES_PER_RUN = 64
MAX_HISTORY_ENTRIES = 100_000
MAX_TEXT_CHARS = 4096
_NUMBER_RE = re.compile(r"[+-]?(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[eE][+-]?[0-9]+)?")


class EvidenceError(ValueError):
    """Missing, malformed, or physically inadmissible qualification evidence."""


def check(ok: bool, message: str) -> None:
    if not ok:
        raise EvidenceError(message)


def number(value: Any, name: str, *, nonnegative: bool = False) -> float:
    check(type(value) in (int, float), f"{name}: expected numeric value")
    try:
        result = float(value)
    except OverflowError as exc:
        raise EvidenceError(f"{name}: numeric value out of range") from exc
    check(math.isfinite(result), f"{name}: nonfinite value")
    if nonnegative:
        check(result >= 0.0, f"{name}: negative value")
    return result


def _is_clean_text(value: Any, max_chars: int = MAX_TEXT_CHARS) -> bool:
    return (
        type(value) is str
        and bool(value)
        and len(value) <= max_chars
        and value == value.strip()
        and not any(
            unicodedata.category(char) in ("Cc", "Cf", "Cs", "Zl", "Zp")
            for char in value
        )
    )


def _check_clean_text(value: Any, name: str, max_chars: int = MAX_TEXT_CHARS) -> str:
    check(_is_clean_text(value, max_chars), f"{name}: expected clean bounded text")
    return value


def _check_https_url(value: Any, name: str) -> str:
    text = _check_clean_text(value, name)
    try:
        parts = urlsplit(text)
        port = parts.port
    except ValueError as exc:
        raise EvidenceError(f"{name}: malformed reference provenance URL") from exc
    check(
        parts.scheme == "https"
        and bool(parts.hostname)
        and parts.username is None
        and parts.password is None
        and (port is None or 0 < port < 65536),
        f"{name}: reference provenance must be an https URL without credentials",
    )
    return text


def _canonical_relative(relative: Any) -> str:
    check(
        _is_clean_text(relative) and "\\" not in relative,
        "file path missing or not clean bounded text",
    )
    parts = relative.split("/")
    check(
        not relative.startswith("/")
        and all(part not in ("", ".", "..") for part in parts),
        f"{relative}: file path must be canonical and relative",
    )
    return relative


def _open_regular(path: Path, label: str) -> int:
    try:
        descriptor = os.open(path, os.O_RDONLY | os.O_NONBLOCK)
    except OSError as exc:
        raise EvidenceError(f"{label}: missing or unreadable file") from exc
    try:
        info = os.fstat(descriptor)
    except OSError as exc:
        os.close(descriptor)
        raise EvidenceError(f"{label}: unreadable file") from exc
    if not stat.S_ISREG(info.st_mode):
        os.close(descriptor)
        raise EvidenceError(f"{label}: not a regular file")
    return descriptor


def _snapshot(path: Path, label: str, max_bytes: int) -> bytes:
    descriptor = _open_regular(path, label)
    try:
        before = os.fstat(descriptor)
        check(before.st_size <= max_bytes, f"{label}: file exceeds size bound")
        chunks: list[bytes] = []
        total = 0
        while True:
            chunk = os.read(descriptor, 1 << 20)
            if not chunk:
                break
            total += len(chunk)
            check(total <= max_bytes, f"{label}: file exceeds size bound")
            chunks.append(chunk)
        after = os.fstat(descriptor)
        check(
            (before.st_dev, before.st_ino, before.st_size, before.st_mtime_ns)
            == (after.st_dev, after.st_ino, after.st_size, after.st_mtime_ns)
            and total == before.st_size,
            f"{label}: file changed while being read",
        )
        return b"".join(chunks)
    finally:
        os.close(descriptor)


def _resolve_inside(base: Path, relative: Any, sha256: Any) -> tuple[Path, str]:
    relative = _canonical_relative(relative)
    check(
        type(sha256) is str and re.fullmatch(r"[0-9a-f]{64}", sha256) is not None,
        f"{relative}: SHA-256 must be pinned in lowercase hex",
    )
    base_resolved = base.resolve()
    path = (base_resolved / relative).resolve()
    check(
        path.is_relative_to(base_resolved),
        f"{relative}: file outside evidence directory",
    )
    return path, sha256


def checked_file(base: Path, relative: str, sha256: str) -> Path:
    path, expected = _resolve_inside(base, relative, sha256)
    descriptor = _open_regular(path, relative)
    try:
        before = os.fstat(descriptor)
        check(
            before.st_size <= MAX_HASHED_FILE_BYTES,
            f"{relative}: file exceeds size bound",
        )
        digest = hashlib.sha256()
        total = 0
        while True:
            chunk = os.read(descriptor, 1 << 20)
            if not chunk:
                break
            total += len(chunk)
            check(
                total <= MAX_HASHED_FILE_BYTES,
                f"{relative}: file exceeds size bound",
            )
            digest.update(chunk)
        after = os.fstat(descriptor)
        check(
            (before.st_dev, before.st_ino, before.st_size, before.st_mtime_ns)
            == (after.st_dev, after.st_ino, after.st_size, after.st_mtime_ns)
            and total == before.st_size,
            f"{relative}: file changed while being read",
        )
    finally:
        os.close(descriptor)
    check(
        digest.hexdigest() == expected,
        f"{relative}: SHA-256 mismatch (reference changed)",
    )
    return path


def checked_snapshot(
    base: Path, relative: str, sha256: str, max_bytes: int
) -> tuple[Path, bytes]:
    """Hash and return the exact bytes that will be parsed (no re-read)."""
    path, expected = _resolve_inside(base, relative, sha256)
    payload = _snapshot(path, relative, max_bytes)
    check(
        hashlib.sha256(payload).hexdigest() == expected,
        f"{relative}: SHA-256 mismatch (reference changed)",
    )
    return path, payload


def _strict_json(payload: bytes, label: str) -> Any:
    def no_duplicates(pairs: list[tuple[str, Any]]) -> dict[str, Any]:
        result: dict[str, Any] = {}
        for key, value in pairs:
            if key in result:
                raise EvidenceError(f"{label}: duplicate JSON key")
            result[key] = value
        return result

    def no_constants(value: str) -> Any:
        raise EvidenceError(f"{label}: nonfinite JSON constant {value}")

    try:
        text = payload.decode("utf-8")
    except UnicodeDecodeError as exc:
        raise EvidenceError(f"{label}: invalid UTF-8") from exc
    try:
        data = json.loads(
            text, object_pairs_hook=no_duplicates, parse_constant=no_constants
        )
    except EvidenceError:
        raise
    except (json.JSONDecodeError, ValueError, RecursionError) as exc:
        raise EvidenceError(f"{label}: malformed JSON") from exc
    # Bound nesting/node count iteratively so hostile structures cannot
    # exhaust the stack in later validation or reporting.
    stack: list[tuple[Any, int]] = [(data, 0)]
    nodes = 0
    while stack:
        node, depth = stack.pop()
        nodes += 1
        check(nodes <= 100_000 and depth <= 32, f"{label}: JSON structure too large")
        if isinstance(node, dict):
            stack.extend((value, depth + 1) for value in node.values())
        elif isinstance(node, list):
            stack.extend((value, depth + 1) for value in node)
    return data


def _json_object(payload: bytes, label: str) -> dict[str, Any]:
    data = _strict_json(payload, label)
    check(isinstance(data, dict), f"{label}: expected a JSON object")
    return data


def read_points(
    payload: bytes, label: str, *, reference: bool
) -> list[tuple[float, float, float]]:
    """Read x,value[,sigma] as comma-separated data without extrapolation."""
    try:
        text = payload.decode("utf-8")
    except UnicodeDecodeError as exc:
        raise EvidenceError(f"{label}: invalid UTF-8") from exc
    check("\x00" not in text, f"{label}: NUL byte in CSV")
    expected_header = ["x", "value", "sigma"] if reference else ["x", "value"]
    rows: list[tuple[float, float, float]] = []
    try:
        reader = csv.reader(text.splitlines())
        header = next(reader, None)
        check(
            header == expected_header,
            f"{label}: expected CSV columns {expected_header}",
        )
        for ix, row in enumerate(reader, 2):
            check(len(rows) < MAX_PROFILE_ROWS, f"{label}: too many profile rows")
            check(
                len(row) == len(expected_header),
                f"{label}:{ix}: malformed CSV row",
            )
            check(
                all(_NUMBER_RE.fullmatch(field) is not None for field in row),
                f"{label}:{ix}: malformed CSV number",
            )
            x, y = float(row[0]), float(row[1])
            sigma = float(row[2]) if reference else 0.0
            check(all(map(math.isfinite, (x, y, sigma))), f"{label}:{ix}: nonfinite")
            if reference:
                check(sigma > 0.0, f"{label}:{ix}: sigma must be positive")
            if rows:
                check(x > rows[-1][0], f"{label}:{ix}: x must increase strictly")
            rows.append((x, y, sigma))
    except csv.Error as exc:
        raise EvidenceError(f"{label}: malformed CSV") from exc
    check(
        len(rows) >= 5,
        f"{label}: at least five independent profile points required",
    )
    return rows


def interpolate(points: list[tuple[float, float, float]], x: float) -> float:
    check(points[0][0] <= x <= points[-1][0], "profile extrapolation forbidden")
    for i, (xa, ya, _) in enumerate(points[:-1]):
        xb, yb, _ = points[i + 1]
        if xa <= x <= xb:
            return ya + (yb - ya) * (x - xa) / (xb - xa)
    return points[-1][1]


PROFILE_KEYS = {
    "name",
    "station",
    "units",
    "reference_source_url",
    "reference_file",
    "reference_sha256",
    "simulation_file",
    "simulation_sha256",
}


def compare_profile(base: Path, case: str, entry: dict[str, Any]) -> dict[str, Any]:
    check(isinstance(entry, dict), "malformed profile entry")
    check(set(entry) == PROFILE_KEYS, "profile entry keys must match the contract")
    name = entry.get("name")
    check(
        type(name) is str and name in PROFILE_UNITS[case],
        "profile name missing or unsupported",
    )
    _check_https_url(entry.get("reference_source_url"), f"{name}.reference_source_url")
    _check_clean_text(entry.get("station"), f"{name}.station", 256)
    check(
        entry["units"] == PROFILE_UNITS[case].get(name),
        f"{name}: unsupported normalization for {case}",
    )
    reference_path, reference_payload = checked_snapshot(
        base,
        entry.get("reference_file", ""),
        entry.get("reference_sha256", ""),
        MAX_PROFILE_CSV_BYTES,
    )
    reference = read_points(reference_payload, reference_path.name, reference=True)
    simulation_path, simulation_payload = checked_snapshot(
        base,
        entry.get("simulation_file", ""),
        entry.get("simulation_sha256", ""),
        MAX_PROFILE_CSV_BYTES,
    )
    simulation = read_points(simulation_payload, simulation_path.name, reference=False)
    # Require every published station to lie in the CFDX coordinate interval.
    check(
        simulation[0][0] <= reference[0][0] and simulation[-1][0] >= reference[-1][0],
        f"{name}: CFDX does not cover full reference profile (no extrapolation)",
    )
    sampled = [interpolate(simulation, x) for x, _, _ in reference]
    errors = [
        (predicted - y) / sigma
        for predicted, (_, y, sigma) in zip(sampled, reference, strict=True)
    ]
    check(all(math.isfinite(e) for e in errors), f"{name}: nonfinite weighted error")
    wrms = math.sqrt(sum(e * e for e in errors) / len(errors))
    wpeak = max(abs(e) for e in errors)
    check(
        math.isfinite(wrms) and math.isfinite(wpeak),
        f"{name}: nonfinite weighted error",
    )
    check(
        wrms <= MAX_PROFILE_WEIGHTED_RMS and wpeak <= MAX_PROFILE_WEIGHTED_PEAK,
        f"{name}: physical mismatch: weighted RMS={wrms:.4g}, peak={wpeak:.4g}",
    )
    return {
        "name": name,
        "station": entry["station"],
        "units": entry["units"],
        "n_reference_points": len(errors),
        "weighted_rms": wrms,
        "weighted_peak": wpeak,
        "comparison_status": "WITHIN_FIXED_LIMITS",
        "_sampled_simulation": sampled,
        "_reference_sha256": entry["reference_sha256"],
    }


def scalar_targets(case: str, scenario: str) -> dict[str, tuple[float, float]]:
    data = _json_object(
        _snapshot(CONTRACTS / f"{case}.json", f"{case} contract", MAX_JSON_BYTES),
        f"{case} contract",
    )
    if case == "TH-01":
        nominal = int(scenario.removeprefix("Re_tau_"))
        row = next(
            x
            for x in data["physics"]["reference_cases"]
            if x["re_tau_nominal"] == nominal
        )
        # This is a flow-state matching bound, NOT an accuracy score for U+.
        return {"re_tau": (row["re_tau_actual"], 0.03 * row["re_tau_actual"])}
    if case == "TH-03":
        qoi = data["qoi"]["reference_targets"]
        return {
            "reattachment_x_over_h": (
                qoi["reattachment_x_over_h"],
                qoi["reattachment_uncertainty_absolute"],
            )
        }
    if case == "TH-07":
        row = {
            "Gr_0": "Gr_0",
            "Gr_640000": "Gr_6.4e5",
            "Gr_950000": "Gr_9.5e5",
            "Gr_1600000": "Gr_1.6e6",
        }[scenario]
        stress = data["reference_targets"]["wall_shear_stress_mean"][row]
        if scenario == "Gr_0":
            return {
                "tau_wall": (
                    stress["reference_isothermal"],
                    0.05 * stress["reference_isothermal"],
                )
            }
        return {
            wall: (stress[wall], 0.05 * stress[wall]) for wall in ("heated", "cooled")
        }
    if case == "TH-08" and scenario == "non_isothermal":
        return {
            "t_star_mixed": (
                data["physics"]["derived"]["mixed_temperature_star_fully_mixed"],
                data["measurement_uncertainty"]["normalized_mean_temperature_absolute"],
            )
        }
    return {}


def check_native_run_evidence(
    base: Path, case: str, scenario: str, run: dict[str, Any], tag: str
) -> None:
    """Verify a native production trace, not the declarations in a profile JSON.

    The experimental runner writes run_evidence.json next to its unmodified
    CFDX outputs and records their SHA-256. A manually assembled profile
    manifest is not sufficient to satisfy the strict production gate.
    """
    evidence_path, evidence_payload = checked_snapshot(
        base,
        run.get("native_run_evidence_file", ""),
        run.get("native_run_evidence_sha256", ""),
        MAX_JSON_BYTES,
    )
    evidence = _json_object(evidence_payload, f"{tag} native run evidence")
    check(
        evidence.get("status") == "EXECUTED_UNQUALIFIED"
        and evidence.get("physical_qualification") == "NOT_QUALIFIED"
        and evidence.get("solver_executed") is True
        and type(evidence.get("exit_code")) is int
        and evidence["exit_code"] == 0,
        f"{tag}: native production execution failed or missing",
    )
    check(
        (evidence.get("case_id"), evidence.get("scenario_id"), evidence.get("mesh_id"))
        == (case, scenario, run["mesh_id"]),
        f"{tag}: native run case/scenario/mesh mismatch",
    )
    check(
        isinstance(evidence.get("solver_binary_sha256"), str)
        and re.fullmatch(r"[0-9a-f]{64}", evidence["solver_binary_sha256"]) is not None
        and isinstance(evidence.get("case_file_sha256"), str)
        and re.fullmatch(r"[0-9a-f]{64}", evidence["case_file_sha256"]) is not None,
        f"{tag}: native binary or mesh hash absent",
    )
    checked_file(
        evidence_path.parent, "solver.log", evidence.get("solver_log_sha256", "")
    )
    file_hashes = evidence.get("files_sha256")
    check(isinstance(file_hashes, dict), f"{tag}: native artifact checksums absent")
    expected_files = {
        "execution.json",
        "convergence.json",
        "benchmark_observables/mass_conservation.json",
        "benchmark_observables/cell_fields.csv",
        "benchmark_observables/face_fluxes.csv",
    }
    if case == "TH-07":
        expected_files.update(("energy_convergence.json", "energy_summary.json"))
    if case == "TH-03":
        expected_files.add("wall_resolution.json")
    check(
        set(file_hashes) == expected_files,
        f"{tag}: native solver-owned outputs must match the contract exactly",
    )
    # Parse the exact hashed bytes for every JSON artifact; hash-stream the
    # solver-owned CSV artifacts without loading them whole.
    payloads: dict[str, bytes] = {}
    for name in sorted(expected_files):
        if name.endswith(".json"):
            _, payloads[name] = checked_snapshot(
                evidence_path.parent, name, file_hashes[name], MAX_JSON_BYTES
            )
        else:
            checked_file(evidence_path.parent, name, file_hashes[name])
    native_execution = _json_object(payloads["execution.json"], f"{tag} execution")
    native_convergence = _json_object(
        payloads["convergence.json"], f"{tag} convergence"
    )
    native_mass = _json_object(
        payloads["benchmark_observables/mass_conservation.json"],
        f"{tag} mass conservation",
    )
    check(
        native_execution.get("format") == "CFDX-EXECUTION"
        and type(native_execution.get("process_exit_code")) is int
        and native_execution["process_exit_code"] == 0
        and native_execution.get("converged") is True
        and native_convergence.get("format") == "CFDX-CONVERGENCE"
        and native_convergence.get("converged") is True
        and isinstance(native_convergence.get("history"), list)
        and 0 < len(native_convergence["history"]) <= MAX_HISTORY_ENTRIES
        and all(isinstance(entry, dict) for entry in native_convergence["history"])
        and native_mass.get("format") == "CFDX-THERMOHYDRAULIC-CONSERVATION"
        and native_mass.get("physical_qualification") == "NOT_QUALIFIED"
        and type(native_mass.get("cells")) is int
        and native_mass["cells"] == run["cells"],
        f"{tag}: native solver status or cell count mismatch",
    )
    last = native_convergence["history"][-1]
    true_residual = max(
        number(
            last.get("momentum_equation_residual_rhs_relative"),
            f"{tag}.native_momentum_residual",
            nonnegative=True,
        ),
        number(
            last.get("continuity_normalized"),
            f"{tag}.native_continuity_residual",
            nonnegative=True,
        ),
    )
    mass = number(
        native_mass.get("global_mass_imbalance_relative"),
        f"{tag}.native_mass_imbalance",
        nonnegative=True,
    )
    max_cell_mass = number(
        native_mass.get("maximum_cell_mass_imbalance_relative"),
        f"{tag}.native_max_cell_mass_imbalance",
        nonnegative=True,
    )
    check(
        max_cell_mass <= MAX_MASS_IMBALANCE,
        f"{tag}: local cell mass leakage {max_cell_mass} exceeds {MAX_MASS_IMBALANCE}",
    )
    if case == "TH-03":
        try:
            from scripts.audit_th03_wall_resolution import audit as audit_sst_wall
        except ImportError:
            from audit_th03_wall_resolution import audit as audit_sst_wall
        native_wall = _json_object(
            payloads["wall_resolution.json"], f"{tag} wall resolution"
        )
        rho = number(native_wall.get("density_kg_m3"), f"{tag}.density")
        nu = number(
            native_wall.get("molecular_kinematic_viscosity_m2_s"), f"{tag}.molecular_nu"
        )
        check(rho > 0 and nu > 0, f"{tag}: invalid wall-audit physical scales")
        walls = native_wall.get("audited_wall_patches")
        check(
            isinstance(walls, list)
            and walls
            and len(walls) <= 1024
            and all(_is_clean_text(w, 256) for w in walls)
            and len(set(walls)) == len(walls),
            f"{tag}: missing all-wall coverage",
        )
        derived = audit_sst_wall(
            evidence_path.parent / "benchmark_observables/face_fluxes.csv",
            evidence_path.parent / "benchmark_observables/cell_fields.csv",
            wall_patches=tuple(walls),
            density=rho,
            viscosity=nu,
        )
        check(
            native_wall.get("status") == "PREFLIGHT_PASS"
            and derived["status"] == "PREFLIGHT_PASS"
            and native_wall.get("physical_qualification") == "NOT_QUALIFIED"
            and native_wall.get("wall_method") == derived["wall_method"]
            and type(native_wall.get("n_faces")) is int
            and native_wall["n_faces"] == derived["n_faces"]
            and abs(
                number(native_wall.get("max_y_plus_estimate"), f"{tag}.wall_y_plus")
                - derived["max_y_plus_estimate"]
            )
            < 1e-9,
            f"{tag}: native SST wall-resolution diagnostic does not pass",
        )
    if case == "TH-07":
        energy = _json_object(
            payloads["energy_convergence.json"], f"{tag} energy convergence"
        )
        summary = _json_object(payloads["energy_summary.json"], f"{tag} energy summary")
        check(
            energy.get("converged") is True
            and energy.get("linear_solver_converged") is True
            and energy.get("global_energy_balance_passed") is True
            and energy.get("local_energy_balance_passed") is True
            and energy.get("temperature_admissibility_passed") is True,
            f"{tag}: native thermal convergence contract incomplete",
        )
        global_energy = number(
            energy.get("global_balance_normalized"),
            f"{tag}.native_energy",
            nonnegative=True,
        )
        local_energy = number(
            energy.get("max_cell_residual_normalized"),
            f"{tag}.native_energy_cell",
            nonnegative=True,
        )
        check(
            max(global_energy, local_energy) <= MAX_ENERGY_IMBALANCE,
            f"{tag}: native energy conservation exceeds gate",
        )
        tmin = number(summary.get("min_temperature"), f"{tag}.temperature_min_K")
        tmax = number(summary.get("max_temperature"), f"{tag}.temperature_max_K")
        check(0 < tmin <= tmax, f"{tag}: invalid native temperature envelope")
        declared = number(
            run.get("energy_imbalance_relative"),
            f"{tag}.declared_energy",
            nonnegative=True,
        )
        check(
            abs(declared - global_energy) <= 1e-12 * max(1, abs(global_energy))
            and number(
                evidence.get("energy_imbalance_relative"),
                f"{tag}.native_manifest_energy",
                nonnegative=True,
            )
            == global_energy,
            f"{tag}: declared energy balance does not match solver-owned audit",
        )
    for name, actual in (
        ("true_residual_max", true_residual),
        ("mass_imbalance_relative", mass),
    ):
        declared = number(run.get(name), f"{tag}.{name}", nonnegative=True)
        check(
            abs(declared - actual) <= 1.0e-12 * max(1.0, abs(actual)),
            f"{tag}: {name} is not backed by the native CFDX outputs",
        )
    check(
        number(evidence.get("true_residual_max"), f"{tag}.native_run_residual")
        == true_residual
        and number(evidence.get("mass_imbalance_relative"), f"{tag}.native_run_mass")
        == mass,
        f"{tag}: native run manifest contradicts saved solver output",
    )


def check_meshes(
    case: str,
    scenario: str,
    runs: list[Any],
    base: Path,
    *,
    require_native_evidence: bool = False,
) -> dict[str, Any]:
    check(
        isinstance(runs, list) and 3 <= len(runs) <= MAX_RUNS_PER_SCENARIO,
        f"{scenario}: at least three distinct mesh levels required",
    )
    targets = scalar_targets(case, scenario)
    meshes: list[dict[str, Any]] = []
    measurements: dict[str, list[float]] = {q: [] for q in targets}
    mesh_profiles: list[dict[tuple[str, str], tuple[str, list[float]]]] = []
    required_run_keys = {
        "mesh_id",
        "cells",
        "characteristic_h",
        "solver_executed",
        "converged",
        "true_residual_max",
        "mass_imbalance_relative",
        "qoi",
        "profiles",
    }
    optional_run_keys = {
        "energy_imbalance_relative",
        "native_run_evidence_file",
        "native_run_evidence_sha256",
    }
    seen_mesh_ids: set[str] = set()
    for i, run in enumerate(runs):
        check(isinstance(run, dict), f"{scenario}: malformed run")
        tag = f"{scenario}/mesh[{i}]"
        check(
            required_run_keys.issubset(run)
            and set(run) <= required_run_keys | optional_run_keys,
            f"{tag}: run keys must match the contract",
        )
        check(
            run.get("solver_executed") is True and run.get("converged") is True,
            f"{tag}: missing actual converged CFDX production run",
        )
        _check_clean_text(run.get("mesh_id"), f"{tag}.mesh_id", 256)
        check(run["mesh_id"] not in seen_mesh_ids, f"{tag}: duplicate mesh ID")
        seen_mesh_ids.add(run["mesh_id"])
        check(type(run.get("cells")) is int, f"{tag}.cells: expected exact integer")
        cells = run["cells"]
        if require_native_evidence:
            check_native_run_evidence(base, case, scenario, run, tag)
        h = number(run.get("characteristic_h"), f"{tag}.characteristic_h")
        check(cells >= 100 and h > 0, f"{tag}: invalid mesh resolution")
        if meshes:
            check(
                cells > meshes[-1]["cells"] and h < meshes[-1]["characteristic_h"],
                f"{tag}: mesh ordering/refinement invalid",
            )
            check(
                h <= 0.90 * meshes[-1]["characteristic_h"],
                f"{tag}: insufficient systematic refinement",
            )
        residual = number(
            run.get("true_residual_max"), f"{tag}.true_residual_max", nonnegative=True
        )
        mass = number(
            run.get("mass_imbalance_relative"),
            f"{tag}.mass_imbalance_relative",
            nonnegative=True,
        )
        check(
            residual <= MAX_TRUE_RESIDUAL and mass <= MAX_MASS_IMBALANCE,
            f"{tag}: unconverged or mass imbalance too high: residual={residual}, mass={mass}",
        )
        if case in ("TH-07", "TH-08") and scenario != "isothermal":
            energy = number(
                run.get("energy_imbalance_relative"),
                f"{tag}.energy_imbalance_relative",
                nonnegative=True,
            )
            check(
                energy <= MAX_ENERGY_IMBALANCE,
                f"{tag}: energy imbalance {energy} > {MAX_ENERGY_IMBALANCE}",
            )
        qoi = run.get("qoi")
        check(
            isinstance(qoi, dict) and set(qoi) == set(targets),
            f"{tag}: measured QoIs must match the contract exactly",
        )
        for name, (target, tolerance) in targets.items():
            actual = number(qoi.get(name), f"{tag}.{name}")
            measurements[name].append(actual)
            if i == len(runs) - 1:
                check(
                    abs(actual - target) <= tolerance,
                    f"{tag}: {name}={actual} outside reference {target} +/- {tolerance}",
                )
        profiles = run.get("profiles")
        check(
            isinstance(profiles, list)
            and len(profiles) <= MAX_PROFILES_PER_RUN
            and all(isinstance(profile, dict) for profile in profiles),
            f"{tag}: missing or malformed profile comparisons",
        )
        required = set(PROFILE_NAMES[case][scenario])
        present = {p.get("name") for p in profiles if isinstance(p, dict)}
        check(
            required.issubset(present),
            f"{tag}: missing mandatory profiles {sorted(required - present)}",
        )
        station_keys = {
            (p.get("name"), p.get("station")) for p in profiles if isinstance(p, dict)
        }
        check(
            len(station_keys) == len(profiles),
            f"{tag}: duplicate/malformed profile stations",
        )
        if case == "TH-03":
            # Five published NASA/Driver-Seegmiller velocity stations;
            # profiles are station-resolved, not a single averaged curve.
            required_u_stations = {"x/h=-4", "x/h=1", "x/h=4", "x/h=6", "x/h=10"}
            seen_u = {p.get("station") for p in profiles if p.get("name") == "u_mean"}
            check(
                required_u_stations.issubset(seen_u),
                f"{tag}: missing BFS velocity stations "
                f"{sorted(required_u_stations - seen_u)}",
            )
        comparisons = [compare_profile(base, case, profile) for profile in profiles]
        normalized_profiles = {}
        for comparison in comparisons:
            key = (comparison["name"], comparison["station"])
            normalized_profiles[key] = (
                comparison.pop("_reference_sha256"),
                comparison.pop("_sampled_simulation"),
            )
        if mesh_profiles:
            check(
                set(normalized_profiles) == set(mesh_profiles[0]),
                f"{tag}: profile stations change with mesh refinement",
            )
            for key, (digest, samples) in normalized_profiles.items():
                original_digest, original_samples = mesh_profiles[0][key]
                check(
                    digest == original_digest and len(samples) == len(original_samples),
                    f"{tag}: reference dataset or sampling positions change across meshes: {key}",
                )
        mesh_profiles.append(normalized_profiles)
        meshes.append(
            {
                "mesh_id": run["mesh_id"],
                "cells": int(cells),
                "characteristic_h": h,
                "true_residual_max": residual,
                "mass_imbalance_relative": mass,
                "profiles": comparisons,
            }
        )
    # A single grid-converged integral cannot certify a wrong or oscillating
    # velocity/temperature profile. Enforce mesh stability for EVERY required
    # station, including scenarios such as TH-08 isothermal with no scalar QoI.
    profile_stability = {}
    for key in sorted(mesh_profiles[-1]):
        a, b, c = (level[key][1] for level in mesh_profiles[-3:])
        scale = max(max(abs(v) for v in c), 1.0e-12)
        delta_coarse = math.sqrt(
            sum((v - w) ** 2 for v, w in zip(a, b, strict=True)) / len(c)
        )
        delta_fine = math.sqrt(
            sum((v - w) ** 2 for v, w in zip(b, c, strict=True)) / len(c)
        )
        drift = delta_fine / scale
        check(
            drift <= MAX_PROFILE_MESH_DRIFT,
            f"{scenario}: profile {key} still mesh-sensitive ({drift:.3%} > 5%)",
        )
        check(
            delta_fine <= 1.0e-12 * scale or delta_coarse > delta_fine,
            f"{scenario}: profile {key} does not improve with refinement",
        )
        profile_stability[f"{key[0]}@{key[1]}"] = {
            "fine_medium_relative_l2": drift,
            "coarse_medium_relative_l2": delta_coarse / scale,
        }
    stability: dict[str, float] = {}
    observed: dict[str, Any] = {}
    for name, values in measurements.items():
        # Refinement requires the last two levels to be close, but does NOT
        # substitute for a GCI/Richardson extrapolation and statistical CI.
        drift = abs(values[-1] - values[-2]) / max(abs(values[-1]), 1.0e-12)
        check(
            drift <= MAX_MESH_QOI_DRIFT,
            f"{scenario}: {name} still mesh-sensitive ({drift:.3%} > 5%)",
        )
        stability[name] = drift
        # Compute a three-grid observed order / fine-grid GCI only when the
        # requested refinement ratio is sufficiently uniform and differences
        # are monotone. Do not invent p from non-asymptotic or noisy values.
        h1, h2, h3 = (m["characteristic_h"] for m in meshes[-3:])
        r12, r23 = h1 / h2, h2 / h3
        d12 = values[-3] - values[-2]
        d23 = values[-2] - values[-1]
        if abs(d12) <= 1e-12 and abs(d23) <= 1e-12:
            observed[name] = {"status": "ROUND_OFF_PLATEAU_GCI_UNDEFINED"}
        elif abs(r12 / r23 - 1.0) <= 0.05 and d12 * d23 > 0.0 and abs(d12) > abs(d23):
            order = math.log(abs(d12 / d23)) / math.log(r23)
            check(
                0.5 <= order <= 5.0,
                f"{scenario}: {name} observed spatial order out of bounds: {order:.3g}",
            )
            gci = 1.25 * abs(d23) / (max(abs(values[-1]), 1e-12) * (r23**order - 1.0))
            check(
                gci <= MAX_MESH_QOI_DRIFT,
                f"{scenario}: {name} three-grid GCI={gci:.3%} > 5%",
            )
            observed[name] = {
                "status": "GCI_ESTIMATED",
                "order": order,
                "gci_fine_relative": gci,
            }
        else:
            raise EvidenceError(
                f"{scenario}: {name} three-grid GCI not demonstrable "
                "(nonuniform refinement, oscillating trend, or no asymptotic order)"
            )
    return {
        "scenario": scenario,
        "meshes": meshes,
        "finest_grid_qoi": {key: vals[-1] for key, vals in measurements.items()},
        "finest_grid_relative_mesh_drift": stability,
        "profile_mesh_convergence": profile_stability,
        "gci_evidence": observed,
    }


def qualify_one(
    case: str, evidence_dir: Path, *, require_native_evidence: bool = False
) -> dict[str, Any]:
    entry = evidence_dir / f"{case}.json"
    try:
        check(case in CASES, f"{case}: unsupported case")
        try:
            payload = _snapshot(entry, f"{case} evidence manifest", MAX_JSON_BYTES)
        except EvidenceError as exc:
            raise EvidenceError(
                f"{case}: no readable CFDX solver evidence file"
            ) from exc
        data = _json_object(payload, f"{case} evidence manifest")
        required_keys = {
            "schema_version",
            "case_id",
            "solver",
            "model",
            "production_run",
            "solver_revision",
            "case_configuration_file",
            "case_configuration_sha256",
            "solver_log_file",
            "solver_log_sha256",
            "scenarios",
        }
        optional_keys = {"statistics_converged", "independent_averaging_blocks"}
        check(
            required_keys.issubset(data) and set(data) <= required_keys | optional_keys,
            f"{case}: manifest keys must match the contract",
        )
        check(
            type(data.get("schema_version")) is int
            and data["schema_version"] == 1
            and data.get("case_id") == case,
            f"{case}: invalid schema_version/case_id",
        )
        check(
            data.get("solver") == "CFDX" and data.get("production_run") is True,
            f"{case}: only real CFDX production-run outputs accepted",
        )
        check(
            isinstance(data.get("solver_revision"), str)
            and re.fullmatch(r"[0-9a-f]{40}", data["solver_revision"]) is not None,
            f"{case}: exact 40-character git revision required",
        )
        model = data.get("model")
        check(
            model in ("RANS_SST", "RSM", "LES", "DNS"),
            f"{case}: unsupported or unrecorded turbulence closure",
        )
        check(
            isinstance(data.get("case_configuration_sha256"), str)
            and re.fullmatch(r"[0-9a-f]{64}", data["case_configuration_sha256"])
            is not None,
            f"{case}: exact case configuration hash required",
        )
        checked_file(
            evidence_dir,
            data.get("case_configuration_file", ""),
            data["case_configuration_sha256"],
        )
        checked_file(
            evidence_dir,
            data.get("solver_log_file", ""),
            data.get("solver_log_sha256", ""),
        )
        scenarios = data.get("scenarios")
        check(
            isinstance(scenarios, list)
            and all(
                isinstance(scenario, dict)
                and set(scenario) == {"id", "runs"}
                and type(scenario.get("id")) is str
                for scenario in scenarios
            ),
            f"{case}: scenarios missing or malformed",
        )
        found = {scenario["id"] for scenario in scenarios}
        required = set(SCENARIOS[case])
        check(
            found == required and len(scenarios) == len(required),
            f"{case}: complete matrix required, missing={sorted(required - found)}, "
            f"extra={sorted(found - required)}",
        )
        if case in ("TH-01", "TH-07", "TH-08") and model in ("LES", "DNS"):
            # Resolved turbulence needs sampling/stationarity gates; until
            # dedicated statistically independent block records exist, we
            # do not let the mean-field checks certify DNS/LES quality.
            check(
                data.get("statistics_converged") is True
                and type(data.get("independent_averaging_blocks")) is int
                and data["independent_averaging_blocks"] >= 2,
                f"{case}: converged independent time-averaging blocks required",
            )
        evaluated = [
            check_meshes(
                case,
                scenario["id"],
                scenario.get("runs"),
                evidence_dir,
                require_native_evidence=require_native_evidence,
            )
            for scenario in scenarios
        ]
        return {
            "case_id": case,
            "status": "PREQUALIFICATION_PASS",
            "physical_validation": "NOT_FULLY_QUALIFIED_MODEL_SCOPE_AND_GCI_PENDING",
            "model": model,
            "solver_revision": data["solver_revision"],
            "scenarios": evaluated,
        }
    except (
        EvidenceError,
        OSError,
        ValueError,
        KeyError,
        TypeError,
        AttributeError,
        OverflowError,
        RecursionError,
        csv.Error,
    ) as exc:
        # Never echo hostile control/format characters or unbounded text
        # from the evidence into the report.
        reason = "".join(
            char
            for char in str(exc)
            if unicodedata.category(char) not in ("Cc", "Cf", "Cs", "Zl", "Zp")
        )[:1024]
        return {
            "case_id": case,
            "status": "INCOMPLETE_OR_FAIL",
            "physical_validation": "NOT_QUALIFIED",
            "reason": reason or "malformed evidence",
        }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case", choices=CASES, action="append")
    parser.add_argument("--evidence-dir", type=Path, required=True)
    parser.add_argument("--output", type=Path)
    parser.add_argument(
        "--require-pass",
        action="store_true",
        help="Fail unless all cases pass, with native CFDX trace required",
    )
    parser.add_argument(
        "--require-native-evidence",
        action="store_true",
        help="Require hash-verified CFDX run_evidence.json and native outputs",
    )
    args = parser.parse_args()
    cases = list(dict.fromkeys(args.case or CASES))
    evidence_dir = args.evidence_dir.resolve()
    if args.output is not None:
        # The report must never destroy the evidence it just judged (or
        # this script / the frozen contracts).
        if args.output.is_symlink():
            parser.error("--output must not be a symlink")
        output_resolved = args.output.resolve()
        if (
            output_resolved == Path(__file__).resolve()
            or output_resolved.is_relative_to(evidence_dir)
            or output_resolved.is_relative_to(CONTRACTS.resolve())
        ):
            parser.error("--output must not overwrite evidence or contracts")
        if args.output.exists() and not args.output.is_file():
            parser.error("--output must be a regular file")
    # The blocking qualification path must not accept manually asserted
    # solver_executed/converged flags without authentic solver output artifacts.
    native = args.require_native_evidence or args.require_pass
    results = [
        qualify_one(case, evidence_dir, require_native_evidence=native)
        for case in cases
    ]
    complete = all(r["status"] == "PREQUALIFICATION_PASS" for r in results)
    report = {
        "schema_version": 1,
        "scope": "independent CFDX output prequalification",
        "never_a_full_physical_validation": True,
        "native_solver_artifacts_required": native,
        "status": "PREQUALIFICATION_ONLY" if complete else "INCOMPLETE_OR_FAIL",
        "cases": results,
    }
    output = json.dumps(report, indent=2, allow_nan=False) + "\n"
    if args.output:
        args.output.parent.mkdir(parents=True, exist_ok=True)
        args.output.write_text(output, encoding="utf-8")
    print(output, end="")
    return 2 if args.require_pass and not complete else 0


if __name__ == "__main__":
    raise SystemExit(main())
