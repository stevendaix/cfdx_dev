"""Independent, fail-closed TH-03 input/geometry contract audit.

This does NOT validate a CFD solution. It distinguishes the geometrical
OpenFOAM-style surrogate from the frozen Driver-Seegmiller experimental case,
checks declared SI units, inlet turbulence, boundary semantics and refinement.
No tolerance is modified and no simulation is declared converged here.

The persisted ``case_setup_json`` is solver evidence, so nothing is coerced:
exact JSON types only, bounded strict JSON (no duplicate keys, no
NaN/Infinity constants), a purely streamwise inlet velocity, no check
promoted from a missing/unknown declaration, finite derived quantities, and
the JSON report is created exclusively (never truncating an existing file,
a symlink target, or the audited case itself).
"""

from __future__ import annotations

import argparse
import json
import math
import os
import re
import stat
import sys
from pathlib import Path

import h5py
import numpy as np

# Reuse the independent geometric/topological checker, not the case generator's
# metadata-only counts. This rejects inverted faces and false EMPTY patches.
sys.path.insert(0, str(Path(__file__).resolve().parent))
from audit_th03_openfoam_mesh import (
    MAX_CASE_BYTES,
    _path_text,
    _write_report,
    read_hdf5,
)
from audit_th03_openfoam_mesh import audit as audit_mesh

REFERENCE = Path(__file__).resolve().parents[1] / (
    "docs/validation/14-benchmarks/09-thermohydraulics/TH-03.json"
)
NOMINAL_INLET_VISCOSITY_RATIO = 0.009
# Same bounds as the BFS case reader for the same persisted setup contract.
MAX_SETUP_JSON_CHARS = 16 << 20
MAX_SETUP_NODES = 200_000
MAX_REFERENCE_BYTES = 16 << 20
# raw_settings values are strings in the persisted schema; the pressure
# tolerance must be a canonical decimal, not float() coercion fodder
# (padding, underscores, "inf", booleans, ...).
_DECIMAL_RE = re.compile(r"(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[eE][+-]?[0-9]+)?")
# Known second-order convection selections (cfdx.io.numerical_selection).
# A missing, unknown or duplicated convection declaration is never promoted
# to second order.
_SECOND_ORDER_CONVECTION = frozenset(
    (
        "numerics.convection.second_order_upwind",
        "numerics.convection.central",
        "numerics.convection.tvd.minmod",
        "numerics.convection.tvd.vanleer",
        "numerics.convection.tvd.superbee",
        "numerics.convection.tvd.vanalbada",
        "numerics.convection.tvd.mc",
    )
)


def _object(value: object, label: str) -> dict:
    if type(value) is not dict:
        raise ValueError(f"TH-03: {label} must be a JSON object")
    return value


def _array(value: object, label: str) -> list:
    if type(value) is not list:
        raise ValueError(f"TH-03: {label} must be a JSON array")
    return value


def _number(value: object, label: str) -> float:
    """Exact finite JSON number; bool/string coercion is not evidence."""
    if type(value) not in (int, float) or not math.isfinite(value):
        raise ValueError(f"TH-03: invalid {label}")
    return float(value)


def _positive(value: object, label: str) -> float:
    number = _number(value, label)
    if number <= 0:
        raise ValueError(f"TH-03: invalid {label}")
    return number


def _strict_json(payload: str, label: str) -> dict:
    """Parse bounded JSON: no duplicate keys, no NaN/Infinity constants."""

    def unique_object(pairs):
        result = {}
        for key, value in pairs:
            if key in result:
                raise ValueError(f"TH-03: duplicate key in {label}")
            result[key] = value
        return result

    def reject_constant(name):
        raise ValueError(f"TH-03: non-finite constant in {label}: {name}")

    try:
        parsed = json.loads(
            payload,
            object_pairs_hook=unique_object,
            parse_constant=reject_constant,
        )
    except (ValueError, RecursionError) as exc:
        raise ValueError(f"TH-03: malformed {label}") from exc
    if type(parsed) is not dict:
        raise ValueError(f"TH-03: {label} must be a JSON object")
    # Bound total structure iteratively; size alone allows millions of nodes.
    nodes = 0
    stack = [(parsed, 0)]
    while stack:
        node, depth = stack.pop()
        nodes += 1
        if nodes > MAX_SETUP_NODES or depth > 100:
            raise ValueError(f"TH-03: {label} is too large")
        if type(node) is dict:
            stack.extend((value, depth + 1) for value in node.values())
        elif type(node) is list:
            stack.extend((value, depth + 1) for value in node)
    return parsed


def _signature(info: os.stat_result) -> tuple[int, int, int, int]:
    return (info.st_dev, info.st_ino, info.st_size, info.st_mtime_ns)


def _read_setup(text: str, expected: tuple[int, int, int, int]) -> dict:
    """Read case_setup_json from the same bounded regular file as the mesh."""
    try:
        descriptor = os.open(text, os.O_RDONLY | os.O_NONBLOCK)
    except OSError as exc:
        raise ValueError("TH-03: case is missing or unreadable") from exc
    try:
        before = os.fstat(descriptor)
        if (
            not stat.S_ISREG(before.st_mode)
            or before.st_size > MAX_CASE_BYTES
            or _signature(before) != expected
        ):
            raise ValueError("TH-03: case changed while being read")
        stream = os.fdopen(descriptor, "rb")
        descriptor = -1
        with stream, h5py.File(stream, "r") as handle:
            if "case_setup_json" not in handle.attrs:
                raise ValueError("TH-03: case is missing case_setup_json")
            raw = handle.attrs["case_setup_json"]
        if _signature(os.stat(text)) != expected:
            raise ValueError("TH-03: case changed while being read")
    except ValueError:
        raise
    except (OSError, KeyError, TypeError, RuntimeError) as exc:
        raise ValueError("TH-03: unreadable or corrupt HDF5 case") from exc
    finally:
        if descriptor >= 0:
            os.close(descriptor)
    if type(raw) in (bytes, np.bytes_):
        try:
            raw = bytes(raw).decode("utf-8")
        except UnicodeDecodeError as exc:
            raise ValueError("TH-03: invalid case_setup_json") from exc
    if type(raw) is not str or not raw or len(raw) > MAX_SETUP_JSON_CHARS:
        raise ValueError("TH-03: invalid case_setup_json")
    return _strict_json(raw, "case setup")


def _reference() -> tuple[float, float, float]:
    """Frozen experimental step height, Reynolds number and upstream Cf."""
    try:
        descriptor = os.open(REFERENCE, os.O_RDONLY | os.O_NONBLOCK)
    except OSError as exc:
        raise ValueError("TH-03: reference is missing or unreadable") from exc
    try:
        before = os.fstat(descriptor)
        if not stat.S_ISREG(before.st_mode) or before.st_size > MAX_REFERENCE_BYTES:
            raise ValueError("TH-03: reference is not a bounded regular file")
        with os.fdopen(descriptor, "rb") as stream:
            descriptor = -1
            payload = stream.read(MAX_REFERENCE_BYTES + 1)
        if len(payload) > MAX_REFERENCE_BYTES or _signature(
            os.stat(REFERENCE)
        ) != _signature(before):
            raise ValueError("TH-03: reference changed while being read")
    except ValueError:
        raise
    except OSError as exc:
        raise ValueError("TH-03: reference is unreadable") from exc
    finally:
        if descriptor >= 0:
            os.close(descriptor)
    try:
        text = payload.decode("utf-8")
    except UnicodeDecodeError as exc:
        raise ValueError("TH-03: malformed reference") from exc
    reference = _strict_json(text, "reference")
    physics = _object(reference.get("physics"), "reference physics")
    geometry = _object(physics.get("geometry"), "reference geometry")
    flow = _object(physics.get("flow"), "reference flow")
    boundary_layer = _object(
        physics.get("inlet_boundary_layer_at_x_over_h_minus4"),
        "reference inlet boundary layer",
    )
    step_height = _positive(geometry.get("step_height_m"), "reference step height")
    experimental_re = _positive(flow.get("reynolds_step"), "reference Reynolds")
    cf_reference = _positive(
        boundary_layer.get("skin_friction_coefficient"), "reference Cf"
    )
    if cf_reference >= 1:
        raise ValueError("TH-03: invalid reference Cf")
    return step_height, experimental_re, cf_reference


def _bc(setup: dict, patch: str) -> dict:
    conditions = _array(setup.get("boundary_conditions"), "boundary_conditions")
    matches = []
    for entry in conditions:
        condition = _object(entry, "boundary condition")
        if type(condition.get("patch_name")) is not str:
            raise ValueError("TH-03: boundary condition without patch_name")
        if condition["patch_name"] == patch:
            matches.append(condition)
    if len(matches) != 1:
        raise ValueError(f"TH-03: expected exactly one {patch} boundary")
    return matches[0]


def _scalar_conditions(bc: dict, patch: str) -> dict[str, dict]:
    conditions = _array(
        bc.get("sst_scalar_conditions"), f"{patch} sst_scalar_conditions"
    )
    by_field: dict[str, dict] = {}
    for entry in conditions:
        condition = _object(entry, f"{patch} scalar condition")
        field = condition.get("field")
        if type(field) is not str or type(condition.get("type")) is not str:
            raise ValueError(f"TH-03: malformed {patch} scalar condition")
        if field in by_field:
            raise ValueError(f"TH-03: duplicate {patch} {field} condition")
        by_field[field] = condition
    return by_field


def _scalar(bc: dict, patch: str, field: str) -> float:
    condition = _scalar_conditions(bc, patch).get(field)
    if condition is None or condition["type"] != "fixed_value":
        raise ValueError(f"TH-03: requires explicit inlet {field} fixed_value")
    return _positive(condition.get("value"), f"inlet {field}")


def _close(a: float, b: float, relative: float = 1e-8) -> bool:
    return math.isfinite(a) and math.isclose(a, b, rel_tol=relative, abs_tol=1e-12)


def _pressure_tolerance(numerics: dict) -> float:
    raw = _object(numerics.get("raw_settings"), "numerics raw_settings")
    value = raw.get("pressure_linear_tolerance")
    if type(value) is not str or _DECIMAL_RE.fullmatch(value) is None:
        raise ValueError("TH-03: pressure tolerance must be a decimal string")
    tolerance = float(value)
    if not math.isfinite(tolerance) or tolerance <= 0:
        raise ValueError("TH-03: pressure tolerance must be finite, positive")
    return tolerance


def _second_order_convection(numerics: dict) -> bool:
    selection = _object(numerics.get("selection"), "numerics selection")
    entries = _array(selection.get("entries"), "numerics selection entries")
    convection = []
    for entry in entries:
        item = _object(entry, "numerics selection entry")
        if (
            type(item.get("family")) is not str
            or type(item.get("configuration_key")) is not str
        ):
            raise ValueError("TH-03: malformed numerics selection entry")
        if item["family"] == "convection":
            convection.append(item["configuration_key"])
    return len(convection) == 1 and convection[0] in _SECOND_ORDER_CONVECTION


def audit(path: Path) -> dict:
    text = _path_text(path, "case")
    try:
        expected = _signature(os.stat(text))
    except OSError as exc:
        raise ValueError("TH-03: case is missing or unreadable") from exc
    mesh = read_hdf5(path)
    mesh_quality = audit_mesh(mesh)
    # Mesh and setup must come from the same file version: the setup is not
    # re-read from a path that may have been swapped since the mesh read.
    setup = _read_setup(text, expected)
    h, experimental_re, cf_reference = _reference()
    points = np.asarray(mesh["points"], dtype=float)
    cell_count = len(mesh["cell_offsets"]) - 1
    if points.ndim != 2 or points.shape[1] != 3 or not np.isfinite(points).all():
        raise ValueError("TH-03: invalid finite 3D mesh coordinates")
    if mesh["n_cells"] != cell_count:
        raise ValueError("TH-03: cell count metadata mismatch")
    if setup.get("units") != "SI" or setup.get("turbulence_model") != "k_omega_sst":
        raise ValueError("TH-03: expected SI, k-omega SST case")
    materials = _array(setup.get("materials"), "materials")
    if len(materials) != 1:
        raise ValueError("TH-03: expected one homogeneous fluid material")
    material = _object(materials[0], "material")
    rho = _positive(material.get("density"), "material density")
    mu = _positive(material.get("dynamic_viscosity"), "material dynamic viscosity")
    nu = mu / rho
    inlet = _bc(setup, "inlet")
    if inlet.get("type") != "inlet" or inlet.get("value_type") != "fixed":
        raise ValueError("TH-03: requires velocity Dirichlet inlet")
    velocity = _array(inlet.get("velocity_vector"), "inlet velocity_vector")
    if len(velocity) != 3:
        raise ValueError("TH-03: inlet velocity_vector must have 3 components")
    ux, uy, uz = (_number(component, "inlet velocity") for component in velocity)
    if ux <= 0 or uy != 0.0 or uz != 0.0:
        raise ValueError("TH-03: inlet velocity must be purely streamwise and positive")
    k = _scalar(inlet, "inlet", "k")
    omega = _scalar(inlet, "inlet", "omega")
    reynolds = ux * h / nu
    ratio = k / (nu * omega)
    intensity = math.sqrt(2.0 * k / 3.0) / ux
    initial = _object(setup.get("initial_condition"), "initial_condition")
    scalar_fields = _object(
        initial.get("scalar_fields"), "initial_condition scalar_fields"
    )
    omega_initial = _positive(scalar_fields.get("omega"), "initial omega")
    numerics = _object(setup.get("numerics"), "numerics")
    pressure_tol = _pressure_tolerance(numerics)
    pmin = points.min(axis=0) / h
    pmax = points.max(axis=0) / h
    outlet = points[np.isclose(points[:, 0] / h, 50, atol=1e-9)]
    step = points[np.isclose(points[:, 0] / h, 0, atol=1e-9)]
    if not len(outlet) or not len(step):
        raise ValueError("TH-03: missing outlet or step mesh vertices")
    floor_exit = float(outlet[:, 1].min() / h)
    step_height_over_h = float((step[:, 1].min()) / h)
    geobounds = np.allclose(pmin, [-130, 0, 0], atol=1e-6) and np.allclose(
        pmax, [50, 9, 1], atol=1e-6
    )
    # Estimate ONLY using the upstream measured Cf; true y+ requires the
    # converged local CFDX wall traction, especially around reattachment.
    y_at_step = np.sort(np.unique(np.round(step[:, 1] / h, 12)))
    positive = y_at_step[y_at_step > 1e-10]
    if not len(positive):
        raise ValueError("TH-03: no positive wall-normal step vertex")
    near_step_y = float(positive.min() * h)
    friction_velocity = ux * math.sqrt(cf_reference / 2.0)
    rough_yplus = 0.5 * near_step_y * friction_velocity / nu
    wall = _bc(setup, "lowerWall")
    wall_kinds = {
        field: condition["type"]
        for field, condition in _scalar_conditions(wall, "lowerWall").items()
    }
    wall_resolved = (
        wall.get("type") == "wall"
        and wall.get("value_type") == "wall_no_slip"
        and wall_kinds
        == {
            "k": "wall_k_zero",
            "omega": "wall_omega_sst",
        }
    )
    second_order = _second_order_convection(numerics)
    derived = (
        nu,
        reynolds,
        ratio,
        intensity,
        friction_velocity,
        rough_yplus,
        floor_exit,
        step_height_over_h,
        *pmin.tolist(),
        *pmax.tolist(),
    )
    if not all(math.isfinite(value) for value in derived):
        raise ValueError("TH-03: non-finite derived contract quantities")
    # The frozen CMP32 experiment is a straight recovery duct with measured
    # x/h=-4 approach profiles. The reconstructed tutorial has straight
    # EXTERNAL walls: its internal block interface rises to y/h=3.125 at exit.
    # Do not confuse the internal partition with a sloping physical wall.
    checks = {
        "six_block_domain_bounding_box": bool(geobounds),
        "inlet_nut_over_nu_matches_documented_openfoam_0p009": _close(
            ratio, NOMINAL_INLET_VISCOSITY_RATIO, 1e-3
        ),
        "inlet_turbulence_intensity_matches_nominal_openfoam_0p061percent": _close(
            intensity, 0.00061, 0.01
        ),
        "experimental_Re_h_37500": _close(reynolds, experimental_re, 1e-3),
        "straight_recovery_floor_at_outlet": abs(floor_exit) < 1e-8,
        "measured_x_over_h_minus4_profile_declared": False,
        "wall_model_matches_openfoam_wall_functions": False,
        "second_order_convection_selected": second_order,
    }
    return {
        "case_file": text,
        "cells": int(cell_count),
        "dimensions": {
            "bounds_min_over_h": pmin.tolist(),
            "bounds_max_over_h": pmax.tolist(),
            "outlet_lower_wall_y_over_h": floor_exit,
            "wall_height_at_step_over_h": step_height_over_h,
        },
        "physics": {
            "step_height_m": h,
            "inlet_velocity_m_s": ux,
            "density_kg_m3": rho,
            "kinematic_viscosity_m2_s": nu,
            "reynolds_h": reynolds,
            "experimental_reynolds_h": experimental_re,
            "inlet_k_m2_s2": k,
            "inlet_omega_s_inverse": omega,
            "initial_omega_s_inverse": omega_initial,
            "inlet_nut_over_nu": ratio,
            "inlet_turbulence_intensity": intensity,
            "nominal_openfoam_inlet_nut_over_nu": NOMINAL_INLET_VISCOSITY_RATIO,
            "estimated_first_cell_yplus_from_upstream_experimental_cf": rough_yplus,
            "yplus_note": "diagnostic estimate, NOT converged-CFD wall y+",
            "wall_resolved_sst": wall_resolved,
            "pressure_linear_tolerance": pressure_tol,
        },
        "checks": checks,
        "mesh_status": (
            "SURROGATE_GEOMETRY_ONLY"
            if geobounds and mesh_quality["status"] == "PASS_GEOMETRY_ONLY"
            else "FAIL_GEOMETRY"
        ),
        "mesh_quality": mesh_quality,
        "experimental_comparability": "NOT_COMPARABLE",
        "physical_qualification": "NOT_QUALIFIED",
        "warnings": [
            "OpenFOAM-style reconstructed mesh is not native blockMesh polyMesh.",
            "NASA nominal Re_h=36000 is not the frozen experimental Re_h=37500.",
            "Experimental measured approach profiles not supplied; uniform inlet is not equivalent.",
            "Exterior walls are straight, but exact OpenFOAM blockMesh grading is not verified.",
            "Wall-resolved SST and OpenFOAM wall functions are different models.",
            "No convergence field, mass budget, profile, Cf, Cp or three-grid GCI is certified here.",
        ],
    }


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("case", type=Path)
    ap.add_argument("--output", type=Path)
    args = ap.parse_args()
    try:
        result = audit(args.case)
        serialized = json.dumps(result, indent=2, allow_nan=False) + "\n"
        if args.output:
            _write_report(args.output, serialized)
    except (OSError, ValueError) as exc:
        print(f"TH-03 case contract audit ERROR: {exc}", file=sys.stderr)
        return 2
    print(serialized, end="")
    # A preflight is useful even when it cannot qualify the physics.
    # 2 means geometry is broken, not merely 'not yet qualified'.
    return 2 if result["mesh_status"] == "FAIL_GEOMETRY" else 0


if __name__ == "__main__":
    raise SystemExit(main())
