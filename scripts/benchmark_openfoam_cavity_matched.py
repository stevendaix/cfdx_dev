#!/usr/bin/env python3
"""Matched physical input cavity, OpenFOAM and CFDX on one polyMesh."""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import re
import subprocess
import time
from pathlib import Path

import numpy as np
from cfdx.io.adapters.openfoam import OpenFOAMAdapter
from cfdx.io.hdf5_writer import write_case_cfdx_h5
from cfdx.io.interfaces import ConversionResult
from cfdx.io.schema import (
    BCType,
    BCValueType,
    BoundarySpec,
    InitialCondition,
    MaterialSpec,
    NumericalSelection,
    NumericalSelectionConfig,
    SourceInfo,
)


def write_foam(case: Path, relative: str, body: str, cls: str = "dictionary") -> None:
    path = case / relative
    path.parent.mkdir(parents=True, exist_ok=True)
    header = (
        "FoamFile\n{\n version 2.0;\n format ascii;\n"
        f" class {cls};\n object {path.name};\n}}\n"
    )
    path.write_text(header + body + "\n", encoding="utf-8")


def make_case(case: Path, n: int, budget: int) -> None:
    write_foam(
        case,
        "system/blockMeshDict",
        f"""
convertToMeters 1;
vertices ((0 0 0) (1 0 0) (1 1 0) (0 1 0)
          (0 0 0.01) (1 0 0.01) (1 1 0.01) (0 1 0.01));
blocks (hex (0 1 2 3 4 5 6 7) ({n} {n} 1) simpleGrading (1 1 1));
edges ();
boundary
(
    lid {{ type wall; faces ((3 7 6 2)); }}
    walls {{ type wall; faces ((0 1 5 4) (0 4 7 3) (1 2 6 5)); }}
    emptyPlanes {{ type empty; faces ((0 3 2 1) (4 5 6 7)); }}
);
mergePatchPairs ();
""",
    )
    write_foam(
        case,
        "system/controlDict",
        f"""
application simpleFoam;
startFrom startTime;
startTime 0;
stopAt endTime;
endTime {budget};
deltaT 1;
writeControl timeStep;
writeInterval {budget};
purgeWrite 0;
writeFormat ascii;
writePrecision 16;
writeCompression off;
timeFormat general;
timePrecision 12;
runTimeModifiable false;
""",
    )
    write_foam(
        case,
        "system/fvSchemes",
        """
ddtSchemes { default steadyState; }
gradSchemes { default Gauss linear; }
divSchemes {
    default none;
    div(phi,U) bounded Gauss upwind;
    div((nuEff*dev2(T(grad(U))))) Gauss linear;
}
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
""",
    )
    write_foam(
        case,
        "system/fvSolution",
        """
solvers {
    p { solver PCG; preconditioner DIC; tolerance 1e-11; relTol 0; }
    U { solver smoothSolver; smoother symGaussSeidel; tolerance 1e-11; relTol 0; }
}
SIMPLE {
    nNonOrthogonalCorrectors 0;
    pRefCell 0;
    pRefValue 0;
    residualControl { p 1e-8; U 1e-8; }
}
relaxationFactors { fields { p 0.3; } equations { U 0.7; } }
""",
    )
    write_foam(
        case,
        "constant/transportProperties",
        "transportModel Newtonian;\nnu [0 2 -1 0 0 0 0] 0.01;",
    )
    write_foam(case, "constant/turbulenceProperties", "simulationType laminar;")
    write_foam(
        case,
        "0/U",
        """
dimensions [0 1 -1 0 0 0 0];
internalField uniform (0 0 0);
boundaryField {
    lid { type fixedValue; value uniform (1 0 0); }
    walls { type fixedValue; value uniform (0 0 0); }
    emptyPlanes { type empty; }
}
""",
        "volVectorField",
    )
    write_foam(
        case,
        "0/p",
        """
dimensions [0 2 -2 0 0 0 0];
internalField uniform 0;
boundaryField {
    lid { type zeroGradient; }
    walls { type zeroGradient; }
    emptyPlanes { type empty; }
}
""",
        "volScalarField",
    )


def run(command: list[str], log: Path, env: dict[str, str]) -> dict:
    start = time.perf_counter()
    with log.open("w", encoding="utf-8") as stream:
        try:
            result = subprocess.run(
                command,
                stdout=stream,
                stderr=subprocess.STDOUT,
                env=env,
                check=False,
                timeout=1200,
            )
            status = result.returncode
        except subprocess.TimeoutExpired:
            status = 124
    return {
        "command": command,
        "exit_code": status,
        "wall_s": time.perf_counter() - start,
    }


def import_case(case: Path, target: Path, n: int, budget: int) -> dict:
    source = SourceInfo(solver="OpenFOAM", format="openfoam")
    result = ConversionResult(source=source)
    if not OpenFOAMAdapter().convert(case, result) or result.mesh is None:
        raise ValueError("OpenFOAM polyMesh import rejected")
    setup = result.setup
    if setup is None:
        raise ValueError("missing setup")
    mesh = result.mesh["cfdx_csr"]
    if mesh["n_cells"] != n * n:
        raise ValueError("unexpected cell count")
    setup.physics_model = "incompressible_laminar"
    setup.turbulence_model = "laminar"
    setup.energy_model = "isothermal"
    setup.transient = False
    setup.solver_mode = "steady"
    setup.materials = [MaterialSpec(name="fluid", density=1.0, dynamic_viscosity=0.01)]
    setup.initial_condition = InitialCondition(
        velocity_vector=[0.0, 0.0, 0.0], pressure=0.0
    )
    setup.boundary_conditions = [
        BoundarySpec(
            patch_name="lid",
            type=BCType.WALL,
            value_type=BCValueType.FIXED,
            velocity_vector=[1.0, 0.0, 0.0],
        ),
        BoundarySpec(
            patch_name="walls",
            type=BCType.WALL,
            value_type=BCValueType.WALL_NO_SLIP,
            velocity_vector=[0.0, 0.0, 0.0],
        ),
        BoundarySpec(
            patch_name="emptyPlanes",
            type=BCType.EMPTY,
            value_type=BCValueType.ZERO_GRADIENT,
        ),
    ]
    setup.numerics.max_iterations = budget
    setup.numerics.momentum_scheme = "first_order"
    setup.numerics.coupled_solver = "SIMPLE"
    setup.numerics.under_relaxation_momentum = 0.7
    setup.numerics.under_relaxation_pressure = 0.3
    setup.numerics.selection = NumericalSelectionConfig(
        entries=[
            NumericalSelection(
                family="gradient", configuration_key="numerics.gradient.gauss"
            ),
            NumericalSelection(
                family="convection", configuration_key="numerics.convection.upwind"
            ),
            NumericalSelection(
                family="pressure_velocity", configuration_key="pressure_velocity.simple"
            ),
        ],
        required_families=["gradient", "convection", "pressure_velocity"],
    )
    write_case_cfdx_h5(result, target)
    return mesh


def foam_field(path: Path, count: int, dimension: int) -> np.ndarray:
    content = path.read_text(encoding="utf-8")
    match = re.search(r"internalField\s+([^;]+);", content, re.DOTALL)
    if match is None:
        raise ValueError(f"missing internalField in {path}")
    raw = match.group(1).strip()
    if raw.startswith("uniform "):
        values = np.fromstring(raw[8:].replace("(", "").replace(")", ""), sep=" ")
        if values.size != dimension or not np.isfinite(values).all():
            raise ValueError(f"invalid uniform field {path}")
        return np.tile(values, (count, 1))
    parsed = re.fullmatch(r"nonuniform\s+List<\w+>\s+(\d+)\s*\((.*)\)", raw, re.DOTALL)
    if parsed is None or int(parsed.group(1)) != count:
        raise ValueError(f"invalid nonuniform count in {path}")
    values = np.fromstring(parsed.group(2).replace("(", " ").replace(")", " "), sep=" ")
    if values.size != count * dimension or not np.isfinite(values).all():
        raise ValueError(f"invalid field data {path}")
    return values.reshape(count, dimension)


def reference_centres(mesh: dict) -> np.ndarray:
    centres = []
    for cell in range(mesh["n_cells"]):
        faces = mesh["cell_faces"][
            mesh["cell_offsets"][cell] : mesh["cell_offsets"][cell + 1]
        ]
        vertices = set()
        for face_index in faces:
            face = int(face_index)
            begin, end = mesh["face_offsets"][face : face + 2]
            vertices.update(mesh["face_vertices"][begin:end])
        if len(vertices) != 8:
            raise ValueError("matched fixture requires orthogonal hexahedra")
        centres.append(np.mean(mesh["points"][sorted(vertices)], axis=0))
    return np.asarray(centres)


def compare(case: Path, mesh: dict, directory: Path) -> dict:
    times = sorted(
        (
            p
            for p in case.iterdir()
            if p.is_dir() and re.fullmatch(r"\d+(?:\.\d+)?", p.name)
        ),
        key=lambda p: float(p.name),
    )
    latest = times[-1]
    if float(latest.name) <= 0.0:
        raise ValueError("OpenFOAM has no advanced field")
    count = mesh["n_cells"]
    of_u = foam_field(latest / "U", count, 3)
    of_p = foam_field(latest / "p", count, 1).ravel()
    data = np.genfromtxt(
        directory / "benchmark_observables/cell_fields.csv", delimiter=",", names=True
    )
    data = np.sort(data, order="cell_id")
    if len(data) != count or not np.array_equal(data["cell_id"], np.arange(count)):
        raise ValueError("invalid CFDX cell mapping")
    centres = np.column_stack([data[k] for k in ("x_m", "y_m", "z_m")])
    np.testing.assert_allclose(centres, reference_centres(mesh), rtol=0.0, atol=1e-12)
    u = np.column_stack([data[k] for k in ("u_x_m_s", "u_y_m_s", "u_z_m_s")])
    p = data["p_static_Pa"]
    if not np.isfinite(u).all() or not np.isfinite(p).all():
        raise ValueError("nonfinite CFDX field")
    # OpenFOAM incompressible pressure is kinematic. rho=1 kg/m^3 here.
    p = p - np.mean(p)
    of_p = of_p - np.mean(of_p)
    neighbour = mesh["neighbour"]
    internal = np.flatnonzero(neighbour >= 0)
    of_flux = foam_field(latest / "phi", len(internal), 1).ravel()
    # Verify actual normal boundary flux rather than assume continuity.
    phi_text = (latest / "phi").read_text(encoding="utf-8")
    for patch in ("lid", "walls"):
        match = re.search(r"\b" + patch + r"\s*\{([^}]+)\}", phi_text, re.DOTALL)
        if match is None:
            raise ValueError(f"missing flux patch {patch}")
        value = re.search(r"value\s+([^;]+);", match.group(1), re.DOTALL)
        if value is None:
            raise ValueError(f"missing flux value {patch}")
        if value.group(1).strip() != "uniform 0":
            # Other equivalent representations must be explicitly decoded.
            raw = value.group(1).strip()
            if raw.startswith("uniform "):
                boundary = np.asarray([float(raw[8:])])
            else:
                parsed = re.fullmatch(
                    r"nonuniform\s+List<scalar>\s+(\d+)\s*\((.*)\)", raw, re.DOTALL
                )
                if parsed is None:
                    raise ValueError(f"unsupported boundary flux {patch}")
                boundary = np.fromstring(parsed.group(2), sep=" ")
                if boundary.size != int(parsed.group(1)):
                    raise ValueError(f"invalid boundary flux count {patch}")
            if not np.isfinite(boundary).all() or np.max(np.abs(boundary)) > 1e-14:
                raise ValueError(f"nonzero impermeable flux {patch}")
    net = np.zeros(count)
    np.add.at(net, mesh["owner"][internal], of_flux)
    np.add.at(net, neighbour[internal], -of_flux)
    cfdx_net = data["cell_net_mass_flux_kg_s"]
    if not np.isfinite(cfdx_net).all():
        raise ValueError("nonfinite CFDX flux balance")
    # Save aligned values for independent plotting and comparison.
    np.savetxt(
        directory / "matched_fields.csv",
        np.column_stack((centres, of_u, u, of_p, p, net, cfdx_net)),
        delimiter=",",
        header="x,y,z,of_ux,of_uy,of_uz,cfdx_ux,cfdx_uy,cfdx_uz,of_p_meanfree,cfdx_p_meanfree,of_net,cfdx_net",
        comments="",
    )
    return {
        "openfoam_time": latest.name,
        "cells": count,
        "velocity_relative_l2": float(np.linalg.norm(u - of_u) / np.linalg.norm(of_u)),
        "velocity_linf_m_s": float(np.max(np.abs(u - of_u))),
        "pressure_meanfree_relative_l2": float(
            np.linalg.norm(p - of_p) / np.linalg.norm(of_p)
        ),
        "openfoam_cell_net_linf_kg_s": float(np.max(np.abs(net))),
        "cfdx_cell_net_linf_kg_s": float(np.max(np.abs(cfdx_net))),
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--solver", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--side", required=True, type=int, choices=[16, 32])
    parser.add_argument("--iterations", type=int, default=3000)
    args = parser.parse_args()
    root = args.out.resolve()
    root.mkdir(parents=True, exist_ok=False)
    case = root / "foam"
    env = {**os.environ, "OMP_NUM_THREADS": "1", "OPENBLAS_NUM_THREADS": "1"}
    report = {
        "classification": "MATCHED_PHYSICAL_INPUT_NOT_IDENTICAL_DISCRETE_OPERATOR",
        "runs": {},
    }
    try:
        make_case(case, args.side, args.iterations)
        setup_run = run(["blockMesh", "-case", str(case)], root / "blockMesh.log", env)
        report["blockMesh"] = setup_run
        if setup_run["exit_code"] != 0:
            raise RuntimeError("blockMesh failed")
        target = root / "cavity.cfdx.h5"
        mesh = import_case(case, target, args.side, args.iterations)
        report["polyMesh_sha256"] = {
            p.name: hashlib.sha256(p.read_bytes()).hexdigest()
            for p in sorted((case / "constant/polyMesh").iterdir())
            if p.is_file()
        }
        report["cfdx_sha256"] = hashlib.sha256(target.read_bytes()).hexdigest()
        of = run(["simpleFoam", "-case", str(case)], root / "simpleFoam.log", env)
        of["converged"] = of["exit_code"] == 0 and bool(
            re.search(
                r"SIMPLE solution converged",
                (root / "simpleFoam.log").read_text(),
                re.IGNORECASE,
            )
        )
        report["runs"]["openfoam"] = of
        modes = (
            ("legacy", "0", "0"),
            ("csr", "1", "0"),
            ("pc", "0", "1"),
            ("csr_pc", "1", "1"),
        )
        for label, flag, reuse in modes:
            directory = root / label
            result = run(
                [
                    str(args.solver.resolve()),
                    "--mesh",
                    str(target),
                    "--output-dir",
                    str(directory),
                    "--iterations",
                    str(args.iterations),
                    "--benchmark-export",
                ],
                root / f"{label}.log",
                {
                    **env,
                    "CFDX_SCALAR_CSR_ASSEMBLY": flag,
                    "CFDX_SCALAR_PC_REUSE": reuse,
                },
            )
            report["runs"][label] = result
            execution = directory / "execution.json"
            result["converged"] = (
                result["exit_code"] == 0
                and execution.is_file()
                and bool(json.loads(execution.read_text())["converged"])
            )
            try:
                result["comparison"] = compare(case, mesh, directory)
                result["iterations"] = json.loads(execution.read_text())["iterations"]
                result["pc_reuse_log"] = [
                    line
                    for line in (root / f"{label}.log").read_text().splitlines()
                    if line.startswith("MOMENTUM_PC_REUSE")
                ]
            except (OSError, ValueError, AssertionError, KeyError) as exc:
                result["comparison_error"] = str(exc)
        # Compare actual aligned fields, not just scalar errors against OF.
        # CSR-only must be exact; preconditioner changes may alter the
        # floating-point Krylov trajectory, not the converged physical state.
        reference = np.loadtxt(
            root / "legacy/matched_fields.csv", delimiter=",", skiprows=1
        )
        for label in ("csr", "pc", "csr_pc"):
            candidate = np.loadtxt(
                root / label / "matched_fields.csv", delimiter=",", skiprows=1
            )
            delta = np.abs(candidate - reference)
            equal = bool(np.array_equal(candidate, reference))
            max_u = float(np.max(delta[:, 6:9]))
            max_p = float(np.max(delta[:, 10]))
            max_mass = float(np.max(np.abs(candidate[:, 12])))
            report["runs"][label]["equivalence"] = {
                "exact": equal,
                "velocity_linf_m_s": max_u,
                "meanfree_pressure_linf_pa": max_p,
                "max_cell_mass_imbalance_kg_s": max_mass,
                "passed": equal
                if label == "csr"
                else max_u <= 1e-8 and max_p <= 1e-8 and max_mass <= 1e-12,
            }
    finally:
        (root / "matched_report.json").write_text(
            json.dumps(report, indent=2, allow_nan=False) + "\n"
        )
    runs = report["runs"]
    return int(
        not (
            len(runs) == 5
            and all(r["converged"] for r in runs.values())
            and all("comparison" in runs[k] for k in ("legacy", "csr", "pc", "csr_pc"))
            and all(runs[k]["equivalence"]["passed"] for k in ("csr", "pc", "csr_pc"))
        )
    )


if __name__ == "__main__":
    raise SystemExit(main())
