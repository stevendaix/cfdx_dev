"""Fail-closed validation for the TH campaign runner (no physical PASS)."""

from __future__ import annotations

import copy
import json
import os
import sys
from pathlib import Path

import h5py
import pytest

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from scripts import run_thermohydraulic_cases as campaign

CELLS = {"coarse": 20000, "medium": 80000, "fine": 320000}


def write_evidence(run_dir: Path, cells: int = 20000, mutate=None) -> None:
    (run_dir / "benchmark_observables").mkdir(parents=True, exist_ok=True)
    files = {
        "execution.json": {
            "format": "CFDX-EXECUTION",
            "process_exit_code": 0,
            "converged": True,
            "iterations": 10,
        },
        "convergence.json": {
            "format": "CFDX-CONVERGENCE",
            "converged": True,
            "history": [
                {
                    "momentum_equation_residual_rhs_relative": 1e-9,
                    "continuity_normalized": 1e-9,
                }
            ],
        },
        "benchmark_observables/mass_conservation.json": {
            "format": "CFDX-THERMOHYDRAULIC-CONSERVATION",
            "physical_qualification": "NOT_QUALIFIED",
            "cells": cells,
            "global_mass_imbalance_relative": 1e-9,
            "maximum_cell_mass_imbalance_relative": 1e-9,
        },
        "energy_convergence.json": {
            "converged": True,
            "linear_solver_converged": True,
            "global_energy_balance_passed": True,
            "local_energy_balance_passed": True,
            "temperature_admissibility_passed": True,
            "global_balance_normalized": 1e-9,
            "max_cell_residual_normalized": 1e-9,
        },
        "energy_summary.json": {"min_temperature": 300.0, "max_temperature": 310.0},
    }
    if mutate is not None:
        mutate(files)
    for name, data in files.items():
        (run_dir / name).write_text(
            data if isinstance(data, str) else json.dumps(data), encoding="utf-8"
        )
    (run_dir / "benchmark_observables/cell_fields.csv").write_text("x\n1\n")
    (run_dir / "benchmark_observables/face_fluxes.csv").write_text("x\n1\n")


def fake_solver(tmp_path: Path, body: str = "exit 0") -> Path:
    solver = tmp_path / "solver.sh"
    solver.write_text("#!/bin/sh\n" + body + "\n", encoding="utf-8")
    solver.chmod(0o755)
    return solver


def writing_solver(tmp_path: Path) -> Path:
    """Solver that writes fresh valid TH-07 evidence into --output-dir."""
    script = tmp_path / "writing_solver.py"
    script.write_text(
        "import json, sys\n"
        "from pathlib import Path\n"
        "out = Path(sys.argv[sys.argv.index('--output-dir') + 1])\n"
        "mesh = Path(sys.argv[sys.argv.index('--mesh') + 1])\n"
        f"cells = {CELLS!r}[mesh.name.split('.')[0]]\n"
        "(out / 'benchmark_observables').mkdir(parents=True, exist_ok=True)\n"
        "def w(name, data):\n"
        "    (out / name).write_text(json.dumps(data))\n"
        "w('execution.json', {'format': 'CFDX-EXECUTION', 'process_exit_code': 0,"
        " 'converged': True, 'iterations': 10})\n"
        "w('convergence.json', {'format': 'CFDX-CONVERGENCE', 'converged': True,"
        " 'history': [{'momentum_equation_residual_rhs_relative': 1e-9,"
        " 'continuity_normalized': 1e-9}]})\n"
        "w('benchmark_observables/mass_conservation.json',"
        " {'format': 'CFDX-THERMOHYDRAULIC-CONSERVATION',"
        " 'physical_qualification': 'NOT_QUALIFIED', 'cells': cells,"
        " 'global_mass_imbalance_relative': 1e-9,"
        " 'maximum_cell_mass_imbalance_relative': 1e-9})\n"
        "w('energy_convergence.json', {'converged': True,"
        " 'linear_solver_converged': True, 'global_energy_balance_passed': True,"
        " 'local_energy_balance_passed': True,"
        " 'temperature_admissibility_passed': True,"
        " 'global_balance_normalized': 1e-9,"
        " 'max_cell_residual_normalized': 1e-9})\n"
        "w('energy_summary.json', {'min_temperature': 300.0,"
        " 'max_temperature': 310.0})\n"
        "(out / 'benchmark_observables/cell_fields.csv').write_text('x\\n1\\n')\n"
        "(out / 'benchmark_observables/face_fluxes.csv').write_text('x\\n1\\n')\n",
        encoding="utf-8",
    )
    solver = fake_solver(tmp_path, f'exec "{sys.executable}" "{script}" "$@"')
    return solver


def run_dict() -> dict:
    return {
        "mesh_id": "coarse",
        "case_file": "case.cfdx.h5",
        "cells": 20000,
        "max_iterations": 10,
    }


def example_cases(*ids: str) -> list:
    data = json.loads(
        (ROOT / "benchmarks/thermohydraulics/campaign.example.json").read_text(
            encoding="utf-8"
        )
    )
    return [copy.deepcopy(c) for c in data["cases"] if c["id"] in ids]


def make_th07_case(path: Path, scenario: str, cells: int, mutate=None) -> None:
    setup = {
        "source_metadata": {
            "benchmark_case": "TH-07",
            "benchmark_scenario": scenario,
        },
        "radiation_model": "none",
        "turbulence_model": "sst",
        "energy_model": "conjugate" if scenario == "Gr_0" else "buoyant",
        "materials": [
            {
                "extra_properties": {
                    "turbulent_prandtl": "0.85",
                    "thermal_expansion_coefficient": "0.003",
                }
            }
        ],
        "gravity_vector": "0 -9.81 0",
    }
    if mutate is not None:
        mutate(setup)
    path.parent.mkdir(parents=True, exist_ok=True)
    with h5py.File(path, "w") as h5:
        h5.attrs["format"] = "CFDX-HDF5-mesh-v1"
        h5.attrs["n_cells"] = str(cells)
        h5.attrs["case_setup_json"] = json.dumps(setup)


# --- run_one: stale / coerced / malformed evidence never promotes ----------


def test_stale_evidence_does_not_promote_silent_solver(tmp_path: Path) -> None:
    case = tmp_path / "case.cfdx.h5"
    case.write_bytes(b"dummy")
    out = tmp_path / "out"
    write_evidence(out / "TH-07/Gr_0/coarse")
    result = campaign.run_one(
        fake_solver(tmp_path), tmp_path, out, "TH-07", {"id": "Gr_0"}, run_dict(), 10
    )
    assert result["status"] == "INCOMPLETE_OR_FAIL"
    assert result["solver_executed"] is True


def test_fresh_evidence_still_executes_unqualified(tmp_path: Path) -> None:
    case = tmp_path / "coarse.cfdx.h5"
    case.write_bytes(b"dummy")
    run = run_dict() | {"case_file": "coarse.cfdx.h5"}
    result = campaign.run_one(
        writing_solver(tmp_path),
        tmp_path,
        tmp_path / "out",
        "TH-07",
        {"id": "Gr_0"},
        run,
        30,
    )
    assert result["status"] == "EXECUTED_UNQUALIFIED", result
    assert result["physical_qualification"] == "NOT_QUALIFIED"
    assert len(result["files_sha256"]) == 7


@pytest.mark.parametrize(
    "mutate",
    [
        lambda f: f["convergence.json"]["history"][0].__setitem__(
            "momentum_equation_residual_rhs_relative", False
        ),
        lambda f: f["convergence.json"]["history"][0].__setitem__(
            "continuity_normalized", "0"
        ),
        lambda f: f["benchmark_observables/mass_conservation.json"].__setitem__(
            "global_mass_imbalance_relative", "0"
        ),
        lambda f: f["energy_convergence.json"].__setitem__(
            "global_balance_normalized", False
        ),
        lambda f: f["energy_summary.json"].__setitem__("min_temperature", True),
        lambda f: f["execution.json"].__setitem__("iterations", "-5"),
        lambda f: f["execution.json"].__setitem__("iterations", 0),
        lambda f: f.__setitem__("execution.json", "[1, 2]"),
        lambda f: f.__setitem__(
            "execution.json",
            '{"format": "CFDX-EXECUTION", "format": "CFDX-EXECUTION",'
            ' "process_exit_code": 0, "converged": true, "iterations": 1}',
        ),
    ],
)
def test_coerced_or_malformed_evidence_rejected(tmp_path: Path, mutate) -> None:
    case = tmp_path / "case.cfdx.h5"
    case.write_bytes(b"dummy")
    out = tmp_path / "out"
    # Pre-planted evidence is cleared; emulate a solver writing the mutated
    # payload by copying it in from a staging tree.
    staging = tmp_path / "staging"
    write_evidence(staging, mutate=mutate)
    solver = fake_solver(
        tmp_path,
        'out=""; prev=""; for a in "$@"; do '
        'if [ "$prev" = "--output-dir" ]; then out="$a"; fi; prev="$a"; done; '
        f'cp -r "{staging}/." "$out/"',
    )
    result = campaign.run_one(
        solver, tmp_path, out, "TH-07", {"id": "Gr_0"}, run_dict(), 10
    )
    assert result["status"] == "INCOMPLETE_OR_FAIL"
    assert "true_residual_max" not in result


def test_non_executable_solver_is_reported_not_raised(tmp_path: Path) -> None:
    case = tmp_path / "case.cfdx.h5"
    case.write_bytes(b"dummy")
    solver = tmp_path / "noexec"
    solver.write_text("not a binary", encoding="utf-8")
    result = campaign.run_one(
        solver, tmp_path, tmp_path / "out", "TH-07", {"id": "Gr_0"}, run_dict(), 10
    )
    assert result["status"] == "INCOMPLETE_OR_FAIL"
    assert result["solver_executed"] is False


def test_solver_log_symlink_does_not_truncate_victim(tmp_path: Path) -> None:
    case = tmp_path / "case.cfdx.h5"
    case.write_bytes(b"dummy")
    victim = tmp_path / "victim.txt"
    victim.write_text("PRECIOUS", encoding="utf-8")
    run_dir = tmp_path / "out/TH-07/Gr_0/coarse"
    run_dir.mkdir(parents=True)
    (run_dir / "solver.log").symlink_to(victim)
    campaign.run_one(
        fake_solver(tmp_path),
        tmp_path,
        tmp_path / "out",
        "TH-07",
        {"id": "Gr_0"},
        run_dict(),
        10,
    )
    assert victim.read_text(encoding="utf-8") == "PRECIOUS"


def test_solver_modifying_case_file_fails(tmp_path: Path) -> None:
    case = tmp_path / "coarse.cfdx.h5"
    case.write_bytes(b"dummy")
    solver = fake_solver(tmp_path, f'printf x >> "{case}"')
    run = run_dict() | {"case_file": "coarse.cfdx.h5"}
    result = campaign.run_one(
        solver, tmp_path, tmp_path / "out", "TH-07", {"id": "Gr_0"}, run, 10
    )
    assert result["status"] == "INCOMPLETE_OR_FAIL"


def test_invalid_timeout_and_mesh_id_fail_closed(tmp_path: Path) -> None:
    case = tmp_path / "case.cfdx.h5"
    case.write_bytes(b"dummy")
    for timeout, run in [
        (0, run_dict()),
        (10**9, run_dict()),
        (10, run_dict() | {"mesh_id": "m" * 500}),
    ]:
        result = campaign.run_one(
            fake_solver(tmp_path),
            tmp_path,
            tmp_path / "out",
            "TH-07",
            {"id": "Gr_0"},
            run,
            timeout,
        )
        assert result["status"] == "INCOMPLETE_OR_FAIL"
        assert result["solver_executed"] is False


# --- preflight: strict campaign contract -----------------------------------


@pytest.mark.parametrize(
    "mutate",
    [
        lambda d: d.__setitem__("schema_version", True),
        lambda d: d.__setitem__("schema_version", 1.0),
        lambda d: d.__setitem__("bogus", 1),
        lambda d: d["cases"][0].__setitem__("bogus", 1),
        lambda d: d["cases"][0]["scenarios"][0]["runs"][0].__setitem__(
            "cells", 20000.9
        ),
        lambda d: d["cases"][0]["scenarios"][0]["runs"][0].__setitem__(
            "cells", 10**400
        ),
        lambda d: d["cases"][0]["scenarios"][0]["runs"][0].__setitem__(
            "mesh_id", "m" * 5000
        ),
        lambda d: d["cases"][0]["scenarios"][0].__setitem__(
            "runs",
            [
                {
                    "mesh_id": f"m{i}",
                    "case_file": f"c{i}.cfdx.h5",
                    "cells": 1000 + i,
                    "characteristic_h": 1.0 / (i + 1),
                    "max_iterations": 1,
                }
                for i in range(100)
            ],
        ),
        lambda d: d["cases"][0]["scenarios"][0]["runs"][1].__setitem__(
            "case_file",
            d["cases"][0]["scenarios"][0]["runs"][0]["case_file"],
        ),
    ],
)
def test_preflight_rejects_malformed_campaign(tmp_path: Path, mutate) -> None:
    data = {"schema_version": 1, "cases": example_cases("TH-03")}
    mutate(data)
    with pytest.raises(campaign.CampaignError):
        campaign.preflight(data, tmp_path, None)


def test_preflight_rejects_non_dict_and_unhashable(tmp_path: Path) -> None:
    with pytest.raises(campaign.CampaignError):
        campaign.preflight([1], tmp_path, None)  # type: ignore[arg-type]
    data = {"schema_version": 1, "cases": example_cases("TH-03")}
    data["cases"][0]["scenarios"][0]["id"] = ["x"]
    with pytest.raises(campaign.CampaignError):
        campaign.preflight(data, tmp_path, None)


def test_preflight_rejects_hardlink_alias(tmp_path: Path) -> None:
    data = {"schema_version": 1, "cases": example_cases("TH-03")}
    runs = data["cases"][0]["scenarios"][0]["runs"]
    first = tmp_path / runs[0]["case_file"]
    first.parent.mkdir(parents=True)
    first.write_bytes(b"dummy")
    second = tmp_path / runs[1]["case_file"]
    os.link(first, second)
    with pytest.raises(campaign.CampaignError, match="hardlink alias"):
        campaign.preflight(data, tmp_path, None)


# --- HDF5 case contract -----------------------------------------------------


@pytest.mark.parametrize(
    "mutate",
    [
        lambda s: s["materials"][0]["extra_properties"].__setitem__(
            "turbulent_prandtl", True
        ),
        lambda s: s["materials"][0]["extra_properties"].__setitem__(
            "thermal_expansion_coefficient", "banana"
        ),
        lambda s: s.__setitem__("gravity_vector", "0 0 0"),
        lambda s: s.__setitem__("materials", ["not-a-dict"]),
        lambda s: s["materials"][0].__setitem__("extra_properties", ["x"]),
    ],
)
def test_th07_physics_rejects_coerced_or_malformed(tmp_path: Path, mutate) -> None:
    path = tmp_path / "case.cfdx.h5"
    make_th07_case(path, "Gr_640000", 20000, mutate)
    with pytest.raises(campaign.CampaignError):
        campaign.validate_native_case_physics(
            path, "TH-07", "Gr_640000", "RANS_SST", 20000
        )


def test_th07_physics_accepts_producer_forms(tmp_path: Path) -> None:
    # extra_properties strings, gravity "gx gy gz", n_cells text attribute.
    path = tmp_path / "case.cfdx.h5"
    make_th07_case(path, "Gr_640000", 20000)
    campaign.validate_native_case_physics(path, "TH-07", "Gr_640000", "RANS_SST", 20000)


def test_n_cells_float_rejected(tmp_path: Path) -> None:
    path = tmp_path / "case.cfdx.h5"
    make_th07_case(path, "Gr_640000", 20000)
    with h5py.File(path, "r+") as h5:
        del h5.attrs["n_cells"]
        h5.attrs["n_cells"] = 20000.9
    with pytest.raises(campaign.CampaignError, match="exact integer"):
        campaign.validate_native_case_physics(
            path, "TH-07", "Gr_640000", "RANS_SST", 20000
        )


# --- main: source protection and completeness -------------------------------


def test_main_duplicate_keys_and_report_overwrite_refused(tmp_path: Path) -> None:
    camp = tmp_path / "campaign-report.json"
    original = (
        '{"schema_version": 999, "schema_version": 1, "cases": '
        + json.dumps(example_cases("TH-03"))
        + "}"
    )
    camp.write_text(original, encoding="utf-8")
    rc = campaign.main(
        ["--campaign", str(camp), "--check-only", "--output", str(tmp_path)]
    )
    assert rc == 2
    assert camp.read_text(encoding="utf-8") == original


def test_main_output_is_file_and_fifo_campaign(tmp_path: Path) -> None:
    camp = tmp_path / "campaign.json"
    camp.write_text(
        json.dumps({"schema_version": 1, "cases": example_cases("TH-03")}),
        encoding="utf-8",
    )
    output_file = tmp_path / "afile"
    output_file.write_text("x", encoding="utf-8")
    assert (
        campaign.main(
            ["--campaign", str(camp), "--check-only", "--output", str(output_file)]
        )
        == 2
    )
    fifo = tmp_path / "fifo.json"
    os.mkfifo(fifo)
    assert (
        campaign.main(
            ["--campaign", str(fifo), "--check-only", "--output", str(tmp_path / "o")]
        )
        == 2
    )


def test_main_blocked_selected_case_makes_campaign_incomplete(
    tmp_path: Path,
) -> None:
    cases = example_cases("TH-01", "TH-07")
    th07 = next(c for c in cases if c["id"] == "TH-07")
    for scenario in th07["scenarios"]:
        for run in scenario["runs"]:
            make_th07_case(tmp_path / run["case_file"], scenario["id"], run["cells"])
    camp = tmp_path / "campaign.json"
    camp.write_text(json.dumps({"schema_version": 1, "cases": cases}), encoding="utf-8")
    rc = campaign.main(
        [
            "--campaign",
            str(camp),
            "--solver",
            str(writing_solver(tmp_path)),
            "--output",
            str(tmp_path / "out"),
            "--timeout",
            "30",
        ]
    )
    assert rc == 2
    report = json.loads((tmp_path / "out/campaign-report.json").read_text())
    assert report["status"] == "INCOMPLETE_OR_FAIL"
    assert len(report["runs"]) == 12
    assert all(r["status"] == "EXECUTED_UNQUALIFIED" for r in report["runs"])
