"""Fail-closed validation of the TH-03 case contract audit.

The persisted ``case_setup_json`` is solver evidence: nothing is coerced
(bool/string numbers, duplicate JSON keys, transverse inlet velocity), no
check is promoted from missing/unknown declarations, derived quantities
must stay finite, and the CLI report is created exclusively with clean
errors instead of tracebacks.
"""

from __future__ import annotations

import copy
import json
import os
import shutil
import subprocess
import sys
from pathlib import Path

import h5py
import pytest

from scripts import generate_th03_openfoam_blockmesh as g
from scripts.audit_th03_case_contract_v10 import audit

ROOT = Path(__file__).resolve().parents[2]


@pytest.fixture(scope="module")
def base_case(tmp_path_factory: pytest.TempPathFactory) -> Path:
    path = tmp_path_factory.mktemp("th03-contract") / "base.h5"
    g.write_case(
        path,
        g.make_structured_mesh("smoke"),
        mesh_source="independent six-block TH-03 fixture",
        inlet_omega=g.OMEGA_IN,
        initial_omega=g.OMEGA_INITIAL,
        max_iterations=2,
    )
    return path


@pytest.fixture(scope="module")
def base_setup(base_case: Path) -> dict:
    with h5py.File(base_case) as handle:
        return json.loads(handle.attrs["case_setup_json"])


def _case(
    tmp_path: Path,
    base_case: Path,
    base_setup: dict,
    mutate=None,
    *,
    raw: str | None = None,
    attr: object = None,
) -> Path:
    path = tmp_path / "case.h5"
    shutil.copy(base_case, path)
    with h5py.File(path, "r+") as handle:
        if attr is not None:
            del handle.attrs["case_setup_json"]
            handle.attrs["case_setup_json"] = attr
        elif raw is not None:
            handle.attrs["case_setup_json"] = raw
        else:
            setup = copy.deepcopy(base_setup)
            if mutate is not None:
                mutate(setup)
            handle.attrs["case_setup_json"] = json.dumps(setup)
    return path


def _inlet(setup: dict) -> dict:
    return next(x for x in setup["boundary_conditions"] if x["patch_name"] == "inlet")


def _wall(setup: dict) -> dict:
    return next(
        x for x in setup["boundary_conditions"] if x["patch_name"] == "lowerWall"
    )


def _convection(setup: dict) -> dict:
    return next(
        x
        for x in setup["numerics"]["selection"]["entries"]
        if x["family"] == "convection"
    )


def test_nominal_case_still_audits(tmp_path, base_case, base_setup):
    result = audit(_case(tmp_path, base_case, base_setup))
    assert result["mesh_status"] == "SURROGATE_GEOMETRY_ONLY"
    assert result["physics"]["wall_resolved_sst"]
    assert not result["checks"]["second_order_convection_selected"]


def test_bytes_setup_attribute_still_accepted(tmp_path, base_case, base_setup):
    case = _case(tmp_path, base_case, base_setup, attr=json.dumps(base_setup).encode())
    assert audit(case)["mesh_status"] == "SURROGATE_GEOMETRY_ONLY"


@pytest.mark.parametrize(
    "mutate",
    [
        lambda s: s["materials"][0].update(density=True),
        lambda s: s["materials"][0].update(density="1.2"),
        lambda s: s["materials"][0].update(density=[1.2]),
        lambda s: s["materials"][0].update(dynamic_viscosity="1.872e-05"),
        lambda s: s.update(materials={"density": 1.2}),
        lambda s: s["boundary_conditions"].append("inlet"),
        lambda s: s["boundary_conditions"].append({"type": "wall"}),
        lambda s: _inlet(s).update(velocity_vector=[44.2, 1000.0, -500.0]),
        lambda s: _inlet(s).update(velocity_vector=[44.2]),
        lambda s: _inlet(s).update(velocity_vector=["44.2", 0.0, 0.0]),
        lambda s: _inlet(s).update(velocity_vector=[True, 0.0, 0.0]),
        lambda s: _inlet(s)["sst_scalar_conditions"][0].update(value=True),
        lambda s: _inlet(s)["sst_scalar_conditions"][0].update(value="0.00109"),
        lambda s: _inlet(s)["sst_scalar_conditions"].append("k"),
        lambda s: s["initial_condition"]["scalar_fields"].update(omega=float("nan")),
        lambda s: s["initial_condition"]["scalar_fields"].update(omega=-5.0),
        lambda s: s["initial_condition"]["scalar_fields"].update(omega="7763"),
        lambda s: s["initial_condition"].update(scalar_fields=[]),
        lambda s: s["numerics"]["raw_settings"].update(pressure_linear_tolerance=True),
        lambda s: s["numerics"]["raw_settings"].update(
            pressure_linear_tolerance=" 1e-11 "
        ),
        lambda s: s["numerics"]["raw_settings"].update(pressure_linear_tolerance="1_0"),
        lambda s: s["numerics"]["raw_settings"].update(pressure_linear_tolerance=1e-11),
        lambda s: s["numerics"].update(raw_settings=[]),
        lambda s: s["numerics"]["selection"]["entries"].append("convection"),
        lambda s: _wall(s)["sst_scalar_conditions"].insert(
            0, {"field": "k", "type": "fixed_value", "value": 9.0}
        ),
        lambda s: _wall(s).pop("sst_scalar_conditions"),
        # Finite inputs whose derived quantities overflow are not evidence.
        lambda s: s["materials"][0].update(density=1e-308, dynamic_viscosity=1e308),
        lambda s: _inlet(s).update(velocity_vector=[1e308, 0.0, 0.0]),
    ],
)
def test_malformed_setup_rejected(tmp_path, base_case, base_setup, mutate):
    with pytest.raises(ValueError, match="TH-03"):
        audit(_case(tmp_path, base_case, base_setup, mutate))


@pytest.mark.parametrize(
    "raw",
    [
        "[1, 2]",
        "{",
        '{"x":' * 500 + "1" + "}" * 500,
    ],
)
def test_malformed_setup_json_rejected(tmp_path, base_case, base_setup, raw):
    with pytest.raises(ValueError, match="TH-03"):
        audit(_case(tmp_path, base_case, base_setup, raw=raw))


def test_duplicate_setup_keys_rejected(tmp_path, base_case, base_setup):
    raw = '{"units": "imperial",' + json.dumps(base_setup)[1:]
    with pytest.raises(ValueError, match="TH-03"):
        audit(_case(tmp_path, base_case, base_setup, raw=raw))


def test_nan_constant_in_setup_rejected(tmp_path, base_case, base_setup):
    raw = json.dumps(base_setup).replace('"density": 1.2', '"density": NaN')
    assert "NaN" in raw
    with pytest.raises(ValueError, match="TH-03"):
        audit(_case(tmp_path, base_case, base_setup, raw=raw))


def test_oversized_setup_rejected(tmp_path, base_case, base_setup):
    raw = json.dumps(base_setup)[:-1] + ',"pad":"' + "x" * (17 << 20) + '"}'
    with pytest.raises(ValueError, match="TH-03"):
        audit(_case(tmp_path, base_case, base_setup, raw=raw))


def test_non_text_setup_attribute_rejected(tmp_path, base_case, base_setup):
    with pytest.raises(ValueError, match="TH-03"):
        audit(_case(tmp_path, base_case, base_setup, attr=42))


@pytest.mark.parametrize(
    "mutate",
    [
        # No convection declaration at all is not second order.
        lambda s: s["numerics"]["selection"].update(
            entries=[
                e
                for e in s["numerics"]["selection"]["entries"]
                if e["family"] != "convection"
            ]
        ),
        lambda s: _convection(s).update(configuration_key="numerics.convection.bogus"),
        # Contradictory duplicate convection declarations are not second order.
        lambda s: s["numerics"]["selection"]["entries"].append(
            {
                "family": "convection",
                "configuration_key": "numerics.convection.second_order_upwind",
            }
        ),
    ],
)
def test_second_order_not_promoted(tmp_path, base_case, base_setup, mutate):
    result = audit(_case(tmp_path, base_case, base_setup, mutate))
    assert not result["checks"]["second_order_convection_selected"]


def test_known_second_order_convection_selected(tmp_path, base_case, base_setup):
    def mutate(setup):
        _convection(setup).update(
            configuration_key="numerics.convection.second_order_upwind"
        )

    result = audit(_case(tmp_path, base_case, base_setup, mutate))
    assert result["checks"]["second_order_convection_selected"]


def test_wall_type_mismatch_not_wall_resolved(tmp_path, base_case, base_setup):
    result = audit(
        _case(
            tmp_path,
            base_case,
            base_setup,
            lambda s: _wall(s).update(type="inlet"),
        )
    )
    assert not result["physics"]["wall_resolved_sst"]


def _cli(*args: str) -> subprocess.CompletedProcess:
    return subprocess.run(
        [sys.executable, "scripts/audit_th03_case_contract_v10.py", *args],
        cwd=ROOT,
        capture_output=True,
        text=True,
        timeout=60,
        check=False,
    )


def test_cli_missing_case_is_clean_error(tmp_path):
    result = _cli(str(tmp_path / "missing.h5"))
    assert result.returncode == 2
    assert "Traceback" not in result.stderr


def test_cli_output_created_exclusively(tmp_path, base_case):
    output = tmp_path / "report.json"
    result = _cli(str(base_case), "--output", str(output))
    assert result.returncode == 0
    assert json.loads(output.read_text(encoding="utf-8"))["cells"] == 712
    assert json.loads(result.stdout)["cells"] == 712

    again = _cli(str(base_case), "--output", str(output))
    assert again.returncode == 2
    assert "Traceback" not in again.stderr
    assert json.loads(output.read_text(encoding="utf-8"))["cells"] == 712


def test_cli_output_symlink_target_preserved(tmp_path, base_case):
    victim = tmp_path / "victim.txt"
    victim.write_text("VICTIM", encoding="utf-8")
    link = tmp_path / "link.json"
    link.symlink_to(victim)
    result = _cli(str(base_case), "--output", str(link))
    assert result.returncode == 2
    assert victim.read_text(encoding="utf-8") == "VICTIM"


def test_cli_output_equal_to_case_preserves_case(tmp_path, base_case):
    case = tmp_path / "case.h5"
    shutil.copy(base_case, case)
    before = case.read_bytes()
    result = _cli(str(case), "--output", str(case))
    assert result.returncode == 2
    assert case.read_bytes() == before


@pytest.mark.skipif(not hasattr(os, "mkfifo"), reason="POSIX FIFO required")
def test_cli_output_fifo_refused_without_hanging(tmp_path, base_case):
    fifo = tmp_path / "report.fifo"
    os.mkfifo(fifo)
    result = _cli(str(base_case), "--output", str(fifo))
    assert result.returncode == 2
