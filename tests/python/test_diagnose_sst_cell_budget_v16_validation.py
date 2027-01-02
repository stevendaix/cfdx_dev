"""Fail-closed validation for the V16 SST cell-budget diagnostic.

Producer contract (``sst_solver.h``): each emission is a ``k`` row followed
by an ``omega`` row for the same iteration and cell, with exactly the
emitted fields and a trailing ``qualified=0``; ``SST_CERTIFIED_INNER`` rows
carry the full inner-residual record ending in
``physical_qualification=NOT_QUALIFIED``; the production solver prints one
anchored ``Converged YES|NO Iterations N`` terminal line. Corrupt or
forged evidence is refused instead of reinterpreted.
"""

import json
import os
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts"))
import diagnose_sst_cell_budget_v16 as diag
from diagnose_sst_cell_budget_v16 import inspect, main

K_ROW = (
    "SST_CELL_BUDGET iteration=2 field=k cell=210 convection=1.0 diffusion=2.0 "
    "production=-1.5 destruction=1.0 physical_production=-1.5 "
    "physical_destruction=1.0 physical_cross=0.0 source_identity_error=0.0 "
    "local_relative=0.1 sum=2.5 residual=2.5 decomposition_error=0.0 div_phi=0.1 "
    "wall_faces=1 wall_orth_flux=2.5 wall_owner_flux=5.0 "
    "wall_molecular_flux=2.5 qualified=0"
)
OMEGA_ROW = (
    "SST_CELL_BUDGET iteration=2 field=omega cell=210 convection=0.5 "
    "diffusion=1.0 production=-2.0 destruction=1.5 physical_production=-2.5 "
    "physical_destruction=1.5 physical_cross=0.5 source_identity_error=0.0 "
    "local_relative=0.2 sum=1.0 residual=1.0 decomposition_error=0.0 div_phi=0.1 "
    "wall_faces=1 wall_orth_flux=1.0 wall_owner_flux=2.0 "
    "wall_molecular_flux=1.0 qualified=0"
)
CERTIFIED = (
    "SST_CERTIFIED_INNER iteration=2 k_nonlinear_raw=1.0e-10 "
    "omega_nonlinear_raw=2.0e-10 k_local_relative=1.0e-09 "
    "omega_local_relative=2.0e-09 k_linear_status=converged "
    "omega_linear_status=converged physical_qualification=NOT_QUALIFIED"
)
TERMINAL = "Converged NO Iterations 3"


def log_text(*lines):
    return "\n".join(lines) + "\n"


def nominal():
    return log_text(K_ROW, OMEGA_ROW, CERTIFIED, TERMINAL)


def write(tmp_path, text, name="budget.log"):
    path = tmp_path / name
    if isinstance(text, bytes):
        path.write_bytes(text)
    else:
        path.write_text(text, encoding="utf-8")
    return path


def test_nominal_report_unchanged(tmp_path):
    result = inspect(write(tmp_path, nominal()))
    assert result["status"] == "DIAGNOSTIC_ONLY_NOT_QUALIFIED"
    assert result["sample_count"] == 2
    assert result["max_normalized_decomposition_error"] == 0.0
    assert result["internal_sst_certifications"] == 1
    assert result["terminal"] == {"converged": False, "outer_iterations": 3}
    assert [s["field"] for s in result["samples"]] == ["k", "omega"]
    assert result["samples"][0]["wall_owner_molecular_ratio"] == 2.0
    assert result["samples"][0]["normalized_decomposition_error"] == 0.0
    json.dumps(result, allow_nan=False)


def test_no_terminal_or_certified_is_still_diagnostic(tmp_path):
    result = inspect(write(tmp_path, log_text(K_ROW, OMEGA_ROW)))
    assert result["terminal"] is None
    assert result["internal_sst_certifications"] == 0


CORRUPT = [
    # Duplicate keys: a later value must not hide an earlier claim.
    nominal().replace("qualified=0", "qualified=1 qualified=0", 1),
    nominal().replace("sum=2.5", "sum=999 sum=2.5", 1),
    nominal().replace("field=k", "field=omega field=k", 1),
    # Extra / unknown fields, free-text reason tail, junk tokens, 2nd marker.
    nominal().replace("qualified=0", "accepted=1 qualified=0", 1),
    nominal().replace("qualified=0", "qualified_bfs=1 qualified=0", 1),
    nominal().replace("qualified=0", "foo=bar qualified=0", 1),
    nominal().replace("qualified=0", "reason=looks fine qualified=0", 1),
    log_text(K_ROW + " garbage", OMEGA_ROW, TERMINAL),
    log_text(K_ROW + " SST_CELL_BUDGET iteration=2", OMEGA_ROW, TERMINAL),
    # Unanchored or malformed markers are not silently ignored.
    nominal() + "noise " + K_ROW + "\n",
    nominal() + "SST_CELL_BUDGETX iteration=2 qualified=0\n",
    nominal() + "SST_CELL_BUDGET\n",
    # Incomplete / mispaired emissions.
    log_text(K_ROW, TERMINAL),
    log_text(OMEGA_ROW, TERMINAL),
    log_text(OMEGA_ROW, K_ROW, TERMINAL),
    log_text(K_ROW, K_ROW, TERMINAL),
    log_text(K_ROW, OMEGA_ROW.replace("cell=210", "cell=211"), TERMINAL),
    log_text(K_ROW, OMEGA_ROW.replace("iteration=2", "iteration=3"), TERMINAL),
    log_text(K_ROW, OMEGA_ROW, K_ROW, TERMINAL),
    # Non-canonical or out-of-bounds integers.
    nominal().replace("iteration=2", "iteration=0"),
    nominal().replace("iteration=2", "iteration=-2"),
    nominal().replace("iteration=2", "iteration=+2"),
    nominal().replace("iteration=2", "iteration=02"),
    nominal().replace("iteration=2", "iteration=99999999999999999999"),
    nominal().replace("cell=210", "cell=-1"),
    nominal().replace("cell=210", "cell=210.0"),
    nominal().replace("wall_faces=1", "wall_faces=-1"),
    nominal().replace("wall_faces=1", "wall_faces=999999999"),
    # Coerced numbers float() would accept.
    nominal().replace("convection=1.0", "convection=+1.0", 1),
    nominal().replace("convection=1.0", "convection=01.0", 1),
    nominal().replace("local_relative=0.1", "local_relative=.1", 1),
    nominal().replace("div_phi=0.1", "div_phi=١", 1),
    nominal().replace("convection=1.0", "convection=1_0", 1),
    # Underflow to zero is not evidence; overflow/non-finite neither.
    nominal().replace("source_identity_error=0.0", "source_identity_error=1e-999", 1),
    nominal().replace("decomposition_error=0.0", "decomposition_error=1e-999", 1),
    nominal().replace("local_relative=0.1", "local_relative=1e999", 1),
    nominal().replace("local_relative=0.1", "local_relative=inf", 1),
    # Producer identities the old parser never cross-checked.
    nominal().replace("decomposition_error=0.0", "decomposition_error=0.5", 1),
    nominal().replace("physical_production=-1.5", "physical_production=-9.0", 1),
    nominal().replace(
        "physical_production=-1.5 physical_destruction=1.0 physical_cross=0.0",
        "physical_production=-2.0 physical_destruction=1.0 physical_cross=0.5",
        1,
    ),
    nominal().replace("local_relative=0.1", "local_relative=-0.1", 1),
    # Wall-flux consistency.
    nominal().replace("wall_faces=1", "wall_faces=0"),
    nominal().replace("wall_orth_flux=2.5", "wall_orth_flux=3.0", 1),
    nominal().replace("wall_owner_flux=5.0", "wall_owner_flux=-5.0", 1),
    nominal()
    .replace("wall_owner_flux=5.0", "wall_owner_flux=1.7e308", 1)
    .replace("wall_molecular_flux=2.5", "wall_molecular_flux=1.1e-25", 1)
    .replace("wall_orth_flux=2.5", "wall_orth_flux=1.1e-25", 1),
    # Forged / incomplete certified rows.
    nominal() + "SST_CERTIFIED_INNERXYZ iteration=2\n",
    nominal() + "noise " + CERTIFIED + "\n",
    log_text(K_ROW, OMEGA_ROW, "SST_CERTIFIED_INNER iteration=2", TERMINAL),
    nominal().replace("NOT_QUALIFIED", "QUALIFIED"),
    nominal().replace(
        "physical_qualification=NOT_QUALIFIED",
        "physical_qualification=QUALIFIED physical_qualification=NOT_QUALIFIED",
    ),
    nominal().replace("k_local_relative=1.0e-09", "k_local_relative=-1.0e-09"),
    nominal().replace("k_linear_status=converged", "k_linear_status=passed"),
    nominal().replace(
        "physical_qualification=NOT_QUALIFIED",
        "qualified=1 physical_qualification=NOT_QUALIFIED",
    ),
    # Terminal line: unique, anchored, canonical, after the evidence.
    nominal() + "Converged YES Iterations 3\n",
    nominal().replace(TERMINAL, "Converged YES Iterations 3 garbage"),
    nominal().replace(TERMINAL, "Converged YES Iterations 03"),
    nominal().replace(TERMINAL, "Converged YES Iterations 99999999999"),
    nominal() + "noise Converged YES Iterations 3\n",
    log_text(TERMINAL, K_ROW, OMEGA_ROW),
    # No samples at all.
    log_text(CERTIFIED, TERMINAL),
    "",
]


@pytest.mark.parametrize("text", CORRUPT)
def test_corrupt_or_forged_evidence_refused(tmp_path, text):
    with pytest.raises(ValueError):
        inspect(write(tmp_path, text))


def test_invalid_utf8_inside_record_refused(tmp_path):
    raw = nominal().encode().replace(b"qualified=0", b"qualified=0 \xff=1", 1)
    with pytest.raises(ValueError):
        inspect(write(tmp_path, raw))


def test_inspect_rejects_non_regular_and_bad_paths(tmp_path):
    with pytest.raises((TypeError, ValueError)):
        inspect(None)
    with pytest.raises(ValueError):
        inspect(tmp_path / "missing.log")
    with pytest.raises(ValueError):
        inspect(tmp_path)
    fifo = tmp_path / "budget.fifo"
    os.mkfifo(fifo)
    with pytest.raises(ValueError):
        inspect(fifo)


def test_cli_nominal_and_clean_errors(tmp_path, capsys):
    log = write(tmp_path, nominal())
    output = tmp_path / "nested" / "report.json"
    assert main(["--log", str(log), "--output", str(output)]) == 0
    printed = json.loads(capsys.readouterr().out)
    assert "samples" not in printed
    assert json.loads(output.read_text())["sample_count"] == 2

    # Destructive or invalid outputs are refused without a traceback and
    # without touching the evidence.
    before = log.read_text()
    assert main(["--log", str(log), "--output", str(log)]) == 2
    assert log.read_text() == before
    link = tmp_path / "link.json"
    link.symlink_to(log)
    assert main(["--log", str(log), "--output", str(link)]) == 2
    assert log.read_text() == before
    assert main(["--log", str(log), "--output", str(tmp_path)]) == 2
    assert main(["--log", str(tmp_path / "missing.log"), "--output", str(output)]) == 2
    bad = write(tmp_path, "SST_CELL_BUDGET qualified=1\n", name="bad.log")
    assert main(["--log", str(bad), "--output", str(output)]) == 2
    assert "error:" in capsys.readouterr().err
    assert diag.TAG == "SST_CELL_BUDGET "
