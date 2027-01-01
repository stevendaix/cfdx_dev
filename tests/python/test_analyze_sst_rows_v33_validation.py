"""Producer-exact fail-closed validation for the V33 SST row trace audit.

The producer (``sst_solver.h`` V33 block) emits, per inner iteration and per
traced cell in ``CFDX_SST_ROW_TRACE_V33`` order, exactly two lines (field
``k`` then ``omega``) with a fixed 36-field order, ``std::scientific`` with
16 fractional digits for every double and plain decimal integers/flags.
Anything else -- unknown/reordered/missing fields, non-canonical tokens,
shared-field mismatches between the k/omega pair, forged branch flags or
derivatives, broken budget reconstruction, out-of-sequence rows -- must be
rejected, never credited.
"""

from __future__ import annotations

import json
import os
import re
import subprocess
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts"))
import analyze_sst_rows_v33 as mod
from analyze_sst_rows_v33 import main, parse_log

SCRIPT = Path(__file__).resolve().parents[2] / "scripts" / "analyze_sst_rows_v33.py"
CELLS = [341, 329]


def sci(value):
    return f"{value:.16e}"


# Baseline producer-consistent state: destruction/volume D=0.25,
# limited production/volume P=0.15, omega viscosity branch, not limited,
# no wall production, so dRk/dlogk=D-P=0.1 and dRk/dlogomega=D+P=0.4.
# k budget: 0.01+0.02-0.0015+0.0025+0 = full_residual 0.031.
# omega budget: -0.01+0.03-0.004+0.005+0.001 = full_residual 0.022.
def row(iteration=1, cell=341, field="k", **overrides):
    budget = (
        {
            "convection": sci(0.01),
            "diffusion": sci(0.02),
            "production": sci(-0.0015),
            "destruction": sci(0.0025),
            "cross": sci(0.0),
            "full_residual": sci(0.031),
            "local_relative": sci(0.5),
        }
        if field == "k"
        else {
            "convection": sci(-0.01),
            "diffusion": sci(0.03),
            "production": sci(-0.004),
            "destruction": sci(0.005),
            "cross": sci(0.001),
            "full_residual": sci(0.022),
            "local_relative": sci(0.25),
        }
    )
    fields = {
        "iteration": str(iteration),
        "cell": str(cell),
        "field": field,
        "k": sci(0.001),
        "omega": sci(10.0),
        "f1": sci(0.25),
        "f2": sci(0.75),
        **budget,
        "closure_error": sci(0.0),
        "source_identity_error": sci(0.0),
        "flux_divergence": sci(0.002),
        "owner_constraint": "0",
        "omega_viscosity_branch": "1",
        "production_limited": "0",
        "wall_g_branch": "0",
        "k_floor": "0",
        "omega_floor": "0",
        "viscosity_switch_near": "0",
        "production_switch_near": "0",
        "branch_changed": "0",
        "frozen_source_derivative_valid": "1",
        "dRk_dlogk_source": sci(0.1),
        "dRk_dlogomega_source": sci(0.4),
        "source_units": "per_unit_volume",
        "cell_volume": sci(0.01),
        "dRk_dlogk_fv_source": sci(0.001),
        "dRk_dlogomega_fv_source": sci(0.004),
        "winner_accepted": "1",
        "stalls": "0",
        "qualified": "0",
    }
    fields.update(overrides)
    return "SST_ROW_TRACE_V33 " + " ".join(
        f"{name}={value}" for name, value in fields.items()
    )


def log(iterations=2, cells=(341, 329)):
    return (
        "\n".join(
            row(iteration, cell, field)
            for iteration in range(1, iterations + 1)
            for cell in cells
            for field in ("k", "omega")
        )
        + "\n"
    )


def mutate(text, field, value, count=1):
    return re.sub(
        rf"(?<!\S){re.escape(field)}=[^ \n]*",
        f"{field}={value}",
        text,
        count=count,
    )


def mutate_line(text, index, field, value):
    lines = text.split("\n")
    lines[index] = mutate(lines[index], field, value)
    return "\n".join(lines)


def mutate_pair(text, iteration, cell, field, value):
    """Mutate a shared field on both k/omega rows of one cell/iteration."""
    lines = text.split("\n")
    for index, line in enumerate(lines):
        if f"iteration={iteration} cell={cell} " in line:
            lines[index] = mutate(line, field, value)
    return "\n".join(lines)


VALID = log()
VALID1 = log(1)


# ------------------------------------------------------------------ valid --


def test_valid_schema_and_values():
    result = parse_log(VALID, CELLS)
    assert result["status"] == "DIAGNOSTIC_ONLY_NOT_QUALIFIED"
    assert result["complete_inner_iterations"] == 2
    assert result["outer_commits"] == "NOT_ESTABLISHED_FROM_ROW_TRACE"
    assert result["native_openfoam_equivalence"] == "NOT_TESTED"
    cell = result["cells"]["341"]
    assert cell["k_final_residual"] == 0.031
    assert cell["omega_final_residual"] == 0.022
    assert cell["k_max_relative"] == 0.5
    assert cell["omega_max_relative"] == 0.25
    assert cell["k_final_source_dR_dlogomega_per_volume"] == 0.4
    assert cell["k_final_source_dR_dlogomega_fv"] == 0.004
    assert cell["cell_volume"] == 0.01
    assert cell["k_source_derivative_valid_final"] is True
    assert cell["branch_switch_iterations"] == []
    json.dumps(result, allow_nan=False)


def test_valid_unrelated_lines_and_branch_switch():
    text = "solver banner\n" + VALID
    text = mutate_pair(text, 2, 341, "omega_viscosity_branch", "0")
    # Strain branch at iteration 2: dRk/dlogomega becomes D=0.25.
    text = mutate_pair(text, 2, 341, "dRk_dlogomega_source", sci(0.25))
    text = mutate_pair(text, 2, 341, "dRk_dlogomega_fv_source", sci(0.0025))
    text = mutate_pair(text, 2, 341, "branch_changed", "1")
    result = parse_log(text + "trailing solver line\n", CELLS)
    assert result["cells"]["341"]["branch_switch_iterations"] == [2]
    assert result["cells"]["329"]["branch_switch_iterations"] == []


def test_valid_owner_constraint_omega_row():
    text = VALID1
    for field in (
        "convection",
        "diffusion",
        "production",
        "destruction",
        "cross",
        "closure_error",
        "source_identity_error",
    ):
        text = mutate_line(text, 1, field, sci(0.0))
    text = mutate_line(text, 1, "full_residual", sci(0.5))
    text = mutate_line(text, 1, "local_relative", sci(0.05))
    text = mutate_line(text, 1, "owner_constraint", "1")
    text = mutate_pair(text, 1, 341, "wall_g_branch", "1")
    # Wall production, not limited: both derivatives equal D=0.25.
    text = mutate_pair(text, 1, 341, "dRk_dlogk_source", sci(0.25))
    text = mutate_pair(text, 1, 341, "dRk_dlogk_fv_source", sci(0.0025))
    text = mutate_pair(text, 1, 341, "dRk_dlogomega_source", sci(0.25))
    text = mutate_pair(text, 1, 341, "dRk_dlogomega_fv_source", sci(0.0025))
    assert parse_log(text, CELLS)["complete_inner_iterations"] == 1


def test_valid_invalid_derivative_on_floor():
    text = mutate_pair(VALID1, 1, 341, "k_floor", "1")
    text = mutate_pair(text, 1, 341, "frozen_source_derivative_valid", "0")
    for field in (
        "dRk_dlogk_source",
        "dRk_dlogomega_source",
        "dRk_dlogk_fv_source",
        "dRk_dlogomega_fv_source",
    ):
        text = mutate_pair(text, 1, 341, field, sci(0.0))
    result = parse_log(text, CELLS)
    assert result["cells"]["341"]["k_source_derivative_valid_final"] is False


def test_valid_production_limited_derivatives():
    text = mutate_pair(VALID1, 1, 341, "production_limited", "1")
    # Limited: both derivatives equal D-P=0.1.
    text = mutate_pair(text, 1, 341, "dRk_dlogomega_source", sci(0.1))
    text = mutate_pair(text, 1, 341, "dRk_dlogomega_fv_source", sci(0.001))
    assert parse_log(text, CELLS)["complete_inner_iterations"] == 1


def test_valid_first_attempt_restart():
    combined = log(3) + log(2)
    with pytest.raises(ValueError, match="Duplicate row"):
        parse_log(combined, CELLS)
    assert (
        parse_log(combined, CELLS, first_attempt=True)["complete_inner_iterations"] == 3
    )


def test_valid_extreme_reconstruction_exact_arithmetic():
    # Terms balance exactly, but naive FP64 summation overflows to inf.
    text = VALID1
    text = mutate_line(text, 0, "convection", sci(1.7e308))
    text = mutate_line(text, 0, "diffusion", sci(1.7e308))
    text = mutate_line(text, 0, "source_identity_error", sci(-1.7e308))
    text = mutate_line(text, 0, "closure_error", sci(-1.7e308))
    # 1.7e308+1.7e308-1.7e308-1.7e308-0.0015+0.0025 = 0.001, not 0.031;
    # adjust full_residual to the exact balance.
    text = mutate_line(text, 0, "full_residual", sci(0.001))
    assert parse_log(text, CELLS)["cells"]["341"]["k_final_residual"] == 0.001


# --------------------------------------------------------------- malformed --

MALFORMED = {
    "unknown field": VALID1.replace("qualified=0", "qualified=0 extra=1", 1),
    "missing field": re.sub(r" f1=[^ ]*", "", VALID1, count=1),
    "missing shared field": re.sub(r" stalls=[^ ]*", "", VALID1, count=1),
    "reordered fields": VALID1.replace(
        "omega_viscosity_branch=1 production_limited=0",
        "production_limited=0 omega_viscosity_branch=1",
        1,
    ),
    "duplicate field": VALID1.replace("qualified=0", "qualified=0 qualified=0", 1),
    "indented marker": " " + VALID1,
    "prefixed marker": "x" + VALID1,
    "marker suffix": VALID1.replace("SST_ROW_TRACE_V33 ", "SST_ROW_TRACE_V33X ", 1),
    "tab separator": VALID1.replace(" iteration=", "\titeration=", 1),
    "double space": VALID1.replace(" iteration=", "  iteration=", 1),
    "trailing space": VALID1.replace("qualified=0\n", "qualified=0 \n", 1),
    "crlf": VALID1.replace("\n", "\r\n"),
    "nul": VALID1 + "bad\x00line\n",
    "control char": VALID1 + "bad\x07line\n",
    "plain decimal token": mutate(VALID1, "full_residual", "0.031"),
    "plus token": mutate(VALID1, "full_residual", "+3.1000000000000000e-02"),
    "short mantissa": mutate(VALID1, "full_residual", "3.1e-02"),
    "leading zero mantissa": mutate(VALID1, "full_residual", "03.1000000000000000e-02"),
    "padded exponent": mutate(VALID1, "full_residual", "3.1000000000000000e-002"),
    "underflow token": mutate(VALID1, "full_residual", "1.0000000000000000e-999"),
    "overflow token": mutate(VALID1, "full_residual", "9.9999999999999999e+308"),
    "non-roundtrip token": mutate(VALID1, "full_residual", "9.9999999999999999e+00"),
    "nan token": mutate(VALID1, "full_residual", "nan"),
    "inf token": mutate(VALID1, "full_residual", "inf"),
    "negative zero local": mutate(VALID1, "local_relative", "-0.0000000000000000e+00"),
    "negative zero k": mutate(VALID1, "k", "-0.0000000000000000e+00"),
    "iteration plus": mutate(VALID1, "iteration", "+1"),
    "iteration leading zero": mutate(VALID1, "iteration", "01"),
    "cell leading zero": mutate(VALID1, "cell", "0341"),
    "stalls negative": mutate(VALID1, "stalls", "-1"),
    "stalls leading zero": mutate(VALID1, "stalls", "00"),
    "qualified one": mutate(VALID1, "qualified", "1"),
    "qualified leading zero": mutate(VALID1, "qualified", "01"),
    "field case": mutate(VALID1, "field", "K"),
    "units": mutate(VALID1, "source_units", "per_cell"),
    "flag two": mutate(VALID1, "production_limited", "2"),
    "flag word": mutate(VALID1, "winner_accepted", "true"),
}


@pytest.mark.parametrize("text", MALFORMED.values(), ids=MALFORMED.keys())
def test_malformed_rejected(text):
    with pytest.raises(ValueError):
        parse_log(text, CELLS)


# -------------------------------------------------------------- invariants --

INVARIANTS = {
    "negative k": mutate_pair(VALID1, 1, 341, "k", sci(-0.001)),
    "zero omega": mutate_pair(VALID1, 1, 341, "omega", sci(0.0)),
    "f1 above one": mutate_pair(VALID1, 1, 341, "f1", sci(1.5)),
    "f2 negative": mutate_pair(VALID1, 1, 341, "f2", sci(-0.1)),
    "positive k production": mutate_line(VALID1, 0, "production", sci(0.0015)),
    "positive omega production": mutate_line(VALID1, 1, "production", sci(0.004)),
    "negative destruction": mutate_line(VALID1, 0, "destruction", sci(-0.0025)),
    "negative local": mutate(VALID1, "local_relative", sci(-0.5)),
    "zero volume": mutate_pair(VALID1, 1, 341, "cell_volume", sci(0.0)),
    "negative volume": mutate_pair(VALID1, 1, 341, "cell_volume", sci(-0.01)),
    "k cross nonzero": mutate_line(VALID1, 0, "cross", sci(0.001)),
    "full residual forged": mutate(VALID1, "full_residual", sci(0.032)),
    "closure forged": mutate(VALID1, "closure_error", sci(0.001)),
    "identity forged": mutate(VALID1, "source_identity_error", sci(0.001)),
    "convection forged": mutate(VALID1, "convection", sci(0.011)),
    "zero full nonzero local": mutate_line(
        mutate_line(VALID1, 0, "full_residual", sci(0.0)),
        0,
        "convection",
        sci(-0.021),
    ),
    "shared k mismatch": mutate_line(VALID1, 1, "k", sci(0.002)),
    "shared f1 mismatch": mutate_line(VALID1, 1, "f1", sci(0.5)),
    "shared branch mismatch": mutate_line(VALID1, 1, "omega_viscosity_branch", "0"),
    "shared derivative mismatch": mutate_line(VALID1, 1, "dRk_dlogk_source", sci(0.2)),
    "shared volume mismatch": mutate_line(VALID1, 1, "cell_volume", sci(0.02)),
    "flux mismatch": mutate_line(VALID1, 1, "flux_divergence", sci(0.003)),
    "winner mismatch in iteration": mutate_line(VALID1, 1, "winner_accepted", "0"),
    "stalls mismatch in iteration": mutate_line(VALID1, 1, "stalls", "1"),
    "volume changes over time": mutate_pair(VALID, 2, 341, "cell_volume", sci(0.02)),
    "branch_changed at iteration one": mutate_pair(
        VALID1, 1, 341, "branch_changed", "1"
    ),
    "branch_changed without change": mutate_pair(VALID, 2, 341, "branch_changed", "1"),
    "branch change unreported": mutate_pair(
        mutate_pair(
            mutate_pair(VALID, 2, 341, "omega_viscosity_branch", "0"),
            2,
            341,
            "dRk_dlogomega_source",
            sci(0.25),
        ),
        2,
        341,
        "dRk_dlogomega_fv_source",
        sci(0.0025),
    ),
    "valid zero but derivatives nonzero": mutate_pair(
        mutate_pair(VALID1, 1, 341, "k_floor", "1"),
        1,
        341,
        "frozen_source_derivative_valid",
        "0",
    ),
    "valid one but on floor": mutate_pair(VALID1, 1, 341, "k_floor", "1"),
    "valid zero without cause": mutate_pair(
        mutate_pair(
            mutate_pair(
                mutate_pair(
                    mutate_pair(
                        mutate_pair(
                            VALID1,
                            1,
                            341,
                            "frozen_source_derivative_valid",
                            "0",
                        ),
                        1,
                        341,
                        "dRk_dlogk_source",
                        sci(0.0),
                    ),
                    1,
                    341,
                    "dRk_dlogomega_source",
                    sci(0.0),
                ),
                1,
                341,
                "dRk_dlogk_fv_source",
                sci(0.0),
            ),
            1,
            341,
            "dRk_dlogomega_fv_source",
            sci(0.0),
        ),
        1,
        341,
        "k_floor",
        "0",
    ),
    "near switch but valid": mutate_pair(VALID1, 1, 341, "viscosity_switch_near", "1"),
    "derivative tie forged": mutate_pair(
        mutate_pair(VALID1, 1, 341, "dRk_dlogk_source", sci(0.2)),
        1,
        341,
        "dRk_dlogk_fv_source",
        sci(0.002),
    ),
    "limited derivatives unequal": mutate_pair(
        VALID1, 1, 341, "production_limited", "1"
    ),
    "wall derivatives unequal": mutate_pair(VALID1, 1, 341, "wall_g_branch", "1"),
    "strain branch derivative forged": mutate_pair(
        VALID1, 1, 341, "omega_viscosity_branch", "0"
    ),
    "fv scaling forged": mutate(VALID1, "dRk_dlogomega_fv_source", sci(0.005)),
    "k owner constraint": mutate_line(VALID1, 0, "owner_constraint", "1"),
    "omega owner with budget": mutate_line(VALID1, 1, "owner_constraint", "1"),
    "omega owner without wall": mutate_line(
        mutate_line(
            mutate_line(
                mutate_line(
                    mutate_line(
                        mutate_line(
                            mutate_line(
                                mutate_line(VALID1, 1, "convection", sci(0.0)),
                                1,
                                "diffusion",
                                sci(0.0),
                            ),
                            1,
                            "production",
                            sci(0.0),
                        ),
                        1,
                        "destruction",
                        sci(0.0),
                    ),
                    1,
                    "cross",
                    sci(0.0),
                ),
                1,
                "full_residual",
                sci(0.0),
            ),
            1,
            "local_relative",
            sci(0.0),
        ),
        1,
        "owner_constraint",
        "1",
    ),
}


@pytest.mark.parametrize("text", INVARIANTS.values(), ids=INVARIANTS.keys())
def test_invariant_violations_rejected(text):
    with pytest.raises(ValueError):
        parse_log(text, CELLS)


def test_owner_local_relative_above_two_rejected():
    text = VALID1
    for field in (
        "convection",
        "diffusion",
        "production",
        "destruction",
        "cross",
    ):
        text = mutate_line(text, 1, field, sci(0.0))
    text = mutate_line(text, 1, "full_residual", sci(0.5))
    text = mutate_line(text, 1, "local_relative", sci(2.5))
    text = mutate_line(text, 1, "owner_constraint", "1")
    text = mutate_pair(text, 1, 341, "wall_g_branch", "1")
    text = mutate_pair(text, 1, 341, "dRk_dlogk_source", sci(0.25))
    text = mutate_pair(text, 1, 341, "dRk_dlogk_fv_source", sci(0.0025))
    text = mutate_pair(text, 1, 341, "dRk_dlogomega_source", sci(0.25))
    text = mutate_pair(text, 1, 341, "dRk_dlogomega_fv_source", sci(0.0025))
    with pytest.raises(ValueError):
        parse_log(text, CELLS)


# ---------------------------------------------------------------- sequence --


def test_sequence_violations_rejected():
    lines = VALID.split("\n")
    swapped_fields = "\n".join([lines[1], lines[0], *lines[2:]])
    swapped_cells = "\n".join([lines[2], lines[3], lines[0], lines[1], *lines[4:]])
    swapped_iterations = "\n".join([*lines[4:8], *lines[0:4], ""])
    for text in (swapped_fields, swapped_cells, swapped_iterations):
        with pytest.raises(ValueError):
            parse_log(text, CELLS)


def test_missing_and_duplicate_messages_preserved():
    with pytest.raises(ValueError, match="Missing inner"):
        parse_log(VALID.replace("iteration=2 ", "iteration=3 "), CELLS)
    lines = VALID.split("\n")
    with pytest.raises(ValueError, match="Missing SST"):
        parse_log("\n".join(lines[:-2] + [""]), CELLS)
    with pytest.raises(ValueError, match="Duplicate row"):
        parse_log(VALID + lines[0] + "\n", CELLS)
    with pytest.raises(ValueError, match="No V33"):
        parse_log("solver only\n", CELLS)


def test_restart_after_single_iteration_rejected_even_first_attempt():
    with pytest.raises(ValueError):
        parse_log(log(1) + log(1), CELLS, first_attempt=True)


def test_malformed_restart_row_rejected():
    combined = log(2) + mutate(log(1), "qualified", "1")
    with pytest.raises(ValueError, match="cannot certify"):
        parse_log(combined, CELLS, first_attempt=True)


def test_extra_cell_rejected():
    with pytest.raises(ValueError):
        parse_log(VALID1 + row(1, 7, "k") + "\n" + row(1, 7, "omega") + "\n", CELLS)


# ------------------------------------------------------------------- inputs --


@pytest.mark.parametrize(
    "cells",
    [
        [],
        [341, 341],
        [True, 329],
        ["341", 329],
        [341.0, 329],
        [-1],
        [4096],
        list(range(9)),
        "341,329",
        None,
        341,
    ],
)
def test_invalid_cells_argument(cells):
    with pytest.raises(ValueError):
        parse_log(VALID, cells)


@pytest.mark.parametrize("content", [b"bytes", None, 42, ["line"]])
def test_invalid_content_argument(content):
    with pytest.raises(ValueError):
        parse_log(content, CELLS)


def test_invalid_first_attempt_argument():
    with pytest.raises(ValueError):
        parse_log(VALID, CELLS, first_attempt="yes")


def test_caps(monkeypatch):
    monkeypatch.setattr(mod, "_MAX_FILE_BYTES", 64, raising=False)
    with pytest.raises(ValueError):
        parse_log(VALID, CELLS)
    monkeypatch.setattr(mod, "_MAX_FILE_BYTES", 512 * 1024**2, raising=False)
    monkeypatch.setattr(mod, "_MAX_MARKER_LINES", 3, raising=False)
    with pytest.raises(ValueError):
        parse_log(VALID, CELLS)


# ---------------------------------------------------------------------- CLI --


@pytest.fixture()
def log_file(tmp_path):
    path = tmp_path / "solver.log"
    path.write_text(VALID)
    return path


def test_cli_stdout(log_file, capsys):
    assert main([str(log_file), "--cells", "341,329"]) == 0
    assert json.loads(capsys.readouterr().out)["complete_inner_iterations"] == 2


def test_cli_output_file(log_file, tmp_path):
    output = tmp_path / "report.json"
    output.write_text("old\n")
    assert main([str(log_file), "--cells", "341,329", "--output", str(output)]) == 0
    assert json.loads(output.read_text())["status"].startswith("DIAGNOSTIC")
    assert not list(tmp_path.glob("*.partial"))


@pytest.mark.parametrize(
    "argv_tail",
    [
        ["--cells", "341,329", "--cells", "341,329"],
        ["--cell", "341,329"],
        ["--cells=0341,329"],
        ["--cells=341,,329"],
        ["--cells=341,341"],
        ["--cells=341, 329"],
        ["--cells=+341,329"],
        ["--cells=4096"],
        ["--cells="],
        ["--cells", "341,329", "--first-attempt", "--first-attempt"],
        ["--cells", "341,329", "--unknown"],
        ["--cells", "341,329", "extra"],
        [],
    ],
)
def test_cli_invalid_arguments(log_file, argv_tail, capsys):
    assert main([str(log_file), *argv_tail]) == 2
    assert "Traceback" not in capsys.readouterr().err


def test_cli_missing_and_directory_log(tmp_path, capsys):
    assert main([str(tmp_path / "nope.log"), "--cells", "341,329"]) == 2
    assert main([str(tmp_path), "--cells", "341,329"]) == 2
    assert "Traceback" not in capsys.readouterr().err


def test_cli_symlink_log_rejected(log_file, tmp_path):
    link = tmp_path / "link.log"
    link.symlink_to(log_file)
    assert main([str(link), "--cells", "341,329"]) == 2


def test_cli_invalid_utf8_rejected(tmp_path):
    path = tmp_path / "bad.log"
    path.write_bytes(VALID.encode() + b"\xff\xfe\n")
    assert main([str(path), "--cells", "341,329"]) == 2


def test_cli_output_must_not_overwrite_log(log_file, tmp_path):
    assert main([str(log_file), "--cells", "341,329", "--output", str(log_file)]) == 2
    assert log_file.read_text() == VALID
    hard = tmp_path / "hard.log"
    os.link(log_file, hard)
    assert main([str(log_file), "--cells", "341,329", "--output", str(hard)]) == 2
    assert log_file.read_text() == VALID


def test_cli_output_symlink_and_directory_rejected(log_file, tmp_path):
    target = tmp_path / "target.json"
    target.write_text("keep\n")
    link = tmp_path / "link.json"
    link.symlink_to(target)
    assert main([str(log_file), "--cells", "341,329", "--output", str(link)]) == 2
    assert target.read_text() == "keep\n"
    assert main([str(log_file), "--cells", "341,329", "--output", str(tmp_path)]) == 2
    assert (
        main(
            [
                str(log_file),
                "--cells",
                "341,329",
                "--output",
                str(tmp_path / "missing" / "report.json"),
            ]
        )
        == 2
    )


def test_cli_fifo_log_does_not_hang(tmp_path):
    fifo = tmp_path / "solver.fifo"
    os.mkfifo(fifo)
    completed = subprocess.run(
        [sys.executable, str(SCRIPT), str(fifo), "--cells", "341,329"],
        capture_output=True,
        text=True,
        timeout=10,
        check=False,
    )
    assert completed.returncode == 2
    assert "Traceback" not in completed.stderr


def test_cli_first_attempt_flag(log_file):
    log_file.write_text(log(3) + log(2))
    assert main([str(log_file), "--cells", "341,329"]) == 2
    assert main([str(log_file), "--cells", "341,329", "--first-attempt"]) == 0
