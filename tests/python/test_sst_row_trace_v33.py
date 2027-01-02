import importlib.util
from pathlib import Path

import pytest

S = Path(__file__).resolve().parents[2] / "scripts" / "analyze_sst_rows_v33.py"
spec = importlib.util.spec_from_file_location("sst_v33_row_audit", S)
mod = importlib.util.module_from_spec(spec)
spec.loader.exec_module(mod)


def _sci(value):
    return f"{value:.16e}"


def log(iterations=4, cells=(341, 329)):
    # Producer-exact rows (sst_solver.h V33 block): fixed 36-field order,
    # scientific doubles. Destruction/volume D=0.25 and limited
    # production/volume P=0.15 on the omega viscosity branch give
    # dRk/dlogk=D-P=0.1 and dRk/dlogomega=D+P=0.4; each budget below
    # reconstructs its full_residual exactly.
    budgets = {
        "k": (0.01, 0.02, -0.0015, 0.0025, 0.0, 0.031, 0.5),
        "omega": (-0.01, 0.03, -0.004, 0.005, 0.001, 0.022, 0.25),
    }
    rows = []
    for i in range(1, iterations + 1):
        for cell in cells:
            for field in ("k", "omega"):
                conv, diff, prod, destr, cross, full, local = budgets[field]
                rows.append(
                    f"SST_ROW_TRACE_V33 iteration={i} cell={cell} field={field} "
                    f"k={_sci(0.001)} omega={_sci(10.0)} "
                    f"f1={_sci(0.25)} f2={_sci(0.75)} "
                    f"convection={_sci(conv)} diffusion={_sci(diff)} "
                    f"production={_sci(prod)} destruction={_sci(destr)} "
                    f"cross={_sci(cross)} full_residual={_sci(full)} "
                    f"local_relative={_sci(local)} "
                    f"closure_error={_sci(0.0)} "
                    f"source_identity_error={_sci(0.0)} "
                    f"flux_divergence={_sci(0.002)} owner_constraint=0 "
                    "omega_viscosity_branch=1 production_limited=0 "
                    "wall_g_branch=0 k_floor=0 omega_floor=0 "
                    "viscosity_switch_near=0 production_switch_near=0 "
                    "branch_changed=0 frozen_source_derivative_valid=1 "
                    f"dRk_dlogk_source={_sci(0.1)} "
                    f"dRk_dlogomega_source={_sci(0.4)} "
                    "source_units=per_unit_volume "
                    f"cell_volume={_sci(0.01)} "
                    f"dRk_dlogk_fv_source={_sci(0.001)} "
                    f"dRk_dlogomega_fv_source={_sci(0.004)} "
                    "winner_accepted=0 stalls=0 qualified=0"
                )
    return "\n".join(rows)


def test_complete_diagnostic_does_not_qualify():
    result = mod.parse_log(log(), [341, 329])
    assert result["complete_inner_iterations"] == 4
    assert result["status"] == "DIAGNOSTIC_ONLY_NOT_QUALIFIED"
    assert result["outer_commits"] == "NOT_ESTABLISHED_FROM_ROW_TRACE"


def test_missing_iteration_is_rejected():
    with pytest.raises(ValueError, match="Missing inner"):
        mod.parse_log(log().replace("iteration=2 ", "iteration=5 "), [341, 329])


def test_truncated_omega_row_is_rejected():
    x = log()
    x = "\n".join(
        row
        for row in x.splitlines()
        if not ("iteration=3 " in row and "cell=329 field=omega" in row)
    )
    with pytest.raises(ValueError, match="Missing SST"):
        mod.parse_log(x, [341, 329])


def test_duplicate_row_is_rejected():
    x = log()
    with pytest.raises(ValueError, match="Duplicate row"):
        mod.parse_log(x + "\n" + x.splitlines()[0], [341, 329])


def test_nonfinite_value_is_rejected():
    with pytest.raises(ValueError, match="Non-finite"):
        mod.parse_log(
            log().replace(
                "full_residual=3.1000000000000000e-02", "full_residual=nan", 1
            ),
            [341, 329],
        )


def test_false_qualification_is_rejected():
    with pytest.raises(ValueError, match="cannot certify"):
        mod.parse_log(log().replace("qualified=0", "qualified=1", 1), [341, 329])


def test_empty_log_is_rejected():
    with pytest.raises(ValueError, match="No V33"):
        mod.parse_log("BFS converged", [341, 329])


def test_duplicate_requested_cells_are_rejected():
    with pytest.raises(ValueError, match="distinct"):
        mod.parse_log(log(), [341, 341])


def test_first_attempt_must_be_explicit_when_a_retry_exists():
    combined = log(3) + "\n" + log(2)
    with pytest.raises(ValueError, match="Duplicate row"):
        mod.parse_log(combined, [341, 329])
    result = mod.parse_log(combined, [341, 329], first_attempt=True)
    assert result["complete_inner_iterations"] == 3


def test_fv_source_scaling_is_fail_closed():
    invalid = log().replace(
        "dRk_dlogomega_fv_source=4.0000000000000001e-03",
        "dRk_dlogomega_fv_source=5.0000000000000001e-03",
        1,
    )
    with pytest.raises(ValueError, match="volume scaling"):
        mod.parse_log(invalid, [341, 329])


def test_fv_source_units_are_explicit():
    with pytest.raises(ValueError, match="Source derivative units"):
        mod.parse_log(
            log().replace("source_units=per_unit_volume", "source_units=unknown", 1),
            [341, 329],
        )
