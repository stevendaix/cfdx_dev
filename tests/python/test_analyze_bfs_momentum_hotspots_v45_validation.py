"""Producer-exact fail-closed validation for the BFS momentum V45 audit.

The producer emits, per iteration, exactly three POST_SST_MOMENTUM_ROW_V45
lines (component 0, 1, 2 in order) followed by one
GLOBAL_NONLINEAR_COMMITTED_V13 line, with fixed field order, and a final
``Converged NO Iterations N`` line. Anything else -- unknown/reordered/
missing fields, non-canonical numeric tokens, duplicated or interleaved
rows, unvalidated COMMITTED fields, overflowing reconstruction sums --
must be rejected, never credited.
"""

from __future__ import annotations

import json
import os
import subprocess
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts"))
import analyze_bfs_momentum_hotspots_v45 as mod
from analyze_bfs_momentum_hotspots_v45 import analyze, main

SCRIPT = (
    Path(__file__).resolve().parents[2]
    / "scripts"
    / "analyze_bfs_momentum_hotspots_v45.py"
)


def row(iteration=1, component=0, relative=0.03, cell=12):
    value = relative * 2
    return (
        f"POST_SST_MOMENTUM_ROW_V45 iteration={iteration} component={component} "
        f"cell={cell} original_signed={value} original_abs={value} rhs_scale=2 "
        f"rhs_relative={relative} diagonal_term={value + 1} "
        f"off_diagonal_terms=0 rhs=1 compensated_signed={value} "
        f"pressure_source_integral=0.25 body_source_integral=0.25 "
        f"pressure_body_rhs_remainder=0.5 nu_t=1 k=1 omega=1 "
        f"committed=0 qualified=0\n"
    )


def committed(
    iteration=1,
    u="0.04",
    p="0.001",
    k="1e-12",
    omega="1e-13",
    nut="0",
    merit="0.04",
    converged="0",
    qualified="0",
):
    return (
        f"GLOBAL_NONLINEAR_COMMITTED_V13 iteration={iteration} U={u} "
        f"p_continuity={p} k={k} omega={omega} nut_closure={nut} "
        f"merit={merit} converged={converged} qualified={qualified}\n"
    )


def block(iteration, relatives, **committed_kwargs):
    return "".join(
        row(iteration, component, relative)
        for component, relative in enumerate(relatives)
    ) + committed(iteration, **committed_kwargs)


FINAL1 = "Converged NO Iterations 1\n"
VALID = block(1, (0.03, 0.04, 0.9)) + FINAL1
# merit (0.06) exceeds every printed field: the unprinted global_relative
# term of the producer max() may dominate; that must stay accepted.
VALID2 = (
    block(1, (0.03, 0.04, 0.9))
    + block(2, (0.02, 0.01, 0.9), u="0.02", p="0.05", merit="0.06")
    + "Converged NO Iterations 2\n"
)

# Exact-arithmetic extreme: diagonal+off-rhs and the source breakdown both
# balance exactly, but naive FP64 summation overflows to inf.
EXTREME_ROW2 = (
    "POST_SST_MOMENTUM_ROW_V45 iteration=1 component=2 cell=12 "
    "original_signed=1.7e308 original_abs=1.7e308 rhs_scale=1e307 "
    "rhs_relative=17 diagonal_term=1.7e308 off_diagonal_terms=1.7e308 "
    "rhs=1.7e308 compensated_signed=1.7e308 "
    "pressure_source_integral=1.7e308 body_source_integral=1.7e308 "
    "pressure_body_rhs_remainder=-1.7e308 nu_t=1 k=1 omega=1 "
    "committed=0 qualified=0\n"
)
# Compensated roundoff |1e308 - (-1e308)| overflows FP64: the report must
# not credit it as JSON Infinity.
OVERFLOW_ROUNDOFF_ROW2 = (
    "POST_SST_MOMENTUM_ROW_V45 iteration=1 component=2 cell=12 "
    "original_signed=-1e308 original_abs=1e308 rhs_scale=1e308 "
    "rhs_relative=1 diagonal_term=1e308 off_diagonal_terms=0 rhs=0 "
    "compensated_signed=1e308 pressure_source_integral=0 "
    "body_source_integral=0 pressure_body_rhs_remainder=0 nu_t=1 k=1 "
    "omega=1 committed=0 qualified=0\n"
)
# rhs_scale below the producer floor of 1e-300, otherwise self-consistent.
BELOW_FLOOR_ROW2 = (
    "POST_SST_MOMENTUM_ROW_V45 iteration=1 component=2 cell=12 "
    "original_signed=9e-302 original_abs=9e-302 rhs_scale=1e-301 "
    "rhs_relative=0.9 diagonal_term=1 off_diagonal_terms=0 rhs=1 "
    "compensated_signed=9e-302 pressure_source_integral=0.25 "
    "body_source_integral=0.25 pressure_body_rhs_remainder=0.5 nu_t=1 k=1 "
    "omega=1 committed=0 qualified=0\n"
)
AT_FLOOR_ROW2 = BELOW_FLOOR_ROW2.replace(
    "original_signed=9e-302 original_abs=9e-302 rhs_scale=1e-301",
    "original_signed=9e-301 original_abs=9e-301 rhs_scale=1e-300",
).replace("compensated_signed=9e-302", "compensated_signed=9e-301")


def with_row2(replacement):
    return row(1, 0, 0.03) + row(1, 1, 0.04) + replacement + committed() + FINAL1


# ---------------------------------------------------------------- valid --


def test_valid_single_iteration_schema():
    result = analyze(VALID, sample=(1,))
    assert result["status"] == "INCOMPLETE_UNQUALIFIED"
    assert result["physical_converged"] is False
    assert result["iterations"] == 1
    assert result["committed_rows"] == 1
    assert result["max_absolute_compensated_fp64_difference"] == 0.0
    assert result["hotspot_counts"] == [{"component": 1, "cell": 12, "states": 1}]
    sample = result["samples"]["1"]
    assert sample["dominant_component"] == 1
    assert sample["dominant_cell"] == 12
    assert sample["U"] == 0.04
    assert sample["merit"] == 0.04
    json.dumps(result, allow_nan=False)


def test_valid_two_iterations_merit_above_printed_fields():
    result = analyze(VALID2, sample=(1, 2, 99))
    assert result["committed_rows"] == 2
    assert set(result["samples"]) == {"1", "2"}
    assert result["samples"]["2"]["dominant_component"] == 0
    assert result["samples"]["2"]["merit"] == 0.06


def test_valid_default_sample_filters_beyond_last():
    assert analyze(VALID)["samples"] == {}


def test_valid_xyz_and_single_active_component():
    xyz = VALID.replace("U=0.04", "U=0.9").replace("merit=0.04", "merit=0.9")
    result = analyze(xyz, active_components=(0, 1, 2), sample=(1,))
    assert result["samples"]["1"]["dominant_component"] == 2
    result = analyze(VALID, active_components=(1,), sample=(1,))
    assert result["samples"]["1"]["dominant_component"] == 1


def test_valid_scientific_and_plain_tokens():
    log = VALID.replace("nu_t=1 ", "nu_t=1e-05 ", 1).replace(
        "omega=1 ", "omega=1e+20 ", 1
    )
    assert analyze(log)["committed_rows"] == 1


def test_valid_rhs_scale_at_producer_floor():
    assert analyze(with_row2(AT_FLOOR_ROW2))["committed_rows"] == 1


def test_valid_extreme_exact_reconstruction():
    result = analyze(with_row2(EXTREME_ROW2))
    assert result["committed_rows"] == 1
    json.dumps(result, allow_nan=False)


def test_valid_unrelated_lines_before_final():
    log = "solver banner\n\n" + VALID.replace(
        "GLOBAL_NONLINEAR", "some diagnostic\nGLOBAL_NONLINEAR", 1
    )
    assert analyze(log)["committed_rows"] == 1


# ------------------------------------------------------------- invalid --

INVALID_LOGS = {
    # structure: unknown / reordered / missing / duplicated fields
    "extra_row_field": VALID.replace("committed=0", "extra=1 committed=0", 1),
    "extra_committed_field": VALID.replace("converged=0", "extra=1 converged=0", 1),
    "reordered_row_fields": VALID.replace(
        "component=0 cell=12", "cell=12 component=0", 1
    ),
    "reordered_committed_fields": VALID.replace(
        "U=0.04 p_continuity=0.001", "p_continuity=0.001 U=0.04", 1
    ),
    "missing_row_field": VALID.replace("rhs_scale=2 ", "", 1),
    "missing_committed_field": VALID.replace("merit=0.04 ", "", 1),
    "missing_iteration_field": VALID.replace("iteration=1 ", "", 1),
    "duplicate_key": VALID.replace("cell=12", "cell=12 cell=12", 1),
    "double_space": VALID.replace("V45 iteration", "V45  iteration", 1),
    "tab_separator": VALID.replace("V45 iteration", "V45\titeration", 1),
    "trailing_space_row": VALID.replace("qualified=0\n", "qualified=0 \n", 1),
    "indented_extra_row": VALID.replace(
        "GLOBAL_NONLINEAR", " " + row(1, 0, 0.03) + "GLOBAL_NONLINEAR", 1
    ),
    "indented_duplicate_final": VALID + " Converged NO Iterations 1\n",
    "row_marker_suffix": VALID.replace(
        FINAL1,
        row(1, 0, 0.03).replace(
            "POST_SST_MOMENTUM_ROW_V45", "POST_SST_MOMENTUM_ROW_V45X"
        )
        + FINAL1,
    ),
    "committed_marker_suffix": VALID.replace(
        FINAL1,
        committed().replace(
            "GLOBAL_NONLINEAR_COMMITTED_V13", "GLOBAL_NONLINEAR_COMMITTED_V13X"
        )
        + FINAL1,
    ),
    "nul_line": VALID.replace("Converged", "\x00\nConverged", 1),
    "crlf_log": VALID.replace("\n", "\r\n"),
    # final line
    "final_leading_zero": VALID.replace("Iterations 1", "Iterations 01"),
    "final_plus_sign": VALID.replace("Iterations 1", "Iterations +1"),
    "final_underscore": VALID.replace("Iterations 1", "Iterations 1_0"),
    "final_trailing_space": VALID.replace("Iterations 1\n", "Iterations 1 \n"),
    "final_before_markers": FINAL1 + VALID.replace(FINAL1, ""),
    "junk_after_final": VALID + "junk\n",
    "duplicate_final": VALID + FINAL1,
    "final_yes": VALID.replace("Converged NO", "Converged YES"),
    "final_zero": VALID.replace("Iterations 1", "Iterations 0"),
    "final_count_too_large": VALID.replace("Iterations 1", "Iterations 2"),
    # non-canonical numeric tokens (value-preserving where possible)
    "nu_t_plus": VALID.replace("nu_t=1 ", "nu_t=+1 ", 1),
    "nu_t_leading_zero": VALID.replace("nu_t=1 ", "nu_t=01 ", 1),
    "nu_t_underscore": VALID.replace("nu_t=1 ", "nu_t=1_0 ", 1),
    "nu_t_dot_five": VALID.replace("nu_t=1 ", "nu_t=.5 ", 1),
    "nu_t_trailing_dot": VALID.replace("nu_t=1 ", "nu_t=1. ", 1),
    "nu_t_underflow": VALID.replace("nu_t=1 ", "nu_t=1e-999 ", 1),
    "nu_t_overflow": VALID.replace("nu_t=1 ", "nu_t=1e999 ", 1),
    "nu_t_nan": VALID.replace("nu_t=1 ", "nu_t=nan ", 1),
    "nu_t_inf": VALID.replace("nu_t=1 ", "nu_t=inf ", 1),
    "k_negative_zero": VALID.replace("k=1 ", "k=-0 ", 1),
    "k_double_zero_decimal": VALID.replace("k=1 ", "k=00.2 ", 1),
    "k_negative": VALID.replace("k=1 ", "k=-1 ", 1),
    "omega_zero": VALID.replace("omega=1 ", "omega=0 ", 1),
    "iteration_plus": VALID.replace("iteration=1", "iteration=+1", 1),
    "iteration_leading_zero": VALID.replace("iteration=1", "iteration=01", 1),
    "cell_plus": VALID.replace("cell=12", "cell=+12", 1),
    "cell_leading_zero": VALID.replace("cell=12", "cell=012", 1),
    "cell_underscore": VALID.replace("cell=12", "cell=1_2", 1),
    "cell_negative": VALID.replace("cell=12", "cell=-1", 1),
    "component_leading_zero": VALID.replace("component=1", "component=01", 1),
    "component_plus": VALID.replace("component=1", "component=+1", 1),
    "rhs_scale_below_floor": with_row2(BELOW_FLOOR_ROW2),
    "rhs_scale_zero": VALID.replace("rhs_scale=2", "rhs_scale=0", 1),
    # COMMITTED fields must all be validated against merit
    "p_continuity_negative": VALID.replace("p_continuity=0.001", "p_continuity=-0.001"),
    "p_continuity_nan": VALID.replace("p_continuity=0.001", "p_continuity=nan"),
    "p_continuity_inf": VALID.replace("p_continuity=0.001", "p_continuity=inf"),
    "p_continuity_above_merit": VALID.replace(
        "p_continuity=0.001", "p_continuity=0.05"
    ),
    "committed_k_negative": VALID.replace("k=1e-12", "k=-1"),
    "committed_k_above_merit": VALID.replace("k=1e-12", "k=1"),
    "committed_omega_negative": VALID.replace("omega=1e-13", "omega=-1e-13"),
    "committed_omega_above_merit": VALID.replace("omega=1e-13", "omega=1"),
    "nut_closure_negative": VALID.replace("nut_closure=0", "nut_closure=-0.1"),
    "nut_closure_above_merit": VALID.replace("nut_closure=0", "nut_closure=1"),
    "nut_closure_nan": VALID.replace("nut_closure=0", "nut_closure=nan"),
    "u_plus_token": VALID.replace("U=0.04", "U=+0.04"),
    "merit_leading_zero": VALID.replace("merit=0.04", "merit=04"),
    "merit_below_u": VALID.replace("merit=0.04", "merit=0.03"),
    "converged_claimed": VALID.replace("converged=0", "converged=1"),
    "converged_leading_zero": VALID.replace("converged=0", "converged=01"),
    "committed_qualified": VALID.replace(
        "converged=0 qualified=0", "converged=0 qualified=1"
    ),
    "row_committed_claimed": VALID.replace("committed=0", "committed=1", 1),
    # strict sequence: 3 rows (0, 1, 2) then COMMITTED, iterations 1..N
    "duplicate_row_same_cell": (
        row(1, 0, 0.03)
        + row(1, 1, 0.04)
        + row(1, 1, 0.04)
        + row(1, 2, 0.9)
        + committed()
        + FINAL1
    ),
    "duplicate_row_other_cell": (
        row(1, 0, 0.03)
        + row(1, 1, 0.04)
        + row(1, 1, 0.04, cell=99)
        + row(1, 2, 0.9)
        + committed()
        + FINAL1
    ),
    "missing_inactive_component": (
        row(1, 0, 0.03) + row(1, 1, 0.04) + committed() + FINAL1
    ),
    "missing_active_component": (
        row(1, 0, 0.03) + row(1, 2, 0.9) + committed() + FINAL1
    ),
    "out_of_order_1_0_2": (
        row(1, 1, 0.04) + row(1, 0, 0.03) + row(1, 2, 0.9) + committed() + FINAL1
    ),
    "out_of_order_0_2_1": (
        row(1, 0, 0.03) + row(1, 2, 0.9) + row(1, 1, 0.04) + committed() + FINAL1
    ),
    "committed_before_rows": committed() + VALID.replace(committed(), ""),
    "duplicate_committed": VALID.replace(FINAL1, committed() + FINAL1),
    "row_after_committed": VALID.replace(FINAL1, row(1, 0, 0.03) + FINAL1),
    "interleaved_iterations": (
        block(1, (0.03, 0.04, 0.9)).replace(committed(), "")
        + row(2, 0, 0.02)
        + committed()
        + row(2, 1, 0.01)
        + row(2, 2, 0.9)
        + committed(2, u="0.02", p="0.05", merit="0.06")
        + "Converged NO Iterations 2\n"
    ),
    "iterations_descending": (
        block(2, (0.02, 0.01, 0.9), u="0.02", p="0.05", merit="0.06")
        + block(1, (0.03, 0.04, 0.9))
        + "Converged NO Iterations 2\n"
    ),
    "iteration_gap": (
        block(1, (0.03, 0.04, 0.9))
        + block(3, (0.02, 0.01, 0.9), u="0.02", p="0.05", merit="0.06")
        + "Converged NO Iterations 3\n"
    ),
    "second_iteration_uncommitted": (
        block(1, (0.03, 0.04, 0.9))
        + row(2, 0, 0.02)
        + row(2, 1, 0.01)
        + row(2, 2, 0.9)
        + "Converged NO Iterations 2\n"
    ),
    # overflowing arithmetic must not be credited
    "roundoff_overflow": with_row2(OVERFLOW_ROUNDOFF_ROW2),
}


@pytest.mark.parametrize("log", INVALID_LOGS.values(), ids=INVALID_LOGS.keys())
def test_invalid_logs_rejected(log):
    with pytest.raises(ValueError):
        analyze(log)


def test_missing_active_component_message_preserved():
    with pytest.raises(ValueError, match="lacks reassembled"):
        analyze(INVALID_LOGS["missing_active_component"])


# --------------------------------------------------------- API misuse --


@pytest.mark.parametrize(
    "active",
    [
        (),
        (0, True),
        (True, 1),
        "xy",
        [0, 1],
        (1, 0),
        (0, 0),
        (0, 3),
        (0.0, 1),
        None,
        (0, "1"),
        1,
    ],
)
def test_invalid_active_components(active):
    with pytest.raises(ValueError):
        analyze(VALID, active_components=active)


@pytest.mark.parametrize(
    "sample", [(True,), (1, 1), (1.0,), "1", (0,), (-1,), [1], None, ("1",)]
)
def test_invalid_sample(sample):
    with pytest.raises(ValueError):
        analyze(VALID, sample=sample)


@pytest.mark.parametrize("log", [VALID.encode(), None, 123, VALID + "\ud800\n"])
def test_invalid_log_type(log):
    with pytest.raises(ValueError):
        analyze(log)


# ----------------------------------------------------------------- CLI --


def run_cli(args, timeout=10):
    return subprocess.run(
        [sys.executable, str(SCRIPT), *args],
        capture_output=True,
        text=True,
        timeout=timeout,
        check=False,
    )


@pytest.fixture()
def log_file(tmp_path):
    path = tmp_path / "solver.log"
    path.write_text(VALID)
    return path


def test_cli_valid(log_file, tmp_path):
    out = tmp_path / "report.json"
    proc = run_cli(["--log", str(log_file), "--output", str(out)])
    assert proc.returncode == 0, proc.stderr
    assert "V45_ROW_EVIDENCE status=INCOMPLETE_UNQUALIFIED committed=1" in proc.stdout
    assert json.loads(out.read_text())["committed_rows"] == 1
    assert not list(tmp_path.glob("*.partial"))


def test_cli_xyz(log_file, tmp_path):
    log_file.write_text(
        VALID.replace("U=0.04", "U=0.9").replace("merit=0.04", "merit=0.9")
    )
    out = tmp_path / "report.json"
    proc = run_cli(
        ["--log", str(log_file), "--output", str(out), "--active-components", "xyz"]
    )
    assert proc.returncode == 0, proc.stderr


@pytest.mark.parametrize(
    "args_builder",
    [
        lambda log, out: ["--lo", str(log), "--output", str(out)],
        lambda log, out: ["--log", str(log), "--log", str(log), "--output", str(out)],
        lambda log, out: [f"--log={log}", f"--log={log}", f"--output={out}"],
        lambda log, out: [
            "--log",
            str(log),
            "--output",
            str(out),
            "--active-components",
            "xz",
        ],
        lambda log, out: ["--log", str(log), "--output", str(out), "extra"],
        lambda log, out: ["--log", str(log)],
    ],
    ids=[
        "abbrev",
        "duplicate",
        "duplicate_eq",
        "bad_choice",
        "positional",
        "missing_output",
    ],
)
def test_cli_rejects_bad_arguments(log_file, tmp_path, args_builder):
    out = tmp_path / "report.json"
    proc = run_cli(args_builder(log_file, out))
    assert proc.returncode == 2
    assert "Traceback" not in proc.stderr
    assert not out.exists()


def test_cli_missing_log_no_traceback(tmp_path):
    out = tmp_path / "report.json"
    proc = run_cli(["--log", str(tmp_path / "nope.log"), "--output", str(out)])
    assert proc.returncode == 2
    assert "Traceback" not in proc.stderr
    assert not out.exists()


def test_cli_invalid_log_preserves_existing_output(log_file, tmp_path):
    log_file.write_text("not a solver log\n")
    out = tmp_path / "report.json"
    out.write_text("previous\n")
    proc = run_cli(["--log", str(log_file), "--output", str(out)])
    assert proc.returncode == 2
    assert "Traceback" not in proc.stderr
    assert out.read_text() == "previous\n"
    assert not list(tmp_path.glob("*.partial"))


def test_cli_log_symlink_rejected(log_file, tmp_path):
    link = tmp_path / "link.log"
    link.symlink_to(log_file)
    out = tmp_path / "report.json"
    proc = run_cli(["--log", str(link), "--output", str(out)])
    assert proc.returncode == 2
    assert not out.exists()


def test_cli_log_directory_rejected(tmp_path):
    out = tmp_path / "report.json"
    proc = run_cli(["--log", str(tmp_path), "--output", str(out)])
    assert proc.returncode == 2
    assert "Traceback" not in proc.stderr
    assert not out.exists()


@pytest.mark.skipif(not hasattr(os, "mkfifo"), reason="no FIFO")
def test_cli_log_fifo_does_not_block(tmp_path):
    fifo = tmp_path / "log.fifo"
    os.mkfifo(fifo)
    out = tmp_path / "report.json"
    proc = run_cli(["--log", str(fifo), "--output", str(out)], timeout=5)
    assert proc.returncode == 2
    assert not out.exists()


def test_cli_output_never_overwrites_log(log_file, tmp_path):
    proc = run_cli(["--log", str(log_file), "--output", str(log_file)])
    assert proc.returncode == 2
    assert log_file.read_text() == VALID


def test_cli_output_hardlink_to_log_rejected(log_file, tmp_path):
    alias = tmp_path / "alias.json"
    os.link(log_file, alias)
    proc = run_cli(["--log", str(log_file), "--output", str(alias)])
    assert proc.returncode == 2
    assert log_file.read_text() == VALID


def test_cli_output_symlink_rejected(log_file, tmp_path):
    victim = tmp_path / "victim.json"
    victim.write_text("victim\n")
    link = tmp_path / "link.json"
    link.symlink_to(victim)
    proc = run_cli(["--log", str(log_file), "--output", str(link)])
    assert proc.returncode == 2
    assert victim.read_text() == "victim\n"


@pytest.mark.skipif(not hasattr(os, "mkfifo"), reason="no FIFO")
def test_cli_output_fifo_does_not_block(log_file, tmp_path):
    fifo = tmp_path / "out.fifo"
    os.mkfifo(fifo)
    proc = run_cli(["--log", str(log_file), "--output", str(fifo)], timeout=5)
    assert proc.returncode == 2
    assert log_file.read_text() == VALID


def test_cli_output_directory_rejected(log_file, tmp_path):
    proc = run_cli(["--log", str(log_file), "--output", str(tmp_path)])
    assert proc.returncode == 2
    assert "Traceback" not in proc.stderr


def test_cli_output_parent_must_exist(log_file, tmp_path):
    out = tmp_path / "missing-dir" / "report.json"
    proc = run_cli(["--log", str(log_file), "--output", str(out)])
    assert proc.returncode == 2
    assert not out.parent.exists()


def test_cli_replaces_existing_regular_output(log_file, tmp_path):
    out = tmp_path / "report.json"
    out.write_text("stale\n")
    proc = run_cli(["--log", str(log_file), "--output", str(out)])
    assert proc.returncode == 0, proc.stderr
    assert json.loads(out.read_text())["status"] == "INCOMPLETE_UNQUALIFIED"
    assert not list(tmp_path.glob("*.partial"))


def test_main_in_process(log_file, tmp_path, capsys):
    out = tmp_path / "report.json"
    assert main(["--log", str(log_file), "--output", str(out)]) == 0
    assert "V45_ROW_EVIDENCE" in capsys.readouterr().out
    assert main([]) == 2
    capsys.readouterr()


def test_bounded_read_and_marker_cap(log_file, tmp_path, monkeypatch, capsys):
    out = tmp_path / "report.json"
    monkeypatch.setattr(mod, "_MAX_FILE_BYTES", 16)
    assert main(["--log", str(log_file), "--output", str(out)]) == 2
    assert not out.exists()
    monkeypatch.setattr(mod, "_MAX_FILE_BYTES", 512 * 1024**2)
    monkeypatch.setattr(mod, "_MAX_MARKER_LINES", 2)
    assert main(["--log", str(log_file), "--output", str(out)]) == 2
    assert not out.exists()
    capsys.readouterr()
