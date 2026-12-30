"""Fail-closed validation of the PCD Fp replay campaign against its producer.

The producer is tests/validation/test_pcd_fp_replay.cpp: 26 JSON fields per
method in METHODS order, SolverStatus 0..3 (default 3), non-finite doubles
printed as the -1 sentinel, setup failure reported with default fields, and
CFP01 captures bounded by pcd_fp_capture.h (n <= 1e6, nnz <= 2e7).
"""

from __future__ import annotations

import importlib.util
import json
import os
import struct
from pathlib import Path
from types import SimpleNamespace

import pytest

ROOT = Path(__file__).resolve().parents[2]
SPEC = importlib.util.spec_from_file_location(
    "pcd_fp_replay_campaign", ROOT / "scripts/pcd_fp_replay_campaign.py"
)
assert SPEC and SPEC.loader
mod = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(mod)


def capture_bytes(n=3, nnz=7):
    size = 28 + 20 * n + 12 * nnz
    return b"CFDXFP01" + struct.pack("<QQ", n, nnz) + bytes(size - 24)


def row(method, capture, **over):
    r = {
        "capture": str(capture),
        "method": method,
        "rows": 3,
        "nnz": 7,
        "setup_ok": True,
        "setup_seconds": 0.001,
        "first_seconds": 0.002,
        "second_seconds": 0.0,
        "preconditioner_probe_ok": True,
        "probe_correction_l2": 0.5,
        "probe_A_correction_l2": 0.25,
        "bounded_action_fallbacks": 0,
        "probe_cosine": 0.9,
        "first_status": 0,
        "first_iterations": 10,
        "first_true_relative_rhs": 1e-9,
        "first_true_relative_initial": 1e-8,
        "first_true_l2": 2e-9,
        "second_attempted": False,
        "second_improved": False,
        "second_status": 0,
        "second_iterations": 10,
        "best_true_relative_rhs": 1e-9,
        "best_true_l2": 2e-9,
        "total_seconds_two_passes": 0.003,
        "error": "",
    }
    r.update(over)
    return r


def setup_fail_row(method, capture, **over):
    base = row(
        method,
        capture,
        setup_ok=False,
        first_seconds=0.0,
        preconditioner_probe_ok=False,
        probe_correction_l2=0.0,
        probe_A_correction_l2=0.0,
        probe_cosine=0.0,
        first_status=3,
        first_iterations=0,
        first_true_relative_rhs=0.0,
        first_true_relative_initial=0.0,
        first_true_l2=0.0,
        second_status=3,
        second_iterations=0,
        best_true_relative_rhs=0.0,
        best_true_l2=0.0,
        total_seconds_two_passes=0.001,
        error="PRECONDITIONER_SETUP_FAILED",
    )
    base.update(over)
    return base


@pytest.fixture()
def env(tmp_path):
    capture = tmp_path / "cap.cfp"
    capture.write_bytes(capture_bytes())
    exe = tmp_path / "replay"
    exe.write_bytes(b"fixture")
    return tmp_path, capture, exe


def runner_for(rows, returncode=0, stderr=""):
    def runner(_args, **_kwargs):
        return SimpleNamespace(
            returncode=returncode,
            stdout="\n".join(json.dumps(r) for r in rows) + "\n",
            stderr=stderr,
        )

    return runner


def compare_rows(env, rows, **kw):
    _tmp, capture, exe = env
    return mod.compare([capture], exe, runner=runner_for(rows), **kw)


def mutated(env, **over):
    _tmp, capture, _exe = env
    rows = [row(m, capture) for m in mod.METHODS]
    rows[0].update(over)
    return rows


# --- forged / inconsistent producer rows ------------------------------------


@pytest.mark.parametrize(
    "over",
    [
        {"first_true_relative_rhs": -0.5, "best_true_relative_rhs": -0.5},
        {"setup_ok": "false"},
        {"setup_ok": 1},
        {"first_status": False},
        {"first_status": 0.0},
        {"first_status": 4},
        {"first_status": -1},
        {"first_true_relative_rhs": False, "best_true_relative_rhs": False},
        {"first_true_relative_rhs": "1e-9"},
        {"rows": 3.0},
        {"rows": True},
        {"rows": 4},  # disagrees with the CFP01 header / other methods
        {"nnz": 8},
        {"nnz": 20_000_001},
        {"first_iterations": 101},  # over the 100-iteration budget
        {"first_iterations": -1},
        {"first_iterations": 10.0},
        {"second_iterations": 101},
        {"bounded_action_fallbacks": -1},
        {"bounded_action_fallbacks": 1.5},
        {"bounded_action_fallbacks": True},
        {"probe_cosine": 2.0},
        {"probe_cosine": -1.5},
        {"probe_correction_l2": -0.5},
        {"preconditioner_probe_ok": False},  # probe values must then be 0
        {"setup_seconds": -2.0},
        {"total_seconds_two_passes": 99.0},  # not the sum of the passes
        {"setup_seconds": -1},  # sentinel component, finite total
        {"capture": "/elsewhere/other.cfp"},
        {"error": "boom\x01"},
        {"error": "x" * 5000},
        {"second_status": 1},  # not attempted: second copies first
        {"second_iterations": 9},
        {"best_true_relative_rhs": 5e-10, "best_true_l2": 1e-9},  # not attempted
        {"best_true_relative_rhs": 2e-9, "best_true_l2": 4e-9},  # best > first
        {"second_improved": True},  # improved without attempting
        {"qualified": True},  # extra field smuggled into the report
    ],
)
def test_forged_row_rejected(env, over):
    with pytest.raises(ValueError):
        compare_rows(env, mutated(env, **over))


def test_sentinel_residual_never_meets_tolerance(env):
    # -1 is the producer's non-finite sentinel, never a tiny residual: the
    # row stays as data but both verdicts must be false.
    rows = mutated(
        env,
        first_true_relative_rhs=-1,
        first_true_relative_initial=-1,
        first_true_l2=-1,
        best_true_relative_rhs=-1,
        best_true_l2=-1,
    )
    report = compare_rows(env, rows)
    assert not report["records"][0]["first_meets_true_tolerance"]
    assert not report["records"][0]["two_pass_meets_true_tolerance"]


def test_missing_field_rejected(env):
    rows = mutated(env)
    del rows[0]["first_iterations"]
    with pytest.raises(ValueError):
        compare_rows(env, rows)


def test_method_order_must_match_producer(env):
    _tmp, capture, _exe = env
    rows = [row(m, capture) for m in reversed(mod.METHODS)]
    with pytest.raises(ValueError):
        compare_rows(env, rows)


def test_second_attempt_inconsistencies_rejected(env):
    _tmp, capture, _exe = env
    base = [row(m, capture) for m in mod.METHODS]
    # Attempted although the first pass already met the tolerance.
    rows = [dict(r) for r in base]
    rows[0].update(second_attempted=True, second_improved=True)
    with pytest.raises(ValueError):
        compare_rows(env, rows)
    # Improved but the best residual did not improve.
    rows = [dict(r) for r in base]
    rows[0].update(
        first_status=1,
        first_iterations=100,
        first_true_relative_rhs=1e-5,
        first_true_l2=2e-5,
        second_attempted=True,
        second_improved=True,
        second_status=0,
        second_iterations=42,
        second_seconds=0.001,
        best_true_relative_rhs=1e-5,
        best_true_l2=2e-5,
        total_seconds_two_passes=0.004,
    )
    with pytest.raises(ValueError):
        compare_rows(env, rows)
    # Attempted, not improved, yet best differs from first (producer resets).
    rows[0].update(
        second_improved=False, best_true_relative_rhs=5e-10, best_true_l2=1e-9
    )
    with pytest.raises(ValueError):
        compare_rows(env, rows)


def test_setup_failure_must_carry_producer_defaults(env):
    _tmp, capture, _exe = env
    rows = [row(m, capture) for m in mod.METHODS]
    rows[0] = setup_fail_row(mod.METHODS[0], capture, first_status=0)
    with pytest.raises(ValueError):
        compare_rows(env, rows)
    rows[0] = setup_fail_row(mod.METHODS[0], capture, error="")
    with pytest.raises(ValueError):
        compare_rows(env, rows)


def test_error_row_never_meets_tolerance(env):
    _tmp, capture, _exe = env
    rows = [row(m, capture) for m in mod.METHODS]
    rows[0] = row(
        mod.METHODS[0],
        capture,
        first_status=3,
        first_iterations=0,
        first_true_relative_rhs=0.0,
        first_true_relative_initial=0.0,
        first_true_l2=0.0,
        second_status=3,
        second_iterations=0,
        best_true_relative_rhs=0.0,
        best_true_l2=0.0,
        error="exception during replay",
    )
    report = compare_rows(env, rows)
    assert not report["records"][0]["first_meets_true_tolerance"]
    assert not report["records"][0]["two_pass_meets_true_tolerance"]


def test_setup_failure_row_accepted_but_never_passes(env):
    _tmp, capture, _exe = env
    rows = [row(m, capture) for m in mod.METHODS]
    rows[-1] = setup_fail_row(mod.METHODS[-1], capture)
    report = compare_rows(env, rows)
    assert not report["records"][-1]["two_pass_meets_true_tolerance"]
    assert sum(r["two_pass_meets_true_tolerance"] for r in report["records"]) == 8


# --- raw stdout strictness ---------------------------------------------------


def raw_runner(stdout, returncode=0, stderr=""):
    def runner(_args, **_kwargs):
        return SimpleNamespace(returncode=returncode, stdout=stdout, stderr=stderr)

    return runner


def test_duplicate_json_key_rejected(env):
    _tmp, capture, exe = env
    lines = [json.dumps(row(m, capture)) for m in mod.METHODS]
    lines[0] = lines[0].replace(
        '"first_true_relative_rhs": 1e-09',
        '"first_true_relative_rhs": 1.0, "first_true_relative_rhs": 1e-09',
    )
    with pytest.raises(ValueError):
        mod.compare([capture], exe, runner=raw_runner("\n".join(lines)))


@pytest.mark.parametrize("token", ["NaN", "Infinity", "-Infinity"])
def test_non_finite_json_constant_rejected(env, token):
    _tmp, capture, exe = env
    lines = [json.dumps(row(m, capture)) for m in mod.METHODS]
    lines[0] = lines[0].replace("1e-09", token, 1)
    with pytest.raises(ValueError):
        mod.compare([capture], exe, runner=raw_runner("\n".join(lines)))


def test_non_object_row_and_blank_line_rejected(env):
    _tmp, capture, exe = env
    lines = [json.dumps(row(m, capture)) for m in mod.METHODS]
    with pytest.raises(ValueError):
        mod.compare([capture], exe, runner=raw_runner("\n".join(["[1,2]"] + lines[1:])))
    with pytest.raises(ValueError):
        mod.compare([capture], exe, runner=raw_runner("\n".join(lines) + "\n\n"))
    with pytest.raises(ValueError):
        mod.compare([capture], exe, runner=raw_runner("\n".join(lines) + "\ngarbage"))


def test_runner_result_types_checked(env):
    _tmp, capture, exe = env
    good = "\n".join(json.dumps(row(m, capture)) for m in mod.METHODS)
    for result in (
        SimpleNamespace(returncode=False, stdout=good, stderr=""),
        SimpleNamespace(returncode=0, stdout=good.encode(), stderr=""),
        SimpleNamespace(returncode=0, stdout=good, stderr=None),
        SimpleNamespace(returncode=0, stdout=good),
    ):
        with pytest.raises(ValueError):
            mod.compare([capture], exe, runner=lambda *a, _r=result, **k: _r)


def test_huge_stdout_rejected(env):
    _tmp, capture, exe = env
    lines = [json.dumps(row(m, capture)) for m in mod.METHODS]
    lines[0] = json.dumps(row(mod.METHODS[0], capture, error="x" * 2_000_000))
    with pytest.raises(ValueError):
        mod.compare([capture], exe, runner=raw_runner("\n".join(lines)))


def test_record_keys_in_producer_order(env):
    _tmp, capture, _exe = env
    rows = [dict(reversed(list(row(m, capture).items()))) for m in mod.METHODS]
    report = compare_rows(env, rows)
    keys = list(report["records"][0])
    assert keys[:3] == ["capture", "method", "rows"]
    assert keys[-3:] == [
        "capture_sha256",
        "first_meets_true_tolerance",
        "two_pass_meets_true_tolerance",
    ]


# --- controls, captures, executable ------------------------------------------


@pytest.mark.parametrize(
    "kw",
    [
        {"budget": True},
        {"budget": 100.0},
        {"budget": "100"},
        {"budget": 0},
        {"budget": 5001},
        {"tolerance": True},
        {"tolerance": "1e-8"},
        {"tolerance": float("nan")},
        {"tolerance": float("inf")},
        {"tolerance": 1e-3},
        {"tolerance": 1e-15},
    ],
)
def test_controls_checked(env, kw):
    with pytest.raises(ValueError):
        compare_rows(env, mutated(env), **kw)


def test_duplicate_and_aliased_captures_rejected(env):
    tmp, capture, exe = env
    rows = [row(m, capture) for m in mod.METHODS]
    with pytest.raises(ValueError):
        mod.compare([capture, capture], exe, runner=runner_for(rows))
    alias = tmp / "alias.cfp"
    alias.symlink_to(capture)
    with pytest.raises(ValueError):
        mod.compare([capture, alias], exe, runner=runner_for(rows))
    hard = tmp / "hard.cfp"
    os.link(capture, hard)
    with pytest.raises(ValueError):
        mod.compare([capture, hard], exe, runner=runner_for(rows))


@pytest.mark.parametrize(
    "blob",
    [
        b"",
        b"CFDXFP01",
        b"XXXXXXXX" + capture_bytes()[8:],
        capture_bytes()[:-1],  # truncated
        capture_bytes() + b"\x00",  # extra byte
        capture_bytes(n=0, nnz=0),
        capture_bytes(n=3, nnz=2),  # nnz < n
        capture_bytes(n=1_000_001, nnz=1_000_001),
    ],
)
def test_malformed_capture_rejected(env, blob):
    tmp, _capture, exe = env
    bad = tmp / "bad.cfp"
    bad.write_bytes(blob)
    rows = [row(m, bad) for m in mod.METHODS]
    with pytest.raises(ValueError):
        mod.compare([bad], exe, runner=runner_for(rows))


def test_capture_container_and_count_checked(env):
    tmp, capture, exe = env
    rows = [row(m, capture) for m in mod.METHODS]
    with pytest.raises(ValueError):
        mod.compare(str(capture), exe, runner=runner_for(rows))
    with pytest.raises(ValueError):
        mod.compare(
            [tmp / f"c{i}.cfp" for i in range(1025)], exe, runner=runner_for(rows)
        )
    with pytest.raises(ValueError):
        mod.compare([tmp / ("x" * 5000)], exe, runner=runner_for(rows))


def test_fifo_capture_rejected_without_hanging(env):
    tmp, _capture, exe = env
    fifo = tmp / "fifo.cfp"
    os.mkfifo(fifo)
    with pytest.raises(ValueError):
        mod.compare([fifo], exe, runner=runner_for([]))


def test_capture_or_executable_mutated_during_run_rejected(env):
    _tmp, capture, exe = env
    rows = [row(m, capture) for m in mod.METHODS]
    original = capture.read_bytes()

    def mutating_capture(*_a, **_k):
        capture.write_bytes(original[:-1] + b"\x01")
        return SimpleNamespace(
            returncode=0,
            stdout="\n".join(json.dumps(r) for r in rows),
            stderr="",
        )

    with pytest.raises(ValueError):
        mod.compare([capture], exe, runner=mutating_capture)
    capture.write_bytes(original)

    def mutating_exe(*_a, **_k):
        exe.write_bytes(b"other fixture")
        return SimpleNamespace(
            returncode=0,
            stdout="\n".join(json.dumps(r) for r in rows),
            stderr="",
        )

    with pytest.raises(ValueError):
        mod.compare([capture], exe, runner=mutating_exe)


def test_non_executable_executable_rejected(env):
    _tmp, capture, exe = env
    exe.chmod(0o644)
    with pytest.raises(ValueError):
        mod.compare([capture], exe)  # default subprocess runner


def test_digest_refuses_directory(env):
    tmp, _capture, _exe = env
    with pytest.raises(ValueError):
        mod.digest(tmp)


# --- CLI ---------------------------------------------------------------------


def write_fake_exe(tmp, error=""):
    rows = []
    for m in mod.METHODS:
        r = row(m, "CAP")
        if error and m == mod.METHODS[0]:
            r.update(
                first_status=3,
                first_iterations=0,
                first_true_relative_rhs=0.0,
                first_true_relative_initial=0.0,
                first_true_l2=0.0,
                second_status=3,
                second_iterations=0,
                best_true_relative_rhs=0.0,
                best_true_l2=0.0,
                error=error,
            )
        rows.append(r)
    exe = tmp / "fake_replay"
    exe.write_text(
        "#!/usr/bin/env python3\nimport json, sys\nrows = "
        + repr(rows)
        + "\nfor r in rows:\n    r['capture'] = sys.argv[1]\n"
        "    print(json.dumps(r))\n"
    )
    exe.chmod(0o755)
    return exe


@pytest.fixture()
def cli(tmp_path):
    capture = tmp_path / "cap.cfp"
    capture.write_bytes(capture_bytes())
    exe = write_fake_exe(tmp_path)
    out = tmp_path / "out"
    return tmp_path, capture, exe, out


def cli_args(capture, exe, out, *extra):
    return [
        "--capture",
        str(capture),
        "--executable",
        str(exe),
        "--output-dir",
        str(out),
        *extra,
    ]


def test_cli_nominal(cli, capsys):
    _tmp, capture, exe, out = cli
    assert mod.main(cli_args(capture, exe, out)) == 0
    assert "strict_inner_pass=9" in capsys.readouterr().out
    assert (out / "pcd_fp_replay.json").is_file()
    assert (out / "pcd_fp_replay.csv").is_file()


@pytest.mark.parametrize(
    "extra",
    [
        ["--budget", "1_00"],
        ["--budget", "+100"],
        ["--budget", "0100"],
        ["--budget", "100", "--budget", "50"],
        ["--tolerance", "nan"],
        ["--tolerance", "1_0e-8"],
        ["--tolerance", "inf"],
        ["--executabl", "x"],
        [
            "--require-all-true-residual",
        ],
    ],
)
def test_cli_lax_forms_rejected(cli, extra):
    _tmp, capture, exe, out = cli
    assert mod.main(cli_args(capture, exe, out, *extra)) == 2
    assert not (out / "pcd_fp_replay.json").exists()


def test_cli_capture_dir_must_exist_and_contain_captures(cli):
    tmp, capture, exe, out = cli
    assert (
        mod.main(cli_args(capture, exe, out, "--capture-dir", str(tmp / "nope"))) == 2
    )
    empty = tmp / "empty"
    empty.mkdir()
    assert mod.main(cli_args(capture, exe, out, "--capture-dir", str(empty))) == 2
    assert mod.main(cli_args(capture, exe, out, "--capture-dir", str(capture))) == 2
    assert not (out / "pcd_fp_replay.json").exists()


def test_cli_duplicate_capture_alias_rejected(cli):
    tmp, capture, exe, out = cli
    alias = tmp / "." / "cap.cfp"
    args = cli_args(capture, exe, out) + ["--capture", str(alias)]
    assert mod.main(args) == 2
    assert not (out / "pcd_fp_replay.json").exists()


def test_cli_output_symlinks_not_followed(cli):
    tmp, capture, exe, out = cli
    victim_dir = tmp / "victim_dir"
    victim_dir.mkdir()
    (victim_dir / "pcd_fp_replay.json").write_text("victim")
    out.symlink_to(victim_dir, target_is_directory=True)
    assert mod.main(cli_args(capture, exe, out)) == 2
    assert (victim_dir / "pcd_fp_replay.json").read_text() == "victim"
    out.unlink()
    out.mkdir()
    victim = tmp / "victim.txt"
    victim.write_text("victim")
    (out / "pcd_fp_replay.json").symlink_to(victim)
    assert mod.main(cli_args(capture, exe, out)) == 2
    assert victim.read_text() == "victim"


def test_cli_output_must_not_clobber_capture(cli):
    tmp, _capture, exe, _out = cli
    capture = tmp / "pcd_fp_replay.json"
    capture.write_bytes(capture_bytes())
    before = capture.read_bytes()
    assert mod.main(cli_args(capture, exe, tmp)) == 2
    assert capture.read_bytes() == before


def test_cli_csv_formula_injection_escaped(cli):
    tmp, capture, _exe, out = cli
    exe = write_fake_exe(tmp, error="=2+5")
    assert mod.main(cli_args(capture, exe, out)) == 0
    csv_text = (out / "pcd_fp_replay.csv").read_text()
    assert "'=2+5" in csv_text
    assert ",=2+5" not in csv_text


def test_cli_argv_must_be_list_of_strings(cli):
    assert mod.main("--capture") == 2
    assert mod.main([1, 2]) == 2
