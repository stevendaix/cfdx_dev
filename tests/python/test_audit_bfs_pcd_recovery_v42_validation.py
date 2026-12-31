from __future__ import annotations

import hashlib
import json
import os

import pytest

from scripts import audit_bfs_pcd_recovery_v42 as module
from scripts.audit_bfs_pcd_recovery_v42 import audit, main

_FINGERPRINT = [
    ("A", "aa670a634d0fee97"),
    ("b", "cbcfa394bfde5d1d"),
    ("x0", "bca7010f84b2cdef"),
    ("rows", "608"),
    ("nnz", "7080"),
    ("fnv64_not_sha256", "1"),
    ("physical_converged", "0"),
]
_BASELINE = [
    ("momentum_l2", "0.00627493"),
    ("momentum_rhs_l2", "1"),
    ("momentum_relative_block", "0.00627493"),
    ("momentum_worst_row", "10"),
    ("momentum_linf", "0.001"),
    ("continuity_l2", "0"),
    ("continuity_rhs_l2", "0"),
    ("continuity_relative_block", "0"),
    ("continuity_worst_row", "0"),
    ("continuity_linf", "0"),
    ("momentum_squared_defect_fraction", "1"),
    ("full_relative", "0.00627493"),
    ("krylov_status", "1"),
    ("iterations", "300"),
]
_RECOVERY = [
    ("attempted", "1"),
    ("adopted", "1"),
    ("primary_model", "PCD"),
    ("recovery_model", "BlockLocal"),
    ("primary_status", "1"),
    ("primary_iterations", "300"),
    ("primary_budget", "300"),
    ("recovery_status", "0"),
    ("recovery_iterations", "40"),
    ("true_relative", "5.201229499689e-13"),
    ("momentum_relative", "6.000000000000e-13"),
    ("continuity_and_gauge_relative", "4.000000000000e-13"),
    ("unchanged_tolerance", "1.000000000000e-12"),
    ("original_A_unchanged", "1"),
    ("physical_qualified", "0"),
]
# A V16 record coherent with an overridden recovery record below:
# hypot(3e-13, 4e-13) / hypot(1, 1) = 3.535533905933e-13.
_RECOVERY_V16 = [
    ("momentum_l2", "3e-13"),
    ("momentum_rhs_l2", "1"),
    ("momentum_relative_block", "3e-13"),
    ("momentum_worst_row", "10"),
    ("momentum_linf", "1e-13"),
    ("continuity_l2", "4e-13"),
    ("continuity_rhs_l2", "1"),
    ("continuity_relative_block", "4e-13"),
    ("continuity_worst_row", "500"),
    ("continuity_linf", "2e-13"),
    ("momentum_squared_defect_fraction", "0.36"),
    ("full_relative", "3.535533905933e-13"),
    ("krylov_status", "0"),
    ("iterations", "340"),
]


def _line(marker: str, fields: list[tuple[str, str]], **overrides: str) -> str:
    return (
        marker
        + " "
        + " ".join(f"{name}={overrides.get(name, value)}" for name, value in fields)
    )


def fingerprint(**overrides: str) -> str:
    return _line("COUPLED_MATRIX_FINGERPRINT_V40", _FINGERPRINT, **overrides)


def baseline(**overrides: str) -> str:
    return _line("COUPLED_BLOCK_TRUE_RESIDUAL_V16", _BASELINE, **overrides)


def recovery(**overrides: str) -> str:
    return _line("COUPLED_PCD_BLOCKLOCAL_RECOVERY_V42", _RECOVERY, **overrides)


def recovery_v16(**overrides: str) -> str:
    return _line("COUPLED_BLOCK_TRUE_RESIDUAL_V16", _RECOVERY_V16, **overrides)


def base_log(*lines: str) -> str:
    return "\n".join(lines or [fingerprint(), baseline()]) + "\n"


def recovery_log(*lines: str) -> str:
    return "\n".join(lines or [fingerprint(), recovery()]) + "\n"


def _write_pair(tmp_path, base: str | None = None, rec: str | None = None):
    base_path = tmp_path / "pcd.log"
    rec_path = tmp_path / "retry.log"
    base_path.write_text(base_log() if base is None else base, encoding="utf-8")
    rec_path.write_text(recovery_log() if rec is None else rec, encoding="utf-8")
    return base_path, rec_path


def test_producer_form_qualifies(tmp_path) -> None:
    base_path, rec_path = _write_pair(tmp_path)
    result = audit(base_path, rec_path)
    assert result == {
        "schema": "CFDX_BFS_PCD_BLOCKLOCAL_RECOVERY_V42/1",
        "original_system_fingerprint": {
            "A": "aa670a634d0fee97",
            "b": "cbcfa394bfde5d1d",
            "x0": "bca7010f84b2cdef",
            "rows": "608",
            "nnz": "7080",
        },
        "baseline_pcd_true_relative": 0.00627493,
        "recovery_count": 1,
        "first_recovery_true_relative": 5.201229499689e-13,
        "frozen_linear_system_converged": True,
        "pure_pcd_convergence_proven": False,
        "global_physical_convergence_proven": False,
        "qualification": "LINEAR_RECOVERY_ONLY",
        "baseline_log": {
            "path": str(base_path),
            "sha256": hashlib.sha256(base_path.read_bytes()).hexdigest(),
        },
        "recovery_log": {
            "path": str(rec_path),
            "sha256": hashlib.sha256(rec_path.read_bytes()).hexdigest(),
        },
    }


def test_coherent_recovery_v16_qualifies(tmp_path) -> None:
    rec = recovery_log(
        fingerprint(),
        recovery(
            true_relative="3.535533905933e-13",
            momentum_relative="3.000000000000e-13",
            continuity_and_gauge_relative="4.000000000000e-13",
        ),
        recovery_v16(),
    )
    base_path, rec_path = _write_pair(tmp_path, rec=rec)
    assert audit(base_path, rec_path)["recovery_count"] == 1


@pytest.mark.parametrize(
    "rec_line",
    [
        recovery(
            primary_status="2",
            primary_iterations="10",
            true_relative="0.000000000000e+00",
        ),
        recovery(primary_status="3", primary_iterations="0"),
        recovery(
            true_relative="5.201229499689e-14",
            unchanged_tolerance="1.000000000000e-13",
        ),
    ],
)
def test_producer_variants_qualify(tmp_path, rec_line: str) -> None:
    base_path, rec_path = _write_pair(
        tmp_path, rec=recovery_log(fingerprint(), rec_line)
    )
    assert audit(base_path, rec_path)["frozen_linear_system_converged"] is True


@pytest.mark.parametrize(
    "fp_line",
    [
        fingerprint(A="zzzzzzzzzzzzzzzz"),
        fingerprint(A="AA670A634D0FEE97"),
        fingerprint(rows="607"),
        fingerprint(rows="0"),
        fingerprint(nnz="369665"),  # > 608**2
        fingerprint(nnz="0"),
        fingerprint(fnv64_not_sha256="0"),
        fingerprint(physical_converged="1"),
        fingerprint(rows="+608"),
        fingerprint(rows="0608"),
        fingerprint(rows="6_08"),
        fingerprint() + " A=bb670a634d0fee97",
        fingerprint().replace(" nnz=7080", ""),
        fingerprint() + " extra=1",
        fingerprint() + " junk",
        fingerprint()
        .replace("A=aa670a634d0fee97 b=", "b=")
        .replace("x0=bca7010f84b2cdef", "x0=bca7010f84b2cdef A=aa670a634d0fee97"),
        "COUPLED_MATRIX_FINGERPRINT_V40",
    ],
)
def test_reject_forged_fingerprint(tmp_path, fp_line: str) -> None:
    # Forged identically in both logs: equality alone must not certify it.
    base_path, rec_path = _write_pair(
        tmp_path,
        base=base_log(fp_line, baseline()),
        rec=recovery_log(fp_line, recovery()),
    )
    with pytest.raises(ValueError):
        audit(base_path, rec_path)


@pytest.mark.parametrize(
    "line",
    [
        baseline().replace(" momentum_l2=0.00627493", ""),
        baseline() + " extra=1",
        baseline(krylov_status="0") + " krylov_status=1",
        baseline() + " krylov_status=1",
        baseline(krylov_status="4"),
        baseline(krylov_status="-1"),
        baseline(krylov_status="01"),
        baseline(iterations="-1"),
        baseline(iterations="3_00"),
        baseline(full_relative="6.27493e-3"),  # exponent not producer form
        baseline(full_relative="+0.00627493"),
        baseline(full_relative="nan"),
        # A baseline already inside the unchanged gate is not a failure
        # the recovery can be credited with fixing.
        baseline(
            momentum_l2="1e-13",
            momentum_relative_block="1e-13",
            momentum_linf="1e-14",
            full_relative="1e-13",
        ),
        # Producer arithmetic incoherence.
        baseline(momentum_relative_block="0.1"),
        baseline(continuity_relative_block="0.1"),
        baseline(momentum_squared_defect_fraction="0.5"),
        baseline(momentum_linf="0.01"),
        baseline(momentum_worst_row="456"),
        baseline(continuity_worst_row="500"),  # linf=0 => worst_row stays 0
        baseline(momentum_rhs_l2="2"),
        baseline(full_relative="0.1"),
    ],
)
def test_reject_forged_baseline(tmp_path, line: str) -> None:
    base_path, rec_path = _write_pair(tmp_path, base=base_log(fingerprint(), line))
    with pytest.raises(ValueError):
        audit(base_path, rec_path)


@pytest.mark.parametrize(
    "line",
    [
        recovery(adopted="0") + " adopted=1",
        recovery() + " adopted=1",
        recovery().replace(" momentum_relative=6.000000000000e-13", ""),
        recovery() + " extra=1",
        recovery() + " junk",
        recovery().replace(
            "primary_status=1 primary_iterations=300",
            "primary_iterations=300 primary_status=1",
        ),
        recovery(primary_status="4"),
        recovery(primary_status="0"),
        recovery(primary_iterations="301"),
        recovery(primary_iterations="299"),  # MAX_ITER must exhaust budget
        recovery(primary_budget="0", primary_iterations="0"),
        recovery(recovery_iterations="+40"),
        recovery(recovery_iterations="040"),
        # A loosened tolerance must not certify under the production gate.
        recovery(unchanged_tolerance="1.000000000000e-09"),
        recovery(unchanged_tolerance="1.000000000000e+00"),
        recovery(unchanged_tolerance="1e-12"),  # not scientific/12 form
        recovery(true_relative="5.201229499689e-13".replace("e-13", "e-3")),
        recovery(true_relative="-5.201229499689e-13"),
        recovery(true_relative="5.201229499689e-999"),
        recovery(momentum_relative="6e-13"),
        recovery(continuity_and_gauge_relative="nan"),
        recovery(physical_qualified="1"),
        recovery(original_A_unchanged="0"),
    ],
)
def test_reject_forged_recovery(tmp_path, line: str) -> None:
    base_path, rec_path = _write_pair(tmp_path, rec=recovery_log(fingerprint(), line))
    with pytest.raises(ValueError):
        audit(base_path, rec_path)


@pytest.mark.parametrize(
    ("base", "rec"),
    [
        # Second fingerprint (producer emits at most one, first assembly).
        (base_log(), recovery_log(fingerprint(), recovery(), fingerprint())),
        (
            base_log(fingerprint(), baseline(), fingerprint(A="bb670a634d0fee97")),
            recovery_log(),
        ),
        # Second baseline residual: later solves are not the frozen system.
        (
            base_log(
                fingerprint(),
                baseline(),
                baseline(krylov_status="0", iterations="10"),
            ),
            recovery_log(),
        ),
        # Baseline is supposed to be pure PCD.
        (base_log(fingerprint(), baseline(), recovery()), recovery_log()),
        # A second recovery belongs to a later, unfingerprinted assembly.
        (base_log(), recovery_log(fingerprint(), recovery(), recovery())),
        # Setup failure form must be refused cleanly, not crash / be skipped.
        (
            base_log(),
            recovery_log(
                fingerprint(),
                "COUPLED_PCD_BLOCKLOCAL_RECOVERY_V42 attempted=1 adopted=0 "
                "reason=setup_failed primary_status=1 "
                "original_A_unchanged=1 physical_qualified=0",
                recovery(),
            ),
        ),
        # Producer order: fingerprint, then solve evidence.
        (base_log(baseline(), fingerprint()), recovery_log()),
        (base_log(), recovery_log(recovery(), fingerprint())),
        (
            base_log(),
            recovery_log(fingerprint(), recovery_v16(), recovery()),
        ),
        # Recovery V16 contradicting the adopted recovery.
        (
            base_log(),
            recovery_log(
                fingerprint(),
                recovery(
                    true_relative="3.535533905933e-13",
                    momentum_relative="3.000000000000e-13",
                    continuity_and_gauge_relative="4.000000000000e-13",
                ),
                recovery_v16(krylov_status="1"),
            ),
        ),
        (
            base_log(),
            recovery_log(
                fingerprint(),
                recovery(
                    true_relative="3.535533905933e-13",
                    momentum_relative="3.000000000000e-13",
                    continuity_and_gauge_relative="4.000000000000e-13",
                ),
                recovery_v16(iterations="341"),
            ),
        ),
        (
            base_log(),
            recovery_log(
                fingerprint(),
                recovery(
                    true_relative="3.535533905933e-13",
                    momentum_relative="3.000000000000e-13",
                    continuity_and_gauge_relative="4.000000000000e-13",
                ),
                recovery_v16(
                    momentum_l2="3e-12",
                    momentum_relative_block="3e-12",
                    momentum_squared_defect_fraction="0.36",
                ),
            ),
        ),
    ],
)
def test_reject_unattributable_or_contradictory_evidence(tmp_path, base, rec) -> None:
    base_path, rec_path = _write_pair(tmp_path, base=base, rec=rec)
    with pytest.raises(ValueError):
        audit(base_path, rec_path)


def test_reject_same_file_by_hardlink(tmp_path) -> None:
    base_path, rec_path = _write_pair(tmp_path)
    alias = tmp_path / "alias.log"
    os.link(base_path, alias)
    with pytest.raises(ValueError):
        audit(base_path, alias)
    assert rec_path.exists()


@pytest.mark.parametrize("bad", [None, 123, b"pcd.log"])
def test_reject_non_text_path(tmp_path, bad) -> None:
    _, rec_path = _write_pair(tmp_path)
    with pytest.raises((TypeError, ValueError)):
        audit(bad, rec_path)


def test_reject_invalid_utf8_and_nul(tmp_path) -> None:
    base_path, rec_path = _write_pair(tmp_path)
    base_path.write_bytes(base_log().encode() + b"\xff\xfe\n")
    with pytest.raises(ValueError):
        audit(base_path, rec_path)
    base_path.write_text(base_log() + "\x00\n", encoding="utf-8")
    with pytest.raises(ValueError):
        audit(base_path, rec_path)


def test_log_size_cap(tmp_path, monkeypatch) -> None:
    base_path, rec_path = _write_pair(tmp_path)
    monkeypatch.setattr(module, "_MAX_LOG_BYTES", 16, raising=False)
    with pytest.raises(ValueError):
        audit(base_path, rec_path)


def test_cli_nominal(tmp_path, capsys) -> None:
    base_path, rec_path = _write_pair(tmp_path)
    output = tmp_path / "nested" / "out.json"
    argv = [
        "--pcd-log",
        str(base_path),
        "--recovery-log",
        str(rec_path),
        "--output",
        str(output),
    ]
    assert main(argv) == 0
    assert capsys.readouterr().out == (
        "PCD_BLOCKLOCAL_RECOVERY_V42_CERTIFIED linear_only=1 physical_qualified=0\n"
    )
    payload = json.loads(output.read_text(encoding="utf-8"))
    assert payload["qualification"] == "LINEAR_RECOVERY_ONLY"
    assert payload["recovery_count"] == 1
    # Atomic write leaves no temporary file behind.
    assert [p.name for p in output.parent.iterdir()] == ["out.json"]


def test_cli_help_returns_0(capsys) -> None:
    assert main(["--help"]) == 0
    assert "--pcd-log" in capsys.readouterr().out


@pytest.mark.parametrize(
    "extra",
    [
        ["--pcd", "x"],
        ["--unknown", "x"],
        ["--output", "again.json"],
    ],
)
def test_cli_invalid_or_duplicate_options_return_2(tmp_path, extra) -> None:
    base_path, rec_path = _write_pair(tmp_path)
    output = tmp_path / "out.json"
    argv = [
        "--pcd-log",
        str(base_path),
        "--recovery-log",
        str(rec_path),
        "--output",
        str(output),
        *extra,
    ]
    assert main(argv) == 2
    assert not output.exists()


def test_cli_non_text_argv_returns_2() -> None:
    assert main([123]) == 2  # type: ignore[list-item]


def test_cli_output_must_not_overwrite_inputs(tmp_path) -> None:
    base_path, rec_path = _write_pair(tmp_path)
    before = base_path.read_bytes()
    argv = [
        "--pcd-log",
        str(base_path),
        "--recovery-log",
        str(rec_path),
        "--output",
        str(base_path),
    ]
    assert main(argv) == 2
    assert base_path.read_bytes() == before


def test_cli_output_symlink_and_directory_refused(tmp_path) -> None:
    base_path, rec_path = _write_pair(tmp_path)
    victim = tmp_path / "victim.json"
    victim.write_text("keep", encoding="utf-8")
    output = tmp_path / "out.json"
    output.symlink_to(victim)
    argv = [
        "--pcd-log",
        str(base_path),
        "--recovery-log",
        str(rec_path),
        "--output",
        str(output),
    ]
    assert main(argv) == 2
    assert victim.read_text(encoding="utf-8") == "keep"
    assert output.is_symlink()
    argv[-1] = str(tmp_path)
    assert main(argv) == 2


def test_cli_failure_writes_no_certificate(tmp_path) -> None:
    base_path, rec_path = _write_pair(
        tmp_path, rec=recovery_log(fingerprint(), recovery(adopted="0"))
    )
    output = tmp_path / "out.json"
    argv = [
        "--pcd-log",
        str(base_path),
        "--recovery-log",
        str(rec_path),
        "--output",
        str(output),
    ]
    assert main(argv) == 2
    assert not output.exists()


def test_cli_fifo_input_returns_2(tmp_path) -> None:
    if not hasattr(os, "mkfifo"):
        pytest.skip("no FIFO support")
    _, rec_path = _write_pair(tmp_path)
    fifo = tmp_path / "fifo.log"
    os.mkfifo(fifo)
    output = tmp_path / "out.json"
    argv = [
        "--pcd-log",
        str(fifo),
        "--recovery-log",
        str(rec_path),
        "--output",
        str(output),
    ]
    assert main(argv) == 2
    assert not output.exists()
