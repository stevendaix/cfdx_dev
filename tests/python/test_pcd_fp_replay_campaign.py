"""Fails closed on absent/mixed/incomplete Fp capture replays."""

from __future__ import annotations

import importlib.util
import json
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


def row(method, capture, residual=1e-9):
    # Full 26-field producer row (tests/validation/test_pcd_fp_replay.cpp).
    return {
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
        "first_true_relative_rhs": residual,
        "first_true_relative_initial": residual * 10,
        "first_true_l2": residual * 2,
        "second_attempted": False,
        "second_improved": False,
        "second_status": 0,
        "second_iterations": 10,
        "best_true_relative_rhs": residual,
        "best_true_l2": residual * 2,
        "total_seconds_two_passes": 0.003,
        "error": "",
    }


def test_missing_captures_rejected(tmp_path):
    with pytest.raises(ValueError, match="missing"):
        mod.compare([], tmp_path)


def test_captured_methods_same_input_and_strict_pass(tmp_path):
    capture = tmp_path / "model.cfp"
    capture.write_bytes(capture_bytes())
    exe = tmp_path / "replay"
    exe.write_text("fixed fixture")
    records = [row(name, capture) for name in mod.METHODS]

    def runner(_args, **_kwargs):
        return SimpleNamespace(
            returncode=0, stdout="\n".join(map(json.dumps, records)), stderr=""
        )

    report = mod.compare([capture], exe, runner=runner)
    assert len(report["records"]) == len(mod.METHODS)
    assert all(rec["two_pass_meets_true_tolerance"] for rec in report["records"])
    assert all(
        rec["capture_sha256"] == mod.digest(capture) for rec in report["records"]
    )


def test_incomplete_methods_fail_closed(tmp_path):
    f = tmp_path / "input.cfp"
    f.write_bytes(capture_bytes())
    exe = tmp_path / "replay"
    exe.write_bytes(b"fixture")

    def runner(_args, **_kwargs):
        return SimpleNamespace(
            returncode=0, stdout=json.dumps(row("ilu0", f)), stderr=""
        )

    with pytest.raises(ValueError, match="incomplete"):
        mod.compare([f], exe, runner=runner)


def test_nonconverged_never_promoted(tmp_path):
    f = tmp_path / "input.cfp"
    f.write_bytes(capture_bytes())
    exe = tmp_path / "replay"
    exe.write_bytes(b"fixture")
    records = [row(method, f, residual=1e-3) for method in mod.METHODS]

    def runner(_args, **_kwargs):
        return SimpleNamespace(
            returncode=0, stdout="\n".join(map(json.dumps, records)), stderr=""
        )

    report = mod.compare([f], exe, runner=runner)
    assert not any(r["two_pass_meets_true_tolerance"] for r in report["records"])
