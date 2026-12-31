from __future__ import annotations

import json
import os

import pytest

from scripts import qualify_pcd_bilateral_true_v14 as module
from scripts.qualify_pcd_bilateral_true_v14 import PcdProofError, certify, main

_FIELDS = [
    ("status", "0"),
    ("iterations", "27"),
    ("reported_residual", "8e-09"),
    ("reported_relative", "4e-09"),
    ("original_initial_l2", "2"),
    ("original_true_l2", "0.12"),
    ("original_true_relative_rhs", "0.06"),
    ("original_true_relative_initial", "0.06"),
    ("original_true_linf", "0.05"),
    ("bilateral_deflation", "1"),
    ("full_rank_action", "0"),
    ("left_incompatible_floor", "0.06"),
    ("projected_original_true_relative", "4e-09"),
    ("auxiliary_operator", "deflated"),
    ("auxiliary_anchored", "0"),
    ("preconditioner_anchored", "1"),
    ("auxiliary_true_relative_rhs", "5e-09"),
    ("auxiliary_anchors", "3"),
    ("accepted", "1"),
]


def action(**overrides: str) -> str:
    fields = [(name, overrides.get(name, value)) for name, value in _FIELDS]
    return "COUPLED_NESTED_PCD_FP " + " ".join(
        f"{name}={value}" for name, value in fields
    )


def log(*lines: str) -> str:
    return "\n".join(lines or [action()] * 12) + "\n"


def test_producer_form_qualifies() -> None:
    out = certify(log())
    assert out == {
        "schema": "CFDX-PCD-BILATERAL-TRUE-V14",
        "actions": 12,
        "max_auxiliary_true": 5e-9,
        "max_projected_true": 4e-9,
        "max_original_true": 0.06,
        "max_incompatible_floor": 0.06,
        "projected_preconditioner_qualified": True,
        "outer_coupled_converged": False,
        "driver_seegmiller_qualified": False,
    }


def test_full_rank_action_qualifies() -> None:
    assert certify(log(*[action(full_rank_action="1")] * 12))["actions"] == 12


@pytest.mark.parametrize(
    "line",
    [
        # Duplicate keys: last-wins must not resurrect a rejected action.
        action(accepted="0") + " accepted=1",
        action() + " accepted=1",
        action(bilateral_deflation="0") + " bilateral_deflation=1",
        # Missing / extra / reordered / garbage tokens.
        action().replace(" full_rank_action=0", ""),
        action().replace(" auxiliary_anchors=3", ""),
        action() + " extra=1",
        action() + " junk",
        action() + " " + "x" * 5000,
        action().replace("status=0 iterations=27", "iterations=27 status=0"),
        action().replace("accepted=1", "x.accepted=1"),
        "COUPLED_NESTED_PCD_FP",
        # Producer-incoherent flags.
        action(auxiliary_anchored="1"),
        action(full_rank_action="2"),
        action(preconditioner_anchored="0"),
        action(bilateral_deflation="01"),
        action(status="4"),
        action(status="+0"),
        action(iterations="2_7"),
        action(iterations="-1"),
        action(auxiliary_anchors="-1"),
        action(auxiliary_anchors="1_0"),
        # Coerced / non-canonical numbers.
        action(auxiliary_true_relative_rhs="+5e-09"),
        action(auxiliary_true_relative_rhs="5_0e-10"),
        action(auxiliary_true_relative_rhs="5e-999"),
        action(auxiliary_true_relative_rhs="1e999"),
        action(auxiliary_true_relative_rhs="nan"),
        action(auxiliary_true_relative_rhs="inf"),
        action(auxiliary_true_relative_rhs="-0"),
        action(projected_original_true_relative=".4e-08"),
        action(projected_original_true_relative="4E-09"),
        action(reported_residual="nan"),
        action(reported_relative="-1e-09"),
        # Producer arithmetic coherence.
        action(original_initial_l2="0.1", original_true_relative_initial="1.2"),
        action(original_true_linf="0.13"),
        action(original_true_relative_initial="0.5"),
        action(
            original_initial_l2="0",
            original_true_l2="0",
            original_true_relative_rhs="0",
            original_true_relative_initial="0.5",
            original_true_linf="0",
            left_incompatible_floor="0",
        ),
        action(left_incompatible_floor="1.5"),
        action(
            left_incompatible_floor="1e-06",
            original_true_relative_rhs="0",
        ),
    ],
)
def test_reject_forged_or_incoherent_action(line: str) -> None:
    with pytest.raises(PcdProofError):
        certify(log(*[line] * 12))


def test_one_rejected_action_among_qualified_fails() -> None:
    lines = [action()] * 12 + [action(accepted="0")]
    with pytest.raises(PcdProofError):
        certify(log(*lines))


@pytest.mark.parametrize(
    "kwargs",
    [
        {"minimum_actions": True},
        {"minimum_actions": 10.5},
        {"minimum_actions": "10"},
        {"minimum_actions": 0},
        {"minimum_actions": -1},
        {"tolerance": True},
        {"tolerance": "1e-8"},
        {"tolerance": float("nan")},
        {"tolerance": float("inf")},
        {"tolerance": 0},
        {"tolerance": -1e-8},
        {"tolerance": 10**400},
    ],
)
def test_reject_invalid_controls(kwargs: dict) -> None:
    with pytest.raises(PcdProofError):
        certify(log(), **kwargs)


@pytest.mark.parametrize("bad_log", [None, b"bytes", 42])
def test_reject_non_text_log(bad_log: object) -> None:
    with pytest.raises(PcdProofError):
        certify(bad_log)  # type: ignore[arg-type]


def test_reject_nul_in_log() -> None:
    with pytest.raises(PcdProofError):
        certify(log() + "\x00")


def test_action_cap(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setattr(module, "_MAX_ACTIONS", 3)
    with pytest.raises(PcdProofError):
        certify(log(), minimum_actions=1)


def _write_log(tmp_path, text: str | None = None):
    path = tmp_path / "run.log"
    path.write_text(log() if text is None else text, encoding="utf-8")
    return path


def test_cli_nominal(tmp_path) -> None:
    source = _write_log(tmp_path)
    output = tmp_path / "out.json"
    assert main(["--log", str(source), "--output", str(output)]) == 0
    payload = json.loads(output.read_text(encoding="utf-8"))
    assert payload["actions"] == 12
    assert payload["projected_preconditioner_qualified"] is True
    assert sorted(p.name for p in tmp_path.iterdir()) == ["out.json", "run.log"]


def test_cli_proof_failure_writes_unqualified(tmp_path) -> None:
    source = _write_log(tmp_path, log(action()))
    output = tmp_path / "out.json"
    output.write_text("stale", encoding="utf-8")
    assert main(["--log", str(source), "--output", str(output)]) == 3
    payload = json.loads(output.read_text(encoding="utf-8"))
    assert payload["projected_preconditioner_qualified"] is False
    assert "reason" in payload


def test_cli_missing_log_is_unqualified(tmp_path) -> None:
    output = tmp_path / "out.json"
    assert main(["--log", str(tmp_path / "absent.log"), "--output", str(output)]) == 3
    assert json.loads(output.read_text())["projected_preconditioner_qualified"] is False


def test_cli_invalid_utf8_is_unqualified(tmp_path) -> None:
    source = tmp_path / "run.log"
    source.write_bytes(log().encode() + b"\xff\xfe\n")
    output = tmp_path / "out.json"
    assert main(["--log", str(source), "--output", str(output)]) == 3
    assert json.loads(output.read_text())["projected_preconditioner_qualified"] is False


@pytest.mark.parametrize(
    "extra",
    [
        ["--min", "5"],
        ["--minimum-actions", "0"],
        ["--minimum-actions", "1_0"],
        ["--minimum-actions", "+5"],
        ["--minimum-actions", "abc"],
        ["--unknown", "x"],
    ],
)
def test_cli_invalid_options_return_2(tmp_path, extra: list[str]) -> None:
    source = _write_log(tmp_path)
    output = tmp_path / "out.json"
    assert main(["--log", str(source), "--output", str(output), *extra]) == 2
    assert not output.exists()


def test_cli_duplicate_option_return_2(tmp_path) -> None:
    source = _write_log(tmp_path)
    output = tmp_path / "out.json"
    argv = ["--log", str(source), "--log", str(source), "--output", str(output)]
    assert main(argv) == 2
    assert not output.exists()


def test_cli_output_must_not_overwrite_log(tmp_path) -> None:
    source = _write_log(tmp_path)
    before = source.read_bytes()
    assert main(["--log", str(source), "--output", str(source)]) == 2
    assert source.read_bytes() == before


def test_cli_output_symlink_refused(tmp_path) -> None:
    source = _write_log(tmp_path)
    victim = tmp_path / "victim.json"
    victim.write_text("keep", encoding="utf-8")
    output = tmp_path / "out.json"
    output.symlink_to(victim)
    assert main(["--log", str(source), "--output", str(output)]) == 2
    assert victim.read_text(encoding="utf-8") == "keep"
    assert output.is_symlink()


def test_cli_output_directory_refused(tmp_path) -> None:
    source = _write_log(tmp_path)
    output = tmp_path / "outdir"
    output.mkdir()
    assert main(["--log", str(source), "--output", str(output)]) == 2


def test_cli_log_fifo_is_unqualified(tmp_path) -> None:
    if not hasattr(os, "mkfifo"):
        pytest.skip("no FIFO support")
    source = tmp_path / "run.log"
    os.mkfifo(source)
    output = tmp_path / "out.json"
    assert main(["--log", str(source), "--output", str(output)]) == 3
    assert json.loads(output.read_text())["projected_preconditioner_qualified"] is False
