"""Strict tests for persisted execution and convergence evidence."""

import json

import pytest
from cfdx.convergence_evidence import (
    EvidenceError,
    baseline_signatures,
    load_run_evidence,
)


def _v8_certificate() -> dict[str, object]:
    return {
        "evaluated": True,
        "algorithm": "coupled",
        "schur": "pcd",
        "momentum_global_relative": 1.0e-6,
        "momentum_max_active_component_relative": 2.0e-6,
        "momentum_component_relative": [1.0e-6, 2.0e-6, None],
        "continuity": 1.0e-6,
        "k": 1.0e-5,
        "omega": 1.0e-5,
        "eddy_viscosity_closure": 1.0e-5,
        "merit": 1.0e-5,
        "sst": True,
        "sst_transport_committed": True,
        "bounded": True,
        "all_finite": True,
        "converged": False,
    }


def _load(tmp_path, certificate):
    baseline = baseline_signatures(tmp_path)
    execution = {
        "format": "CFDX-EXECUTION",
        "schema_version": 1,
        "converged": False,
        "iterations": 1,
        "process_exit_code": 1,
        "convergence_reason": "iteration budget exhausted",
        "convergence_status": 1,
        "artifacts": {"convergence_json": True},
    }
    convergence = {
        "format": "CFDX-CONVERGENCE",
        "schema_version": 1,
        "converged": False,
        "iterations": 1,
        "history": [
            {
                "iteration": 1,
                "momentum_residual": 1.0e-3,
                "global_nonlinear_v8": certificate,
            }
        ],
    }
    (tmp_path / "execution.json").write_text(json.dumps(execution), encoding="utf-8")
    (tmp_path / "convergence.json").write_text(
        json.dumps(convergence), encoding="utf-8"
    )
    return load_run_evidence(tmp_path, process_exit_code=1, baseline=baseline)


def test_load_run_evidence_accepts_strict_v8_certificate(tmp_path):
    evidence = _load(tmp_path, _v8_certificate())
    assert evidence.flow_history_count == 1
    assert evidence.overall_converged is False
    assert dict(evidence.final_metrics)["momentum_residual"] == pytest.approx(1.0e-3)


def test_load_run_evidence_rejects_unknown_v8_certificate_keys(tmp_path):
    certificate = _v8_certificate()
    certificate["unreviewed_claim"] = True
    with pytest.raises(EvidenceError, match="invalid keys"):
        _load(tmp_path, certificate)


def test_load_run_evidence_rejects_nested_non_numeric_v8_metric(tmp_path):
    certificate = _v8_certificate()
    certificate["momentum_global_relative"] = {"value": 1.0e-6}
    with pytest.raises(EvidenceError, match="finite non-negative number"):
        _load(tmp_path, certificate)


def test_load_run_evidence_rejects_inconsistent_v8_sst_flags(tmp_path):
    certificate = _v8_certificate()
    certificate["sst"] = False
    with pytest.raises(EvidenceError, match="requires sst"):
        _load(tmp_path, certificate)


def test_load_run_evidence_rejects_missing_v8_certificate(tmp_path):
    with pytest.raises(EvidenceError, match="global_nonlinear_v8 must be an object"):
        _load(tmp_path, None)


def _load_converged(tmp_path, mutate=None, raw_convergence=None, **kwargs):
    baseline = baseline_signatures(tmp_path)
    execution = {
        "format": "CFDX-EXECUTION",
        "schema_version": 1,
        "converged": True,
        "iterations": 2,
        "process_exit_code": 0,
        "convergence_reason": "ok",
        "convergence_status": 1,
        "elapsed_wall_seconds": 1.5,
        "artifacts": {"convergence_json": True},
    }
    convergence = {
        "format": "CFDX-CONVERGENCE",
        "schema_version": 1,
        "converged": True,
        "iterations": 2,
        "reference_momentum_residual": 1.0e-3,
        "convergence_status": 1,
        "convergence_reason": "ok",
        "history": [
            {"iteration": 1, "momentum_residual": 1.0e-2},
            {"iteration": 2, "momentum_residual": 1.0e-6},
        ],
    }
    if mutate is not None:
        mutate(execution, convergence)
    (tmp_path / "execution.json").write_text(json.dumps(execution), encoding="utf-8")
    (tmp_path / "convergence.json").write_text(
        raw_convergence if raw_convergence is not None else json.dumps(convergence),
        encoding="utf-8",
    )
    kwargs.setdefault("process_exit_code", 0)
    kwargs.setdefault("baseline", baseline)
    return load_run_evidence(tmp_path, **kwargs)


def test_load_run_evidence_accepts_converged_artifacts(tmp_path):
    evidence = _load_converged(tmp_path)
    assert evidence.overall_converged is True
    assert dict(evidence.final_metrics)["momentum_residual"] == pytest.approx(1.0e-6)


@pytest.mark.parametrize(
    "mutate",
    [
        lambda e, c: e.update(schema_version=True),
        lambda e, c: c.update(schema_version=1.0),
        lambda e, c: e.update(process_exit_code=0.0),
        lambda e, c: e.update(convergence_status=True),
        lambda e, c: e.update(convergence_status=1.0),
        lambda e, c: e.update(elapsed_wall_seconds=-5.0),
        lambda e, c: c.update(reference_momentum_residual=-1.0),
        lambda e, c: c.update(convergence_status="x"),
        lambda e, c: c.update(history=[{"iteration": 2}]),
        lambda e, c: c["history"][1].update(momentum_residual=10**400),
        lambda e, c: c["history"][0].update(components=[10**400]),
    ],
)
def test_load_run_evidence_rejects_malformed_artifacts(tmp_path, mutate):
    with pytest.raises(EvidenceError):
        _load_converged(tmp_path, mutate)


def test_load_run_evidence_rejects_bool_exit_code(tmp_path):
    with pytest.raises(EvidenceError, match="exit code"):
        _load_converged(tmp_path, process_exit_code=False)


def test_load_run_evidence_rejects_giant_int_literal(tmp_path):
    raw = json.dumps({"format": "CFDX-CONVERGENCE"}).replace(
        "}", ', "x": 1' + "0" * 5000 + "}"
    )
    with pytest.raises(EvidenceError, match="not valid UTF-8 JSON"):
        _load_converged(tmp_path, raw_convergence=raw)


def test_load_run_evidence_rejects_deeply_nested_json(tmp_path):
    raw = '{"format": "CFDX-CONVERGENCE", "x": ' + "[" * 10000 + "]" * 10000 + "}"
    with pytest.raises(EvidenceError, match="not valid UTF-8 JSON"):
        _load_converged(tmp_path, raw_convergence=raw)


@pytest.mark.parametrize(
    "baseline",
    [
        ["execution.json", "convergence.json"],
        {"execution.json": "x", "convergence.json": 42},
    ],
)
def test_load_run_evidence_rejects_malformed_baseline(tmp_path, baseline):
    with pytest.raises(EvidenceError, match="baseline"):
        _load_converged(tmp_path, baseline=baseline)
