"""Strict tests for persisted execution and convergence evidence."""

import json
import os

import pytest
from cfdx.convergence_evidence import (
    ConvergenceEvidence,
    EvidenceError,
    baseline_signatures,
    file_signature,
    load_run_evidence,
)


def _v8_certificate() -> dict[str, object]:
    return {
        "evaluated": True,
        "algorithm": "coupled",
        "schur": "pcd",
        "momentum_global_relative": 1.0e-6,
        "momentum_max_active_component_relative": 2.0e-6,
        # all_finite certifies every component finite (native producer),
        # so an inactive component is 0.0 here, never null.
        "momentum_component_relative": [1.0e-6, 2.0e-6, 0.0],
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
    # SST residuals present while sst=false contradicts the producer
    # (committed/bounded alone are vacuously true without SST).
    certificate = _v8_certificate()
    certificate["sst"] = False
    with pytest.raises(EvidenceError, match="SST fields disagree"):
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


class _BadInt(int):
    def __lt__(self, other):
        raise RuntimeError("lt boom")

    def __eq__(self, other):
        raise RuntimeError("eq boom")

    __hash__ = int.__hash__


class _LyingInt(int):
    def __lt__(self, other):
        return False

    def __eq__(self, other):
        return False

    __hash__ = int.__hash__


class _BadFloat(float):
    def __float__(self):
        raise RuntimeError("float boom")


class _BadStr(str):
    def __iter__(self):
        raise RuntimeError("iter boom")

    def __len__(self):
        raise RuntimeError("len boom")


class _BadList(list):
    def __iter__(self):
        raise RuntimeError("list iter boom")

    def __len__(self):
        raise RuntimeError("list len boom")


class _BadPath(os.PathLike):
    def __fspath__(self):
        raise RuntimeError("fspath boom")


class _BytesPath(os.PathLike):
    def __fspath__(self):
        return b"/tmp"


class _BadIndex:
    def __index__(self):
        raise RuntimeError("index boom")


def _direct_evidence(**overrides):
    values = {
        "overall_converged": True,
        "flow_converged": True,
        "iterations": 2,
        "reason": "ok",
        "convergence_status": 0,
        "final_metrics": (("momentum_residual", 1e-6),),
        "flow_history_count": 2,
        "execution_sha256": "a" * 64,
        "convergence_sha256": "b" * 64,
        "output_directory": "/work/run",
    }
    values.update(overrides)
    return ConvergenceEvidence(**values)


def test_direct_evidence_normalizes_hostile_subclasses():
    evidence = _direct_evidence(
        iterations=_BadInt(2),
        reason=_BadStr("ok"),
        final_metrics=_BadList([(_BadStr("m"), _BadFloat(1.0))]),
        execution_sha256=_BadStr("a" * 64),
    )
    assert type(evidence.iterations) is int
    assert type(evidence.reason) is str
    assert evidence.final_metrics == (("m", 1.0),)
    assert type(evidence.execution_sha256) is str


@pytest.mark.parametrize(
    "overrides",
    [
        {"iterations": _LyingInt(-5)},
        {"iterations": 10**5000},
        {"convergence_status": 10**5000},
        {"reason": "ok\u202e\u0085\u2028"},
        {"output_directory": "   "},
        {"source": "  "},
        {"final_metrics": (("   ", 1.0),)},
        {"final_metrics": ((" m ", 1.0),)},
        {"final_metrics": tuple((f"m{i}", 1.0) for i in range(4097))},
        {"flow_history_count": 100},
    ],
)
def test_direct_evidence_rejects_hostile_or_unbounded_values(overrides):
    with pytest.raises(EvidenceError):
        _direct_evidence(**overrides)


@pytest.mark.parametrize(
    "path",
    [_BadPath(), _BytesPath(), "   ", "a\x00b", "/tmp/" + "a" * 5000, "/tmp/no\x1bpe"],
)
def test_evidence_paths_fail_closed_with_labelled_error(path):
    with pytest.raises(EvidenceError, match="evidence path"):
        file_signature(path)  # type: ignore[arg-type]
    with pytest.raises(EvidenceError, match="output directory"):
        baseline_signatures(path)  # type: ignore[arg-type]


def test_load_rejects_hostile_index_and_unbounded_budget(tmp_path):
    with pytest.raises(EvidenceError, match="exit code"):
        _load_converged(tmp_path, process_exit_code=_BadIndex())
    with pytest.raises(TypeError, match="max_bytes"):
        _load_converged(tmp_path, max_bytes=_BadIndex())
    with pytest.raises(ValueError, match="max_bytes"):
        _load_converged(tmp_path, max_bytes=10**18)


def test_lying_baseline_signature_cannot_bypass_stale_check(tmp_path):
    _load_converged(tmp_path)
    baseline = {
        name: tuple(_LyingInt(part) for part in file_signature(tmp_path / name))
        for name in ("execution.json", "convergence.json")
    }
    with pytest.raises(EvidenceError, match="previous run"):
        load_run_evidence(tmp_path, process_exit_code=0, baseline=baseline)


def test_bidi_reason_and_metric_are_rejected(tmp_path):
    def mutate(execution, convergence):
        execution["convergence_reason"] = "ok\u202e"

    with pytest.raises(EvidenceError, match="reason"):
        _load_converged(tmp_path, mutate)

    def mutate_metric(execution, convergence):
        convergence["history"][1]["m\u202e"] = 1e-6

    second = tmp_path / "second"
    second.mkdir()
    with pytest.raises(EvidenceError, match="metric name"):
        _load_converged(second, mutate_metric)


def test_duplicate_key_error_does_not_echo_untrusted_key(tmp_path):
    raw = '{"format": "CFDX-CONVERGENCE", "bad\\u001b[31m": 1, "bad\\u001b[31m": 2}'
    with pytest.raises(EvidenceError, match="duplicate evidence JSON key") as caught:
        _load_converged(tmp_path, raw_convergence=raw)
    assert "\x1b" not in str(caught.value)
