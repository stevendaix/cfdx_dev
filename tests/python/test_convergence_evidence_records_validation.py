"""Records/V8 coherence regressions for convergence evidence.

The native V8 producer (certify_global_nonlinear_residual_v8 plus its
single call site) emits ``sst_transport_committed=true`` and
``bounded=true`` vacuously when SST is off, ``evaluated`` exactly when
continuity is finite or SST is on, a non-null ``merit`` exactly when
``all_finite`` (equal to the max of the certified residuals), and null
SST residuals when SST is off. The reader must accept that legitimate
laminar form and reject certificates contradicting it.
"""

import json
import math

import pytest
from cfdx.convergence_evidence import (
    ConvergenceEvidence,
    EvidenceError,
    baseline_signatures,
    load_run_evidence,
)


def _evidence(**overrides):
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


def _certificate(**overrides):
    # Legitimate laminar (no SST) certificate as the native producer
    # emits it: committed/bounded vacuously true, SST residuals null.
    certificate = {
        "evaluated": True,
        "algorithm": "simple",
        "schur": None,
        "momentum_global_relative": 1.0e-6,
        "momentum_max_active_component_relative": 2.0e-6,
        "momentum_component_relative": [1.0e-6, 2.0e-6, 0.0],
        "continuity": 1.0e-6,
        "k": None,
        "omega": None,
        "eddy_viscosity_closure": None,
        "merit": 2.0e-6,
        "sst": False,
        "sst_transport_committed": True,
        "bounded": True,
        "all_finite": True,
        "converged": True,
    }
    certificate.update(overrides)
    return certificate


def _load(tmp_path, certificate=None, *, flow=True, latest=None):
    baseline = baseline_signatures(tmp_path)
    execution = {
        "format": "CFDX-EXECUTION",
        "schema_version": 1,
        "converged": False,
        "iterations": 1,
        "process_exit_code": 1,
        "convergence_reason": "energy stage not converged",
        "convergence_status": 1,
        "artifacts": {"convergence_json": True},
    }
    row = {"iteration": 1, "momentum_residual": 1.0e-3}
    if certificate is not None:
        row["global_nonlinear_v8"] = certificate
    if latest is not None:
        row = latest
    convergence = {
        "format": "CFDX-CONVERGENCE",
        "schema_version": 1,
        "converged": flow,
        "iterations": 1,
        "history": [row],
    }
    (tmp_path / "execution.json").write_text(json.dumps(execution), encoding="utf-8")
    (tmp_path / "convergence.json").write_text(
        json.dumps(convergence), encoding="utf-8"
    )
    return load_run_evidence(tmp_path, process_exit_code=1, baseline=baseline)


def test_laminar_v8_certificate_is_accepted(tmp_path):
    evidence = _load(tmp_path, _certificate())
    assert evidence.flow_converged is True


def test_sst_v8_certificate_is_accepted(tmp_path):
    evidence = _load(
        tmp_path,
        _certificate(
            sst=True,
            k=3.0e-6,
            omega=1.0e-6,
            eddy_viscosity_closure=1.0e-6,
            merit=3.0e-6,
        ),
    )
    assert evidence.flow_converged is True


@pytest.mark.parametrize(
    "overrides",
    [
        # Converged/all-finite certificate without any certified number.
        {
            "momentum_global_relative": None,
            "momentum_max_active_component_relative": None,
            "momentum_component_relative": [None, None, None],
            "continuity": None,
            "merit": None,
        },
        # all_finite requires every certified residual, SST ones included.
        {"sst": True, "k": 1.0e-6, "omega": None, "eddy_viscosity_closure": 1.0e-6},
        # Merit is null exactly when not all_finite, and is the max of
        # the certified residuals otherwise (never an understatement).
        {"all_finite": False, "converged": False},
        {"merit": 1.0e-9},
        {"merit": None},
        # evaluated is continuity-finite or SST, in both directions.
        {"evaluated": False, "converged": False},
        {
            "evaluated": True,
            "continuity": None,
            "all_finite": False,
            "merit": None,
            "converged": False,
        },
        # Without SST, bounded is vacuously true and SST residuals null.
        {"bounded": False, "converged": False},
        {"k": 1.0e-6},
        # A converged SST certificate requires committed transport.
        {
            "sst": True,
            "sst_transport_committed": False,
            "k": 1.0e-6,
            "omega": 1.0e-6,
            "eddy_viscosity_closure": 1.0e-6,
        },
        # Coupled Schur names come from the native enum only.
        {"algorithm": "coupled", "schur": "totally_made_up"},
        {"algorithm": "coupled", "schur": "unknown"},
    ],
)
def test_incoherent_v8_certificate_is_rejected(tmp_path, overrides):
    with pytest.raises(EvidenceError):
        _load(tmp_path, _certificate(**overrides))


def test_flow_converged_without_final_metrics_is_rejected(tmp_path):
    with pytest.raises(EvidenceError):
        _load(tmp_path, latest={"iteration": 1, "note": "x", "flag": True})
    with pytest.raises(EvidenceError):
        _evidence(overall_converged=False, final_metrics=())


def test_to_dict_revalidates_mutated_record():
    evidence = _evidence()
    object.__setattr__(evidence, "final_metrics", (("m", math.nan), ("m", 1.0)))
    object.__setattr__(evidence, "reason", "evil\x1b[31m")
    object.__setattr__(evidence, "iterations", 10**30)
    with pytest.raises(EvidenceError):
        evidence.to_dict()


def test_to_dict_revalidates_subclass_bypassing_post_init():
    class _Bypass(ConvergenceEvidence):
        def __post_init__(self):
            pass

    forged = _Bypass(
        True,
        True,
        -5,
        "evil\x1b",
        1,
        (("m", math.nan),),
        0,
        "x",
        "y",
        "",
    )
    with pytest.raises(EvidenceError):
        forged.to_dict()


def _unevaluated_native_v8(**overrides):
    # Default GlobalNonlinearResidualV8 serialized by convergence_json_v8:
    # ordinary flow paths do not invoke the V8 certification algorithm.
    state = _certificate(
        evaluated=False,
        momentum_global_relative=0.0,
        momentum_max_active_component_relative=0.0,
        momentum_component_relative=[0.0, 0.0, 0.0],
        continuity=None,
        merit=None,
        sst_transport_committed=False,
        bounded=False,
        all_finite=False,
        converged=False,
    )
    state.update(overrides)
    return state


def test_native_unevaluated_v8_is_not_a_certificate(tmp_path):
    evidence = _load(tmp_path, _unevaluated_native_v8())
    assert evidence.flow_converged is True
    assert evidence.overall_converged is False


@pytest.mark.parametrize(
    "change",
    [
        {"converged": True},
        {"all_finite": True},
        {"sst_transport_committed": True},
        {"momentum_global_relative": 1.0},
        {"momentum_max_active_component_relative": 1.0},
        {"momentum_component_relative": [0.0, 1.0, 0.0]},
        {"k": 0.0},
        {"merit": 0.0},
        {"algorithm": "coupled", "schur": "pcd"},
    ],
)
def test_unevaluated_native_v8_cannot_claim_evidence(tmp_path, change):
    with pytest.raises(EvidenceError):
        _load(tmp_path, _unevaluated_native_v8(**change))
