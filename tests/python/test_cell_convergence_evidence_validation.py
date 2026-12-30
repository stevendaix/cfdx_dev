"""Direct-construction and evidence-read contracts for convergence records."""

from __future__ import annotations

import json
import math

import pytest
from cfdx.cell_convergence import (
    CellConvergenceError,
    CellFrame,
    CellSample,
    CellTrace,
    sampled_cell_scalar_map,
)
from cfdx.convergence_evidence import (
    ConvergenceEvidence,
    EvidenceError,
    baseline_signatures,
    file_signature,
    load_run_evidence,
)


def _sample(**overrides):
    values = {
        "cell_id": 0,
        "center": (0.0, 0.0, 0.0),
        "momentum_abs": (0.0, 0.0, 0.0),
        "momentum_scaled": 0.1,
        "mass_imbalance_abs": 0.0,
        "nondecrease_streak": 0,
    }
    values.update(overrides)
    return CellSample(**values)


def _frame(**overrides):
    values = {
        "iteration": 4,
        "assessed": 6,
        "nonfinite": 0,
        "momentum_above_reference": 5,
        "persistent_momentum_cells": 0,
        "operator_comparable": True,
        "rhs_scale": (2.0, 1.0, 1.0),
        "cells": (_sample(),),
    }
    values.update(overrides)
    return CellFrame(**values)


def _trace(**overrides):
    values = {
        "mesh_source": "/work/mesh.h5",
        "n_cells": 6,
        "n_faces": 20,
        "every": 1,
        "top_k": 3,
        "frames": (_frame(),),
        "complete": True,
        "accepted_iterations": 4,
        "sha256": "a" * 64,
        "file_path": "/work/cell_convergence.jsonl",
    }
    values.update(overrides)
    return CellTrace(**values)


@pytest.mark.parametrize(
    "overrides",
    [
        {"momentum_scaled": math.nan},
        {"momentum_scaled": "0.5"},
        {"momentum_scaled": True},
        {"mass_imbalance_abs": -1.0},
        {"nondecrease_streak": -5},
        {"nondecrease_streak": 65536},
        {"center": (0.0, math.inf, 0.0)},
        {"momentum_abs": (0.0, -1.0, 0.0)},
        {"cell_id": -1},
    ],
)
def test_cell_sample_rejects_unphysical_values(overrides):
    with pytest.raises(CellConvergenceError):
        _sample(**overrides)


@pytest.mark.parametrize(
    "overrides",
    [
        {"cells": None},
        {"cells": "ab"},
        {"cells": (_sample(), _sample())},
        {"rhs_scale": (2.0, 0.0, 1.0)},
        {"operator_comparable": "true"},
        {"persistent_momentum_cells": 6},
        {"cells": (_sample(nondecrease_streak=4),)},
        {"iteration": 0},
    ],
)
def test_cell_frame_rejects_inconsistent_records(overrides):
    with pytest.raises(CellConvergenceError):
        _frame(**overrides)


@pytest.mark.parametrize(
    "overrides",
    [
        {"n_cells": 6_000_000},
        {"n_cells": "6"},
        {"frames": ("x",)},
        {"complete": "yes"},
        {"complete": False},
        {"accepted_iterations": 3},
        {"sha256": "xyz"},
        {"mesh_source": "bad\x1b[31m"},
        {"frames": (_frame(cells=(_sample(cell_id=6),)),)},
    ],
)
def test_cell_trace_rejects_inconsistent_records(overrides):
    with pytest.raises(CellConvergenceError):
        _trace(**overrides)


def test_scalar_map_rejects_duck_typed_records():
    trace = _trace()
    with pytest.raises(ValueError, match="CellTrace"):
        sampled_cell_scalar_map(None, trace.latest)  # type: ignore[arg-type]
    with pytest.raises(ValueError, match="CellTrace"):
        sampled_cell_scalar_map(trace, None)  # type: ignore[arg-type]
    title, values = sampled_cell_scalar_map(trace, trace.latest)
    assert title == "Momentum / RHS"
    assert values[0] == pytest.approx(0.1)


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


@pytest.mark.parametrize(
    "overrides",
    [
        {"overall_converged": "yes"},
        {"flow_converged": False},
        {"iterations": -1},
        {"reason": None},
        {"reason": "bad\x1b[31m"},
        {"convergence_status": True},
        {"final_metrics": (("a", math.nan),)},
        {"final_metrics": (("a", 1.0), ("a", 2.0))},
        {"final_metrics": ()},
        {"flow_history_count": 0},
        {"execution_sha256": "x"},
        {"output_directory": None},
    ],
)
def test_evidence_record_rejects_unverifiable_claims(overrides):
    with pytest.raises(EvidenceError):
        _evidence(**overrides)


def test_evidence_paths_fail_closed(tmp_path):
    with pytest.raises(EvidenceError, match="path"):
        file_signature(123)  # type: ignore[arg-type]
    plain = tmp_path / "plain"
    plain.write_text("x")
    with pytest.raises(EvidenceError, match="not a directory"):
        baseline_signatures(plain)
    assert baseline_signatures(tmp_path / "missing") == {
        "execution.json": None,
        "convergence.json": None,
    }
    with pytest.raises(EvidenceError, match="baseline"):
        load_run_evidence(
            tmp_path,
            process_exit_code=0,
            baseline={
                "execution.json": (-1, 2, 3, 4),
                "convergence.json": None,
            },
        )
    with pytest.raises(EvidenceError, match="output directory"):
        load_run_evidence(
            123,  # type: ignore[arg-type]
            process_exit_code=0,
            baseline={"execution.json": None, "convergence.json": None},
        )


def _write_run(tmp_path, execution, convergence):
    baseline = baseline_signatures(tmp_path)
    (tmp_path / "execution.json").write_text(json.dumps(execution))
    (tmp_path / "convergence.json").write_text(json.dumps(convergence))
    return baseline


def test_flow_convergence_requires_reaching_history(tmp_path):
    execution = {
        "format": "CFDX-EXECUTION",
        "schema_version": 1,
        "converged": False,
        "iterations": 2,
        "process_exit_code": 1,
        "convergence_reason": "energy stage failed",
        "convergence_status": 1,
        "artifacts": {"convergence_json": True},
    }
    convergence = {
        "format": "CFDX-CONVERGENCE",
        "schema_version": 1,
        "converged": True,
        "iterations": 2,
        "history": [],
    }
    baseline = _write_run(tmp_path, execution, convergence)
    with pytest.raises(EvidenceError, match="no final flow metrics"):
        load_run_evidence(tmp_path, process_exit_code=1, baseline=baseline)
    convergence["history"] = [{"iteration": 1, "momentum_residual": 1e-6}]
    second = tmp_path / "second"
    second.mkdir()
    baseline = _write_run(second, execution, convergence)
    with pytest.raises(EvidenceError, match="final iteration"):
        load_run_evidence(second, process_exit_code=1, baseline=baseline)


def test_history_names_and_reasons_must_be_clean_text(tmp_path):
    execution = {
        "format": "CFDX-EXECUTION",
        "schema_version": 1,
        "converged": True,
        "iterations": 1,
        "process_exit_code": 0,
        "convergence_reason": "ok\x1b[31m",
        "convergence_status": 0,
        "artifacts": {"convergence_json": True},
    }
    convergence = {
        "format": "CFDX-CONVERGENCE",
        "schema_version": 1,
        "converged": True,
        "iterations": 1,
        "history": [{"iteration": 1, "momentum_residual": 1e-6}],
    }
    baseline = _write_run(tmp_path, execution, convergence)
    with pytest.raises(EvidenceError, match="reason"):
        load_run_evidence(tmp_path, process_exit_code=0, baseline=baseline)
    execution["convergence_reason"] = "ok"
    convergence["history"] = [{"iteration": 1, "": 1.0, "momentum_residual": 1e-6}]
    second = tmp_path / "second"
    second.mkdir()
    baseline = _write_run(second, execution, convergence)
    with pytest.raises(EvidenceError, match="metric name"):
        load_run_evidence(second, process_exit_code=0, baseline=baseline)
