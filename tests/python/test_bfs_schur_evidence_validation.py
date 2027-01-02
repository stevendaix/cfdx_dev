"""Fail-closed regressions for the BFS Schur evidence gate.

The nominal fixture mirrors the exact producer shapes of
``execution_summary.h`` / ``convergence_history.h``; every mutation below is
evidence the C++ producers cannot emit, or that contradicts another piece of
evidence, and must never yield ``nonlinear_v8_proven``.
"""

from __future__ import annotations

import hashlib
import json
import os
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts"))
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src/cfdx/python"))
from qualify_bfs_schur_evidence import strict_load, validate_bfs_evidence

ROOT = Path(__file__).resolve().parents[2]

_NUMERIC_ENTRY_FIELDS = (
    "momentum_residual",
    "pressure_residual",
    "continuity_l1",
    "continuity_linf",
    "continuity_normalized",
    "momentum_equation_residual",
    "momentum_rhs_scale",
    "momentum_equation_residual_reference",
    "momentum_equation_residual_rhs_relative",
    "momentum_equation_residual_rhs_active_component_max",
    "momentum_equation_residual_relative",
    "velocity_change_inf",
    "pressure_change_inf",
    "effective_alpha_u",
    "effective_alpha_p",
    "nonlinear_convergence_metric",
    "linear_tolerance_used",
    "corrected_flux_continuity_linf",
    "reconstructed_velocity_continuity_linf",
    "flux_velocity_mismatch_linf",
    "flux_velocity_mismatch_boundary_linf",
    "flux_velocity_mismatch_normalized",
    "rhie_chow_identity_linf",
    "momentum_equation_residual_internal",
    "momentum_equation_residual_boundary",
    "pressure_gradient_linf",
    "pressure_gradient_l2",
    "momentum_residual_no_pressure",
    "momentum_pressure_contribution",
    "mass_boundary_flux",
    "mass_global_cell_balance",
    "mass_local_l1",
    "mass_local_linf",
    "mass_local_l2",
    "mass_normalized_imbalance",
)
_ARRAY3_ENTRY_FIELDS = (
    "momentum_rhs_scale_components",
    "momentum_equation_residual_rhs_relative_components",
    "simplec_signed_offdiag_sum_linf",
    "simplec_abs_offdiag_sum_linf",
    "simplec_denominator_signed_linf",
    "simplec_denominator_abs_linf",
    "simplec_denominator_gap_linf",
    "momentum_equation_residual_components",
    "momentum_conservation_residual",
    "momentum_conservation_normalized",
)
_INT_ENTRY_FIELDS = (
    "momentum_linear_iterations",
    "pressure_linear_iterations",
    "pressure_correctors_used",
    "momentum_residual_cell",
    "mass_worst_cell",
    "mass_nonfinite_faces",
    "boundedness_nonfinite_velocity",
)


def _entry(iteration=1):
    entry = {
        "iteration": iteration,
        "global_nonlinear_v8": {
            "evaluated": True,
            "algorithm": "coupled",
            "schur": "pcd",
            "momentum_global_relative": 1e-12,
            "momentum_max_active_component_relative": 1e-12,
            "momentum_component_relative": [1e-12, 5e-13, 0.0],
            "continuity": 1e-12,
            "k": 1e-12,
            "omega": 1e-12,
            "eddy_viscosity_closure": 1e-12,
            "merit": 1e-12,
            "sst": True,
            "sst_transport_committed": True,
            "bounded": True,
            "all_finite": True,
            "converged": True,
        },
        "high_order_fraction": 1.0,
        "full_order_eligible": True,
    }
    entry.update({name: 1e-12 for name in _NUMERIC_ENTRY_FIELDS})
    entry.update({name: [1e-12, 1e-12, 1e-12] for name in _ARRAY3_ENTRY_FIELDS})
    entry.update({name: 0 for name in _INT_ENTRY_FIELDS})
    entry["simplec_denominator_worst_cell"] = [0, 0, 0]
    entry["momentum_conservation_worst_cell"] = [0, 0, 0]
    entry["momentum_residual_patch"] = ""
    return entry


def _plan(resolved=True):
    if not resolved:
        return {"resolved": False}
    return {
        "resolved": True,
        "krylov": "fgmres",
        "preconditioner": "pcd",
        "null_space": "none",
        "automatic_krylov": False,
        "automatic_preconditioner": False,
        "reason": "explicit",
    }


def _evidence():
    summary = {
        "format": "CFDX-EXECUTION",
        "schema_version": 1,
        "process_exit_code": 0,
        "converged": True,
        "iterations": 1,
        "convergence_status": 1,
        "convergence_reason": "converged",
        "elapsed_wall_seconds": None,
        "artifacts": {"restart_dat": True, "convergence_json": True},
    }
    history = {
        "format": "CFDX-CONVERGENCE",
        "schema_version": 1,
        "converged": True,
        "iterations": 1,
        "reference_momentum_residual": 1.0,
        "convergence_status": 1,
        "convergence_reason": "converged",
        "linear_plan": {
            "schur_resolved": True,
            "requested_schur": "pcd",
            "resolved_schur": "pcd",
            "pressure": _plan(False),
            "coupled": _plan(),
        },
        "history": [_entry()],
    }
    return summary, history


def _write(tmp_path, pair):
    summary, history = pair
    (tmp_path / "execution.json").write_text(json.dumps(summary))
    (tmp_path / "convergence.json").write_text(json.dumps(history))


def _gate(tmp_path, **overrides):
    kwargs = {"algorithm": "coupled", "schur": "pcd", "preconditioner": "pcd"}
    kwargs.update(overrides)
    return validate_bfs_evidence(tmp_path, 0, **kwargs)


def test_producer_shaped_evidence_passes(tmp_path):
    _write(tmp_path, _evidence())
    got = _gate(tmp_path)
    assert got["nonlinear_v8_proven"] and got["execution_proven"]
    assert got["defects"] == []


def test_observed_state_digest_is_of_the_exact_parsed_bytes(tmp_path, monkeypatch):
    # After the gate has read both files, replace execution.json with a
    # different still-valid JSON document during parsing. The proof must name
    # the original bytes it evaluated, not hash the new path afterwards.
    import qualify_bfs_schur_evidence as gate_module

    _write(tmp_path, _evidence())
    paths = [tmp_path / "execution.json", tmp_path / "convergence.json"]
    original = {p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in paths}
    parse_original = gate_module._parse_json
    replaced = False

    def replace_before_parse(payload):
        nonlocal replaced
        if not replaced:
            s, _ = _evidence()
            s["elapsed_wall_seconds"] = 0.125
            paths[0].write_text(json.dumps(s))
            replaced = True
        return parse_original(payload)

    monkeypatch.setattr(gate_module, "_parse_json", replace_before_parse)
    got = _gate(tmp_path)
    assert replaced and got["nonlinear_v8_proven"]
    assert got["returned_state_sha256"] == original
    assert (
        hashlib.sha256(paths[0].read_bytes()).hexdigest() != original["execution.json"]
    )


def test_missing_state_file_has_no_complete_byte_receipt(tmp_path):
    _write(tmp_path, _evidence())
    (tmp_path / "convergence.json").unlink()
    got = _gate(tmp_path)
    assert not got["nonlinear_v8_proven"]
    assert got["returned_state_sha256"] is None


def _v8(history):
    return history["history"][-1]["global_nonlinear_v8"]


_MUTATIONS = [
    # Execution document: producer shape and cross-checks.
    lambda s, h: s.pop("schema_version"),
    lambda s, h: s.update(schema_version=2),
    lambda s, h: s.update(schema_version=True),
    lambda s, h: s.update(extra_field=1),
    lambda s, h: s.update(iterations=2),
    lambda s, h: s.update(iterations=True),
    lambda s, h: s.update(convergence_status=99),
    lambda s, h: s.update(convergence_reason=3),
    lambda s, h: s.update(elapsed_wall_seconds=-5.0),
    lambda s, h: s.update(elapsed_wall_seconds="fast"),
    lambda s, h: s["artifacts"].update(convergence_json=False),
    lambda s, h: s["artifacts"].update(extra=True),
    lambda s, h: s.pop("artifacts"),
    # Convergence document: producer shape.
    lambda s, h: h.pop("schema_version"),
    lambda s, h: h.update(schema_version=99),
    lambda s, h: h.update(extra_field=1),
    lambda s, h: h.pop("reference_momentum_residual"),
    lambda s, h: h.update(reference_momentum_residual=-1.0),
    lambda s, h: h.update(convergence_status="CONVERGED"),
    lambda s, h: h.update(iterations=10**9),
    # Linear plan: exact producer shape, both sub-plans.
    lambda s, h: h["linear_plan"].pop("pressure"),
    lambda s, h: h["linear_plan"].update(extra=1),
    lambda s, h: h["linear_plan"]["coupled"].pop("null_space"),
    lambda s, h: h["linear_plan"]["coupled"].update(automatic_krylov=0),
    lambda s, h: h["linear_plan"]["coupled"].update(reason=3),
    lambda s, h: h["linear_plan"]["coupled"].update(extra=1),
    lambda s, h: h["linear_plan"].update(
        pressure={"resolved": False, "krylov": "gmres"}
    ),
    lambda s, h: h["linear_plan"].update(requested_schur="banana"),
    # History entries: exact shape, monotonic iterations.
    lambda s, h: h["history"][-1].pop("momentum_residual"),
    lambda s, h: h["history"][-1].update(extra=1),
    lambda s, h: h["history"][-1].update(momentum_residual="small"),
    lambda s, h: h["history"][-1].update(momentum_linear_iterations=-1),
    lambda s, h: h["history"][-1].update(momentum_rhs_scale_components=[1.0, 2.0]),
    lambda s, h: h["history"][-1].update(simplec_denominator_worst_cell=[0, 0, True]),
    lambda s, h: h["history"][-1].update(high_order_fraction=True),
    lambda s, h: h["history"][-1].update(iteration=True),
    lambda s, h: h["history"].insert(0, _entry(1)),
    lambda s, h: h["history"].insert(0, "garbage"),
    # V8 certificate: exact shape and producer-internal consistency.
    lambda s, h: _v8(h).update(extra=1),
    lambda s, h: _v8(h).pop("merit"),
    lambda s, h: _v8(h).update(merit=0.0),
    lambda s, h: _v8(h).update(k=999.0),
    lambda s, h: _v8(h).update(momentum_global_relative=999.0, merit=999.0),
    lambda s, h: _v8(h).update(
        momentum_max_active_component_relative=7e-13, merit=1e-12
    ),
    lambda s, h: _v8(h).update(momentum_component_relative=[1e-12, 5e-13, True]),
]


@pytest.mark.parametrize("mutate", _MUTATIONS)
def test_non_producer_or_inconsistent_evidence_cannot_pass(tmp_path, mutate):
    pair = _evidence()
    mutate(*pair)
    _write(tmp_path, pair)
    assert not _gate(tmp_path)["nonlinear_v8_proven"]


@pytest.mark.parametrize(
    "overrides",
    [
        {"algorithm": "banana", "schur": None, "preconditioner": None},
        {"algorithm": "piso", "schur": None, "preconditioner": None},
        {"schur": "banana"},
        {"preconditioner": "banana"},
        {"algorithm": "coupled", "schur": None},
        {"case_sha256": "0" * 64},
    ],
)
def test_invalid_requested_selection_cannot_pass(tmp_path, overrides):
    pair = _evidence()
    if overrides.get("schur") == "banana":
        pair[1]["linear_plan"].update(requested_schur="banana", resolved_schur="banana")
        _v8(pair[1]).update(schur="banana")
    if overrides.get("algorithm") in ("banana", "piso"):
        _v8(pair[1]).update(algorithm=overrides["algorithm"], schur=None)
        pair[1]["linear_plan"].update(
            schur_resolved=False,
            requested_schur="block_local",
            resolved_schur=None,
            coupled=_plan(False),
        )
    _write(tmp_path, pair)
    assert not _gate(tmp_path, **overrides)["nonlinear_v8_proven"]


def test_segregated_v8_must_not_carry_a_schur(tmp_path):
    summary, history = _evidence()
    _v8(history).update(algorithm="simple")  # schur stays "pcd": not producer shape
    history["linear_plan"].update(
        schur_resolved=False,
        requested_schur="block_local",
        resolved_schur=None,
        coupled=_plan(False),
    )
    _write(tmp_path, (summary, history))
    got = validate_bfs_evidence(
        tmp_path, 0, algorithm="simple", schur=None, preconditioner=None
    )
    assert not got["nonlinear_v8_proven"]


def test_bool_exit_code_is_not_zero(tmp_path):
    _write(tmp_path, _evidence())
    got = validate_bfs_evidence(
        tmp_path,
        False,
        algorithm="coupled",
        schur="pcd",
        preconditioner="pcd",
    )
    assert not got["nonlinear_v8_proven"]


def test_strict_load_rejects_symlink_and_overflow_and_deep_nesting(tmp_path):
    target = tmp_path / "real.json"
    target.write_text('{"a": 1}')
    link = tmp_path / "link.json"
    link.symlink_to(target)
    with pytest.raises((OSError, ValueError)):
        strict_load(link)
    overflow = tmp_path / "overflow.json"
    overflow.write_text('{"a": 1e999}')
    with pytest.raises(ValueError):
        strict_load(overflow)
    deep = tmp_path / "deep.json"
    deep.write_text('{"a": ' + "[" * 5000 + "]" * 5000 + "}")
    with pytest.raises(ValueError):
        strict_load(deep)


@pytest.mark.skipif(not hasattr(os, "mkfifo"), reason="no FIFO support")
def test_strict_load_fifo_does_not_block(tmp_path):
    fifo = tmp_path / "evidence.json"
    os.mkfifo(fifo)
    with pytest.raises((OSError, ValueError)):
        strict_load(fifo)


def test_evidence_symlink_cannot_pass(tmp_path):
    _write(tmp_path, _evidence())
    real = tmp_path / "real_execution.json"
    (tmp_path / "execution.json").rename(real)
    (tmp_path / "execution.json").symlink_to(real)
    assert not _gate(tmp_path)["nonlinear_v8_proven"]


def _case(tmp_path):
    from generate_th03_bfs_case import write_case

    case_path = tmp_path / "bfs.h5"
    write_case(case_path, algorithm="coupled", schur="pcd", preconditioner="pcd")
    return case_path


def _case_gate(tmp_path, case_path):
    _write(tmp_path, _evidence())
    return validate_bfs_evidence(
        tmp_path,
        0,
        algorithm="coupled",
        schur="pcd",
        preconditioner="pcd",
        case_path=case_path,
        case_sha256=hashlib.sha256(Path(case_path).read_bytes()).hexdigest(),
    )


def test_case_symlink_cannot_pass(tmp_path):
    case_path = _case(tmp_path)
    link = tmp_path / "link.h5"
    link.symlink_to(case_path)
    assert not _case_gate(tmp_path, link)["nonlinear_v8_proven"]


@pytest.mark.parametrize(
    "attr,value",
    [
        ("topology_hash", "not-a-hash"),
        ("geometry_hash", "XYZ"),
        ("n_cells", "-3"),
        ("n_cells", "12.5"),
        ("n_faces", True),
        ("n_faces", 0),
    ],
)
def test_case_mesh_identity_attrs_are_validated(tmp_path, attr, value):
    import h5py

    case_path = _case(tmp_path)
    with h5py.File(case_path, "r+") as h5:
        h5.attrs[attr] = value
    assert not _case_gate(tmp_path, case_path)["nonlinear_v8_proven"]


def test_case_setup_duplicate_keys_cannot_pass(tmp_path):
    import h5py

    case_path = _case(tmp_path)
    with h5py.File(case_path, "r+") as h5:
        setup = h5.attrs["case_setup_json"]
        if isinstance(setup, bytes):
            setup = setup.decode()
        h5.attrs["case_setup_json"] = setup[:-1] + ', "numerics": {}}'
    assert not _case_gate(tmp_path, case_path)["nonlinear_v8_proven"]


def test_case_defects_survive_unreadable_evidence(tmp_path):
    case_path = _case(tmp_path)
    got = validate_bfs_evidence(
        tmp_path,
        0,
        algorithm="coupled",
        schur="pcd",
        preconditioner="pcd",
        case_path=case_path,
        case_sha256="f" * 64,
    )
    assert not got["nonlinear_v8_proven"]
    assert "case_sha256_mismatch" in got["defects"]
