"""Rejection and pairing contracts for live production high/low diagnostics."""

from __future__ import annotations

import importlib.util
from pathlib import Path

import pytest

SCRIPT = (
    Path(__file__).resolve().parents[2] / "scripts/qualify_bfs_pressure_hilo_live.py"
)
spec = importlib.util.spec_from_file_location("qualify_bfs_pressure_hilo_live", SCRIPT)
assert spec and spec.loader
module = importlib.util.module_from_spec(spec)
spec.loader.exec_module(module)


def _sci(value):
    # Producer spelling: std::scientific << std::setprecision(16).
    return f"{value:.16e}"


def _line(prefix, *, face):
    if face:
        return (
            f"{prefix} iter=1 corrector=0 active_faces=40 "
            f"before_relative={_sci(2e-10)} after_relative={_sci(1e-13)} "
            f"original_csr_after_relative={_sci(2e-10)} "
            "accepted_refinements=1 implicit_face_converged=1 "
            "original_csr_converged=0 full_rhie_chow_qualified=0 "
            "original_status_unchanged=1"
        )
    return (
        f"{prefix} iter=1 corrector=0 n=100 "
        f"original_double_relative={_sci(4e-10)} "
        f"initial_split_relative={_sci(4e-10)} "
        f"final_split_relative={_sci(1e-18)} "
        f"final_fp64_relative={_sci(2e-10)} "
        "accepted_refinements=2 algebraic_converged=1 "
        "physical_fv_qualified=0 original_status_unchanged=1"
    )


def test_live_report_fails_closed_on_different_operator():
    log = (
        _line("PRESSURE_HILO_FACES_LIVE", face=True)
        + "\n"
        + _line("PRESSURE_HILO_LIVE", face=False)
    )
    report = module.parse_log(log)
    assert report["status"] == "DIAGNOSTIC_ONLY_NOT_QUALIFIED"
    assert report["comparisons"][0]["csr_split_pass"]
    assert report["comparisons"][0]["face_implicit_pass"]
    assert not report["comparisons"][0]["both_face_and_csr_after_face_refinement_pass"]
    assert not report["physical_FV_Rhie_Chow_qualified"]


def test_missing_or_mismatched_state_is_rejected():
    good = _line("PRESSURE_HILO_LIVE", face=False)
    with pytest.raises(ValueError, match="missing or unpaired"):
        module.parse_log(good)
    bad = _line("PRESSURE_HILO_FACES_LIVE", face=True).replace("iter=1", "iter=2")
    with pytest.raises(ValueError, match="different FV states"):
        module.parse_log(bad + "\n" + good)


def test_nonfinite_and_fake_physical_qualification_rejected():
    face = _line("PRESSURE_HILO_FACES_LIVE", face=True)
    csr = _line("PRESSURE_HILO_LIVE", face=False)
    with pytest.raises(ValueError, match="nonfinite"):
        module.parse_log(
            face.replace("after_relative=" + _sci(1e-13), "after_relative=nan")
            + "\n"
            + csr
        )
    with pytest.raises(ValueError, match="unexpected physical"):
        module.parse_log(
            face
            + "\n"
            + csr.replace("physical_fv_qualified=0", "physical_fv_qualified=1")
        )


def _bridge_line(*, iterate=1, relative=None, qualified=0, spatial_y=None):
    if relative is None:
        relative = _sci(2e-11)
    if spatial_y is None:
        spatial_y = _sci(0.011)
    return (
        f"PRESSURE_HILO_RHIE_CHOW_BRIDGE iter={iterate} corrector=0 "
        f"rhs_base_flux_relative={_sci(1e-13)} "
        f"implicit_linearized_continuity_relative={_sci(1e-13)} "
        f"implicit_operator_relative={_sci(1e-13)} "
        f"full_rc_compensated_continuity_relative={relative} "
        f"full_rc_fp64_continuity_relative={_sci(9e-10)} "
        f"deferred_divergence_relative={_sci(0.72)} "
        f"deferred_face_l2_over_rhs={_sci(1.1)} "
        "worst_deferred_face=12 worst_deferred_cell=5 "
        "worst_full_divergence_cell=6 "
        f"worst_full_divergence_x={_sci(-0.03)} "
        f"worst_full_divergence_y={spatial_y} "
        f"worst_full_divergence_z={_sci(0.004)} "
        f"full_rc_face_rounding_l2_over_rhs={_sci(2e-10)} "
        "rhs_base_contract_pass=1 "
        f"full_rc_qualified={qualified} pressure_state_unchanged=1"
    )


def test_new_full_flux_bridge_is_diagnostic_and_keeps_separate_gates():
    log = "\n".join(
        (
            _bridge_line(),
            _line("PRESSURE_HILO_FACES_LIVE", face=True),
            _line("PRESSURE_HILO_LIVE", face=False),
        )
    )
    report = module.parse_log(log)
    bridge = report["comparisons"][0]["rhie_chow_bridge"]
    assert report["n_rhie_chow_bridge_diagnostics"] == 1
    assert bridge["available"]
    assert bridge["rhs_base_contract_pass"]
    assert bridge["full_rc_compensated_continuity_relative"] > report["threshold"]
    assert report["status"] == "DIAGNOSTIC_ONLY_NOT_QUALIFIED"
    assert not report["complete_flux_gate"]


def test_bridge_rejects_invalid_or_unpaired_results():
    good = "\n".join(
        (
            _line("PRESSURE_HILO_FACES_LIVE", face=True),
            _line("PRESSURE_HILO_LIVE", face=False),
        )
    )
    with pytest.raises(ValueError, match="nonfinite"):
        module.parse_log(_bridge_line(relative="nan") + "\n" + good)
    with pytest.raises(ValueError, match="different FV state"):
        module.parse_log(_bridge_line(iterate=2) + "\n" + good)
    with pytest.raises(ValueError, match="cannot qualify"):
        module.parse_log(_bridge_line(qualified=1) + "\n" + good)


def test_bridge_deferred_spatial_location_is_preserved_and_validated():
    old = "\n".join(
        (
            _line("PRESSURE_HILO_FACES_LIVE", face=True),
            _line("PRESSURE_HILO_LIVE", face=False),
        )
    )
    report = module.parse_log(_bridge_line() + "\n" + old)
    bridge = report["comparisons"][0]["rhie_chow_bridge"]
    assert bridge["deferred_divergence_relative"] == pytest.approx(0.72)
    assert bridge["worst_deferred_face"] == 12
    assert bridge["worst_full_divergence_x"] == pytest.approx(-0.03)
    with pytest.raises(ValueError, match="nonfinite/missing spatial"):
        module.parse_log(_bridge_line(spatial_y="nan") + "\n" + old)
