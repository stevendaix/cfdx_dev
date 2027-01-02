"""Mutation tests for same-state 6N JFNK Schur audit; no CFD solve."""

from __future__ import annotations

import copy
import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts"))
from audit_v52_frozen_jfnk import NAMES, audit_logs

# Producer-exact fixtures: exact audit JSON of audit_v52_six_schur.py and
# exact FPHYS_JFNK_V52 / COUPLED_MATRIX_FINGERPRINT_V40 records (see
# test_audit_v52_frozen_jfnk_validation.py for the full field contract).
AUDIT = {
    "schema": "CFDX-V52-SIX-SCHUR-COMMON-4N-AUDIT/2",
    "n_cells": 152,
    "same_physical_HDF5": True,
    "all_six_same_original_4N_A_b_x0_SHA256": True,
    "all_six_same_original_4N_A_b_x0_FNV64": True,
    "matrices_are_6N_Jacobian": False,
    "globalized_6N_preconditioners_compared": False,
    "physically_qualified": False,
    "status": "COMPARABLE_4N_ONLY",
    "methods": [
        {
            "schur": method,
            "execution": "EXIT_ZERO",
            "first_blocker": "NONE",
            "wall_seconds": 1.0,
            "last_4n_true_relative": 1e-09,
            "4n_linear_iterations": 10,
            "4n_linear_solver_converged": True,
            "nonlinear_convergence_reported": False,
            "nonlinear_converged": False,
            "6n_jfnk_preconditioner_qualified": False,
        }
        for method in ("pcd", "block_local", "lsc", "bfbt", "simple", "simplec")
    ],
}

_SCI = "0.000000000000e+00"
_BLOCKS = "(" + ",".join([_SCI] * 6) + ")"
_FIELDS = [
    ("iteration", "1"),
    ("step", "0"),
    ("linear_true_relative", "4.700000000000e-01"),
    ("arnoldi_relative", "4.600000000000e-01"),
    ("jv_linearity", "1.000000000000e-03"),
    ("central_jv", "0"),
    ("merit_before", "2.180000000000e+02"),
    ("merit_after", "inf"),
    ("alpha", _SCI),
    ("evaluations", "33"),
    ("rejected", "0"),
    ("private_accepted", "0"),
    ("v57_true_krylov_checks", "0"),
    ("v57_krylov_consistent", "1"),
    ("v57_max_arnoldi_gap", _SCI),
    ("v57_max_nonadditivity", _SCI),
    ("v57_hybrid_jv_calls", "0"),
    ("v57_hybrid_convection_gap", _SCI),
    ("v57_hybrid_nonsmooth_faces", "0"),
    ("v57_hybrid_consistent", "1"),
    ("v58_generalized_sou", "0"),
    ("jv_step", "1.000000000000e-06"),
    ("v54_frozen_amat", "0"),
    ("v54_jacobian_evaluations", "0"),
    ("v54_centered_columns", "0"),
    ("v54_one_sided_columns", "0"),
    ("v54_basis_audits", "0"),
    ("v54_fidelity", _SCI),
    ("v54_halving", _SCI),
    ("v54_sided_nonsmooth", _SCI),
    ("v54_fidelity_blocks", _BLOCKS),
    ("v54_sided_blocks", _BLOCKS),
    ("v54_flux_sign_flips", "0"),
    ("v54_flux_asymmetry", _SCI),
    ("v54_fidelity_ok", "1"),
    ("v61_richardson", "0"),
    ("v61_column_gate_ok", "1"),
    ("v61_columns_extrapolated", "0"),
    ("v61_columns_rejected", "0"),
    ("v61_worst_column", "0"),
    ("v61_sided", _SCI),
    ("v61_halving", _SCI),
    ("v62_anchor", "0"),
    ("v62_anchor_guard", "1"),
    ("v62_anchor_shift", _SCI),
    ("v62_anchor_physical_shift", _SCI),
    ("v63_sparse_ready", "0"),
    ("v63_sparse_trusted", "0"),
    ("v63_colors", "0"),
    ("v63_nnz", "0"),
    ("v63_evaluations", "0"),
    ("v63_rejected_columns", "0"),
    ("v63_stencil_leak", _SCI),
    ("v63_max_sided", _SCI),
    ("v63_true_fidelity", _SCI),
    ("v63_true_halving", _SCI),
    ("v53_global_block", "0"),
    ("v53_probes", "0"),
    ("v53_transport_nnz", "0"),
    ("v53_locality_error", _SCI),
    ("sst_2x2_ready", "0"),
    ("native_schur_ready", "1"),
    ("frozen_prestep", "1"),
    ("common_state_fingerprint", "123456"),
    ("selected_schur", "{name}"),
    ("production_committed", "0"),
    ("qualified", "0"),
    ("reason", "unqualified true Jv-Krylov residual"),
]


def fake(name):
    record = "FPHYS_JFNK_V52 " + " ".join(
        f"{key}={value.format(name=name)}" for key, value in _FIELDS
    )
    return (
        "COUPLED_MATRIX_FINGERPRINT_V40 A=0123456789abcdef "
        "b=fedcba9876543210 x0=0011223344556677 rows=608 nnz=7080 "
        "fnv64_not_sha256=1 physical_converged=0\n" + record + "\n"
    )


class TestFrozenJFNK(unittest.TestCase):
    def setUp(self):
        self.logs = {name: fake(name) for name in NAMES}

    def reject(self, logs=None, audit=None):
        with self.assertRaises(ValueError):
            audit_logs(logs or self.logs, audit or AUDIT)

    def test_baseline(self):
        r = audit_logs(self.logs, AUDIT)
        self.assertEqual(r["status"], "SAME_FROZEN_X_5_METHODS_NO_NEWTON_CONVERGENCE")
        self.assertFalse(r["physically_qualified"])
        self.assertEqual(len(r["methods"]), 6)

    def test_mismatched_initial_state(self):
        logs = copy.deepcopy(self.logs)
        logs["lsc"] = logs["lsc"].replace("123456", "777777")
        self.reject(logs)

    def test_mismatched_four_n_a(self):
        logs = copy.deepcopy(self.logs)
        logs["bfbt"] = logs["bfbt"].replace("A=0123456789abcdef", "A=ffffffffffffffff")
        self.reject(logs)

    def test_method_substituted(self):
        logs = copy.deepcopy(self.logs)
        logs["simple"] = logs["simple"].replace(
            "selected_schur=simple", "selected_schur=pcd"
        )
        self.reject(logs)

    def test_missing_schur(self):
        logs = copy.deepcopy(self.logs)
        logs.pop("lsc")
        self.reject(logs)

    def test_invalid_four_n(self):
        prior = copy.deepcopy(AUDIT)
        prior["status"] = "INCOMPARABLE_OR_INCOMPLETE"
        self.reject(audit=prior)

    def test_fake_qualification(self):
        logs = copy.deepcopy(self.logs)
        logs["simplec"] = logs["simplec"].replace("qualified=0", "qualified=1")
        self.reject(logs)

    def test_fake_newton_accepted(self):
        logs = copy.deepcopy(self.logs)
        logs["simplec"] = logs["simplec"].replace(
            "private_accepted=0", "private_accepted=1"
        )
        self.reject(logs)

    def test_nonfinite_residual(self):
        logs = copy.deepcopy(self.logs)
        logs["simplec"] = logs["simplec"].replace(
            "relative=4.700000000000e-01", "relative=nan"
        )
        self.reject(logs)

    def test_duplicate_evaluation(self):
        logs = copy.deepcopy(self.logs)
        logs["lsc"] += logs["lsc"]
        self.reject(logs)


if __name__ == "__main__":
    unittest.main()
