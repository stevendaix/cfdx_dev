"""Fail-closed validation regressions for the frozen 6N JFNK V52 audit.

Fixtures are producer-exact: the single ``FPHYS_JFNK_V52`` record emitted by
``steady_incompressible_solver.h`` (scientific, setprecision(12), exact field
order, free-text ``reason=`` tail), the exact ``COUPLED_MATRIX_FINGERPRINT_V40``
record from ``apps/production_solver/main.cpp``, and the exact audit JSON
emitted by ``scripts/audit_v52_six_schur.py``.
"""

from __future__ import annotations

import copy
import json
import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

sys.path.append(str(Path(__file__).resolve().parents[2] / "scripts"))
from audit_v52_frozen_jfnk import NAMES, audit_logs

ROOT = Path(__file__).resolve().parents[2]

SCI = "0.000000000000e+00"
BLOCKS = "(" + ",".join([SCI] * 6) + ")"

# Exact producer field order (steady_incompressible_solver.h).
FIELDS = [
    ("iteration", "1"),
    ("step", "0"),
    ("linear_true_relative", "4.700000000000e-01"),
    ("arnoldi_relative", "4.600000000000e-01"),
    ("jv_linearity", "1.000000000000e-03"),
    ("central_jv", "0"),
    ("merit_before", "2.180000000000e+02"),
    ("merit_after", "inf"),
    ("alpha", SCI),
    ("evaluations", "33"),
    ("rejected", "0"),
    ("private_accepted", "0"),
    ("v57_true_krylov_checks", "0"),
    ("v57_krylov_consistent", "1"),
    ("v57_max_arnoldi_gap", SCI),
    ("v57_max_nonadditivity", SCI),
    ("v57_hybrid_jv_calls", "0"),
    ("v57_hybrid_convection_gap", SCI),
    ("v57_hybrid_nonsmooth_faces", "0"),
    ("v57_hybrid_consistent", "1"),
    ("v58_generalized_sou", "0"),
    ("jv_step", "1.000000000000e-06"),
    ("v54_frozen_amat", "0"),
    ("v54_jacobian_evaluations", "0"),
    ("v54_centered_columns", "0"),
    ("v54_one_sided_columns", "0"),
    ("v54_basis_audits", "0"),
    ("v54_fidelity", SCI),
    ("v54_halving", SCI),
    ("v54_sided_nonsmooth", SCI),
    ("v54_fidelity_blocks", BLOCKS),
    ("v54_sided_blocks", BLOCKS),
    ("v54_flux_sign_flips", "0"),
    ("v54_flux_asymmetry", SCI),
    ("v54_fidelity_ok", "1"),
    ("v61_richardson", "0"),
    ("v61_column_gate_ok", "1"),
    ("v61_columns_extrapolated", "0"),
    ("v61_columns_rejected", "0"),
    ("v61_worst_column", "0"),
    ("v61_sided", SCI),
    ("v61_halving", SCI),
    ("v62_anchor", "0"),
    ("v62_anchor_guard", "1"),
    ("v62_anchor_shift", SCI),
    ("v62_anchor_physical_shift", SCI),
    ("v63_sparse_ready", "0"),
    ("v63_sparse_trusted", "0"),
    ("v63_colors", "0"),
    ("v63_nnz", "0"),
    ("v63_evaluations", "0"),
    ("v63_rejected_columns", "0"),
    ("v63_stencil_leak", SCI),
    ("v63_max_sided", SCI),
    ("v63_true_fidelity", SCI),
    ("v63_true_halving", SCI),
    ("v53_global_block", "0"),
    ("v53_probes", "0"),
    ("v53_transport_nnz", "0"),
    ("v53_locality_error", SCI),
    ("sst_2x2_ready", "0"),
    ("native_schur_ready", "1"),
    ("frozen_prestep", "1"),
    ("common_state_fingerprint", "123456789"),
    ("selected_schur", "{name}"),
    ("production_committed", "0"),
    ("qualified", "0"),
    ("reason", "unqualified true Jv-Krylov residual"),
]

FINGERPRINT = (
    "COUPLED_MATRIX_FINGERPRINT_V40 A=0123456789abcdef b=fedcba9876543210 "
    "x0=0011223344556677 rows=608 nnz=7080 fnv64_not_sha256=1 "
    "physical_converged=0"
)


def log_text(name: str) -> str:
    record = "FPHYS_JFNK_V52 " + " ".join(
        f"{key}={value.format(name=name)}" for key, value in FIELDS
    )
    return FINGERPRINT + "\n" + record + "\n"


def audit_4n() -> dict:
    return {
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
                "schur": name,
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
            # Producer order: SCHUR_MODELS (generate_th03_bfs_case.py).
            for name in ("pcd", "block_local", "lsc", "bfbt", "simple", "simplec")
        ],
    }


class Fixture(unittest.TestCase):
    def setUp(self):
        self.logs = {name: log_text(name) for name in NAMES}
        self.audit = audit_4n()

    def reject(self, logs=None, audit=None):
        with self.assertRaises(ValueError):
            audit_logs(
                self.logs if logs is None else logs,
                self.audit if audit is None else audit,
            )

    def mutate(self, name, old, new, count=1):
        logs = dict(self.logs)
        assert old in logs[name], old
        logs[name] = logs[name].replace(old, new, count)
        return logs


class TestBaseline(Fixture):
    def test_producer_exact_baseline(self):
        report = audit_logs(self.logs, self.audit)
        self.assertEqual(
            report["status"], "SAME_FROZEN_X_5_METHODS_NO_NEWTON_CONVERGENCE"
        )
        self.assertFalse(report["physically_qualified"])
        self.assertEqual(len(report["methods"]), 6)

    def test_accepted_private_step_coherent(self):
        logs = {}
        for name in NAMES:
            text = log_text(name)
            text = text.replace(
                "linear_true_relative=4.700000000000e-01",
                "linear_true_relative=2.000000000000e-01",
            )
            text = text.replace("merit_after=inf", "merit_after=1.000000000000e+02")
            text = text.replace(f"alpha={SCI}", "alpha=5.000000000000e-01")
            text = text.replace("private_accepted=0", "private_accepted=1")
            text = text.replace(
                "reason=unqualified true Jv-Krylov residual",
                "reason=fresh physical merit contracted (private state)",
            )
            logs[name] = text
        report = audit_logs(logs, self.audit)
        self.assertEqual(report["status"], "SAME_FROZEN_X_EXPERIMENTAL_PRIVATE_STEPS")


class TestRecordShape(Fixture):
    def test_forged_record_shapes_rejected(self):
        cases = {
            "duplicate-qualified-last-wins": ("qualified=0", "qualified=1 qualified=0"),
            "duplicate-merit": (
                "merit_before=2.180000000000e+02",
                "merit_before=1.000000000000e+00 merit_before=2.180000000000e+02",
            ),
            "extra-field": ("qualified=0", "qualified=0 forged=1"),
            "junk-token": ("qualified=0", "qualified=0 junk"),
            "missing-iteration": ("iteration=1 ", ""),
            "missing-reason": (" reason=unqualified true Jv-Krylov residual", ""),
            "missing-merit-after": ("merit_after=inf ", ""),
            "missing-private-accepted": ("private_accepted=0 ", ""),
            "reordered": (
                "iteration=1 step=0",
                "step=0 iteration=1",
            ),
            "double-space": ("step=0", "step=0 "),
            "tab-separator": ("step=0 linear", "step=0\tlinear"),
            "crlf": ("\nFPHYS", "\r\nFPHYS"),
            "nul": ("qualified=0", "qualified=0\x00"),
            "embedded-marker": (
                "FPHYS_JFNK_V52 iteration",
                "note FPHYS_JFNK_V52 iteration",
            ),
            "indented-marker": ("\nFPHYS", "\n FPHYS"),
            "unknown-reason": (
                "reason=unqualified true Jv-Krylov residual",
                "reason=looks fine to me",
            ),
            "empty-reason": ("reason=unqualified true Jv-Krylov residual", "reason="),
        }
        for label, (old, new) in cases.items():
            with self.subTest(label=label):
                self.reject(self.mutate("lsc", old, new))

    def test_noncanonical_tokens_rejected(self):
        cases = {
            "evaluations-leading-zero": ("evaluations=33", "evaluations=033"),
            "evaluations-plus": ("evaluations=33", "evaluations=+33"),
            "evaluations-underscore": ("evaluations=33", "evaluations=3_3"),
            "evaluations-float": ("evaluations=33", "evaluations=33.0"),
            "relative-plain": (
                "linear_true_relative=4.700000000000e-01",
                "linear_true_relative=0.47",
            ),
            "relative-underflow": (
                "linear_true_relative=4.700000000000e-01",
                "linear_true_relative=1.000000000000e-999",
            ),
            "relative-negative-zero": (
                "linear_true_relative=4.700000000000e-01",
                "linear_true_relative=-0.000000000000e+00",
            ),
            "merit-nan": ("merit_before=2.180000000000e+02", "merit_before=nan"),
            "merit-inf": ("merit_before=2.180000000000e+02", "merit_before=inf"),
            "fingerprint-zero": (
                "common_state_fingerprint=123456789",
                "common_state_fingerprint=0",
            ),
            "fingerprint-leading-zero": (
                "common_state_fingerprint=123456789",
                "common_state_fingerprint=0123456789",
            ),
            "fingerprint-over-uint64": (
                "common_state_fingerprint=123456789",
                "common_state_fingerprint=18446744073709551616",
            ),
            "fingerprint-unicode-digits": (
                "common_state_fingerprint=123456789",
                "common_state_fingerprint=١٢٣٤٥٦٧٨٩",
            ),
            "private-accepted-two": ("private_accepted=0", "private_accepted=2"),
            "private-accepted-yes": ("private_accepted=0", "private_accepted=yes"),
            "flag-two": ("native_schur_ready=1", "native_schur_ready=2"),
            "iteration-zero": ("iteration=1", "iteration=0"),
            "blocks-short": (
                f"v54_fidelity_blocks={BLOCKS}",
                "v54_fidelity_blocks=(0.000000000000e+00)",
            ),
        }
        for label, (old, new) in cases.items():
            with self.subTest(label=label):
                self.reject(self.mutate("lsc", old, new))

    def test_iteration_mismatch_across_methods(self):
        self.reject(self.mutate("lsc", "iteration=1", "iteration=2"))

    def test_acceptance_incoherence_rejected(self):
        cases = {
            "accepted-with-rejection-reason": (
                "private_accepted=0",
                "private_accepted=1",
            ),
            "rejected-with-accepted-reason": (
                "reason=unqualified true Jv-Krylov residual",
                "reason=fresh physical merit contracted (private state)",
            ),
            "accepted-merit-not-decreased": None,
            "not-accepted-finite-merit-after": (
                "merit_after=inf",
                "merit_after=1.000000000000e+02",
            ),
            "not-accepted-nonzero-alpha": (f"alpha={SCI}", "alpha=5.000000000000e-01"),
        }
        for label, mutation in cases.items():
            with self.subTest(label=label):
                if mutation is None:
                    logs = self.mutate(
                        "lsc", "private_accepted=0", "private_accepted=1"
                    )
                    logs["lsc"] = (
                        logs["lsc"]
                        .replace(
                            "linear_true_relative=4.700000000000e-01",
                            "linear_true_relative=2.000000000000e-01",
                        )
                        .replace(
                            "reason=unqualified true Jv-Krylov residual",
                            "reason=fresh physical merit contracted (private state)",
                        )
                    )
                else:
                    logs = self.mutate("lsc", *mutation)
                self.reject(logs)


class TestFingerprint(Fixture):
    def test_forged_fingerprint_rejected(self):
        cases = {
            "missing-a": ("A=0123456789abcdef ", ""),
            "missing-nnz": ("nnz=7080 ", ""),
            "short-hex": ("A=0123456789abcdef", "A=123"),
            "uppercase-hex": ("A=0123456789abcdef", "A=0123456789ABCDEF"),
            "rows-wrong": ("rows=608", "rows=912"),
            "rows-leading-zero": ("rows=608", "rows=0608"),
            "fnv-flag-off": ("fnv64_not_sha256=1", "fnv64_not_sha256=0"),
            "physical-converged": ("physical_converged=0", "physical_converged=1"),
            "duplicate-a": (
                "A=0123456789abcdef",
                "A=ffffffffffffffff A=0123456789abcdef",
            ),
            "extra-field": ("physical_converged=0", "physical_converged=0 forged=1"),
            "reordered": (
                "A=0123456789abcdef b=fedcba9876543210",
                "b=fedcba9876543210 A=0123456789abcdef",
            ),
        }
        for label, (old, new) in cases.items():
            with self.subTest(label=label):
                self.reject(self.mutate("lsc", old, new))

    def test_missing_fingerprint_fields_everywhere(self):
        # None == None must not be credited as the same operator.
        logs = {
            name: text.replace(
                "A=0123456789abcdef b=fedcba9876543210 x0=0011223344556677 ", ""
            )
            for name, text in self.logs.items()
        }
        self.reject(logs)

    def test_nnz_mismatch_across_methods(self):
        self.reject(self.mutate("lsc", "nnz=7080", "nnz=7081"))

    def test_fingerprint_after_record_rejected(self):
        logs = dict(self.logs)
        lines = logs["lsc"].splitlines()
        logs["lsc"] = lines[1] + "\n" + lines[0] + "\n"
        self.reject(logs)


class TestAudit4n(Fixture):
    def test_forged_audit_rejected(self):
        def variant(**changes):
            audit = copy.deepcopy(self.audit)
            for key, value in changes.items():
                if value is ...:
                    audit.pop(key, None)
                else:
                    audit[key] = value
            return audit

        cases = {
            "n-cells-float": variant(n_cells=152.0),
            "n-cells-bool": variant(n_cells=True),
            "missing-schema": variant(schema=...),
            "wrong-schema": variant(schema="OTHER/1"),
            "physically-qualified": variant(physically_qualified=True),
            "matrices-are-jacobian": variant(matrices_are_6N_Jacobian=True),
            "fnv-not-same": variant(all_six_same_original_4N_A_b_x0_FNV64=False),
            "extra-key": variant(forged=True),
            "missing-methods": variant(methods=...),
            "methods-missing-pcd": variant(methods=self.audit["methods"][:5]),
            "methods-reordered": variant(methods=list(reversed(self.audit["methods"]))),
        }
        for label, audit in cases.items():
            with self.subTest(label=label):
                self.reject(audit=audit)

    def test_non_dict_audit_and_non_text_log(self):
        self.reject(audit=["not", "a", "dict"])
        logs = dict(self.logs)
        logs["lsc"] = b"bytes are not text"
        self.reject(logs)


class TestCli(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.root = Path(self.tmp.name)
        self.directory = self.root / "logs"
        self.directory.mkdir()
        for name in NAMES:
            (self.directory / f"frozen_{name}.log").write_text(
                log_text(name), encoding="utf-8"
            )
        self.audit_path = self.root / "audit4n.json"
        self.audit_path.write_text(json.dumps(audit_4n()), encoding="utf-8")
        self.output = self.root / "out.json"

    def run_cli(self, *extra, directory=None, audit=None, output=None):
        command = [
            sys.executable,
            str(ROOT / "scripts" / "audit_v52_frozen_jfnk.py"),
            "--directory",
            str(directory or self.directory),
            "--audit-4n",
            str(audit or self.audit_path),
            "--output",
            str(output or self.output),
            *extra,
        ]
        try:
            return subprocess.run(
                command, capture_output=True, text=True, timeout=8, check=False
            )
        except subprocess.TimeoutExpired:
            self.fail("CLI hung (unbounded/blocking read)")

    def test_cli_baseline(self):
        result = self.run_cli()
        self.assertEqual(result.returncode, 0, result.stderr)
        report = json.loads(self.output.read_text(encoding="utf-8"))
        self.assertFalse(report["physically_qualified"])

    def test_cli_rejects_abbreviation_and_duplicates(self):
        result = subprocess.run(
            [
                sys.executable,
                str(ROOT / "scripts" / "audit_v52_frozen_jfnk.py"),
                "--dir",
                str(self.directory),
                "--audit-4n",
                str(self.audit_path),
                "--output",
                str(self.output),
            ],
            capture_output=True,
            text=True,
            timeout=8,
            check=False,
        )
        self.assertEqual(result.returncode, 2)
        self.assertNotIn("Traceback", result.stderr)
        result = self.run_cli("--output", str(self.root / "other.json"))
        self.assertEqual(result.returncode, 2)
        self.assertNotIn("Traceback", result.stderr)

    def test_cli_refuses_overwrite_and_alias(self):
        self.output.write_text("keep me\n", encoding="utf-8")
        result = self.run_cli()
        self.assertEqual(result.returncode, 2)
        self.assertEqual(self.output.read_text(encoding="utf-8"), "keep me\n")
        # Output aliasing an input log must not destroy the evidence.
        victim = self.directory / "frozen_lsc.log"
        before = victim.read_text(encoding="utf-8")
        result = self.run_cli(output=victim)
        self.assertEqual(result.returncode, 2)
        self.assertEqual(victim.read_text(encoding="utf-8"), before)
        # Output aliasing the audit JSON likewise.
        result = self.run_cli(output=self.audit_path)
        self.assertEqual(result.returncode, 2)

    def test_cli_symlink_and_fifo_logs_rejected(self):
        target = self.directory / "frozen_lsc.log"
        real = self.root / "real_lsc.log"
        real.write_text(log_text("lsc"), encoding="utf-8")
        target.unlink()
        target.symlink_to(real)
        result = self.run_cli()
        self.assertEqual(result.returncode, 2)
        self.assertNotIn("Traceback", result.stderr)
        target.unlink()
        os.mkfifo(target)
        result = self.run_cli()
        self.assertEqual(result.returncode, 2)
        self.assertNotIn("Traceback", result.stderr)

    def test_cli_bad_audit_json_clean_error(self):
        for payload in ('["not-a-dict"]', '{"a": 1, "a": 2}', '{"x": NaN}'):
            with self.subTest(payload=payload):
                self.audit_path.write_text(payload, encoding="utf-8")
                result = self.run_cli()
                self.assertEqual(result.returncode, 2)
                self.assertNotIn("Traceback", result.stderr)


if __name__ == "__main__":
    unittest.main()
