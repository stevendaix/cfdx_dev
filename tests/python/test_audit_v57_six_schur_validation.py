"""Fail-closed validation coverage for the V57 six-Schur audit.

The nominal campaign below is producer-conforming: exact V40 fingerprint
record (``apps/production_solver/main.cpp``), ``FPHYS_KRYLOV_TRUTH_V57``
snapshots and the single ``FPHYS_JFNK_V52`` summary in scientific
setprecision(12) form with the exact V57 hybrid reason
(``steady_incompressible_solver.h`` / ``global_physical_newton_v52.h``),
the exact V37 retry record and coupled-solve error line for PCD, and the
terminal ``Converged NO Iterations 1`` line. Every mutation keeps the old
substring/coercion parser crediting the campaign; the hardened parser must
refuse each one instead of reinterpreting it.
"""

from __future__ import annotations

import json
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts"))
from audit_v57_six_schur import METHODS, audit_six, main

MATRIX = (
    "COUPLED_MATRIX_FINGERPRINT_V40 A=0123456789abcdef "
    "b=1111111111111111 x0=2222222222222222 rows=608 nnz=7080 "
    "fnv64_not_sha256=1 physical_converged=0\n"
)
TRUTH = (
    "FPHYS_KRYLOV_TRUTH_V57 iteration=1 step=0 direction={d} "
    "arnoldi=9.300000000000e-01 true=9.300100000000e-01 "
    "nonadditivity=1.000000000000e-03 gap=1.000000000000e-05 "
    "consistency_limit=1.000000000000e-06 qualified=0 "
    "production_committed=0\n"
)
SUMMARY = (
    "FPHYS_JFNK_V52 iteration=1 step=0 "
    "linear_true_relative=9.300100000000e-01 "
    "arnoldi_relative=9.300000000000e-01 central_jv=1 "
    "merit_before=2.180500000000e+02 private_accepted=0 "
    "v57_true_krylov_checks=16 v57_krylov_consistent=0 "
    "v57_max_arnoldi_gap=1.000000000000e-05 "
    "v57_max_nonadditivity=1.000000000000e-03 v57_hybrid_jv_calls=33 "
    "v57_hybrid_convection_gap=8.000000000000e-01 "
    "v57_hybrid_nonsmooth_faces=834 v57_hybrid_consistent=0 "
    "v53_global_block=1 v53_transport_nnz=1720 frozen_prestep=1 "
    "common_state_fingerprint=18386539465314058853 "
    "selected_schur={method} production_committed=0 qualified=0 "
    "reason=V57 active-set convection differs from freshly reassembled "
    "FV derivative\n"
)
RETRY = (
    "COUPLED_LINEAR_UNCHANGED_RETRY_V37 iteration=1 schur=pcd "
    "extra_linear_solves_skipped=0 committed=0 qualified=0\n"
)
ERROR = (
    "CFDX production solver error: solve_steady_incompressible: coupled "
    "momentum-continuity solve did not converge (status=2, iterations=10, "
    "residual=1.000000e+00, relative=9.300000e-01)\n"
)
USABLE = METHODS[:-1]


def campaign(folder: Path) -> None:
    for method in METHODS:
        contents = MATRIX
        if method == "pcd":
            contents += RETRY + ERROR
        else:
            contents += "".join(TRUTH.format(d=i) for i in range(1, 17))
            contents += SUMMARY.format(method=method)
            contents += "Converged NO Iterations 1\n"
        (folder / f"six_schur_{method}.log").write_text(contents, encoding="utf-8")


class TestAuditV57Validation(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.folder = Path(self.temp.name)
        campaign(self.folder)

    def alter(self, method, old, new, count=1):
        path = self.folder / f"six_schur_{method}.log"
        text = path.read_text(encoding="utf-8")
        self.assertIn(old, text)
        path.write_text(text.replace(old, new, count), encoding="utf-8")

    def alter_all(self, old, new, methods=METHODS):
        for method in methods:
            self.alter(method, old, new)

    def append(self, method, line):
        path = self.folder / f"six_schur_{method}.log"
        path.write_text(path.read_text(encoding="utf-8") + line, encoding="utf-8")

    def must_fail(self):
        with self.assertRaises(ValueError):
            audit_six(self.folder)

    def test_nominal_negative_campaign_and_cli(self):
        report = audit_six(self.folder)
        self.assertEqual(report["status"], "BLOCKED_GLOBAL_JV_AND_PCD")
        self.assertFalse(report["qualified"])
        self.assertTrue(report["same_4n_FNV_matrix"])
        self.assertTrue(report["same_6n_initial_state"])
        output = self.folder / "report.json"
        code = main(["--logs-dir", str(self.folder), "--output", str(output)])
        self.assertEqual(code, 0)
        written = json.loads(output.read_text(encoding="utf-8"))
        self.assertEqual(written["status"], "BLOCKED_GLOBAL_JV_AND_PCD")
        self.assertEqual(len(written["methods"]), 6)

    def test_forged_fingerprint_evidence(self):
        mutations = [
            # Same non-hex fingerprint in all six logs was credited.
            lambda: self.alter_all("A=0123456789abcdef", "A=zzzzzzzzzzzzzzzz"),
            # A common but wrong nnz was credited (only rows was pinned).
            lambda: self.alter_all("nnz=7080", "nnz=1"),
            # physical_converged was never read.
            lambda: self.alter("bfbt", "physical_converged=0", "physical_converged=1"),
            # Duplicate field resolved last-wins (same value, still forged).
            lambda: self.alter(
                "bfbt",
                "physical_converged=0\n",
                "physical_converged=0 A=0123456789abcdef\n",
            ),
            # A cited/malformed marker line was ignored.
            lambda: self.append("bfbt", "note COUPLED_MATRIX_FINGERPRINT_V40 junk\n"),
        ]
        for mutate in mutations:
            with self.subTest(mutate=mutate):
                campaign(self.folder)
                mutate()
                self.must_fail()

    def test_forged_summary_evidence(self):
        mutations = [
            # Duplicate selected_schur: pcd first, real method last-wins.
            lambda: self.alter(
                "bfbt",
                "selected_schur=bfbt",
                "selected_schur=pcd selected_schur=bfbt",
            ),
            # Junk token without '=' was ignored.
            lambda: self.alter("bfbt", " step=0 ", " step=0 junk "),
            # A cited summary marker was ignored.
            lambda: self.append("bfbt", "note FPHYS_JFNK_V52 junk\n"),
            # The producer iteration/step opening was not required.
            lambda: self.alter(
                "bfbt", "FPHYS_JFNK_V52 iteration=1 step=0 ", "FPHYS_JFNK_V52 "
            ),
            # float() coercions of the shared merit.
            lambda: self.alter_all(
                "merit_before=2.180500000000e+02",
                "merit_before=2_18.05",
                USABLE,
            ),
            lambda: self.alter_all(
                "merit_before=2.180500000000e+02",
                "merit_before=+218.05",
                USABLE,
            ),
            lambda: self.alter_all(
                "merit_before=2.180500000000e+02",
                "merit_before=1e-999",
                USABLE,
            ),
            lambda: self.alter_all(
                "merit_before=2.180500000000e+02",
                "merit_before=-2.180500000000e+02",
                USABLE,
            ),
            # v57_hybrid_jv_calls was only checked for presence.
            lambda: self.alter(
                "bfbt", "v57_hybrid_jv_calls=33", "v57_hybrid_jv_calls=junk"
            ),
            lambda: self.alter(
                "bfbt", "v57_hybrid_jv_calls=33", "v57_hybrid_jv_calls=0"
            ),
            lambda: self.alter(
                "bfbt", "v57_hybrid_jv_calls=33", "v57_hybrid_jv_calls=-3"
            ),
            # Negative branch-proof counters/gaps were credited.
            lambda: self.alter(
                "bfbt",
                "v57_hybrid_nonsmooth_faces=834",
                "v57_hybrid_nonsmooth_faces=-5",
            ),
            lambda: self.alter(
                "bfbt",
                "v57_hybrid_convection_gap=8.000000000000e-01",
                "v57_hybrid_convection_gap=-8.000000000000e-01",
            ),
            # Common-state fingerprint was any shared string.
            lambda: self.alter_all(
                "common_state_fingerprint=18386539465314058853",
                "common_state_fingerprint=18446744073709551616",
                USABLE,
            ),
            lambda: self.alter_all(
                "common_state_fingerprint=18386539465314058853",
                "common_state_fingerprint=0",
                USABLE,
            ),
            # The reason was never read: invented, or the Krylov reason
            # although the hybrid gate (checked first) already failed.
            lambda: self.alter(
                "bfbt",
                "reason=V57 active-set convection differs from freshly "
                "reassembled FV derivative",
                "reason=whatever the operator felt like",
            ),
            lambda: self.alter(
                "bfbt",
                "reason=V57 active-set convection differs from freshly "
                "reassembled FV derivative",
                "reason=V57 true residual / Arnoldi mismatch at an "
                "intermediate Krylov direction",
            ),
            # Summary maxima / Arnoldi residual were never cross-checked.
            lambda: self.alter(
                "bfbt",
                "v57_max_arnoldi_gap=1.000000000000e-05",
                "v57_max_arnoldi_gap=9.000000000000e-01",
            ),
            lambda: self.alter(
                "bfbt",
                "v57_max_nonadditivity=1.000000000000e-03",
                "v57_max_nonadditivity=9.000000000000e-01",
            ),
            lambda: self.alter(
                "bfbt",
                "arnoldi_relative=9.300000000000e-01",
                "arnoldi_relative=1.000000000000e-01",
            ),
        ]
        for mutate in mutations:
            with self.subTest(mutate=mutate):
                campaign(self.folder)
                mutate()
                self.must_fail()

    def test_forged_snapshot_evidence(self):
        def all_certified_but_flag_down():
            # Every direction certified, summary maxima updated, yet
            # v57_krylov_consistent stays 0: incoherent, was credited.
            path = self.folder / "six_schur_bfbt.log"
            text = path.read_text(encoding="utf-8")
            text = text.replace(
                "arnoldi=9.300000000000e-01", "arnoldi=9.300100000000e-01"
            )
            text = text.replace(
                "nonadditivity=1.000000000000e-03",
                "nonadditivity=0.000000000000e+00",
            )
            text = text.replace("gap=1.000000000000e-05", "gap=0.000000000000e+00")
            text = text.replace(
                "qualified=0 production_committed=0",
                "qualified=1 production_committed=0",
            )
            text = text.replace(
                "v57_max_arnoldi_gap=1.000000000000e-05",
                "v57_max_arnoldi_gap=0.000000000000e+00",
            )
            text = text.replace(
                "v57_max_nonadditivity=1.000000000000e-03",
                "v57_max_nonadditivity=0.000000000000e+00",
            )
            path.write_text(text, encoding="utf-8")

        mutations = [
            # Duplicate qualified resolved last-wins.
            lambda: self.alter(
                "bfbt",
                "qualified=0 production_committed=0\n",
                "qualified=1 production_committed=0 qualified=0\n",
            ),
            # Junk token appended to a snapshot was ignored.
            lambda: self.alter(
                "bfbt",
                "production_committed=0\n",
                "production_committed=0 junk\n",
            ),
            # Snapshot iteration disagreed with the summary.
            lambda: self.alter(
                "bfbt",
                "FPHYS_KRYLOV_TRUTH_V57 iteration=1",
                "FPHYS_KRYLOV_TRUTH_V57 iteration=2",
            ),
            # Inflated gap (only a one-sided check) inflated the report.
            lambda: self.alter(
                "bfbt",
                "gap=1.000000000000e-05",
                "gap=5.000000000000e-01",
            ),
            # float() coercions in snapshot fields.
            lambda: self.alter(
                "bfbt",
                "consistency_limit=1.000000000000e-06",
                "consistency_limit=1_0e-7",
            ),
            # A cited snapshot marker was ignored.
            lambda: self.append("bfbt", "note FPHYS_KRYLOV_TRUTH_V57 junk\n"),
            all_certified_but_flag_down,
        ]
        for mutate in mutations:
            with self.subTest(mutate=mutate):
                campaign(self.folder)
                mutate()
                self.must_fail()

    def test_forged_pcd_and_termination_evidence(self):
        mutations = [
            # Retry record for another Schur method credited as PCD.
            lambda: self.alter("pcd", "schur=pcd", "schur=bfbt"),
            # Committed/qualified retry credited as the PCD failure.
            lambda: self.alter("pcd", "committed=0", "committed=1"),
            lambda: self.alter("pcd", "qualified=0", "qualified=1"),
            # Retry record missing a producer field.
            lambda: self.alter("pcd", " extra_linear_solves_skipped=0", ""),
            # Error proof by substring in other text.
            lambda: self.alter(
                "pcd",
                ERROR,
                "note: coupled momentum-continuity solve did not converge, trust me\n",
            ),
            # PCD claiming physical convergence was credited.
            lambda: self.append("pcd", "Converged YES Iterations 1\n"),
            # A cited 6N summary in the PCD log was ignored.
            lambda: self.append("pcd", "note FPHYS_JFNK_V52 selected_schur=pcd\n"),
            # Extra Converged YES next to the required NO was ignored.
            lambda: self.append("bfbt", "Converged YES Iterations 2\n"),
            # Solver error line in a supposedly audited run was ignored.
            lambda: self.append("bfbt", ERROR),
            # V37 fail-fast retry in an audited run was ignored.
            lambda: self.append("bfbt", RETRY.replace("schur=pcd", "schur=bfbt")),
        ]
        for mutate in mutations:
            with self.subTest(mutate=mutate):
                campaign(self.folder)
                mutate()
                self.must_fail()

    def test_cli_and_evidence_files_fail_closed(self):
        # --output must not overwrite an evidence log.
        log = self.folder / "six_schur_bfbt.log"
        before = log.read_bytes()
        code = main(["--logs-dir", str(self.folder), "--output", str(log)])
        self.assertEqual(code, 3)
        self.assertEqual(log.read_bytes(), before)
        # --output must not follow a symlink onto evidence either.
        link = self.folder / "report-link.json"
        link.symlink_to(log)
        code = main(["--logs-dir", str(self.folder), "--output", str(link)])
        self.assertEqual(code, 3)
        self.assertEqual(log.read_bytes(), before)
        # A symlinked evidence log is not credited.
        outside = self.folder / "outside.log"
        outside.write_bytes(before)
        log.unlink()
        log.symlink_to(outside)
        self.must_fail()
        # Missing logs directory: clean code, no traceback.
        campaign(self.folder)
        code = main(
            [
                "--logs-dir",
                str(self.folder / "absent"),
                "--output",
                str(self.folder / "report.json"),
            ]
        )
        self.assertEqual(code, 3)
        # Junk folder argument is a validation error, not a crash.
        for folder in (None, 3, ""):
            with self.subTest(folder=folder), self.assertRaises(ValueError):
                audit_six(folder)


if __name__ == "__main__":
    unittest.main()
