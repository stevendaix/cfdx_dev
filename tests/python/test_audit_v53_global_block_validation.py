import os
import pathlib
import sys
import tempfile
import unittest

ROOT = pathlib.Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts"))
from audit_v53_global_block import audit, main, parse

METHODS = ("block_local", "lsc", "bfbt", "simple", "simplec", "pcd")
FINGERPRINT = (
    "COUPLED_MATRIX_FINGERPRINT_V40 A=0123456789abcdef b=0123456789abcdef "
    "x0=0123456789abcdef rows=608 nnz=7080 fnv64_not_sha256=1 "
    "physical_converged=0"
)
RESIDUAL = (
    "COUPLED_BLOCK_TRUE_RESIDUAL_V16 momentum_l2=3 momentum_rhs_l2=600 "
    "momentum_relative_block=0.005 momentum_worst_row=10 momentum_linf=1 "
    "continuity_l2=4 continuity_rhs_l2=800 continuity_relative_block=0.005 "
    "continuity_worst_row=500 continuity_linf=1 "
    "momentum_squared_defect_fraction=0.36 full_relative=0.005 "
    "krylov_status=1 iterations=7"
)
ERROR = (
    "CFDX production solver error: solve_steady_incompressible: coupled "
    "momentum-continuity solve did not converge (status=1, iterations=7, "
    "residual=5.000000e+00, relative=5.000000e-03)"
)


def fphys(method):
    return (
        f"FPHYS_JFNK_V52 iteration=1 step=0 linear_true_relative=1.0 "
        f"arnoldi_relative=0.8 jv_linearity=0.2 merit_before=2.0 "
        f"v53_global_block=1 v53_probes=67 v53_transport_nnz=1720 "
        f"v53_locality_error=0 native_schur_ready=1 frozen_prestep=1 "
        f"common_state_fingerprint=12345 selected_schur={method} "
        f"production_committed=0 qualified=0 private_accepted=0 "
        f"reason=no candidate satisfies original physical merit decrease"
    )


def log_text(method):
    if method == "pcd":
        return f"{FINGERPRINT}\n{RESIDUAL}\n{ERROR}\n"
    return f"{FINGERPRINT}\n{fphys(method)}\nConverged NO Iterations 1\n"


def write_logs(folder):
    for method in METHODS:
        (folder / f"v53_{method}.log").write_text(log_text(method))


def capture_text(tag):
    if tag == "A":
        entries = [f"{i // 12 + 1} 1 0.5" for i in range(7080)]
        return (
            "%%MatrixMarket matrix coordinate real general\n608 608 7080\n"
            + "\n".join(entries)
            + "\n"
        )
    return (
        "%%MatrixMarket matrix array real general\n608 1\n"
        + "\n".join(["0.25"] * 608)
        + "\n"
    )


def write_captures(folder):
    folder.mkdir(exist_ok=True)
    for method in METHODS:
        for tag in ("A", "b", "x0"):
            (folder / f"{method}_{tag}.mtx").write_text(capture_text(tag))


class TestV53Validation(unittest.TestCase):
    def assert_mutation_rejected(self, method, old, new):
        text = log_text(method)
        self.assertIn(old, text)
        with self.assertRaises(ValueError):
            parse(text.replace(old, new), method)

    def test_nominal(self):
        with tempfile.TemporaryDirectory() as tmp:
            folder = pathlib.Path(tmp)
            write_logs(folder)
            write_captures(folder / "captures")
            report = audit(folder, folder / "captures")
            self.assertEqual(report["status"], "INCOMPLETE_UNCONVERGED")
            self.assertEqual(len(report["capture_sha256"]), 3)

    def test_fingerprint_must_be_exact_producer_record(self):
        for old, new in (
            ("A=0123456789abcdef", "A=same"),
            ("A=0123456789abcdef", "A=0123456789ABCDEF"),
            ("fnv64_not_sha256=1", "fnv64_not_sha256=0"),
            ("physical_converged=0", "physical_converged=1"),
            ("rows=608", "rows=608 rows=608"),
            ("nnz=7080", "nnz=7080 extra=1"),
        ):
            with self.subTest(new=new):
                self.assert_mutation_rejected("bfbt", old, new)
        with self.assertRaises(ValueError):
            parse(
                log_text("bfbt") + "note COUPLED_MATRIX_FINGERPRINT_V40 junk\n", "bfbt"
            )
        with self.assertRaises(ValueError):
            parse(log_text("bfbt") + FINGERPRINT + "\n", "bfbt")

    def test_converged_record_must_be_exact_and_unique(self):
        for old, new in (
            ("Converged NO Iterations 1", "xConverged NOPE"),
            ("Converged NO Iterations 1", "Converged NO Iterations 01"),
            ("Converged NO Iterations 1", "Converged NO Iterations 1 junk"),
            (
                "Converged NO Iterations 1",
                "Converged NO Iterations 1\nConverged NO Iterations 1",
            ),
            ("Converged NO Iterations 1", f"Converged NO Iterations 1\n{ERROR}"),
        ):
            with self.subTest(new=new):
                self.assert_mutation_rejected("bfbt", old, new)
        # PCD failure path throws: a Converged record contradicts it.
        with self.assertRaises(ValueError):
            parse(log_text("pcd") + "Converged NO Iterations 1\n", "pcd")

    def test_fphys_record_strict_tokens_and_canonical_numbers(self):
        for old, new in (
            ("selected_schur=bfbt", "selected_schur=pcd selected_schur=bfbt"),
            ("v53_global_block=1", "v53_global_block=0 v53_global_block=1"),
            ("qualified=0", "qualified=0 junk"),
            ("iteration=1 step=0", "step=0 iteration=1"),
            ("linear_true_relative=1.0", "linear_true_relative=1_0"),
            ("linear_true_relative=1.0", "linear_true_relative=+1.0"),
            ("linear_true_relative=1.0", "linear_true_relative=01.0"),
            ("linear_true_relative=1.0", "linear_true_relative=1e-999"),
            ("linear_true_relative=1.0", "linear_true_relative=inf"),
            ("v53_probes=67", "v53_probes=067"),
            ("v53_probes=67", "v53_probes=٦٧"),
            ("v53_transport_nnz=1720", "v53_transport_nnz=1720" + "0" * 16),
            (
                "common_state_fingerprint=12345",
                "common_state_fingerprint=18446744073709551616",
            ),
            ("common_state_fingerprint=12345", "common_state_fingerprint=012345"),
        ):
            with self.subTest(new=new):
                self.assert_mutation_rejected("bfbt", old, new)
        with self.assertRaises(ValueError):
            parse(log_text("bfbt") + "note FPHYS_JFNK_V52 junk\n", "bfbt")
        with self.assertRaises(ValueError):
            parse(log_text("bfbt"), "unknown_method")
        with self.assertRaises((TypeError, ValueError)):
            parse(None, "bfbt")

    def test_pcd_failure_proof_must_be_exact(self):
        for old, new in (
            (RESIDUAL, "COUPLED_BLOCK_TRUE_RESIDUAL_V16 full_relative=0.006"),
            ("krylov_status=1", "krylov_status=0"),
            ("full_relative=0.005", "full_relative=0.5"),
            ("momentum_worst_row=10", "momentum_worst_row=500"),
            (
                ERROR,
                "CFDX production solver error: coupled momentum-continuity solve did not converge",
            ),
            ("status=1", "status=0"),
            ("status=1", "status=9"),
            ("residual=5.000000e+00", "residual=5"),
        ):
            with self.subTest(new=new):
                self.assert_mutation_rejected("pcd", old, new)
        with self.assertRaises(ValueError):
            parse(log_text("pcd") + ERROR + "\n", "pcd")
        # A malformed V16 line in a non-PCD log must not be ignored either.
        with self.assertRaises(ValueError):
            parse(log_text("bfbt") + "COUPLED_BLOCK_TRUE_RESIDUAL_V16 junk\n", "bfbt")

    def test_evidence_files_regular_unaliased_and_captures_structured(self):
        with tempfile.TemporaryDirectory() as tmp:
            folder = pathlib.Path(tmp)
            write_logs(folder)
            write_captures(folder / "captures")
            # Symlinked log evidence.
            target = folder / "elsewhere.log"
            target.write_text(log_text("bfbt"))
            (folder / "v53_bfbt.log").unlink()
            (folder / "v53_bfbt.log").symlink_to(target)
            with self.assertRaises(ValueError):
                audit(folder, folder / "captures")
            (folder / "v53_bfbt.log").unlink()
            (folder / "v53_bfbt.log").write_text(log_text("bfbt"))
            # Empty identical captures credited as same operator.
            for method in METHODS:
                for tag in ("A", "b", "x0"):
                    (folder / "captures" / f"{method}_{tag}.mtx").write_text("")
            with self.assertRaises(ValueError):
                audit(folder, folder / "captures")
            # Aliased captures: one inode behind every name.
            write_captures(folder / "captures")
            first = folder / "captures" / "block_local_A.mtx"
            for method in METHODS:
                for tag in ("A", "b", "x0"):
                    path = folder / "captures" / f"{method}_{tag}.mtx"
                    if path != first:
                        path.unlink()
                        os.link(first, path)
            with self.assertRaises(ValueError):
                audit(folder, folder / "captures")
            # Structured but wrong dimensions.
            write_captures(folder / "captures")
            for method in METHODS:
                path = folder / "captures" / f"{method}_b.mtx"
                path.write_text(path.read_text().replace("608 1", "607 1"))
            with self.assertRaises(ValueError):
                audit(folder, folder / "captures")

    def test_main_argv_and_output_safety(self):
        with tempfile.TemporaryDirectory() as tmp:
            folder = pathlib.Path(tmp)
            write_logs(folder)
            write_captures(folder / "captures")
            output = folder / "out" / "report.json"
            rc = main(
                [
                    "--directory",
                    str(folder),
                    "--captures",
                    str(folder / "captures"),
                    "--output",
                    str(output),
                ]
            )
            self.assertEqual(rc, 0)
            self.assertIn("INCOMPLETE_UNCONVERGED", output.read_text())
            # Output aliasing a log must be refused without touching it.
            log = folder / "v53_bfbt.log"
            before = log.read_text()
            rc = main(
                [
                    "--directory",
                    str(folder),
                    "--captures",
                    str(folder / "captures"),
                    "--output",
                    str(log),
                ]
            )
            self.assertNotEqual(rc, 0)
            self.assertEqual(log.read_text(), before)
            # Output symlink refused.
            link = folder / "link.json"
            link.symlink_to(folder / "target.json")
            rc = main(
                [
                    "--directory",
                    str(folder),
                    "--captures",
                    str(folder / "captures"),
                    "--output",
                    str(link),
                ]
            )
            self.assertNotEqual(rc, 0)
            self.assertFalse((folder / "target.json").exists())


if __name__ == "__main__":
    unittest.main()
