import pathlib
import sys
import tempfile
import unittest

ROOT = pathlib.Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts"))
from audit_v53_global_block import audit


class TestV53Audit(unittest.TestCase):
    def make_logs(self, folder):
        for method in ("block_local", "lsc", "bfbt", "simple", "simplec", "pcd"):
            text = (
                "COUPLED_MATRIX_FINGERPRINT_V40 A=0123456789abcdef "
                "b=0123456789abcdef x0=0123456789abcdef rows=608 nnz=7080 "
                "fnv64_not_sha256=1 physical_converged=0\n"
            )
            if method != "pcd":
                text += (
                    f"FPHYS_JFNK_V52 iteration=1 step=0 selected_schur={method} "
                    "v53_global_block=1 "
                    "native_schur_ready=1 frozen_prestep=1 production_committed=0 qualified=0 "
                    "linear_true_relative=1.0 arnoldi_relative=0.8 jv_linearity=0.2 "
                    "merit_before=2.0 v53_locality_error=0 v53_probes=67 "
                    "v53_transport_nnz=1720 common_state_fingerprint=12345 "
                    "private_accepted=0\n"
                    "Converged NO Iterations 1\n"
                )
            (folder / f"v53_{method}.log").write_text(text)

    def test_six_and_mutations(self):
        with tempfile.TemporaryDirectory() as tmp:
            folder = pathlib.Path(tmp)
            self.make_logs(folder)
            pcd = folder / "v53_pcd.log"
            pcd.write_text(
                pcd.read_text() + "COUPLED_BLOCK_TRUE_RESIDUAL_V16 momentum_l2=3 "
                "momentum_rhs_l2=600 momentum_relative_block=0.005 "
                "momentum_worst_row=10 momentum_linf=1 continuity_l2=4 "
                "continuity_rhs_l2=800 continuity_relative_block=0.005 "
                "continuity_worst_row=500 continuity_linf=1 "
                "momentum_squared_defect_fraction=0.36 full_relative=0.005 "
                "krylov_status=1 iterations=7\n"
                "CFDX production solver error: solve_steady_incompressible: "
                "coupled momentum-continuity solve did not converge "
                "(status=1, iterations=7, residual=5.000000e+00, "
                "relative=5.000000e-03)\n"
            )
            self.assertFalse(audit(folder)["physically_qualified"])
            p = folder / "v53_bfbt.log"
            original = p.read_text()
            for old, new in (
                ("v53_global_block=1", "v53_global_block=0"),
                ("private_accepted=0", "private_accepted=1"),
                ("common_state_fingerprint=12345", "common_state_fingerprint=other"),
                ("linear_true_relative=1.0", "linear_true_relative=nan"),
                ("A=0123456789abcdef", "A=fedcba9876543210"),
                ("v53_transport_nnz=1720", "v53_transport_nnz=2"),
                ("qualified=0", "qualified=1"),
                ("Converged NO", "Converged YES"),
            ):
                p.write_text(original.replace(old, new))
                with self.assertRaises(ValueError):
                    audit(folder)
            p.write_text(original)
            (folder / "v53_pcd.log").unlink()
            with self.assertRaises(ValueError):
                audit(folder)


if __name__ == "__main__":
    unittest.main()
