"""Fail-closed validation coverage for V54 Krylov fidelity evidence."""

from __future__ import annotations

import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts"))
from audit_v54_krylov import audit, main

BLOCKS = (
    "(1.000000000000e-02,2.000000000000e-02,0.000000000000e+00,"
    "0.000000000000e+00,0.000000000000e+00,0.000000000000e+00)"
)
SAMPLE = (
    "FPHYS_JFNK_V52 iteration=1 step=0 "
    "linear_true_relative=inf arnoldi_relative=inf private_accepted=0 "
    "v54_frozen_amat=1 v54_jacobian_evaluations=24 "
    "v54_centered_columns=12 v54_one_sided_columns=0 v54_basis_audits=1 "
    "v54_fidelity=7.900000000000e-02 v54_halving=6.000000000000e-05 "
    "v54_sided_nonsmooth=4.400000000000e-01 "
    f"v54_fidelity_blocks={BLOCKS} v54_sided_blocks={BLOCKS} "
    "v54_fidelity_ok=0 common_state_fingerprint=18386539465314058853 "
    "production_committed=0 qualified=0 "
    "reason=V54 physical derivative fidelity failed for at least one "
    "Krylov direction\n"
)
STABLE = (
    SAMPLE.replace("v54_fidelity=7.900000000000e-02", "v54_fidelity=1.000000000000e-08")
    .replace(
        "v54_sided_nonsmooth=4.400000000000e-01",
        "v54_sided_nonsmooth=1.000000000000e-07",
    )
    .replace("v54_fidelity_ok=0", "v54_fidelity_ok=1")
    .replace(
        "reason=V54 physical derivative fidelity failed for at least one "
        "Krylov direction",
        "reason=unqualified true Jv-Krylov residual",
    )
)


class TestAuditV54Validation(unittest.TestCase):
    def test_nominal_negative_and_stable(self):
        self.assertEqual(
            audit(SAMPLE, expected_cells=2)["status"], "BLOCKED_JV_FIDELITY"
        )
        self.assertEqual(
            audit(STABLE, expected_cells=2)["status"], "JACOBIAN_FIDELITY_ONLY"
        )

    def test_forged_records_fail(self):
        mutations = (
            # Marker cited / junk tokens / duplicate or missing structure.
            SAMPLE + "note FPHYS_JFNK_V52 junk\n",
            SAMPLE.replace(" step=0", " junk step=0"),
            SAMPLE.replace(" step=0", " step=0 step=0"),
            SAMPLE.replace("iteration=1 step=0", "step=0 iteration=1"),
            SAMPLE.replace("reason=V54", "reason=junk=1 V54"),
            # Coerced numbers and integers.
            SAMPLE.replace("v54_fidelity=7.900000000000e-02", "v54_fidelity=7_9e-2"),
            SAMPLE.replace("v54_fidelity=7.900000000000e-02", "v54_fidelity=+7.9e-2"),
            SAMPLE.replace("v54_fidelity=7.900000000000e-02", "v54_fidelity=07.9e-2"),
            SAMPLE.replace("v54_halving=6.000000000000e-05", "v54_halving=1e-999"),
            SAMPLE.replace("v54_basis_audits=1", "v54_basis_audits=01"),
            SAMPLE.replace(
                "common_state_fingerprint=18386539465314058853",
                "common_state_fingerprint=18446744073709551616",
            ),
            SAMPLE.replace("linear_true_relative=inf", "linear_true_relative=-inf"),
            SAMPLE.replace("arnoldi_relative=inf", "arnoldi_relative=nan"),
            # Exact flags and producer coherence.
            STABLE.replace("private_accepted=0", "private_accepted=2"),
            STABLE.replace(
                "reason=unqualified true Jv-Krylov residual",
                "reason=V54 physical derivative fidelity failed "
                "for at least one Krylov direction",
            ),
            SAMPLE.replace(
                "reason=V54 physical derivative fidelity failed for at "
                "least one Krylov direction",
                "reason=fidelity was fine",
            ),
            STABLE.replace("private_accepted=0", "private_accepted=1"),
            # Column/evaluation provenance: 12 centered columns need >= 24.
            SAMPLE.replace(
                "v54_jacobian_evaluations=24", "v54_jacobian_evaluations=23"
            ),
            # Missing or malformed per-block evidence.
            SAMPLE.replace(f" v54_fidelity_blocks={BLOCKS}", ""),
            SAMPLE.replace(BLOCKS, "(0,0,0,0,0)", 1),
            SAMPLE.replace(BLOCKS, "(0,0,0,0,0,-1)", 1),
        )
        for text in mutations:
            with self.subTest(text=text[:80]), self.assertRaises(ValueError):
                audit(text, expected_cells=2)

    def test_bad_block_is_not_credited_as_fidelity(self):
        bad = STABLE.replace(BLOCKS, "(9.000000000000e-01,0,0,0,0,0)", 1)
        self.assertEqual(audit(bad, expected_cells=2)["status"], "BLOCKED_JV_FIDELITY")

    def test_invalid_arguments(self):
        for cells in (0, -1, True, 2.0, "2"):
            with self.subTest(cells=cells), self.assertRaises((ValueError, TypeError)):
                audit(SAMPLE, expected_cells=cells)
        for limit in (0, -0.1, 0.6, True, "0.05", float("nan")):
            with self.subTest(limit=limit), self.assertRaises((ValueError, TypeError)):
                audit(SAMPLE, expected_cells=2, fidelity_limit=limit)
        with self.assertRaises((ValueError, TypeError)):
            audit(None, expected_cells=2)

    def test_cli_refuses_symlink_and_overwriting_log(self):
        with tempfile.TemporaryDirectory() as folder:
            root = Path(folder)
            log = root / "run.log"
            log.write_text(SAMPLE, encoding="utf-8")
            link = root / "link.log"
            link.symlink_to(log)
            self.assertEqual(main(["--log", str(link), "--cells", "2"]), 3)
            self.assertEqual(
                main(["--log", str(log), "--cells", "2", "--output", str(log)]), 3
            )
            self.assertEqual(log.read_text(encoding="utf-8"), SAMPLE)
            out = root / "out.json"
            self.assertEqual(
                main(["--log", str(log), "--cells", "2", "--output", str(out)]), 0
            )
            self.assertIn("BLOCKED_JV_FIDELITY", out.read_text())


if __name__ == "__main__":
    unittest.main()
