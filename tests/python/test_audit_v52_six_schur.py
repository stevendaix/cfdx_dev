"""Reproducible six-Schur audit contract; synthetic matrices, not BFS evidence."""

from __future__ import annotations

import copy
import json
import sys
import tempfile
import unittest
from pathlib import Path

import h5py

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts"))
from audit_v52_six_schur import audit, file_sha256
from bfs_schur_fingerprint_v40 import parse_fingerprint
from run_bfs_six_schur_v37 import SCHUR_MODELS, prepare_cases


class TestSixSchurAudit(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.folder = Path(self.temp.name)
        self.campaign = prepare_cases(
            self.folder / "work",
            iterations=1,
            reference_case=None,
            upstream=4,
            downstream=12,
            ny=10,
            step_cells=2,
            wall_stretch=0.0,
            capture_operator=True,
            fingerprint_v40=True,
        )
        self.rows = 4 * self.campaign["cases"]["pcd"]["n_cells"]
        self.fp = (
            "COUPLED_MATRIX_FINGERPRINT_V40 A=d28573f8265d42c5 "
            f"b=1183befc0b2ecc2f x0=1183befc0b2ecc2f rows={self.rows} "
            f"nnz={self.rows} fnv64_not_sha256=1 physical_converged=0\n"
        )
        self.campaign["results"] = []
        for method in SCHUR_MODELS:
            capture = {}
            for name in ("A", "b", "x0"):
                path = self.folder / f"{method}_{name}.mtx"
                if name == "A":
                    contents = (
                        "%%MatrixMarket matrix coordinate real general\n"
                        f"{self.rows} {self.rows} {self.rows}\n"
                        + "".join(f"{i} {i} 1\n" for i in range(1, self.rows + 1))
                    )
                else:
                    contents = (
                        "%%MatrixMarket matrix array real general\n"
                        f"{self.rows} 1\n" + "0\n" * self.rows
                    )
                path.write_text(contents, encoding="utf-8")
                capture[name] = {"path": str(path), "sha256": file_sha256(path)}
            log = self.folder / f"{method}.log"
            log.write_text(self.fp, encoding="utf-8")
            self.campaign["results"].append(
                {
                    "schur": method,
                    "operator_capture": capture,
                    "operator_fingerprint_v40": parse_fingerprint(self.fp),
                    "log": str(log),
                    "log_sha256": file_sha256(log),
                }
            )

    def test_equal_negative_campaign_is_comparable_not_physically_qualified(self):
        result = audit(self.campaign)
        self.assertEqual(result["status"], "COMPARABLE_4N_ONLY")
        self.assertFalse(result["physically_qualified"])
        self.assertFalse(result["globalized_6N_preconditioners_compared"])

    def test_nonlinear_report_is_not_proof_without_returned_state(self):
        item = self.campaign["results"][0]
        item["nonlinear_convergence_proven"] = True
        item["exit_code"] = 0
        item["run_dir"] = str(self.folder / "empty-run")
        result = audit(self.campaign)
        row = next(r for r in result["methods"] if r["schur"] == item["schur"])
        self.assertFalse(row["nonlinear_converged"])
        self.assertTrue(row["nonlinear_convergence_reported"])
        self.assertFalse(result["physically_qualified"])
        self.assertEqual(result["status"], "COMPARABLE_4N_ONLY")

    def test_nonlinear_report_without_run_dir_is_unverified(self):
        item = self.campaign["results"][0]
        item["nonlinear_convergence_proven"] = True
        row = next(
            r for r in audit(self.campaign)["methods"] if r["schur"] == item["schur"]
        )
        self.assertFalse(row["nonlinear_converged"])
        self.assertTrue(row["nonlinear_convergence_reported"])

    def test_nonlinear_report_rechecked_against_synthetic_returned_state(self):
        item = self.campaign["results"][0]
        method = item["schur"]
        directory = self.folder / "returned-state"
        directory.mkdir()
        item.update(
            nonlinear_convergence_proven=True, exit_code=0, run_dir=str(directory)
        )
        summary = {
            "format": "CFDX-EXECUTION",
            "process_exit_code": 0,
            "converged": True,
        }
        certificate = {
            "evaluated": True,
            "algorithm": "coupled",
            "schur": method,
            **dict.fromkeys(
                (
                    "sst",
                    "sst_transport_committed",
                    "bounded",
                    "all_finite",
                    "converged",
                ),
                True,
            ),
            **dict.fromkeys(
                (
                    "momentum_global_relative",
                    "momentum_max_active_component_relative",
                    "continuity",
                    "k",
                    "omega",
                    "eddy_viscosity_closure",
                    "merit",
                ),
                0.0,
            ),
            "momentum_component_relative": [0.0, 0.0, 0.0],
        }
        history = {
            "format": "CFDX-CONVERGENCE",
            "converged": True,
            "iterations": 1,
            "linear_plan": {
                "coupled": {
                    "resolved": True,
                    "krylov": "fgmres",
                    "preconditioner": "coupled_block_schur",
                },
                "schur_resolved": True,
                "requested_schur": method,
                "resolved_schur": method,
            },
            "history": [
                {
                    "iteration": 1,
                    "full_order_eligible": True,
                    "high_order_fraction": 1,
                    "global_nonlinear_v8": certificate,
                    "mass_normalized_imbalance": 0.0,
                }
            ],
        }
        (directory / "execution.json").write_text(json.dumps(summary))
        (directory / "convergence.json").write_text(json.dumps(history))
        result = audit(self.campaign)
        row = next(r for r in result["methods"] if r["schur"] == method)
        self.assertTrue(row["nonlinear_converged"])
        self.assertFalse(result["physically_qualified"])
        # A stale successful summary does not mask an invalid returned-state certificate.
        certificate["sst_transport_committed"] = False
        (directory / "convergence.json").write_text(json.dumps(history))
        row = next(r for r in audit(self.campaign)["methods"] if r["schur"] == method)
        self.assertFalse(row["nonlinear_converged"])
        self.assertTrue(row["nonlinear_convergence_reported"])

    def test_missing_physical_identity_refused(self):
        for case in self.campaign["cases"].values():
            case.pop("physical_sha256")
        with self.assertRaises(ValueError):
            audit(self.campaign)

    def test_absent_physical_files_refused(self):
        for case in self.campaign["cases"].values():
            Path(case["case"]).unlink()
        with self.assertRaises(ValueError):
            audit(self.campaign)

    def test_changed_physical_case_refused(self):
        with h5py.File(self.campaign["cases"]["pcd"]["case"], "r+") as data:
            data.attrs["n_cells"] = str(int(data.attrs["n_cells"]) + 1)
        with self.assertRaises(ValueError):
            audit(self.campaign)

    def test_rebound_case_from_other_method_refused(self):
        self.campaign["cases"]["pcd"]["case"] = self.campaign["cases"]["lsc"]["case"]
        with self.assertRaises(ValueError):
            audit(self.campaign)

    def test_missing_log_fingerprint_refused(self):
        item = self.campaign["results"][0]
        path = Path(item["log"])
        path.write_text("No operator captured\n", encoding="utf-8")
        item["log_sha256"] = file_sha256(path)
        with self.assertRaises(ValueError):
            audit(self.campaign)

    def test_stale_log_fingerprint_refused(self):
        item = self.campaign["results"][0]
        path = Path(item["log"])
        path.write_text(self.fp.replace("A=d285", "A=abcd"), encoding="utf-8")
        item["log_sha256"] = file_sha256(path)
        with self.assertRaises(ValueError):
            audit(self.campaign)

    def test_wrong_4n_matrix_dimension_refused(self):
        for item in self.campaign["results"]:
            p = Path(item["operator_capture"]["A"]["path"])
            p.write_text(
                "%%MatrixMarket matrix coordinate real general\n1 1 1\n1 1 1\n",
                encoding="utf-8",
            )
            item["operator_capture"]["A"]["sha256"] = file_sha256(p)
        with self.assertRaises(ValueError):
            audit(self.campaign)

    def test_incomplete_capture_refused(self):
        for item in self.campaign["results"]:
            p = Path(item["operator_capture"]["b"]["path"])
            p.write_text(
                f"%%MatrixMarket matrix array real general\n{self.rows} 1\n0\n",
                encoding="utf-8",
            )
            item["operator_capture"]["b"]["sha256"] = file_sha256(p)
        with self.assertRaises(ValueError):
            audit(self.campaign)

    def test_nonfinite_capture_refused(self):
        for item in self.campaign["results"]:
            p = Path(item["operator_capture"]["x0"]["path"])
            p.write_text(p.read_text().replace("\n0\n", "\nnan\n", 1), encoding="utf-8")
            item["operator_capture"]["x0"]["sha256"] = file_sha256(p)
        with self.assertRaises(ValueError):
            audit(self.campaign)

    def test_duplicate_matrix_entry_refused(self):
        for item in self.campaign["results"]:
            p = Path(item["operator_capture"]["A"]["path"])
            p.write_text(
                p.read_text().replace("2 2 1\n", "1 1 1\n", 1), encoding="utf-8"
            )
            item["operator_capture"]["A"]["sha256"] = file_sha256(p)
        with self.assertRaises(ValueError):
            audit(self.campaign)

    def test_capture_changes_remain_incomparable(self):
        item = self.campaign["results"][0]
        entry = item["operator_capture"]["b"]
        p = Path(entry["path"])
        p.write_text(p.read_text().replace("\n0\n", "\n1\n", 1), encoding="utf-8")
        entry["sha256"] = file_sha256(p)
        with self.assertRaises(ValueError):
            audit(self.campaign)
        updated = self.fp.replace("b=1183befc0b2ecc2f", "b=3322034140afaa2e")
        log = Path(item["log"])
        log.write_text(updated, encoding="utf-8")
        item["log_sha256"] = file_sha256(log)
        item["operator_fingerprint_v40"] = parse_fingerprint(updated)
        self.assertEqual(audit(self.campaign)["status"], "INCOMPARABLE_OR_INCOMPLETE")

    def test_unavailable_capture_never_comparable(self):
        incomplete = copy.deepcopy(self.campaign)
        incomplete["results"][0].pop("operator_capture")
        self.assertEqual(
            audit(incomplete, require_captures=False)["status"],
            "INCOMPARABLE_OR_INCOMPLETE",
        )


if __name__ == "__main__":
    unittest.main()
