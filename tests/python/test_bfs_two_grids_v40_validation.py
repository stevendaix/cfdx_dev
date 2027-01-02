from __future__ import annotations

import copy
import json
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts"))
from generate_th03_bfs_case import SCHUR_MODELS
from qualify_bfs_two_grids_v40 import compile_report, main, read_pcd_csv

SHA = "a" * 64
CSV_HEADER = (
    "cell,sp_l2,fp_l2,kp_l2,fp_best_multiplier,kp_best_multiplier,"
    "fp_scaled_shape_defect,kp_scaled_shape_defect,sp_nonzeros,"
    "fp_nonzeros,gauge_like"
)


def fake(cells):
    """Producer-conforming campaign (run_bfs_six_schur_v37.py)."""
    cases = {
        x: {
            "schur": x,
            "preconditioner": "coupled_block_schur",
            "n_cells": cells,
            "n_faces": cells * 3,
            "physical_sha256": SHA,
        }
        for x in SCHUR_MODELS
    }
    results = [
        {
            "schur": x,
            "requested_pc": "coupled_block_schur",
            "execution": "TIMEOUT_INCOMPLETE",
            "exit_code": None,
            "nonlinear_convergence_proven": False,
            "operator_fingerprint_v40": None,
            "first_blocker": {"first_blocker": "KRYLOV_SCHUR_RUNNING_TIMEOUT"},
            "wall_seconds": 1.0,
            "physical_validation": "NOT_QUALIFIED",
        }
        for x in SCHUR_MODELS
    ]
    return {
        "format": "CFDX-BFS-SIX-SCHUR-COMMON-INPUT/V37",
        "source_kind": "GENERATED_UNIFORM_INLET_DEBUG_NOT_NASA",
        "identical_physical_inputs": True,
        "common_physical_sha256": SHA,
        "operator_capture_requested": False,
        "operator_fingerprint_v40_requested": False,
        "cases": cases,
        "results": results,
        "all_six_nonlinear_converged": False,
        "all_six_identical_original_operator": None,
    }


def capture(cells):
    return {
        "A": "0123456789abcdef",
        "b": "fedcba9876543210",
        "x0": "0011223344556677",
        "rows": 4 * cells,
        "nnz": 12345,
        "hash_algorithm": "FNV64_NOT_CRYPTOGRAPHIC",
    }


def csv_row(cell, defect="0.5", **overrides):
    fields = {
        "cell": str(cell),
        "sp_l2": "2",
        "fp_l2": "1",
        "kp_l2": "1",
        "fp_best_multiplier": "0.5",
        "kp_best_multiplier": "0.25",
        "fp_scaled_shape_defect": defect,
        "kp_scaled_shape_defect": "0.1",
        "sp_nonzeros": "3",
        "fp_nonzeros": "2",
        "gauge_like": "0",
    }
    fields.update(overrides)
    return ",".join(fields[name] for name in CSV_HEADER.split(","))


class TestNominal(unittest.TestCase):
    def test_all_converged_still_not_nasa_qualified(self):
        campaigns = []
        for cells in (712, 20540):
            data = fake(cells)
            for result in data["results"]:
                result.update(
                    execution="EXIT_ZERO",
                    exit_code=0,
                    nonlinear_convergence_proven=True,
                    operator_fingerprint_v40=capture(cells),
                )
            data["operator_fingerprint_v40_requested"] = True
            data["operator_fingerprint_v40_comparison"] = {
                "all_six_present": True,
                "all_six_original_operators_fingerprinted": True,
                "all_six_same_A_b_x0_fingerprint": True,
                "identity_is_cryptographic_proof": False,
                "nonlinear_convergence_implied": False,
            }
            data["all_six_nonlinear_converged"] = True
            campaigns.append(data)
        report = compile_report(*campaigns)
        self.assertTrue(report["all_twelve_outer_converged"])
        self.assertFalse(report["nasa_validation_qualified"])
        self.assertTrue(report["grid_712"]["all_six_same_frozen_A_b_x0_FNV64"])
        self.assertTrue(
            all(
                row["system_fingerprint_present"]
                for row in report["grid_712"]["schur_results"]
            )
        )

    def test_full_capture_equal_hashes_credited(self):
        data = fake(712)
        data["operator_capture_requested"] = True
        data["all_six_original_operators_captured"] = True
        data["all_six_identical_original_operator"] = True
        for result in data["results"]:
            result["full_operator_captured"] = True
            result["operator_capture"] = {
                key: {"path": f"{key}.mtx", "sha256": SHA} for key in ("A", "b", "x0")
            }
        report = compile_report(data, fake(20540))
        self.assertTrue(report["grid_712"]["full_matrix_capture_equal"])

    def test_pcd_csv_nominal_and_integration(self):
        with tempfile.TemporaryDirectory() as tmp:
            small = Path(tmp) / "small.csv"
            small.write_text(
                CSV_HEADER
                + "\n"
                + "\n".join([csv_row(0, "0.1"), csv_row(1, "0.9"), csv_row(2, "0.5")])
                + "\n"
            )
            summary = read_pcd_csv(small, 3)
            self.assertEqual(summary["cells"], 3)
            self.assertEqual(summary["median_shape_defect"], 0.5)
            self.assertEqual(summary["worst_cell"], 1)
            big = Path(tmp) / "big.csv"
            big.write_text(
                CSV_HEADER
                + "\n"
                + "\n".join(csv_row(i, "0.25") for i in range(712))
                + "\n"
            )
            report = compile_report(fake(712), fake(20540), pc_first=big)
            self.assertEqual(report["grid_712"]["pcd_schur_row_fit"]["cells"], 712)


class TestCampaignFailsClosed(unittest.TestCase):
    def assert_bad(self, mutate):
        data = fake(712)
        mutate(data)
        with self.assertRaises(ValueError):
            compile_report(data, fake(20540))

    def test_identity_and_case_contract(self):
        mutations = [
            lambda d: d.update(identical_physical_inputs="false"),
            lambda d: d.update(identical_physical_inputs=1),
            lambda d: d.update(format="OTHER"),
            lambda d: d.update(source_kind="GENERATED"),
            lambda d: d.update(common_physical_sha256="b" * 64),
            lambda d: d["cases"].update(extra=copy.deepcopy(d["cases"]["pcd"])),
            lambda d: d["cases"]["lsc"].update(schur="pcd"),
            lambda d: d["cases"]["lsc"].update(preconditioner="auto"),
            lambda d: d["cases"]["lsc"].update(n_cells=999),
            lambda d: d["cases"]["lsc"].update(n_cells=712.0),
            lambda d: d["cases"]["lsc"].update(n_cells="712"),
            lambda d: d["cases"]["lsc"].update(n_faces=1),
            lambda d: d["cases"]["lsc"].update(n_faces=0),
            lambda d: d["cases"]["lsc"].update(n_faces="2136"),
            lambda d: [c.update(physical_sha256=None) for c in d["cases"].values()],
            lambda d: [c.update(physical_sha256="A" * 64) for c in d["cases"].values()],
            lambda d: d.update(cases=[]),
            lambda d: d.update(results=["pcd"] * 6),
        ]
        for mutate in mutations:
            with self.subTest(mutate=mutate):
                self.assert_bad(mutate)
        with self.assertRaises(ValueError):
            compile_report([], fake(20540))

    def test_convergence_claim_contract(self):
        def converged(d, **changes):
            for result in d["results"]:
                result.update(
                    execution="EXIT_ZERO",
                    exit_code=0,
                    nonlinear_convergence_proven=True,
                )
                result.update(changes)
            d["all_six_nonlinear_converged"] = True

        mutations = [
            lambda d: converged(d, nonlinear_convergence_proven="false"),
            lambda d: converged(d, nonlinear_convergence_proven=1),
            lambda d: converged(d, execution="FAILED"),
            lambda d: converged(d, exit_code=False),
            lambda d: converged(d, exit_code=None),
            lambda d: d["results"][0].update(execution="EXIT_ZERO"),
            lambda d: d["results"][0].update(execution="FAILED", exit_code=0),
            lambda d: d["results"][0].update(execution="DONE"),
            lambda d: d["results"][0].update(requested_pc="auto"),
            lambda d: d["results"][0].update(physical_validation="QUALIFIED"),
            lambda d: d["results"][0].update(wall_seconds=-1.0),
            lambda d: d["results"][0].update(wall_seconds="1.0"),
            lambda d: d["results"][0].update(wall_seconds=True),
            lambda d: d["results"][0].update(first_blocker=None),
            lambda d: d["results"][0].update(first_blocker="TIMEOUT"),
            lambda d: d["results"][0].update(first_blocker={}),
            lambda d: d.update(all_six_nonlinear_converged=True),
            lambda d: d.update(all_six_nonlinear_converged="false"),
        ]
        for mutate in mutations:
            with self.subTest(mutate=mutate):
                self.assert_bad(mutate)

    def test_fingerprint_and_capture_contract(self):
        def fingerprinted(d, value):
            d["operator_fingerprint_v40_requested"] = True
            for result in d["results"]:
                result["operator_fingerprint_v40"] = copy.deepcopy(value)

        mutations = [
            lambda d: fingerprinted(d, "x"),
            lambda d: fingerprinted(d, {}),
            # Valid capture, but of the other grid (4*20540 rows).
            lambda d: fingerprinted(d, capture(20540)),
            lambda d: d.update(
                operator_fingerprint_v40_requested=True,
                operator_fingerprint_v40_comparison={
                    "all_six_same_A_b_x0_fingerprint": True
                },
            ),
            lambda d: d.update(all_six_identical_original_operator="true"),
            lambda d: d.update(
                operator_capture_requested=True,
                all_six_original_operators_captured=False,
                all_six_identical_original_operator=True,
            ),
            lambda d: d.update(all_six_identical_original_operator=False),
        ]
        for mutate in mutations:
            with self.subTest(mutate=mutate):
                self.assert_bad(mutate)

        def differing_capture(d):
            d["operator_capture_requested"] = True
            d["all_six_original_operators_captured"] = True
            d["all_six_identical_original_operator"] = True
            for result in d["results"]:
                result["full_operator_captured"] = True
                result["operator_capture"] = {
                    key: {"path": f"{key}.mtx", "sha256": SHA}
                    for key in ("A", "b", "x0")
                }
            d["results"][-1]["operator_capture"]["A"]["sha256"] = "b" * 64

        self.assert_bad(differing_capture)


class TestPcdCsvFailsClosed(unittest.TestCase):
    def assert_bad_csv(self, text):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "pcd.csv"
            path.write_text(text)
            with self.assertRaises(ValueError):
                read_pcd_csv(path, 3)

    def test_malformed_csv(self):
        rows = [csv_row(0), csv_row(1), csv_row(2)]
        variants = [
            # Header: missing / extra / duplicate / reordered producer columns.
            "cell,fp_scaled_shape_defect,kp_scaled_shape_defect,gauge_like,"
            "fp_best_multiplier\n" + "\n".join(rows) + "\n",
            CSV_HEADER + ",extra\n" + "\n".join(r + ",1" for r in rows) + "\n",
            CSV_HEADER.replace("kp_l2", "fp_l2") + "\n" + "\n".join(rows) + "\n",
            # Unvalidated producer fields.
            CSV_HEADER
            + "\n"
            + "\n".join([csv_row(0, kp_scaled_shape_defect="nan"), *rows[1:]])
            + "\n",
            CSV_HEADER
            + "\n"
            + "\n".join([csv_row(0, kp_scaled_shape_defect="1.5"), *rows[1:]])
            + "\n",
            CSV_HEADER
            + "\n"
            + "\n".join([csv_row(0, gauge_like="2"), *rows[1:]])
            + "\n",
            CSV_HEADER
            + "\n"
            + "\n".join([csv_row(0, fp_best_multiplier="inf"), *rows[1:]])
            + "\n",
            CSV_HEADER
            + "\n"
            + "\n".join([csv_row(0, fp_best_multiplier="0_5"), *rows[1:]])
            + "\n",
            CSV_HEADER + "\n" + "\n".join([csv_row(0, sp_l2="0"), *rows[1:]]) + "\n",
            CSV_HEADER + "\n" + "\n".join([csv_row(0, fp_l2="-1"), *rows[1:]]) + "\n",
            CSV_HEADER
            + "\n"
            + "\n".join([csv_row(0, sp_nonzeros="0"), *rows[1:]])
            + "\n",
            CSV_HEADER
            + "\n"
            + "\n".join([csv_row(0, fp_nonzeros="4"), *rows[1:]])
            + "\n",
            CSV_HEADER
            + "\n"
            + "\n".join([csv_row(0, gauge_like="1"), *rows[1:]])
            + "\n",
            # Non-canonical numbers and row shape.
            CSV_HEADER + "\n" + "\n".join([csv_row("+0"), *rows[1:]]) + "\n",
            CSV_HEADER + "\n" + "\n".join([csv_row("00"), *rows[1:]]) + "\n",
            CSV_HEADER + "\n" + "\n".join([csv_row(0, "0.5_0"), *rows[1:]]) + "\n",
            CSV_HEADER + "\n" + "\n".join([rows[0] + ",extra", *rows[1:]]) + "\n",
            CSV_HEADER
            + "\n"
            + "\n".join([rows[0].rsplit(",", 1)[0], *rows[1:]])
            + "\n",
            CSV_HEADER + "\n" + "\n".join([rows[0], rows[0], rows[2]]) + "\n",
        ]
        for text in variants:
            with self.subTest(text=text[:80]):
                self.assert_bad_csv(text)


class TestMain(unittest.TestCase):
    def write_campaigns(self, tmp):
        first = Path(tmp) / "c712.json"
        second = Path(tmp) / "c20540.json"
        first.write_text(json.dumps(fake(712)))
        second.write_text(json.dumps(fake(20540)))
        return first, second

    def test_main_nominal_returns_two_and_writes_report(self):
        with tempfile.TemporaryDirectory() as tmp:
            first, second = self.write_campaigns(tmp)
            output = Path(tmp) / "report.json"
            code = main(
                [
                    "--campaign-712",
                    str(first),
                    "--campaign-20540",
                    str(second),
                    "--output",
                    str(output),
                ]
            )
            self.assertEqual(code, 2)
            self.assertFalse(
                json.loads(output.read_text())["nasa_validation_qualified"]
            )

    def test_main_refuses_to_overwrite_campaign_evidence(self):
        with tempfile.TemporaryDirectory() as tmp:
            first, second = self.write_campaigns(tmp)
            before = first.read_text()
            with self.assertRaises(SystemExit) as caught:
                main(
                    [
                        "--campaign-712",
                        str(first),
                        "--campaign-20540",
                        str(second),
                        "--output",
                        str(first),
                    ]
                )
            self.assertEqual(caught.exception.code, 3)
            self.assertEqual(first.read_text(), before)

    def test_main_rejects_duplicate_json_keys(self):
        with tempfile.TemporaryDirectory() as tmp:
            first, second = self.write_campaigns(tmp)
            payload = json.dumps(fake(712))
            first.write_text('{"identical_physical_inputs": false, ' + payload[1:])
            with self.assertRaises(SystemExit) as caught:
                main(
                    [
                        "--campaign-712",
                        str(first),
                        "--campaign-20540",
                        str(second),
                        "--output",
                        str(Path(tmp) / "report.json"),
                    ]
                )
            self.assertEqual(caught.exception.code, 3)

    def test_main_partial_symlink_does_not_truncate_target(self):
        with tempfile.TemporaryDirectory() as tmp:
            first, second = self.write_campaigns(tmp)
            victim = Path(tmp) / "victim.txt"
            victim.write_text("evidence")
            output = Path(tmp) / "report.json"
            Path(str(output) + ".partial").symlink_to(victim)
            code = main(
                [
                    "--campaign-712",
                    str(first),
                    "--campaign-20540",
                    str(second),
                    "--output",
                    str(output),
                ]
            )
            self.assertEqual(code, 2)
            self.assertEqual(victim.read_text(), "evidence")
            self.assertTrue(output.is_file())


if __name__ == "__main__":
    unittest.main()
