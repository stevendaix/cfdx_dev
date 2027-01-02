"""Real V37-generated HDF5 files; synthetic log and capture, not qualification."""

import json
import sys
import unittest
from pathlib import Path

import h5py

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts"))
from audit_v52_six_schur import audit, main
from run_bfs_six_schur_v37 import prepare_cases
from test_audit_v52_six_schur_validation import (
    CampaignFixture,
    fixture_capture,
    log_text,
    sha256,
)


class ActualCaseIdentity(CampaignFixture):
    def setUp(self):
        super().setUp()
        actual = prepare_cases(
            self.root / "generated",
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
        self.campaign["cases"] = actual["cases"]
        self.campaign["common_physical_sha256"] = actual["common_physical_sha256"]
        rows = 4 * actual["cases"]["pcd"]["n_cells"]
        fp, contents = fixture_capture(rows)
        for i, item in enumerate(self.campaign["results"]):
            item["operator_fingerprint_v40"] = dict(fp)
            self.rewrite_log(self.campaign, i, log_text(item["schur"], fp=fp))
            for key, entry in item["operator_capture"].items():
                path = Path(entry["path"])
                path.write_text(contents[key], encoding="utf-8")
                entry["sha256"] = sha256(path)

    def test_exact_native_cases_accepted(self):
        result = audit(self.mutated())
        self.assertTrue(result["same_physical_HDF5"])
        self.assertFalse(result["physically_qualified"])

    def test_absent_original_refused(self):
        Path(self.campaign["cases"]["pcd"]["case"]).unlink()
        with self.assertRaises(ValueError):
            audit(self.mutated())

    def test_changed_original_refused(self):
        with h5py.File(self.campaign["cases"]["pcd"]["case"], "r+") as data:
            data.attrs["n_cells"] = str(int(data.attrs["n_cells"]) + 1)
        with self.assertRaises(ValueError):
            audit(self.mutated())

    def test_rebound_original_refused(self):
        self.campaign["cases"]["pcd"]["case"] = self.campaign["cases"]["lsc"]["case"]
        # Distinct path with the wrong Schur file, not just duplicate path.
        rebound = self.root / "rebound.h5"
        rebound.write_bytes(Path(self.campaign["cases"]["lsc"]["case"]).read_bytes())
        self.campaign["cases"]["pcd"]["case"] = str(rebound)
        with self.assertRaises(ValueError):
            audit(self.mutated())

    def test_output_must_not_overwrite_case_evidence(self):
        campaign = self.root / "campaign.json"
        campaign.write_text(json.dumps(self.campaign), encoding="utf-8")
        target = Path(self.campaign["cases"]["pcd"]["case"])
        before = target.read_bytes()
        self.assertEqual(
            main(["--campaign", str(campaign), "--output", str(target)]), 3
        )
        self.assertEqual(target.read_bytes(), before)

    def test_malformed_original_refused(self):
        Path(self.campaign["cases"]["pcd"]["case"]).write_bytes(b"not an HDF5 file")
        with self.assertRaises(ValueError):
            audit(self.mutated())


if __name__ == "__main__":
    unittest.main()
