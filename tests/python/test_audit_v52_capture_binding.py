"""Independent exact CSR/text fixture, no physical solver qualification."""

import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts"))
from audit_v52_six_schur import audit
from test_audit_v52_six_schur_validation import CampaignFixture, sha256


class CaptureBinding(CampaignFixture):
    def test_consistent_valid_capture(self):
        self.assertEqual(audit(self.campaign)["status"], "COMPARABLE_4N_ONLY")

    def corrupt_all(self, key, mutate):
        for item in self.campaign["results"]:
            entry = item["operator_capture"][key]
            p = Path(entry["path"])
            p.write_text(mutate(p.read_text()), encoding="ascii")
            entry["sha256"] = sha256(p)

    def test_rehashed_wrong_coefficients_refused(self):
        self.corrupt_all("A", lambda s: s.replace("1 1 1\n", "1 1 2\n", 1))
        with self.assertRaises(ValueError):
            audit(self.campaign)

    def test_wrong_vector_refused(self):
        self.corrupt_all("b", lambda s: s.replace("\n0\n", "\n1\n", 1))
        with self.assertRaises(ValueError):
            audit(self.campaign)

    def test_signed_zero_erase_refused(self):
        self.corrupt_all("x0", lambda s: s.replace("\n-0\n", "\n0\n", 1))
        with self.assertRaises(ValueError):
            audit(self.campaign)

    def test_wrong_dimension_refused(self):
        self.corrupt_all("A", lambda s: s.replace("400 400 400", "399 399 400", 1))
        with self.assertRaises(ValueError):
            audit(self.campaign)

    def test_duplicate_coordinate_refused(self):
        self.corrupt_all("A", lambda s: s.replace("2 2 1\n", "1 1 1\n", 1))
        with self.assertRaises(ValueError):
            audit(self.campaign)

    def test_underflow_nonzero_refused(self):
        # Prior float conversion can turn a nonzero textual coefficient into
        # the same stored zero as the native fingerprint.
        self.corrupt_all("b", lambda s: s.replace("\n0\n", "\n1e-400\n", 1))
        with self.assertRaises(ValueError):
            audit(self.campaign)


if __name__ == "__main__":
    unittest.main()
