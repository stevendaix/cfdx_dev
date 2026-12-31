import tempfile
import unittest
from pathlib import Path

from scripts.plot_bfs_sst_v82 import parse_private_cycle
from tests.python.test_plot_bfs_sst_v82_validation import log_text


class TestEvidenceV82(unittest.TestCase):
    def make(self, *, v82=True, alter=None):
        # Exact producer-shaped records (see the validation test).
        body = log_text(implicit=v82)
        if alter:
            body = alter(body)
        f = Path(self.tmp.name) / ("v82.log" if v82 else "baseline.log")
        f.write_text(body)
        return f

    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()

    def tearDown(self):
        self.tmp.cleanup()

    def test_synthetic_valid_but_not_physical(self):
        r = parse_private_cycle(self.make(), implicit=True)
        self.assertEqual(r["sst_committed"], 0)
        self.assertEqual(r["updates"][0]["selected"], "picard_full")
        self.assertEqual(
            parse_private_cycle(self.make(v82=False))["sst_iterations"], 10
        )

    def reject(self, alter):
        with self.assertRaises(ValueError):
            parse_private_cycle(self.make(alter=alter), implicit=True)

    def test_no_false_commit(self):
        self.reject(lambda s: s.replace("committed=0", "committed=1"))

    def test_no_lax_threshold(self):
        self.reject(lambda s: s.replace("target=1e-08", "target=1e-05"))

    def test_no_pressure_failure(self):
        self.reject(
            lambda s: s.replace("8.8700000000000000e-14", "1.0000000000000000e-04")
        )

    def test_no_missing_end(self):
        self.reject(lambda s: s.replace("phase=SST_TRANSPORT_END", "phase=NEVER"))

    def test_no_false_candidate_certificate(self):
        self.reject(lambda s: s.replace("physical_qualified=0", "physical_qualified=1"))

    def test_no_false_merit_descent(self):
        self.reject(
            lambda s: s.replace(
                "new_merit=1.00000000000e+00", "new_merit=5.00000000000e+02"
            )
        )

    def test_no_nonfinite(self):
        self.reject(
            lambda s: s.replace(
                "omega_local_relative=1.200000000e+00", "omega_local_relative=nan", 1
            )
        )

    def test_no_wrong_budget(self):
        self.reject(lambda s: s.replace("budget=10", "budget=200"))

    def test_no_missing_v82_evidence(self):
        with self.assertRaises(ValueError):
            parse_private_cycle(self.make(v82=False), implicit=True)


if __name__ == "__main__":
    unittest.main()
