"""Small tests of the research residual and endpoint, independent of CI."""
from pathlib import Path
import tempfile
import unittest

import numpy as np

from solve import SignedAD


class SignedContinuationTests(unittest.TestCase):
    def test_three_roots_and_exact_endpoint(self):
        n = 8
        centre = 3 + 3*n + 3*n*n
        neighbours = centre + np.array([-1, 1, -n, n, -n*n, n*n])
        h_original = 2/127
        h = 2/(n-1)
        with tempfile.TemporaryDirectory() as directory:
            prefix = str(Path(directory) / "witness")
            kind = np.ones(n**3, dtype=np.uint8)
            kind[centre] = 0
            values = np.ones(n**3)
            values[neighbours] = np.array([
                .69606031994356499, .69654215926280594,
                .70986975491477056, .71577899259395295,
                .69606031994356499, .69654215926280616,
            ]) / h_original * h
            values[centre] = .7058307992414128 / h_original * h
            values.tofile(prefix + ".initial")
            kind.tofile(prefix + ".mask")
            p = SignedAD(n, prefix)
            for root in [.7058307992414128, .711122812391594, .7157588113105173]:
                q = p.q.copy()
                q[centre] = root / h_original
                p.homotopy = "normalization"
                p.smooth_ratio = 0.0
                expected = p.residual(q, 0)
                self.assertLess(float(np.max(np.abs(expected))), 1e-10)
                p.homotopy = "godunov"
                p.smooth_ratio = .05
                p.smooth_godunov = True
                np.testing.assert_array_equal(p.residual(q, 0), expected)
    def test_reject_outer_active_row(self):
        n = 8
        with tempfile.TemporaryDirectory() as directory:
            prefix = str(Path(directory) / "bad")
            np.ones(n**3).tofile(prefix + ".initial")
            kind = np.ones(n**3, dtype=np.uint8)
            kind[0] = 0
            kind.tofile(prefix + ".mask")
            with self.assertRaisesRegex(ValueError, "interior"):
                SignedAD(n, prefix)

if __name__ == "__main__":
    unittest.main()
