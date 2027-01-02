import unittest

from scripts.analyze_bfs_causal_v64 import parse

SUMMARY = (
    "BFS_CAUSAL_V64 iteration=1 retry=0 cells=152 flow_changed=1 "
    "sst_changed=1 relative_flow_delta=1.000000000000e-02 "
    "relative_sst_delta=2.000000000000e-02 "
    "recomposition_error=1.000000000000e-12 rc00=1.000000000000e-15 "
    "rc10=1.000000000000e-15 rc01=1.000000000000e-15 "
    "rc11=1.000000000000e-15 phi_flow=1.000000000000e-01 "
    "phi_sst=1.000000000000e-02 phi_interaction=2.000000000000e-02 "
    "phi_interaction_face=5 nut_flow=1.000000000000e-03 "
    "nut_sst=3.000000000000e-03 nut_interaction=2.000000000000e-03 "
    "nut_interaction_cell=1 qualified=0 committed=0 "
    "four_corners_reassembled=1"
)


def lines():
    return "\n".join(
        [SUMMARY]
        + [
            f"BFS_CAUSAL_BLOCK_V64 iteration=1 block={i} "
            f"raw00=1.000000000000e+00 raw10=8.000000000000e-01 "
            f"raw01=1.100000000000e+00 raw11=9.000000000000e-01 "
            f"flow_only_delta=2.000000000000e-01 "
            f"sst_only_delta=1.000000000000e-01 "
            f"interaction=5.000000000000e-02 "
            f"interaction_relative=4.545454545455e-02 "
            f"worst_after_cell={i} worst_interaction_cell={i} "
            f"qualified=0 committed=0"
            for i in range(6)
        ]
    )


class TestBfsCausalV64(unittest.TestCase):
    def test_six_valid(self):
        d = parse(lines())
        self.assertEqual(len(d["iterations"][0]["blocks"]), 6)
        self.assertFalse(d["physical_qualification"])

    def test_missing(self):
        with self.assertRaises(ValueError):
            parse("")

    def test_truncated_block(self):
        with self.assertRaises(ValueError):
            parse(lines().rsplit("\n", 1)[0])

    def test_forged_commit(self):
        with self.assertRaises(ValueError):
            parse(lines().replace("qualified=0", "qualified=1"))

    def test_unclosed_rc(self):
        with self.assertRaises(ValueError):
            parse(lines().replace("rc11=1.000000000000e-15", "rc11=1.000000000000e-05"))

    def test_nonfinite(self):
        with self.assertRaises(ValueError):
            parse(lines().replace("interaction=5.000000000000e-02", "interaction=nan"))

    def test_wrong_cell(self):
        with self.assertRaises(ValueError):
            parse(lines().replace("worst_after_cell=0", "worst_after_cell=152"))

    def test_spurious_block(self):
        with self.assertRaises(ValueError):
            parse(lines() + "\n" + lines().splitlines()[-1])


if __name__ == "__main__":
    unittest.main()
