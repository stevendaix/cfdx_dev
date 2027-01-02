import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts"))
from audit_v58_branches import parse_lines


def sample():
    # Exact producer form: roundoff_limited before flux_crossings, doubles
    # in scientific notation, one kink face then two smooth top faces.
    lines = []
    for c in range(3):
        lines.append(
            f"FPHYS_BRANCH_V58 iteration=1 component={c} faces=634 ambiguous=1 "
            "effective_kinks=1 unresolved=0 inert=0 roundoff_limited=0 "
            "flux_crossings=1 sided=4.000000000000e-01 "
            "halving=1.000000000000e-07 certifiable=0 "
            "native_rc_reclosure_at_offsets=0 physical_qualified=0 committed=0"
        )
        faces = (
            (0, "2.000000000000e+00", "5.000000000000e+00", "6.000000000000e-01", 1),
            (1, "1.000000000000e+00", "1.000000000000e+00", "0.000000000000e+00", 0),
            (2, "1.000000000000e+00", "1.000000000000e+00", "0.000000000000e+00", 0),
        )
        for f, right, left, sided, kink in faces:
            lines.append(
                f"FPHYS_BRANCH_FACE_V58 iteration=1 component={c} "
                f"face={f} owner={f} neighbour={f + 1} "
                "phi=0.000000000000e+00 dphi=1.000000000000e+00 "
                f"right={right} left={left} sided={sided} "
                f"halving=0.000000000000e+00 kink={kink} unresolved=0 "
                "native_rc_reclosure_at_offsets=0 physical_qualified=0 committed=0"
            )
    return lines


class TestV58Proof(unittest.TestCase):
    def test_negative_certificate(self):
        result = parse_lines(sample())
        self.assertEqual(result["effective_kinks"], 3)
        self.assertFalse(result["global_newton_qualified"])

    def test_missing_component(self):
        with self.assertRaises(ValueError):
            parse_lines(sample()[:4])

    def test_duplicate_group(self):
        with self.assertRaises(ValueError):
            parse_lines(sample() + sample()[:1])

    def test_forged_qualification(self):
        with self.assertRaises(ValueError):
            parse_lines(
                [
                    x.replace("physical_qualified=0", "physical_qualified=1")
                    for x in sample()
                ]
            )

    def test_wrong_rc_claim(self):
        with self.assertRaises(ValueError):
            parse_lines(
                [
                    x.replace(
                        "native_rc_reclosure_at_offsets=0",
                        "native_rc_reclosure_at_offsets=1",
                    )
                    for x in sample()
                ]
            )

    def test_unreal_certificate(self):
        with self.assertRaises(ValueError):
            parse_lines([x.replace("certifiable=0", "certifiable=1") for x in sample()])

    def test_truncated_face_detail(self):
        with self.assertRaises(ValueError):
            parse_lines(sample()[:-1])

    def test_nonfinite(self):
        with self.assertRaises(ValueError):
            parse_lines(
                [x.replace("sided=4.000000000000e-01", "sided=nan") for x in sample()]
            )


if __name__ == "__main__":
    unittest.main()
