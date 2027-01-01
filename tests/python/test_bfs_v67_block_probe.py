import unittest

from scripts.audit_bfs_v67_block_probe import FRACTIONS, RETRIES, audit


def fake_log():
    """Producer-form fragment: iteration 23, retries 0..10, all rejected.

    Per retry the nine block probes (retries 0/4/8/10) and, at retry 0,
    the eleven full-six rows precede the full V65 trial row.
    """
    parts = []
    for retry in range(11):
        beta = 2.0 ** (-retry)
        if retry in RETRIES:
            for k, w in FRACTIONS:
                ratio = 0.99 if w < 0.75 else 0.998
                growth = 1.1 if k < 1.0 else 2.0
                parts.append(
                    f"BFS_BLOCK_COUNTERFACTUAL_V67 iteration=23 retry={retry:d} beta={beta:.12e} "
                    f"k_fraction={k:.12e} omega_fraction={w:.12e} merit_ratio={ratio:.12e} "
                    f"largest_growth={growth:.12e} worst_block=5 "
                    f"joint_ok={int(growth <= 1.2):d} monotone_ok={int(ratio <= 0.995):d} "
                    f"original_guards_ok={int(growth <= 1.2 and ratio <= 0.995):d} "
                    f"armijo_reference={1.0 - 0.005 * beta:.12e} "
                    "counterfactual=1 transport_solved=0 committed=0 qualified=0"
                )
        if retry == 0:
            # Full-six counterfactual sequence from the same retry-zero
            # full trial; alpha=1 reproduces that trial (ratio/growth).
            for power in range(11):
                alpha = 2.0 ** (-power)
                ratio = 0.98 if power == 1 else 0.999
                growth = 1.1
                if power == 0:
                    ratio = 0.99
                    growth = 2.0
                parts.append(
                    f"BFS_FULL_SIX_COUNTERFACTUAL_V67 iteration=23 retry=0 "
                    f"alpha={alpha:.12e} merit_ratio={ratio:.12e} largest_growth={growth:.12e} "
                    f"worst_block=5 joint_ok={int(growth <= 1.2):d} "
                    f"monotone_ok={int(ratio <= 0.995):d} "
                    f"original_guards_ok={int(growth <= 1.2 and ratio <= 0.995):d} "
                    "counterfactual=1 carrier_sole_beta=0 committed=0 qualified=0"
                )
        ratio = 0.99
        growth = 2.0
        parts.append(
            f"GLOBAL_SAME_OPERATOR_TRIAL_V65 iteration=23 retry={retry:d} "
            f"beta={beta:.12e} baseline=0 old_merit={2.0:.12e} "
            f"trial_merit={2.0 * ratio:.12e} ratio={ratio:.12e} "
            f"largest_growth={growth:.12e} worst_block=5 "
            f"joint_ok={int(growth <= 1.2):d} monotone_ok={int(ratio <= 0.995):d} "
            f"accepted={int(growth <= 1.2 and ratio <= 0.995):d} "
            f"old_rc_gap={1e-14:.12e} trial_rc_gap={1e-14:.12e} "
            f"old_div_gap={1e-15:.12e} trial_div_gap={1e-15:.12e} "
            f"old_authoritative_phi_gap={1e-3:.12e} "
            f"trial_authoritative_phi_gap={2e-3:.12e} "
            "same_state_operator=1 qualified=0 committed=0"
        )
    return "\n".join(parts)


class ProbeEvidence(unittest.TestCase):
    def test_complete(self):
        evidence = audit(fake_log())
        self.assertEqual(evidence["counterfactual_count"], 36)
        self.assertEqual(evidence["full_six_count"], 11)
        self.assertFalse(evidence["physical_qualification"])
        self.assertGreater(evidence["would_pass_historical_gates"], 0)

    def test_missing(self):
        with self.assertRaises(ValueError):
            audit("\n".join(fake_log().splitlines()[:-1]))

    def test_duplicate(self):
        t = fake_log()
        with self.assertRaises(ValueError):
            audit(t + "\n" + t.splitlines()[1])

    def test_falsified_commit(self):
        with self.assertRaises(ValueError):
            audit(fake_log().replace("committed=0", "committed=1", 1))

    def test_altered_gate(self):
        with self.assertRaises(ValueError):
            audit(fake_log().replace("original_guards_ok=1", "original_guards_ok=0", 1))

    def test_bad_reference(self):
        with self.assertRaises(ValueError):
            audit(
                fake_log().replace(
                    "armijo_reference=9.950000000000e-01",
                    "armijo_reference=9.000000000000e-01",
                    1,
                )
            )


if __name__ == "__main__":
    unittest.main()
