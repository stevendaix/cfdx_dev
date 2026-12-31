import unittest

from scripts.audit_bfs_v69_sst_rc_picard import audit
from tests.python.test_bfs_v69_sst_rc_picard_validation import (
    cycle_line,
    nominal_logs,
    sci,
)


class V69AuditTest(unittest.TestCase):
    def test_guard_and_replay(self):
        experimental, baseline = nominal_logs()
        result = audit(experimental, baseline, require_complete=True)
        self.assertEqual(len(result["probe_records"]), 6)
        self.assertTrue(result["private_cycle_evidence_complete"])
        self.assertFalse(result["qualified"])
        first = cycle_line(0, 1.0, 1)
        with self.assertRaises(ValueError):
            audit(
                experimental.replace(
                    first, first.replace("committed=0", "committed=1"), 1
                ),
                baseline,
            )
        with self.assertRaises(ValueError):
            audit(experimental.replace(first + "\n", "", 1), baseline, True)
        with self.assertRaises(ValueError):
            audit(
                experimental.replace(
                    f"omega_ratio={sci(0.2)}", f"omega_ratio={sci(99.0)}", 1
                ),
                baseline,
            )


if __name__ == "__main__":
    unittest.main()
