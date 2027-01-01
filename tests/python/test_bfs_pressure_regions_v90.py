import tempfile
import unittest
from pathlib import Path

from scripts.audit_bfs_pressure_regions_v90 import accepted_iterations


def commit(iteration, converged=0, qualified=0):
    return (
        f"GLOBAL_PROGRESS_COMMITTED_V85 iteration={iteration} "
        f"committed={iteration} k_debt=0 omega_debt=0 merit=0.99 U=0.5 "
        f"U_global=0.4 k=0.2 omega=0.01 p_continuity=1e-05 "
        f"converged={converged} qualified={qualified}\n"
    )


class TestV90PressureAudit(unittest.TestCase):
    def write(self, text):
        tmp = tempfile.TemporaryDirectory()
        p = Path(tmp.name) / "log"
        p.write_text(text)
        try:
            return accepted_iterations(p)
        finally:
            tmp.cleanup()

    def test_accept_requires_native_commits(self):
        self.assertEqual(
            self.write(
                "GLOBAL_PROGRESS_TRIAL_V85 iteration=1 accepted=1\n"
                + commit(1)
                + commit(2)
            ),
            [1, 2],
        )

    def test_no_trial_counted(self):
        with self.assertRaises(ValueError):
            self.write("GLOBAL_PROGRESS_TRIAL_V85 iteration=1 accepted=1\n")

    def test_reject_nonmonotone(self):
        with self.assertRaises(ValueError):
            self.write(commit(1) + commit(1))

    def test_reject_certification(self):
        with self.assertRaises(ValueError):
            self.write(commit(1, converged=1, qualified=1))


if __name__ == "__main__":
    unittest.main()
