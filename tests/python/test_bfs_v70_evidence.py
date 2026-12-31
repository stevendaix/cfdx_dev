"""Falsification gates for V70 native replay, no fake CFD certification.

Fixtures are producer-form (see test_bfs_v70_conservative_validation):
the baseline is the V69 log and the experimental log inserts the V70
pressure-probe/cycle/certified/transaction rows at iteration 23,
retry 8, before that retry's V65 trial row.
"""

import unittest

from scripts.audit_bfs_v70_conservative import check_v70_evidence
from tests.python.test_bfs_v70_conservative_validation import (
    CERTIFIED,
    TRANSACTION,
    conservative_line,
    nominal_logs,
    pressure_probe_line,
    sci,
)


def baseline():
    return nominal_logs()[1]


def sample():
    return nominal_logs()[0]


class TestV70Audit(unittest.TestCase):
    def test_clean(self):
        result = check_v70_evidence(sample(), baseline())
        self.assertEqual(result["v70_projection_cycles"], 2)
        self.assertFalse(result["real_v70_commit"])

    def test_historical_change(self):
        with self.assertRaises(ValueError):
            check_v70_evidence(
                sample().replace(
                    "INCOMPRESSIBLE_ITER iter=3", "INCOMPRESSIBLE_ITER iter=5", 1
                ),
                baseline(),
            )

    def test_hidden_publication(self):
        with self.assertRaises(ValueError):
            check_v70_evidence(
                sample().replace(
                    "private_trial=1 committed=0", "private_trial=1 committed=1", 1
                ),
                baseline(),
            )

    def test_missing_rollback(self):
        with self.assertRaises(ValueError):
            check_v70_evidence(
                sample().replace(
                    "U_p_phi_k_omega_nut_unchanged=1", "U_p_phi_k_omega_nut_unchanged=0"
                ),
                baseline(),
            )

    def test_frozen_divergence_failure(self):
        rows = [
            pressure_probe_line(1, 1.0, 0.01, 1e-4),
            conservative_line(1, 1.0, 0.01, 1e-4, 0.005),
            TRANSACTION,
        ]
        log, reference = nominal_logs(rows)
        with self.assertRaises(ValueError):
            check_v70_evidence(log, reference)

    def test_partial_improves_without_false_full_certificate(self):
        rows = [
            (
                "BFS_SST_RC_PRESSURE_REJECT_V70 iteration=23 retry=8 cycle=1 "
                f"fraction={sci(1.0)} reason=V70 full projection rejected "
                "committed=0 qualified=0"
            ),
            pressure_probe_line(1, 0.5, 0.01, 0.005),
            conservative_line(1, 0.5, 0.01, 0.005, 0.005),
            pressure_probe_line(2, 1.0, 0.005, 1e-13),
            conservative_line(2, 1.0, 0.005, 1e-13, 5e-11),
            CERTIFIED,
            TRANSACTION,
        ]
        log, reference = nominal_logs(rows)
        result = check_v70_evidence(log, reference)
        self.assertEqual(result["v70_projection_cycles"], 2)
        self.assertFalse(result["real_v70_commit"])

    def test_partial_cannot_increase_mass(self):
        rows = [
            (
                "BFS_SST_RC_PRESSURE_REJECT_V70 iteration=23 retry=8 cycle=1 "
                f"fraction={sci(1.0)} reason=V70 full projection rejected "
                "committed=0 qualified=0"
            ),
            pressure_probe_line(1, 0.5, 0.01, 0.005),
            conservative_line(1, 0.5, 0.01, 0.005, 0.02),
            TRANSACTION,
        ]
        log, reference = nominal_logs(rows)
        with self.assertRaises(ValueError):
            check_v70_evidence(log, reference)

    def test_false_eligibility(self):
        with self.assertRaises(ValueError):
            check_v70_evidence(
                sample().replace("candidate_eligible=0", "candidate_eligible=1", 1),
                baseline(),
            )

    def test_nonnumeric(self):
        with self.assertRaises(ValueError):
            check_v70_evidence(
                sample().replace(f"pressure_delta={sci(1.0)}", "pressure_delta=nan", 1),
                baseline(),
            )

    def test_missing_probe(self):
        log, reference = nominal_logs([TRANSACTION])
        with self.assertRaises(ValueError):
            check_v70_evidence(log, reference)


if __name__ == "__main__":
    unittest.main()
