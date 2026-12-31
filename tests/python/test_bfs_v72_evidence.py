"""Falsification gates for the V72 fixed-point audit, no fake CFD claim.

Fixtures are producer-form (see test_bfs_v72_fixed_point_validation):
the baseline is the V69 log and the candidate inserts the V72 attempt,
certificate, summary and transaction rows at iteration 23, retry 8,
before that retry's V65 trial row.
"""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

from scripts.audit_bfs_v72_fixed_point import audit
from tests.python.test_bfs_v70_conservative_validation import sci
from tests.python.test_bfs_v72_fixed_point_validation import nominal_v72

baseline, log = nominal_v72()
result = audit(baseline, log)
assert result["attempts"] == 10
assert result["evaluated"] == 8
assert result["accepted_private_cycles"] == 1
assert not result["full_production_convergence_qualified"]


def reject(candidate):
    try:
        audit(baseline, candidate)
    except ValueError:
        return
    raise AssertionError("falsified V72 certificate was accepted")


reject(log.replace("committed=0 qualified=0", "committed=1 qualified=0", 1))
reject(log.replace("selected=1", "selected=0", 1))
reject(log.replace("face_identity=" + sci(1.0e-13), "face_identity=" + sci(0.001), 1))
reject(
    log.replace(
        "continuity_face_gap=" + sci(2.0e-14), "continuity_face_gap=" + sci(0.001), 1
    )
)
reject(log.replace("rc_fixed_point=" + sci(3.0e-14), "rc_fixed_point=nan", 1))
reject(log.replace("linear_momentum_reissued=0", "linear_momentum_reissued=1", 1))
reject(log.replace("linear_sst_reissued=0", "linear_sst_reissued=1", 1))
reject(log.replace("mass_closed=0", "mass_closed=1", 1))
reject(log.replace("mass=" + sci(6.0e-4), "mass=" + sci(0.0007), 1))
reject(log.replace("merit_ratio=" + sci(0.93), "merit_ratio=nan", 1))
reject(
    log.replace(
        "GLOBAL_SAME_OPERATOR_COMMITTED_V65 iteration=22",
        "GLOBAL_SAME_OPERATOR_COMMITTED_V65 iteration=21",
        1,
    )
)
reject(baseline)
print("V72_EVIDENCE_FALSIFICATION_PASS injected_failures=12")
