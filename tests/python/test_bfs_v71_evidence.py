"""Falsification gates for the V71 joint audit, no fake CFD certification.

Fixtures are producer-form (see test_bfs_v71_joint_validation): the
baseline is the V69 log and the candidate inserts the six V71
gamma/fraction trials, their face-3 budget rows and the transaction
row at iteration 23, retry 8, before that retry's V65 trial row.
"""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

from scripts.audit_bfs_v71_joint import audit
from tests.python.test_bfs_v70_conservative_validation import sci
from tests.python.test_bfs_v71_joint_validation import (
    COMBOS,
    face_line,
    nominal_v71,
    picard_line,
)

baseline, log = nominal_v71()
result = audit(baseline, log)
assert result["joint_trial_attempts"] == 6
assert result["successful_joint_trial_evaluations"] == 6
assert result["face_cell_budget_rows"] == 12
assert not result["physical_convergence_qualified"]


def reject(candidate):
    try:
        audit(baseline, candidate)
    except ValueError:
        return
    raise AssertionError("falsified V71 certificate was accepted")


first = picard_line(*COMBOS[0])
face0 = face_line(0, *COMBOS[0][:2])
face12 = face_line(12, *COMBOS[0][:2])
reject(log.replace(first, first.replace("committed=0", "committed=1"), 1))
reject(log.replace(first, first.replace("qualified=0", "qualified=1"), 1))
reject(
    log.replace(
        face0,
        face0.replace(f"phi3_after={sci(3.428729e-4)}", "phi3_after=NaN"),
        1,
    )
)
reject(
    log.replace(
        face0,
        face0.replace(f"rAUx_before={sci(1291.714)}", "rAUx_before=inf"),
        1,
    )
)
reject(
    log.replace(
        face0,
        face0.replace(
            f"convection_delta={sci(-0.0005)}", f"convection_delta={sci(0.0005)}"
        ),
        1,
    )
)
reject(log.replace(face12, face12.replace("cell=12", "cell=0"), 1))
reject(log.replace(face12, face12.replace("cell=12", "cell=13"), 1))
reject(log.replace("GLOBAL_SAME_OPERATOR_TRIAL_V65", "CHANGED_GLOBAL", 1))
reject(
    log.replace(
        first,
        first.replace(
            "physically_eligible=0",
            "physically_eligible=0 physical_mass_closed=1",
        ),
        1,
    )
)
reject(baseline)
print("V71_FORENSIC_FALSIFICATION_PASS cases=10")
