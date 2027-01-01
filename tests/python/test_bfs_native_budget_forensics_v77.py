"""Fail-closed forensic contract for signed V75 budget / V76 private block.

The fixture mirrors the producer contract in
``steady_incompressible_solver.h``: per evaluated V74 cycle the V76
block row(s), then ``BFS_SST_ARGMAX_V75`` (k, omega), then
``BFS_SST_BUDGET_V75`` (cell 0 then 12, k then omega); after both
cycles the two ``BFS_FIXED_DIRECTION_V74`` rows, the
``BFS_SST_BUDGET_SUMMARY_V75`` row and the
``BFS_FIXED_DIRECTION_SUMMARY_V74`` row, all in fixed field order
with ``scientific<<setprecision(12)`` floats. Cycle 1 is accepted
privately, cycle 2 is rejected because the k group increases while
mass and merit still descend.
"""

import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts"))
from bfs_native_budget_forensics_v77 import check_native_log


def _f(value):
    return f"{value:.12e}"


_TERMS = ("convection", "diffusion", "production", "destruction", "cross")
_DELTAS = (0.3, -0.2, -0.1, 0.6, -0.5)
# Per (cycle, cell): k, omega, nut, rAUx, phi3 state before -> after.
_STATE = {
    (1, 0): ((0.01, 0.011), (100.0, 101.0), (0.001, 0.0011), (2.0, 2.1), (0.1, 0.11)),
    (1, 12): ((0.02, 0.021), (90.0, 91.0), (0.002, 0.0021), (3.0, 3.1), (0.2, 0.21)),
    (2, 0): (
        (0.011, 0.012),
        (101.0, 102.0),
        (0.0011, 0.0012),
        (2.1, 2.2),
        (0.11, 0.12),
    ),
    (2, 12): ((0.021, 0.022), (91.0, 92.0), (0.0021, 0.0022), (3.1, 3.2), (0.21, 0.22)),
}
_NORMALIZED = {
    (1, "k"): (2.0, 1.5),
    (2, "k"): (1.5, 1.6),
    (1, "omega"): (10.0, 8.0),
    (2, "omega"): (8.0, 7.0),
}
_ARGMAX_ABS = {
    (1, "k"): (0.5, 0.4),
    (2, "k"): (0.4, 0.45),
    (1, "omega"): (0.6, 0.5),
    (2, "omega"): (0.5, 0.48),
}


def _block_line():
    return (
        "BFS_SST_BLOCK_V76 iteration=23 attempted=1 selected=0 cell0=0 cell1=12 "
        f"local_before={_f(1.0)} local_after={_f(0.0)} alpha={_f(0.0)} "
        f"branch_discrepancy={_f(0.1)} evaluations=12 "
        "reason=no_full_physical_descent native_momentum=0 native_sst=0 "
        "private_trial=1 committed=0 qualified=0"
    )


def _argmax_line(cycle, equation):
    before, after = _ARGMAX_ABS[(cycle, equation)]
    return (
        f"BFS_SST_ARGMAX_V75 iteration=23 cycle={cycle} equation={equation} "
        f"before_cell=12 after_cell=12 before_abs={_f(before)} "
        f"after_abs={_f(after)} source_cells_probed=0,12 committed=0 qualified=0"
    )


def _budget_line(cycle, cell, equation):
    raw_before = 1.0
    raw_delta = sum(_DELTAS)
    parts = [
        "BFS_SST_BUDGET_V75 iteration=23 retry=8",
        f"cycle={cycle} cell={cell} equation={equation}",
        f"raw_before={_f(raw_before)} raw_after={_f(raw_before + raw_delta)}",
        f"raw_delta={_f(raw_delta)}",
    ]
    for name, delta in zip(_TERMS, _DELTAS):
        parts.append(
            f"{name}_before={_f(0.0)} {name}_after={_f(delta)} {name}_delta={_f(delta)}"
        )
    parts.append(
        f"terms_delta_sum={_f(raw_delta)} closure_error={_f(0.0)} "
        f"largest_abs_delta={_f(max(abs(d) for d in _DELTAS))}"
    )
    for name, (before, after) in zip(
        ("k", "omega", "nut", "rAUx", "phi3"), _STATE[(cycle, cell)]
    ):
        parts.append(f"{name}_before={_f(before)} {name}_after={_f(after)}")
    n_before, n_after = _NORMALIZED[(cycle, equation)]
    parts.append(f"normalized_before={_f(n_before)} normalized_after={_f(n_after)}")
    parts.append(
        f"trace_selected={1 if cycle == 1 else 0} independently_closed=1 "
        "limiter_branches_captured=0 private_trial=1 committed=0 qualified=0"
    )
    return " ".join(parts)


def _v74_line(cycle):
    if cycle == 1:
        values = {
            "evaluated": 1,
            "selected": 1,
            "mass": (0.01, 0.005),
            "merit": (10.0, 8.0),
            "ratio": 0.8,
            "growth": 1.0,
            "guards": 1,
            "mass_descent": 1,
            "relevant": 1,
            "phi3": (0.15, 0.16),
            "rAU0": (2.0, 2.1),
            "rAU12": (3.0, 3.1),
            "nut0": (0.001, 0.0011),
            "nut12": (0.002, 0.0021),
            "blocks": (
                (1.0, 0.9),
                (0.8, 0.7),
                (0.1, 0.1),
                (0.5, 0.4),
                (2.0, 1.5),
                (10.0, 8.0),
            ),
            "reason": "none",
        }
    else:
        values = {
            "evaluated": 1,
            "selected": 0,
            "mass": (0.005, 0.004),
            "merit": (8.0, 7.0),
            "ratio": 0.7,
            "growth": 1.066666666667,
            "guards": 1,
            "mass_descent": 1,
            "relevant": 0,
            "phi3": (0.16, 0.17),
            "rAU0": (2.1, 2.2),
            "rAU12": (3.1, 3.2),
            "nut0": (0.0011, 0.0012),
            "nut12": (0.0021, 0.0022),
            "blocks": (
                (0.9, 0.85),
                (0.7, 0.65),
                (0.1, 0.1),
                (0.4, 0.35),
                (1.5, 1.6),
                (8.0, 7.0),
            ),
            "reason": "one_or_more_physical_groups_increasing",
        }
    parts = [
        (
            f"BFS_FIXED_DIRECTION_V74 iteration=23 retry=8 cycle={cycle} "
            f"evaluated={values['evaluated']} selected={values['selected']}"
        ),
        f"mass_before={_f(values['mass'][0])} mass_after={_f(values['mass'][1])}",
        f"merit_before={_f(values['merit'][0])} merit_after={_f(values['merit'][1])}",
        f"v65_ratio={_f(values['ratio'])} worst_growth={_f(values['growth'])}",
        (
            f"guards={values['guards']} mass_descent={values['mass_descent']} "
            f"relevant_groups_nonincreasing={values['relevant']}"
        ),
    ]
    for name in ("phi3", "rAU0", "rAU12", "nut0", "nut12"):
        before, after = values[name]
        parts.append(f"{name}_before={_f(before)} {name}_after={_f(after)}")
    for name, (before, after) in zip(
        ("Ux", "Uy", "Uz", "continuity", "k", "omega"), values["blocks"]
    ):
        parts.append(f"{name}_before={_f(before)} {name}_after={_f(after)}")
    parts.append(
        "mass_closed=0 six_closed=0 private_trial=1 committed=0 qualified=0 "
        f"reason={values['reason']}"
    )
    return " ".join(parts)


def history_lines():
    lines = []
    merit = 100.0
    for iteration in range(1, 23):
        merit *= 0.9
        lines.append(
            f"GLOBAL_SAME_OPERATOR_COMMITTED_V65 iteration={iteration} "
            f"merit={_f(merit)} ratio={_f(0.9)} "
            f"baseline={1 if iteration == 1 else 0} "
            "physical_converged=0 qualified=0"
        )
    return lines


def fixture(overrides=None, history=False):
    lines = history_lines() if history else []
    for cycle in (1, 2):
        lines.append(_block_line())
        for equation in ("k", "omega"):
            lines.append(_argmax_line(cycle, equation))
        for cell in (0, 12):
            for equation in ("k", "omega"):
                lines.append(_budget_line(cycle, cell, equation))
    lines.append(_v74_line(1))
    lines.append(_v74_line(2))
    lines.append(
        "BFS_SST_BUDGET_SUMMARY_V75 iteration=23 cycles=2 private_accepted=1 "
        "status=forensic_only native_momentum=0 native_sst=0 "
        "committed=0 qualified=0"
    )
    lines.append(
        "BFS_FIXED_DIRECTION_SUMMARY_V74 iteration=23 cycles=2 "
        f"private_accepted=1 mass_before={_f(0.01)} mass_after={_f(0.005)} "
        "mass_closed=0 native_momentum=0 native_sst=0 committed=0 "
        "qualified=0 status=failed_closed_no_monotone_common_state_direction"
    )
    if overrides:
        for target, substitute in overrides:
            lines = [line.replace(target, substitute) for line in lines]
    return "\n".join(lines) + "\n"


class V77NativeBudgetTests(unittest.TestCase):
    def run_fixture(self, content):
        with tempfile.TemporaryDirectory() as p:
            fname = Path(p) / "stderr.log"
            fname.write_text(content)
            return check_native_log(fname)

    def test_control(self):
        r = self.run_fixture(fixture())
        self.assertEqual(len(r["records"]), 8)
        self.assertFalse(r["native_momentum_certificate_for_candidate"])
        self.assertEqual(r["global_argmax_cycle2"], {"k": 12, "omega": 12})

    def test_reject_fabricated_certificates(self):
        with self.assertRaises(ValueError):
            self.run_fixture(
                fixture(
                    [
                        (
                            (
                                "native_momentum=0 native_sst=0 committed=0 qualified=0 "
                                "status=failed"
                            ),
                            (
                                "native_momentum=1 native_sst=0 "
                                "committed=0 qualified=0 status=failed"
                            ),
                        )
                    ]
                )
            )

    def test_reject_missing_budget(self):
        lines = fixture().splitlines()
        lines.pop(3)
        with self.assertRaises(ValueError):
            self.run_fixture("\n".join(lines) + "\n")

    def test_reject_unbalanced_budget(self):
        with self.assertRaises(ValueError):
            self.run_fixture(
                fixture(
                    [(f"convection_delta={_f(0.3)}", f"convection_delta={_f(0.8)}")]
                )
            )

    def test_reject_fabricated_sst_block_acceptance(self):
        with self.assertRaises(ValueError):
            self.run_fixture(
                fixture(
                    [
                        (
                            "BFS_SST_BLOCK_V76 iteration=23 attempted=1 selected=0",
                            "BFS_SST_BLOCK_V76 iteration=23 attempted=1 selected=1",
                        )
                    ]
                )
            )

    def test_reject_false_global_argmax(self):
        with self.assertRaises(ValueError):
            self.run_fixture(
                fixture(
                    [
                        (
                            "cycle=2 equation=k before_cell=12 after_cell=12",
                            "cycle=2 equation=k before_cell=12 after_cell=0",
                        )
                    ]
                )
            )


if __name__ == "__main__":
    unittest.main()
