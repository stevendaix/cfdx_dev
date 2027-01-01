"""Fail-closed validation for the V75 SST-budget forensic auditor.

Producer contract (``steady_incompressible_solver.h``,
``bfs_single_direction_continuation_v74.h``,
``bfs_sst_budget_forensics_v75.h``): the V75 opt-in requires the
V74 fixed-direction continuation (hence V72/V71/V69/V68/V65, V70
disabled; the V74 wall audit is independent). At iteration 23
retry 8 the observer emits, inside each evaluated V74 cycle and
before the V74 rows, argmax rows for k/omega then budget rows
for cells 0/12 and k/omega; one V75 summary follows the V74 rows
and precedes the V74 summary. An unevaluated cycle is never
observed. The baseline is the V69 log: the candidate minus its
V75 rows must pass the hardened V74 audit against it. V76 rows
may not appear. Anything else must fail closed.
"""

import contextlib
import io
import json
import os
import tempfile
import unittest
from pathlib import Path

from tests.python.test_bfs_v70_conservative_validation import sci
from tests.python.test_bfs_v72_fixed_point_validation import (
    nominal_v72,
)
from tests.python.test_bfs_v73_evidence_validation import (
    nominal_v73,
)
from tests.python.test_bfs_v74_evidence_validation import (
    CLOSED,
    INITIAL,
    REJECTED,
    S0,
    S1,
    S2,
    _budget_cycles,
    _cycle_line,
    _summary_line,
    _unevaluated_line,
    _wall_lines,
)
from tests.python.test_bfs_v75_evidence import audit, main

ARGMAX = "BFS_SST_ARGMAX_V75"
BUDGET = "BFS_SST_BUDGET_V75"
SUMMARY = "BFS_SST_BUDGET_SUMMARY_V75"
ROW = "BFS_FIXED_DIRECTION_V74"
SUMMARY74 = "BFS_FIXED_DIRECTION_SUMMARY_V74"
TERMS = ("convection", "diffusion", "production", "destruction", "cross")
LABELS = ("convection", "diffusion", "production", "destruction", "cross_diffusion")
# Term bases/deltas per (cell, equation): k carries no cross
# term; omega cell 12 is cross-dominated so the producer label
# "cross_diffusion" is exercised by the nominal fixture.
_BASE = {
    (0, "k"): (2.0, -1.0, -3.0, 2.0, 0.0),
    (0, "omega"): (1.0, -0.5, -2.0, 1.5, 0.25),
    (12, "k"): (3.0, -1.5, -4.0, 2.5, 0.0),
    (12, "omega"): (0.5, -0.25, -1.0, 1.0, 0.75),
}
_DELTA = {
    (0, "k"): (-0.5, 0.25, 1.0, -0.25, 0.0),
    (0, "omega"): (-0.25, 0.125, 0.5, -0.125, 0.375),
    (12, "k"): (-0.75, 0.375, 1.25, -0.375, 0.0),
    (12, "omega"): (-0.125, 0.0625, 0.25, -0.0625, 0.625),
}
# Cell k/omega states chain by construction across cycles.
_CELL_STATE = {
    0: (0.20, 2.0, 0.01, 0.05),
    12: (0.10, 3.0, -0.005, -0.025),
}
_ARGMAX_CELLS = {
    "k": (0, 12, 5, 12, 0, 7, 12, 3, 12),
    "omega": (12, 12, 0, 12, 9, 12, 1, 12, 12),
}
_ARGMAX_FACTOR = {"k": 1.7, "omega": 2.3}


def _tokens(line):
    return dict(token.split("=", 1) for token in line.split(" ")[1:])


def _observer_lines(cycle_lines, selected):
    """Producer-order V75 group for each evaluated V74 cycle."""
    lines = []
    for index, line in enumerate(cycle_lines):
        cycle = index + 1
        fields = _tokens(line)
        for equation in ("k", "omega"):
            factor = _ARGMAX_FACTOR[equation]
            lines.append(
                f"{ARGMAX} iteration=23 cycle={cycle:d} "
                f"equation={equation} "
                f"before_cell={_ARGMAX_CELLS[equation][index]:d} "
                f"after_cell="
                f"{_ARGMAX_CELLS[equation][index + 1]:d} "
                f"before_abs="
                f"{sci(factor * float(fields[equation + '_before']))} "
                f"after_abs="
                f"{sci(factor * float(fields[equation + '_after']))} "
                "source_cells_probed=0,12 committed=0 qualified=0"
            )
        for cell in (0, 12):
            k0, omega0, dk, domega = _CELL_STATE[cell]
            state = (
                f"k_before={sci(k0 + index * dk)} "
                f"k_after={sci(k0 + (index + 1) * dk)} "
                f"omega_before={sci(omega0 + index * domega)} "
                f"omega_after="
                f"{sci(omega0 + (index + 1) * domega)} "
                f"nut_before={fields[f'nut{cell}_before']} "
                f"nut_after={fields[f'nut{cell}_after']} "
                f"rAUx_before={fields[f'rAU{cell}_before']} "
                f"rAUx_after={fields[f'rAU{cell}_after']} "
                f"phi3_before={fields['phi3_before']} "
                f"phi3_after={fields['phi3_after']}"
            )
            for equation in ("k", "omega"):
                base = _BASE[(cell, equation)]
                delta = _DELTA[(cell, equation)]
                before = tuple(base[i] + index * delta[i] for i in range(5))
                after = tuple(base[i] + (index + 1) * delta[i] for i in range(5))
                terms = " ".join(
                    f"{TERMS[i]}_before={sci(before[i])} "
                    f"{TERMS[i]}_after={sci(after[i])} "
                    f"{TERMS[i]}_delta={sci(delta[i])}"
                    for i in range(5)
                )
                largest = max(range(5), key=lambda i: abs(delta[i]))
                lines.append(
                    f"{BUDGET} iteration=23 retry=8 "
                    f"cycle={cycle:d} cell={cell:d} "
                    f"equation={equation} "
                    f"raw_before={sci(sum(before))} "
                    f"raw_after={sci(sum(after))} "
                    f"raw_delta={sci(sum(delta))} {terms} "
                    f"terms_delta_sum={sci(sum(delta))} "
                    f"closure_error={sci(0.0)} "
                    f"largest_abs_delta={LABELS[largest]} "
                    f"{state} "
                    f"normalized_before="
                    f"{fields[equation + '_before']} "
                    f"normalized_after="
                    f"{fields[equation + '_after']} "
                    f"trace_selected={selected[index]:d} "
                    "independently_closed=1 "
                    "limiter_branches_captured=0 private_trial=1 "
                    "committed=0 qualified=0"
                )
    return lines


def _summary75(cycles, accepted):
    return (
        f"{SUMMARY} iteration=23 cycles={cycles:d} "
        f"private_accepted={accepted:d} status=forensic_only "
        "native_momentum=0 native_sst=0 committed=0 qualified=0"
    )


def nominal_v75(variant="nominal"):
    """Producer-form campaign; baseline is the V69 log."""
    if variant == "with_v73":
        baseline, candidate, _ = nominal_v73()
    else:
        baseline, candidate = nominal_v72()
    wall = _wall_lines()
    if variant in ("nominal", "with_v73", "fixed_only", "rejected_wall"):
        cycles = [
            _cycle_line(1, S0, S1),
            _cycle_line(
                2, S1, REJECTED, growth=1.3, guards=0, selected=0, reason="V65_guards"
            ),
        ]
        block = (
            _observer_lines(cycles, [1, 0])
            + cycles
            + [
                _summary75(2, 1),
                _summary_line(
                    2,
                    1,
                    S1["mass"],
                    "failed_closed_no_monotone_common_state_direction",
                ),
            ]
        )
        observed = [1, 2]
        if variant == "rejected_wall":
            block += [
                (
                    "BFS_WALL_REGIME_V74 iteration=23 comparable=0 "
                    "qualified=0 reason=V74 wall audit needs faces"
                )
            ]
        elif variant != "fixed_only":
            block += wall
    elif variant == "mass_closed":
        cycles = [_cycle_line(1, S0, CLOSED, mass_closed=1)]
        block = (
            _observer_lines(cycles, [1])
            + cycles
            + [
                _summary75(1, 1),
                _summary_line(
                    1,
                    1,
                    CLOSED["mass"],
                    "physical_mass_closed_no_native_linear_certificates",
                    mass_closed=1,
                ),
            ]
            + wall
        )
        observed = [1]
    elif variant == "budget":
        cycles, final_mass = _budget_cycles()
        block = (
            _observer_lines(cycles, [1] * 8)
            + cycles
            + [
                _summary75(8, 8),
                _summary_line(8, 8, final_mass, "bounded_cycle_budget_exhausted"),
            ]
            + wall
        )
        observed = list(range(1, 9))
    elif variant == "unevaluated_last":
        cycles = [_cycle_line(1, S0, S1)]
        block = (
            _observer_lines(cycles, [1])
            + cycles
            + [
                _unevaluated_line(2, S1),
                _summary75(2, 1),
                _summary_line(
                    2,
                    1,
                    S1["mass"],
                    "failed_closed_no_monotone_common_state_direction",
                ),
            ]
            + wall
        )
        observed = [1]
    elif variant == "unevaluated_first":
        block = [
            _unevaluated_line(1, S0),
            _summary75(1, 0),
            _summary_line(
                1,
                0,
                INITIAL,
                "failed_closed_no_monotone_common_state_direction",
            ),
        ] + wall
        observed = []
    elif variant == "three_cycles":
        cycles = [
            _cycle_line(1, S0, S1),
            _cycle_line(2, S1, S2, growth=1.05),
            _cycle_line(
                3, S2, REJECTED, growth=1.3, guards=0, selected=0, reason="V65_guards"
            ),
        ]
        block = (
            _observer_lines(cycles, [1, 1, 0])
            + cycles
            + [
                _summary75(3, 2),
                _summary_line(
                    3,
                    2,
                    S2["mass"],
                    "failed_closed_no_monotone_common_state_direction",
                ),
            ]
            + wall
        )
        observed = [1, 2, 3]
    else:
        raise ValueError(variant)
    lines = candidate.split("\n")
    anchor = next(
        i
        for i, line in enumerate(lines)
        if line.startswith("BFS_JOINT_FIXED_POINT_V72 ")
    )
    lines[anchor:anchor] = block
    log = "\n".join(lines)
    expected = {
        "ok": True,
        "equation_records": 4 * len(observed),
        "observations": 2 * len(observed),
        "cycles": observed,
        "native_certified": False,
    }
    return baseline, log, expected


def mutate(text, old, new, count=1):
    assert old in text, old
    return text.replace(old, new, count)


def edit_line(text, tag, index, old, new):
    lines = text.split("\n")
    positions = [i for i, line in enumerate(lines) if line.startswith(tag + " ")]
    line = lines[positions[index]]
    assert old in line, (old, line)
    lines[positions[index]] = line.replace(old, new, 1)
    return "\n".join(lines)


def drop_line(text, tag, index):
    lines = text.split("\n")
    positions = [i for i, line in enumerate(lines) if line.startswith(tag + " ")]
    del lines[positions[index]]
    return "\n".join(lines)


def duplicate_line(text, tag, index):
    lines = text.split("\n")
    positions = [i for i, line in enumerate(lines) if line.startswith(tag + " ")]
    lines.insert(positions[index], lines[positions[index]])
    return "\n".join(lines)


def swap_lines(text, tag, first, second):
    lines = text.split("\n")
    positions = [i for i, line in enumerate(lines) if line.startswith(tag + " ")]
    a, b = positions[first], positions[second]
    lines[a], lines[b] = lines[b], lines[a]
    return "\n".join(lines)


class NominalTests(unittest.TestCase):
    def test_historical_variants_accepted(self):
        for variant in ("nominal", "with_v73", "fixed_only", "rejected_wall"):
            with self.subTest(variant=variant):
                baseline, log, expected = nominal_v75(variant)
                self.assertEqual(audit(baseline, log), expected)

    def test_general_variants_accepted(self):
        for variant in (
            "mass_closed",
            "budget",
            "unevaluated_last",
            "unevaluated_first",
            "three_cycles",
        ):
            with self.subTest(variant=variant):
                baseline, log, expected = nominal_v75(variant)
                self.assertEqual(
                    audit(baseline, log, historical_pilot=False),
                    expected,
                )
                with self.assertRaises(ValueError):
                    audit(baseline, log)

    def test_api_types(self):
        baseline, log, _ = nominal_v75()
        with self.assertRaises(TypeError):
            audit(None, log)
        with self.assertRaises(TypeError):
            audit(baseline, log, historical_pilot=1)
        with self.assertRaises(TypeError):
            audit(baseline, log, historical_pilot="yes")


class FalsificationTests(unittest.TestCase):
    def reject(self, candidate, baseline=None, historical=True):
        if baseline is None:
            baseline, _, _ = nominal_v75()
        with self.assertRaises((ValueError, TypeError)):
            audit(baseline, candidate, historical_pilot=historical)

    def test_placement_and_history(self):
        baseline, log, _ = nominal_v75()
        lines = log.split("\n")
        summary_at = next(
            i for i, line in enumerate(lines) if line.startswith(SUMMARY + " ")
        )
        moved = list(lines)
        moved[summary_at], moved[summary_at + 1] = (
            moved[summary_at + 1],
            moved[summary_at],
        )
        cases = {
            "summary after V74 summary": "\n".join(moved),
            "duplicate summary": duplicate_line(log, SUMMARY, 0),
            "missing summary": drop_line(log, SUMMARY, 0),
            "missing budget": drop_line(log, BUDGET, 0),
            "missing argmax": drop_line(log, ARGMAX, 0),
            "duplicate budget": duplicate_line(log, BUDGET, 0),
            "budget order swapped": swap_lines(log, BUDGET, 0, 1),
            "argmax order swapped": swap_lines(log, ARGMAX, 0, 1),
            "V76 block": log + ("BFS_SST_BLOCK_V76 iteration=23 qualified=0\n"),
            "qualified claim": log + "qualified=1\n",
            "history changed": mutate(
                log,
                "GLOBAL_SAME_OPERATOR_COMMITTED_V65 iteration=22",
                "GLOBAL_SAME_OPERATOR_COMMITTED_V65 iteration=21",
            ),
            "baseline is candidate": log,
            "no V75 block": baseline,
            "junk between groups": mutate(log, BUDGET + " ", "junk\n" + BUDGET + " "),
        }
        for name, forged in cases.items():
            with self.subTest(name=name):
                self.reject(
                    forged,
                    baseline=log if name == "baseline is candidate" else baseline,
                )
        forged = mutate(
            log,
            "GLOBAL_SAME_OPERATOR_COMMITTED_V65 iteration=22",
            "GLOBAL_SAME_OPERATOR_COMMITTED_V65 iteration=21",
        )
        forged_base = mutate(
            baseline,
            "GLOBAL_SAME_OPERATOR_COMMITTED_V65 iteration=22",
            "GLOBAL_SAME_OPERATOR_COMMITTED_V65 iteration=21",
        )
        self.reject(forged, baseline=forged_base)

    def test_budget_fields_and_coercion(self):
        _, log, _ = nominal_v75()
        cases = {
            "extra field": edit_line(
                log, BUDGET, 0, "qualified=0", "qualified=0 extra=1"
            ),
            "duplicate field": edit_line(log, BUDGET, 0, "retry=8", "retry=8 retry=8"),
            "reordered": edit_line(
                log, BUDGET, 0, "iteration=23 retry=8", "retry=8 iteration=23"
            ),
            "missing retry": edit_line(log, BUDGET, 0, " retry=8", ""),
            "retry forged": edit_line(log, BUDGET, 0, "retry=8", "retry=7"),
            "iteration forged": edit_line(
                log, BUDGET, 0, "iteration=23", "iteration=24"
            ),
            "cycle forged": edit_line(log, BUDGET, 0, "cycle=1", "cycle=2"),
            "cell forged": edit_line(log, BUDGET, 0, "cell=0", "cell=12"),
            "equation forged": edit_line(
                log, BUDGET, 0, "equation=k", "equation=omega"
            ),
            "plain decimal": edit_line(
                log, BUDGET, 0, f"k_before={sci(0.2)}", "k_before=0.2"
            ),
            "plus signed": edit_line(
                log, BUDGET, 0, f"k_before={sci(0.2)}", f"k_before=+{sci(0.2)}"
            ),
            "nan": edit_line(
                log, BUDGET, 0, f"phi3_before={sci(-1.25e-3)}", "phi3_before=nan"
            ),
            "inf": edit_line(
                log, BUDGET, 0, f"raw_before={sci(0.0)}", "raw_before=inf"
            ),
            "underflow": edit_line(
                log, BUDGET, 0, f"k_before={sci(0.2)}", "k_before=1.000000000000e-999"
            ),
            "negative k_after": edit_line(
                log, BUDGET, 0, f"k_after={sci(0.21)}", f"k_after={sci(-0.21)}"
            ),
            "zero omega_after": edit_line(
                log, BUDGET, 0, f"omega_after={sci(2.05)}", f"omega_after={sci(0.0)}"
            ),
            "negative nut_after": edit_line(
                log, BUDGET, 0, f"nut_after={sci(1.1e-5)}", f"nut_after={sci(-1.1e-5)}"
            ),
            "negative rAUx_after": edit_line(
                log, BUDGET, 0, f"rAUx_after={sci(2.51)}", f"rAUx_after={sci(-2.51)}"
            ),
            "trace_selected flipped": edit_line(
                log, BUDGET, 0, "trace_selected=1", "trace_selected=0"
            ),
            "trace_selected coerced": edit_line(
                log, BUDGET, 0, "trace_selected=1", "trace_selected=01"
            ),
            "independently_closed": edit_line(
                log, BUDGET, 0, "independently_closed=1", "independently_closed=0"
            ),
            "limiter captured": edit_line(
                log,
                BUDGET,
                0,
                "limiter_branches_captured=0",
                "limiter_branches_captured=1",
            ),
            "private_trial": edit_line(
                log, BUDGET, 0, "private_trial=1", "private_trial=0"
            ),
            "committed": edit_line(log, BUDGET, 0, "committed=0", "committed=1"),
            "qualified": edit_line(log, BUDGET, 0, "qualified=0", "qualified=1"),
            "k cross term": edit_line(
                log, BUDGET, 0, f"cross_after={sci(0.0)}", f"cross_after={sci(0.1)}"
            ),
            "largest label cross": edit_line(
                log,
                BUDGET,
                3,
                "largest_abs_delta=cross_diffusion",
                "largest_abs_delta=cross",
            ),
            "largest wrong": edit_line(
                log,
                BUDGET,
                0,
                "largest_abs_delta=production",
                "largest_abs_delta=convection",
            ),
            "largest none": edit_line(
                log, BUDGET, 0, "largest_abs_delta=production", "largest_abs_delta=none"
            ),
        }
        for name, forged in cases.items():
            with self.subTest(name=name):
                self.reject(forged)

    def test_budget_coherence(self):
        _, log, _ = nominal_v75()
        cases = {
            "term delta": edit_line(
                log,
                BUDGET,
                0,
                f"production_delta={sci(1.0)}",
                f"production_delta={sci(1.1)}",
            ),
            "term after": edit_line(
                log,
                BUDGET,
                0,
                f"convection_after={sci(1.5)}",
                f"convection_after={sci(1.6)}",
            ),
            "raw delta": edit_line(
                log, BUDGET, 0, f"raw_delta={sci(0.5)}", f"raw_delta={sci(0.6)}"
            ),
            "terms sum": edit_line(
                log,
                BUDGET,
                0,
                f"terms_delta_sum={sci(0.5)}",
                f"terms_delta_sum={sci(0.6)}",
            ),
            "closure error": edit_line(
                log, BUDGET, 0, f"closure_error={sci(0.0)}", f"closure_error={sci(0.1)}"
            ),
            "state sharing": edit_line(
                log, BUDGET, 1, f"k_before={sci(0.2)}", f"k_before={sci(0.21)}"
            ),
            "phi3 vs V74": edit_line(
                log,
                BUDGET,
                0,
                f"phi3_before={sci(-1.25e-3)}",
                f"phi3_before={sci(-1.2e-3)}",
            ),
            "nut vs V74": edit_line(
                log,
                BUDGET,
                0,
                f"nut_before={sci(1.0e-5)}",
                f"nut_before={sci(1.05e-5)}",
            ),
            "rAUx vs V74": edit_line(
                log, BUDGET, 2, f"rAUx_before={sci(2.75)}", f"rAUx_before={sci(2.8)}"
            ),
            "normalized vs V74": edit_line(
                log,
                BUDGET,
                0,
                f"normalized_before={sci(0.12)}",
                f"normalized_before={sci(0.125)}",
            ),
            "chain k": edit_line(
                log, BUDGET, 4, f"k_before={sci(0.21)}", f"k_before={sci(0.22)}"
            ),
            "chain term": edit_line(
                log,
                BUDGET,
                4,
                f"production_before={sci(-2.0)}",
                f"production_before={sci(-1.9)}",
            ),
            "chain raw": edit_line(
                log, BUDGET, 4, f"raw_before={sci(0.5)}", f"raw_before={sci(0.6)}"
            ),
        }
        for name, forged in cases.items():
            with self.subTest(name=name):
                self.reject(forged)

    def test_argmax_and_summary_forgeries(self):
        _, log, _ = nominal_v75()
        cases = {
            "argmax extra": edit_line(
                log, ARGMAX, 0, "qualified=0", "qualified=0 extra=1"
            ),
            "argmax duplicate": edit_line(
                log, ARGMAX, 0, "before_cell=0", "before_cell=5 before_cell=0"
            ),
            "argmax junk": edit_line(log, ARGMAX, 0, "qualified=0", "qualified=0 junk"),
            "argmax iteration": edit_line(
                log, ARGMAX, 0, "iteration=23", "iteration=24"
            ),
            "argmax cycle": edit_line(log, ARGMAX, 0, "cycle=1", "cycle=2"),
            "argmax cell range": edit_line(
                log, ARGMAX, 0, "before_cell=0", "before_cell=152"
            ),
            "argmax cell coerced": edit_line(
                log, ARGMAX, 0, "before_cell=0", "before_cell=00"
            ),
            "argmax abs negative": edit_line(
                log,
                ARGMAX,
                0,
                f"before_abs={sci(1.7 * 0.12)}",
                f"before_abs={sci(-1.7 * 0.12)}",
            ),
            "argmax abs underflow": edit_line(
                log,
                ARGMAX,
                0,
                f"before_abs={sci(1.7 * 0.12)}",
                "before_abs=1.000000000000e-999",
            ),
            "argmax chain cell": edit_line(
                log, ARGMAX, 2, "before_cell=12", "before_cell=7"
            ),
            "argmax chain abs": edit_line(
                log,
                ARGMAX,
                2,
                f"before_abs={sci(1.7 * 0.11)}",
                f"before_abs={sci(0.5)}",
            ),
            "source cells": edit_line(
                log, ARGMAX, 0, "source_cells_probed=0,12", "source_cells_probed=0"
            ),
            "summary iteration": edit_line(
                log, SUMMARY, 0, "iteration=23", "iteration=24"
            ),
            "summary cycles": edit_line(log, SUMMARY, 0, "cycles=2", "cycles=3"),
            "summary cycles coerced": edit_line(
                log, SUMMARY, 0, "cycles=2", "cycles=+02"
            ),
            "summary accepted": edit_line(
                log, SUMMARY, 0, "private_accepted=1", "private_accepted=2"
            ),
            "summary status": edit_line(
                log, SUMMARY, 0, "status=forensic_only", "status=qualified"
            ),
            "summary native": edit_line(
                log, SUMMARY, 0, "native_sst=0", "native_sst=1"
            ),
            "summary extra": edit_line(
                log, SUMMARY, 0, "qualified=0", "qualified=0 extra=1"
            ),
            "summary duplicate": edit_line(
                log, SUMMARY, 0, "cycles=2", "cycles=9 cycles=2"
            ),
        }
        for name, forged in cases.items():
            with self.subTest(name=name):
                self.reject(forged)


class CliTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        root = Path(self.tmp.name)
        baseline, candidate, self.expected = nominal_v75()
        self.baseline = root / "baseline.log"
        self.log = root / "candidate.log"
        self.output = root / "result.json"
        self.baseline.write_text(baseline, encoding="utf-8")
        self.log.write_text(candidate, encoding="utf-8")

    def run_cli(self, *args):
        stdout = io.StringIO()
        stderr = io.StringIO()
        with (
            contextlib.redirect_stdout(stdout),
            contextlib.redirect_stderr(stderr),
        ):
            code = main([str(arg) for arg in args])
        return code, stdout.getvalue(), stderr.getvalue()

    def test_nominal_cli(self):
        code, stdout, _ = self.run_cli(
            "--baseline",
            self.baseline,
            "--log",
            self.log,
            "--output",
            self.output,
        )
        self.assertEqual(code, 0)
        self.assertEqual(json.loads(stdout), self.expected)
        self.assertEqual(
            json.loads(self.output.read_text(encoding="utf-8")),
            self.expected,
        )

    def test_any_cycles_cli(self):
        baseline, candidate, expected = nominal_v75("three_cycles")
        self.baseline.write_text(baseline, encoding="utf-8")
        self.log.write_text(candidate, encoding="utf-8")
        code, _, stderr = self.run_cli(
            "--baseline",
            self.baseline,
            "--log",
            self.log,
            "--output",
            self.output,
        )
        self.assertEqual(code, 3)
        self.assertIn("V75_AUDIT_FAIL", stderr)
        code, stdout, _ = self.run_cli(
            "--baseline",
            self.baseline,
            "--log",
            self.log,
            "--output",
            self.output,
            "--any-cycles",
        )
        self.assertEqual(code, 0)
        self.assertEqual(json.loads(stdout), expected)

    def test_no_arguments_falsification(self):
        code, stdout, _ = self.run_cli()
        self.assertEqual(code, 0)
        self.assertIn("V75_EVIDENCE_FALSIFICATION_PASS", stdout)

    def test_output_protection(self):
        for target in (self.baseline, self.log):
            with self.subTest(target=target.name):
                code, _, stderr = self.run_cli(
                    "--baseline",
                    self.baseline,
                    "--log",
                    self.log,
                    "--output",
                    target,
                )
                self.assertEqual(code, 3)
                self.assertIn("V75_AUDIT_FAIL", stderr)
        link = Path(self.tmp.name) / "link.json"
        link.symlink_to(self.output)
        code, _, _ = self.run_cli(
            "--baseline",
            self.baseline,
            "--log",
            self.log,
            "--output",
            link,
        )
        self.assertEqual(code, 3)
        hard = Path(self.tmp.name) / "hard.json"
        os.link(self.baseline, hard)
        code, _, _ = self.run_cli(
            "--baseline",
            self.baseline,
            "--log",
            self.log,
            "--output",
            hard,
        )
        self.assertEqual(code, 3)
        self.assertTrue(self.baseline.read_text(encoding="utf-8"))

    def test_symlink_and_non_utf8_log_refused(self):
        link = Path(self.tmp.name) / "link.log"
        link.symlink_to(self.log)
        code, _, stderr = self.run_cli(
            "--baseline",
            self.baseline,
            "--log",
            link,
            "--output",
            self.output,
        )
        self.assertEqual(code, 3)
        self.assertNotIn("Traceback", stderr)
        bad = Path(self.tmp.name) / "bad.log"
        bad.write_bytes(b"\xff\xfe")
        code, _, stderr = self.run_cli(
            "--baseline",
            self.baseline,
            "--log",
            bad,
            "--output",
            self.output,
        )
        self.assertEqual(code, 3)
        self.assertNotIn("Traceback", stderr)

    def test_missing_and_duplicated_options(self):
        with self.assertRaises(SystemExit):
            self.run_cli("--baseline", self.baseline, "--log", self.log)
        with self.assertRaises(SystemExit):
            self.run_cli(
                "--baseline",
                self.baseline,
                "--baseline",
                self.baseline,
                "--log",
                self.log,
                "--output",
                self.output,
            )
        with self.assertRaises(SystemExit):
            self.run_cli(
                "--base",
                self.baseline,
                "--log",
                self.log,
                "--output",
                self.output,
            )
        with self.assertRaises(SystemExit):
            self.run_cli("--any-cycles", "--any-cycles")

    def test_missing_log_clean_failure(self):
        code, _, stderr = self.run_cli(
            "--baseline",
            self.baseline,
            "--log",
            Path(self.tmp.name) / "absent.log",
            "--output",
            self.output,
        )
        self.assertEqual(code, 3)
        self.assertIn("V75_AUDIT_FAIL", stderr)
        self.assertNotIn("Traceback", stderr)


if __name__ == "__main__":
    unittest.main()
