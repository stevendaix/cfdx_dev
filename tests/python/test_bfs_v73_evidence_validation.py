"""Fail-closed validation for the V73 post-SST direction auditor.

Producer contract (``steady_incompressible_solver.h``,
``bfs_post_sst_direction_v73.h``): V73 requires the V72 fixed-point
run (hence V71/V69/V68/V65, V70 disabled) and probes, at iteration
23 retry 8, the 24 fixed ``(gamma, pressure_fraction)`` directions
below from the same private post-SST state. Each direction that
reaches the SST source audit emits ``BFS_POST_SST_SOURCE_V73`` rows
for cells 0 then 12 during the probe; the 24
``BFS_POST_SST_DIRECTION_V73`` rows and one
``BFS_POST_SST_SUMMARY_V73`` row follow, all before the V72 attempt
rows. Nothing is committed or qualified. The baseline is the V69
log, exactly as for the V72 audit: the candidate with its V73 block
removed must be a valid V72 candidate against that baseline.
Anything else -- duplicated/extra/reordered fields, coerced numbers,
unapproved directions, incoherent counters/flags/budgets, V70/V71/
V74/V75/V76 rows, a qualification claim, symlinked or aliased
evidence -- must fail closed. A direction whose source audit throws
on cell 12 legitimately keeps its cell-0 source row and filled
metrics with ``evaluated=0``; a direction failing before the merit
evaluation keeps ``inf`` merit/growth, zero cells and zero flags.
"""

import contextlib
import io
import json
import os
import tempfile
import unittest
from pathlib import Path

from tests.python.test_bfs_v70_conservative_validation import sci
from tests.python.test_bfs_v72_fixed_point_validation import nominal_v72
from tests.python.test_bfs_v73_evidence import audit, main

DIRECTIONS = (
    (1.0 / 128.0, 0.25),
    (1.0 / 64.0, 0.25),
    (3.0 / 64.0, 0.25),
    (1.0 / 16.0, 0.25),
    (1.0 / 128.0, 0.375),
    (1.0 / 64.0, 0.375),
    (3.0 / 64.0, 0.375),
    (1.0 / 16.0, 0.375),
    (1.0 / 32.0, 0.0625),
    (1.0 / 32.0, 0.125),
    (1.0 / 32.0, 0.1875),
    (3.0 / 64.0, 0.0625),
    (3.0 / 64.0, 0.125),
    (3.0 / 64.0, 0.1875),
    (1.0 / 16.0, 0.0625),
    (1.0 / 16.0, 0.125),
    (1.0 / 128.0, 0.0625),
    (1.0 / 128.0, 0.125),
    (1.0 / 128.0, 0.1875),
    (1.0 / 64.0, 0.0625),
    (1.0 / 64.0, 0.125),
    (1.0 / 64.0, 0.1875),
    (3.0 / 128.0, 0.125),
    (3.0 / 128.0, 0.1875),
)
INITIAL = 6.0e-4  # V72 summary final_mass of the nominal fixture
BEFORE = {
    "phi3_before": -1.25e-3,
    "rAUx0_before": 2.5,
    "rAUx12_before": 2.75,
    "nut0_before": 1.0e-5,
    "nut12_before": 1.2e-5,
    "omega0_before": 3.0e-4,
    "omega12_before": -2.0e-4,
}
SOURCE = "BFS_POST_SST_SOURCE_V73"
DIRECTION = "BFS_POST_SST_DIRECTION_V73"
SUMMARY = "BFS_POST_SST_SUMMARY_V73"


def _spec(index):
    mass_after = (5.0e-4, 7.0e-4, 5.5e-4, 6.5e-4)[index % 4]
    if index % 3 == 0:
        merit, growth, guards = 0.93, 1.1, 1
    elif index % 3 == 1:
        merit, growth, guards = 1.08, 1.1, 0
    else:
        merit, growth, guards = 0.93, 1.5, 0
    momentum = int(index % 2 == 0)
    k_improved = int(index % 3 != 1)
    omega_improved = int(index % 4 != 3)
    mass_improved = int(mass_after < INITIAL)
    return {
        "mass_after": mass_after,
        "merit": merit,
        "growth": growth,
        "guards": guards,
        "momentum": momentum,
        "k": k_improved,
        "omega": omega_improved,
        "mass_improved": mass_improved,
        "all_blocks": int(momentum and k_improved and omega_improved and mass_improved),
    }


def _direction_line(index, form):
    """form: 'evaluated', 'early' (pre-merit failure) or 'observe'."""
    gamma, fraction = DIRECTIONS[index]
    spec = _spec(index)
    head = (
        f"{DIRECTION} iteration=23 retry=8 gamma={sci(gamma)} "
        f"pressure_fraction={sci(fraction)} "
    )
    if form == "early":
        return (
            head + f"evaluated=0 merit_ratio=inf worst_growth=inf "
            f"mass_before={sci(INITIAL)} mass_after={sci(0.0)} "
            f"phi3_before={sci(BEFORE['phi3_before'])} "
            f"phi3_after={sci(0.0)} "
            f"rAUx0_before={sci(0.0)} rAUx0_after={sci(0.0)} "
            f"rAUx12_before={sci(0.0)} rAUx12_after={sci(0.0)} "
            f"nut0_before={sci(0.0)} nut0_after={sci(0.0)} "
            f"nut12_before={sci(0.0)} nut12_after={sci(0.0)} "
            f"omega0_before={sci(0.0)} omega0_after={sci(0.0)} "
            f"omega12_before={sci(0.0)} omega12_after={sci(0.0)} "
            "momentum_improved=0 k_improved=0 omega_improved=0 "
            "mass_improved=0 original_guards=0 all_blocks_improved=0 "
            "mass_closed=0 six_blocks_closed=0 private_trial=1 "
            "commit_authorized=0 committed=0 qualified=0 "
            "reason=V71 private SST transport failed bounds"
        )
    evaluated = int(form == "evaluated")
    reason = "none" if evaluated else ("V73 SST source differences do not close")
    return (
        head + f"evaluated={evaluated:d} merit_ratio={sci(spec['merit'])} "
        f"worst_growth={sci(spec['growth'])} "
        f"mass_before={sci(INITIAL)} mass_after={sci(spec['mass_after'])} "
        f"phi3_before={sci(BEFORE['phi3_before'])} "
        f"phi3_after={sci(-1.1e-3)} "
        f"rAUx0_before={sci(BEFORE['rAUx0_before'])} "
        f"rAUx0_after={sci(2.51)} "
        f"rAUx12_before={sci(BEFORE['rAUx12_before'])} "
        f"rAUx12_after={sci(2.76)} "
        f"nut0_before={sci(BEFORE['nut0_before'])} "
        f"nut0_after={sci(1.1e-5)} "
        f"nut12_before={sci(BEFORE['nut12_before'])} "
        f"nut12_after={sci(1.3e-5)} "
        f"omega0_before={sci(BEFORE['omega0_before'])} "
        f"omega0_after={sci(2.0e-4)} "
        f"omega12_before={sci(BEFORE['omega12_before'])} "
        f"omega12_after={sci(-1.0e-4)} "
        f"momentum_improved={spec['momentum']:d} "
        f"k_improved={spec['k']:d} omega_improved={spec['omega']:d} "
        f"mass_improved={spec['mass_improved']:d} "
        f"original_guards={spec['guards']:d} "
        f"all_blocks_improved={spec['all_blocks']:d} "
        "mass_closed=0 six_blocks_closed=0 private_trial=1 "
        "commit_authorized=0 committed=0 qualified=0 "
        f"reason={reason}"
    )


def _source_line(index, cell):
    gamma, fraction = DIRECTIONS[index]
    scale = 1.0 if cell == 0 else 2.0
    parts = [value * scale for value in (1.0e-4, -2.0e-5, 3.0e-5, -1.0e-5, 5.0e-6)]
    total = sum(parts)
    names = (
        "convection_delta",
        "diffusion_delta",
        "production_delta",
        "destruction_delta",
        "cross_delta",
    )
    fields = " ".join(f"{name}={sci(value)}" for name, value in zip(names, parts))
    return (
        f"{SOURCE} iteration=23 retry=8 gamma={sci(gamma)} "
        f"pressure_fraction={sci(fraction)} cell={cell:d} {fields} "
        f"sum={sci(total)} omega_raw_delta={sci(total)} "
        "private_trial=1 committed=0 qualified=0"
    )


def nominal_v73(observe_failure=False, all_unevaluated=False):
    """Producer-form campaign; baseline is the V69 log."""
    baseline, candidate = nominal_v72()
    forms = []
    for index in range(len(DIRECTIONS)):
        if all_unevaluated or index == 5:
            forms.append("early")
        elif observe_failure and index == 11:
            forms.append("observe")
        else:
            forms.append("evaluated")
    sources = []
    for index, form in enumerate(forms):
        if form == "evaluated":
            sources.append(_source_line(index, 0))
            sources.append(_source_line(index, 12))
        elif form == "observe":
            sources.append(_source_line(index, 0))
    directions = [_direction_line(index, form) for index, form in enumerate(forms)]
    evaluated = [i for i, form in enumerate(forms) if form == "evaluated"]
    guards = sum(_spec(i)["guards"] for i in evaluated)
    simultaneous = sum(_spec(i)["all_blocks"] for i in evaluated)
    smallest = (
        sci(min(_spec(i)["mass_after"] for i in evaluated)) if evaluated else "inf"
    )
    summary = (
        f"{SUMMARY} iteration=23 evaluated={len(evaluated):d} "
        f"original_guards_ok={guards:d} "
        f"simultaneous_descent={simultaneous:d} "
        f"initial_mass={sci(INITIAL)} smallest_mass={smallest} "
        "native_momentum_linear_recertified=0 "
        "native_sst_transport_recertified=0 commit_authorized=0 "
        "committed=0 qualified=0"
    )
    block = sources + directions + [summary]
    lines = candidate.split("\n")
    anchor = next(
        i
        for i, line in enumerate(lines)
        if line.startswith("BFS_JOINT_FIXED_POINT_V72 ")
    )
    lines[anchor:anchor] = block
    expected = {
        "v73_trials": len(DIRECTIONS),
        "evaluated": len(evaluated),
        "guards_ok": guards,
        "simultaneous_descent": simultaneous,
        "committed": 0,
        "qualified": False,
    }
    return baseline, "\n".join(lines), expected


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


def move_line(text, tag, index, before_tag):
    lines = text.split("\n")
    positions = [i for i, line in enumerate(lines) if line.startswith(tag + " ")]
    line = lines.pop(positions[index])
    anchor = next(
        i for i, item in enumerate(lines) if item.startswith(before_tag + " ")
    )
    lines.insert(anchor, line)
    return "\n".join(lines)


class NominalTests(unittest.TestCase):
    def test_nominal_output(self):
        baseline, candidate, expected = nominal_v73()
        self.assertEqual(audit(baseline, candidate), expected)

    def test_observe_failure_keeps_partial_source(self):
        baseline, candidate, expected = nominal_v73(observe_failure=True)
        self.assertEqual(audit(baseline, candidate), expected)

    def test_all_unevaluated_smallest_mass_inf(self):
        baseline, candidate, expected = nominal_v73(all_unevaluated=True)
        self.assertEqual(audit(baseline, candidate), expected)

    def test_merit_failure_form_is_producer_form(self):
        # Merit evaluation throws after mass/phi are set: inf merit,
        # zero cells and flags, nonzero mass_after is legitimate.
        baseline, candidate, expected = nominal_v73()
        candidate = edit_line(
            candidate,
            DIRECTION,
            5,
            f"mass_after={sci(0.0)}",
            f"mass_after={sci(5.0e-4)}",
        )
        self.assertEqual(audit(baseline, candidate), expected)

    def test_crlf_and_banner_tolerated(self):
        baseline, candidate, expected = nominal_v73()
        text = "solver banner\n" + candidate.replace("\n", "\r\n")
        self.assertEqual(audit(baseline, text), expected)


class ForgeryTests(unittest.TestCase):
    def reject(self, candidate, baseline=None):
        if baseline is None:
            baseline, _, _ = nominal_v73()
        with self.assertRaises((ValueError, TypeError)):
            audit(baseline, candidate)

    def test_non_text_rejected(self):
        baseline, candidate, _ = nominal_v73()
        for bad in (None, b"log", 23, ["line"]):
            with self.subTest(bad=type(bad).__name__):
                with self.assertRaises((ValueError, TypeError)):
                    audit(bad, candidate)
                with self.assertRaises((ValueError, TypeError)):
                    audit(baseline, bad)
        self.reject(candidate + "\x00\n")
        self.reject(candidate + "x" * 70000 + "\n")

    def test_history_forgeries(self):
        baseline, candidate, _ = nominal_v73()
        cases = {
            "history changed": mutate(
                candidate,
                "GLOBAL_SAME_OPERATOR_COMMITTED_V65 iteration=22",
                "GLOBAL_SAME_OPERATOR_COMMITTED_V65 iteration=21",
            ),
            "no V72 evidence": "\n".join(
                line
                for line in candidate.split("\n")
                if not line.startswith(
                    (
                        "BFS_JOINT_FIXED_POINT_V72 ",
                        "BFS_JOINT_CERTIFICATE_V72 ",
                        "BFS_JOINT_SUMMARY_V72 ",
                        "BFS_SST_RC_TRANSACTION_V70 ",
                    )
                )
            ),
            "V74 row": candidate + "BFS_FIXED_DIRECTION_V74 "
            "iteration=23 committed=0 qualified=0\n",
            "V75 row": candidate + "BFS_SST_BUDGET_V75 "
            "iteration=23 committed=0 qualified=0\n",
            "V76 row": candidate + "BFS_SST_BLOCK_V76 "
            "iteration=23 committed=0 qualified=0\n",
            "V71 row": candidate + "BFS_JOINT_PICARD_V71 "
            "iteration=23 committed=0 qualified=0\n",
            "V70 row": candidate + "BFS_SST_RC_CONSERVATIVE_V70 "
            "iteration=23 committed=0 qualified=0\n",
            "glued V73 prefix": candidate
            + "X"
            + DIRECTION
            + " iteration=23 committed=0 qualified=0\n",
            "indented V73 row": candidate
            + " "
            + DIRECTION
            + " iteration=23 committed=0 qualified=0\n",
            "embedded V73 summary": candidate
            + "note "
            + SUMMARY
            + " evaluated=24 committed=0 qualified=0\n",
            "qualification claim": candidate + "qualified=1\n",
        }
        for name, forged in cases.items():
            with self.subTest(name=name):
                self.reject(forged)
        with self.subTest(name="V73 row in baseline"):
            self.reject(
                candidate,
                baseline
                + candidate.split("\n")[
                    next(
                        i
                        for i, line in enumerate(candidate.split("\n"))
                        if line.startswith(SUMMARY + " ")
                    )
                ]
                + "\n",
            )
        with self.subTest(name="baseline is candidate"):
            self.reject(candidate, candidate)

    def test_block_position_forgeries(self):
        _, candidate, _ = nominal_v73()
        cases = {
            "summary before directions": move_line(candidate, SUMMARY, 0, DIRECTION),
            "source after directions": move_line(candidate, SOURCE, 0, SUMMARY),
            "direction before sources": move_line(candidate, DIRECTION, 0, SOURCE),
            "summary after V72 attempts": move_line(
                candidate, SUMMARY, 0, "BFS_JOINT_CERTIFICATE_V72"
            ),
            "duplicate summary": candidate.replace(SUMMARY + " ", SUMMARY + " ", 1)
            + next(
                line for line in candidate.split("\n") if line.startswith(SUMMARY + " ")
            )
            + "\n",
            "missing summary": drop_line(candidate, SUMMARY, 0),
            "missing direction": drop_line(candidate, DIRECTION, 23),
            "directions reordered": self._swap_directions(candidate),
        }
        for name, forged in cases.items():
            with self.subTest(name=name):
                self.reject(forged)

    @staticmethod
    def _swap_directions(candidate):
        lines = candidate.split("\n")
        positions = [
            i for i, line in enumerate(lines) if line.startswith(DIRECTION + " ")
        ]
        first, second = positions[0], positions[1]
        lines[first], lines[second] = lines[second], lines[first]
        return "\n".join(lines)

    def test_direction_forgeries(self):
        _, candidate, expected = nominal_v73()
        gamma0 = sci(DIRECTIONS[0][0])
        cases = {
            "extra field": edit_line(
                candidate, DIRECTION, 0, "private_trial=1", "extra=1 private_trial=1"
            ),
            "missing field": edit_line(
                candidate, DIRECTION, 0, f" nut0_after={sci(1.1e-5)}", ""
            ),
            "reordered fields": edit_line(
                candidate,
                DIRECTION,
                0,
                f"merit_ratio={sci(0.93)} worst_growth={sci(1.1)}",
                f"worst_growth={sci(1.1)} merit_ratio={sci(0.93)}",
            ),
            "duplicate key": edit_line(
                candidate, DIRECTION, 0, "evaluated=1", "evaluated=1 evaluated=0"
            ),
            "garbage token": edit_line(
                candidate, DIRECTION, 0, "private_trial=1", "garbage private_trial=1"
            ),
            "plain gamma": mutate(
                mutate(candidate, f"gamma={gamma0}", "gamma=0.0078125"),
                f"gamma={gamma0}",
                "gamma=0.0078125",
            ),
            "unapproved gamma": mutate(
                mutate(candidate, f"gamma={gamma0}", f"gamma={sci(0.1)}"),
                f"gamma={gamma0}",
                f"gamma={sci(0.1)}",
            ),
            "plain mass": edit_line(
                candidate,
                DIRECTION,
                0,
                f"mass_after={sci(5.0e-4)}",
                "mass_after=0.0005",
            ),
            "plus mass": edit_line(
                candidate,
                DIRECTION,
                0,
                f"mass_after={sci(5.0e-4)}",
                "mass_after=+" + sci(5.0e-4),
            ),
            "underscore mass": edit_line(
                candidate,
                DIRECTION,
                0,
                f"mass_after={sci(5.0e-4)}",
                "mass_after=5_0e-04",
            ),
            "underflow mass": edit_line(
                candidate,
                DIRECTION,
                0,
                f"mass_after={sci(5.0e-4)}",
                "mass_after=5.000000000000e-999",
            ),
            "negative zero mass": edit_line(
                candidate,
                DIRECTION,
                0,
                f"mass_after={sci(5.0e-4)}",
                "mass_after=-0.000000000000e+00",
            ),
            "nan merit": edit_line(
                candidate, DIRECTION, 0, f"merit_ratio={sci(0.93)}", "merit_ratio=nan"
            ),
            "inf merit evaluated": edit_line(
                candidate, DIRECTION, 0, f"merit_ratio={sci(0.93)}", "merit_ratio=inf"
            ),
            "evaluated two": edit_line(
                mutate(
                    candidate,
                    f"evaluated={expected['evaluated']:d} ",
                    f"evaluated={expected['evaluated'] + 1:d} ",
                ),
                DIRECTION,
                0,
                "evaluated=1",
                "evaluated=2",
            ),
            "evaluated plus": edit_line(
                candidate, DIRECTION, 0, "evaluated=1", "evaluated=+1"
            ),
            "guards two": edit_line(
                mutate(
                    candidate,
                    f"original_guards_ok={expected['guards_ok']:d} ",
                    f"original_guards_ok={expected['guards_ok'] + 1:d} ",
                ),
                DIRECTION,
                0,
                "original_guards=1",
                "original_guards=2",
            ),
            "all blocks two": edit_line(
                mutate(
                    candidate,
                    f"simultaneous_descent={expected['simultaneous_descent']:d} ",
                    f"simultaneous_descent={expected['simultaneous_descent'] + 1:d} ",
                ),
                DIRECTION,
                0,
                "all_blocks_improved=1",
                "all_blocks_improved=2",
            ),
            "private trial zero": edit_line(
                candidate, DIRECTION, 0, "private_trial=1", "private_trial=0"
            ),
            "committed": edit_line(
                candidate, DIRECTION, 0, "committed=0", "committed=1"
            ),
            "qualified": edit_line(
                candidate, DIRECTION, 0, "qualified=0", "qualified=1"
            ),
            "commit authorized": edit_line(
                candidate, DIRECTION, 0, "commit_authorized=0", "commit_authorized=1"
            ),
            "iteration forged": edit_line(
                candidate, DIRECTION, 0, "iteration=23", "iteration=24"
            ),
            "retry forged": edit_line(candidate, DIRECTION, 0, "retry=8", "retry=9"),
            "reason none unevaluated": edit_line(
                candidate,
                DIRECTION,
                5,
                "reason=V71 private SST transport failed bounds",
                "reason=none",
            ),
            "reason forged evaluated": edit_line(
                candidate, DIRECTION, 0, "reason=none", "reason=forged"
            ),
            "reason missing": edit_line(candidate, DIRECTION, 0, " reason=none", ""),
            "mass before drift": edit_line(
                candidate,
                DIRECTION,
                0,
                f"mass_before={sci(INITIAL)}",
                f"mass_before={sci(7.0e-4)}",
            ),
            "phi before drift": edit_line(
                candidate,
                DIRECTION,
                0,
                f"phi3_before={sci(BEFORE['phi3_before'])}",
                f"phi3_before={sci(-1.0e-3)}",
            ),
            "rau before drift": edit_line(
                candidate,
                DIRECTION,
                0,
                f"rAUx0_before={sci(BEFORE['rAUx0_before'])}",
                f"rAUx0_before={sci(2.6)}",
            ),
            "mass improved flipped": edit_line(
                candidate, DIRECTION, 0, "mass_improved=1", "mass_improved=0"
            ),
            "all blocks flipped": edit_line(
                candidate,
                DIRECTION,
                0,
                "all_blocks_improved=1",
                "all_blocks_improved=0",
            ),
            "guards flipped": edit_line(
                candidate, DIRECTION, 0, "original_guards=1", "original_guards=0"
            ),
            "mass closed forged": edit_line(
                candidate, DIRECTION, 0, "mass_closed=0", "mass_closed=1"
            ),
            "six blocks two": edit_line(
                candidate, DIRECTION, 0, "six_blocks_closed=0", "six_blocks_closed=2"
            ),
            "early row carries guards": edit_line(
                candidate, DIRECTION, 5, "original_guards=0", "original_guards=1"
            ),
            "early row carries cells": edit_line(
                candidate,
                DIRECTION,
                5,
                f"rAUx0_before={sci(0.0)}",
                f"rAUx0_before={sci(BEFORE['rAUx0_before'])}",
            ),
        }
        for name, forged in cases.items():
            with self.subTest(name=name):
                self.reject(forged)

    def test_source_forgeries(self):
        _, candidate, _ = nominal_v73()
        cases = {
            "extra field": edit_line(
                candidate, SOURCE, 0, "private_trial=1", "extra=1 private_trial=1"
            ),
            "missing sum": edit_line(candidate, SOURCE, 0, f" sum={sci(1.05e-4)}", ""),
            "reordered fields": edit_line(
                candidate,
                SOURCE,
                0,
                f"sum={sci(1.05e-4)} omega_raw_delta={sci(1.05e-4)}",
                f"omega_raw_delta={sci(1.05e-4)} sum={sci(1.05e-4)}",
            ),
            "sum inconsistent": edit_line(
                candidate, SOURCE, 0, f"sum={sci(1.05e-4)}", f"sum={sci(9.0e-4)}"
            ),
            "parts do not close": edit_line(
                candidate,
                SOURCE,
                0,
                f"omega_raw_delta={sci(1.05e-4)}",
                f"omega_raw_delta={sci(2.0e-4)}",
            ),
            "plain delta": edit_line(
                candidate,
                SOURCE,
                0,
                f"cross_delta={sci(5.0e-6)}",
                "cross_delta=0.000005",
            ),
            "wrong cell": edit_line(candidate, SOURCE, 0, "cell=0", "cell=1"),
            "cell leading zero": edit_line(candidate, SOURCE, 0, "cell=0", "cell=00"),
            "duplicate cell": self._duplicate_source(candidate),
            "iteration forged": edit_line(
                candidate, SOURCE, 0, "iteration=23", "iteration=24"
            ),
            "retry forged": edit_line(candidate, SOURCE, 0, "retry=8", "retry=9"),
            "private trial zero": edit_line(
                candidate, SOURCE, 0, "private_trial=1", "private_trial=0"
            ),
            "committed": edit_line(candidate, SOURCE, 0, "committed=0", "committed=1"),
            "gamma mismatch": edit_line(
                candidate,
                SOURCE,
                0,
                f"gamma={sci(DIRECTIONS[0][0])}",
                f"gamma={sci(DIRECTIONS[1][0])}",
            ),
            "missing cell 12": drop_line(candidate, SOURCE, 1),
            "cells swapped": self._swap_sources(candidate, 0, 1),
            "attempts swapped": self._swap_sources(candidate, 0, 2),
            "source for early row": self._source_for_early(candidate),
        }
        for name, forged in cases.items():
            with self.subTest(name=name):
                self.reject(forged)

    @staticmethod
    def _duplicate_source(candidate):
        lines = candidate.split("\n")
        position = next(
            i for i, line in enumerate(lines) if line.startswith(SOURCE + " ")
        )
        lines.insert(position, lines[position])
        return "\n".join(lines)

    @staticmethod
    def _swap_sources(candidate, first, second):
        lines = candidate.split("\n")
        positions = [i for i, line in enumerate(lines) if line.startswith(SOURCE + " ")]
        a, b = positions[first], positions[second]
        lines[a], lines[b] = lines[b], lines[a]
        return "\n".join(lines)

    @staticmethod
    def _source_for_early(candidate):
        lines = candidate.split("\n")
        anchor = next(
            i for i, line in enumerate(lines) if line.startswith(DIRECTION + " ")
        )
        lines.insert(anchor, _source_line(5, 0))
        return "\n".join(lines)

    def test_summary_forgeries(self):
        _, candidate, expected = nominal_v73()
        cases = {
            "iteration forged": edit_line(
                candidate, SUMMARY, 0, "iteration=23", "iteration=24"
            ),
            "retry added": edit_line(
                candidate, SUMMARY, 0, "iteration=23", "iteration=23 retry=8"
            ),
            "evaluated count": edit_line(
                candidate,
                SUMMARY,
                0,
                f"evaluated={expected['evaluated']:d}",
                f"evaluated={expected['evaluated'] + 1:d}",
            ),
            "guards count": edit_line(
                candidate,
                SUMMARY,
                0,
                f"original_guards_ok={expected['guards_ok']:d}",
                f"original_guards_ok={expected['guards_ok'] + 1:d}",
            ),
            "simultaneous count": edit_line(
                candidate,
                SUMMARY,
                0,
                f"simultaneous_descent={expected['simultaneous_descent']:d}",
                f"simultaneous_descent={expected['simultaneous_descent'] + 1:d}",
            ),
            "initial mass drift": edit_line(
                candidate,
                SUMMARY,
                0,
                f"initial_mass={sci(INITIAL)}",
                f"initial_mass={sci(7.0e-4)}",
            ),
            "smallest mass drift": edit_line(
                candidate,
                SUMMARY,
                0,
                f"smallest_mass={sci(5.0e-4)}",
                f"smallest_mass={sci(4.0e-4)}",
            ),
            "smallest mass inf": edit_line(
                candidate,
                SUMMARY,
                0,
                f"smallest_mass={sci(5.0e-4)}",
                "smallest_mass=inf",
            ),
            "count leading zero": edit_line(
                candidate,
                SUMMARY,
                0,
                f"evaluated={expected['evaluated']:d}",
                f"evaluated=0{expected['evaluated']:d}",
            ),
            "native momentum": edit_line(
                candidate,
                SUMMARY,
                0,
                "native_momentum_linear_recertified=0",
                "native_momentum_linear_recertified=1",
            ),
            "native sst": edit_line(
                candidate,
                SUMMARY,
                0,
                "native_sst_transport_recertified=0",
                "native_sst_transport_recertified=1",
            ),
            "commit authorized": edit_line(
                candidate, SUMMARY, 0, "commit_authorized=0", "commit_authorized=1"
            ),
            "extra field": edit_line(
                candidate, SUMMARY, 0, "committed=0", "extra=1 committed=0"
            ),
            "missing initial mass": edit_line(
                candidate, SUMMARY, 0, f" initial_mass={sci(INITIAL)}", ""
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
        baseline, candidate, self.expected = nominal_v73()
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
                self.assertIn("V73_AUDIT_FAIL", stderr)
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

    def test_symlink_log_refused(self):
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
        self.assertIn("V73_AUDIT_FAIL", stderr)
        self.assertNotIn("Traceback", stderr)


if __name__ == "__main__":
    unittest.main()
