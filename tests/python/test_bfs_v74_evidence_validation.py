"""Fail-closed validation for the V74 fixed-direction/wall auditor.

Producer contract (``steady_incompressible_solver.h``,
``bfs_single_direction_continuation_v74.h``,
``bfs_wall_regime_v74.h``): the fixed-direction continuation and
the wall-regime audit are independent opt-ins, each requiring the
V72 fixed-point run (hence V71/V69/V68/V65, V70 disabled). At
iteration 23 retry 8, after the optional V73 block and immediately
before the V72 attempt rows, one contiguous V74 block carries up
to eight private cycles from the V72 final state, their summary,
the wall regime row and wall-face rows for owners 0/12. Selection
is the conjunction of the unchanged V65 guards, strict mass
descent, merit descent and nonincreasing groups; the loop stops
at the first rejection, at a selected mass-closed cycle, or after
eight cycles. A pre-cycle continuation failure emits only the
``diagnostic_rejected`` summary and a pre-classification wall
failure only the ``comparable=0`` regime row. The baseline is the
V69 log: the candidate minus its V74 block must pass the hardened
V73 (when present) or V72 audit against it. V75/V76 rows may not
appear. Anything else must fail closed.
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
from tests.python.test_bfs_v73_evidence_validation import nominal_v73
from tests.python.test_bfs_v74_evidence import audit, main

ROW = "BFS_FIXED_DIRECTION_V74"
SUMMARY = "BFS_FIXED_DIRECTION_SUMMARY_V74"
WALL = "BFS_WALL_REGIME_V74"
FACE = "BFS_WALL_FACE_V74"
INITIAL = 6.0e-4  # V72 summary final_mass of the nominal fixture
ORIGINAL_MERIT = 0.25
BLOCKS = ("Ux", "Uy", "Uz", "continuity", "k", "omega")
# omega_step log branch: viscous6 * beta1*yplus_k/(6*kappa*cmu^.25)
STEP_LOG_FACTOR = 0.075 / (6.0 * 0.41 * 0.09**0.25)


def _state(mass, blocks, phi3, rau, nut):
    return {
        "mass": mass,
        "blocks": blocks,
        "phi3": phi3,
        "rAU0": rau[0],
        "rAU12": rau[1],
        "nut0": nut[0],
        "nut12": nut[1],
    }


S0 = _state(
    6.0e-4,
    (0.20, 0.18, 0.01, 0.15, 0.12, 0.19),
    -1.25e-3,
    (2.5, 2.75),
    (1.0e-5, 1.2e-5),
)
S1 = _state(
    5.0e-4,
    (0.19, 0.17, 0.01, 0.14, 0.11, 0.18),
    -1.1e-3,
    (2.51, 2.76),
    (1.1e-5, 1.3e-5),
)
S2 = _state(
    4.5e-4,
    (0.18, 0.16, 0.01, 0.13, 0.10, 0.17),
    -1.0e-3,
    (2.52, 2.77),
    (1.2e-5, 1.4e-5),
)
REJECTED = _state(
    4.4e-4,
    (0.175, 0.155, 0.01, 0.125, 0.095, 0.165),
    -0.95e-3,
    (2.53, 2.78),
    (1.25e-5, 1.45e-5),
)
CLOSED = _state(
    5.0e-11,
    (0.19, 0.17, 0.01, 0.14, 0.11, 0.18),
    -1.1e-3,
    (2.51, 2.76),
    (1.1e-5, 1.3e-5),
)


def _cycle_line(
    index,
    before,
    after,
    growth=1.1,
    guards=1,
    mass_descent=1,
    relevant=1,
    selected=1,
    reason="none",
    mass_closed=0,
    six_closed=0,
):
    merit_before = max(before["blocks"])
    merit_after = max(after["blocks"])
    blocks = " ".join(
        f"{name}_before={sci(before['blocks'][i])} "
        f"{name}_after={sci(after['blocks'][i])}"
        for i, name in enumerate(BLOCKS)
    )
    return (
        f"{ROW} iteration=23 retry=8 cycle={index:d} evaluated=1 "
        f"selected={selected:d} mass_before={sci(before['mass'])} "
        f"mass_after={sci(after['mass'])} "
        f"merit_before={sci(merit_before)} "
        f"merit_after={sci(merit_after)} "
        f"v65_ratio={sci(merit_after / ORIGINAL_MERIT)} "
        f"worst_growth={sci(growth)} guards={guards:d} "
        f"mass_descent={mass_descent:d} "
        f"relevant_groups_nonincreasing={relevant:d} "
        f"phi3_before={sci(before['phi3'])} "
        f"phi3_after={sci(after['phi3'])} "
        f"rAU0_before={sci(before['rAU0'])} "
        f"rAU0_after={sci(after['rAU0'])} "
        f"rAU12_before={sci(before['rAU12'])} "
        f"rAU12_after={sci(after['rAU12'])} "
        f"nut0_before={sci(before['nut0'])} "
        f"nut0_after={sci(after['nut0'])} "
        f"nut12_before={sci(before['nut12'])} "
        f"nut12_after={sci(after['nut12'])} {blocks} "
        f"mass_closed={mass_closed:d} six_closed={six_closed:d} "
        f"private_trial=1 committed=0 qualified=0 reason={reason}"
    )


def _unevaluated_line(index, before):
    blocks = " ".join(
        f"{name}_before={sci(before['blocks'][i])} {name}_after={sci(0.0)}"
        for i, name in enumerate(BLOCKS)
    )
    return (
        f"{ROW} iteration=23 retry=8 cycle={index:d} evaluated=0 "
        f"selected=0 mass_before={sci(before['mass'])} "
        f"mass_after={sci(0.0)} "
        f"merit_before={sci(max(before['blocks']))} "
        f"merit_after={sci(0.0)} v65_ratio={sci(0.0)} "
        f"worst_growth={sci(0.0)} guards=0 mass_descent=0 "
        f"relevant_groups_nonincreasing=0 "
        f"phi3_before={sci(before['phi3'])} phi3_after={sci(0.0)} "
        f"rAU0_before={sci(before['rAU0'])} rAU0_after={sci(0.0)} "
        f"rAU12_before={sci(before['rAU12'])} rAU12_after={sci(0.0)} "
        f"nut0_before={sci(before['nut0'])} nut0_after={sci(0.0)} "
        f"nut12_before={sci(before['nut12'])} nut12_after={sci(0.0)} "
        f"{blocks} mass_closed=0 six_closed=0 private_trial=1 "
        "committed=0 qualified=0 "
        "reason=V71 private SST transport failed bounds"
    )


def _summary_line(cycles, accepted, mass_after, status, mass_closed=0):
    return (
        f"{SUMMARY} iteration=23 cycles={cycles:d} "
        f"private_accepted={accepted:d} mass_before={sci(INITIAL)} "
        f"mass_after={sci(mass_after)} mass_closed={mass_closed:d} "
        "native_momentum=0 native_sst=0 committed=0 qualified=0 "
        f"status={status}"
    )


def _wall_lines():
    regime = (
        f"{WALL} iteration=23 faces=4 wall_resolved=1 buffer=1 "
        "log_layer=1 out_of_range=1 corner_owners=1 "
        f"min_yplus_spalding={sci(0.5)} "
        f"max_yplus_spalding={sci(400.0)} "
        f"omega_step_gap={sci(0.3)} omega_blended_gap={sci(0.2)} "
        f"wall_nut_gap={sci(0.4)} active_openfoam_triplet=0 "
        "openfoam_equivalent=0 qualified=0"
    )
    step0 = 100.0 * STEP_LOG_FACTOR * 20.0
    face0 = (
        f"{FACE} iteration=23 face=101 owner=0 "
        f"yplus_spalding={sci(0.5)} yplus_k={sci(20.0)} "
        f"omega_owner={sci(130.0)} omega_step={sci(step0)} "
        f"omega_blended={sci(120.0)} omega_viscous6={sci(100.0)} "
        f"omega_viscous60={sci(1000.0)} nut_spalding={sci(8.0e-6)} "
        f"nut_owner={sci(1.0e-5)} qualified=0"
    )
    face12 = (
        f"{FACE} iteration=23 face=205 owner=12 "
        f"yplus_spalding={sci(50.0)} yplus_k={sci(5.0)} "
        f"omega_owner={sci(210.0)} omega_step={sci(200.0)} "
        f"omega_blended={sci(205.0)} omega_viscous6={sci(200.0)} "
        f"omega_viscous60={sci(2000.0)} "
        f"nut_spalding={sci(1.5e-5)} nut_owner={sci(1.2e-5)} "
        "qualified=0"
    )
    return [regime, face0, face12]


def _nominal_cycles():
    return [
        _cycle_line(1, S0, S1),
        _cycle_line(2, S1, S2, growth=1.05),
        _cycle_line(
            3, S2, REJECTED, growth=1.3, guards=0, selected=0, reason="V65_guards"
        ),
    ]


def _budget_cycles():
    states = []
    for i in range(9):
        merit = 0.20 - 0.01 * i
        states.append(
            _state(
                INITIAL * 0.9**i,
                (merit, merit - 0.02, 0.01, merit - 0.05, merit - 0.08, merit - 0.01),
                -1.25e-3 + 0.05e-3 * i,
                (2.5 + 0.01 * i, 2.75 + 0.01 * i),
                ((1.0 + 0.1 * i) * 1e-5, (1.2 + 0.1 * i) * 1e-5),
            )
        )
    cycles = [_cycle_line(i + 1, states[i], states[i + 1]) for i in range(8)]
    return cycles, states[-1]["mass"]


def nominal_v74(variant="nominal"):
    """Producer-form campaign; baseline is the V69 log."""
    if variant == "with_v73":
        baseline, candidate, _ = nominal_v73()
    else:
        baseline, candidate = nominal_v72()
    wall = _wall_lines()
    if variant in ("nominal", "with_v73", "fixed_only", "rejected_wall"):
        cycles = _nominal_cycles()
        summary = _summary_line(
            3,
            2,
            S2["mass"],
            "failed_closed_no_monotone_common_state_direction",
        )
        block = cycles + [summary]
        attempts, selected, faces = 3, 2, 4
        if variant == "rejected_wall":
            block += [
                (
                    f"{WALL} iteration=23 comparable=0 qualified=0 "
                    "reason=V74 wall audit needs wall faces"
                )
            ]
            faces = 0
        elif variant != "fixed_only":
            block += wall
        if variant == "fixed_only":
            faces = 0
    elif variant == "mass_closed":
        block = [
            _cycle_line(1, S0, CLOSED, mass_closed=1),
            _summary_line(
                1,
                1,
                CLOSED["mass"],
                "physical_mass_closed_no_native_linear_certificates",
                mass_closed=1,
            ),
        ] + wall
        attempts, selected, faces = 1, 1, 4
    elif variant == "budget":
        cycles, final_mass = _budget_cycles()
        block = (
            cycles
            + [_summary_line(8, 8, final_mass, "bounded_cycle_budget_exhausted")]
            + wall
        )
        attempts, selected, faces = 8, 8, 4
    elif variant == "unevaluated":
        block = [
            _cycle_line(1, S0, S1),
            _cycle_line(2, S1, S2, growth=1.05),
            _unevaluated_line(3, S2),
            _summary_line(
                3,
                2,
                S2["mass"],
                "failed_closed_no_monotone_common_state_direction",
            ),
        ] + wall
        attempts, selected, faces = 3, 2, 4
    elif variant == "rejected_summary":
        block = [
            (
                f"{SUMMARY} iteration=23 private_accepted=0 "
                "committed=0 qualified=0 status=diagnostic_rejected "
                "reason=V74 invalid bounded fixed-direction domain"
            )
        ] + wall
        attempts, selected, faces = 0, 0, 4
    elif variant == "wall_only":
        block = list(wall)
        attempts, selected, faces = 0, 0, 4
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
        "authoritative_trial_lines": sum(
            line.startswith("GLOBAL_SAME_OPERATOR_TRIAL_V65 ")
            for line in log.split("\n")
        ),
        "private_attempts": attempts,
        "private_selected": selected,
        "wall_faces": faces,
        "production_commits": 0,
        "convergence_certified": False,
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


class NominalTests(unittest.TestCase):
    def test_variants_accepted(self):
        for variant in (
            "nominal",
            "mass_closed",
            "budget",
            "unevaluated",
            "rejected_summary",
            "rejected_wall",
            "wall_only",
            "with_v73",
        ):
            with self.subTest(variant=variant):
                baseline, log, expected = nominal_v74(variant)
                self.assertEqual(audit(baseline, log), expected)

    def test_fixed_only_needs_require_wall_false(self):
        baseline, log, expected = nominal_v74("fixed_only")
        self.assertEqual(audit(baseline, log, require_wall=False), expected)
        with self.assertRaises(ValueError):
            audit(baseline, log)

    def test_api_types(self):
        baseline, log, _ = nominal_v74()
        with self.assertRaises(TypeError):
            audit(None, log)
        with self.assertRaises(TypeError):
            audit(baseline, log, require_wall=1)
        with self.assertRaises(TypeError):
            audit(baseline, log, require_wall="yes")


class FalsificationTests(unittest.TestCase):
    def reject(self, candidate, baseline=None):
        if baseline is None:
            baseline, _, _ = nominal_v74()
        with self.assertRaises((ValueError, TypeError)):
            audit(baseline, candidate)

    def test_placement_and_history(self):
        baseline, log, _ = nominal_v74()
        lines = log.split("\n")
        wall_at = next(i for i, line in enumerate(lines) if line.startswith(WALL + " "))
        swapped = list(lines)
        swapped[wall_at - 1], swapped[wall_at] = (
            swapped[wall_at],
            swapped[wall_at - 1],
        )
        cases = {
            "wall before summary": "\n".join(swapped),
            "duplicate summary": duplicate_line(log, SUMMARY, 0),
            "duplicate wall": duplicate_line(log, WALL, 0),
            "missing summary": drop_line(log, SUMMARY, 0),
            "missing wall": drop_line(log, WALL, 0),
            "V75 budget": log + ("BFS_SST_BUDGET_V75 iteration=23 qualified=0\n"),
            "V75 argmax": log + ("BFS_SST_ARGMAX_V75 iteration=23 qualified=0\n"),
            "V76 block": log + ("BFS_SST_BLOCK_V76 iteration=23 qualified=0\n"),
            "lone V73 summary": mutate(
                log,
                ROW + " ",
                "BFS_POST_SST_SUMMARY_V73 iteration=23\n" + ROW + " ",
            ),
            "block at end": baseline
            + "\n".join(
                line
                for line in log.split("\n")
                if line.startswith((ROW + " ", SUMMARY + " ", WALL + " ", FACE + " "))
            ),
            "history changed": mutate(
                log,
                "GLOBAL_SAME_OPERATOR_COMMITTED_V65 iteration=22",
                "GLOBAL_SAME_OPERATOR_COMMITTED_V65 iteration=21",
            ),
            "baseline is candidate": log,
            "no V74 block": baseline,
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

    def test_row_fields_and_coercion(self):
        _, log, _ = nominal_v74()
        cases = {
            "extra field": edit_line(log, ROW, 0, "reason=none", "reason=none extra=1"),
            "duplicate field": edit_line(log, ROW, 0, "guards=1", "guards=1 guards=0"),
            "reordered": edit_line(
                log, ROW, 0, "evaluated=1 selected=1", "selected=1 evaluated=1"
            ),
            "renamed": edit_line(log, ROW, 0, "phi3_after=", "broken_phi="),
            "plain decimal": edit_line(
                log, ROW, 0, f"mass_after={sci(5.0e-4)}", "mass_after=0.0005"
            ),
            "plus signed": edit_line(
                log, ROW, 0, f"mass_after={sci(5.0e-4)}", f"mass_after=+{sci(5.0e-4)}"
            ),
            "nan": edit_line(
                log, ROW, 0, f"phi3_after={sci(-1.1e-3)}", "phi3_after=nan"
            ),
            "inf": edit_line(
                log, ROW, 0, f"merit_after={sci(0.19)}", "merit_after=inf"
            ),
            "negative mass": edit_line(
                log, ROW, 0, f"mass_after={sci(5.0e-4)}", f"mass_after={sci(-5.0e-4)}"
            ),
            "cycle leading zero": edit_line(log, ROW, 0, "cycle=1", "cycle=01"),
            "evaluated coerced": edit_line(log, ROW, 0, "evaluated=1", "evaluated=01"),
            "selected coerced": edit_line(log, ROW, 0, "selected=1", "selected=2"),
            "iteration forged": edit_line(log, ROW, 0, "iteration=23", "iteration=24"),
            "retry forged": edit_line(log, ROW, 0, "retry=8", "retry=7"),
            "private_trial forged": edit_line(
                log, ROW, 0, "private_trial=1", "private_trial=0"
            ),
            "committed forged": edit_line(log, ROW, 0, "committed=0", "committed=1"),
            "qualified forged": edit_line(log, ROW, 0, "qualified=0", "qualified=1"),
        }
        for name, forged in cases.items():
            with self.subTest(name=name):
                self.reject(forged)

    def test_row_coherence(self):
        _, log, _ = nominal_v74()
        cases = {
            "guards lie": edit_line(
                log, ROW, 0, f"worst_growth={sci(1.1)}", f"worst_growth={sci(1.3)}"
            ),
            "guards flipped": edit_line(log, ROW, 2, "guards=0", "guards=1"),
            "mass_descent flipped": edit_line(
                log, ROW, 0, "mass_descent=1", "mass_descent=0"
            ),
            "relevant flipped": edit_line(
                log,
                ROW,
                0,
                "relevant_groups_nonincreasing=1",
                "relevant_groups_nonincreasing=0",
            ),
            "relevant lie": edit_line(
                log, ROW, 2, f"omega_after={sci(0.165)}", f"omega_after={sci(0.175)}"
            ),
            "merit not max block": edit_line(
                log, ROW, 0, f"merit_after={sci(0.19)}", f"merit_after={sci(0.185)}"
            ),
            "ratio implies other original": edit_line(
                log,
                ROW,
                0,
                f"v65_ratio={sci(0.19 / ORIGINAL_MERIT)}",
                f"v65_ratio={sci(0.70)}",
            ),
            "chain mass": edit_line(
                log, ROW, 1, f"mass_before={sci(5.0e-4)}", f"mass_before={sci(5.1e-4)}"
            ),
            "chain phi3": edit_line(
                log,
                ROW,
                1,
                f"phi3_before={sci(-1.1e-3)}",
                f"phi3_before={sci(-1.2e-3)}",
            ),
            "chain block": edit_line(
                log, ROW, 1, f"Uy_before={sci(0.17)}", f"Uy_before={sci(0.175)}"
            ),
            "start mass not V72 final": edit_line(
                log, ROW, 0, f"mass_before={sci(INITIAL)}", f"mass_before={sci(6.1e-4)}"
            ),
            "selected flipped": edit_line(log, ROW, 0, "selected=1", "selected=0"),
            "rejected selected": edit_line(log, ROW, 2, "selected=0", "selected=1"),
            "reason wrong priority": edit_line(
                log,
                ROW,
                2,
                "reason=V65_guards",
                "reason=reassembled_mass_not_decreasing",
            ),
            "reason on selected": edit_line(
                log, ROW, 0, "reason=none", "reason=V65_guards"
            ),
            "free reason evaluated": edit_line(
                log, ROW, 2, "reason=V65_guards", "reason=observer exploded"
            ),
            "false mass closure": edit_line(
                log, ROW, 0, "mass_closed=0", "mass_closed=1"
            ),
            "continued after rejection": edit_line(
                log, ROW, 1, "selected=1", "selected=0"
            ),
            "early stop": edit_line(
                edit_line(
                    drop_line(log, ROW, 2),
                    SUMMARY,
                    0,
                    "cycles=3",
                    "cycles=2",
                ),
                SUMMARY,
                0,
                "status=failed_closed_no_monotone_common_state_direction",
                "status=bounded_cycle_budget_exhausted",
            ),
        }
        for name, forged in cases.items():
            with self.subTest(name=name):
                self.reject(forged)
        _, closed_log, _ = nominal_v74("mass_closed")
        self.reject(edit_line(closed_log, SUMMARY, 0, "mass_closed=1", "mass_closed=0"))
        _, unevaluated_log, _ = nominal_v74("unevaluated")
        self.reject(
            edit_line(
                unevaluated_log,
                ROW,
                2,
                f"mass_after={sci(0.0)}",
                f"mass_after={sci(4.4e-4)}",
            )
        )
        self.reject(edit_line(unevaluated_log, ROW, 2, "guards=0", "guards=1"))

    def test_summary_forgeries(self):
        _, log, _ = nominal_v74()
        cases = {
            "iteration": edit_line(log, SUMMARY, 0, "iteration=23", "iteration=24"),
            "cycles": edit_line(log, SUMMARY, 0, "cycles=3", "cycles=2"),
            "accepted": edit_line(
                log, SUMMARY, 0, "private_accepted=2", "private_accepted=3"
            ),
            "mass_before": edit_line(
                log,
                SUMMARY,
                0,
                f"mass_before={sci(INITIAL)}",
                f"mass_before={sci(6.1e-4)}",
            ),
            "mass_after": edit_line(
                log,
                SUMMARY,
                0,
                f"mass_after={sci(S2['mass'])}",
                f"mass_after={sci(REJECTED['mass'])}",
            ),
            "mass_closed": edit_line(log, SUMMARY, 0, "mass_closed=0", "mass_closed=1"),
            "native momentum": edit_line(
                log, SUMMARY, 0, "native_momentum=0", "native_momentum=1"
            ),
            "native sst": edit_line(log, SUMMARY, 0, "native_sst=0", "native_sst=1"),
            "status": edit_line(
                log,
                SUMMARY,
                0,
                "status=failed_closed_no_monotone_common_state_direction",
                "status=bounded_cycle_budget_exhausted",
            ),
            "extra field": edit_line(log, SUMMARY, 0, "status=", "extra=1 status="),
            "missing mass": edit_line(
                log, SUMMARY, 0, f" mass_after={sci(S2['mass'])}", ""
            ),
            "rejected with cycles": mutate(
                log,
                next(
                    line for line in log.split("\n") if line.startswith(SUMMARY + " ")
                ),
                f"{SUMMARY} iteration=23 private_accepted=0 "
                "committed=0 qualified=0 "
                "status=diagnostic_rejected reason=boom",
            ),
        }
        for name, forged in cases.items():
            with self.subTest(name=name):
                self.reject(forged)

    def test_wall_forgeries(self):
        _, log, _ = nominal_v74()
        cases = {
            "iteration": edit_line(log, WALL, 0, "iteration=23", "iteration=24"),
            "faces": edit_line(log, WALL, 0, "faces=4", "faces=3"),
            "count sum": edit_line(log, WALL, 0, "buffer=1", "buffer=2"),
            "corner owners": edit_line(
                log, WALL, 0, "corner_owners=1", "corner_owners=3"
            ),
            "min above max": edit_line(
                log,
                WALL,
                0,
                f"min_yplus_spalding={sci(0.5)}",
                f"min_yplus_spalding={sci(500.0)}",
            ),
            "min contradicts resolved": edit_line(
                log,
                WALL,
                0,
                f"min_yplus_spalding={sci(0.5)}",
                f"min_yplus_spalding={sci(2.0)}",
            ),
            "max contradicts out": edit_line(
                log,
                WALL,
                0,
                f"max_yplus_spalding={sci(400.0)}",
                f"max_yplus_spalding={sci(200.0)}",
            ),
            "gap above one": edit_line(
                log, WALL, 0, f"omega_step_gap={sci(0.3)}", f"omega_step_gap={sci(7.0)}"
            ),
            "active flag coerced": edit_line(
                log, WALL, 0, "active_openfoam_triplet=0", "active_openfoam_triplet=2"
            ),
            "openfoam equivalent": edit_line(
                log, WALL, 0, "openfoam_equivalent=0", "openfoam_equivalent=1"
            ),
            "extra field": edit_line(log, WALL, 0, "faces=4", "faces=4 extra=1"),
            "missing corner": edit_line(log, WALL, 0, " corner_owners=1", ""),
        }
        for name, forged in cases.items():
            with self.subTest(name=name):
                self.reject(forged)

    def test_face_forgeries(self):
        _, log, _ = nominal_v74()
        step0 = 100.0 * STEP_LOG_FACTOR * 20.0
        cases = {
            "owner": edit_line(log, FACE, 0, "owner=0", "owner=5"),
            "qualified": edit_line(log, FACE, 0, "qualified=0", "qualified=1"),
            "duplicate face": edit_line(log, FACE, 1, "face=205", "face=101"),
            "yplus outside range": edit_line(
                log,
                FACE,
                1,
                f"yplus_spalding={sci(50.0)}",
                f"yplus_spalding={sci(500.0)}",
            ),
            "viscous60": edit_line(
                log,
                FACE,
                0,
                f"omega_viscous60={sci(1000.0)}",
                f"omega_viscous60={sci(900.0)}",
            ),
            "step viscous branch": edit_line(
                log, FACE, 1, f"omega_step={sci(200.0)}", f"omega_step={sci(210.0)}"
            ),
            "step log branch": edit_line(
                log,
                FACE,
                0,
                f"omega_step={sci(step0)}",
                f"omega_step={sci(step0 * 1.1)}",
            ),
            "blended at yplus_k zero": edit_line(
                log, FACE, 1, f"yplus_k={sci(5.0)}", f"yplus_k={sci(0.0)}"
            ),
            "nut_owner mismatch": edit_line(
                log, FACE, 0, f"nut_owner={sci(1.0e-5)}", f"nut_owner={sci(1.05e-5)}"
            ),
            "gap exceeds regime": edit_line(
                log, FACE, 0, f"omega_owner={sci(130.0)}", f"omega_owner={sci(300.0)}"
            ),
            "extra field": edit_line(
                log, FACE, 0, "qualified=0", "extra=1 qualified=0"
            ),
            "missing nut": edit_line(log, FACE, 0, f" nut_owner={sci(1.0e-5)}", ""),
        }
        for name, forged in cases.items():
            with self.subTest(name=name):
                self.reject(forged)


class CliTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        root = Path(self.tmp.name)
        baseline, candidate, self.expected = nominal_v74()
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

    def test_no_arguments_falsification(self):
        code, stdout, _ = self.run_cli()
        self.assertEqual(code, 0)
        self.assertIn("V74_EVIDENCE_FALSIFICATION_PASS", stdout)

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
                self.assertIn("V74_AUDIT_FAIL", stderr)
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
        self.assertIn("V74_AUDIT_FAIL", stderr)
        self.assertNotIn("Traceback", stderr)


if __name__ == "__main__":
    unittest.main()
