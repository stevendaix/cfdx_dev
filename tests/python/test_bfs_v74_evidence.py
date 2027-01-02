"""Fail-closed V74 BFS152 fixed-direction and wall-regime audit.

Run with --baseline/--log/--output to audit a real BFS152 campaign,
or without options for falsification tests. No output can certify a
physical BFS convergence: every V74 cycle is a private trial with
no commit path, and the wall audit is not OpenFOAM equivalence.

Producer contract (``steady_incompressible_solver.h``,
``bfs_single_direction_continuation_v74.h``,
``bfs_wall_regime_v74.h``): the fixed-direction continuation and
the wall-regime audit are independent opt-ins, each requiring the
V72 fixed-point run (hence V71/V69/V68/V65, V70 disabled), so a
campaign may carry either block or both. At iteration 23 retry 8,
after the optional V73 block and immediately before the V72
attempt rows, the producer emits one contiguous V74 block: up to
eight ``BFS_FIXED_DIRECTION_V74`` rows (``scientific<<
setprecision(12)``, fixed field order) repeating one direction
from the V72 final private state, then one
``BFS_FIXED_DIRECTION_SUMMARY_V74`` row, then one
``BFS_WALL_REGIME_V74`` row and ``BFS_WALL_FACE_V74`` rows for
wall faces owned by cells 0/12 only. A cycle is selected exactly
when the unchanged V65 guards, strict reassembled-mass descent,
same-scale merit descent and nonincreasing physical groups all
hold; the loop stops at the first rejected cycle, at a selected
mass-closed cycle, or after eight cycles, and the summary status
says which. A cycle failing before its merit evaluation keeps
zero after-metrics/flags and the exception text as ``reason``.
A continuation failing before its first cycle emits only the
``diagnostic_rejected`` summary form, and a wall audit failing
before classification emits only the ``comparable=0`` regime
form; both are legitimate evidence, not missing blocks. The
baseline is the V69 log, exactly as for the V72/V73 audits: the
candidate with its V74 block removed must pass the hardened V73
audit (when V73 rows are present) or the hardened V72 audit
against that baseline, so the full V65/V68/V69/V72(/V73) history
is validated, not merely compared. V75/V76 rows are separate
experiments on top of V74 and may not appear in either log.
Anything else -- duplicated/extra/reordered fields, coerced
numbers, incoherent counters, flags, reasons, status or wall
classification, a qualification claim, symlinked or aliased
evidence -- fails closed instead of being reinterpreted.
"""

import argparse
import json
import os
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

from scripts import audit_bfs_v69_sst_rc_picard as _v69
from scripts import audit_bfs_v72_fixed_point as _v72
from tests.python import test_bfs_v73_evidence as _v73

ROW = "BFS_FIXED_DIRECTION_V74"
SUMMARY = "BFS_FIXED_DIRECTION_SUMMARY_V74"
WALL = "BFS_WALL_REGIME_V74"
FACE = "BFS_WALL_FACE_V74"
_TAGS = (ROW, SUMMARY, WALL, FACE)

# V75/V76 are separate experiments on top of V74 (the V75 observer
# is also the only source of an evaluated-but-rejected free-text
# reason, so such a row cannot occur in a V75-free log either).
_FORBIDDEN = (
    "BFS_SST_ARGMAX_V75",
    "BFS_SST_BUDGET_V75",
    "BFS_SST_BUDGET_SUMMARY_V75",
    "BFS_SST_BLOCK_V76",
)

_MAX_CYCLES = 8
_MASS_TOLERANCE = 1e-10
_ZERO = f"{0.0:.12e}"
_REASON_GUARDS = "V65_guards"
_REASON_MASS = "reassembled_mass_not_decreasing"
_REASON_MERIT = "same_scale_merit_not_decreasing"
_REASON_GROUPS = "one_or_more_physical_groups_increasing"
_KNOWN_REASONS = frozenset(
    {_REASON_GUARDS, _REASON_MASS, _REASON_MERIT, _REASON_GROUPS}
)
_STATUS_FAILED = "failed_closed_no_monotone_common_state_direction"
_STATUS_CLOSED = "physical_mass_closed_no_native_linear_certificates"
_STATUS_BUDGET = "bounded_cycle_budget_exhausted"

_BLOCKS = ("Ux", "Uy", "Uz", "continuity", "k", "omega")
_ROW_RE = re.compile(
    r"BFS_FIXED_DIRECTION_V74 iteration=(\S+) retry=(\S+) "
    r"cycle=(\S+) evaluated=(\S+) selected=(\S+) "
    r"mass_before=(\S+) mass_after=(\S+) "
    r"merit_before=(\S+) merit_after=(\S+) "
    r"v65_ratio=(\S+) worst_growth=(\S+) guards=(\S+) "
    r"mass_descent=(\S+) relevant_groups_nonincreasing=(\S+) "
    r"phi3_before=(\S+) phi3_after=(\S+) "
    r"rAU0_before=(\S+) rAU0_after=(\S+) "
    r"rAU12_before=(\S+) rAU12_after=(\S+) "
    r"nut0_before=(\S+) nut0_after=(\S+) "
    r"nut12_before=(\S+) nut12_after=(\S+) "
    + " ".join(rf"{name}_before=(\S+) {name}_after=(\S+)" for name in _BLOCKS)
    + r" mass_closed=(\S+) six_closed=(\S+) "
    r"private_trial=1 committed=0 qualified=0 reason=(\S.*)"
)
_ROW_NAMES = (
    "iteration",
    "retry",
    "cycle",
    "evaluated",
    "selected",
    "mass_before",
    "mass_after",
    "merit_before",
    "merit_after",
    "v65_ratio",
    "worst_growth",
    "guards",
    "mass_descent",
    "relevant_groups_nonincreasing",
    "phi3_before",
    "phi3_after",
    "rAU0_before",
    "rAU0_after",
    "rAU12_before",
    "rAU12_after",
    "nut0_before",
    "nut0_after",
    "nut12_before",
    "nut12_after",
    *(f"{name}_{side}" for name in _BLOCKS for side in ("before", "after")),
    "mass_closed",
    "six_closed",
    "reason",
)
_CHAIN_FIELDS = (
    "mass",
    "merit",
    "phi3",
    "rAU0",
    "rAU12",
    "nut0",
    "nut12",
    *_BLOCKS,
)
_SUMMARY_FIELDS = (
    "iteration",
    "cycles",
    "private_accepted",
    "mass_before",
    "mass_after",
    "mass_closed",
    "native_momentum",
    "native_sst",
    "committed",
    "qualified",
    "status",
)
_SUMMARY_REJECTED_RE = re.compile(
    r"BFS_FIXED_DIRECTION_SUMMARY_V74 iteration=23 "
    r"private_accepted=0 committed=0 qualified=0 "
    r"status=diagnostic_rejected reason=(\S.*)"
)
_WALL_FIELDS = (
    "iteration",
    "faces",
    "wall_resolved",
    "buffer",
    "log_layer",
    "out_of_range",
    "corner_owners",
    "min_yplus_spalding",
    "max_yplus_spalding",
    "omega_step_gap",
    "omega_blended_gap",
    "wall_nut_gap",
    "active_openfoam_triplet",
    "openfoam_equivalent",
    "qualified",
)
_WALL_REJECTED_RE = re.compile(
    r"BFS_WALL_REGIME_V74 iteration=23 comparable=0 qualified=0 "
    r"reason=(\S.*)"
)
_FACE_FIELDS = (
    "iteration",
    "face",
    "owner",
    "yplus_spalding",
    "yplus_k",
    "omega_owner",
    "omega_step",
    "omega_blended",
    "omega_viscous6",
    "omega_viscous60",
    "nut_spalding",
    "nut_owner",
    "qualified",
)
# omega_step in the log branch is viscous6 * beta1*yplus_k /
# (6*kappa*cmu**0.25) with the producer's default constants.
_STEP_LOG_FACTOR = 0.075 / (6.0 * 0.41 * 0.09**0.25)


def _check_reason(reason):
    if reason != reason.strip() or any(
        marker in reason for marker in (*_TAGS, *_FORBIDDEN, *_v73._TAGS)
    ):
        raise ValueError("malformed V74 reason evidence")


def _le_state(value, threshold):
    """``value <= threshold`` on the unprinted double, or None.

    The 12-decimal printing rounds by at most half a mantissa ulp
    (relative 5e-13), so a printed value within 1e-12 relative of
    the threshold may lie on either side; anything further is
    decisive.
    """
    return _v72._gate_state(value, threshold)


def _descent_state(after, before):
    """Producer strict descent ``after < before*(1-1e-12)``."""
    if after < before * (1 - 1e-12) * (1 - 2e-12):
        return True
    if after >= before * (1 - 1e-12) * (1 + 2e-12):
        return False
    return None


def _mass_descent_state(after, before):
    """Producer ``after <= 1e-10 or after < before*(1-1e-12)``."""
    closed = _le_state(after, _MASS_TOLERANCE)
    descent = _descent_state(after, before)
    if closed is True or descent is True:
        return True
    if closed is False and descent is False:
        return False
    return None


def _group_state(after, before):
    """Producer ``after <= before*(1+1e-10)+1e-13`` for one group."""
    limit = before * (1 + 1e-10) + 1e-13
    if after <= limit * (1 - 2e-12):
        return True
    if after > limit * (1 + 2e-12) + 1e-25:
        return False
    return None


def _row(line, index):
    match = _ROW_RE.fullmatch(line)
    if match is None:
        raise ValueError(f"malformed {ROW} evidence")
    raw = dict(zip(_ROW_NAMES, match.groups(), strict=True))
    if raw["iteration"] != "23" or raw["retry"] != "8" or raw["cycle"] != str(index):
        raise ValueError("V74 cycle outside its bounded pilot retry")
    _check_reason(raw["reason"])
    row = {
        "evaluated": _v69._flag(raw["evaluated"], "evaluated"),
        "selected": _v69._flag(raw["selected"], "selected"),
        "reason": raw["reason"],
        "tokens": raw,
    }
    for name in (
        "guards",
        "mass_descent",
        "relevant_groups_nonincreasing",
        "mass_closed",
        "six_closed",
    ):
        row[name] = _v69._flag(raw[name], name)
    for name in (
        "mass_before",
        "mass_after",
        "merit_before",
        "merit_after",
        "v65_ratio",
        "worst_growth",
        "nut0_before",
        "nut0_after",
        "nut12_before",
        "nut12_after",
        *(f"{block}_{side}" for block in _BLOCKS for side in ("before", "after")),
    ):
        row[name] = _v69._scientific(raw[name], name, nonnegative=True)
    for name in (
        "phi3_before",
        "phi3_after",
        "rAU0_before",
        "rAU0_after",
        "rAU12_before",
        "rAU12_after",
    ):
        row[name] = _v69._scientific(raw[name], name)
    # merit is the max of the six scaled blocks on the producer,
    # before and after alike, so the printed token is one of them.
    for side in ("before", "after"):
        blocks = [row[f"{block}_{side}"] for block in _BLOCKS]
        tokens = [raw[f"{block}_{side}"] for block in _BLOCKS]
        if row[f"merit_{side}"] != max(blocks) or (raw[f"merit_{side}"] not in tokens):
            raise ValueError("V74 merit contradicts its six blocks")
    if not row["evaluated"]:
        # Failure before the merit evaluation: the producer
        # defaults survive untouched (zero after-metrics/flags).
        if (
            row["selected"]
            or row["reason"] in _KNOWN_REASONS
            or (row["reason"] == "none")
        ):
            raise ValueError("unevaluated V74 cycle carries a verdict")
        if any(
            row[name]
            for name in (
                "guards",
                "mass_descent",
                "relevant_groups_nonincreasing",
                "mass_closed",
                "six_closed",
            )
        ) or any(
            raw[name] != _ZERO
            for name in (
                "mass_after",
                "merit_after",
                "v65_ratio",
                "worst_growth",
                "phi3_after",
                "rAU0_after",
                "rAU12_after",
                "nut0_after",
                "nut12_after",
                *(f"{block}_after" for block in _BLOCKS),
            )
        ):
            raise ValueError("unevaluated V74 cycle carries evidence")
        return row
    # Unchanged V65 guards: joint growth and monotone merit gates
    # on the trial against the committed original state.
    joint = _le_state(row["worst_growth"], 1.20)
    monotone = _le_state(row["v65_ratio"], 0.995)
    if row["guards"] and (joint is False or monotone is False):
        raise ValueError("guards contradicts v65_ratio/worst_growth")
    if not row["guards"] and (joint is not False and monotone is not False):
        raise ValueError("guards contradicts v65_ratio/worst_growth")
    # v65_ratio is merit_after over the fixed original merit, so
    # the implied original merit is one constant across cycles.
    if (row["merit_after"] == 0.0) != (row["v65_ratio"] == 0.0):
        raise ValueError("v65_ratio contradicts merit_after")
    row["original_merit"] = (
        row["merit_after"] / row["v65_ratio"] if row["v65_ratio"] else None
    )
    mass_state = _mass_descent_state(row["mass_after"], row["mass_before"])
    if row["mass_descent"] and mass_state is False:
        raise ValueError("mass_descent contradicts its masses")
    if not row["mass_descent"] and mass_state is True:
        raise ValueError("mass_descent contradicts its masses")
    merit_state = _descent_state(row["merit_after"], row["merit_before"])
    groups = [
        _group_state(
            max(row[f"{block}_after"] for block in _BLOCKS[:3]),
            max(row[f"{block}_before"] for block in _BLOCKS[:3]),
        ),
        *(
            _group_state(row[f"{block}_after"], row[f"{block}_before"])
            for block in _BLOCKS[3:]
        ),
    ]
    if row["relevant_groups_nonincreasing"] and any(state is False for state in groups):
        raise ValueError("relevant groups contradict their blocks")
    if not row["relevant_groups_nonincreasing"] and all(
        state is True for state in groups
    ):
        raise ValueError("relevant groups contradict their blocks")
    if row["mass_closed"] and (_le_state(row["mass_after"], _MASS_TOLERANCE) is False):
        raise ValueError("false V74 mass closure")
    # Selection is the conjunction, and the reason names the
    # first failing condition in producer priority order.
    allowed = set()
    if not row["guards"]:
        allowed.add(_REASON_GUARDS)
    elif not row["mass_descent"]:
        allowed.add(_REASON_MASS)
    else:
        if merit_state is not True:
            allowed.add(_REASON_MERIT)
        if merit_state is not False and not (row["relevant_groups_nonincreasing"]):
            allowed.add(_REASON_GROUPS)
    if row["selected"]:
        if allowed or merit_state is False or row["reason"] != "none":
            raise ValueError("V74 private state selected without every guard")
    elif row["reason"] not in allowed:
        raise ValueError("V74 rejection reason contradicts its row")
    return row


def _summary(line):
    rejected = _SUMMARY_REJECTED_RE.fullmatch(line)
    if rejected is not None:
        _check_reason(rejected.group(1))
        return {"rejected": True}
    raw = _v69._fields(line, SUMMARY, _SUMMARY_FIELDS)
    if (
        raw["native_momentum"] != "0"
        or raw["native_sst"] != "0"
        or raw["committed"] != "0"
        or raw["qualified"] != "0"
    ):
        raise ValueError("private V74 result unlawfully committed")
    if raw["iteration"] != "23":
        raise ValueError("V74 summary outside its pilot iteration")
    return {
        "rejected": False,
        "cycles": _v69._count(raw["cycles"], "cycles", _MAX_CYCLES, 1),
        "private_accepted": _v69._count(
            raw["private_accepted"], "private_accepted", _MAX_CYCLES
        ),
        "mass_before_token": raw["mass_before"],
        "mass_after_token": raw["mass_after"],
        "mass_closed": _v69._flag(raw["mass_closed"], "mass_closed"),
        "status": raw["status"],
    }


def _wall(line):
    rejected = _WALL_REJECTED_RE.fullmatch(line)
    if rejected is not None:
        _check_reason(rejected.group(1))
        return {"rejected": True, "faces": 0}
    raw = _v69._fields(line, WALL, _WALL_FIELDS)
    if raw["openfoam_equivalent"] != "0" or raw["qualified"] != "0":
        raise ValueError("V74 claims false OpenFOAM equivalence")
    if raw["iteration"] != "23":
        raise ValueError("V74 wall audit outside its pilot iteration")
    wall = {"rejected": False}
    wall["faces"] = _v69._count(raw["faces"], "faces", minimum=1)
    for name in (
        "wall_resolved",
        "buffer",
        "log_layer",
        "out_of_range",
        "corner_owners",
    ):
        wall[name] = _v69._count(raw[name], name, wall["faces"])
    if (
        sum(
            wall[name]
            for name in ("wall_resolved", "buffer", "log_layer", "out_of_range")
        )
        != wall["faces"]
    ):
        raise ValueError("V74 missing wall faces from classification")
    if 2 * wall["corner_owners"] > wall["faces"]:
        raise ValueError("corner_owners contradicts the face count")
    for name in ("min_yplus_spalding", "max_yplus_spalding"):
        wall[name] = _v69._scientific(raw[name], name, nonnegative=True)
    if wall["min_yplus_spalding"] > wall["max_yplus_spalding"]:
        raise ValueError("wall yplus range is inverted")
    for name in ("omega_step_gap", "omega_blended_gap", "wall_nut_gap"):
        wall[name] = _v69._scientific(raw[name], name, nonnegative=True)
        if wall[name] > 1.0:
            raise ValueError("wall relative gap above one")
    _v69._flag(raw["active_openfoam_triplet"], "active_openfoam_triplet")
    low, high = wall["min_yplus_spalding"], wall["max_yplus_spalding"]
    # Categories are yplus <=1, (1,30), [30,300], >300; the
    # printed extrema must not decisively contradict the counts.
    checks = (
        (wall["wall_resolved"] > 0, _le_state(low, 1.0)),
        (wall["wall_resolved"] == 0, _le_state(low, 1.0)),
        (wall["out_of_range"] > 0, _le_state(high, 300.0)),
        (wall["out_of_range"] == 0, _le_state(high, 300.0)),
    )
    if checks[0][0] and checks[0][1] is False:
        raise ValueError("wall_resolved contradicts min yplus")
    if checks[1][0] and checks[1][1] is True:
        raise ValueError("min yplus contradicts wall_resolved")
    if checks[2][0] and checks[2][1] is True:
        raise ValueError("out_of_range contradicts max yplus")
    if checks[3][0] and checks[3][1] is False:
        raise ValueError("max yplus contradicts out_of_range")
    if wall["buffer"] and (
        _le_state(low, 30.0) is False or _le_state(high, 1.0) is True
    ):
        raise ValueError("buffer contradicts the yplus range")
    if wall["log_layer"] and (
        _le_state(high, 30.0) is True or _le_state(low, 300.0) is False
    ):
        raise ValueError("log_layer contradicts the yplus range")
    if wall["wall_resolved"] == wall["faces"] and (_le_state(high, 1.0) is False):
        raise ValueError("all wall_resolved contradicts max yplus")
    if wall["buffer"] == wall["faces"] and (
        _le_state(low, 1.0) is True or _le_state(high, 30.0) is False
    ):
        raise ValueError("all buffer contradicts the yplus range")
    if wall["log_layer"] == wall["faces"] and (
        _le_state(low, 30.0) is True or _le_state(high, 300.0) is False
    ):
        raise ValueError("all log_layer contradicts the yplus range")
    if wall["out_of_range"] == wall["faces"] and (_le_state(low, 300.0) is True):
        raise ValueError("all out_of_range contradicts min yplus")
    return wall


def _face(line, wall, nut_before):
    raw = _v69._fields(line, FACE, _FACE_FIELDS)
    if raw["qualified"] != "0":
        raise ValueError("V74 wall face unlawfully qualified")
    if raw["iteration"] != "23" or raw["owner"] not in ("0", "12"):
        raise ValueError("V74 wall face outside cells 0/12")
    face = {"face": _v69._count(raw["face"], "face"), "owner": raw["owner"]}
    for name in ("yplus_spalding", "yplus_k", "nut_spalding", "nut_owner"):
        face[name] = _v69._scientific(raw[name], name, nonnegative=True)
    for name in (
        "omega_owner",
        "omega_step",
        "omega_blended",
        "omega_viscous6",
        "omega_viscous60",
    ):
        face[name] = _v69._scientific(raw[name], name, nonnegative=True)
        if face[name] == 0.0:
            raise ValueError("V74 wall omega evidence is not positive")
    if abs(face["omega_viscous60"] - 10.0 * face["omega_viscous6"]) > (
        1e-9 * face["omega_viscous60"]
    ):
        raise ValueError("omega_viscous60 is not ten viscous6")
    yplus = face["yplus_spalding"]
    if yplus < wall["min_yplus_spalding"] * (1 - 1e-12) or (
        yplus > wall["max_yplus_spalding"] * (1 + 1e-12)
    ):
        raise ValueError("wall face yplus outside the regime range")
    if yplus <= 1.0 * (1 - 1e-12):
        face["category"] = "wall_resolved"
    elif yplus > 300.0 * (1 + 1e-12):
        face["category"] = "out_of_range"
    elif 1.0 * (1 + 1e-12) < yplus < 30.0 * (1 - 1e-12):
        face["category"] = "buffer"
    elif 30.0 * (1 + 1e-12) <= yplus <= 300.0 * (1 - 1e-12):
        face["category"] = "log_layer"
    else:
        face["category"] = None
    # Stepwise reference: viscous below yplus_k=11.06, the log
    # branch (a fixed multiple of viscous6) at or above it. At
    # yplus_k=0 the blended reference is viscous as well.
    if face["yplus_k"] < 11.06 * (1 - 1e-12):
        if raw["omega_step"] != raw["omega_viscous6"]:
            raise ValueError("omega_step is not the viscous reference")
    elif face["yplus_k"] >= 11.06 * (1 + 1e-12):
        expected = face["omega_viscous6"] * _STEP_LOG_FACTOR * face["yplus_k"]
        if abs(face["omega_step"] - expected) > 1e-9 * expected:
            raise ValueError("omega_step contradicts its log branch")
    if face["yplus_k"] == 0.0 and (raw["omega_blended"] != raw["omega_viscous6"]):
        raise ValueError("omega_blended is not viscous at yplus_k=0")
    for field, gap in (
        ("omega_step", "omega_step_gap"),
        ("omega_blended", "omega_blended_gap"),
    ):
        face_gap = abs(face["omega_owner"] - face[field]) / max(
            face["omega_owner"], face[field]
        )
        if face_gap > wall[gap] * (1 + 1e-9) + 1e-12:
            raise ValueError("wall face gap exceeds the regime max")
    if nut_before is not None and (raw["nut_owner"] != nut_before[raw["owner"]]):
        raise ValueError("wall nut_owner is not the audited state")
    return face


def _v73_before_tokens(lines):
    """Before-state tokens of the first filled V73 direction."""
    for line in lines:
        if not line.startswith(_v73.DIRECTION + " "):
            continue
        fields = dict(
            token.split("=", 1) for token in line.split(" ")[1:] if "=" in token
        )
        if fields.get("merit_ratio") in (None, "inf"):
            continue
        return {
            "mass": fields["mass_before"],
            "phi3": fields["phi3_before"],
            "rAU0": fields["rAUx0_before"],
            "rAU12": fields["rAUx12_before"],
            "nut0": fields["nut0_before"],
            "nut12": fields["nut12_before"],
        }
    return None


def audit(baseline, log, require_wall=True):
    """Audit a V74 candidate log against its V69 baseline log."""
    if not isinstance(require_wall, bool):
        raise TypeError("require_wall must be a bool")
    base_lines = _v69._lines(baseline, "baseline log")
    cand_lines = _v69._lines(log, "experimental log")
    for lines in (base_lines, cand_lines):
        if any(marker in line for line in lines for marker in _FORBIDDEN):
            raise ValueError("V75/V76 evidence in V74 comparison")
    if any(tag in line for line in base_lines for tag in _TAGS):
        raise ValueError("baseline must not carry V74 probes")
    block = []
    for index, line in enumerate(cand_lines):
        present = [tag for tag in _TAGS if tag in line]
        if not present:
            continue
        if (
            len(present) != 1
            or line.count(present[0]) != 1
            or not line.startswith(present[0] + " ")
        ):
            raise ValueError("malformed V74 evidence placement")
        block.append(index)
    if not block or block != list(range(block[0], block[0] + len(block))):
        raise ValueError("V74 evidence is missing or not contiguous")
    following = block[-1] + 1
    if following >= len(cand_lines) or not cand_lines[following].startswith(
        _v72.ATTEMPT + " "
    ):
        raise ValueError("V74 block does not precede the V72 attempts")
    stripped_lines = [
        line for index, line in enumerate(cand_lines) if index not in set(block)
    ]
    stripped = "\n".join(stripped_lines)
    has_v73 = any(tag in line for line in stripped_lines for tag in _v73._TAGS)
    if has_v73:
        if block[0] == 0 or not cand_lines[block[0] - 1].startswith(_v73.SUMMARY + " "):
            raise ValueError("V74 block does not follow the V73 block")
        _v73.audit(baseline, stripped)
    else:
        _v72.audit(baseline, stripped)
    v72_summary = next(
        line for line in stripped_lines if line.startswith(_v72.SUMMARY + " ")
    )
    final_mass_token = _v69._fields(v72_summary, _v72.SUMMARY, _v72._SUMMARY_FIELDS)[
        "final_mass"
    ]
    v73_before = _v73_before_tokens(stripped_lines) if has_v73 else None

    rows = [cand_lines[index] for index in block]
    kinds = [line.split(" ", 1)[0] for line in rows]
    # Producer order: cycles, summary, wall regime, wall faces;
    # each of the fixed-direction and wall parts is optional, but
    # a summary/wall line, when present, is unique.
    order = {ROW: 0, SUMMARY: 1, WALL: 2, FACE: 3}
    if kinds != sorted(kinds, key=order.__getitem__) or (
        kinds.count(SUMMARY) > 1 or kinds.count(WALL) > 1
    ):
        raise ValueError("V74 evidence is duplicated or out of order")
    cycles = [
        _row(line, index + 1)
        for index, line in enumerate(
            line for line in rows if line.startswith(ROW + " ")
        )
    ]
    summaries = [_summary(line) for line in rows if line.startswith(SUMMARY + " ")]
    walls = [_wall(line) for line in rows if line.startswith(WALL + " ")]
    summary = summaries[0] if summaries else None
    wall = walls[0] if walls else None
    if cycles and summary is None:
        raise ValueError("V74 cycles without their summary")
    if summary is not None and summary["rejected"] and cycles:
        raise ValueError("rejected V74 summary carries cycles")
    if summary is not None and not summary["rejected"] and not cycles:
        raise ValueError("V74 summary without its cycles")
    if require_wall and wall is None:
        raise ValueError("V74 wall regime evidence is required")
    face_lines = [line for line in rows if line.startswith(FACE + " ")]
    if face_lines and (wall is None or wall["rejected"]):
        raise ValueError("V74 wall faces without a wall regime")

    selected = 0
    if cycles:
        if cycles[0]["tokens"]["mass_before"] != final_mass_token:
            raise ValueError("V74 does not start from the V72 final state")
        if v73_before is not None:
            for name, token in v73_before.items():
                if cycles[0]["tokens"][f"{name}_before"] != token:
                    raise ValueError("V74 and V73 do not share one source state")
        originals = [
            row["original_merit"]
            for row in cycles
            if row["evaluated"] and row["original_merit"] is not None
        ]
        if originals and max(originals) > min(originals) * (1 + 1e-9):
            raise ValueError("v65_ratio implies two original merits")
        for index, row in enumerate(cycles):
            last = index == len(cycles) - 1
            if row["selected"]:
                selected += 1
                if not last and row["mass_closed"]:
                    raise ValueError("V74 continued after mass closure")
            elif not last:
                raise ValueError("V74 continued after a rejected cycle")
            if index:
                previous = cycles[index - 1]
                for name in _CHAIN_FIELDS:
                    if (
                        row["tokens"][f"{name}_before"]
                        != (previous["tokens"][f"{name}_after"])
                    ):
                        raise ValueError(
                            "V74 cycle does not start where the previous ended"
                        )
        last = cycles[-1]
        if (
            last["selected"]
            and not last["mass_closed"]
            and (len(cycles) != _MAX_CYCLES)
        ):
            raise ValueError("V74 stopped before its cycle budget")
        if not last["selected"]:
            status = _STATUS_FAILED
            final_token = last["tokens"]["mass_before"]
        elif last["mass_closed"]:
            status = _STATUS_CLOSED
            final_token = last["tokens"]["mass_after"]
        else:
            status = _STATUS_BUDGET
            final_token = last["tokens"]["mass_after"]
        if (
            summary["cycles"] != len(cycles)
            or summary["private_accepted"] != selected
            or summary["mass_before_token"] != final_mass_token
            or summary["mass_after_token"] != final_token
            or summary["mass_closed"] != (last["selected"] and last["mass_closed"])
            or summary["status"] != status
        ):
            raise ValueError("V74 summary contradicts its cycles")

    nut_before = None
    if cycles:
        nut_before = {
            "0": cycles[0]["tokens"]["nut0_before"],
            "12": cycles[0]["tokens"]["nut12_before"],
        }
    elif v73_before is not None:
        nut_before = {"0": v73_before["nut0"], "12": v73_before["nut12"]}
    faces = [_face(line, wall, nut_before) for line in face_lines]
    if len({face["face"] for face in faces}) != len(faces):
        raise ValueError("duplicated V74 wall face")
    if wall is not None and not wall["rejected"]:
        for category in ("wall_resolved", "buffer", "log_layer", "out_of_range"):
            printed = sum(face["category"] == category for face in faces)
            if printed > wall[category]:
                raise ValueError("printed wall faces exceed their category count")
    return {
        "authoritative_trial_lines": sum(
            line.startswith("GLOBAL_SAME_OPERATOR_TRIAL_V65 ") for line in cand_lines
        ),
        "private_attempts": len(cycles),
        "private_selected": selected,
        "wall_faces": wall["faces"] if wall else 0,
        "production_commits": 0,
        "convergence_certified": False,
    }


def falsify():
    from tests.python.test_bfs_v74_evidence_validation import (
        nominal_v74,
    )

    baseline, log, expected = nominal_v74()
    assert audit(baseline, log) == expected
    for variant in (
        "mass_closed",
        "budget",
        "unevaluated",
        "rejected_summary",
        "rejected_wall",
        "wall_only",
        "with_v73",
    ):
        base, candidate, wanted = nominal_v74(variant)
        assert audit(base, candidate) == wanted, variant
    base, candidate, wanted = nominal_v74("fixed_only")
    assert audit(base, candidate, require_wall=False) == wanted
    attacks = [
        (
            baseline,
            log.replace(
                "GLOBAL_SAME_OPERATOR_COMMITTED_V65 iteration=22",
                "GLOBAL_SAME_OPERATOR_COMMITTED_V65 iteration=21",
                1,
            ),
        ),
        (baseline, log.replace("committed=0", "committed=1", 1)),
        (baseline, log.replace("private_trial=1", "private_trial=0", 1)),
        (baseline, log.replace("selected=1", "selected=0", 1)),
        (baseline, log.replace("guards=1", "guards=0", 1)),
        (baseline, log.replace("reason=none", "reason=V65_guards", 1)),
        (
            baseline,
            log.replace(
                "status=failed_closed_no_monotone_common_state_direction",
                "status=bounded_cycle_budget_exhausted",
                1,
            ),
        ),
        (baseline, log.replace("native_momentum=0", "native_momentum=1", 1)),
        (baseline, log.replace("openfoam_equivalent=0", "openfoam_equivalent=1", 1)),
        (baseline, log.replace("wall_resolved=1", "wall_resolved=2", 1)),
        (baseline, log + "BFS_SST_BUDGET_V75 iteration=23 qualified=0\n"),
        (baseline, log + "BFS_SST_BLOCK_V76 iteration=23 qualified=0\n"),
        (log, log),
        (baseline, baseline),
    ]
    for i, (base, candidate) in enumerate(attacks):
        try:
            audit(base, candidate)
        except (ValueError, TypeError):
            continue
        raise AssertionError(f"attack {i} passed")
    print("V74_EVIDENCE_FALSIFICATION_PASS cases=" + str(len(attacks)))


def _check_output(sources, output):
    if output.is_symlink():
        raise ValueError("output must not be a symlink")
    for protected in (*sources, Path(__file__)):
        if protected.resolve() == output.resolve():
            raise ValueError("output must not overwrite the V74 evidence")
        if (
            output.exists()
            and protected.exists()
            and os.path.samefile(protected, output)
        ):
            raise ValueError("output must not overwrite the V74 evidence")


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    parser.add_argument("--baseline", type=Path)
    parser.add_argument("--log", type=Path)
    parser.add_argument("--output", type=Path)
    arguments = sys.argv[1:] if argv is None else argv
    options = [token.split("=", 1)[0] for token in arguments if token.startswith("--")]
    if len(options) != len(set(options)):
        parser.error("duplicated option")
    args = parser.parse_args(arguments)
    if not arguments:
        falsify()
        return 0
    if not (args.baseline and args.log and args.output):
        parser.error("--baseline, --log and --output are required together")
    try:
        _check_output((args.baseline, args.log), args.output)
        result = audit(_v72._read_log(args.baseline), _v72._read_log(args.log))
        serialized = (
            json.dumps(result, indent=2, sort_keys=True, allow_nan=False) + "\n"
        )
        _v72._write_atomic(args.output, serialized)
    except (OSError, ValueError, TypeError) as error:
        print(f"V74_AUDIT_FAIL: {error}", file=sys.stderr)
        return 3
    print(json.dumps(result, sort_keys=True, allow_nan=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
