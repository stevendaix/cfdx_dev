"""Fail-closed read-only BFS152 V66 evidence auditor.

Consumes ONLY genuine C++ V65/V66 solver trace lines. The result is a
forensic report, never a physical or NASA validation certificate. A rejected
V65 step is still rejected even when some V66 consistency checks succeed.

Producer contract (``steady_incompressible_solver.h`` and
``bfs_flux_sst_causal_v66.h``): at iterations 22 and 23 only, each V65
trial is preceded by one carrier row, three omega hotspot rows (worst
change / worst trial / worst old) and, at retry 0 or >= 8, one omega
budget row on the worst-trial cell, all ``scientific<<setprecision(12)``
with the same beta; then the V65 trial row itself (``baseline`` only at
iteration 1, ``accepted = baseline or (joint_ok and monotone_ok)``,
``joint_ok`` iff ``largest_growth <= 1.20``, ``monotone_ok`` iff
``ratio <= 0.995``, ``worst_block`` in 0..5, rc/div gaps at most 1e-10,
carrier gaps matching the authoritative phi gaps, coefficient gaps and
relative changes at most 1, an unavailable old rAU gap exactly 0). An
accepted trial is followed by exactly one V65 commit and one V13
committed row; a rejected group halts the log, and no record follows
the terminal ``Converged`` line. Anything else -- duplicate fields
resolved last-wins, junk or unknown tokens, a marker cited in other
text, coerced numbers (``1_0``, ``01``, ``+1``, underflow ``1e-999``),
a qualification claim in any assignment form, symlinked or aliased
evidence -- fails closed instead of being reinterpreted.
"""

from __future__ import annotations

import argparse
import json
import math
import os
import re
import stat
import sys
import tempfile
from pathlib import Path

_MAX_LOG_BYTES = 2 * 1024**3
_MAX_LINE_CHARS = 65536
_MAX_ROWS = 1_000_000
_MAX_ITERATION = 10_000_000
_MAX_FACE = 10_000_000
_CELLS = 152

# Canonical C++ scientific<<setprecision(12) spelling of a double: one
# digit, twelve decimals, signed exponent of at least two digits without
# a superfluous leading zero. inf/nan never match.
_SCIENTIFIC = re.compile(r"-?[0-9]\.[0-9]{12}e[+-](?:[0-9]{2}|[1-9][0-9]{2,})")
# The V13 producer does not fix the stream precision state, so both the
# default and the scientific spellings of a value are accepted there.
_NUMBER = re.compile(r"(?:0|[1-9][0-9]*)(?:\.[0-9]+)?(?:e[+-][0-9]{2,})?")
_INTEGER = re.compile(r"(?:0|[1-9][0-9]*)")
_TERMINAL = re.compile(r"Converged (YES|NO) Iterations (0|[1-9][0-9]*)")
_CONVERGED_TOKEN = re.compile(r"(?<![A-Za-z0-9_])Converged(?![A-Za-z0-9_])")

# A forensic row is never a physical qualification, whatever assignment
# spelling a claim elsewhere in the log uses.
_CLAIM = re.compile(
    r"(?<![A-Za-z0-9_])(?:qualified|qualified_bfs|physical_qualified|"
    r"physically_qualified|physical_qualification|solver_qualified|"
    r"solver_qualified_last|bfs_qualified|committed|convergence_claim)"
    r"[\"']?\s*[:=]\s*[\"']?(?:true|yes|0*1(?:\.0+)?)\b",
    re.IGNORECASE,
)

_MARKERS = (
    "BFS_CARRIER_COHERENCE_V66",
    "BFS_OMEGA_HOTSPOT_V66",
    "BFS_OMEGA_BUDGET_V66",
    "GLOBAL_SAME_OPERATOR_TRIAL_V65",
    "GLOBAL_SAME_OPERATOR_COMMITTED_V65",
    "GLOBAL_NONLINEAR_COMMITTED_V13",
)
_MARKER_TOKEN = {
    marker: re.compile(rf"(?<![A-Za-z0-9_]){marker}") for marker in _MARKERS
}

_CARRIER_FIELDS = (
    "iteration",
    "retry",
    "beta",
    "old_carrier_gap",
    "trial_carrier_gap",
    "old_carrier_div_gap",
    "trial_carrier_div_gap",
    "worst_face",
    "worst_div_cell",
    "old_rau_carrier_gap",
    "trial_rau_carrier_gap",
    "old_rau_carrier_available",
    "trial_rau_carrier_cell",
    "trial_rau_carrier_component",
    "old_nut_carrier_gap",
    "trial_nut_carrier_gap",
    "trial_nut_carrier_cell",
    "rau_change",
    "rau_cell",
    "rau_component",
    "nut_change",
    "nut_cell",
    "omega_change_cell",
    "omega_trial_cell",
    "omega_old_cell",
    "physical_qualified",
    "committed",
)
_HOTSPOT_FIELDS = (
    "iteration",
    "retry",
    "beta",
    "cell",
    "x",
    "y",
    "z",
    "old_raw",
    "trial_raw",
    "delta",
    "omega_old",
    "omega_trial",
    "k_old",
    "k_trial",
    "nut_old",
    "nut_trial",
    "physical_qualified",
    "committed",
)
_BUDGET_FIELDS = (
    "iteration",
    "retry",
    "beta",
    "cell",
    "convection",
    "diffusion",
    "production",
    "destruction",
    "cross",
    "sum",
    "residual_delta",
    "closure",
    "old_row",
    "trial_row",
    "old_wall_flux",
    "trial_wall_flux",
    "owner_constraint",
    "oracle_gap_old",
    "oracle_gap_trial",
    "physical_qualified",
    "committed",
)
_TRIAL_FIELDS = (
    "iteration",
    "retry",
    "beta",
    "baseline",
    "old_merit",
    "trial_merit",
    "ratio",
    "largest_growth",
    "worst_block",
    "joint_ok",
    "monotone_ok",
    "accepted",
    "old_rc_gap",
    "trial_rc_gap",
    "old_div_gap",
    "trial_div_gap",
    "old_authoritative_phi_gap",
    "trial_authoritative_phi_gap",
    "same_state_operator",
    "qualified",
    "committed",
)
_COMMIT_FIELDS = (
    "iteration",
    "merit",
    "ratio",
    "baseline",
    "physical_converged",
    "qualified",
)
_PHYSICAL_FIELDS = (
    "iteration",
    "U",
    "p_continuity",
    "k",
    "omega",
    "nut_closure",
    "merit",
    "converged",
    "qualified",
)


def _scientific(token: str, field: str, *, nonnegative: bool = False) -> float:
    if _SCIENTIFIC.fullmatch(token) is None or (nonnegative and token.startswith("-")):
        raise ValueError(f"invalid numeric evidence: {field}")
    mantissa = token.lstrip("-").split("e", 1)[0]
    if mantissa[0] == "0" and any(char in "123456789" for char in mantissa):
        raise ValueError(f"invalid numeric evidence: {field}")
    value = float(token)
    if not math.isfinite(value) or (
        value == 0.0 and any(char in "123456789" for char in mantissa)
    ):
        raise ValueError(f"invalid numeric evidence: {field}")
    return value


def _number(token: str, field: str) -> float:
    if len(token) > 64 or _NUMBER.fullmatch(token) is None:
        raise ValueError(f"invalid numeric evidence: {field}")
    value = float(token)
    mantissa = token.split("e", 1)[0]
    if not math.isfinite(value) or (
        value == 0.0 and any(char in "123456789" for char in mantissa)
    ):
        raise ValueError(f"invalid numeric evidence: {field}")
    return value


def _count(token: str, field: str, maximum: int, minimum: int = 0) -> int:
    if len(token) > 19 or _INTEGER.fullmatch(token) is None:
        raise ValueError(f"invalid integer evidence: {field}")
    value = int(token)
    if value < minimum or value > maximum:
        raise ValueError(f"integer evidence out of bounds: {field}")
    return value


def _flag(token: str, field: str) -> bool:
    if token not in ("0", "1"):
        raise ValueError(f"invalid flag evidence: {field}")
    return token == "1"


def _fields(line: str, marker: str, names: tuple[str, ...]) -> dict[str, str]:
    tokens = line.split(" ")
    if tokens[0] != marker or len(tokens) != len(names) + 1:
        raise ValueError(f"malformed {marker} evidence")
    row = {}
    for token, name in zip(tokens[1:], names, strict=True):
        key, separator, value = token.partition("=")
        if separator != "=" or key != name or not value:
            raise ValueError(f"malformed {marker} evidence")
        row[name] = value
    return row


def _forensic_flags(raw: dict[str, str]) -> None:
    if raw["physical_qualified"] != "0" or raw["committed"] != "0":
        raise ValueError("forensic probe promoted to physical PASS")


def _carrier(line: str) -> dict:
    raw = _fields(line, _MARKERS[0], _CARRIER_FIELDS)
    _forensic_flags(raw)
    row = {
        "iteration": _count(raw["iteration"], "iteration", _MAX_ITERATION, 1),
        "retry": _count(raw["retry"], "retry", _MAX_ITERATION),
        "beta_token": raw["beta"],
        "beta": _scientific(raw["beta"], "beta", nonnegative=True),
        "worst_face": _count(raw["worst_face"], "worst_face", _MAX_FACE),
        "old_rau_carrier_available": _flag(
            raw["old_rau_carrier_available"], "old_rau_carrier_available"
        ),
    }
    for name in (
        "old_carrier_gap",
        "trial_carrier_gap",
        "old_carrier_div_gap",
        "trial_carrier_div_gap",
    ):
        row[name] = _scientific(raw[name], name, nonnegative=True)
    # Coefficient gaps and relative changes of non-negative arrays are
    # |a-b| / max(|a|, |b|, 1e-300), hence at most 1.
    for name in (
        "old_rau_carrier_gap",
        "trial_rau_carrier_gap",
        "old_nut_carrier_gap",
        "trial_nut_carrier_gap",
        "rau_change",
        "nut_change",
    ):
        row[name] = _scientific(raw[name], name, nonnegative=True)
        if row[name] > 1.0 * (1 + 1e-9):
            raise ValueError(f"coefficient gap above one: {name}")
    for name in (
        "worst_div_cell",
        "trial_rau_carrier_cell",
        "trial_nut_carrier_cell",
        "rau_cell",
        "nut_cell",
        "omega_change_cell",
        "omega_trial_cell",
        "omega_old_cell",
    ):
        row[name] = _count(raw[name], name, _CELLS - 1)
    for name in ("trial_rau_carrier_component", "rau_component"):
        row[name] = _count(raw[name], name, 2)
    if not row["old_rau_carrier_available"] and row["old_rau_carrier_gap"] != 0.0:
        raise ValueError("unavailable old rAU gap is not the producer default")
    return row


def _hotspot(line: str) -> dict:
    raw = _fields(line, _MARKERS[1], _HOTSPOT_FIELDS)
    _forensic_flags(raw)
    row = {
        "iteration": _count(raw["iteration"], "iteration", _MAX_ITERATION, 1),
        "retry": _count(raw["retry"], "retry", _MAX_ITERATION),
        "beta_token": raw["beta"],
        "beta": _scientific(raw["beta"], "beta", nonnegative=True),
        "cell": _count(raw["cell"], "cell", _CELLS - 1),
    }
    for name in ("x", "y", "z", "old_raw", "trial_raw", "delta"):
        row[name] = _scientific(raw[name], name)
    for name in (
        "omega_old",
        "omega_trial",
        "k_old",
        "k_trial",
        "nut_old",
        "nut_trial",
    ):
        row[name] = _scientific(raw[name], name, nonnegative=True)
    if not math.isclose(
        row["trial_raw"] - row["old_raw"], row["delta"], rel_tol=1e-9, abs_tol=1e-12
    ):
        raise ValueError("fake omega signed-row delta")
    return row


def _budget(line: str) -> dict:
    raw = _fields(line, _MARKERS[2], _BUDGET_FIELDS)
    _forensic_flags(raw)
    row = {
        "iteration": _count(raw["iteration"], "iteration", _MAX_ITERATION, 1),
        "retry": _count(raw["retry"], "retry", _MAX_ITERATION),
        "beta_token": raw["beta"],
        "beta": _scientific(raw["beta"], "beta", nonnegative=True),
        "cell": _count(raw["cell"], "cell", _CELLS - 1),
        "owner_constraint": _flag(raw["owner_constraint"], "owner_constraint"),
    }
    for name in (
        "convection",
        "diffusion",
        "production",
        "destruction",
        "cross",
        "sum",
        "residual_delta",
        "closure",
        "old_row",
        "trial_row",
        "old_wall_flux",
        "trial_wall_flux",
    ):
        row[name] = _scientific(raw[name], name)
    for name in ("oracle_gap_old", "oracle_gap_trial"):
        row[name] = _scientific(raw[name], name, nonnegative=True)
    terms = [row[name] for name in _BUDGET_FIELDS[4:9]]
    scale = max(1.0, *(abs(term) for term in terms), abs(row["sum"]))
    if abs(sum(terms) - row["sum"]) > 1e-9 * scale:
        raise ValueError("SST term decomposition does not close")
    row_scale = max(
        1.0, abs(row["trial_row"]), abs(row["old_row"]), abs(row["residual_delta"])
    )
    if abs(
        row["trial_row"] - row["old_row"] - row["residual_delta"]
    ) > 1e-9 * row_scale or abs(
        row["residual_delta"] - row["sum"] - row["closure"]
    ) > 1e-9 * max(scale, row_scale):
        raise ValueError("SST term decomposition does not close")
    for name in ("closure", "oracle_gap_old", "oracle_gap_trial"):
        if abs(row[name]) > 1e-8 * max(1.0, abs(row["trial_row"]), abs(row["old_row"])):
            raise ValueError("unclosed SST FV row")
    return row


def _trial(line: str) -> dict:
    raw = _fields(line, _MARKERS[3], _TRIAL_FIELDS)
    if raw["same_state_operator"] != "1" or raw["qualified"] != "0":
        raise ValueError("fabricated same-state/physical qualification")
    if raw["committed"] != "0":
        raise ValueError("trial record cannot claim a commit")
    row = {
        "iteration": _count(raw["iteration"], "iteration", _MAX_ITERATION, 1),
        "retry": _count(raw["retry"], "retry", _MAX_ITERATION),
        "beta_token": raw["beta"],
        "beta": _scientific(raw["beta"], "beta", nonnegative=True),
        "baseline": _flag(raw["baseline"], "baseline"),
        "old_merit": _scientific(raw["old_merit"], "old_merit", nonnegative=True),
        "trial_merit": _scientific(raw["trial_merit"], "trial_merit", nonnegative=True),
        "ratio": _scientific(raw["ratio"], "ratio", nonnegative=True),
        "largest_growth": _scientific(
            raw["largest_growth"], "largest_growth", nonnegative=True
        ),
        "worst_block": _count(raw["worst_block"], "worst_block", 5),
        "joint_ok": _flag(raw["joint_ok"], "joint_ok"),
        "monotone_ok": _flag(raw["monotone_ok"], "monotone_ok"),
        "accepted": _flag(raw["accepted"], "accepted"),
    }
    for name in (
        "old_rc_gap",
        "trial_rc_gap",
        "old_div_gap",
        "trial_div_gap",
        "old_authoritative_phi_gap",
        "trial_authoritative_phi_gap",
    ):
        row[name] = _scientific(raw[name], name, nonnegative=True)
    if max(row[name] for name in _TRIAL_FIELDS[12:16]) > 1e-10:
        raise ValueError("unclosed independent flux / continuity")
    if row["baseline"] != (row["iteration"] == 1):
        raise ValueError("baseline flag contradicts the iteration")
    # Producer relations, with a band for the 12-decimal printing.
    if row["joint_ok"] and row["largest_growth"] > 1.20 * (1 + 1e-9):
        raise ValueError("joint_ok contradicts largest_growth")
    if not row["joint_ok"] and row["largest_growth"] < 1.20 * (1 - 1e-9):
        raise ValueError("joint_ok contradicts largest_growth")
    if row["monotone_ok"] and row["ratio"] > 0.995 * (1 + 1e-9):
        raise ValueError("monotone_ok contradicts ratio")
    if not row["monotone_ok"] and row["ratio"] < 0.995 * (1 - 1e-9):
        raise ValueError("monotone_ok contradicts ratio")
    if row["accepted"] != (row["baseline"] or (row["joint_ok"] and row["monotone_ok"])):
        raise ValueError("accepted contradicts the producer gate")
    if row["old_merit"] > 0:
        expected = row["trial_merit"] / row["old_merit"]
        if not math.isclose(row["ratio"], expected, rel_tol=1e-9, abs_tol=1e-15):
            raise ValueError("ratio contradicts old/trial merit")
    elif row["trial_merit"] == 0 and row["ratio"] != 0:
        raise ValueError("ratio contradicts old/trial merit")
    return row


def _commit(line: str) -> dict:
    raw = _fields(line, _MARKERS[4], _COMMIT_FIELDS)
    if raw["qualified"] != "0":
        raise ValueError("V65 commit cannot qualify BFS")
    row = {
        "iteration": _count(raw["iteration"], "iteration", _MAX_ITERATION, 1),
        "merit": _scientific(raw["merit"], "merit", nonnegative=True),
        "ratio": _scientific(raw["ratio"], "ratio", nonnegative=True),
        "baseline": _flag(raw["baseline"], "baseline"),
        "physical_converged": _flag(raw["physical_converged"], "physical_converged"),
    }
    if row["baseline"] != (row["iteration"] == 1):
        raise ValueError("commit baseline contradicts the iteration")
    return row


def _physical(line: str) -> dict:
    raw = _fields(line, _MARKERS[5], _PHYSICAL_FIELDS)
    if raw["qualified"] != "0":
        raise ValueError("committed row cannot qualify BFS")
    row = {
        "iteration": _count(raw["iteration"], "iteration", _MAX_ITERATION, 1),
        "converged": _flag(raw["converged"], "converged"),
    }
    for name in ("U", "p_continuity", "k", "omega", "nut_closure", "merit"):
        row[name] = _number(raw[name], name)
    # The merit is a max of the printed components and an unprinted
    # global term; it cannot hide a component.
    if row["merit"] + 1e-12 < (1 - 1e-8) * max(
        row[name] for name in ("U", "p_continuity", "k", "omega", "nut_closure")
    ):
        raise ValueError("committed merit hides a physical component")
    return row


_PARSERS = {
    _MARKERS[0]: ("carrier", _carrier),
    _MARKERS[1]: ("hotspot", _hotspot),
    _MARKERS[2]: ("budget", _budget),
    _MARKERS[3]: ("trial", _trial),
    _MARKERS[4]: ("commit", _commit),
    _MARKERS[5]: ("physical", _physical),
}


def _check_text(text: object, label: str) -> str:
    if not isinstance(text, str):
        raise TypeError(f"{label} evidence must be log text")
    if "\x00" in text or len(text) > _MAX_LOG_BYTES:
        raise ValueError(f"malformed {label} evidence")
    if _CLAIM.search(text):
        raise ValueError("V66 audit cannot qualify BFS")
    return text


def _events(text: str) -> tuple[list[tuple[str, dict, str]], tuple | None]:
    """Relevant records in emission order, plus the terminal line."""
    events: list[tuple[str, dict, str]] = []
    terminal = None
    for line in text.split("\n"):
        line = line.removesuffix("\r")
        if len(line) > _MAX_LINE_CHARS:
            raise ValueError("malformed evidence line")
        if _CONVERGED_TOKEN.search(line):
            match = _TERMINAL.fullmatch(line)
            if match is None or terminal is not None:
                raise ValueError("malformed terminal convergence line")
            terminal = (match.group(1) == "YES", int(match.group(2)), len(events))
            continue
        marker = next(
            (name for name in _MARKERS if _MARKER_TOKEN[name].search(line)),
            None,
        )
        if marker is None:
            continue
        if len(events) > _MAX_ROWS:
            raise ValueError("too many evidence records")
        kind, parser = _PARSERS[marker]
        events.append((kind, parser(line), line))
    return events, terminal


def _sequence(events, terminal, *, allow_v66: bool):
    """Validate emission order; return (trial units, commit count).

    A unit is (trial, carrier, hotspots, budget) with the V66 parts
    ``None`` outside the diagnostic window.
    """
    units = []
    commits = 0
    index = 0
    last_iteration = 0
    halted = False
    while index < len(events):
        if halted:
            raise ValueError("records after a halted iteration")
        kind, row, _ = events[index]
        if kind not in ("carrier", "trial"):
            raise ValueError("record sequence contradicts the producer")
        iteration = row["iteration"]
        if iteration <= last_iteration:
            raise ValueError("iteration sequence contradicts the producer")
        last_iteration = iteration
        retry = 0
        while True:
            carrier = hotspots = budget = None
            if iteration in (22, 23) and allow_v66:
                if index + 5 > len(events):
                    raise ValueError("missing V66 trial evidence")
                group = events[index : index + 5]
                if [item[0] for item in group[:4]] != [
                    "carrier",
                    "hotspot",
                    "hotspot",
                    "hotspot",
                ]:
                    raise ValueError("V66 record sequence contradicts the producer")
                carrier = group[0][1]
                hotspots = [item[1] for item in group[1:4]]
                index += 4
                if retry == 0 or retry >= 8:
                    if index >= len(events) or events[index][0] != "budget":
                        raise ValueError("missing V66 omega budget")
                    budget = events[index][1]
                    index += 1
                elif index < len(events) and events[index][0] == "budget":
                    raise ValueError("alien V66 omega budget")
            if index >= len(events) or events[index][0] != "trial":
                raise ValueError("missing V65 trial evidence")
            trial = events[index][1]
            index += 1
            if trial["iteration"] != iteration or trial["retry"] != retry:
                raise ValueError("trial sequence contradicts the producer")
            for part in (carrier, budget, *(hotspots or [])):
                if part is None:
                    continue
                if (
                    part["iteration"] != iteration
                    or part["retry"] != retry
                    or part["beta_token"] != trial["beta_token"]
                ):
                    raise ValueError("V66 evidence does not match its V65 trial")
            units.append((trial, carrier, hotspots, budget))
            retry += 1
            if trial["accepted"]:
                break
            # A rejection is retried within the iteration, or halts.
            if index >= len(events):
                halted = True
                break
            next_kind, next_row, _ = events[index]
            if next_kind not in ("carrier", "trial") or (
                next_row["iteration"] != iteration
            ):
                halted = True
                break
        if units[-1][0]["accepted"]:
            if index + 2 > len(events):
                raise ValueError("missing V65 commit/physical certificate")
            (commit_kind, commit, _), (physical_kind, physical, _) = events[
                index : index + 2
            ]
            if (
                commit_kind != "commit"
                or physical_kind != "physical"
                or commit["iteration"] != iteration
                or physical["iteration"] != iteration
            ):
                raise ValueError("commit sequence contradicts the producer")
            index += 2
            trial = units[-1][0]
            if not math.isclose(
                trial["trial_merit"], commit["merit"], rel_tol=1e-10, abs_tol=1e-13
            ) or not math.isclose(
                trial["ratio"], commit["ratio"], rel_tol=1e-10, abs_tol=1e-13
            ):
                raise ValueError("trial/commit mismatch")
            if commit["physical_converged"] != physical["converged"]:
                raise ValueError("physical qualification not consistent")
            commits += 1
    if terminal is not None:
        _, terminal_iterations, terminal_at = terminal
        if halted or terminal_iterations != commits or terminal_at != len(events):
            raise ValueError("terminal line contradicts the committed history")
    return units, commits


def audit(text):
    events, terminal = _events(_check_text(text, "V66"))
    units, _ = _sequence(events, terminal, allow_v66=True)
    window = [unit for unit in units if unit[0]["iteration"] in (22, 23)]
    if not any(unit[0]["iteration"] == 23 for unit in window):
        raise ValueError("V66 window not reached (iteration 23 required)")
    result = []
    budgets = 0
    for trial, carrier, hotspots, budget in window:
        if not math.isclose(
            carrier["old_carrier_gap"],
            trial["old_authoritative_phi_gap"],
            rel_tol=1e-9,
            abs_tol=1e-12,
        ) or not math.isclose(
            carrier["trial_carrier_gap"],
            trial["trial_authoritative_phi_gap"],
            rel_tol=1e-9,
            abs_tol=1e-12,
        ):
            raise ValueError("V65/V66 carrier gap mismatch")
        if (
            hotspots[0]["cell"] != carrier["omega_change_cell"]
            or hotspots[1]["cell"] != carrier["omega_trial_cell"]
            or hotspots[2]["cell"] != carrier["omega_old_cell"]
        ):
            raise ValueError("hotspot ranks inconsistent with carrier trace")
        # The three rows rank |delta|, |trial_raw| and |old_raw| over
        # every cell, and rows on the same cell describe the same state.
        ranked = (
            (0, "delta"),
            (1, "trial_raw"),
            (2, "old_raw"),
        )
        for rank, field in ranked:
            best = abs(hotspots[rank][field])
            if any(abs(other[field]) > best * (1 + 1e-9) + 1e-12 for other in hotspots):
                raise ValueError("hotspot ranking contradicts the producer")
        for first in hotspots:
            for second in hotspots:
                if first["cell"] == second["cell"] and any(
                    first[name] != second[name] for name in _HOTSPOT_FIELDS[4:16]
                ):
                    raise ValueError("same omega cell, inconsistent state")
        omega = [
            {
                "cell": row["cell"],
                "raw_old": row["old_raw"],
                "raw_trial": row["trial_raw"],
                "delta": row["delta"],
                "position": [row[name] for name in ("x", "y", "z")],
            }
            for row in hotspots
        ]
        row_budget = None
        if budget is not None:
            budgets += 1
            if budget["cell"] != hotspots[1]["cell"]:
                raise ValueError("SST budget not on worst trial omega row")
            row_budget = {name: budget[name] for name in _BUDGET_FIELDS[4:9]}
        result.append(
            {
                "iteration": trial["iteration"],
                "retry": trial["retry"],
                "beta": carrier["beta"],
                "carrier_gap": carrier["trial_carrier_gap"],
                "carrier_face": carrier["worst_face"],
                "rAU_relative_change": carrier["rau_change"],
                "nut_relative_change": carrier["nut_change"],
                "omega": omega,
                "omega_budget_delta": row_budget,
                "v65_accepted": trial["accepted"],
            }
        )
    return {
        "schema": "CFDX-BFS-V66-CAUSAL/1",
        "cases": result,
        "trial_count": len(result),
        "budget_count": budgets,
        "physical_qualification": False,
        "convergence_claim": False,
    }


def check_unmodified_v65_trace(current, reference):
    """Bit-for-bit evidence that V66 did not modify accepted/rejected V65 updates."""
    current_events, current_terminal = _events(_check_text(current, "V66"))
    reference_events, reference_terminal = _events(_check_text(reference, "reference"))
    _sequence(current_events, current_terminal, allow_v66=True)
    _sequence(reference_events, reference_terminal, allow_v66=False)
    if (current_terminal is None) != (reference_terminal is None) or (
        current_terminal is not None and current_terminal[:2] != reference_terminal[:2]
    ):
        raise ValueError("V66 changes baseline V65 terminal line")
    comparison = {}
    for marker in _MARKERS[3:]:
        a = [line for kind, _, line in current_events if kind == _PARSERS[marker][0]]
        b = [line for kind, _, line in reference_events if kind == _PARSERS[marker][0]]
        if not a or a != b:
            raise ValueError("V66 changes baseline V65 physical trace: " + marker)
        comparison[marker] = len(a)
    return comparison


def _read_log(path: Path) -> str:
    """Read one regular, non-symlink log file, bounded, as UTF-8."""
    try:
        fd = os.open(
            path,
            os.O_RDONLY | getattr(os, "O_NOFOLLOW", 0) | getattr(os, "O_NONBLOCK", 0),
        )
    except OSError as exc:
        raise ValueError(f"missing or unreadable log: {path}") from exc
    info = os.fstat(fd)
    if not stat.S_ISREG(info.st_mode):
        os.close(fd)
        raise ValueError(f"not a regular file log: {path}")
    if info.st_size > _MAX_LOG_BYTES:
        os.close(fd)
        raise ValueError(f"log exceeds the size cap: {path}")
    with os.fdopen(fd, "rb") as stream:
        payload = stream.read(_MAX_LOG_BYTES + 1)
    if len(payload) > _MAX_LOG_BYTES:
        raise ValueError(f"log exceeds the size cap: {path}")
    try:
        return payload.decode("utf-8")
    except UnicodeDecodeError as exc:
        raise ValueError("log is not UTF-8 text") from exc


def _check_output(sources: tuple[Path, ...], output: Path) -> None:
    if output.is_symlink():
        raise ValueError("output must not be a symlink")
    for protected in (*sources, Path(__file__)):
        if protected.resolve() == output.resolve():
            raise ValueError("output must not overwrite the V66 evidence")
        if (
            output.exists()
            and protected.exists()
            and os.path.samefile(protected, output)
        ):
            raise ValueError("output must not overwrite the V66 evidence")


def _write_atomic(output: Path, payload: str) -> None:
    output.parent.mkdir(parents=True, exist_ok=True)
    fd, tmp_name = tempfile.mkstemp(
        dir=output.parent, prefix=output.name + ".", suffix=".partial"
    )
    try:
        os.fchmod(fd, 0o644)
        with os.fdopen(fd, "w", encoding="utf-8") as stream:
            stream.write(payload)
        os.replace(tmp_name, output)
    except BaseException:
        Path(tmp_name).unlink(missing_ok=True)
        raise


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--log", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument(
        "--reference-log",
        type=Path,
        help="optional original V65 trace for exact parity",
    )
    args = parser.parse_args(argv)
    sources = (args.log,) + ((args.reference_log,) if args.reference_log else ())
    try:
        _check_output(sources, args.out)
        raw = _read_log(args.log)
        result = audit(raw)
        if args.reference_log:
            result["reference_v65_parity"] = check_unmodified_v65_trace(
                raw, _read_log(args.reference_log)
            )
        serialized = (
            json.dumps(result, indent=2, sort_keys=True, allow_nan=False) + "\n"
        )
        _write_atomic(args.out, serialized)
    except (OSError, ValueError, TypeError) as error:
        print(f"V66_AUDIT_FAIL: {error}", file=sys.stderr)
        return 3
    print(
        "V66_CAUSAL_AUDIT_OK trials=",
        result["trial_count"],
        "budgets=",
        result["budget_count"],
        "physical_qualification=0",
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
