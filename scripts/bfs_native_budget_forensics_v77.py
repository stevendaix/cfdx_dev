"""V77 native V75/V76 signed-budget forensics on the REAL production stderr.

Fail-closed: every physical term and normalization is traced to the input log.
The output is evidence of an *uncommitted, non-converged* BFS152 pilot, never
an algorithmic or turbulence-model qualification.

Producer contract (``steady_incompressible_solver.h``): the log is read
once, bounded, as a regular non-symlink UTF-8 file, and the reported
SHA-256 covers exactly the bytes that were audited. At iteration 23
retry 8 the producer emits, per evaluated V74 cycle, the V76 private
block row(s), ``BFS_SST_ARGMAX_V75`` for k then omega and
``BFS_SST_BUDGET_V75`` for cell 0 then 12 (k then omega); after the
two cycles it emits the ``BFS_FIXED_DIRECTION_V74`` rows, one
``BFS_SST_BUDGET_SUMMARY_V75`` row and one
``BFS_FIXED_DIRECTION_SUMMARY_V74`` row, all in fixed field order
with ``scientific<<setprecision(12)`` doubles. Cycle 1 is accepted
privately, cycle 2 is rejected, every V76 block is rejected with
``no_full_physical_descent``, and the accepted V65 history is exactly
iterations 1..22. Anything else -- duplicated, extra or reordered
fields, coerced numbers, incoherent counters, flags, reasons or
status, a qualification claim, symlinked or aliased evidence --
fails closed instead of being reinterpreted.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import io
import json
import math
import os
import re
import stat
import sys
import tempfile
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from bfs_comparison_plots_v76 import parse_budgets_text

TERMS = ("convection", "diffusion", "production", "destruction", "cross")
NAMES = ("Convection", "Diffusion", "Production", "Destruction", "Diffusion croisee")

_MAX_LOG_BYTES = 2 * 1024**3
_CELLS = (0, 12)
_EQUATIONS = ("k", "omega")
_BLOCKS = ("Ux", "Uy", "Uz", "continuity", "k", "omega")
# Producer doubles are scientific<<setprecision(12); anything else is a
# coerced or hand-written token, not native evidence.
_SCIENTIFIC = re.compile(r"^[+-]?[0-9]\.[0-9]{12}e[+-][0-9]{2,}$")
_CANONICAL_INT = re.compile(r"^(?:0|[1-9][0-9]*)$")
_KNOWN_REASONS = frozenset(
    {
        "V65_guards",
        "reassembled_mass_not_decreasing",
        "same_scale_merit_not_decreasing",
        "one_or_more_physical_groups_increasing",
    }
)
_STATUS_FAILED = "failed_closed_no_monotone_common_state_direction"

_V74_FIELDS = (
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
    "private_trial",
    "committed",
    "qualified",
    "reason",
)
_SUMMARY74_FIELDS = (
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
_BUDGET_SUMMARY_FIELDS = (
    "iteration",
    "cycles",
    "private_accepted",
    "status",
    "native_momentum",
    "native_sst",
    "committed",
    "qualified",
)
_ARGMAX_FIELDS = (
    "iteration",
    "cycle",
    "equation",
    "before_cell",
    "after_cell",
    "before_abs",
    "after_abs",
    "source_cells_probed",
    "committed",
    "qualified",
)
_BUDGET_FIELDS = (
    "iteration",
    "retry",
    "cycle",
    "cell",
    "equation",
    "raw_before",
    "raw_after",
    "raw_delta",
    *(f"{term}_{side}" for term in TERMS for side in ("before", "after", "delta")),
    "terms_delta_sum",
    "closure_error",
    "largest_abs_delta",
    "k_before",
    "k_after",
    "omega_before",
    "omega_after",
    "nut_before",
    "nut_after",
    "rAUx_before",
    "rAUx_after",
    "phi3_before",
    "phi3_after",
    "normalized_before",
    "normalized_after",
    "trace_selected",
    "independently_closed",
    "limiter_branches_captured",
    "private_trial",
    "committed",
    "qualified",
)
_BLOCK76_FIELDS = (
    "iteration",
    "attempted",
    "selected",
    "cell0",
    "cell1",
    "local_before",
    "local_after",
    "alpha",
    "branch_discrepancy",
    "evaluations",
    "reason",
    "native_momentum",
    "native_sst",
    "private_trial",
    "committed",
    "qualified",
)
_COMMITTED65_FIELDS = (
    "iteration",
    "merit",
    "ratio",
    "baseline",
    "physical_converged",
    "qualified",
)


def _read_log(path):
    """Read one bounded regular non-symlink log; return (text, sha, inode)."""
    path = Path(path)
    try:
        fd = os.open(
            path,
            os.O_RDONLY | getattr(os, "O_NOFOLLOW", 0) | getattr(os, "O_NONBLOCK", 0),
        )
    except OSError as exc:
        raise ValueError(
            f"missing, unreadable or symlink native log (regular file required): {path}"
        ) from exc
    try:
        info = os.fstat(fd)
        if not stat.S_ISREG(info.st_mode):
            raise ValueError(f"native log is not a regular file: {path}")
        if info.st_size > _MAX_LOG_BYTES:
            raise ValueError(f"native log exceeds the size cap: {path}")
        with os.fdopen(fd, "rb") as stream:
            fd = None
            payload = stream.read(_MAX_LOG_BYTES + 1)
    finally:
        if fd is not None:
            os.close(fd)
    if len(payload) > _MAX_LOG_BYTES:
        raise ValueError(f"native log exceeds the size cap: {path}")
    try:
        text = payload.decode("utf-8")
    except UnicodeDecodeError as exc:
        raise ValueError(f"native log is not UTF-8 text: {path}") from exc
    if "\x00" in text:
        raise ValueError(f"native log contains a NUL byte: {path}")
    return text, hashlib.sha256(payload).hexdigest(), (info.st_dev, info.st_ino)


def _rows(text, tag, fields):
    """Exact producer rows for ``tag``: fixed fields, in order, no garbage."""
    rows = []
    for lineno, line in enumerate(text.splitlines()):
        if not line.startswith(tag):
            continue
        if not line.startswith(tag + " "):
            raise ValueError(f"malformed {tag} row prefix")
        tokens = line.split(" ")
        if tokens[0] != tag or len(tokens) != len(fields) + 1:
            raise ValueError(f"malformed {tag} row: wrong field count")
        row = {}
        for token, field in zip(tokens[1:], fields):
            key, sep, value = token.partition("=")
            if sep != "=" or key != field or not value:
                raise ValueError(
                    f"malformed {tag} row: expected {field}=<value>, got {token!r}"
                )
            row[field] = value
        rows.append((lineno, row))
    return rows


def _int(row, field, tag):
    value = row[field]
    if not _CANONICAL_INT.match(value):
        raise ValueError(f"malformed integer {tag} {field}: {value!r}")
    return int(value)


def _float(row, field, tag):
    value = row[field]
    if not _SCIENTIFIC.match(value):
        raise ValueError(f"non-producer float {tag} {field}: {value!r}")
    result = float(value)
    if not math.isfinite(result):
        raise ValueError(f"nonfinite {tag} {field}: {value!r}")
    return result


def _flag(row, field, tag, expected=None):
    value = row[field]
    if value not in ("0", "1"):
        raise ValueError(f"malformed flag {tag} {field}: {value!r}")
    if expected is not None and value != expected:
        raise ValueError(f"fabricated {tag} {field}={value}")
    return value == "1"


def parse_kv_log(path, prefix):
    """Strict key=value rows for ``prefix`` from one bounded log read.

    Kept for callers that only need the raw fields: garbage tokens,
    duplicated keys and malformed prefixes fail closed.
    """
    text, _, _ = _read_log(path)
    result = []
    for line in text.splitlines():
        if not line.startswith(prefix):
            continue
        if not line.startswith(prefix + " "):
            raise ValueError(f"malformed {prefix} row prefix")
        fields = {}
        for pair in line.split(" ")[1:]:
            key, sep, value = pair.partition("=")
            if sep != "=" or not key or not value:
                raise ValueError(f"malformed {prefix} token: {pair!r}")
            if key in fields:
                raise ValueError(f"duplicate {prefix} key: {key}")
            fields[key] = value
        result.append(fields)
    return result


def _history_from_text(text):
    """Accepted V65 history: exactly iterations 1..22, in order."""
    rows = _rows(text, "GLOBAL_SAME_OPERATOR_COMMITTED_V65", _COMMITTED65_FIELDS)
    evidence = []
    for expected, (_, row) in enumerate(rows, start=1):
        tag = "GLOBAL_SAME_OPERATOR_COMMITTED_V65"
        iteration = _int(row, "iteration", tag)
        merit = _float(row, "merit", tag)
        ratio = _float(row, "ratio", tag)
        baseline = _flag(row, "baseline", tag)
        _flag(row, "physical_converged", tag, expected="0")
        _flag(row, "qualified", tag, expected="0")
        if iteration != expected or baseline != (iteration == 1):
            raise ValueError("non-contiguous accepted CFDX history")
        if merit <= 0 or ratio <= 0:
            raise ValueError("nonpositive accepted CFDX merit/ratio")
        evidence.append((iteration, merit))
    if [i for i, _ in evidence] != list(range(1, 23)):
        raise ValueError(
            "accepted CFDX history is not exactly iterations 1..22; "
            "iteration 23 must stay rejected"
        )
    return evidence


def _check_v74_rows(rows):
    tag = "BFS_FIXED_DIRECTION_V74"
    if len(rows) != 2:
        raise ValueError("expected exactly two V74 cycle rows")
    parsed = []
    for cycle, (_, row) in enumerate(rows, start=1):
        if (
            _int(row, "iteration", tag) != 23
            or _int(row, "retry", tag) != 8
            or _int(row, "cycle", tag) != cycle
        ):
            raise ValueError("V74 rows are not iteration 23 retry 8 cycles 1/2")
        entry = {
            "evaluated": _flag(row, "evaluated", tag, expected="1"),
            "selected": _flag(row, "selected", tag),
            "guards": _flag(row, "guards", tag),
            "mass_descent": _flag(row, "mass_descent", tag),
            "relevant": _flag(row, "relevant_groups_nonincreasing", tag),
            "mass_closed": _flag(row, "mass_closed", tag),
            "six_closed": _flag(row, "six_closed", tag),
            "reason": row["reason"],
        }
        _flag(row, "private_trial", tag, expected="1")
        _flag(row, "committed", tag, expected="0")
        _flag(row, "qualified", tag, expected="0")
        for field in _V74_FIELDS:
            if field.endswith(("_before", "_after")) or field in (
                "v65_ratio",
                "worst_growth",
            ):
                entry[field] = _float(row, field, tag)
        if (
            entry["mass_before"] < 0
            or entry["mass_after"] < 0
            or entry["v65_ratio"] <= 0
            or entry["worst_growth"] < 0
            or any(
                entry[f"{name}_{side}"] < 0
                for name in _BLOCKS
                for side in ("before", "after")
            )
            or any(
                entry[f"nut{cell}_{side}"] < 0
                for cell in _CELLS
                for side in ("before", "after")
            )
            or any(
                entry[f"rAU{cell}_{side}"] <= 0
                for cell in _CELLS
                for side in ("before", "after")
            )
        ):
            raise ValueError("V74 row carries a negative physical metric")
        # Merit is the max scaled block of the same evaluation.
        for side in ("before", "after"):
            if entry[f"merit_{side}"] != max(
                entry[f"{name}_{side}"] for name in _BLOCKS
            ):
                raise ValueError("V74 merit contradicts its scaled blocks")
        parsed.append(entry)
    first, second = parsed
    if not first["selected"] or second["selected"]:
        raise ValueError(
            "V74 cycle 1 accepted privately and cycle 2 rejected is not proven"
        )
    # Cycle 2 starts from the privately accepted cycle 1 state.
    for stem in ("mass", "merit", "phi3", "rAU0", "rAU12", "nut0", "nut12", *_BLOCKS):
        if second[f"{stem}_before"] != first[f"{stem}_after"]:
            raise ValueError(f"V74 cycle 2 does not chain from cycle 1 ({stem})")
    # Both v65_ratio values share the original-state denominator.
    if not math.isclose(
        second["v65_ratio"] * first["merit_after"],
        first["v65_ratio"] * second["merit_after"],
        rel_tol=1e-9,
        abs_tol=1e-300,
    ):
        raise ValueError("V74 v65_ratio values contradict the merits")
    for entry in parsed:
        mass_descends = entry["mass_after"] <= 1e-10 or (
            entry["mass_after"] < entry["mass_before"] * (1.0 - 1e-12)
        )
        merit_descends = entry["merit_after"] < entry["merit_before"] * (1.0 - 1e-12)
        groups = max(entry[f"{name}_after"] for name in _BLOCKS[:3]) <= max(
            entry[f"{name}_before"] for name in _BLOCKS[:3]
        ) * (1.0 + 1e-10) + 1e-13 and all(
            entry[f"{name}_after"] <= entry[f"{name}_before"] * (1.0 + 1e-10) + 1e-13
            for name in _BLOCKS[3:]
        )
        # Printed doubles round at 5e-13 relative; only a decisive
        # contradiction between a flag and its values is fabricated.
        if entry["mass_descent"] != mass_descends and not math.isclose(
            entry["mass_after"], entry["mass_before"], rel_tol=1e-9
        ):
            raise ValueError("V74 mass_descent flag contradicts the masses")
        if entry["relevant"] != groups:
            raise ValueError("V74 relevant_groups flag contradicts the scaled blocks")
        entry["_merit_descends"] = merit_descends
    if (
        not first["guards"]
        or not first["mass_descent"]
        or not first["relevant"]
        or not first["_merit_descends"]
        or first["reason"] != "none"
        or first["mass_closed"]
    ):
        raise ValueError("V74 selected cycle 1 contradicts its own gates")
    if second["reason"] not in _KNOWN_REASONS:
        raise ValueError("V74 rejected cycle 2 carries an unknown reason")
    expected_reason = (
        "V65_guards"
        if not second["guards"]
        else "reassembled_mass_not_decreasing"
        if not second["mass_descent"]
        else "same_scale_merit_not_decreasing"
        if not second["_merit_descends"]
        else "one_or_more_physical_groups_increasing"
    )
    if second["reason"] != expected_reason:
        raise ValueError("V74 cycle 2 reason contradicts its gates")
    return parsed


def _check_native_log_text(text, source, sha256):
    entries = parse_budgets_text(text)
    budget_rows = _rows(text, "BFS_SST_BUDGET_V75", _BUDGET_FIELDS)
    argmax_rows = _rows(text, "BFS_SST_ARGMAX_V75", _ARGMAX_FIELDS)
    block_rows = _rows(text, "BFS_SST_BLOCK_V76", _BLOCK76_FIELDS)
    v74_rows = _rows(text, "BFS_FIXED_DIRECTION_V74", _V74_FIELDS)
    budget_summary = _rows(text, "BFS_SST_BUDGET_SUMMARY_V75", _BUDGET_SUMMARY_FIELDS)
    summary_rows = _rows(text, "BFS_FIXED_DIRECTION_SUMMARY_V74", _SUMMARY74_FIELDS)
    history_rows = _rows(
        text, "GLOBAL_SAME_OPERATOR_COMMITTED_V65", _COMMITTED65_FIELDS
    )
    if history_rows:
        _history_from_text(text)
        if max(line for line, _ in history_rows) > min(
            line
            for rows in (budget_rows, argmax_rows, block_rows, v74_rows)
            for line, _ in rows
        ):
            raise ValueError("V65 history is spliced after the V74 pilot")
    cycles = _check_v74_rows(v74_rows)

    # --- V76 private block: every attempt rejected, safeguard proven.
    if len(block_rows) < 2:
        raise ValueError("V76 local block rejected safeguard not proven")
    for _, row in block_rows:
        tag = "BFS_SST_BLOCK_V76"
        if (
            _int(row, "iteration", tag) != 23
            or _int(row, "cell0", tag) != 0
            or _int(row, "cell1", tag) != 12
        ):
            raise ValueError("V76 block is not the iteration 23 cells 0/12 probe")
        _flag(row, "attempted", tag, expected="1")
        _flag(row, "selected", tag, expected="0")
        _flag(row, "native_momentum", tag, expected="0")
        _flag(row, "native_sst", tag, expected="0")
        _flag(row, "private_trial", tag, expected="1")
        _flag(row, "committed", tag, expected="0")
        _flag(row, "qualified", tag, expected="0")
        local_before = _float(row, "local_before", tag)
        if (
            not 0.0 <= local_before <= 1.0
            or _float(row, "local_after", tag) != 0.0
            or _float(row, "alpha", tag) != 0.0
            or not 0.0 <= _float(row, "branch_discrepancy", tag) <= 0.5
            or not 8 <= _int(row, "evaluations", tag) <= 18
            or row["reason"] != "no_full_physical_descent"
        ):
            raise ValueError("V76 rejected block contradicts its producer")
    if max(line for line, _ in block_rows) > min(line for line, _ in v74_rows):
        raise ValueError("V76 block rows are spliced after the V74 rows")

    # --- V75 argmax: k then omega per cycle, chained, cycle 2 at cell 12.
    if len(argmax_rows) != 4:
        raise ValueError("expected V75 argmax rows for both cycles/equations")
    argmax = {}
    for index, (_, row) in enumerate(argmax_rows):
        tag = "BFS_SST_ARGMAX_V75"
        cycle = index // 2 + 1
        equation = _EQUATIONS[index % 2]
        if (
            _int(row, "iteration", tag) != 23
            or _int(row, "cycle", tag) != cycle
            or row["equation"] != equation
            or row["source_cells_probed"] != "0,12"
        ):
            raise ValueError("V75 argmax rows are out of producer order")
        _flag(row, "committed", tag, expected="0")
        _flag(row, "qualified", tag, expected="0")
        before_cell = _int(row, "before_cell", tag)
        after_cell = _int(row, "after_cell", tag)
        before_abs = _float(row, "before_abs", tag)
        after_abs = _float(row, "after_abs", tag)
        if (
            not 0 <= before_cell < 152
            or not 0 <= after_cell < 152
            or before_abs < 0
            or after_abs < 0
        ):
            raise ValueError("V75 argmax carries an impossible maximum")
        argmax[(cycle, equation)] = (before_cell, after_cell, before_abs, after_abs)
    for equation in _EQUATIONS:
        if argmax[(2, equation)][1] != 12:
            raise ValueError("global SST residual maxima are not both at cell 12")
        if argmax[(2, equation)][0] != argmax[(1, equation)][1] or (
            argmax[(2, equation)][2] != argmax[(1, equation)][3]
        ):
            raise ValueError("V75 argmax cycle 2 does not chain from cycle 1")

    # --- V75 budgets: exactly the 8 producer rows, cross-checked.
    expected_order = [
        (cycle, cell, equation)
        for cycle in (1, 2)
        for cell in _CELLS
        for equation in _EQUATIONS
    ]
    if len(budget_rows) != 8 or len(entries) != 8:
        raise ValueError("missing/extra/duplicated native V75 budget rows")
    bykey = {
        (cy, cell, eq): (vec, raw)
        for it, retry, cy, cell, eq, vec, raw in entries
        if it == 23 and retry == 8
    }
    if set(bykey) != set(expected_order):
        raise ValueError("missing/extra/duplicated native V75 budget rows")
    states = {}
    for (cycle, cell, equation), (_, row) in zip(expected_order, budget_rows):
        tag = "BFS_SST_BUDGET_V75"
        if (
            _int(row, "iteration", tag) != 23
            or _int(row, "retry", tag) != 8
            or _int(row, "cycle", tag) != cycle
            or _int(row, "cell", tag) != cell
            or row["equation"] != equation
        ):
            raise ValueError("V75 budget rows are out of producer order")
        _flag(row, "trace_selected", tag, expected="1" if cycle == 1 else "0")
        _flag(row, "independently_closed", tag, expected="1")
        _flag(row, "limiter_branches_captured", tag, expected="0")
        _flag(row, "private_trial", tag, expected="1")
        _flag(row, "committed", tag, expected="0")
        _flag(row, "qualified", tag, expected="0")
        for field in _BUDGET_FIELDS:
            if field.endswith(("_before", "_after", "_delta")) or field in (
                "terms_delta_sum",
                "closure_error",
                "largest_abs_delta",
            ):
                _float(row, field, tag)
        # Normalized state is the V74 scaled block of the same cycle.
        v74 = cycles[cycle - 1]
        if _float(row, "normalized_before", tag) != v74[f"{equation}_before"] or (
            _float(row, "normalized_after", tag) != v74[f"{equation}_after"]
        ):
            raise ValueError("V75 normalized state contradicts the V74 ledger")
        state = {
            name: (
                _float(row, f"{name}_before", tag),
                _float(row, f"{name}_after", tag),
            )
            for name in ("k", "omega", "nut", "rAUx", "phi3")
        }
        if state["k"][0] < 0 or state["omega"][0] < 0 or state["nut"][0] < 0:
            raise ValueError("V75 budget state is negative")
        if (cycle, cell) in states and states[(cycle, cell)] != state:
            raise ValueError("V75 budget state differs between equations")
        states[(cycle, cell)] = state
        if state["nut"] != (v74[f"nut{cell}_before"], v74[f"nut{cell}_after"]) or (
            state["rAUx"] != (v74[f"rAU{cell}_before"], v74[f"rAU{cell}_after"])
        ):
            raise ValueError("V75 nut/rAUx state contradicts the V74 ledger")
    for cell in _CELLS:
        for name in ("k", "omega", "nut", "rAUx", "phi3"):
            if states[(2, cell)][name][0] != states[(1, cell)][name][1]:
                raise ValueError("V75 budget state does not chain across cycles")

    # Producer order: cycle groups, then V74 rows, then both summaries.
    cycle1_lines = [line for line, _ in argmax_rows[:2] + budget_rows[:4]]
    cycle2_lines = [line for line, _ in argmax_rows[2:] + budget_rows[4:]]
    group_lines = cycle1_lines + cycle2_lines
    if max(cycle1_lines) > min(cycle2_lines):
        raise ValueError("V75 cycle groups are spliced")
    if max(group_lines) > min(line for line, _ in v74_rows):
        raise ValueError("V75 rows are spliced after the V74 rows")
    if len(budget_summary) != 1 or len(summary_rows) != 1:
        raise ValueError("native final certification missing or duplicated")
    if not (
        max(line for line, _ in v74_rows) < budget_summary[0][0] < summary_rows[0][0]
    ):
        raise ValueError("V75/V74 summaries are out of producer order")
    row = budget_summary[0][1]
    tag = "BFS_SST_BUDGET_SUMMARY_V75"
    if (
        _int(row, "iteration", tag) != 23
        or _int(row, "cycles", tag) != 2
        or _int(row, "private_accepted", tag) != 1
        or row["status"] != "forensic_only"
    ):
        raise ValueError("V75 budget summary contradicts the pilot")
    for field in ("native_momentum", "native_sst", "committed", "qualified"):
        _flag(row, field, tag, expected="0")
    row = summary_rows[0][1]
    tag = "BFS_FIXED_DIRECTION_SUMMARY_V74"
    if (
        _int(row, "iteration", tag) != 23
        or _int(row, "cycles", tag) != 2
        or _int(row, "private_accepted", tag) != 1
        or _float(row, "mass_before", tag) != cycles[0]["mass_before"]
        or _float(row, "mass_after", tag) != cycles[0]["mass_after"]
        or row["status"] != _STATUS_FAILED
    ):
        raise ValueError("V74 summary contradicts the cycle ledger")
    _flag(row, "mass_closed", tag, expected="0")
    for field in ("native_momentum", "native_sst", "committed", "qualified"):
        _flag(row, field, tag, expected="0")

    records = []
    for (cy, cell, eq), (vec, raw) in sorted(bykey.items()):
        if len(vec) != 5 or not np.isfinite(vec).all() or not math.isfinite(raw):
            raise ValueError("V75 budget record is nonfinite")
        size = float(sum(abs(x) for x in vec))
        signed_sum = float(sum(vec))
        cancellation = size / max(abs(raw), 1e-300)
        if not all(
            math.isfinite(value)
            for value in (size, signed_sum, cancellation, signed_sum - raw)
        ):
            raise ValueError("V75 budget record arithmetic is nonfinite")
        term_index = int(np.argmax(np.abs(vec)))
        # A largest absolute change is NOT a causal proof: budget is coupled.
        records.append(
            dict(
                cycle=cy,
                cell=cell,
                equation=eq,
                raw_residual_delta=float(raw),
                signed_terms_sum=signed_sum,
                closure_error=float(signed_sum - raw),
                cancellation_ratio=float(cancellation),
                largest_absolute_term=TERMS[term_index],
                **{f"{name}_delta": float(val) for name, val in zip(TERMS, vec)},
            )
        )
    return {
        "source_log": str(source),
        "sha256": sha256,
        "status": "native pilot, uncommitted and not converged",
        "iteration": 23,
        "retry": 8,
        "private_cycle_1_selected": True,
        "private_cycle_2_rejected": True,
        "v76_local_block_rejected": True,
        "native_momentum_certificate_for_candidate": False,
        "native_sst_certificate_for_candidate": False,
        "global_argmax_cycle2": {
            equation: argmax[(2, equation)][1] for equation in _EQUATIONS
        },
        "records": records,
    }


def check_native_log(path):
    text, sha256, _ = _read_log(path)
    return _check_native_log_text(text, path, sha256)


def _check_output_dir(out):
    out = Path(out)
    if out.is_symlink():
        raise ValueError("output directory must not be a symlink")
    out.mkdir(parents=True, exist_ok=True)
    if not out.is_dir():
        raise ValueError(f"output directory is not a directory: {out}")
    return out


def _check_output_target(target, protected_inode=None):
    if target.is_symlink():
        raise ValueError(f"output must not be a symlink: {target}")
    if target.exists():
        if not target.is_file():
            raise ValueError(f"output is not a regular file: {target}")
        if protected_inode is not None:
            info = target.stat()
            if (info.st_dev, info.st_ino) == protected_inode:
                raise ValueError(f"output would overwrite the input log: {target}")


def _save_figure(fig, out, name, protected_inode=None):
    target = Path(out) / name
    try:
        _check_output_target(target, protected_inode)
        fd, tmp_name = tempfile.mkstemp(
            dir=target.parent, prefix=target.name + ".", suffix=".partial"
        )
        try:
            os.close(fd)
            fig.savefig(tmp_name, dpi=180, bbox_inches="tight", format="png")
            _check_output_target(target, protected_inode)
            os.replace(tmp_name, target)
        except BaseException:
            Path(tmp_name).unlink(missing_ok=True)
            raise
    finally:
        plt.close(fig)
    return name


def _write_text_atomic(target, payload, protected_inode=None):
    _check_output_target(target, protected_inode)
    fd, tmp_name = tempfile.mkstemp(
        dir=target.parent, prefix=target.name + ".", suffix=".partial"
    )
    try:
        os.fchmod(fd, 0o644)
        with os.fdopen(fd, "w", encoding="utf-8", newline="") as stream:
            stream.write(payload)
        _check_output_target(target, protected_inode)
        os.replace(tmp_name, target)
    except BaseException:
        Path(tmp_name).unlink(missing_ok=True)
        raise


def _validated_records(audit):
    if not isinstance(audit, dict) or not isinstance(audit.get("records"), list):
        raise ValueError("audit records are missing")  # noqa: TRY004 - uniform fail-closed contract
    expected = {
        (cycle, cell, equation)
        for cycle in (1, 2)
        for cell in _CELLS
        for equation in _EQUATIONS
    }
    bykey = {}
    for record in audit["records"]:
        if not isinstance(record, dict):
            raise ValueError("audit record is not a mapping")  # noqa: TRY004 - uniform fail-closed contract
        key = (record.get("cycle"), record.get("cell"), record.get("equation"))
        if key in bykey or key not in expected:
            raise ValueError("audit records are duplicated or unexpected")
        for field in (
            "raw_residual_delta",
            "signed_terms_sum",
            "closure_error",
            "cancellation_ratio",
            *(f"{name}_delta" for name in TERMS),
        ):
            value = record.get(field)
            if (
                isinstance(value, bool)
                or not isinstance(value, (int, float))
                or not math.isfinite(value)
            ):
                raise ValueError(f"audit record {field} is nonfinite")
        if record.get("largest_absolute_term") not in TERMS:
            raise ValueError("audit record largest term is unknown")
        bykey[key] = record
    if set(bykey) != expected:
        raise ValueError("audit records do not cover both cycles/cells/equations")
    return bykey


def plot_signed_budgets(out, audit, protected_inode=None):
    bykey = _validated_records(audit)
    out = _check_output_dir(out)
    pathnames = []
    for equation in _EQUATIONS:
        fig, axes = plt.subplots(1, 2, figsize=(13, 5), sharey=True)
        try:
            for cy, ax in [(1, axes[0]), (2, axes[1])]:
                row = bykey[(cy, 12, equation)]
                x = [row[f"{name}_delta"] for name in TERMS]
                ax.barh(NAMES, x)
                ax.axvline(0, color="gray", linewidth=1)
                ax.axvline(
                    row["raw_residual_delta"],
                    color="black",
                    linestyle=":",
                    label="Delta R net",
                )
                ax.set_title(
                    f"Cycle {cy} — " + ("accepte en prive" if cy == 1 else "rejete")
                )
                ax.set_xlabel(f"Delta terme signe dans R_{equation}")
                ax.text(
                    0.02,
                    0.025,
                    f"Delta R={row['raw_residual_delta']:+.5e}\n"
                    f"annulation= {row['cancellation_ratio']:,.0f}x",
                    transform=ax.transAxes,
                    ha="left",
                    va="bottom",
                    fontsize=9,
                    bbox={"facecolor": "white", "edgecolor": "0.7", "alpha": 0.85},
                )
                ax.legend(loc="lower right", fontsize=8)
                ax.grid(axis="x", alpha=0.2)
            fig.suptitle(
                f"CFDX V77 — bilans natifs de {equation} a la cellule 12 (iter 23)\n"
                "Variations entre etats reassembles; ce ne sont pas des causes isolees"
            )
            fig.tight_layout()
        except BaseException:
            plt.close(fig)
            raise
        pathnames.append(
            _save_figure(
                fig,
                out,
                f"09_bilan_signe_{equation}_c12_cycles1_2.png",
                protected_inode,
            )
        )
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.5), sharey=False)
    try:
        for ax, eq in zip(axes, _EQUATIONS):
            values = [bykey[(cy, 12, eq)]["raw_residual_delta"] for cy in (1, 2)]
            ax.bar(["cycle 1", "cycle 2"], values)
            ax.axhline(0, color="gray")
            ax.set_ylabel(f"Delta residu physique brut R_{eq} (cellule 12)")
            ax.set_title(f"R_{eq}: amelioration puis degradation")
            ax.grid(axis="y", alpha=0.3)
        fig.suptitle(
            "CFDX V77 — variation REELLE du residu non lineaire reassemble, cellule 12"
        )
        fig.tight_layout()
    except BaseException:
        plt.close(fig)
        raise
    pathnames.append(
        _save_figure(
            fig, out, "10_residu_reel_cellule12_cycles1_2.png", protected_inode
        )
    )
    return pathnames


def _plot_history(out, evidence, protected_inode=None):
    out = _check_output_dir(out)
    fig, ax = plt.subplots(figsize=(9, 5))
    try:
        ax.semilogy([i for i, v in evidence], [v for i, v in evidence], "o-")
        ax.set_xlabel("Iteration CFDX reelle acceptee")
        ax.set_ylabel("Merite V65 historique")
        ax.set_title("CFDX natif — 22 transactions acceptees; iteration 23 rejetee")
        ax.set_xticks([1, 2, 4, 6, 8, 10, 12, 14, 16, 18, 20, 22, 23])
        ax.axvline(
            23,
            linestyle=":",
            color="black",
            label="Iteration 23 rejetee (aucun etat VTU)",
        )
        ax.grid(alpha=0.25)
        ax.legend(loc="best")
        fig.tight_layout()
    except BaseException:
        plt.close(fig)
        raise
    name = _save_figure(
        fig, out, "11_cfdx_merite_22_etats_acceptes.png", protected_inode
    )
    return name, evidence


def plot_native_accepted_history(out, log, protected_inode=None):
    """Only accepted V65 production transactions, never rejected tries."""
    text, _, inode = _read_log(log)
    evidence = _history_from_text(text)
    return _plot_history(out, evidence, protected_inode or inode)


def main(argv=None):
    parser = argparse.ArgumentParser(allow_abbrev=False)
    parser.add_argument("--native-log", required=True)
    parser.add_argument("--output-dir", required=True)
    args_list = list(sys.argv[1:] if argv is None else argv)
    for option in ("--native-log", "--output-dir"):
        if (
            sum(
                token == option or token.startswith(option + "=") for token in args_list
            )
            > 1
        ):
            parser.error(f"duplicated option {option}")
    args = parser.parse_args(args_list)
    try:
        # One snapshot: audit, history and SHA cover the same bytes, and
        # everything is validated before any output is created.
        text, sha256, inode = _read_log(args.native_log)
        audit = _check_native_log_text(text, args.native_log, sha256)
        evidence = _history_from_text(text)
        out = Path(args.output_dir)
        if out.is_symlink():
            raise ValueError("output directory must not be a symlink")
        figure_names = [
            "09_bilan_signe_k_c12_cycles1_2.png",
            "09_bilan_signe_omega_c12_cycles1_2.png",
            "10_residu_reel_cellule12_cycles1_2.png",
            "11_cfdx_merite_22_etats_acceptes.png",
        ]
        if out.exists():
            for name in (
                *figure_names,
                "signed_budget_evidence_v77.json",
                "signed_budget_rows_v77.csv",
            ):
                _check_output_target(out / name, inode)
        out = _check_output_dir(out)
        audit["figures"] = plot_signed_budgets(out, audit, inode)
        history_name, history = _plot_history(out, evidence, inode)
        audit["figures"].append(history_name)
        audit["accepted_v65_merit_history"] = history
        payload = (
            json.dumps(audit, indent=2, ensure_ascii=False, allow_nan=False) + "\n"
        )
        _write_text_atomic(out / "signed_budget_evidence_v77.json", payload, inode)
        buffer = io.StringIO(newline="")
        writer = csv.DictWriter(buffer, fieldnames=list(audit["records"][0]))
        writer.writeheader()
        writer.writerows(audit["records"])
        _write_text_atomic(out / "signed_budget_rows_v77.csv", buffer.getvalue(), inode)
    except ValueError as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 2
    print(
        json.dumps(
            {k: v for k, v in audit.items() if k != "records"},
            indent=2,
            allow_nan=False,
        )
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
