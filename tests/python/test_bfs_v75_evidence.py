"""Fail-closed V75 BFS152 SST-budget forensic audit.

Run with --baseline/--log/--output to audit a real BFS152 campaign
(--any-cycles relaxes the historical pilot shape), or without
options for falsification tests. V75 observes the existing V74
private direction, not a native linear solve: no output can
certify a physical BFS convergence or a native SST transport.

Producer contract (``steady_incompressible_solver.h``,
``bfs_single_direction_continuation_v74.h``,
``bfs_sst_budget_forensics_v75.h``): the V75 opt-in requires the
V74 fixed-direction continuation (hence V72/V71/V69/V68/V65, V70
disabled; the V74 wall audit stays an independent opt-in). At
iteration 23 retry 8, the observer runs inside each evaluated
V74 cycle, before the V74 rows are printed, and emits per cycle
one contiguous group: ``BFS_SST_ARGMAX_V75`` for k then omega
(global normalized-residual maxima over the 152 cells), then
``BFS_SST_BUDGET_V75`` for cell 0 (k, omega) and cell 12
(k, omega), all ``scientific<<setprecision(12)`` in fixed field
order. After the V74 cycle rows, exactly one
``BFS_SST_BUDGET_SUMMARY_V75`` row precedes the V74 summary.
A cycle failing before its merit evaluation is never observed,
so it carries no V75 group; the summary still counts it. A
continuation failing before its first cycle emits no V75 row at
all, which is indistinguishable from a V74-only log and is not
V75 evidence. The baseline is the V69 log, exactly as for the
V72/V73/V74 audits: the candidate with its V75 rows removed must
pass the hardened V74 audit against that baseline, so the full
V65/V68/V69/V72(/V73)/V74 history is validated, not merely
compared. V76 rows are a separate experiment on top of V75 and
may not appear in either log. Anything else -- duplicated,
extra or reordered fields, coerced numbers, a budget that does
not close, broken state sharing or cycle chaining, counters or
selection contradicting the V74 ledger, a qualification claim,
symlinked or aliased evidence -- fails closed instead of being
reinterpreted.
"""

import argparse
import json
import os
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

from scripts import audit_bfs_v69_sst_rc_picard as _v69
from scripts import audit_bfs_v72_fixed_point as _v72
from tests.python import test_bfs_v74_evidence as _v74

ARGMAX = "BFS_SST_ARGMAX_V75"
BUDGET = "BFS_SST_BUDGET_V75"
SUMMARY = "BFS_SST_BUDGET_SUMMARY_V75"
_TAGS = (ARGMAX, BUDGET, SUMMARY)

# V76 is a separate experiment on top of V75; its rows may not
# appear in either log of a V75 comparison.
_FORBIDDEN = ("BFS_SST_BLOCK_V76",)

_CELLS = (0, 12)
_EQUATIONS = ("k", "omega")
# Producer term names in the budget row; the dominant-term label
# for the cross term is "cross_diffusion" (header label list),
# not the field prefix "cross".
_TERMS = ("convection", "diffusion", "production", "destruction", "cross")
_LABELS = ("convection", "diffusion", "production", "destruction", "cross_diffusion")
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
    *(f"{term}_{side}" for term in _TERMS for side in ("before", "after", "delta")),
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
_SUMMARY_FIELDS = (
    "iteration",
    "cycles",
    "private_accepted",
    "status",
    "native_momentum",
    "native_sst",
    "committed",
    "qualified",
)
_STATE_FIELDS = (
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
)
# Producer closure gate (bfs_compare_sst_budget_v75 defaults).
_CLOSURE_ATOL = 1e-12
_CLOSURE_RTOL = 1e-8


def _identity(value, expected, scale, field):
    """Printed arithmetic identity within rounding of the tokens.

    Each ``setprecision(12)`` token rounds by at most half a
    mantissa ulp (relative 5e-13); an identity over a handful of
    tokens therefore holds to ~1e-11 of its scale, and anything
    further off is a falsified ledger, not print rounding.
    """
    if abs(value - expected) > 1e-11 * scale + 1e-300:
        raise ValueError(f"V75 {field} contradicts its terms")


def _argmax(line, cycle, equation):
    raw = _v69._fields(line, ARGMAX, _ARGMAX_FIELDS)
    if (
        raw["iteration"] != "23"
        or raw["cycle"] != str(cycle)
        or raw["equation"] != equation
        or raw["source_cells_probed"] != "0,12"
        or raw["committed"] != "0"
        or raw["qualified"] != "0"
    ):
        raise ValueError("V75 argmax outside its bounded pilot")
    return {
        "before_cell": _v69._count(raw["before_cell"], "before_cell", 151),
        "after_cell": _v69._count(raw["after_cell"], "after_cell", 151),
        "before_abs": _v69._scientific(
            raw["before_abs"], "before_abs", nonnegative=True
        ),
        "after_abs": _v69._scientific(raw["after_abs"], "after_abs", nonnegative=True),
        "tokens": raw,
    }


def _budget(line, cycle, cell, equation, selected):
    raw = _v69._fields(line, BUDGET, _BUDGET_FIELDS)
    if (
        raw["iteration"] != "23"
        or raw["retry"] != "8"
        or raw["cycle"] != str(cycle)
        or raw["cell"] != str(cell)
        or raw["equation"] != equation
        or raw["independently_closed"] != "1"
        or raw["limiter_branches_captured"] != "0"
        or raw["private_trial"] != "1"
        or raw["committed"] != "0"
        or raw["qualified"] != "0"
    ):
        raise ValueError("V75 budget outside its bounded pilot")
    if _v69._flag(raw["trace_selected"], "trace_selected") != (selected):
        raise ValueError("V75 selection differs from V74")
    row = {"tokens": raw}
    for name in (
        "raw_before",
        "raw_after",
        "raw_delta",
        *(f"{term}_{side}" for term in _TERMS for side in ("before", "after", "delta")),
        "terms_delta_sum",
        "closure_error",
        "phi3_before",
        "phi3_after",
        "rAUx_before",
        "rAUx_after",
    ):
        row[name] = _v69._scientific(raw[name], name)
    for name in (
        "k_before",
        "k_after",
        "omega_before",
        "omega_after",
        "nut_before",
        "nut_after",
        "normalized_before",
        "normalized_after",
    ):
        row[name] = _v69._scientific(raw[name], name, nonnegative=True)
    # Producer state validation, before and after alike.
    if row["omega_before"] == 0.0 or row["omega_after"] == 0.0:
        raise ValueError("V75 omega evidence is not positive")
    if row["rAUx_before"] <= 0.0 or row["rAUx_after"] <= 0.0:
        raise ValueError("V75 rAUx evidence is not positive")
    # The k row carries no cross-diffusion source on the
    # producer; its cross term is identically zero.
    if equation == "k" and any(
        row[f"cross_{side}"] != 0.0 for side in ("before", "after", "delta")
    ):
        raise ValueError("V75 k budget carries a cross term")
    deltas = []
    for term in _TERMS:
        before = row[f"{term}_before"]
        after = row[f"{term}_after"]
        delta = row[f"{term}_delta"]
        _identity(
            delta,
            after - before,
            max(abs(before), abs(after), abs(delta)),
            f"{term}_delta",
        )
        deltas.append(delta)
    _identity(
        row["raw_delta"],
        row["raw_after"] - row["raw_before"],
        max(abs(row["raw_before"]), abs(row["raw_after"]), abs(row["raw_delta"])),
        "raw_delta",
    )
    sum_abs = sum(abs(delta) for delta in deltas)
    _identity(
        row["terms_delta_sum"],
        sum(deltas),
        max(sum_abs, abs(row["terms_delta_sum"])),
        "terms_delta_sum",
    )
    _identity(
        row["closure_error"],
        row["terms_delta_sum"] - row["raw_delta"],
        max(
            sum_abs,
            abs(row["terms_delta_sum"]),
            abs(row["raw_delta"]),
            abs(row["closure_error"]),
        ),
        "closure_error",
    )
    # The producer throws unless the budget closes at its own
    # gate; a printed ledger beyond it was never emitted.
    scale = max(
        abs(row["terms_delta_sum"]),
        abs(row["raw_delta"]),
        sum_abs,
    )
    if (
        abs(row["closure_error"])
        > (_CLOSURE_ATOL + _CLOSURE_RTOL * scale) * (1 + 2e-12) + 1e-300
    ):
        raise ValueError("V75 SST budget did not close")
    largest = max(abs(delta) for delta in deltas)
    if largest == 0.0:
        if raw["largest_abs_delta"] != "none":
            raise ValueError("V75 dominant term contradicts its deltas")
    elif raw["largest_abs_delta"] not in _LABELS or (
        abs(deltas[_LABELS.index(raw["largest_abs_delta"])]) < largest * (1 - 2e-12)
    ):
        raise ValueError("V75 dominant term contradicts its deltas")
    return row


def _summary(line):
    raw = _v69._fields(line, SUMMARY, _SUMMARY_FIELDS)
    if (
        raw["iteration"] != "23"
        or raw["status"] != "forensic_only"
        or raw["native_momentum"] != "0"
        or raw["native_sst"] != "0"
        or raw["committed"] != "0"
        or raw["qualified"] != "0"
    ):
        raise ValueError("V75 summary falsely claimed native certification")
    return {
        "cycles": _v69._count(raw["cycles"], "cycles", 8, 1),
        "private_accepted": _v69._count(raw["private_accepted"], "private_accepted", 8),
    }


def audit(baseline, log, historical_pilot=True):
    """Audit a V75 candidate log against its V69 baseline log."""
    if not isinstance(historical_pilot, bool):
        raise TypeError("historical_pilot must be a bool")
    base_lines = _v69._lines(baseline, "baseline log")
    cand_lines = _v69._lines(log, "experimental log")
    for lines in (base_lines, cand_lines):
        if any(marker in line for line in lines for marker in _FORBIDDEN):
            raise ValueError("V76 evidence in V75 comparison")
    if any(tag in line for line in base_lines for tag in _TAGS):
        raise ValueError("baseline must not carry V75 probes")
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
            raise ValueError("malformed V75 evidence placement")
        block.append(index)
    if not block:
        raise ValueError("no V75 evidence")
    stripped_lines = [
        line for index, line in enumerate(cand_lines) if index not in set(block)
    ]
    stripped = "\n".join(stripped_lines)
    # The wall audit is an independent opt-in; V75 requires the
    # fixed direction only, so a wall block is validated when
    # present but never required here.
    _v74.audit(baseline, stripped, require_wall=False)
    v74_rows = [
        (index, line)
        for index, line in enumerate(cand_lines)
        if line.startswith(_v74.ROW + " ")
    ]
    v74_summaries = [line for line in cand_lines if line.startswith(_v74.SUMMARY + " ")]
    if not v74_rows or len(v74_summaries) != 1:
        raise ValueError("V75 without its V74 fixed direction")
    cycles = [_v74._row(line, index + 1) for index, (_, line) in enumerate(v74_rows)]
    v74_summary = _v74._summary(v74_summaries[0])
    if v74_summary["rejected"]:
        raise ValueError("V75 rows under a rejected V74 summary")
    summaries = [
        index for index in block if cand_lines[index].startswith(SUMMARY + " ")
    ]
    observed = [index for index in block if index not in summaries]
    if len(summaries) != 1:
        raise ValueError("exactly one V75 summary required")
    # Producer placement: observer groups immediately before the
    # V74 rows, the V75 summary immediately after them and
    # before the V74 summary.
    first_row = v74_rows[0][0]
    last_row = v74_rows[-1][0]
    if (
        summaries[0] != last_row + 1
        or (cand_lines[summaries[0] + 1] if summaries[0] + 1 < len(cand_lines) else "")
        != v74_summaries[0]
    ):
        raise ValueError("V75 summary is misplaced")
    if observed and observed != list(range(first_row - len(observed), first_row)):
        raise ValueError("V75 observer rows are not contiguous before the V74 rows")
    summary = _summary(cand_lines[summaries[0]])
    selected = sum(row["selected"] for row in cycles)
    if (
        summary["cycles"] != len(cycles)
        or summary["private_accepted"] != selected
        or summary["cycles"] != v74_summary["cycles"]
        or summary["private_accepted"] != v74_summary["private_accepted"]
    ):
        raise ValueError("V75 summary contradicts its cycles")
    evaluated = [index for index, row in enumerate(cycles) if row["evaluated"]]
    if len(observed) != 6 * len(evaluated):
        raise ValueError("V75 observer group missing or partial")
    groups = {}
    position = 0
    for index in evaluated:
        cycle = index + 1
        group = {"argmax": {}, "budget": {}}
        for equation in _EQUATIONS:
            line = cand_lines[observed[position]]
            position += 1
            if not line.startswith(ARGMAX + " "):
                raise ValueError("V75 argmax out of order")
            group["argmax"][equation] = _argmax(line, cycle, equation)
        for cell in _CELLS:
            for equation in _EQUATIONS:
                line = cand_lines[observed[position]]
                position += 1
                if not line.startswith(BUDGET + " "):
                    raise ValueError("V75 budget out of order")
                group["budget"][(cell, equation)] = _budget(
                    line,
                    cycle,
                    cell,
                    equation,
                    cycles[index]["selected"],
                )
        groups[cycle] = group
    for cycle, group in groups.items():
        v74_tokens = cycles[cycle - 1]["tokens"]
        for cell in _CELLS:
            rows = {
                equation: group["budget"][(cell, equation)] for equation in _EQUATIONS
            }
            # k and omega rows of one cell share the same state,
            # printed from the same doubles.
            for name in _STATE_FIELDS:
                if rows["k"]["tokens"][name] != (rows["omega"]["tokens"][name]):
                    raise ValueError("V75 k/omega rows do not share one state")
            # Cross-check against the independent V74 ledger:
            # same doubles, same printed tokens.
            for name, stage in (
                ("phi3_before", "phi3_before"),
                ("phi3_after", "phi3_after"),
                ("rAUx_before", f"rAU{cell}_before"),
                ("rAUx_after", f"rAU{cell}_after"),
                ("nut_before", f"nut{cell}_before"),
                ("nut_after", f"nut{cell}_after"),
            ):
                if rows["k"]["tokens"][name] != v74_tokens[stage]:
                    raise ValueError("V75 snapshot differs from the V74 state")
            for equation in _EQUATIONS:
                for side in ("before", "after"):
                    if (
                        rows[equation]["tokens"][f"normalized_{side}"]
                        != v74_tokens[f"{equation}_{side}"]
                    ):
                        raise ValueError(
                            "V75 normalized block differs from the V74 ledger"
                        )
        # Both cells share the interface flux and, per equation,
        # the global normalized block.
        for name in ("phi3_before", "phi3_after"):
            if (
                group["budget"][(0, "k")]["tokens"][name]
                != (group["budget"][(12, "k")]["tokens"][name])
            ):
                raise ValueError("V75 cells do not share phi3")
        for equation in _EQUATIONS:
            for side in ("before", "after"):
                if (
                    group["budget"][(0, equation)]["tokens"][f"normalized_{side}"]
                    != group["budget"][(12, equation)]["tokens"][f"normalized_{side}"]
                ):
                    raise ValueError("V75 cells do not share the normalized block")
    # A selected cycle's trial state is the next cycle's before
    # state, for the budget rows and the argmax alike.
    for cycle in sorted(groups):
        if cycle + 1 not in groups:
            continue
        if not cycles[cycle - 1]["selected"]:
            raise ValueError("V75 continued after a rejected cycle")
        current = groups[cycle]
        following = groups[cycle + 1]
        for equation in _EQUATIONS:
            if (
                current["argmax"][equation]["tokens"]["after_cell"]
                != following["argmax"][equation]["tokens"]["before_cell"]
                or current["argmax"][equation]["tokens"]["after_abs"]
                != following["argmax"][equation]["tokens"]["before_abs"]
            ):
                raise ValueError("V75 argmax does not chain across cycles")
        for cell in _CELLS:
            for equation in _EQUATIONS:
                before = following["budget"][(cell, equation)]
                after = current["budget"][(cell, equation)]
                for name in (
                    "raw",
                    *_TERMS,
                    "k",
                    "omega",
                    "nut",
                    "rAUx",
                    "phi3",
                    "normalized",
                ):
                    if (
                        before["tokens"][f"{name}_before"]
                        != (after["tokens"][f"{name}_after"])
                    ):
                        raise ValueError(
                            "V75 cycle does not start where the previous ended"
                        )
    if historical_pilot and (
        len(cycles) != 2
        or not all(row["evaluated"] for row in cycles)
        or [row["selected"] for row in cycles] != [True, False]
    ):
        raise ValueError("V75 historical pilot shape changed")
    return {
        "ok": True,
        "equation_records": 4 * len(groups),
        "observations": 2 * len(groups),
        "cycles": sorted(groups),
        "native_certified": False,
    }


def falsify():
    from tests.python.test_bfs_v75_evidence_validation import (
        nominal_v75,
    )

    baseline, log, expected = nominal_v75()
    assert audit(baseline, log) == expected
    for variant in (
        "mass_closed",
        "budget",
        "unevaluated_last",
        "unevaluated_first",
        "fixed_only",
        "rejected_wall",
        "with_v73",
    ):
        base, candidate, wanted = nominal_v75(variant)
        historical = variant == "with_v73"
        assert audit(base, candidate, historical_pilot=historical) == wanted, variant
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
        (baseline, log.replace("trace_selected=1", "trace_selected=0", 1)),
        (baseline, log.replace("independently_closed=1", "independently_closed=0", 1)),
        (
            baseline,
            log.replace(
                "limiter_branches_captured=0", "limiter_branches_captured=1", 1
            ),
        ),
        (baseline, log.replace("status=forensic_only", "status=qualified", 1)),
        (baseline, log.replace("native_sst=0", "native_sst=1", 1)),
        (baseline, log.replace("private_accepted=1", "private_accepted=2", 1)),
        (baseline, log.replace("source_cells_probed=0,12", "source_cells_probed=0", 1)),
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
    print("V75_EVIDENCE_FALSIFICATION_PASS cases=" + str(len(attacks)))


def _check_output(sources, output):
    if output.is_symlink():
        raise ValueError("output must not be a symlink")
    for protected in (*sources, Path(__file__)):
        if protected.resolve() == output.resolve():
            raise ValueError("output must not overwrite the V75 evidence")
        if (
            output.exists()
            and protected.exists()
            and os.path.samefile(protected, output)
        ):
            raise ValueError("output must not overwrite the V75 evidence")


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    parser.add_argument("--baseline", type=Path)
    parser.add_argument("--log", type=Path)
    parser.add_argument("--output", type=Path)
    parser.add_argument("--any-cycles", action="store_true")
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
        result = audit(
            _v72._read_log(args.baseline),
            _v72._read_log(args.log),
            historical_pilot=not args.any_cycles,
        )
        serialized = (
            json.dumps(result, indent=2, sort_keys=True, allow_nan=False) + "\n"
        )
        _v72._write_atomic(args.output, serialized)
    except (OSError, ValueError, TypeError) as error:
        print(f"V75_AUDIT_FAIL: {error}", file=sys.stderr)
        return 3
    print(json.dumps(result, sort_keys=True, allow_nan=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
