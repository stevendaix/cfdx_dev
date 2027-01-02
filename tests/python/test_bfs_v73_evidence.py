"""Fail-closed V73 BFS152 post-SST direction audit.

Run with --baseline/--log/--output to audit a real BFS152 campaign,
or without options for falsification tests. No output can certify a
physical BFS convergence: every V73 direction is a private trial
with no commit path.

Producer contract (``steady_incompressible_solver.h``,
``bfs_post_sst_direction_v73.h``): V73 requires the V72 fixed-point
run (hence V71/V69/V68/V65, with V70 disabled) and probes, at
iteration 23 retry 8, 24 fixed ``(gamma, pressure_fraction)``
directions in producer order from the same private post-SST state
whose mass is the V72 summary ``final_mass``. A direction reaching
the SST source audit emits ``BFS_POST_SST_SOURCE_V73`` rows for
cells 0 then 12 during the probe (``scientific<<setprecision(12)``,
fixed field order, signed parts closing on ``omega_raw_delta``);
the 24 ``BFS_POST_SST_DIRECTION_V73`` rows and one
``BFS_POST_SST_SUMMARY_V73`` row follow as one contiguous block
immediately before the V72 attempt rows. A direction failing
before the merit evaluation carries ``inf`` merit/growth, zero
cells, zero flags and the exception text as ``reason``; one whose
source audit throws on cell 12 keeps its cell-0 source row and
filled metrics with ``evaluated=0`` and is not counted. The
baseline is the V69 log, exactly as for the V72 audit: the
candidate with its V73 block removed must pass the hardened V72
audit against that baseline, so the full V65/V68/V69/V72 history
is validated, not merely compared. Anything else --
duplicated/extra/reordered fields, coerced numbers, unapproved
directions, incoherent counters, flags or budgets, V70/V71/V74/
V75/V76 rows, a qualification claim, symlinked or aliased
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

SOURCE = "BFS_POST_SST_SOURCE_V73"
DIRECTION = "BFS_POST_SST_DIRECTION_V73"
SUMMARY = "BFS_POST_SST_SUMMARY_V73"
_TAGS = (SOURCE, DIRECTION, SUMMARY)

# V74/V75/V76 are separate experiments on top of V72/V73; their
# rows may not appear in either log of a V73 comparison. (The V72
# audit already forbids V70/V71/V74/V75 in the stripped candidate
# and the baseline; V76 and the V73 block itself are checked here.)
_FORBIDDEN = (
    "BFS_FIXED_DIRECTION_V74",
    "BFS_FIXED_DIRECTION_SUMMARY_V74",
    "BFS_WALL_REGIME_V74",
    "BFS_WALL_FACE_V74",
    "BFS_SST_ARGMAX_V75",
    "BFS_SST_BUDGET_V75",
    "BFS_SST_BUDGET_SUMMARY_V75",
    "BFS_SST_BLOCK_V76",
)

_DIRECTIONS = (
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
_DIRECTION_TOKENS = tuple(
    (f"{gamma:.12e}", f"{fraction:.12e}") for gamma, fraction in _DIRECTIONS
)
_ZERO = f"{0.0:.12e}"
_MASS_TOLERANCE = 1e-10

_DIRECTION_RE = re.compile(
    r"BFS_POST_SST_DIRECTION_V73 iteration=(\S+) retry=(\S+) "
    r"gamma=(\S+) pressure_fraction=(\S+) evaluated=(\S+) "
    r"merit_ratio=(\S+) worst_growth=(\S+) mass_before=(\S+) "
    r"mass_after=(\S+) phi3_before=(\S+) phi3_after=(\S+) "
    r"rAUx0_before=(\S+) rAUx0_after=(\S+) "
    r"rAUx12_before=(\S+) rAUx12_after=(\S+) "
    r"nut0_before=(\S+) nut0_after=(\S+) "
    r"nut12_before=(\S+) nut12_after=(\S+) "
    r"omega0_before=(\S+) omega0_after=(\S+) "
    r"omega12_before=(\S+) omega12_after=(\S+) "
    r"momentum_improved=(\S+) k_improved=(\S+) "
    r"omega_improved=(\S+) mass_improved=(\S+) "
    r"original_guards=(\S+) all_blocks_improved=(\S+) "
    r"mass_closed=(\S+) six_blocks_closed=(\S+) "
    r"private_trial=1 commit_authorized=0 committed=0 qualified=0 "
    r"reason=(\S.*)"
)
_DIRECTION_NAMES = (
    "iteration",
    "retry",
    "gamma",
    "pressure_fraction",
    "evaluated",
    "merit_ratio",
    "worst_growth",
    "mass_before",
    "mass_after",
    "phi3_before",
    "phi3_after",
    "rAUx0_before",
    "rAUx0_after",
    "rAUx12_before",
    "rAUx12_after",
    "nut0_before",
    "nut0_after",
    "nut12_before",
    "nut12_after",
    "omega0_before",
    "omega0_after",
    "omega12_before",
    "omega12_after",
    "momentum_improved",
    "k_improved",
    "omega_improved",
    "mass_improved",
    "original_guards",
    "all_blocks_improved",
    "mass_closed",
    "six_blocks_closed",
    "reason",
)
_CELL_FIELDS = (
    "rAUx0_before",
    "rAUx0_after",
    "rAUx12_before",
    "rAUx12_after",
    "nut0_before",
    "nut0_after",
    "nut12_before",
    "nut12_after",
    "omega0_before",
    "omega0_after",
    "omega12_before",
    "omega12_after",
)
_BEFORE_FIELDS = (
    "rAUx0_before",
    "rAUx12_before",
    "nut0_before",
    "nut12_before",
    "omega0_before",
    "omega12_before",
)
_FLAG_FIELDS = (
    "momentum_improved",
    "k_improved",
    "omega_improved",
    "mass_improved",
    "original_guards",
    "all_blocks_improved",
    "mass_closed",
    "six_blocks_closed",
)
_SOURCE_FIELDS = (
    "iteration",
    "retry",
    "gamma",
    "pressure_fraction",
    "cell",
    "convection_delta",
    "diffusion_delta",
    "production_delta",
    "destruction_delta",
    "cross_delta",
    "sum",
    "omega_raw_delta",
    "private_trial",
    "committed",
    "qualified",
)
_PART_FIELDS = _SOURCE_FIELDS[5:10]
_SUMMARY_FIELDS = (
    "iteration",
    "evaluated",
    "original_guards_ok",
    "simultaneous_descent",
    "initial_mass",
    "smallest_mass",
    "native_momentum_linear_recertified",
    "native_sst_transport_recertified",
    "commit_authorized",
    "committed",
    "qualified",
)


def _direction(line):
    match = _DIRECTION_RE.fullmatch(line)
    if match is None:
        raise ValueError(f"malformed {DIRECTION} evidence")
    raw = dict(zip(_DIRECTION_NAMES, match.groups(), strict=True))
    if raw["iteration"] != "23" or raw["retry"] != "8":
        raise ValueError("V73 probe outside its bounded pilot retry")
    reason = raw["reason"]
    if reason != reason.strip() or any(
        marker in reason for marker in (*_TAGS, *_FORBIDDEN)
    ):
        raise ValueError(f"malformed {DIRECTION} evidence")
    row = {
        "choice": (raw["gamma"], raw["pressure_fraction"]),
        "evaluated": _v69._flag(raw["evaluated"], "evaluated"),
        "mass_before_token": raw["mass_before"],
        "mass_after_token": raw["mass_after"],
        "phi3_before_token": raw["phi3_before"],
        "before_tokens": {name: raw[name] for name in _BEFORE_FIELDS},
        "reason": reason,
    }
    for name in _FLAG_FIELDS:
        row[name] = _v69._flag(raw[name], name)
    for name in ("mass_before", "mass_after"):
        row[name] = _v69._scientific(raw[name], name, nonnegative=True)
    for name in ("phi3_before", "phi3_after", *_CELL_FIELDS):
        _v69._scientific(raw[name], name)
    merit_inf = raw["merit_ratio"] == "inf"
    growth_inf = raw["worst_growth"] == "inf"
    if merit_inf != growth_inf:
        raise ValueError("V73 merit/growth evidence is incoherent")
    row["filled"] = not merit_inf
    if row["filled"]:
        row["merit_ratio"] = _v69._scientific(
            raw["merit_ratio"], "merit_ratio", nonnegative=True
        )
        row["worst_growth"] = _v69._scientific(
            raw["worst_growth"], "worst_growth", nonnegative=True
        )
    if row["evaluated"] and not row["filled"]:
        raise ValueError("evaluated V73 direction carries no merit")
    if row["evaluated"] != (reason == "none"):
        raise ValueError("V73 reason contradicts its evaluated state")
    if not row["filled"]:
        # Failure before the merit evaluation: the producer defaults
        # survive untouched (zero cells, zero flags); only
        # mass_after/phi3_after may already be set.
        if any(row[name] for name in _FLAG_FIELDS) or any(
            raw[name] != _ZERO for name in _CELL_FIELDS
        ):
            raise ValueError("unevaluated V73 direction carries evidence")
        return row
    # Unchanged V65 guards: joint growth and monotone merit gates.
    # cert.original_v65_guards_ok is this same merit acceptance, so
    # original_guards is exactly merit.accepted on the producer.
    joint = _v72._gate_state(row["worst_growth"], 1.20)
    monotone = _v72._gate_state(row["merit_ratio"], 0.995)
    if row["original_guards"] and (joint is False or monotone is False):
        raise ValueError("original_guards contradicts merit/growth")
    if not row["original_guards"] and (joint is not False and monotone is not False):
        raise ValueError("original_guards contradicts merit/growth")
    before, after = row["mass_before"], row["mass_after"]
    if row["mass_improved"] and (before == 0.0 or after > before * (1 + 1e-12)):
        raise ValueError("mass_improved contradicts its printed masses")
    if not row["mass_improved"] and after < before * (1 - 1e-12):
        raise ValueError("mass_improved contradicts its printed masses")
    if row["all_blocks_improved"] != (
        row["momentum_improved"]
        and row["mass_improved"]
        and row["k_improved"]
        and row["omega_improved"]
    ):
        raise ValueError("all_blocks_improved contradicts its blocks")
    if row["mass_closed"] and (_v72._gate_state(after, _MASS_TOLERANCE) is False):
        raise ValueError("false V73 mass closure")
    return row


def _source(line):
    raw = _v69._fields(line, SOURCE, _SOURCE_FIELDS)
    if (
        raw["private_trial"] != "1"
        or raw["committed"] != "0"
        or raw["qualified"] != "0"
    ):
        raise ValueError("V73 SST budget illegally published or qualified")
    if raw["iteration"] != "23" or raw["retry"] != "8":
        raise ValueError("V73 SST budget outside its bounded pilot retry")
    if raw["cell"] not in ("0", "12"):
        raise ValueError("wrong BFS152 SST cell")
    parts = [_v69._scientific(raw[name], name) for name in _PART_FIELDS]
    total = _v69._scientific(raw["sum"], "sum")
    delta = _v69._scientific(raw["omega_raw_delta"], "omega_raw_delta")
    closure = 1e-8 * max(1.0, abs(total), abs(delta)) * (1 + 1e-9)
    if abs(sum(parts) - delta) > closure or abs(total - delta) > closure:
        raise ValueError("nonconservative signed omega source decomposition")
    rounding = 1e-9 * max(1.0, abs(total), sum(abs(part) for part in parts))
    if abs(sum(parts) - total) > rounding:
        raise ValueError("V73 SST budget sum contradicts its parts")
    return {
        "choice": (raw["gamma"], raw["pressure_fraction"]),
        "cell": raw["cell"],
    }


def _summary(line):
    raw = _v69._fields(line, SUMMARY, _SUMMARY_FIELDS)
    if (
        raw["native_momentum_linear_recertified"] != "0"
        or raw["native_sst_transport_recertified"] != "0"
        or raw["commit_authorized"] != "0"
        or raw["committed"] != "0"
        or raw["qualified"] != "0"
    ):
        raise ValueError("private V73 result unlawfully committed")
    if raw["iteration"] != "23":
        raise ValueError("V73 summary outside its pilot iteration")
    row = {
        name: _v69._count(raw[name], name, len(_DIRECTIONS))
        for name in ("evaluated", "original_guards_ok", "simultaneous_descent")
    }
    row["initial_mass_token"] = raw["initial_mass"]
    row["initial_mass"] = _v69._scientific(
        raw["initial_mass"], "initial_mass", nonnegative=True
    )
    row["smallest_mass_token"] = raw["smallest_mass"]
    if raw["smallest_mass"] != "inf":
        _v69._scientific(raw["smallest_mass"], "smallest_mass", nonnegative=True)
    return row


def audit(baseline, candidate):
    """Audit a V73 candidate log against its V69 baseline log."""
    base_lines = _v69._lines(baseline, "baseline log")
    cand_lines = _v69._lines(candidate, "experimental log")
    for lines in (base_lines, cand_lines):
        if any(marker in line for line in lines for marker in _FORBIDDEN):
            raise ValueError("V74/V75/V76 evidence in V73 comparison")
    if any(tag in line for line in base_lines for tag in _TAGS):
        raise ValueError("baseline must not carry V73 probes")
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
            raise ValueError("malformed V73 evidence placement")
        block.append(index)
    if not block or block != list(range(block[0], block[0] + len(block))):
        raise ValueError("V73 evidence is missing or not contiguous")
    following = block[-1] + 1
    if following >= len(cand_lines) or not cand_lines[following].startswith(
        _v72.ATTEMPT + " "
    ):
        raise ValueError("V73 block does not precede the V72 attempts")
    stripped = "\n".join(
        line for index, line in enumerate(cand_lines) if index not in set(block)
    )
    _v72.audit(baseline, stripped)
    v72_summary = next(
        line for line in stripped.split("\n") if line.startswith(_v72.SUMMARY + " ")
    )
    final_mass_token = _v69._fields(v72_summary, _v72.SUMMARY, _v72._SUMMARY_FIELDS)[
        "final_mass"
    ]

    rows = [cand_lines[index] for index in block]
    kinds = [line.split(" ", 1)[0] for line in rows]
    sources = [_source(line) for line in rows if line.startswith(SOURCE)]
    directions = [_direction(line) for line in rows if line.startswith(DIRECTION)]
    summaries = [_summary(line) for line in rows if line.startswith(SUMMARY)]
    if (
        kinds
        != (
            [SOURCE] * len(sources)
            + [DIRECTION] * len(directions)
            + [SUMMARY] * len(summaries)
        )
        or len(directions) != len(_DIRECTIONS)
        or len(summaries) != 1
    ):
        raise ValueError("V73 evidence is duplicated or out of order")
    summary = summaries[0]
    if [row["choice"] for row in directions] != list(_DIRECTION_TOKENS):
        raise ValueError("V73 direction outside its producer order")
    if summary["initial_mass_token"] != final_mass_token or any(
        row["mass_before_token"] != final_mass_token for row in directions
    ):
        raise ValueError("V73 does not start from the V72 final state")
    if len({row["phi3_before_token"] for row in directions}) != 1:
        raise ValueError("V73 directions do not share one source state")
    filled = [row for row in directions if row["filled"]]
    for name in _BEFORE_FIELDS:
        if len({row["before_tokens"][name] for row in filled}) > 1:
            raise ValueError("V73 directions do not share one source state")

    pending = list(sources)
    for row in directions:
        if row["evaluated"]:
            expected = [(row["choice"], "0"), (row["choice"], "12")]
        elif row["filled"]:
            expected = [(row["choice"], "0")]
        else:
            expected = []
        consumed = []
        while (
            len(consumed) < len(expected)
            and pending
            and (pending[0]["choice"], pending[0]["cell"]) == expected[len(consumed)]
        ):
            consumed.append(pending.pop(0))
        if row["evaluated"] and len(consumed) != len(expected):
            raise ValueError("missing two-cell signed SST budgets")
    if pending:
        raise ValueError("source terms refer to an unqualified trial")

    evaluated = [row for row in directions if row["evaluated"]]
    if summary["evaluated"] != len(evaluated):
        raise ValueError("inconsistent V73 evaluated count")
    if summary["original_guards_ok"] != sum(
        row["original_guards"] for row in evaluated
    ):
        raise ValueError("inconsistent original guard total")
    if summary["simultaneous_descent"] != sum(
        row["all_blocks_improved"] for row in evaluated
    ):
        raise ValueError("inconsistent simultaneous block descent count")
    if evaluated:
        smallest = min(evaluated, key=lambda row: row["mass_after"])["mass_after_token"]
        if summary["smallest_mass_token"] != smallest:
            raise ValueError("smallest_mass contradicts the directions")
    elif summary["smallest_mass_token"] != "inf":
        raise ValueError("smallest_mass contradicts the directions")
    return {
        "v73_trials": len(directions),
        "evaluated": summary["evaluated"],
        "guards_ok": summary["original_guards_ok"],
        "simultaneous_descent": summary["simultaneous_descent"],
        "committed": 0,
        "qualified": False,
    }


def falsify():
    from tests.python.test_bfs_v73_evidence_validation import nominal_v73

    baseline, log, expected = nominal_v73()
    assert audit(baseline, log) == expected
    for variant in ({"observe_failure": True}, {"all_unevaluated": True}):
        base, candidate, wanted = nominal_v73(**variant)
        assert audit(base, candidate) == wanted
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
        (baseline, log.replace("commit_authorized=0", "commit_authorized=1", 1)),
        (
            baseline,
            log.replace(
                "native_momentum_linear_recertified=0",
                "native_momentum_linear_recertified=1",
                1,
            ),
        ),
        (
            baseline,
            log.replace(
                "native_sst_transport_recertified=0",
                "native_sst_transport_recertified=1",
                1,
            ),
        ),
        (
            baseline,
            log.replace(
                "evaluated=23 original_guards_ok=8",
                "evaluated=24 original_guards_ok=8",
                1,
            ),
        ),
        (baseline, log.replace("original_guards_ok=8", "original_guards_ok=9", 1)),
        (baseline, log.replace("rAUx0_after=", "broken_rau=", 1)),
        (baseline, log.replace("phi3_after=", "broken_phi=", 1)),
        (baseline, log.replace("iteration=23 retry=8", "iteration=24 retry=8", 1)),
        (
            baseline,
            "\n".join(
                line for line in log.split("\n") if not line.startswith(SOURCE + " ")
            ),
        ),
        (baseline, log.replace("omega_raw_delta=", "omega_raw_delta=9", 1)),
        (baseline, log.replace("all_blocks_improved=1", "all_blocks_improved=0", 1)),
        (
            baseline,
            log
            + next(line for line in log.split("\n") if line.startswith(SUMMARY + " "))
            + "\n",
        ),
        (log, log),
        (baseline, baseline),
    ]
    for i, (base, candidate) in enumerate(attacks):
        try:
            audit(base, candidate)
        except (ValueError, TypeError):
            continue
        raise AssertionError(f"attack {i} passed")
    print(
        "V73_EVIDENCE_FALSIFICATION_PASS " + str(len(attacks)) + "/" + str(len(attacks))
    )


def _check_output(sources, output):
    if output.is_symlink():
        raise ValueError("output must not be a symlink")
    for protected in (*sources, Path(__file__)):
        if protected.resolve() == output.resolve():
            raise ValueError("output must not overwrite the V73 evidence")
        if (
            output.exists()
            and protected.exists()
            and os.path.samefile(protected, output)
        ):
            raise ValueError("output must not overwrite the V73 evidence")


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
        print(f"V73_AUDIT_FAIL: {error}", file=sys.stderr)
        return 3
    print(json.dumps(result, sort_keys=True, allow_nan=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
