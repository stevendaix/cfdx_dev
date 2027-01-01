"""Fail-closed BFS V45 evidence: compare only COMMITTED reassembled physical residuals.

This is evidence for a bounded experimental Picard continuation, never a
certificate of a fully converged BFS/NASA case. Each log must contain the
initial A,b,x0 fingerprint and an explicit final execution marker.

Only exact producer records are counted, in producer order. The V40
fingerprint, V43 field samples, V44 trigger/predictor pair, V13 commits and
the execution summary are validated by ``compare_bfs_period4_v44.extract``.
On top of that, the trial log must carry, for every attempt of every
iteration of one bounded window opened at the first four-cycle candidate:

  COUPLED_PHASE_ESCAPE_V45 iteration=<> retry=<> triggered=<0|1>
      remaining=<> beta=<> linear_candidate_certified=1
      updated_linear_solution_certified=0 physical_qualified=0

emitted after the V44 predictor of the same attempt and before that
iteration's V43 field sample and V13 commit. ``triggered=1`` only on the
attempts of the opening iteration (retries included); the baseline must
contain no V45 event and no V44 intervention outside that opening
iteration. The V13 merit may exceed every printed component: it also
maxes the unprinted momentum global relative residual.
"""

from __future__ import annotations

import argparse
import json
import math
import os
import re
import sys

import compare_bfs_period4_v44 as _v44
from compare_bfs_period4_v44 import extract

_MARKER = "COUPLED_PHASE_ESCAPE_V45"
_EVENT_KEYS = (
    "iteration",
    "retry",
    "triggered",
    "remaining",
    "beta",
    "linear_candidate_certified",
    "updated_linear_solution_certified",
    "physical_qualified",
)
_COMPONENTS = ("U", "p_continuity", "k", "omega", "nut_closure", "merit")
_PRINT_SLACK = 2e-5
_BETA_RE = re.compile(r"(?:0|[1-9][0-9]*)(?:\.[0-9]+)?(?:[eE][+-]?[0-9]+)?\Z")
_STEPS_RE = re.compile(r"(?:0|[1-9][0-9]*)\Z")


def _physical_rows(text: str) -> dict[int, tuple[float, ...]]:
    rows: dict[int, tuple[float, ...]] = {}
    for line in text.split("\n"):
        if not line.startswith("GLOBAL_NONLINEAR_COMMITTED_V13 "):
            continue
        raw = _v44._parse_record(
            line, "GLOBAL_NONLINEAR_COMMITTED_V13", _v44._COMMITTED_KEYS
        )
        iteration = _v44._int_token(
            raw["iteration"], "iteration", 1, _v44.MAX_ITERATION
        )
        vals = tuple(_v44._float_token(raw[key], key) for key in _COMPONENTS)
        # Producer merit also maxes an unprinted component: it may exceed
        # every printed component but must never hide one (rounding slack).
        if vals[-1] + 1e-12 < (1 - 1e-5) * max(vals[:-1]):
            raise ValueError("merit hides a reassembled physical component")
        if iteration in rows:
            raise ValueError("duplicate physical component row")
        rows[iteration] = vals
    return rows


def _scan_events(text: str) -> list[dict]:
    """Exact V45 records in producer position relative to other evidence."""
    events: list[dict] = []
    fingerprint = False
    commits = 0
    sampled: set[int] = set()
    predictor_attempts: set[tuple[int, int]] = set()
    summary = False
    for line in text.split("\n"):
        if _MARKER in line:
            if summary or not fingerprint:
                raise ValueError("V45 event outside the executed evidence")
            raw = _v44._parse_record(line, _MARKER, _EVENT_KEYS)
            if (
                raw["linear_candidate_certified"] != "1"
                or raw["updated_linear_solution_certified"] != "0"
                or raw["physical_qualified"] != "0"
            ):
                raise ValueError(
                    "V45 claimed a damped candidate was a linear/physical certificate"
                )
            event = {
                "iteration": _v44._int_token(
                    raw["iteration"], "iteration", 1, _v44.MAX_ITERATION
                ),
                "retry": _v44._int_token(raw["retry"], "retry", 0, 10_000),
                "triggered": _v44._int_token(raw["triggered"], "triggered", 0, 1),
                "remaining": _v44._int_token(raw["remaining"], "remaining", 1, 128),
                "beta": _v44._float_token(raw["beta"], "beta", high=1.0),
            }
            if event["beta"] <= 0:
                raise ValueError("V45 trial beta is not a bounded nonlinear damping")
            if event["iteration"] != commits + 1:
                raise ValueError("V45 window event out of producer order")
            if event["iteration"] in sampled:
                raise ValueError("V45 event after its field sample")
            if (
                event["triggered"]
                and (
                    event["iteration"],
                    event["retry"],
                )
                not in predictor_attempts
            ):
                raise ValueError(
                    "V45 damping not tied to coherent V44 full-phase predictor"
                )
            events.append(event)
            continue
        if line.startswith("COUPLED_MATRIX_FINGERPRINT_V40 "):
            fingerprint = True
        elif line.startswith("GLOBAL_NONLINEAR_COMMITTED_V13 "):
            commits += 1
        elif line.startswith("OUTER_FIELD_PERIOD_V43 "):
            raw = _v44._parse_record(line, "OUTER_FIELD_PERIOD_V43", _v44._FIELD_KEYS)
            sampled.add(
                _v44._int_token(raw["iteration"], "iteration", 1, _v44.MAX_ITERATION)
            )
        elif line.startswith("COUPLED_PERIOD4_PREDICTOR_V43 "):
            predictor_attempts.add(_v44._parse_predictor(line))
        elif _v44._SUMMARY_RE.fullmatch(line):
            summary = True
    return events


def compare(
    baseline: str,
    variant: str,
    *,
    requested_beta: float,
    steps: int,
    require_window: bool = True,
) -> dict:
    if type(require_window) is not bool:
        raise ValueError("invalid require_window argument")
    if (
        type(requested_beta) not in (int, float)
        or not math.isfinite(requested_beta)
        or not 0.0 < requested_beta <= 1.0
    ):
        raise ValueError("requested V45 beta must be in (0,1]")
    requested_beta = float(requested_beta)
    if type(steps) is not int or not 1 <= steps <= 128:
        raise ValueError("requested V45 window outside 1..128")
    a, b = extract(baseline), extract(variant)
    if a["initial"] != b["initial"]:
        raise ValueError("initial A,b,x0/shape fingerprint mismatch")
    if _scan_events(baseline):
        raise ValueError("baseline already used V45 cycle-escape damping")
    physical_a, physical_b = _physical_rows(baseline), _physical_rows(variant)
    if set(physical_a) != set(a["commits"]) or set(physical_b) != set(b["commits"]):
        raise ValueError("physical component rows do not match committed states")

    events = _scan_events(variant)
    if require_window and not events:
        raise ValueError("no V45 carrier window was actually executed")
    triggered = [e for e in events if e["triggered"]]
    if events and not triggered:
        raise ValueError("V45 damping was not triggered by a full committed orbit")
    start = triggered[0]["iteration"] if triggered else None
    if start is not None:
        if any(e["iteration"] != start for e in triggered):
            raise ValueError("multi-trigger V45 run requires window-by-window evidence")
        if set(b["trigger_iterations"]) != {start}:
            raise ValueError(
                "V45 damping not tied to coherent V44 full-phase predictor"
            )
        if any(i != start for i in a["trigger_iterations"]):
            raise ValueError("baseline V44 intervention outside the V45 window")
        if not all(i in a["commits"] for i in range(1, start)) or not all(
            i in b["commits"] for i in range(1, start)
        ):
            raise ValueError("missing pre-intervention history")
        for i in range(1, start):
            old, new = physical_a[i], physical_b[i]
            if any(abs(t - r) > 1e-10 * max(1.0, abs(r)) for r, t in zip(old, new)):
                raise ValueError(
                    "V45 changed a physical state BEFORE full-cycle detection"
                )
        # Every attempt of every committed window iteration is emitted.
        last_window = min(start + steps - 1, max(b["commits"]))
        covered = {e["iteration"] for e in events}
        if covered != set(range(start, last_window + 1)):
            raise ValueError("V45 carrier window coverage is incomplete")
        attempts: dict[int, list[int]] = {}
        for event in events:
            attempts.setdefault(event["iteration"], []).append(event["retry"])
        for retries in attempts.values():
            if retries != list(range(len(retries))):
                raise ValueError("V45 attempt sequence is not producer-coherent")
    for event in events:
        i, beta = event["iteration"], event["beta"]
        if beta > requested_beta * (1 + _PRINT_SLACK):
            raise ValueError("V45 trial beta is not a bounded nonlinear damping")
        if start is None or i < start or i >= start + steps:
            raise ValueError("V45 carrier damping leaked outside bounded window")
        if event["remaining"] != start + steps - i:
            raise ValueError("V45 remaining window contradicts accepted-state count")
        if event["retry"] == 0 and abs(beta - requested_beta) > (
            _PRINT_SLACK * requested_beta
        ):
            raise ValueError("first-attempt V45 beta differs from requested value")
    if require_window and start not in b["commits"]:
        raise ValueError("first V45 trial not physically committed")
    common = sorted(set(a["commits"]) & set(b["commits"]))
    if not common or common != list(range(1, max(common) + 1)):
        raise ValueError("no contiguous common committed-state comparison")
    last = common[-1]
    post = [i for i in sorted(b["commits"]) if start is not None and i >= start]
    if require_window and not post:
        raise ValueError("no post-trigger physical residual")
    final = b["commits"][max(b["commits"])]
    envelope = min(b["commits"][i] for i in post) if post else None
    return {
        "status": "INCOMPLETE_UNQUALIFIED",
        "physical_converged": False,
        "initial_A_b_x0": a["initial"],
        "first_trigger": start,
        "baseline_commits": len(a["commits"]),
        "trial_commits": len(b["commits"]),
        "common_last": last,
        "baseline_merit_common_last": a["commits"][last],
        "trial_merit_common_last": b["commits"][last],
        "trial_final_merit": final,
        "post_trigger_min_merit": envelope,
        "window_events": len(events),
        "requested_beta": requested_beta,
        "steps": steps,
    }


def _beta_argument(token: str) -> float:
    if len(token) > 40 or _BETA_RE.fullmatch(token) is None:
        raise argparse.ArgumentTypeError(f"invalid beta {token!r}")
    return float(token)


def _steps_argument(token: str) -> int:
    if len(token) > 16 or _STEPS_RE.fullmatch(token) is None:
        raise argparse.ArgumentTypeError(f"invalid steps {token!r}")
    return int(token)


def main(argv: list[str] | tuple[str, ...] | None = None) -> int:
    if argv is not None and (
        type(argv) not in (list, tuple) or not all(type(item) is str for item in argv)
    ):
        print("V45_COMPARE_ERROR: invalid argument list", file=sys.stderr)
        return 2
    tokens = list(sys.argv[1:] if argv is None else argv)
    parser = _v44._Parser(description=__doc__, allow_abbrev=False)
    parser.add_argument("--baseline", required=True)
    parser.add_argument("--trial", required=True)
    parser.add_argument("--beta", type=_beta_argument, required=True)
    parser.add_argument("--steps", type=_steps_argument, required=True)
    parser.add_argument("--output", required=True)
    try:
        seen: set[str] = set()
        for token in tokens:
            name = token.split("=", 1)[0]
            if name.startswith("--"):
                if name in seen:
                    raise ValueError(f"duplicate option {name}")
                seen.add(name)
        args = parser.parse_args(tokens)
        baseline_path = _v44._clean_path(args.baseline, "baseline")
        trial_path = _v44._clean_path(args.trial, "trial")
        output_path = _v44._clean_path(args.output, "output")
        if os.path.abspath(baseline_path) == os.path.abspath(trial_path):
            raise ValueError("baseline and trial must be distinct logs")
        try:
            baseline_info = baseline_path.lstat()
            trial_info = trial_path.lstat()
        except OSError as exc:
            raise ValueError("missing or empty CFDX production log") from exc
        if (baseline_info.st_dev, baseline_info.st_ino) == (
            trial_info.st_dev,
            trial_info.st_ino,
        ):
            raise ValueError("baseline and trial must be distinct logs")
        report = compare(
            _v44._read_log(baseline_path),
            _v44._read_log(trial_path),
            requested_beta=args.beta,
            steps=args.steps,
        )
        payload = json.dumps(report, indent=2, sort_keys=True, allow_nan=False) + "\n"
        _v44._write_output(output_path, (baseline_path, trial_path), payload)
    except SystemExit as exc:  # --help
        return int(exc.code or 0)
    except (ValueError, OSError) as exc:
        print(f"V45_COMPARE_ERROR: {exc}", file=sys.stderr)
        return 2
    print(
        f"V45_COMPARE status={report['status']} first_trigger={report['first_trigger']} "
        f"trial_commits={report['trial_commits']} merit={report['trial_final_merit']:.8g}"
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
