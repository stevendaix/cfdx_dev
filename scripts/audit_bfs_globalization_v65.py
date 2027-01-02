"""Fail-closed BFS152 V65 evaluation of same-state V47 versus historical COUPLED.

This is an execution/cause audit, NOT physical validation. A solver exit with
'Converged NO' is never promoted to PASS by a falling merit or a CTest PASS.
The physical model must be identical except explicitly listed globalization
flags, and every successful V65 transaction must be traceable to a same-state
Fphys trial (old and candidate RC/rAU, six blocks, common frozen scales).

Producer contract (``steady_incompressible_solver.h`` and
``comparable_physical_merit_v65.h``): per iteration, trials in retry order
with ``scientific<<setprecision(12)`` doubles, ``baseline`` only at
iteration 1, ``accepted = baseline or (joint_ok and monotone_ok)``,
``joint_ok`` iff ``largest_growth <= 1.20``, ``monotone_ok`` iff
``ratio <= 0.995``, ``ratio = trial_merit / max(old_merit, 1e-300)``,
``worst_block`` in 0..5 and rc/div gaps at most 1e-10; a rejected trial
throws and is retried, so only the final iteration may end on rejections.
Each accepted trial is followed by exactly one V65 commit and one V13
committed row (including ``nut_closure``, merit covering its components),
and no trial follows the terminal ``Converged`` line, whose iteration
count is the committed count. Anything else -- duplicate fields resolved
last-wins, junk or unknown tokens, a marker cited in other text, coerced
numbers (``1_0``, ``01``, ``+1``, underflow ``1e-999``), a qualification
claim in any assignment form, symlinked or aliased evidence -- fails
closed instead of being reinterpreted.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
import re
import stat
import sys
import tempfile
from pathlib import Path

MARKER = "GLOBAL_SAME_OPERATOR_TRIAL_V65 "
COMMIT = "GLOBAL_SAME_OPERATOR_COMMITTED_V65 "
GLOBAL = "GLOBAL_NONLINEAR_COMMITTED_V13 "

_MAX_LOG_BYTES = 2 * 1024**3
_MAX_LINE_CHARS = 65536
_MAX_ROWS = 1_000_000
_MAX_ITERATION = 10_000_000
_MAX_SETUP_JSON_CHARS = 16 * 1024**2

# Canonical C++ scientific<<setprecision(12) spelling of a non-negative
# double: one digit, twelve decimals, signed exponent of at least two
# digits without a superfluous leading zero. inf/nan never match.
_SCIENTIFIC = re.compile(r"[0-9]\.[0-9]{12}e[+-](?:[0-9]{2}|[1-9][0-9]{2,})")
# The V13 producer does not fix the stream precision state, so both the
# default and the scientific spellings of a value are accepted there.
_NUMBER = re.compile(r"(?:0|[1-9][0-9]*)(?:\.[0-9]+)?(?:e[+-][0-9]{2,})?")
_INTEGER = re.compile(r"(?:0|[1-9][0-9]*)")
_TERMINAL = re.compile(r"Converged (YES|NO) Iterations (0|[1-9][0-9]*)")
_CONVERGED_TOKEN = re.compile(r"(?<![A-Za-z])Converged(?![A-Za-z])")

# A committed row is never a physical qualification, whatever assignment
# spelling a claim elsewhere in the log uses.
_CLAIM = re.compile(
    r"(?<![A-Za-z0-9_])(?:qualified|qualified_bfs|physical_qualified|"
    r"physically_qualified|physical_qualification|solver_qualified|"
    r"solver_qualified_last|bfs_qualified)[\"']?\s*[:=]\s*[\"']?"
    r"(?:true|yes|0*1(?:\.0+)?)\b",
    re.IGNORECASE,
)

_MARKERS = (
    "GLOBAL_SAME_OPERATOR_TRIAL_V65",
    "GLOBAL_SAME_OPERATOR_COMMITTED_V65",
    "GLOBAL_NONLINEAR_COMMITTED_V13",
)
_MARKER_TOKEN = {
    marker: re.compile(rf"(?<![A-Za-z0-9_]){marker}(?![A-Za-z0-9_])")
    for marker in _MARKERS
}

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


def _scientific(token: str, field: str) -> float:
    if _SCIENTIFIC.fullmatch(token) is None:
        raise ValueError(f"invalid numeric evidence: {field}")
    mantissa = token.split("e", 1)[0]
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


def _trial(line: str) -> dict:
    raw = _fields(line, _MARKERS[0], _TRIAL_FIELDS)
    if raw["same_state_operator"] != "1" or raw["qualified"] != "0":
        raise ValueError("fabricated same-state/physical qualification")
    if raw["committed"] != "0":
        raise ValueError("trial record cannot claim a commit")
    row = {
        "iteration": _count(raw["iteration"], "iteration", _MAX_ITERATION, 1),
        "retry": _count(raw["retry"], "retry", _MAX_ITERATION),
        "beta": _scientific(raw["beta"], "beta"),
        "baseline": _flag(raw["baseline"], "baseline"),
        "old_merit": _scientific(raw["old_merit"], "old_merit"),
        "trial_merit": _scientific(raw["trial_merit"], "trial_merit"),
        "ratio": _scientific(raw["ratio"], "ratio"),
        "largest_growth": _scientific(raw["largest_growth"], "largest_growth"),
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
        row[name] = _scientific(raw[name], name)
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
    raw = _fields(line, _MARKERS[1], _COMMIT_FIELDS)
    if raw["qualified"] != "0":
        raise ValueError("V65 commit cannot qualify BFS")
    row = {
        "iteration": _count(raw["iteration"], "iteration", _MAX_ITERATION, 1),
        "merit": _scientific(raw["merit"], "merit"),
        "ratio": _scientific(raw["ratio"], "ratio"),
        "baseline": _flag(raw["baseline"], "baseline"),
        "physical_converged": _flag(raw["physical_converged"], "physical_converged"),
    }
    if row["baseline"] != (row["iteration"] == 1):
        raise ValueError("commit baseline contradicts the iteration")
    return row


def _physical(line: str) -> dict:
    raw = _fields(line, _MARKERS[2], _PHYSICAL_FIELDS)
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


def _check_text(text: object, label: str) -> str:
    if not isinstance(text, str):
        raise TypeError(f"{label} evidence must be log text")
    if "\x00" in text or len(text) > _MAX_LOG_BYTES:
        raise ValueError(f"malformed {label} evidence")
    if _CLAIM.search(text):
        raise ValueError("V65 audit cannot qualify BFS")
    return text


def _events(text: str, *, v65: bool) -> tuple[list[tuple[str, dict]], tuple | None]:
    """Relevant records in emission order, plus the terminal line."""
    events: list[tuple[str, dict]] = []
    terminal = None
    for line in text.split("\n"):
        line = line.removesuffix("\r")
        if len(line) > _MAX_LINE_CHARS:
            raise ValueError("malformed evidence line")
        if v65 and _CONVERGED_TOKEN.search(line):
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
        if marker == _MARKERS[0]:
            if not v65:
                raise ValueError("V65 trial in a non-V65 log")
            events.append(("trial", _trial(line)))
        elif marker == _MARKERS[1]:
            if not v65:
                raise ValueError("V65 commit in a non-V65 log")
            events.append(("commit", _commit(line)))
        else:
            events.append(("physical", _physical(line)))
    return events, terminal


def physical_rows(log):
    """Consecutive V13 committed rows of a baseline/historical log."""
    events, _ = _events(_check_text(log, "physical"), v65=False)
    result = {}
    for kind, row in events:
        if kind != "physical" or row["iteration"] != len(result) + 1:
            raise ValueError("missing/fragmented physical committed states")
        result[row["iteration"]] = row
    if not result:
        raise ValueError("missing/fragmented physical committed states")
    return result


def old_baseline_at_iteration(log, iteration):
    if log is None:
        return None
    physical = physical_rows(log)
    if iteration not in physical:
        return None
    return {
        "iteration": iteration,
        "U": physical[iteration]["U"],
        "continuity": physical[iteration]["p_continuity"],
    }


def audit(log, baseline_log=None, historical_v47_log=None):
    events, terminal = _events(_check_text(log, "V65"), v65=True)
    trials: list[dict] = []
    records = []
    physical = {}
    halted_trials: list[dict] = []
    index = 0
    iteration = 1
    while index < len(events):
        # Trials of this iteration, retries 0,1,2,...; a rejection is
        # retried, so only the last trial may be accepted, and an
        # all-rejected group ends the log (the halted iteration).
        group = []
        while index < len(events) and events[index][0] == "trial":
            group.append(events[index][1])
            index += 1
        if not group or any(
            row["iteration"] != iteration or row["retry"] != retry
            for retry, row in enumerate(group)
        ):
            raise ValueError("trial sequence contradicts the producer")
        if any(row["accepted"] for row in group[:-1]):
            raise ValueError("trial after an accepted trial")
        trials.extend(group)
        if not group[-1]["accepted"]:
            halted_trials = group
            if index != len(events):
                raise ValueError("records after a halted iteration")
            break
        trial = group[-1]
        if index + 2 > len(events):
            raise ValueError("missing V65 commit/physical certificate")
        (commit_kind, commit), (physical_kind, row) = events[index : index + 2]
        if (
            commit_kind != "commit"
            or physical_kind != "physical"
            or commit["iteration"] != iteration
            or row["iteration"] != iteration
        ):
            raise ValueError("commit sequence contradicts the producer")
        index += 2
        if not math.isclose(
            trial["trial_merit"], commit["merit"], rel_tol=1e-10, abs_tol=1e-13
        ) or not math.isclose(
            trial["ratio"], commit["ratio"], rel_tol=1e-10, abs_tol=1e-13
        ):
            raise ValueError("trial/commit mismatch")
        if commit["physical_converged"] != row["converged"]:
            raise ValueError("physical qualification not consistent")
        physical[iteration] = row
        records.append(
            {
                "iteration": iteration,
                "beta": trial["beta"],
                "retry": trial["retry"],
                "same_operator_merit": trial["trial_merit"],
                "merit_ratio": trial["ratio"],
                "U_post_sst": row["U"],
                "continuity": row["p_continuity"],
            }
        )
        iteration += 1
    if not records:
        raise ValueError("no consecutive V65 committed history")
    if terminal is not None:
        converged, terminal_iterations, terminal_at = terminal
        if (
            halted_trials
            or terminal_iterations != len(records)
            or terminal_at != len(events)
        ):
            raise ValueError("terminal line contradicts the committed history")
    else:
        converged = False
    base = None
    historical = None
    if baseline_log is not None:
        old = physical_rows(baseline_log)
        base = {
            "committed_steps": len(old),
            "last_momentum": old[max(old)]["U"],
            "last_continuity": old[max(old)]["p_continuity"],
            "worsening_transitions": sum(
                old[i]["U"] > old[i - 1]["U"] for i in range(2, len(old) + 1)
            ),
        }
    if historical_v47_log is not None:
        old = physical_rows(historical_v47_log)
        historical = {
            "committed_steps": len(old),
            "last_momentum": old[max(old)]["U"],
            "last_continuity": old[max(old)]["p_continuity"],
            "failed_at_iteration": len(old) + 1,
        }
    # A printed terminal marker without 40 actual transaction certificates is
    # insufficient: an incomplete, forged, or truncated log must fail closed.
    complete = len(records) == 40 and terminal is not None
    failed_index = len(records) + 1
    halted = {
        "iteration": failed_index,
        "trials": len(halted_trials),
        "all_rejected": bool(halted_trials)
        and all(not row["accepted"] for row in halted_trials),
        "smallest_beta": min((row["beta"] for row in halted_trials), default=None),
        "last_ratio": halted_trials[-1]["ratio"] if halted_trials else None,
        "last_joint_ok": int(halted_trials[-1]["joint_ok"]) if halted_trials else None,
        "last_monotone_ok": int(halted_trials[-1]["monotone_ok"])
        if halted_trials
        else None,
    }
    has_final_convergence = converged and any(
        row["converged"] for row in physical.values()
    )
    return {
        "schema": "CFDX-BFS-V65-COMPARABLE-MERIT/1",
        "comparison": "same state-only Fphys at old and candidate; old-state block scaling frozen",
        "iterations_committed": len(records),
        "trial_count": len(trials),
        "rejected_trials": sum(not row["accepted"] for row in trials),
        "min_beta": min(row["beta"] for row in records),
        "last_U": records[-1]["U_post_sst"],
        "last_continuity": records[-1]["continuity"],
        "last_merit": records[-1]["same_operator_merit"],
        "complete_40_iteration_run": complete,
        "certified_convergence": has_final_convergence,
        "physical_qualification": False,
        "historical_coupled": base,
        "historical_v47": historical,
        "halted_trial": halted,
        "historical_at_same_iteration": (
            old_baseline_at_iteration(baseline_log, len(records)) if base else None
        ),
        "max_authoritative_flux_disagreement": max(
            max(row["old_authoritative_phi_gap"], row["trial_authoritative_phi_gap"])
            for row in trials
        ),
        "records": records,
    }


def _strict_json(text: str):
    def no_duplicates(pairs):
        result = {}
        for key, value in pairs:
            if key in result:
                raise ValueError("duplicate key in case setup")
            result[key] = value
        return result

    def no_constant(name):
        raise ValueError(f"non-finite constant in case setup: {name}")

    return json.loads(text, object_pairs_hook=no_duplicates, parse_constant=no_constant)


def _case_setup(path):
    import h5py

    try:
        with h5py.File(path) as handle:
            attrs = {}
            for name in (
                "mesh_hash",
                "topology_hash",
                "geometry_hash",
                "case_setup_json",
            ):
                if name not in handle.attrs:
                    raise ValueError(f"case is missing {name}")
                value = handle.attrs[name]
                if isinstance(value, bytes):
                    value = value.decode("utf-8")
                if not isinstance(value, str):
                    raise TypeError(f"case attribute {name} is not text")
                attrs[name] = value
    except (OSError, UnicodeDecodeError) as exc:
        raise ValueError(f"unreadable case file: {path}") from exc
    if len(attrs["case_setup_json"]) > _MAX_SETUP_JSON_CHARS:
        raise ValueError("case setup exceeds the size cap")
    try:
        setup = _strict_json(attrs["case_setup_json"])
    except (ValueError, RecursionError) as exc:
        raise ValueError("case setup is not strict JSON") from exc
    if not isinstance(setup, dict) or not isinstance(setup.get("numerics"), dict):
        raise TypeError("case setup has no numerics object")
    if not isinstance(setup["numerics"].get("raw_settings"), dict):
        raise TypeError("case setup has no raw_settings object")
    return attrs, setup


def physical_setup_equal(baseline, corrected):
    baseline_attrs, a = _case_setup(baseline)
    corrected_attrs, b = _case_setup(corrected)
    for name in ("mesh_hash", "topology_hash", "geometry_hash"):
        if baseline_attrs[name] != corrected_attrs[name]:
            raise ValueError("BFS mesh/geometry mismatch")
    flags = (
        "v13_joint_globalization",
        "v14_monotone_global_merit",
        "coupled_composite_backtracking_v47_experimental",
        "coupled_composite_backtracking_retries_v47",
    )
    for key in flags:
        b["numerics"]["raw_settings"].pop(key, None)
    if a != b:
        raise ValueError("physical case changed beyond experimental globalization")


def _read_log(path: Path) -> tuple[str, bytes]:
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
        return payload.decode("utf-8"), payload
    except UnicodeDecodeError as exc:
        raise ValueError("log is not UTF-8 text") from exc


def _sha256_file(path: Path) -> str:
    try:
        fd = os.open(
            path,
            os.O_RDONLY | getattr(os, "O_NOFOLLOW", 0) | getattr(os, "O_NONBLOCK", 0),
        )
    except OSError as exc:
        raise ValueError(f"missing or unreadable file: {path}") from exc
    if not stat.S_ISREG(os.fstat(fd).st_mode):
        os.close(fd)
        raise ValueError(f"not a regular file: {path}")
    digest = hashlib.sha256()
    with os.fdopen(fd, "rb") as stream:
        while chunk := stream.read(1024**2):
            digest.update(chunk)
    return digest.hexdigest()


def _check_output(sources: tuple[Path, ...], output: Path) -> None:
    if output.is_symlink():
        raise ValueError("output must not be a symlink")
    for protected in (*sources, Path(__file__)):
        if protected.resolve() == output.resolve():
            raise ValueError("output must not overwrite the V65 evidence")
        if (
            output.exists()
            and protected.exists()
            and os.path.samefile(protected, output)
        ):
            raise ValueError("output must not overwrite the V65 evidence")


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
    parser.add_argument("--v65-log", required=True, type=Path)
    parser.add_argument("--baseline-log", required=True, type=Path)
    parser.add_argument("--historical-v47-log", required=True, type=Path)
    parser.add_argument("--baseline-case", required=True, type=Path)
    parser.add_argument("--v65-case", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--allow-partial", action="store_true")
    args = parser.parse_args(argv)
    try:
        _check_output(
            (
                args.v65_log,
                args.baseline_log,
                args.historical_v47_log,
                args.baseline_case,
                args.v65_case,
            ),
            args.output,
        )
        physical_setup_equal(args.baseline_case, args.v65_case)
        v65_text, v65_payload = _read_log(args.v65_log)
        baseline_text, baseline_payload = _read_log(args.baseline_log)
        historical_text, _ = _read_log(args.historical_v47_log)
        result = audit(v65_text, baseline_text, historical_text)
        result["sha256"] = {
            "v65_log": hashlib.sha256(v65_payload).hexdigest(),
            "baseline_log": hashlib.sha256(baseline_payload).hexdigest(),
            "baseline_case": _sha256_file(args.baseline_case),
            "v65_case": _sha256_file(args.v65_case),
        }
        serialized = (
            json.dumps(result, indent=2, sort_keys=True, allow_nan=False) + "\n"
        )
        _write_atomic(args.output, serialized)
    except (OSError, ValueError, TypeError) as error:
        print(f"V65_REJECTED: {error}", file=sys.stderr)
        return 3
    print(
        "V65_SAME_OPERATOR_AUDIT steps=",
        result["iterations_committed"],
        " trials=",
        result["trial_count"],
        " complete=",
        int(result["complete_40_iteration_run"]),
        " physically_qualified=0",
    )
    if not result["complete_40_iteration_run"] and not args.allow_partial:
        print(
            "V65_REJECTED: V65 40-iteration execution was incomplete; "
            "report is diagnostic only",
            file=sys.stderr,
        )
        return 3
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
