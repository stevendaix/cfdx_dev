"""Fail-closed read-only BFS152 V67 counterfactual auditor.

NO solver convergence certification is emitted. Missing or malformed V67
probes are a hard failure. The same historical V65 gates remain
authoritative.

Producer contract (``steady_incompressible_solver.h``,
``bfs_block_probe_v67.h`` and ``comparable_physical_merit_v65.h``): at
iteration 23, retries 0/4/8/10 first emit nine
``BFS_BLOCK_COUNTERFACTUAL_V67`` rows in the fixed mix order, retry 0
then emits eleven ``BFS_FULL_SIX_COUNTERFACTUAL_V67`` rows for
alpha = 2**-power (power 0..10), and every retry ends with its full
``GLOBAL_SAME_OPERATOR_TRIAL_V65`` row, all
``scientific<<setprecision(12)`` with the same beta token
(``joint_ok`` iff largest growth <= 1.20, ``monotone_ok`` iff merit
ratio <= 0.995, ``accepted = baseline or (joint_ok and monotone_ok)``,
rc/div gaps at most 1e-10). The alpha=1 full-six row reproduces the
retry-0 V65 candidate. Anything else -- duplicate fields resolved
last-wins, junk or unknown tokens, a marker cited in other text,
coerced numbers (``1_0``, ``01``, ``+1``, underflow ``1e-999``), a
qualification claim in any assignment form, symlinked or aliased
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

RETRIES = (0, 4, 8, 10)
FRACTIONS = (
    (0.0, 0.0),
    (0.25, 0.25),
    (0.5, 0.5),
    (0.75, 0.75),
    (1.0, 0.0),
    (1.0, 0.25),
    (1.0, 0.5),
    (0.5, 1.0),
    (0.0, 1.0),
)

_MAX_LOG_BYTES = 2 * 1024**3
_MAX_LINE_CHARS = 65536
_MAX_ROWS = 1_000_000
_MAX_ITERATION = 10_000_000

# Canonical C++ scientific<<setprecision(12) spelling of a double: one
# digit, twelve decimals, signed exponent of at least two digits without
# a superfluous leading zero. inf/nan never match.
_SCIENTIFIC = re.compile(r"-?[0-9]\.[0-9]{12}e[+-](?:[0-9]{2}|[1-9][0-9]{2,})")
_INTEGER = re.compile(r"(?:0|[1-9][0-9]*)")

# A counterfactual row is never a physical qualification, whatever
# assignment spelling a claim elsewhere in the log uses. (A genuine
# unrelated ``committed=1`` row elsewhere is not a V67 claim.)
_CLAIM = re.compile(
    r"(?<![A-Za-z0-9_])(?:qualified|qualified_bfs|physical_qualified|"
    r"physically_qualified|physical_qualification|solver_qualified|"
    r"solver_qualified_last|bfs_qualified|transport_solved|"
    r"convergence_claim)"
    r"[\"']?\s*[:=]\s*[\"']?(?:true|yes|0*1(?:\.0+)?)\b",
    re.IGNORECASE,
)

_MARKERS = (
    "BFS_BLOCK_COUNTERFACTUAL_V67",
    "BFS_FULL_SIX_COUNTERFACTUAL_V67",
    "GLOBAL_SAME_OPERATOR_TRIAL_V65",
)
_MARKER_TOKEN = {
    marker: re.compile(rf"(?<![A-Za-z0-9_]){marker}") for marker in _MARKERS
}

_BLOCK_FIELDS = (
    "iteration",
    "retry",
    "beta",
    "k_fraction",
    "omega_fraction",
    "merit_ratio",
    "largest_growth",
    "worst_block",
    "joint_ok",
    "monotone_ok",
    "original_guards_ok",
    "armijo_reference",
    "counterfactual",
    "transport_solved",
    "committed",
    "qualified",
)
_FULL_FIELDS = (
    "iteration",
    "retry",
    "alpha",
    "merit_ratio",
    "largest_growth",
    "worst_block",
    "joint_ok",
    "monotone_ok",
    "original_guards_ok",
    "counterfactual",
    "carrier_sole_beta",
    "committed",
    "qualified",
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


def _gate(value: float, threshold: float, flag: bool, field: str) -> None:
    """Flag must match ``value <= threshold`` on the unprinted double.

    The 12-decimal printing rounds by at most half a mantissa ulp
    (relative 5e-13), so a printed value exactly at the threshold may
    carry either flag, but nothing further away may contradict it.
    """
    if flag and value > threshold * (1 + 1e-12):
        raise ValueError(f"{field} contradicts its printed value")
    if not flag and value < threshold * (1 - 1e-12):
        raise ValueError(f"{field} contradicts its printed value")


def _gates(raw: dict[str, str], ratio: float, growth: float) -> tuple[bool, bool]:
    joint = _flag(raw["joint_ok"], "joint_ok")
    monotone = _flag(raw["monotone_ok"], "monotone_ok")
    _gate(growth, 1.20, joint, "joint_ok")
    _gate(ratio, 0.995, monotone, "monotone_ok")
    if _flag(raw["original_guards_ok"], "original_guards_ok") != (joint and monotone):
        raise ValueError("original_guards_ok contradicts the producer gates")
    return joint, monotone


def _block(line: str) -> dict:
    raw = _fields(line, _MARKERS[0], _BLOCK_FIELDS)
    if (
        raw["counterfactual"] != "1"
        or raw["transport_solved"] != "0"
        or raw["committed"] != "0"
        or raw["qualified"] != "0"
    ):
        raise ValueError("V67 probe may not certify or commit a state")
    row = {
        "iteration": _count(raw["iteration"], "iteration", _MAX_ITERATION, 1),
        "retry": _count(raw["retry"], "retry", _MAX_ITERATION),
        "beta_token": raw["beta"],
        "beta": _scientific(raw["beta"], "beta", nonnegative=True),
        "k_token": raw["k_fraction"],
        "omega_token": raw["omega_fraction"],
        "k_fraction": _scientific(raw["k_fraction"], "k_fraction", nonnegative=True),
        "omega_fraction": _scientific(
            raw["omega_fraction"], "omega_fraction", nonnegative=True
        ),
        "ratio": _scientific(raw["merit_ratio"], "merit_ratio", nonnegative=True),
        "growth": _scientific(
            raw["largest_growth"], "largest_growth", nonnegative=True
        ),
        "worst_block": _count(raw["worst_block"], "worst_block", 5),
        "reference": _scientific(
            raw["armijo_reference"], "armijo_reference", nonnegative=True
        ),
    }
    if row["iteration"] != 23 or row["retry"] not in RETRIES:
        raise ValueError("V67 probe outside bounded iteration/retry")
    if not 0.0 < row["beta"] <= 1.0:
        raise ValueError("V67 out-of-domain carrier step")
    if not math.isclose(
        row["reference"], 1.0 - 0.005 * row["beta"], rel_tol=1e-12, abs_tol=1e-12
    ):
        raise ValueError("V67 invalid Armijo reference")
    row["joint"], row["monotone"] = _gates(raw, row["ratio"], row["growth"])
    return row


def _full(line: str) -> dict:
    raw = _fields(line, _MARKERS[1], _FULL_FIELDS)
    if (
        raw["counterfactual"] != "1"
        or raw["carrier_sole_beta"] != "0"
        or raw["committed"] != "0"
        or raw["qualified"] != "0"
    ):
        raise ValueError("V67 full-six line must be read-only and global")
    row = {
        "iteration": _count(raw["iteration"], "iteration", _MAX_ITERATION, 1),
        "retry": _count(raw["retry"], "retry", _MAX_ITERATION),
        "alpha_token": raw["alpha"],
        "alpha": _scientific(raw["alpha"], "alpha", nonnegative=True),
        "ratio": _scientific(raw["merit_ratio"], "merit_ratio", nonnegative=True),
        "growth": _scientific(
            raw["largest_growth"], "largest_growth", nonnegative=True
        ),
        "worst_block": _count(raw["worst_block"], "worst_block", 5),
    }
    if row["iteration"] != 23 or row["retry"] != 0:
        raise ValueError("V67 full-six sweep outside bounded diagnostic")
    row["joint"], row["monotone"] = _gates(raw, row["ratio"], row["growth"])
    return row


def _trial(line: str) -> dict:
    raw = _fields(line, _MARKERS[2], _TRIAL_FIELDS)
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
        "growth": _scientific(
            raw["largest_growth"], "largest_growth", nonnegative=True
        ),
        "worst_block": _count(raw["worst_block"], "worst_block", 5),
        "joint": _flag(raw["joint_ok"], "joint_ok"),
        "monotone": _flag(raw["monotone_ok"], "monotone_ok"),
        "accepted": _flag(raw["accepted"], "accepted"),
    }
    gaps = {}
    for name in (
        "old_rc_gap",
        "trial_rc_gap",
        "old_div_gap",
        "trial_div_gap",
        "old_authoritative_phi_gap",
        "trial_authoritative_phi_gap",
    ):
        gaps[name] = _scientific(raw[name], name, nonnegative=True)
    if max(gaps[name] for name in _TRIAL_FIELDS[12:16]) > 1e-10 * (1 + 1e-9):
        raise ValueError("unclosed independent flux / continuity")
    if row["baseline"] != (row["iteration"] == 1):
        raise ValueError("baseline flag contradicts the iteration")
    _gate(row["growth"], 1.20, row["joint"], "joint_ok")
    _gate(row["ratio"], 0.995, row["monotone"], "monotone_ok")
    if row["accepted"] != (row["baseline"] or (row["joint"] and row["monotone"])):
        raise ValueError("accepted contradicts the producer gate")
    if row["old_merit"] > 0:
        expected = row["trial_merit"] / row["old_merit"]
        if not math.isclose(row["ratio"], expected, rel_tol=1e-9, abs_tol=1e-15):
            raise ValueError("ratio contradicts old/trial merit")
    elif row["trial_merit"] == 0 and row["ratio"] != 0:
        raise ValueError("ratio contradicts old/trial merit")
    return row


_PARSERS = {
    _MARKERS[0]: ("block", _block),
    _MARKERS[1]: ("full", _full),
    _MARKERS[2]: ("trial", _trial),
}


def _events(text: object) -> list[tuple[str, dict]]:
    if not isinstance(text, str):
        raise TypeError("V67 evidence must be log text")
    if "\x00" in text or len(text) > _MAX_LOG_BYTES:
        raise ValueError("malformed V67 evidence")
    if _CLAIM.search(text):
        raise ValueError("V67 audit cannot qualify BFS")
    events: list[tuple[str, dict]] = []
    for line in text.split("\n"):
        line = line.removesuffix("\r")
        if len(line) > _MAX_LINE_CHARS:
            raise ValueError("malformed evidence line")
        marker = next(
            (name for name in _MARKERS if _MARKER_TOKEN[name].search(line)),
            None,
        )
        if marker is None:
            continue
        if len(events) > _MAX_ROWS:
            raise ValueError("too many evidence records")
        kind, parser = _PARSERS[marker]
        events.append((kind, parser(line)))
    return events


def _sequence(events: list[tuple[str, dict]]):
    """Validate emission order; return (block rows, full rows, trials).

    A fragment may start at any iteration, but retries within an
    iteration are consecutive from 0, an accepted trial ends its
    iteration, and a rejected trial is retried in the same iteration
    or halts the log. Block/full-six groups precede their trial.
    """
    blocks: list[dict] = []
    full: list[dict] = []
    trials23: dict[int, dict] = {}
    index = 0
    last_iteration = 0
    halted = False
    while index < len(events):
        if halted:
            raise ValueError("records after a halted iteration")
        row = events[index][1]
        iteration = row["iteration"]
        if iteration <= last_iteration:
            raise ValueError("iteration sequence contradicts the producer")
        last_iteration = iteration
        retry = 0
        while True:
            beta_token = None
            if iteration == 23 and retry in RETRIES:
                for k, w in FRACTIONS:
                    if index >= len(events) or events[index][0] != "block":
                        raise ValueError("missing V67 block probe evidence")
                    probe = events[index][1]
                    index += 1
                    if (
                        probe["retry"] != retry
                        or probe["k_token"] != f"{k:.12e}"
                        or probe["omega_token"] != f"{w:.12e}"
                    ):
                        raise ValueError("V67 mix sequence contradicts the producer")
                    if beta_token is None:
                        beta_token = probe["beta_token"]
                    elif probe["beta_token"] != beta_token:
                        raise ValueError("V67 probes do not share one carrier trial")
                    blocks.append(probe)
            if iteration == 23 and retry == 0:
                for power in range(11):
                    if index >= len(events) or events[index][0] != "full":
                        raise ValueError("missing V67 full-six evidence")
                    sweep = events[index][1]
                    index += 1
                    if sweep["alpha_token"] != f"{2.0 ** (-power):.12e}":
                        raise ValueError("V67 alpha sequence contradicts the producer")
                    full.append(sweep)
            if index >= len(events) or events[index][0] != "trial":
                raise ValueError("missing V65 trial evidence")
            trial = events[index][1]
            index += 1
            if trial["iteration"] != iteration or trial["retry"] != retry:
                raise ValueError("trial sequence contradicts the producer")
            if beta_token is not None and trial["beta_token"] != beta_token:
                raise ValueError("V67 probe did not share V65 carrier trial")
            if iteration == 23:
                trials23[retry] = trial
            retry += 1
            if trial["accepted"]:
                break
            if index >= len(events):
                halted = True
                break
            if events[index][1]["iteration"] != iteration:
                halted = True
                break
    return blocks, full, trials23


def audit(text, require_all=True):
    blocks, full, trials23 = _sequence(_events(text))
    if require_all and (
        len(blocks) != len(RETRIES) * len(FRACTIONS) or len(full) != 11
    ):
        raise ValueError("V67 probe is incomplete")
    if full:
        # alpha=1 is the full V65 candidate of the retry-0 trial.
        one = full[0]
        trial = trials23[0]
        if not math.isclose(
            one["ratio"], trial["ratio"], rel_tol=1e-7, abs_tol=1e-7
        ) or not math.isclose(
            one["growth"], trial["growth"], rel_tol=1e-7, abs_tol=1e-7
        ):
            raise ValueError("V67 full-six alpha=1 must reproduce full V65 candidate")
    rows = [
        {
            "retry": probe["retry"],
            "beta": probe["beta"],
            "k_fraction": probe["k_fraction"],
            "omega_fraction": probe["omega_fraction"],
            "ratio": probe["ratio"],
            "growth": probe["growth"],
            "would_pass_original_gates": probe["joint"] and probe["monotone"],
            "armijo_only": probe["joint"]
            and probe["ratio"] <= probe["reference"]
            and not probe["monotone"],
        }
        for probe in blocks
    ]
    full_six = [
        {
            "alpha": sweep["alpha"],
            "ratio": sweep["ratio"],
            "growth": sweep["growth"],
            "would_pass_original_gates": sweep["joint"] and sweep["monotone"],
        }
        for sweep in full
    ]
    historical = []
    for retry, trial in sorted(trials23.items()):
        beta = trial["beta"]
        historical.append(
            {
                "retry": retry,
                "carrier_beta": beta,
                "merit_ratio": trial["ratio"],
                "largest_growth": trial["growth"],
                "unchanged_gate_pass": trial["joint"] and trial["monotone"],
                # Illustrative beta-scaled reference only, not a
                # certified Armijo test: the native SST step is not
                # scaled by the same beta as the carrier state.
                "beta_scaled_reference_pass": trial["joint"]
                and trial["ratio"] <= 1.0 - 0.005 * beta,
            }
        )
    return {
        "schema": "cfdx-bfs-v67-read-only-counterfactual-2",
        "physical_qualification": False,
        "transport_solved": False,
        "compared_against_v65_unchanged": bool(trials23),
        "counterfactual_count": len(rows),
        "historical_v65_trials": historical,
        "full_six_count": len(full_six),
        "full_six_original_gates_pass": sum(
            r["would_pass_original_gates"] for r in full_six
        ),
        "full_six_passes": [r for r in full_six if r["would_pass_original_gates"]],
        "full_six_sweep": full_six,
        "would_pass_historical_gates": sum(
            r["would_pass_original_gates"] for r in rows
        ),
        "armijo_only_count": sum(r["armijo_only"] for r in rows),
        "passing_candidates": [r for r in rows if r["would_pass_original_gates"]],
        "best_joint_candidate_by_retry": {
            str(retry): min(
                (
                    row
                    for row, probe in zip(rows, blocks, strict=True)
                    if row["retry"] == retry and probe["joint"]
                ),
                key=lambda r: r["ratio"],
                default=None,
            )
            for retry in RETRIES
        },
    }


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
            raise ValueError("output must not overwrite the V67 evidence")
        if (
            output.exists()
            and protected.exists()
            and os.path.samefile(protected, output)
        ):
            raise ValueError("output must not overwrite the V67 evidence")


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
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args(argv)
    try:
        _check_output((args.log,), args.output)
        report = audit(_read_log(args.log))
        serialized = (
            json.dumps(report, indent=2, sort_keys=True, allow_nan=False) + "\n"
        )
        _write_atomic(args.output, serialized)
    except (OSError, ValueError, TypeError) as error:
        print(f"V67_AUDIT_FAIL: {error}", file=sys.stderr)
        return 3
    print(
        "V67_COUNTERFACTUAL_AUDIT_COMPLETE",
        report["counterfactual_count"],
        "historical_gate_passes=",
        report["would_pass_historical_gates"],
        "physical_qualification=0",
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
