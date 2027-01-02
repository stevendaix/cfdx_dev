"""Fail-closed V69 same-candidate SST/RC Picard experiment log audit.

This is evidence for an *uncommitted* two-cycle SST transport, NOT proof of
physical convergence. Compare 149 V65 trial decisions against V68 literally.

Producer contract (``steady_incompressible_solver.h``,
``bfs_sst_flux_picard_v69.h``): at iteration 23, retries 0/8/10, the
solver emits, in this order and before the retry's
``GLOBAL_SAME_OPERATOR_TRIAL_V65`` row, one ``BFS_SST_FLUX_SWAP_V68``
row then either two ``BFS_SST_RC_PICARD_V69`` cycle rows
(``scientific<<setprecision(12)``, fixed field order, same ``beta``
token as the V68/V65 rows, cycle 2 starting exactly where cycle 1
ended) or one ``closed=0 reason=...`` rejection row. The baseline is
the V68 log: identical V65 decisions, V68 rows and terminal failure,
and no V69 row. Anything else -- duplicated/extra/reordered fields,
coerced numbers (``1_0``, ``.5``, underflow ``1e-999``, ``beta=inf``),
incoherent ratios or V65 counterfactual flags, a ``closed=0`` row
claiming a commit, junk decision lines identical in both logs, a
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

PREFIXES = ("GLOBAL_SAME_OPERATOR_TRIAL_V65", "BFS_SST_FLUX_SWAP_V68")
RETRIES = (0, 8, 10)

_MAX_LOG_BYTES = 2 * 1024**3
_MAX_LINE_CHARS = 65536
_MAX_ROWS = 1_000_000
_MAX_COUNT = 10_000_000

# Canonical C++ scientific<<setprecision(12) spelling of a double: one
# digit, twelve decimals, signed exponent of at least two digits without
# a superfluous leading zero. inf/nan never match.
_SCIENTIFIC = re.compile(r"-?[0-9]\.[0-9]{12}e[+-](?:[0-9]{2}|[1-9][0-9]{2,})")
_INTEGER = re.compile(r"(?:0|[1-9][0-9]*)")

# A private Picard probe is never a physical qualification, whatever
# assignment spelling a claim elsewhere in the log uses.
_CLAIM = re.compile(
    r"(?<![A-Za-z0-9_])(?:qualified|qualified_bfs|physical_qualified|"
    r"physically_qualified|physical_qualification|solver_qualified|"
    r"solver_qualified_last|bfs_qualified|transport_solved|"
    r"convergence_claim)"
    r"[\"']?\s*[:=]\s*[\"']?(?:true|yes|0*1(?:\.0+)?)\b",
    re.IGNORECASE,
)

_PROBE_MARKER = "BFS_SST_FLUX_SWAP_V68"
_CYCLE_MARKER = "BFS_SST_RC_PICARD_V69"
_TRIAL_MARKER = "GLOBAL_SAME_OPERATOR_TRIAL_V65"
_NONLINEAR_MARKER = "CFDX nonlinear iteration"
_TERMINAL_PREFIX = (
    "CFDX production solver error: V65 state-only physical evaluation failed: "
)
_MARKERS = (_PROBE_MARKER, _CYCLE_MARKER, _TRIAL_MARKER, _NONLINEAR_MARKER)
_MARKER_TOKEN = {
    marker: re.compile(rf"(?<![A-Za-z0-9_]){re.escape(marker)}") for marker in _MARKERS
}
_NONLINEAR = re.compile(
    r"CFDX nonlinear iteration (0|[1-9][0-9]*) rejected; "
    r"retry=(0|[1-9][0-9]*) "
    r"alpha_u=(-?[0-9]+(?:\.[0-9]*)?(?:[eE][+-]?[0-9]+)?) "
    r"alpha_p=(-?[0-9]+(?:\.[0-9]*)?(?:[eE][+-]?[0-9]+)?) "
    r"reason=(\S.*)"
)
_REJECTED = re.compile(
    r"BFS_SST_RC_PICARD_V69 iteration=23 retry=(0|8|10) closed=0 "
    r"reason=(\S.*) private_transport=1 committed=0 qualified=0"
)

_PROBE_FIELDS = (
    "iteration",
    "retry",
    "beta",
    "face",
    "phi_carrier",
    "phi_physical",
    "face_omega_owner",
    "face_omega_neighbour",
    "omega_phys_linf",
    "omega_carrier_linf",
    "omega_effect_fraction",
    "omega_delta_linf",
    "omega_worst_phys",
    "omega_worst_carrier",
    "omega_worst_delta",
    "omega_worst_phys_signed",
    "omega_worst_carrier_signed",
    "omega_phys_cell0",
    "omega_carrier_cell0",
    "omega_phys_cell12",
    "omega_carrier_cell12",
    "k_phys_linf",
    "k_carrier_linf",
    "k_delta_linf",
    "worst_k_delta",
    "face_identity_gap",
    "source_diffusion_gap",
    "same_six_state",
    "sole_phi_changed",
    "committed",
    "qualified",
)
_PROBE_COUNTS = frozenset(
    {
        "iteration",
        "retry",
        "face",
        "omega_worst_phys",
        "omega_worst_carrier",
        "omega_worst_delta",
        "worst_k_delta",
    }
)
_PROBE_NONNEGATIVE = frozenset(
    {
        "beta",
        "omega_phys_linf",
        "omega_carrier_linf",
        "omega_delta_linf",
        "k_phys_linf",
        "k_carrier_linf",
        "k_delta_linf",
        "face_identity_gap",
        "source_diffusion_gap",
    }
)
_CYCLE_FIELDS = (
    "iteration",
    "retry",
    "beta",
    "cycle",
    "omega_phys_before",
    "omega_phys_after",
    "omega_ratio",
    "k_phys_after",
    "merit_before",
    "merit_after",
    "merit_ratio",
    "continuity_before",
    "continuity_after",
    "rc_phi_change_linf",
    "nut_change_linf",
    "rc_closed",
    "v65_merit_ratio",
    "v65_worst_growth",
    "v65_worst_block",
    "v65_joint_ok",
    "v65_monotone_ok",
    "v65_would_pass",
    "private_transport",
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


def _count(token: str, field: str, maximum: int = _MAX_COUNT, minimum: int = 0) -> int:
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


def _close(value: float, expected: float) -> bool:
    return math.isclose(value, expected, rel_tol=1e-9, abs_tol=1e-300)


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


def _ratio(after: float, before: float, printed: float, field: str) -> None:
    # Producer: after / max(before, 1e-300), and it throws unless the
    # ratio is finite, so a printed finite ratio bounds both operands.
    expected = after / max(before, 1e-300)
    if not math.isfinite(expected) or not math.isclose(
        printed, expected, rel_tol=1e-9, abs_tol=1e-15
    ):
        raise ValueError(f"{field} contradicts its before/after values")


def _probe(line: str) -> dict:
    raw = _fields(line, _PROBE_MARKER, _PROBE_FIELDS)
    if (
        raw["same_six_state"] != "1"
        or raw["sole_phi_changed"] != "1"
        or raw["committed"] != "0"
        or raw["qualified"] != "0"
    ):
        raise ValueError("flux substitution is not read-only / same-state")
    row: dict = {"beta_token": raw["beta"]}
    for name in _PROBE_FIELDS[:-4]:
        if name in _PROBE_COUNTS:
            row[name] = float(_count(raw[name], name))
        else:
            row[name] = _scientific(
                raw[name], name, nonnegative=name in _PROBE_NONNEGATIVE
            )
    for name in _PROBE_FIELDS[-4:]:
        row[name] = float(_flag(raw[name], name))
    if row["iteration"] != 23 or row["retry"] not in RETRIES or row["face"] != 3:
        raise ValueError("off-scope V68 evidence")
    if not 0.0 < row["beta"] <= 1.0:
        raise ValueError("V68 out-of-domain carrier step")
    if row["face_identity_gap"] > 1.0e-9 or row["source_diffusion_gap"] > 1.0e-8:
        raise ValueError("V68 independent FV identity does not close")
    phys = row["omega_phys_linf"]
    carrier = row["omega_carrier_linf"]
    expected = (phys - carrier) / max(phys, 1.0e-300)
    if not math.isfinite(expected) or not math.isclose(
        row["omega_effect_fraction"], expected, rel_tol=1e-9, abs_tol=1e-12
    ):
        raise ValueError("incorrect omega change fraction")
    for prefix in ("omega", "k"):
        delta = row[f"{prefix}_delta_linf"]
        high = row[f"{prefix}_phys_linf"] + row[f"{prefix}_carrier_linf"]
        low = abs(row[f"{prefix}_phys_linf"] - row[f"{prefix}_carrier_linf"])
        if delta > high * (1 + 1e-9) or delta < low * (1 - 1e-9):
            raise ValueError("delta linf contradicts the producer triangle bounds")
    if not _close(abs(row["omega_worst_phys_signed"]), phys):
        raise ValueError("worst signed residual contradicts omega phys linf")
    if abs(row["omega_worst_carrier_signed"]) > carrier * (1 + 1e-9):
        raise ValueError("worst carrier signed residual above carrier linf")
    for cell in (0, 12):
        if abs(row[f"omega_phys_cell{cell}"]) > phys * (1 + 1e-9):
            raise ValueError("cell residual above omega phys linf")
        if abs(row[f"omega_carrier_cell{cell}"]) > carrier * (1 + 1e-9):
            raise ValueError("cell residual above omega carrier linf")
        if row["omega_worst_phys"] == cell and (
            row[f"omega_phys_cell{cell}"] != row["omega_worst_phys_signed"]
        ):
            raise ValueError("worst cell residual contradicts worst signed")
        if row["omega_worst_carrier"] == cell and not _close(
            abs(row[f"omega_carrier_cell{cell}"]), carrier
        ):
            raise ValueError("worst carrier cell contradicts carrier linf")
        if row["omega_worst_delta"] == cell and not _close(
            abs(row[f"omega_phys_cell{cell}"] - row[f"omega_carrier_cell{cell}"]),
            row["omega_delta_linf"],
        ):
            raise ValueError("worst delta cell contradicts omega delta linf")
    return row


def _cycle(line: str) -> dict:
    raw = _fields(line, _CYCLE_MARKER, _CYCLE_FIELDS)
    if (
        raw["private_transport"] != "1"
        or raw["committed"] != "0"
        or raw["qualified"] != "0"
    ):
        raise ValueError("V69 probe was incorrectly committed or certified")
    if raw["rc_closed"] != "1":
        raise ValueError("V69 non-closed Rhie-Chow flux used for evidence")
    row: dict = {
        "iteration": _count(raw["iteration"], "iteration", minimum=1),
        "retry": _count(raw["retry"], "retry"),
        "beta_token": raw["beta"],
        "beta": _scientific(raw["beta"], "beta", nonnegative=True),
        "cycle": _count(raw["cycle"], "cycle", 2, minimum=1),
        "v65_worst_block": _count(raw["v65_worst_block"], "v65_worst_block", 5),
        "v65_joint_ok": int(_flag(raw["v65_joint_ok"], "v65_joint_ok")),
        "v65_monotone_ok": int(_flag(raw["v65_monotone_ok"], "v65_monotone_ok")),
        "v65_would_pass": int(_flag(raw["v65_would_pass"], "v65_would_pass")),
        "_chain": {
            name: raw[name]
            for name in (
                "omega_phys_before",
                "omega_phys_after",
                "merit_before",
                "merit_after",
                "continuity_before",
                "continuity_after",
            )
        },
    }
    for name in (
        "omega_phys_before",
        "omega_phys_after",
        "omega_ratio",
        "k_phys_after",
        "merit_before",
        "merit_after",
        "merit_ratio",
        "continuity_before",
        "continuity_after",
        "rc_phi_change_linf",
        "nut_change_linf",
        "v65_merit_ratio",
        "v65_worst_growth",
    ):
        row[name] = _scientific(raw[name], name, nonnegative=True)
    if row["iteration"] != 23 or row["retry"] not in RETRIES:
        raise ValueError("off-scope V69 evidence")
    if not 0.0 < row["beta"] <= 1.0:
        raise ValueError("V69 out-of-domain carrier step")
    _ratio(
        row["omega_phys_after"],
        row["omega_phys_before"],
        row["omega_ratio"],
        "omega_ratio",
    )
    _ratio(row["merit_after"], row["merit_before"], row["merit_ratio"], "merit_ratio")
    _gate(row["v65_worst_growth"], 1.20, bool(row["v65_joint_ok"]), "v65_joint_ok")
    _gate(
        row["v65_merit_ratio"],
        0.995,
        bool(row["v65_monotone_ok"]),
        "v65_monotone_ok",
    )
    if row["v65_would_pass"] != (row["v65_joint_ok"] & row["v65_monotone_ok"]):
        raise ValueError("V69 V65 counterfactual decision inconsistent")
    return row


def _rejected(line: str) -> dict:
    match = _REJECTED.fullmatch(line)
    if match is None:
        raise ValueError(f"malformed {_CYCLE_MARKER} evidence")
    return {"iteration": 23, "retry": int(match.group(1)), "reason": match.group(2)}


def _trial(line: str) -> dict:
    raw = _fields(line, _TRIAL_MARKER, _TRIAL_FIELDS)
    if raw["same_state_operator"] != "1" or raw["qualified"] != "0":
        raise ValueError("fabricated same-state/physical qualification")
    if raw["committed"] != "0":
        raise ValueError("trial record cannot claim a commit")
    row = {
        "iteration": _count(raw["iteration"], "iteration", minimum=1),
        "retry": _count(raw["retry"], "retry"),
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
    gaps = {
        name: _scientific(raw[name], name, nonnegative=True)
        for name in _TRIAL_FIELDS[12:18]
    }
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


def _nonlinear(line: str) -> dict:
    match = _NONLINEAR.fullmatch(line)
    if match is None:
        raise ValueError("malformed nonlinear iteration evidence")
    iteration = _count(match.group(1), "iteration", minimum=1)
    retry = _count(match.group(2), "retry", minimum=1)
    for token in match.group(3, 4):
        if not math.isfinite(float(token)):
            raise ValueError("malformed nonlinear iteration evidence")
    if iteration > 23:
        raise ValueError("nonlinear iteration outside the V65 campaign")
    return {"iteration": iteration, "retry": retry}


def _lines(text: object, label: str) -> list[str]:
    if not isinstance(text, str):
        raise TypeError(f"V69 {label} must be log text")
    if "\x00" in text or len(text) > _MAX_LOG_BYTES:
        raise ValueError(f"malformed V69 {label}")
    if _CLAIM.search(text):
        raise ValueError("V69 audit cannot qualify BFS")
    lines = []
    for line in text.split("\n"):
        line = line.removesuffix("\r")
        if len(line) > _MAX_LINE_CHARS:
            raise ValueError("malformed evidence line")
        lines.append(line)
    return lines


def _events(lines: list[str]) -> list[tuple[str, dict, str]]:
    events: list[tuple[str, dict, str]] = []
    for line in lines:
        if "CFDX production solver error:" in line:
            if (
                not line.startswith(_TERMINAL_PREFIX)
                or not line[len(_TERMINAL_PREFIX) :].strip()
            ):
                raise ValueError("malformed terminal solver error")
            events.append(("terminal", {}, line))
            continue
        marker = next(
            (name for name in _MARKERS if _MARKER_TOKEN[name].search(line)),
            None,
        )
        if marker is None:
            continue
        if len(events) > _MAX_ROWS:
            raise ValueError("too many evidence records")
        if marker == _NONLINEAR_MARKER:
            events.append(("nonlinear", _nonlinear(line), line))
        elif marker == _PROBE_MARKER:
            events.append(("probe", _probe(line), line))
        elif marker == _TRIAL_MARKER:
            events.append(("trial", _trial(line), line))
        elif " closed=0 " in line:
            events.append(("rejected", _rejected(line), line))
        else:
            events.append(("cycle", _cycle(line), line))
    return events


def audit(experimental, baseline, require_complete=False):
    exp_lines = _lines(experimental, "experimental log")
    base_lines = _lines(baseline, "baseline log")
    exp_events = _events(exp_lines)
    base_events = _events(base_lines)
    if any(kind in ("cycle", "rejected") for kind, _row, _line in base_events):
        raise ValueError("baseline must not carry V69 probes")
    decisions = [
        line for kind, _row, line in exp_events if kind in ("trial", "nonlinear")
    ]
    ref = [line for kind, _row, line in base_events if kind in ("trial", "nonlinear")]
    if not ref or decisions != ref:
        raise ValueError("V69 altered or lost the historical V65 trace")
    probes_exp = [line for kind, _row, line in exp_events if kind == "probe"]
    probes_base = [line for kind, _row, line in base_events if kind == "probe"]
    if probes_exp != probes_base or len(probes_exp) != len(RETRIES):
        raise ValueError("V69 altered or lost the historical V68 trace")
    for events, lines in ((exp_events, exp_lines), (base_events, base_lines)):
        terminals = [line for kind, _row, line in events if kind == "terminal"]
        nonempty = [line for line in lines if line]
        if len(terminals) != 1 or not nonempty or nonempty[-1] != terminals[0]:
            raise ValueError("V69 must not certify nonconverged physical campaign")
    if [line for kind, _r, line in exp_events if kind == "terminal"] != [
        line for kind, _r, line in base_events if kind == "terminal"
    ]:
        raise ValueError("V69 altered the terminal solver failure")

    records: list[dict] = []
    negative: list[dict] = []
    trials: list[dict] = []
    pending_probe = None
    pending_cycles: list[dict] = []
    pending_rejected = None
    iteration = 1
    retry = 0
    for position, (kind, row, _line) in enumerate(exp_events):
        if kind == "terminal":
            if position != len(exp_events) - 1:
                raise ValueError("records after the terminal failure")
            break
        if kind == "nonlinear":
            continue
        if kind == "probe":
            if pending_probe is not None:
                raise ValueError("duplicated V68 flux swap probe")
            pending_probe = row
            continue
        if kind in ("cycle", "rejected"):
            if pending_probe is None:
                raise ValueError("V69 probe without its V68 flux swap row")
            if int(pending_probe["retry"]) != row["retry"]:
                raise ValueError("V69 probe outside its bounded retry")
            if kind == "rejected":
                if pending_cycles or pending_rejected is not None:
                    raise ValueError("duplicated V69 rejection")
                pending_rejected = row
            else:
                if pending_rejected is not None:
                    raise ValueError("V69 cycle after its rejection")
                if row["cycle"] != len(pending_cycles) + 1:
                    raise ValueError("V69 cycles out of producer order")
                if row["beta_token"] != pending_probe["beta_token"]:
                    raise ValueError("V69 probe did not share V68 carrier trial")
                if pending_cycles:
                    previous = pending_cycles[-1]["_chain"]
                    current = row["_chain"]
                    for before, after in (
                        ("omega_phys_before", "omega_phys_after"),
                        ("merit_before", "merit_after"),
                        ("continuity_before", "continuity_after"),
                    ):
                        if current[before] != previous[after]:
                            raise ValueError(
                                "V69 cycle does not start where the previous ended"
                            )
                pending_cycles.append(row)
            continue
        trial = row
        if trial["iteration"] != iteration or trial["retry"] != retry:
            raise ValueError("trial sequence contradicts the producer")
        if iteration == 23 and retry in RETRIES:
            if pending_probe is None or int(pending_probe["retry"]) != retry:
                raise ValueError("missing V68 flux swap probe")
            if pending_probe["beta_token"] != trial["beta_token"]:
                raise ValueError("V68 probe did not share V65 carrier trial")
            if pending_rejected is not None:
                if pending_rejected["retry"] != retry:
                    raise ValueError("V69 rejection outside its bounded retry")
                negative.append(pending_rejected)
            records.extend(pending_cycles)
        elif (
            pending_probe is not None or pending_cycles or pending_rejected is not None
        ):
            raise ValueError("V68/V69 probe outside its bounded retry")
        pending_probe = None
        pending_cycles = []
        pending_rejected = None
        trials.append(trial)
        if trial["accepted"]:
            iteration += 1
            retry = 0
        else:
            retry += 1
    if pending_probe is not None or pending_cycles or pending_rejected is not None:
        raise ValueError("V68/V69 probe without its V65 trial")
    accepted = sum(trial["accepted"] for trial in trials)
    if (
        len(trials) != 149
        or accepted != 22
        or not trials
        or trials[-1]["iteration"] != 23
        or trials[-1]["accepted"]
    ):
        raise ValueError("V65 reference campaign not fully reproduced")
    expected = {(r, c) for r in RETRIES for c in (1, 2)}
    observed = {(r["retry"], r["cycle"]) for r in records}
    complete = len(records) == 6 and observed == expected and not negative
    if require_complete and not complete:
        raise ValueError("V69 incomplete private SST/RC cycle evidence")
    if not records and not negative:
        raise ValueError("V69 experiment did not execute")
    public = [
        {
            key: value
            for key, value in row.items()
            if not key.startswith("_") and key != "beta_token"
        }
        for row in records
    ]
    return {
        "private_cycle_evidence_complete": complete,
        "replay_exact": {prefix: True for prefix in PREFIXES},
        "historical_counts": {PREFIXES[0]: len(trials), PREFIXES[1]: len(probes_exp)},
        "probe_records": public,
        "rejected_probes": negative,
        "physical_bfs_converged": False,
        "qualified": False,
        "interpretation": "read-only SST transport with candidate-owned RC flux; no physical commit",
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
            raise ValueError("output must not overwrite the V69 evidence")
        if (
            output.exists()
            and protected.exists()
            and os.path.samefile(protected, output)
        ):
            raise ValueError("output must not overwrite the V69 evidence")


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
    parser.add_argument("--baseline", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args(argv)
    try:
        _check_output((args.log, args.baseline), args.output)
        report = audit(
            _read_log(args.log), _read_log(args.baseline), require_complete=True
        )
        serialized = (
            json.dumps(report, indent=2, sort_keys=True, allow_nan=False) + "\n"
        )
        _write_atomic(args.output, serialized)
    except (OSError, ValueError, TypeError) as error:
        print(f"V69_AUDIT_FAIL: {error}", file=sys.stderr)
        return 3
    print(
        "V69_AUDIT_RECORDED candidate_cycles=",
        len(report["probe_records"]),
        "negative=",
        len(report["rejected_probes"]),
        "v65_trials=",
        report["historical_counts"][PREFIXES[0]],
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
