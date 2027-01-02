"""Fail-closed V70 BFS152 native-log replay and staging audit.

This tool checks evidence, not CFD convergence. Original V69 accepted and
rejected transactions MUST be byte-identical when V70's private probes run.

Producer contract (``steady_incompressible_solver.h``,
``bfs_sst_rc_conservative_v70.h``): V70 requires V69. At iteration 23,
retry 8, after the two V69 cycle rows and before that retry's V65 trial
row, it runs at most three private projection cycles. Each cycle tries
fractions 1, 1/2, ..., 1/128: a failed attempt emits one
``BFS_SST_RC_PRESSURE_REJECT_V70`` row, a projected attempt emits a
``BFS_SST_RC_PRESSURE_PROBE_V70`` row then a
``BFS_SST_RC_CONSERVATIVE_V70`` cycle row (``scientific<<setprecision(12)``,
fixed field order, same ``beta`` token as the V69/V65 rows). A cycle is
selected only when the true post-SST mass strictly improves and the next
cycle starts exactly there; the run terminates by a
``certified_private=1`` row (only after a candidate-eligible cycle), an
exhausted cycle, three selected cycles, or one ``closed=0 reason=...``
row. Exactly one transaction row then proves the live U/p/phi/k/omega/
nu_t state unchanged. The baseline is the V69 log: identical
V65/V68/V69/committed/incompressible/nonlinear/terminal evidence and no
V70 row. Anything else -- duplicated/extra/reordered fields, coerced
numbers, incoherent mass/gate/eligibility values, junk historical lines
identical in both logs, a qualification claim, symlinked or aliased
evidence -- fails closed instead of being reinterpreted. The historical
V65/V68/V69 row contracts are the hardened V69 auditor's, reused here so
the two replays cannot drift apart.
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

try:
    from scripts import audit_bfs_v69_sst_rc_picard as _v69
except ImportError:  # direct ``python scripts/audit_bfs_v70_conservative.py``
    import audit_bfs_v69_sst_rc_picard as _v69  # type: ignore[no-redef]

HISTORICAL_TAGS = (
    "GLOBAL_SAME_OPERATOR_TRIAL_V65",
    "GLOBAL_SAME_OPERATOR_COMMITTED_V65",
    "BFS_SST_RC_PICARD_V69",
    "INCOMPRESSIBLE_ITER",
)

_TRIAL = "GLOBAL_SAME_OPERATOR_TRIAL_V65"
_COMMITTED = "GLOBAL_SAME_OPERATOR_COMMITTED_V65"
_PICARD = "BFS_SST_RC_PICARD_V69"
_PROBE68 = "BFS_SST_FLUX_SWAP_V68"
_INCOMPRESSIBLE = "INCOMPRESSIBLE_ITER"
_NONLINEAR = "CFDX nonlinear iteration"
_CYCLE = "BFS_SST_RC_CONSERVATIVE_V70"
_PRESSURE_PROBE = "BFS_SST_RC_PRESSURE_PROBE_V70"
_PRESSURE_REJECT = "BFS_SST_RC_PRESSURE_REJECT_V70"
_TRANSACTION = "BFS_SST_RC_TRANSACTION_V70"
_V70_MARKERS = (_CYCLE, _PRESSURE_PROBE, _PRESSURE_REJECT, _TRANSACTION)
_MARKERS = (
    _TRIAL,
    _COMMITTED,
    _PICARD,
    _PROBE68,
    _INCOMPRESSIBLE,
    _NONLINEAR,
    *_V70_MARKERS,
)
_MARKER_TOKEN = {
    marker: re.compile(rf"(?<![A-Za-z0-9_]){re.escape(marker)}") for marker in _MARKERS
}

_COMMITTED_FIELDS = (
    "iteration",
    "merit",
    "ratio",
    "baseline",
    "physical_converged",
    "qualified",
)
_INCOMPRESSIBLE_FIELDS = (
    "iter",
    "momentum_residual_rhs_relative",
    "momentum_residual_reference_relative",
    "momentum_residual_raw",
    "momentum_rhs_scale",
    "momentum_residual_reference",
    "momentum_active_component_residual_max",
    "momentum_rhs_scale_components",
    "momentum_rhs_relative_components",
    "continuity_normalized",
    "velocity_change_inf",
    "pressure_change_inf",
    "alpha_u",
    "alpha_p",
    "pressure_linear_iterations",
    "pressure_relative_residual",
    "momentum_linear_iterations",
    "flux_velocity_mismatch_linf",
    "worst_momentum_cell",
    "worst_momentum_patch",
    "high_order_fraction",
    "full_order_eligible",
)
# Default stream formatting (not scientific<<setprecision(12)).
_PLAIN = re.compile(r"-?(?:0|[1-9][0-9]*)(?:\.[0-9]+)?(?:[eE][+-]?[0-9]+)?")
_PRESSURE_PROBE_FIELDS = (
    "iteration",
    "retry",
    "cycle",
    "fraction",
    "frozen_mass_before",
    "frozen_mass_after",
    "pressure_delta",
    "frozen_full",
    "committed",
    "qualified",
)
_CYCLE_FIELDS = (
    "iteration",
    "retry",
    "beta",
    "cycle",
    "fraction",
    "mass_before",
    "mass_frozen_after",
    "mass_true_after_sst",
    "mass_boundary_net",
    "pressure_delta",
    "face_delta",
    "merit_ratio",
    "worst_growth",
    "worst_block",
    "joint_ok",
    "monotone_ok",
    "candidate_eligible",
    "private_trial",
    "committed",
    "qualified",
)
_TRANSACTION_FIELDS = (
    "iteration",
    "retry",
    "U_p_phi_k_omega_nut_unchanged",
    "full_outer_rollback_available",
    "committed",
    "qualified",
)
_CERTIFIED = re.compile(
    r"BFS_SST_RC_CONSERVATIVE_V70 iteration=23 certified_private=1 "
    r"native_full_reassembly_required=1 private_trial=1 committed=0 qualified=0"
)
_CLOSED = re.compile(
    r"BFS_SST_RC_CONSERVATIVE_V70 iteration=23 retry=8 closed=0 "
    r"reason=(\S.*) private_trial=1 committed=0 qualified=0"
)
_PRESSURE_REJECTED = re.compile(
    r"BFS_SST_RC_PRESSURE_REJECT_V70 iteration=23 retry=8 "
    r"cycle=([1-3]) fraction=(\S+) reason=(\S.*) committed=0 qualified=0"
)
_FRACTIONS = tuple(f"{2.0**-halve:.12e}" for halve in range(8))


def _plain(token: str, field: str, *, nonnegative: bool = False) -> float:
    if _PLAIN.fullmatch(token) is None or (nonnegative and token.startswith("-")):
        raise ValueError(f"invalid numeric evidence: {field}")
    value = float(token)
    if not math.isfinite(value):
        raise ValueError(f"invalid numeric evidence: {field}")
    return value


def _committed(line: str) -> dict:
    raw = _v69._fields(line, _COMMITTED, _COMMITTED_FIELDS)
    if raw["physical_converged"] != "0" or raw["qualified"] != "0":
        raise ValueError("committed row claims convergence/qualification")
    row = {
        "iteration": _v69._count(raw["iteration"], "iteration", minimum=1),
        "merit_token": raw["merit"],
        "ratio_token": raw["ratio"],
        "baseline": _v69._flag(raw["baseline"], "baseline"),
    }
    _v69._scientific(raw["merit"], "merit", nonnegative=True)
    _v69._scientific(raw["ratio"], "ratio", nonnegative=True)
    if row["baseline"] != (row["iteration"] == 1):
        raise ValueError("committed baseline flag contradicts the iteration")
    return row


def _incompressible(line: str) -> dict:
    raw = _v69._fields(line, _INCOMPRESSIBLE, _INCOMPRESSIBLE_FIELDS)
    iteration = _v69._count(raw["iter"], "iter", minimum=1)
    if iteration > 23:
        raise ValueError("incompressible trace outside the V65 campaign")
    for name in _INCOMPRESSIBLE_FIELDS[1:7] + _INCOMPRESSIBLE_FIELDS[9:12]:
        _plain(raw[name], name, nonnegative=True)
    for name in _INCOMPRESSIBLE_FIELDS[7:9]:
        parts = raw[name].removeprefix("(").removesuffix(")").split(",")
        if (
            not raw[name].startswith("(")
            or not raw[name].endswith(")")
            or len(parts) != 3
        ):
            raise ValueError(f"malformed {_INCOMPRESSIBLE} evidence")
        for part in parts:
            _plain(part, name, nonnegative=True)
    _plain(raw["alpha_u"], "alpha_u")
    _plain(raw["alpha_p"], "alpha_p")
    _v69._count(raw["pressure_linear_iterations"], "pressure_linear_iterations")
    _plain(
        raw["pressure_relative_residual"],
        "pressure_relative_residual",
        nonnegative=True,
    )
    _v69._count(raw["momentum_linear_iterations"], "momentum_linear_iterations")
    _plain(
        raw["flux_velocity_mismatch_linf"],
        "flux_velocity_mismatch_linf",
        nonnegative=True,
    )
    _v69._count(raw["worst_momentum_cell"], "worst_momentum_cell")
    patch = raw["worst_momentum_patch"]
    _v69._count(patch.removeprefix("-"), "worst_momentum_patch")
    if patch.startswith("-") and patch != "-1":
        raise ValueError("invalid integer evidence: worst_momentum_patch")
    _plain(raw["high_order_fraction"], "high_order_fraction", nonnegative=True)
    _v69._flag(raw["full_order_eligible"], "full_order_eligible")
    return {"iteration": iteration}


def _pressure_probe(line: str) -> dict:
    raw = _v69._fields(line, _PRESSURE_PROBE, _PRESSURE_PROBE_FIELDS)
    if raw["committed"] != "0" or raw["qualified"] != "0":
        raise ValueError("V70 pressure probe was published or qualified")
    row = {
        "iteration": _v69._count(raw["iteration"], "iteration", minimum=1),
        "retry": _v69._count(raw["retry"], "retry"),
        "cycle": _v69._count(raw["cycle"], "cycle", 3, minimum=1),
        "fraction_token": raw["fraction"],
        "frozen_mass_before_token": raw["frozen_mass_before"],
        "frozen_mass_after_token": raw["frozen_mass_after"],
        "pressure_delta_token": raw["pressure_delta"],
        "frozen_full": _v69._flag(raw["frozen_full"], "frozen_full"),
    }
    for name in (
        "fraction",
        "frozen_mass_before",
        "frozen_mass_after",
        "pressure_delta",
    ):
        _v69._scientific(raw[name], name, nonnegative=True)
    if row["iteration"] != 23 or row["retry"] != 8:
        raise ValueError("off-scope V70 pressure probe")
    if raw["fraction"] not in _FRACTIONS:
        raise ValueError("V70 fraction is not a producer continuation step")
    if row["frozen_full"] != (raw["fraction"] == _FRACTIONS[0]):
        raise ValueError("V70 frozen_full contradicts its fraction")
    return row


def _cycle(line: str) -> dict:
    raw = _v69._fields(line, _CYCLE, _CYCLE_FIELDS)
    if (
        raw["private_trial"] != "1"
        or raw["committed"] != "0"
        or raw["qualified"] != "0"
    ):
        raise ValueError("private V70 trial was published or falsely qualified")
    row: dict = {
        "iteration": _v69._count(raw["iteration"], "iteration", minimum=1),
        "retry": _v69._count(raw["retry"], "retry"),
        "beta_token": raw["beta"],
        "cycle": _v69._count(raw["cycle"], "cycle", 3, minimum=1),
        "fraction_token": raw["fraction"],
        "mass_before_token": raw["mass_before"],
        "mass_frozen_after_token": raw["mass_frozen_after"],
        "mass_true_after_sst_token": raw["mass_true_after_sst"],
        "pressure_delta_token": raw["pressure_delta"],
        "worst_block": _v69._count(raw["worst_block"], "worst_block", 5),
        "joint_ok": _v69._flag(raw["joint_ok"], "joint_ok"),
        "monotone_ok": _v69._flag(raw["monotone_ok"], "monotone_ok"),
        "candidate_eligible": _v69._flag(
            raw["candidate_eligible"], "candidate_eligible"
        ),
        "public": {
            key: raw[key]
            for key in (
                "cycle",
                "fraction",
                "mass_before",
                "mass_frozen_after",
                "mass_true_after_sst",
                "pressure_delta",
                "face_delta",
                "merit_ratio",
                "worst_growth",
                "candidate_eligible",
            )
        },
    }
    _v69._scientific(raw["beta"], "beta", nonnegative=True)
    for name in (
        "fraction",
        "mass_before",
        "mass_frozen_after",
        "mass_true_after_sst",
        "pressure_delta",
        "face_delta",
        "merit_ratio",
        "worst_growth",
    ):
        row[name] = _v69._scientific(raw[name], name, nonnegative=True)
    row["mass_boundary_net"] = _v69._scientific(
        raw["mass_boundary_net"], "mass_boundary_net"
    )
    if row["iteration"] != 23 or row["retry"] != 8:
        raise ValueError("V70 tested a different outer state")
    if raw["fraction"] not in _FRACTIONS:
        raise ValueError("V70 fraction is not a producer continuation step")
    # Producer mass contract (bfs_project_pressure_v70 throws otherwise,
    # so such an attempt is a rejection row, never a cycle row): a full
    # projection closes the frozen divergence to 1e-10, a partial one
    # strictly reduces it.
    if raw["fraction"] == _FRACTIONS[0]:
        if row["mass_frozen_after"] > 1e-10:
            raise ValueError("V70 full projection did not conserve frozen mass")
    elif not row["mass_frozen_after"] < row["mass_before"]:
        raise ValueError("V70 partial projection did not reduce frozen divergence")
    # Signed boundary flux is the sum of the 152 cell divergences.
    if (
        abs(row["mass_boundary_net"])
        > 152 * row["mass_true_after_sst"] * (1 + 1e-9) + 1e-300
    ):
        raise ValueError("V70 boundary flux contradicts its cell divergence")
    _v69._gate(row["worst_growth"], 1.20, row["joint_ok"], "joint_ok")
    _v69._gate(row["merit_ratio"], 0.995, row["monotone_ok"], "monotone_ok")
    eligible = (
        row["joint_ok"] and row["monotone_ok"] and row["mass_true_after_sst"] <= 1e-10
    )
    if row["candidate_eligible"] != eligible:
        raise ValueError("V70 candidate_eligible contradicts gate/mass evidence")
    return row


def _events(lines: list[str]) -> list[tuple[str, dict, str]]:
    events: list[tuple[str, dict, str]] = []
    for line in lines:
        if "CFDX production solver error:" in line:
            if (
                not line.startswith(_v69._TERMINAL_PREFIX)
                or not line[len(_v69._TERMINAL_PREFIX) :].strip()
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
        if len(events) > _v69._MAX_ROWS:
            raise ValueError("too many evidence records")
        if marker == _NONLINEAR:
            events.append(("nonlinear", _v69._nonlinear(line), line))
        elif marker == _PROBE68:
            events.append(("probe68", _v69._probe(line), line))
        elif marker == _PICARD:
            if " closed=0 " in line:
                events.append(("picard_rejected", _v69._rejected(line), line))
            else:
                events.append(("picard", _v69._cycle(line), line))
        elif marker == _TRIAL:
            events.append(("trial", _v69._trial(line), line))
        elif marker == _COMMITTED:
            events.append(("committed", _committed(line), line))
        elif marker == _INCOMPRESSIBLE:
            events.append(("incompressible", _incompressible(line), line))
        elif marker == _PRESSURE_PROBE:
            events.append(("pressure_probe", _pressure_probe(line), line))
        elif marker == _PRESSURE_REJECT:
            match = _PRESSURE_REJECTED.fullmatch(line)
            if match is None or match.group(2) not in _FRACTIONS:
                raise ValueError(f"malformed {_PRESSURE_REJECT} evidence")
            events.append(
                (
                    "pressure_reject",
                    {"cycle": int(match.group(1)), "fraction_token": match.group(2)},
                    line,
                )
            )
        elif marker == _TRANSACTION:
            raw = _v69._fields(line, _TRANSACTION, _TRANSACTION_FIELDS)
            if (
                raw["iteration"] != "23"
                or raw["retry"] != "8"
                or raw["U_p_phi_k_omega_nut_unchanged"] != "1"
                or raw["full_outer_rollback_available"] != "1"
                or raw["committed"] != "0"
                or raw["qualified"] != "0"
            ):
                raise ValueError("V70 carrier/SST snapshot changed")
            events.append(("transaction", {}, line))
        elif _CERTIFIED.fullmatch(line):
            events.append(("certified", {}, line))
        elif _CLOSED.fullmatch(line):
            events.append(("closed", {}, line))
        else:
            events.append(("cycle", _cycle(line), line))
    return events


def _validate_v70(rows: list[tuple[str, dict, str]], beta_token: str) -> dict:
    """Producer state machine over the retry-8 V70 window (no transaction)."""
    position = 0
    cycles: list[dict] = []
    rejections = 0
    previous_true_token = None
    terminated = False
    for cycle_number in (1, 2, 3):
        if position < len(rows) and rows[position][0] == "closed":
            position += 1
            rejections += 1
            terminated = True
            break
        selected = None
        for halve, fraction in enumerate(_FRACTIONS):
            if position >= len(rows):
                raise ValueError("V70 projection evidence is unterminated")
            kind, row, _line = rows[position]
            if kind == "pressure_reject":
                if row["cycle"] != cycle_number or row["fraction_token"] != fraction:
                    raise ValueError("V70 rejection outside its producer attempt")
                position += 1
                rejections += 1
                continue
            if kind != "pressure_probe":
                raise ValueError("V70 cycle without its pressure probe row")
            if row["cycle"] != cycle_number or row["fraction_token"] != fraction:
                raise ValueError("V70 pressure probe outside its producer attempt")
            if position + 1 >= len(rows) or rows[position + 1][0] != "cycle":
                raise ValueError("V70 pressure probe without its cycle row")
            probe, cycle = row, rows[position + 1][1]
            position += 2
            if (
                cycle["cycle"] != cycle_number
                or cycle["fraction_token"] != fraction
                or cycle["beta_token"] != beta_token
                or cycle["mass_before_token"] != probe["frozen_mass_before_token"]
                or cycle["mass_frozen_after_token"] != probe["frozen_mass_after_token"]
                or cycle["pressure_delta_token"] != probe["pressure_delta_token"]
            ):
                raise ValueError("V70 cycle contradicts its probe/beta evidence")
            if (
                previous_true_token is not None
                and cycle["mass_before_token"] != previous_true_token
            ):
                raise ValueError("V70 cycle does not start where the previous ended")
            cycles.append(cycle)
            if cycle["mass_true_after_sst"] < cycle["mass_before"]:
                selected = cycle
                break
            if halve == len(_FRACTIONS) - 1:
                terminated = True  # exhausted cycle: producer stops here
        if terminated:
            break
        if selected is None:
            terminated = True  # every attempt rejected: producer stops here
            break
        previous_true_token = selected["mass_true_after_sst_token"]
        if position < len(rows) and rows[position][0] == "certified":
            if not selected["candidate_eligible"]:
                raise ValueError("V70 certified a non-eligible private cycle")
            position += 1
            terminated = True
            break
        if selected["candidate_eligible"]:
            raise ValueError("V70 eligible cycle without its certified row")
        if cycle_number == 3:
            terminated = True
    if not terminated or position != len(rows):
        raise ValueError("V70 projection evidence is unterminated or duplicated")
    if not cycles and not rejections:
        raise ValueError("V70 pressure/flux projection evidence absent")
    return {"cycles": cycles, "rejections": rejections}


def check_v70_evidence(log: str, reference: str) -> dict:
    exp_lines = _v69._lines(log, "experimental log")
    base_lines = _v69._lines(reference, "baseline log")
    exp_events = _events(exp_lines)
    base_events = _events(base_lines)
    v70_kinds = {
        "cycle",
        "certified",
        "closed",
        "pressure_probe",
        "pressure_reject",
        "transaction",
    }
    if any(kind in v70_kinds for kind, _row, _line in base_events):
        raise ValueError("baseline must not carry V70 probes")
    historical = [line for kind, _row, line in exp_events if kind not in v70_kinds]
    ref_historical = [line for _kind, _row, line in base_events]
    if not ref_historical or historical != ref_historical:
        raise ValueError("V70 changed the production trajectory")
    for events, lines in ((exp_events, exp_lines), (base_events, base_lines)):
        terminals = [line for kind, _r, line in events if kind == "terminal"]
        nonempty = [line for line in lines if line]
        if len(terminals) != 1 or not nonempty or nonempty[-1] != terminals[0]:
            raise ValueError("V70 must not certify nonconverged physical campaign")

    trials: list[dict] = []
    committed: list[dict] = []
    incompressible_iterations: list[int] = []
    pending_probe = None
    pending_picard: list[dict] = []
    v70_window: list[tuple[str, dict, str]] | None = None
    v70_result = None
    iteration = 1
    retry = 0
    last_accepted = None
    for position, (kind, row, line) in enumerate(exp_events):
        if kind == "terminal":
            if position != len(exp_events) - 1:
                raise ValueError("records after the terminal failure")
            break
        if kind == "nonlinear":
            continue
        if kind == "incompressible":
            incompressible_iterations.append(row["iteration"])
            continue
        if kind == "probe68":
            if pending_probe is not None:
                raise ValueError("duplicated V68 flux swap probe")
            pending_probe = row
            continue
        if kind in ("picard", "picard_rejected"):
            if pending_probe is None:
                raise ValueError("V69 probe without its V68 flux swap row")
            if kind == "picard_rejected":
                raise ValueError("V69 private transport incomplete for V70 replay")
            if int(pending_probe["retry"]) != row["retry"]:
                raise ValueError("V69 probe outside its bounded retry")
            if row["cycle"] != len(pending_picard) + 1:
                raise ValueError("V69 cycles out of producer order")
            if row["beta_token"] != pending_probe["beta_token"]:
                raise ValueError("V69 probe did not share V68 carrier trial")
            if pending_picard:
                previous = pending_picard[-1]["_chain"]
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
            pending_picard.append(row)
            continue
        if kind in v70_kinds:
            if v70_window is None:
                if (
                    iteration != 23
                    or retry != 8
                    or pending_probe is None
                    or int(pending_probe["retry"]) != 8
                    or len(pending_picard) != 2
                ):
                    raise ValueError("V70 probe outside its bounded retry")
                v70_window = []
            v70_window.append((kind, row, line))
            continue
        if kind == "committed":
            if (
                last_accepted is None
                or row["iteration"] != last_accepted["iteration"]
                or committed
                and committed[-1]["iteration"] >= row["iteration"]
            ):
                raise ValueError("committed row outside its accepted trial")
            raw = _v69._fields(last_accepted["_line"], _TRIAL, _v69._TRIAL_FIELDS)
            if (
                row["merit_token"] != raw["trial_merit"]
                or row["ratio_token"] != raw["ratio"]
            ):
                raise ValueError("committed row contradicts its trial evidence")
            committed.append(row)
            last_accepted = None
            continue
        # V65 trial row.
        trial = {**row, "_line": line}
        if trial["iteration"] != iteration or trial["retry"] != retry:
            raise ValueError("trial sequence contradicts the producer")
        if last_accepted is not None:
            raise ValueError("accepted trial without its committed row")
        if iteration == 23 and retry in _v69.RETRIES:
            if pending_probe is None or int(pending_probe["retry"]) != retry:
                raise ValueError("missing V68 flux swap probe")
            if pending_probe["beta_token"] != trial["beta_token"]:
                raise ValueError("V68 probe did not share V65 carrier trial")
            if len(pending_picard) != 2:
                raise ValueError("incomplete historical V69 replay")
            if retry == 8:
                if not v70_window or v70_window[-1][0] != "transaction":
                    raise ValueError("V70 rollback/nonmutation proof absent")
                if sum(k == "transaction" for k, _r, _l in v70_window) != 1:
                    raise ValueError("duplicated V70 transaction proof")
                v70_result = _validate_v70(v70_window[:-1], trial["beta_token"])
            elif v70_window:
                raise ValueError("V70 probe outside its bounded retry")
        elif pending_probe is not None or pending_picard or v70_window:
            raise ValueError("V68/V69/V70 probe outside its bounded retry")
        pending_probe = None
        pending_picard = []
        v70_window = None
        trials.append(trial)
        if trial["accepted"]:
            last_accepted = trial
            iteration += 1
            retry = 0
        else:
            retry += 1
    accepted = sum(trial["accepted"] for trial in trials)
    if (
        len(trials) != 149
        or accepted != 22
        or not trials
        or trials[-1]["iteration"] != 23
        or trials[-1]["accepted"]
        or [row["iteration"] for row in committed] != list(range(1, 23))
        or v70_result is None
    ):
        raise ValueError("incomplete historical BFS152/V69 replay")
    if not incompressible_iterations or incompressible_iterations != sorted(
        incompressible_iterations
    ):
        raise ValueError("incompressible trace contradicts the producer")
    counts = {
        _TRIAL: len(trials),
        _COMMITTED: len(committed),
        _PICARD: 6,
        _INCOMPRESSIBLE: len(incompressible_iterations),
    }
    return {
        "status": "forensic_only_not_qualified",
        "historical_counts": counts,
        "v70_projection_cycles": len(v70_result["cycles"]),
        "v70_rejection_rows": v70_result["rejections"],
        "v70_projection_rows": [row["public"] for row in v70_result["cycles"]],
        "outer_transaction_changed": False,
        "real_v70_commit": False,
        "physical_bfs_converged": False,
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
    if info.st_size > _v69._MAX_LOG_BYTES:
        os.close(fd)
        raise ValueError(f"log exceeds the size cap: {path}")
    with os.fdopen(fd, "rb") as stream:
        payload = stream.read(_v69._MAX_LOG_BYTES + 1)
    if len(payload) > _v69._MAX_LOG_BYTES:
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
            raise ValueError("output must not overwrite the V70 evidence")
        if (
            output.exists()
            and protected.exists()
            and os.path.samefile(protected, output)
        ):
            raise ValueError("output must not overwrite the V70 evidence")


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
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    parser.add_argument("--log", type=Path, required=True)
    parser.add_argument("--baseline", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args(argv)
    try:
        _check_output((args.log, args.baseline), args.output)
        result = check_v70_evidence(_read_log(args.log), _read_log(args.baseline))
        serialized = (
            json.dumps(result, indent=2, ensure_ascii=False, allow_nan=False) + "\n"
        )
        _write_atomic(args.output, serialized)
    except (OSError, ValueError, TypeError) as error:
        print(f"V70_AUDIT_FAIL: {error}", file=sys.stderr)
        return 3
    print(json.dumps(result, ensure_ascii=False, allow_nan=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
