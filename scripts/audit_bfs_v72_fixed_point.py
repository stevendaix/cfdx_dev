"""Fail-closed V72 BFS152 joint fixed-point private-cycle audit.

This tool checks evidence, not CFD convergence: the V72 cycles are
private, have no commit path, and can never certify a production
state, however closed their reassembled mass looks.

Producer contract (``steady_incompressible_solver.h``,
``bfs_joint_fixed_point_v72.h``): V72 requires V51/V65/V68/V69/V71
with V70, V73, V74 and V75 disabled (V72 replaces the V71 rows
entirely). At iteration 23, retry 8, after the two V69 cycle rows and
before that retry's V65 trial row, it runs at most eight private
cycles. Each cycle tries, in order, the five ``(gamma,
pressure_fraction)`` choices ``(1/32,1/4)``, ``(1/32,1/2)``,
``(0,1/2)``, ``(0,1/4)`` and ``(1/32,1)`` from the same private state
and emits one ``BFS_JOINT_FIXED_POINT_V72`` row per choice
(``scientific<<setprecision(12)``, fixed field order; an unevaluated
attempt carries zero metrics and the exception text as
``rejected_reason``). A cycle retains the first admissible attempt --
unchanged V65 guards and strictly decreasing reassembled mass -- with
minimal mass, or stalls and ends the loop. The attempt rows are
followed by one ``BFS_JOINT_CERTIFICATE_V72`` row per accepted cycle,
one ``BFS_JOINT_SUMMARY_V72`` row, and exactly one transaction row
proving the live U/p/phi/k/omega/nu_t state unchanged. The baseline
is the V69 log: identical V65/V68/V69/committed/incompressible/
nonlinear/terminal evidence and no V72 or transaction row. Anything
else -- duplicated/extra/reordered fields, coerced numbers,
inadmissible choices, incoherent counters, mass chain, selection or
status, junk historical lines identical in both logs, a qualification
claim, symlinked or aliased evidence -- fails closed instead of being
reinterpreted. The historical V65/V68/V69 row contracts are the
hardened V69/V70 auditors', reused here so the replays cannot drift
apart.
"""

from __future__ import annotations

import argparse
import json
import os
import re
import stat
import sys
import tempfile
from pathlib import Path

try:
    from scripts import audit_bfs_v69_sst_rc_picard as _v69
    from scripts import audit_bfs_v70_conservative as _v70
except ImportError:  # direct ``python scripts/audit_bfs_v72_fixed_point.py``
    import audit_bfs_v69_sst_rc_picard as _v69  # type: ignore[no-redef]
    import audit_bfs_v70_conservative as _v70  # type: ignore[no-redef]

HISTORY = (
    "GLOBAL_SAME_OPERATOR_TRIAL_V65",
    "GLOBAL_SAME_OPERATOR_COMMITTED_V65",
    "BFS_SST_RC_PICARD_V69",
    "INCOMPRESSIBLE_ITER",
)
ATTEMPT = "BFS_JOINT_FIXED_POINT_V72"
CERT = "BFS_JOINT_CERTIFICATE_V72"
SUMMARY = "BFS_JOINT_SUMMARY_V72"

_TRIAL = HISTORY[0]
_COMMITTED = HISTORY[1]
_PICARD69 = HISTORY[2]
_INCOMPRESSIBLE = HISTORY[3]
_PROBE68 = "BFS_SST_FLUX_SWAP_V68"
_NONLINEAR = "CFDX nonlinear iteration"
_TRANSACTION = "BFS_SST_RC_TRANSACTION_V70"
_V72_KINDS = frozenset({"attempt72", "cert72", "summary72", "transaction"})
_MARKERS = (
    _TRIAL,
    _COMMITTED,
    _PICARD69,
    _PROBE68,
    _INCOMPRESSIBLE,
    _NONLINEAR,
    ATTEMPT,
    CERT,
    SUMMARY,
    _TRANSACTION,
)
_MARKER_TOKEN = {
    marker: re.compile(rf"(?<![A-Za-z0-9_]){re.escape(marker)}") for marker in _MARKERS
}
# V70 must stay disabled for the V72 comparison, V72 replaces the V71
# rows, and V73/V74/V75 are separate experiments on top of V72, so
# none of their rows may appear in either log.
_FORBIDDEN = (
    "BFS_SST_RC_CONSERVATIVE_V70",
    "BFS_SST_RC_PRESSURE_PROBE_V70",
    "BFS_SST_RC_PRESSURE_REJECT_V70",
    "BFS_JOINT_PICARD_V71",
    "BFS_JOINT_FACE3_V71",
    "BFS_POST_SST_SOURCE_V73",
    "BFS_POST_SST_DIRECTION_V73",
    "BFS_POST_SST_SUMMARY_V73",
    "BFS_FIXED_DIRECTION_V74",
    "BFS_FIXED_DIRECTION_SUMMARY_V74",
    "BFS_WALL_REGIME_V74",
    "BFS_WALL_FACE_V74",
    "BFS_SST_BUDGET_V75",
    "BFS_SST_BUDGET_SUMMARY_V75",
)

_CHOICES = (
    (1.0 / 32.0, 0.25),
    (1.0 / 32.0, 0.5),
    (0.0, 0.5),
    (0.0, 0.25),
    (1.0 / 32.0, 1.0),
)
_CHOICE_TOKENS = tuple(
    (f"{gamma:.12e}", f"{fraction:.12e}") for gamma, fraction in _CHOICES
)
_MAX_CYCLES = 8
_MASS_TOLERANCE = 1e-10
_ZERO = f"{0.0:.12e}"
_REASON_GUARDS = "V65_original_guards"
_REASON_MASS = "physical_mass_not_decreasing"
_STATUSES = frozenset(
    {
        "stalled_no_trial_satisfies_both_original_guards_and_physical_mass",
        "cycle_budget_exhausted_without_full_certificate",
        "physical_blocks_closed_but_native_linear_certificates_missing",
    }
)

_ATTEMPT = re.compile(
    r"BFS_JOINT_FIXED_POINT_V72 iteration=(\S+) retry=(\S+) cycle=(\S+) "
    r"gamma=(\S+) pressure_fraction=(\S+) mass_before=(\S+) "
    r"mass_after=(\S+) omega_after=(\S+) merit_ratio=(\S+) "
    r"worst_growth=(\S+) rAU_change=(\S+) nut_change=(\S+) "
    r"phi_change=(\S+) evaluated=(\S+) v65_guards=(\S+) "
    r"mass_improved=(\S+) selected=(\S+) rejected_reason=(\S.*) "
    r"private_trial=1 committed=0 qualified=0"
)
_ATTEMPT_NAMES = (
    "iteration",
    "retry",
    "cycle",
    "gamma",
    "pressure_fraction",
    "mass_before",
    "mass_after",
    "omega_after",
    "merit_ratio",
    "worst_growth",
    "rAU_change",
    "nut_change",
    "phi_change",
    "evaluated",
    "v65_guards",
    "mass_improved",
    "selected",
    "rejected_reason",
)
_CERT_FIELDS = (
    "iteration",
    "cycle",
    "mass",
    "boundary_net",
    "face_identity",
    "continuity_face_gap",
    "rc_fixed_point",
    "momentum_scaled",
    "k_scaled",
    "omega_scaled",
    "replay",
    "mass_closed",
    "six_blocks_closed",
    "linear_momentum_reissued",
    "linear_sst_reissued",
    "commit_authorized",
    "private_trial",
    "committed",
    "qualified",
)
_SUMMARY_FIELDS = (
    "iteration",
    "attempted_cycles",
    "accepted_private_cycles",
    "initial_mass",
    "final_mass",
    "mass_closed",
    "all_physical_blocks_closed",
    "status",
    "commit_authorized",
    "committed",
    "qualified",
)


def _gate_state(value: float, threshold: float) -> bool | None:
    """``value <= threshold`` on the unprinted double, or None.

    The 12-decimal printing rounds by at most half a mantissa ulp
    (relative 5e-13), so a printed value within 1e-12 relative of the
    threshold may carry either flag; anything further is decisive.
    """
    if value <= threshold * (1 - 1e-12):
        return True
    if value > threshold * (1 + 1e-12):
        return False
    return None


def _attempt(line: str) -> dict:
    match = _ATTEMPT.fullmatch(line)
    if match is None:
        raise ValueError(f"malformed {ATTEMPT} evidence")
    raw = dict(zip(_ATTEMPT_NAMES, match.groups(), strict=True))
    if raw["iteration"] != "23" or raw["retry"] != "8":
        raise ValueError("V72 probe outside its bounded pilot retry")
    if (raw["gamma"], raw["pressure_fraction"]) not in _CHOICE_TOKENS:
        raise ValueError("V72 evaluated an unapproved gamma/fraction")
    reason = raw["rejected_reason"]
    if reason != reason.strip() or any(
        marker in reason for marker in (*_MARKERS, *_FORBIDDEN)
    ):
        raise ValueError(f"malformed {ATTEMPT} evidence")
    row: dict = {
        "cycle": _v69._count(raw["cycle"], "cycle", _MAX_CYCLES, minimum=1),
        "choice": (raw["gamma"], raw["pressure_fraction"]),
        "mass_before_token": raw["mass_before"],
        "mass_after_token": raw["mass_after"],
        "reason": reason,
    }
    for name in (
        "mass_before",
        "mass_after",
        "omega_after",
        "merit_ratio",
        "worst_growth",
        "rAU_change",
        "nut_change",
        "phi_change",
    ):
        row[name] = _v69._scientific(raw[name], name, nonnegative=True)
    for name in ("evaluated", "v65_guards", "mass_improved", "selected"):
        row[name] = _v69._flag(raw[name], name)
    if not row["evaluated"]:
        # The producer caught an exception: every metric stays at its
        # zero default and the reason is the exception text, never one
        # of the evaluated rejection tokens.
        if (
            row["v65_guards"]
            or row["mass_improved"]
            or row["selected"]
            or reason in ("none", _REASON_GUARDS, _REASON_MASS)
            or any(
                raw[name] != _ZERO
                for name in (
                    "mass_after",
                    "omega_after",
                    "merit_ratio",
                    "worst_growth",
                    "rAU_change",
                    "nut_change",
                    "phi_change",
                )
            )
        ):
            raise ValueError("unevaluated V72 attempt carries evidence")
        return row
    # Unchanged V65 guards: joint growth and monotone merit gates.
    joint = _gate_state(row["worst_growth"], 1.20)
    monotone = _gate_state(row["merit_ratio"], 0.995)
    if row["v65_guards"] and (joint is False or monotone is False):
        raise ValueError("v65_guards contradicts its printed merit/growth")
    if not row["v65_guards"] and joint is not False and monotone is not False:
        raise ValueError("v65_guards contradicts its printed merit/growth")
    # Mass improvement: closed outright, or a strict relative decrease.
    before = row["mass_before"]
    after = row["mass_after"]
    if row["mass_improved"] and not (
        after <= _MASS_TOLERANCE * (1 + 1e-9)
        or after < before * (1 - 1e-12) * (1 + 1e-9)
    ):
        raise ValueError("mass_improved contradicts its printed masses")
    if not row["mass_improved"] and (
        after <= _MASS_TOLERANCE * (1 - 1e-9)
        or after < before * (1 - 1e-12) * (1 - 1e-9)
    ):
        raise ValueError("mass_improved contradicts its printed masses")
    expected_reason = (
        _REASON_GUARDS
        if not row["v65_guards"]
        else _REASON_MASS
        if not row["mass_improved"]
        else "none"
    )
    if reason != expected_reason:
        raise ValueError("rejected_reason contradicts the V72 decision")
    if row["selected"] and not (row["v65_guards"] and row["mass_improved"]):
        raise ValueError("selected cycle violates acceptance contract")
    return row


def _certificate(line: str) -> dict:
    raw = _v69._fields(line, CERT, _CERT_FIELDS)
    if (
        raw["private_trial"] != "1"
        or raw["committed"] != "0"
        or raw["qualified"] != "0"
    ):
        raise ValueError("V72 certificate illegally published or qualified")
    if raw["iteration"] != "23" or raw["replay"] != "1":
        raise ValueError("V72 certificate outside its pilot or unreplayed")
    if (
        raw["linear_momentum_reissued"] != "0"
        or raw["linear_sst_reissued"] != "0"
        or raw["commit_authorized"] != "0"
    ):
        raise ValueError("unsubstantiated production linear certificate")
    row: dict = {
        "cycle": _v69._count(raw["cycle"], "cycle", _MAX_CYCLES, minimum=1),
        "mass_token": raw["mass"],
        "mass_closed": _v69._flag(raw["mass_closed"], "mass_closed"),
        "six_blocks_closed": _v69._flag(raw["six_blocks_closed"], "six_blocks_closed"),
    }
    for name in (
        "mass",
        "face_identity",
        "continuity_face_gap",
        "rc_fixed_point",
        "momentum_scaled",
        "k_scaled",
        "omega_scaled",
    ):
        row[name] = _v69._scientific(raw[name], name, nonnegative=True)
    row["boundary_net"] = _v69._scientific(raw["boundary_net"], "boundary_net")
    # Recertification throws unless the face identities close, so a
    # printed certificate always carries them within tolerance; the
    # Rhie-Chow gap only folds into mass_closed.
    for name in ("face_identity", "continuity_face_gap"):
        if row[name] > _MASS_TOLERANCE * (1 + 1e-12):
            raise ValueError("nonconservative face identity in certificate")
    states = [
        _gate_state(row[name], _MASS_TOLERANCE)
        for name in ("mass", "face_identity", "continuity_face_gap", "rc_fixed_point")
    ]
    if row["mass_closed"] and any(state is False for state in states):
        raise ValueError("false mass closure certificate")
    if not row["mass_closed"] and all(state is not False for state in states):
        raise ValueError("false mass closure certificate")
    # The signed boundary net is the sum of at most 152 cell
    # divergences, each bounded by the printed linf mass.
    if abs(row["boundary_net"]) > 152 * row["mass"] * (1 + 1e-9):
        raise ValueError("boundary net above its cell-divergence bound")
    return row


def _summary(line: str) -> dict:
    raw = _v69._fields(line, SUMMARY, _SUMMARY_FIELDS)
    if (
        raw["commit_authorized"] != "0"
        or raw["committed"] != "0"
        or raw["qualified"] != "0"
    ):
        raise ValueError("private V72 result unlawfully committed")
    if raw["iteration"] != "23" or raw["status"] not in _STATUSES:
        raise ValueError("V72 summary outside its pilot or status set")
    row: dict = {
        "attempted_cycles": _v69._count(
            raw["attempted_cycles"],
            "attempted_cycles",
            _MAX_CYCLES,
            minimum=1,
        ),
        "accepted_private_cycles": _v69._count(
            raw["accepted_private_cycles"],
            "accepted_private_cycles",
            _MAX_CYCLES,
        ),
        "initial_mass_token": raw["initial_mass"],
        "final_mass_token": raw["final_mass"],
        "mass_closed": _v69._flag(raw["mass_closed"], "mass_closed"),
        "all_physical_blocks_closed": _v69._flag(
            raw["all_physical_blocks_closed"], "all_physical_blocks_closed"
        ),
        "status": raw["status"],
    }
    for name in ("initial_mass", "final_mass"):
        row[name] = _v69._scientific(raw[name], name, nonnegative=True)
    if row["accepted_private_cycles"] > row["attempted_cycles"]:
        raise ValueError("invalid fixed-point budget")
    return row


def _events(lines: list[str]) -> list[tuple[str, dict, str]]:
    events: list[tuple[str, dict, str]] = []
    for line in lines:
        if any(marker in line for marker in _FORBIDDEN):
            raise ValueError("V70/V71/V73/V74/V75 evidence in V72 comparison")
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
        elif marker == _PICARD69:
            if " closed=0 " in line:
                events.append(("picard_rejected", _v69._rejected(line), line))
            else:
                events.append(("picard", _v69._cycle(line), line))
        elif marker == _TRIAL:
            events.append(("trial", _v69._trial(line), line))
        elif marker == _COMMITTED:
            events.append(("committed", _v70._committed(line), line))
        elif marker == _INCOMPRESSIBLE:
            events.append(("incompressible", _v70._incompressible(line), line))
        elif marker == ATTEMPT:
            events.append(("attempt72", _attempt(line), line))
        elif marker == CERT:
            events.append(("cert72", _certificate(line), line))
        elif marker == SUMMARY:
            events.append(("summary72", _summary(line), line))
        else:  # transaction
            raw = _v69._fields(line, _TRANSACTION, _v70._TRANSACTION_FIELDS)
            if (
                raw["iteration"] != "23"
                or raw["retry"] != "8"
                or raw["U_p_phi_k_omega_nut_unchanged"] != "1"
                or raw["full_outer_rollback_available"] != "1"
                or raw["committed"] != "0"
                or raw["qualified"] != "0"
            ):
                raise ValueError("V72 carrier/SST snapshot changed")
            events.append(("transaction", {}, line))
    return events


def _validate_window(rows: list[tuple[str, dict, str]]) -> dict:
    """Producer state machine over the bounded V72 cycles."""
    kinds = [kind for kind, _row, _line in rows]
    if kinds.count("summary72") != 1 or kinds[-1] != "summary72":
        raise ValueError("V72 evidence is duplicated or unterminated")
    summary = rows[-1][1]
    attempted = summary["attempted_cycles"]
    accepted = summary["accepted_private_cycles"]
    attempts = [row for kind, row, _l in rows if kind == "attempt72"]
    certificates = [row for kind, row, _l in rows if kind == "cert72"]
    if kinds != (
        ["attempt72"] * len(attempts) + ["cert72"] * len(certificates) + ["summary72"]
    ):
        raise ValueError("V72 evidence is duplicated or out of order")
    if len(attempts) != attempted * len(_CHOICES):
        raise ValueError("attempted_cycles contradicts the attempt rows")
    if len(certificates) != accepted:
        raise ValueError("accepted cycles and certificates mismatch")
    selected_rows: list[dict] = []
    expected_before = summary["initial_mass_token"]
    for cycle in range(1, attempted + 1):
        group = attempts[(cycle - 1) * len(_CHOICES) : cycle * len(_CHOICES)]
        if [row["cycle"] for row in group] != [cycle] * len(_CHOICES) or [
            row["choice"] for row in group
        ] != list(_CHOICE_TOKENS):
            raise ValueError("V72 attempt outside its producer cycle/choice")
        if any(row["mass_before_token"] != expected_before for row in group):
            raise ValueError("V72 cycle does not start where previous ended")
        admissible = [
            row
            for row in group
            if row["evaluated"] and row["v65_guards"] and row["mass_improved"]
        ]
        chosen = [row for row in group if row["selected"]]
        if bool(admissible) != bool(chosen) or len(chosen) > 1:
            raise ValueError("V72 selection contradicts the admissible set")
        if cycle < attempted and not chosen:
            raise ValueError("V72 loop continued after a stalled cycle")
        if chosen:
            best = chosen[0]
            if any(
                row is not best and row["mass_after"] < best["mass_after"] * (1 - 1e-9)
                for row in admissible
            ):
                raise ValueError("V72 did not retain the minimal-mass cycle")
            selected_rows.append(best)
            expected_before = best["mass_after_token"]
    if len(selected_rows) != accepted:
        raise ValueError("selected cycles and summary counters mismatch")
    for index, (cert, chosen) in enumerate(
        zip(certificates, selected_rows, strict=True), start=1
    ):
        if cert["cycle"] != index or (cert["mass_token"] != chosen["mass_after_token"]):
            raise ValueError("certificate from a different state")
    if summary["final_mass_token"] != expected_before:
        raise ValueError("summary does not match certified final state")
    last_cert = certificates[-1] if certificates else None
    if summary["mass_closed"] != bool(last_cert and last_cert["mass_closed"]):
        raise ValueError("false summary mass closure")
    if summary["all_physical_blocks_closed"] != bool(
        last_cert and last_cert["six_blocks_closed"]
    ):
        raise ValueError("summary blocks closure contradicts certificate")
    stalled = len(selected_rows) < attempted
    closed = bool(
        last_cert and last_cert["mass_closed"] and last_cert["six_blocks_closed"]
    )
    expected_status = (
        "stalled_no_trial_satisfies_both_original_guards_and_physical_mass"
        if stalled
        else "physical_blocks_closed_but_native_linear_certificates_missing"
        if closed
        else "cycle_budget_exhausted_without_full_certificate"
        if attempted == _MAX_CYCLES
        else None
    )
    if expected_status is None or summary["status"] != expected_status:
        raise ValueError("V72 status contradicts its termination state")
    return {
        "attempts": len(attempts),
        "evaluated": sum(row["evaluated"] for row in attempts),
        "accepted_private_cycles": accepted,
        "final_mass": summary["final_mass"],
        "mass_closed": summary["mass_closed"],
    }


def audit(baseline, candidate):
    """Audit a V72 candidate log against its V69 baseline log."""
    base_lines = _v69._lines(baseline, "baseline log")
    exp_lines = _v69._lines(candidate, "experimental log")
    base_events = _events(base_lines)
    exp_events = _events(exp_lines)
    if any(kind in _V72_KINDS for kind, _row, _line in base_events):
        raise ValueError("baseline must not carry V72 probes")
    historical = [line for kind, _r, line in exp_events if kind not in _V72_KINDS]
    ref_historical = [line for _kind, _r, line in base_events]
    if not ref_historical or historical != ref_historical:
        raise ValueError("V72 changed the production trajectory")
    for events, lines in ((exp_events, exp_lines), (base_events, base_lines)):
        terminals = [line for kind, _r, line in events if kind == "terminal"]
        nonempty = [line for line in lines if line]
        if len(terminals) != 1 or not nonempty or nonempty[-1] != terminals[0]:
            raise ValueError("V72 must not certify nonconverged campaign")

    trials: list[dict] = []
    committed: list[dict] = []
    incompressible_iterations: list[int] = []
    picard_cycles = 0
    pending_probe = None
    pending_picard: list[dict] = []
    window: list[tuple[str, dict, str]] | None = None
    window_result = None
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
            if window:
                raise ValueError("V69 probe inside the V72 window")
            if pending_probe is None:
                raise ValueError("V69 probe without its V68 flux swap row")
            if kind == "picard_rejected":
                raise ValueError("V69 private transport incomplete for V72")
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
                            "V69 cycle does not start where previous ended"
                        )
            pending_picard.append(row)
            picard_cycles += 1
            continue
        if kind in _V72_KINDS:
            if window is None:
                if (
                    iteration != 23
                    or retry != 8
                    or pending_probe is None
                    or int(pending_probe["retry"]) != 8
                    or len(pending_picard) != 2
                ):
                    raise ValueError("V72 probe outside its bounded retry")
                window = []
            window.append((kind, row, line))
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
                if not window or window[-1][0] != "transaction":
                    raise ValueError("V72 rollback/nonmutation proof absent")
                if sum(k == "transaction" for k, _r, _l in window) != 1:
                    raise ValueError("duplicated V72 transaction proof")
                window_result = _validate_window(window[:-1])
            elif window:
                raise ValueError("V72 probe outside its bounded retry")
        elif pending_probe is not None or pending_picard or window:
            raise ValueError("V68/V69/V72 probe outside its bounded retry")
        pending_probe = None
        pending_picard = []
        window = None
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
        or window_result is None
    ):
        raise ValueError("incomplete historical BFS152/V69 replay")
    if not incompressible_iterations or incompressible_iterations != sorted(
        incompressible_iterations
    ):
        raise ValueError("incompressible trace contradicts the producer")
    return {
        "status": "diagnostic_only_no_commit_certificate",
        "historical_identity": {
            _TRIAL: len(trials),
            _COMMITTED: len(committed),
            _PICARD69: picard_cycles,
            _INCOMPRESSIBLE: len(incompressible_iterations),
        },
        "attempts": window_result["attempts"],
        "evaluated": window_result["evaluated"],
        "accepted_private_cycles": window_result["accepted_private_cycles"],
        "final_physical_mass": window_result["final_mass"],
        "mass_closed": window_result["mass_closed"],
        "full_production_convergence_qualified": False,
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
            raise ValueError("output must not overwrite the V72 evidence")
        if (
            output.exists()
            and protected.exists()
            and os.path.samefile(protected, output)
        ):
            raise ValueError("output must not overwrite the V72 evidence")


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
    parser.add_argument("--baseline", type=Path, required=True)
    parser.add_argument("--log", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    arguments = sys.argv[1:] if argv is None else argv
    options = [token.split("=", 1)[0] for token in arguments if token.startswith("--")]
    if len(options) != len(set(options)):
        parser.error("duplicated option")
    args = parser.parse_args(arguments)
    try:
        _check_output((args.baseline, args.log), args.output)
        result = audit(_read_log(args.baseline), _read_log(args.log))
        serialized = (
            json.dumps(result, indent=2, sort_keys=True, allow_nan=False) + "\n"
        )
        _write_atomic(args.output, serialized)
    except (OSError, ValueError, TypeError) as error:
        print(f"V72_AUDIT_FAIL: {error}", file=sys.stderr)
        return 3
    print(json.dumps(result, sort_keys=True, allow_nan=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
