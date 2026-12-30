"""Fail-closed V71 BFS152 joint momentum/SST private-trial audit.

This tool checks evidence, not CFD convergence: the six V71
co-iterations are private, have no commit path, and can never certify
a production state, however good their V65 merit looks.

Producer contract (``steady_incompressible_solver.h``,
``bfs_joint_momentum_sst_v71.h``): V71 requires V51/V65/V68/V69 with
V70 disabled (V72, when enabled, replaces the V71 rows entirely). At
iteration 23, retry 8, after the two V69 cycle rows and before that
retry's V65 trial row, it tries exactly six combinations in order --
``gamma`` in {0, 1/32, 1/8} (outer) by ``pressure_fraction`` in
{1/2, 1/4} (inner). Each combination emits either one
``BFS_JOINT_PICARD_V71 ... rejected=1 reason=...`` row, or one
success row (``scientific<<setprecision(12)``, fixed field order)
followed by the face-3 budget rows for cells 0 then 12; a failure
while inspecting the face budgets after a success row emits the
rejected row after zero or one face row instead. Exactly one
``BFS_SST_RC_TRANSACTION_V70`` row then proves the live
U/p/phi/k/omega/nu_t state unchanged (the snapshot is also armed by
V71). The baseline is the V69 log: identical
V65/V68/V69/committed/incompressible/nonlinear/terminal evidence and
no V71 or transaction row. Anything else -- duplicated/extra/
reordered fields, coerced numbers, inadmissible gamma/fraction,
incoherent mass/gate/eligibility/face-budget values, junk historical
lines identical in both logs, a qualification claim, symlinked or
aliased evidence -- fails closed instead of being reinterpreted. The
historical V65/V68/V69 row contracts are the hardened V69/V70
auditors', reused here so the replays cannot drift apart.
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
except ImportError:  # direct ``python scripts/audit_bfs_v71_joint.py``
    import audit_bfs_v69_sst_rc_picard as _v69  # type: ignore[no-redef]
    import audit_bfs_v70_conservative as _v70  # type: ignore[no-redef]

HISTORICAL = (
    "GLOBAL_SAME_OPERATOR_TRIAL_V65",
    "GLOBAL_SAME_OPERATOR_COMMITTED_V65",
    "BFS_SST_RC_PICARD_V69",
    "INCOMPRESSIBLE_ITER",
)
PRIVATE = ("BFS_JOINT_PICARD_V71", "BFS_JOINT_FACE3_V71")

_TRIAL = HISTORICAL[0]
_COMMITTED = HISTORICAL[1]
_PICARD69 = HISTORICAL[2]
_INCOMPRESSIBLE = HISTORICAL[3]
_PROBE68 = "BFS_SST_FLUX_SWAP_V68"
_NONLINEAR = "CFDX nonlinear iteration"
_PICARD = PRIVATE[0]
_FACE = PRIVATE[1]
_TRANSACTION = "BFS_SST_RC_TRANSACTION_V70"
_V71_KINDS = frozenset({"picard71", "picard71_rejected", "face71", "transaction"})
_MARKERS = (
    _TRIAL,
    _COMMITTED,
    _PICARD69,
    _PROBE68,
    _INCOMPRESSIBLE,
    _NONLINEAR,
    _PICARD,
    _FACE,
    _TRANSACTION,
)
_MARKER_TOKEN = {
    marker: re.compile(rf"(?<![A-Za-z0-9_]){re.escape(marker)}") for marker in _MARKERS
}
# V70 must stay disabled for the V71 comparison and V72 replaces the
# V71 rows, so neither experiment's rows may appear in either log.
_FORBIDDEN = (
    "BFS_SST_RC_CONSERVATIVE_V70",
    "BFS_SST_RC_PRESSURE_PROBE_V70",
    "BFS_SST_RC_PRESSURE_REJECT_V70",
    "BFS_JOINT_FIXED_POINT_V72",
    "BFS_JOINT_CERTIFICATE_V72",
    "BFS_JOINT_SUMMARY_V72",
)

_GAMMAS = (0.0, 1.0 / 32.0, 1.0 / 8.0)
_FRACTIONS = (0.5, 0.25)
_COMBOS = tuple(
    (f"{gamma:.12e}", f"{fraction:.12e}")
    for gamma in _GAMMAS
    for fraction in _FRACTIONS
)

_PICARD_FIELDS = (
    "iteration",
    "retry",
    "gamma",
    "pressure_fraction",
    "delta_u_linf",
    "mass_before",
    "mass_after_predictor",
    "mass_after_frozen_pressure",
    "mass_after_sst",
    "omega_before",
    "omega_after",
    "merit_ratio",
    "worst_growth",
    "worst_block",
    "rAU_change_linf",
    "nut_change_linf",
    "joint_ok",
    "monotone_ok",
    "physical_mass_closed",
    "original_guards_ok",
    "physically_eligible",
    "private_trial",
    "committed",
    "qualified",
)
_FACE_FIELDS = (
    "iteration",
    "cell",
    "gamma",
    "pressure_fraction",
    "phi3_before",
    "phi3_after",
    "rAUx_before",
    "rAUx_after",
    "nut_before",
    "nut_after",
    "omega_raw_before",
    "omega_raw_after",
    "convection_delta",
    "diffusion_delta",
    "production_delta",
    "destruction_delta",
    "cross_delta",
    "private_trial",
    "committed",
    "qualified",
)
_REJECTED = re.compile(
    r"BFS_JOINT_PICARD_V71 iteration=23 retry=8 gamma=(\S+) "
    r"pressure_fraction=(\S+) rejected=1 reason=(\S.*) "
    r"private_trial=1 committed=0 qualified=0"
)
_PUBLIC_KEYS = (
    "gamma",
    "pressure_fraction",
    "merit_ratio",
    "worst_growth",
    "mass_after_sst",
    "omega_after",
    "physically_eligible",
)


def _picard(line: str) -> tuple[str, dict]:
    if " rejected=1 " in line:
        match = _REJECTED.fullmatch(line)
        if match is None:
            raise ValueError(f"malformed {_PICARD} evidence")
        gamma, fraction, reason = match.groups()
        if (gamma, fraction) not in _COMBOS:
            raise ValueError("V71 rejected an unapproved gamma/fraction")
        if reason != reason.strip() or any(
            marker in reason for marker in (*_MARKERS, *_FORBIDDEN)
        ):
            raise ValueError(f"malformed {_PICARD} evidence")
        return "picard71_rejected", {
            "gamma_token": gamma,
            "fraction_token": fraction,
        }
    raw = _v69._fields(line, _PICARD, _PICARD_FIELDS)
    if (
        raw["private_trial"] != "1"
        or raw["committed"] != "0"
        or raw["qualified"] != "0"
    ):
        raise ValueError("V71 private audit illegally published or qualified")
    if raw["iteration"] != "23" or raw["retry"] != "8":
        raise ValueError("V71 evaluated an unapproved BFS152 iteration")
    if (raw["gamma"], raw["pressure_fraction"]) not in _COMBOS:
        raise ValueError("V71 evaluated an unapproved gamma/fraction")
    row: dict = {
        "gamma_token": raw["gamma"],
        "fraction_token": raw["pressure_fraction"],
        "mass_before_token": raw["mass_before"],
        "omega_before_token": raw["omega_before"],
        "worst_block": _v69._count(raw["worst_block"], "worst_block", 5),
        "public": {key: raw[key] for key in _PUBLIC_KEYS},
    }
    for name in (
        "delta_u_linf",
        "mass_before",
        "mass_after_predictor",
        "mass_after_frozen_pressure",
        "mass_after_sst",
        "omega_before",
        "omega_after",
        "merit_ratio",
        "worst_growth",
        "rAU_change_linf",
        "nut_change_linf",
    ):
        row[name] = _v69._scientific(raw[name], name, nonnegative=True)
    for name in (
        "joint_ok",
        "monotone_ok",
        "physical_mass_closed",
        "original_guards_ok",
        "physically_eligible",
    ):
        row[name] = _v69._flag(raw[name], name)
    if raw["gamma"] == _COMBOS[0][0] and raw["delta_u_linf"] != f"{0.0:.12e}":
        raise ValueError("V71 gamma=0 predictor moved the momentum state")
    # Partial pressure projection (fraction 1/2 or 1/4) must strictly
    # reduce the frozen divergence, or the producer throws instead of
    # emitting a success row (bfs_project_pressure_v70 contract).
    if not row["mass_after_frozen_pressure"] < row["mass_after_predictor"]:
        raise ValueError("V71 frozen pressure step did not reduce divergence")
    _v69._gate(row["worst_growth"], 1.20, row["joint_ok"], "joint_ok")
    _v69._gate(row["merit_ratio"], 0.995, row["monotone_ok"], "monotone_ok")
    if row["original_guards_ok"] != (row["joint_ok"] and row["monotone_ok"]):
        raise ValueError("V71 original_guards_ok contradicts the V65 gates")
    _v69._gate(
        row["mass_after_sst"],
        1e-10,
        row["physical_mass_closed"],
        "physical_mass_closed",
    )
    if row["physically_eligible"] != (
        row["physical_mass_closed"] and row["original_guards_ok"]
    ):
        raise ValueError("V71 physically_eligible contradicts mass/guards")
    return "picard71", row


def _face(line: str) -> dict:
    raw = _v69._fields(line, _FACE, _FACE_FIELDS)
    if (
        raw["private_trial"] != "1"
        or raw["committed"] != "0"
        or raw["qualified"] != "0"
    ):
        raise ValueError("V71 face audit falsely published a solution")
    if raw["iteration"] != "23":
        raise ValueError("V71 face audit evaluated an unapproved iteration")
    if (raw["gamma"], raw["pressure_fraction"]) not in _COMBOS:
        raise ValueError("V71 face audit evaluated an unapproved gamma/fraction")
    cell = _v69._count(raw["cell"], "cell", 12)
    if cell not in (0, 12):
        raise ValueError("V71 unexpected face3 SST cell")
    row: dict = {
        "cell": cell,
        "gamma_token": raw["gamma"],
        "fraction_token": raw["pressure_fraction"],
        "phi3_before_token": raw["phi3_before"],
        "phi3_after_token": raw["phi3_after"],
        "before_tokens": {
            name: raw[name]
            for name in ("rAUx_before", "nut_before", "omega_raw_before")
        },
    }
    for name in _FACE_FIELDS[4:17]:
        row[name] = _v69._scientific(
            raw[name], name, nonnegative=name.startswith("nut_")
        )
    if row["rAUx_before"] <= 0 or row["rAUx_after"] <= 0:
        raise ValueError("V71 invalid face3 rAU")
    omega_delta = row["omega_raw_after"] - row["omega_raw_before"]
    deltas = [
        row[name]
        for name in (
            "convection_delta",
            "diffusion_delta",
            "production_delta",
            "destruction_delta",
            "cross_delta",
        )
    ]
    budget_delta = sum(deltas)
    defect = abs(omega_delta - budget_delta)
    scale = max(
        1.0,
        abs(row["omega_raw_before"]),
        abs(row["omega_raw_after"]),
        sum(abs(delta) for delta in deltas),
    )
    if defect > 1e-9 * scale:
        raise ValueError("V71 independent omega source budget did not close")
    row["budget_closure"] = defect
    return row


def _events(lines: list[str]) -> list[tuple[str, dict, str]]:
    events: list[tuple[str, dict, str]] = []
    for line in lines:
        if any(marker in line for marker in _FORBIDDEN):
            raise ValueError("V70/V72 evidence inside the V71 comparison")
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
        elif marker == _PICARD:
            kind, row = _picard(line)
            events.append((kind, row, line))
        elif marker == _FACE:
            events.append(("face71", _face(line), line))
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
                raise ValueError("V71 carrier/SST snapshot changed")
            events.append(("transaction", {}, line))
    return events


def _validate_window(rows: list[tuple[str, dict, str]]) -> dict:
    """Producer state machine over the six V71 combinations."""
    position = 0
    attempts = 0
    successes: list[dict] = []
    faces: list[dict] = []
    maximum_closure = 0.0
    shared_before: dict[int, dict] = {}
    phi3_before_token = None
    for gamma, fraction in _COMBOS:
        if position >= len(rows):
            raise ValueError("V71 joint evidence is unterminated")
        kind, row, _line = rows[position]
        if kind not in ("picard71", "picard71_rejected") or (
            row["gamma_token"],
            row["fraction_token"],
        ) != (gamma, fraction):
            raise ValueError("V71 attempt outside its producer combination")
        position += 1
        attempts += 1
        if kind == "picard71_rejected":
            continue
        if successes and (
            row["mass_before_token"] != successes[0]["mass_before_token"]
            or row["omega_before_token"] != successes[0]["omega_before_token"]
        ):
            raise ValueError("V71 trials do not share the same start state")
        successes.append(row)
        pair: list[dict] = []
        for cell in (0, 12):
            if position < len(rows) and rows[position][0] == "face71":
                face = rows[position][1]
                if face["cell"] != cell or (
                    face["gamma_token"],
                    face["fraction_token"],
                ) != (gamma, fraction):
                    raise ValueError("V71 face3 rows out of producer order")
                pair.append(face)
                position += 1
            else:
                break
        if len(pair) < 2:
            # Only a face-inspection failure after the success row can
            # truncate the pair, and it emits the rejected row.
            if position >= len(rows) or rows[position][0] != "picard71_rejected":
                raise ValueError("V71 incomplete cell0/cell12 face3 pair")
            rejected = rows[position][1]
            if (rejected["gamma_token"], rejected["fraction_token"]) != (
                gamma,
                fraction,
            ):
                raise ValueError("V71 rejection outside its producer combination")
            position += 1
            attempts += 1
        for face in pair:
            if phi3_before_token is None:
                phi3_before_token = face["phi3_before_token"]
            elif face["phi3_before_token"] != phi3_before_token:
                raise ValueError("V71 face3 flux does not share the start state")
            previous = shared_before.setdefault(face["cell"], face["before_tokens"])
            if previous != face["before_tokens"]:
                raise ValueError("V71 face3 cell does not share the start state")
            if abs(face["omega_raw_before"]) > row["omega_before"] * (1 + 1e-9):
                raise ValueError("V71 face omega above the start omega linf")
            if abs(face["omega_raw_after"]) > row["omega_after"] * (1 + 1e-9):
                raise ValueError("V71 face omega above the final omega linf")
            for before, after, change in (
                ("rAUx_before", "rAUx_after", "rAU_change_linf"),
                ("nut_before", "nut_after", "nut_change_linf"),
            ):
                bound = row[change] * (1 + 1e-9) + 2e-12 * max(
                    1.0, abs(face[before]), abs(face[after])
                )
                if abs(face[after] - face[before]) > bound:
                    raise ValueError("V71 face change above its reported linf")
            maximum_closure = max(maximum_closure, face["budget_closure"])
        if (
            len(pair) == 2
            and pair[0]["phi3_after_token"] != pair[1]["phi3_after_token"]
        ):
            raise ValueError("V71 face3 pair disagrees on the final flux")
        faces.extend(pair)
    if position != len(rows):
        raise ValueError("V71 joint evidence is duplicated or unterminated")
    return {
        "attempts": attempts,
        "successes": successes,
        "faces": faces,
        "maximum_closure": maximum_closure,
    }


def audit(baseline, candidate):
    """Audit a V71 candidate log against its V69 baseline log."""
    base_lines = _v69._lines(baseline, "baseline log")
    exp_lines = _v69._lines(candidate, "experimental log")
    base_events = _events(base_lines)
    exp_events = _events(exp_lines)
    if any(kind in _V71_KINDS for kind, _row, _line in base_events):
        raise ValueError("baseline must not carry V71 probes")
    historical = [line for kind, _r, line in exp_events if kind not in _V71_KINDS]
    ref_historical = [line for _kind, _r, line in base_events]
    if not ref_historical or historical != ref_historical:
        raise ValueError("V71 changed the production trajectory")
    for events, lines in ((exp_events, exp_lines), (base_events, base_lines)):
        terminals = [line for kind, _r, line in events if kind == "terminal"]
        nonempty = [line for line in lines if line]
        if len(terminals) != 1 or not nonempty or nonempty[-1] != terminals[0]:
            raise ValueError("V71 must not certify nonconverged physical campaign")

    trials: list[dict] = []
    committed: list[dict] = []
    incompressible_iterations: list[int] = []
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
                raise ValueError("V69 probe inside the V71 window")
            if pending_probe is None:
                raise ValueError("V69 probe without its V68 flux swap row")
            if kind == "picard_rejected":
                raise ValueError("V69 private transport incomplete for V71 replay")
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
        if kind in _V71_KINDS:
            if window is None:
                if (
                    iteration != 23
                    or retry != 8
                    or pending_probe is None
                    or int(pending_probe["retry"]) != 8
                    or len(pending_picard) != 2
                ):
                    raise ValueError("V71 probe outside its bounded retry")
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
                    raise ValueError("V71 rollback/nonmutation proof absent")
                if sum(k == "transaction" for k, _r, _l in window) != 1:
                    raise ValueError("duplicated V71 transaction proof")
                window_result = _validate_window(window[:-1])
            elif window:
                raise ValueError("V71 probe outside its bounded retry")
        elif pending_probe is not None or pending_picard or window:
            raise ValueError("V68/V69/V71 probe outside its bounded retry")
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
    successes = window_result["successes"]
    best = min(successes, key=lambda row: row["merit_ratio"], default=None)
    guarded = [row for row in successes if row["original_guards_ok"]]
    best_guarded = min(guarded, key=lambda row: row["mass_after_sst"], default=None)
    return {
        "status": "diagnostic_only_no_convergence_certificate",
        "historical_identity": {
            _TRIAL: len(trials),
            _COMMITTED: len(committed),
            _PICARD69: 6,
            _INCOMPRESSIBLE: len(incompressible_iterations),
        },
        "joint_trial_attempts": window_result["attempts"],
        "successful_joint_trial_evaluations": len(successes),
        "face_cell_budget_rows": len(window_result["faces"]),
        "maximum_signed_omega_budget_closure": window_result["maximum_closure"],
        "best_merit_trial": best["public"] if best else None,
        "best_guarded_trial": best_guarded["public"] if best_guarded else None,
        "candidates_passing_v65_guards": len(guarded),
        "candidates_conservative_and_guarded": sum(
            row["physically_eligible"] for row in successes
        ),
        "accepted_new_production_states": 0,
        "physical_convergence_qualified": False,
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
            raise ValueError("output must not overwrite the V71 evidence")
        if (
            output.exists()
            and protected.exists()
            and os.path.samefile(protected, output)
        ):
            raise ValueError("output must not overwrite the V71 evidence")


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
    args = parser.parse_args(argv)
    try:
        _check_output((args.baseline, args.log), args.output)
        result = audit(_read_log(args.baseline), _read_log(args.log))
        serialized = (
            json.dumps(result, indent=2, sort_keys=True, allow_nan=False) + "\n"
        )
        _write_atomic(args.output, serialized)
    except (OSError, ValueError, TypeError) as error:
        print(f"V71_AUDIT_FAIL: {error}", file=sys.stderr)
        return 3
    print(json.dumps(result, sort_keys=True, allow_nan=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
