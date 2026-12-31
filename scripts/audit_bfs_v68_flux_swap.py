"""Fail-closed read-only BFS152 audit of sole-phi SST FV substitution.

This is NOT a convergence certificate. Evidence only passes if the same-state,
convection-only identities close and the V65 decisions remain identical.

Producer contract (``steady_incompressible_solver.h``,
``bfs_sst_flux_swap_v68.h``): at iteration 23, retries 0/8/10 emit one
``BFS_SST_FLUX_SWAP_V68`` row, ``scientific<<setprecision(12)``, in a
fixed field order including ``beta`` (the same token as the retry's
``GLOBAL_SAME_OPERATOR_TRIAL_V65`` row, emitted after the probe),
the signed worst-cell residuals and ``worst_k_delta``. The C++ oracle
throws unless the face identity gap is at most 1e-9 and the
source/diffusion gap at most 1e-8, and its linf/delta/worst/cell
values obey the triangle and worst-cell relations checked here.
``audit`` replays the full V65 campaign (149 strictly parsed trials
over iterations 1..23, 22 accepted, decision lines identical to the
baseline, terminal state-only failure as the last line). Anything
else -- truncated or reordered records, coerced numbers (``23.9``,
``1_0``, underflow ``1e-999``), junk decision lines identical in both
logs, a qualification claim in any assignment form, symlinked or
aliased evidence -- fails closed instead of being reinterpreted.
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

# A flux-swap row is never a physical qualification, whatever
# assignment spelling a claim elsewhere in the log uses. (A genuine
# unrelated ``committed=1`` row elsewhere is not a V68 claim.)
_CLAIM = re.compile(
    r"(?<![A-Za-z0-9_])(?:qualified|qualified_bfs|physical_qualified|"
    r"physically_qualified|physical_qualification|solver_qualified|"
    r"solver_qualified_last|bfs_qualified|transport_solved|"
    r"convergence_claim)"
    r"[\"']?\s*[:=]\s*[\"']?(?:true|yes|0*1(?:\.0+)?)\b",
    re.IGNORECASE,
)

_PROBE_MARKER = "BFS_SST_FLUX_SWAP_V68"
_TRIAL_MARKER = "GLOBAL_SAME_OPERATOR_TRIAL_V65"
_NONLINEAR_MARKER = "CFDX nonlinear iteration"
_TERMINAL_PREFIX = (
    "CFDX production solver error: V65 state-only physical evaluation failed: "
)
_MARKERS = (_PROBE_MARKER, _TRIAL_MARKER, _NONLINEAR_MARKER)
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


_PARSERS = {_PROBE_MARKER: ("probe", _probe), _TRIAL_MARKER: ("trial", _trial)}


def _lines(text: object, label: str) -> list[str]:
    if not isinstance(text, str):
        raise TypeError(f"V68 {label} must be log text")
    if "\x00" in text or len(text) > _MAX_LOG_BYTES:
        raise ValueError(f"malformed V68 {label}")
    if _CLAIM.search(text):
        raise ValueError("V68 audit cannot qualify BFS")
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
        else:
            kind, parser = _PARSERS[marker]
            events.append((kind, parser(line), line))
    return events


def read_records(text):
    events = _events(_lines(text, "evidence"))
    rows = []
    for kind, row, _line in events:
        if kind != "probe":
            continue
        rows.append(row)
    if [int(row["retry"]) for row in rows] != list(RETRIES):
        raise ValueError("missing/duplicated/out-of-order V68 probes")
    return [
        {key: value for key, value in row.items() if key != "beta_token"}
        for row in rows
    ]


def audit(experimental, baseline):
    exp_lines = _lines(experimental, "experimental log")
    base_lines = _lines(baseline, "baseline log")
    exp_events = _events(exp_lines)
    base_events = _events(base_lines)
    if any(kind == "probe" for kind, _row, _line in base_events):
        raise ValueError("baseline must not carry V68 probes")
    decisions = [
        line for kind, _row, line in exp_events if kind in ("trial", "nonlinear")
    ]
    ref = [line for kind, _row, line in base_events if kind in ("trial", "nonlinear")]
    if not ref or decisions != ref:
        raise ValueError("V68 changed/missed V65 line-search decisions")
    terminals = [line for kind, _row, line in exp_events if kind == "terminal"]
    nonempty = [line for line in exp_lines if line]
    if len(terminals) != 1 or not nonempty or nonempty[-1] != terminals[0]:
        raise ValueError("V68 must not certify nonconverged physical campaign")
    probes: dict[int, dict] = {}
    trials: list[dict] = []
    pending_probe = None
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
        trial = row
        if trial["iteration"] != iteration or trial["retry"] != retry:
            raise ValueError("trial sequence contradicts the producer")
        if iteration == 23 and retry in RETRIES:
            if pending_probe is None or int(pending_probe["retry"]) != retry:
                raise ValueError("missing V68 flux swap probe")
            if pending_probe["beta_token"] != trial["beta_token"]:
                raise ValueError("V68 probe did not share V65 carrier trial")
            probes[retry] = pending_probe
        elif pending_probe is not None:
            raise ValueError("V68 probe outside its bounded retry")
        pending_probe = None
        trials.append(trial)
        if trial["accepted"]:
            iteration += 1
            retry = 0
        else:
            retry += 1
    if pending_probe is not None:
        raise ValueError("V68 probe without its V65 trial")
    accepted = sum(trial["accepted"] for trial in trials)
    if (
        len(trials) != 149
        or accepted != 22
        or not trials
        or trials[-1]["iteration"] != 23
        or trials[-1]["accepted"]
    ):
        raise ValueError("V65 reference campaign not fully reproduced")
    if sorted(probes) != list(RETRIES):
        raise ValueError("missing/duplicated V68 full/small-step probes")
    rows = [
        {key: value for key, value in probes[retry].items() if key != "beta_token"}
        for retry in RETRIES
    ]
    return {
        "schema": "cfdx-v68-same-six-state-sole-flux-swap-1",
        "read_only": True,
        "physical_qualification": False,
        "v65_replay_equal": True,
        "v65_trials": 149,
        "v65_accepted": 22,
        "v65_failure_iteration": 23,
        "flux_swap_probes": rows,
        "interpretation": "omega_effect_fraction is the relative change in raw infinity norm after swapping ONLY mass flux; it is not a global merit improvement or a converged SST solution",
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
            raise ValueError("output must not overwrite the V68 evidence")
        if (
            output.exists()
            and protected.exists()
            and os.path.samefile(protected, output)
        ):
            raise ValueError("output must not overwrite the V68 evidence")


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
        report = audit(_read_log(args.log), _read_log(args.baseline))
        serialized = (
            json.dumps(report, indent=2, sort_keys=True, allow_nan=False) + "\n"
        )
        _write_atomic(args.output, serialized)
    except (OSError, ValueError, TypeError) as error:
        print(f"V68_AUDIT_FAIL: {error}", file=sys.stderr)
        return 3
    print("V68_SST_FLUX_SWAP_EVIDENCE_PASS")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
