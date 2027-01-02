"""Fail-closed audit of V13 committed global rows against linear/SST statuses.

Producer contract (``steady_incompressible_solver.h``): per committed
iteration, in emission order, exactly one ``BFS_PHASE_V10``
``COUPLED_LINEAR_END`` record (status, iterations, true_relative, actual
Krylov/preconditioner/Schur), one ``SST_TRANSPORT_END`` record
(committed/converged, iterations, k/omega residuals, floor events), one
``POST_SST_MOMENTUM`` record (old/refreshed nut operator, relative nut
change, ``qualified=0``) and one ``GLOBAL_NONLINEAR_COMMITTED_V13``
record (U, p_continuity, k, omega, nut_closure, merit, converged,
``qualified=0``); the other ``BFS_PHASE_V10`` records keep their exact
producer form too. A coupled step that did not converge and an
uncommitted SST step throw before any commit, the merit is the max of
the printed components and an unprinted global term, global convergence
requires converged unfloored SST, and the relative nut change is a
ratio bounded by 1. No renormalization or retuning: non-monotone
physical momentum is reported, and no convergence or qualification is
claimed beyond what the records state. Anything else -- duplicate
fields resolved last-wins, junk or unknown tokens, a marker cited in
other text, coerced numbers (``1_0``, ``01``, ``+1``, underflow
``1e-999``), a qualification claim in any assignment form, symlinked or
aliased evidence -- fails closed instead of being reinterpreted.
"""

from __future__ import annotations

import argparse
import itertools
import json
import math
import os
import re
import stat
import sys
import tempfile
from pathlib import Path

_MAX_LOG_BYTES = 2 * 1024**3
_MAX_LINE_CHARS = 65536
_MAX_ROWS = 1_000_000
_MAX_ITERATION = 10_000_000
_MAX_LINEAR_ITERATIONS = 100_000_000
_MAX_COUNT = 10**12

# Canonical C++ stream numbers for the non-negative quantities in these
# records: no sign, no underscores, no leading zeros, exponent always
# signed with at least two digits. inf/nan never match. (The stream
# precision state is not fixed by the producers, so both the default
# and the scientific spellings of a value are accepted.)
_NUMBER = re.compile(r"(?:0|[1-9][0-9]*)(?:\.[0-9]+)?(?:e[+-][0-9]{2,})?")
_INTEGER = re.compile(r"(?:0|[1-9][0-9]*)")

_KRYLOV_MODELS = frozenset(
    {
        "auto",
        "cg",
        "bicgstab",
        "gmres",
        "fgmres",
        "lgmres",
        "pipecg",
        "pipefgmres",
    }
)
_PRECONDITIONER_MODELS = frozenset(
    {
        "auto",
        "none",
        "jacobi",
        "gauss_seidel",
        "ilu0",
        "ilut",
        "native_amg",
        "smoothed_aggregation_amg",
        "anisotropic_line_amg",
        "fsai",
        "ras",
        "native_fieldsplit",
        "coupled_block_schur",
        "pcd",
        "lsc",
        "mgr",
        "anisotropic_line",
        "anisotropic_boomer_amg",
        "anisotropic_smoothed_aggregation_amg",
        "directional_semi_coarsening_amg",
        "energy_minimizing_amg",
        "vanka_pressure_patch",
        "braess_sarazin",
    }
)
_SCHUR_MODELS = frozenset(
    {"block_local", "pcd", "lsc", "bfbt", "simple", "simplec", "unknown"}
)

# A committed row is never a physical qualification, whatever assignment
# spelling a claim elsewhere in the log uses.
_CLAIM = re.compile(
    r"(?i)(?:qualified|qualified_bfs|physical_qualified|"
    r"physical_qualification|solver_qualified|solver_qualified_last|"
    r"bfs_qualified|bfs_physically_converged)[\"']?\s*[:=]\s*[\"']?"
    r"(?:true|yes|0*1(?:\.0+)?)\b"
)

# Markers as whole tokens: POST_SST_MOMENTUM_ROW_V45 and friends are
# different records, but a cited marker is never evidence.
_MARKERS = (
    "GLOBAL_NONLINEAR_COMMITTED_V13",
    "BFS_PHASE_V10",
    "POST_SST_MOMENTUM",
)
_MARKER_TOKEN = {
    marker: re.compile(rf"(?<![A-Za-z0-9_]){marker}(?![A-Za-z0-9_])")
    for marker in _MARKERS
}

_COMMITTED_FIELDS = (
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
_POST_FIELDS = (
    "iteration",
    "old_nut_operator",
    "refreshed_nut_operator",
    "relative_nut_change",
    "qualified",
)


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


def _phase(line: str) -> tuple[str, dict]:
    """Parse one exact BFS_PHASE_V10 producer record."""
    tokens = line.split(" ")
    if (
        len(tokens) < 3
        or tokens[0] != "BFS_PHASE_V10"
        or not tokens[1].startswith("iteration=")
    ):
        raise ValueError("malformed BFS_PHASE_V10 evidence")
    iteration = _count(
        tokens[1].removeprefix("iteration="),
        "iteration",
        _MAX_ITERATION,
        minimum=1,
    )
    # PRESSURE records carry a corrector before the phase token.
    phase_index = 2
    if tokens[2].startswith("corrector="):
        _count(
            tokens[2].removeprefix("corrector="),
            "corrector",
            _MAX_ITERATION,
        )
        phase_index = 3
    if len(tokens) <= phase_index or not tokens[phase_index].startswith("phase="):
        raise ValueError("malformed BFS_PHASE_V10 evidence")
    phase = tokens[phase_index].removeprefix("phase=")
    rest = tokens[phase_index + 1 :]
    names: tuple[str, ...]
    if phase in ("COUPLED_LINEAR_BEGIN", "PRESSURE_LINEAR_BEGIN"):
        names = ()
    elif phase == "COUPLED_LINEAR_END":
        names = (
            "status",
            "iterations",
            "true_relative",
            "actual_krylov",
            "actual_preconditioner",
            "resolved_schur",
        )
    elif phase == "PRESSURE_LINEAR_END":
        names = ("status", "iterations", "true_relative")
    elif phase == "SST_TRANSPORT_BEGIN":
        names = ("budget", "target")
    elif phase == "SST_TRANSPORT_END":
        names = (
            "committed",
            "converged",
            "iterations",
            "k_residual",
            "omega_residual",
            "k_floor_events",
            "omega_floor_events",
        )
    else:
        raise ValueError("malformed BFS_PHASE_V10 evidence")
    if phase.startswith("PRESSURE") != (phase_index == 3):
        raise ValueError("malformed BFS_PHASE_V10 evidence")
    if len(rest) != len(names):
        raise ValueError("malformed BFS_PHASE_V10 evidence")
    row: dict = {"iteration": iteration}
    for token, name in zip(rest, names, strict=True):
        key, separator, value = token.partition("=")
        if separator != "=" or key != name or not value:
            raise ValueError("malformed BFS_PHASE_V10 evidence")
        row[name] = value
    if phase == "COUPLED_LINEAR_END":
        # A coupled step that did not converge throws before the SST
        # step and any commit, so it cannot support a committed row.
        if _count(row["status"], "status", 3) != 0:
            raise ValueError("coupled linear step did not converge")
        _count(row["iterations"], "iterations", _MAX_LINEAR_ITERATIONS)
        row["true_relative"] = _number(row["true_relative"], "true_relative")
        if row["actual_krylov"] not in _KRYLOV_MODELS:
            raise ValueError("unknown actual_krylov model")
        if row["actual_preconditioner"] not in _PRECONDITIONER_MODELS:
            raise ValueError("unknown actual_preconditioner model")
        if row["resolved_schur"] not in _SCHUR_MODELS:
            raise ValueError("unknown resolved_schur model")
    elif phase == "PRESSURE_LINEAR_END":
        _count(row["status"], "status", 3)
        _count(row["iterations"], "iterations", _MAX_LINEAR_ITERATIONS)
        _number(row["true_relative"], "true_relative")
    elif phase == "SST_TRANSPORT_BEGIN":
        _count(row["budget"], "budget", _MAX_LINEAR_ITERATIONS, minimum=1)
        if _number(row["target"], "target") <= 0:
            raise ValueError("SST target is not positive")
    elif phase == "SST_TRANSPORT_END":
        # An uncommitted SST step throws before any commit.
        if not _flag(row["committed"], "committed"):
            raise ValueError("SST transport step was not committed")
        row["converged"] = _flag(row["converged"], "converged")
        _count(row["iterations"], "iterations", _MAX_LINEAR_ITERATIONS)
        row["k_residual"] = _number(row["k_residual"], "k_residual")
        row["omega_residual"] = _number(row["omega_residual"], "omega_residual")
        row["k_floor_events"] = _count(
            row["k_floor_events"], "k_floor_events", _MAX_COUNT
        )
        row["omega_floor_events"] = _count(
            row["omega_floor_events"], "omega_floor_events", _MAX_COUNT
        )
    return phase, row


def audit(text: str) -> dict:
    if not isinstance(text, str):
        raise TypeError("V64 evidence must be log text")
    if "\x00" in text or len(text) > _MAX_LOG_BYTES:
        raise ValueError("malformed V64 evidence")
    # Relevant records in emission order: linear, SST, post-SST, committed
    # for iteration 1, then iteration 2, and so on.
    events: list[tuple[str, dict]] = []
    for line in text.split("\n"):
        line = line.removesuffix("\r")
        if len(line) > _MAX_LINE_CHARS:
            raise ValueError("malformed V64 evidence line")
        marker = next(
            (name for name in _MARKERS if _MARKER_TOKEN[name].search(line)),
            None,
        )
        if marker is None:
            continue
        if len(events) > _MAX_ROWS:
            raise ValueError("too many V64 evidence records")
        if marker == "BFS_PHASE_V10":
            phase, row = _phase(line)
            if phase == "COUPLED_LINEAR_END":
                events.append(("linear", row))
            elif phase == "SST_TRANSPORT_END":
                events.append(("sst", row))
        elif marker == "POST_SST_MOMENTUM":
            raw = _fields(line, marker, _POST_FIELDS)
            if raw["qualified"] != "0":
                raise ValueError("post-SST record cannot qualify BFS")
            relative = _number(raw["relative_nut_change"], "relative_nut_change")
            if relative > 1:
                raise ValueError("relative nut change exceeds its ratio bound")
            events.append(
                (
                    "post",
                    {
                        "iteration": _count(
                            raw["iteration"],
                            "iteration",
                            _MAX_ITERATION,
                            minimum=1,
                        ),
                        "old_nut_operator": _number(
                            raw["old_nut_operator"], "old_nut_operator"
                        ),
                        "refreshed_nut_operator": _number(
                            raw["refreshed_nut_operator"],
                            "refreshed_nut_operator",
                        ),
                        "relative_nut_change": relative,
                    },
                )
            )
        else:
            raw = _fields(line, marker, _COMMITTED_FIELDS)
            if raw["qualified"] != "0":
                raise ValueError("committed row cannot qualify BFS")
            values = {
                name: _number(raw[name], name)
                for name in ("U", "p_continuity", "k", "omega", "nut_closure", "merit")
            }
            # The merit is a max of the printed components and an
            # unprinted global term; it cannot hide a component.
            if values["merit"] + 1e-12 < (1 - 1e-8) * max(
                values[name]
                for name in ("U", "p_continuity", "k", "omega", "nut_closure")
            ):
                raise ValueError("committed merit hides a physical component")
            events.append(
                (
                    "committed",
                    {
                        "iteration": _count(
                            raw["iteration"],
                            "iteration",
                            _MAX_ITERATION,
                            minimum=1,
                        ),
                        "U": values["U"],
                        "p_continuity": values["p_continuity"],
                        "k": values["k"],
                        "omega": values["omega"],
                        "merit": values["merit"],
                        "converged": _flag(raw["converged"], "converged"),
                        "qualified": False,
                    },
                )
            )
    if not events or len(events) % 4:
        raise ValueError("missing matched linear, SST or post-SST records")
    rows = []
    lin = []
    sst = []
    post = []
    for index in range(0, len(events), 4):
        iteration = index // 4 + 1
        group = events[index : index + 4]
        if [kind for kind, _row in group] != ["linear", "sst", "post", "committed"]:
            raise ValueError("iteration mismatch across coupled/SST/V13 audit")
        if any(row["iteration"] != iteration for _kind, row in group):
            raise ValueError("iteration mismatch across coupled/SST/V13 audit")
        lin.append(group[0][1])
        sst.append(group[1][1])
        post.append(group[2][1])
        rows.append(group[3][1])
    if not rows:
        raise ValueError("no committed V13 physical evidence")
    for sst_row, row in zip(sst, rows, strict=True):
        # Global convergence requires converged, unfloored SST.
        if row["converged"] and (
            not sst_row["converged"]
            or sst_row["k_floor_events"]
            or sst_row["omega_floor_events"]
        ):
            raise ValueError("converged committed row contradicts its SST step")
    if _CLAIM.search(text):
        raise ValueError("V64 committed audit cannot qualify BFS")
    worsening = [
        row["iteration"]
        for last, row in itertools.pairwise(rows)
        if row["U"] > last["U"]
    ]
    best = min(rows, key=lambda r: r["U"])
    drop = rows[0]["U"] / rows[-1]["U"] if rows[-1]["U"] else None
    if drop is not None and not math.isfinite(drop):
        raise ValueError("momentum drop factor is not finite")
    return {
        "schema": "CFDX-BFS-COMMITTED-CONTRACTION/V64",
        "status": "OBSERVED_PRODUCTION_ITERATIONS_NOT_INDEPENDENT_PHYSICAL_VALIDATION",
        "count": len(rows),
        "momentum_increase_iterations": worsening,
        "nonmonotone_increases": len(worsening),
        "starting_momentum": rows[0]["U"],
        "final_momentum": rows[-1]["U"],
        "best_momentum": best["U"],
        "best_iteration": best["iteration"],
        "momentum_drop_factor": drop,
        "final_continuity": rows[-1]["p_continuity"],
        "max_linear_true_relative": max(x["true_relative"] for x in lin),
        "max_sst_k_residual": max(x["k_residual"] for x in sst),
        "max_sst_omega_residual": max(x["omega_residual"] for x in sst),
        "all_linear_steps_status_zero": True,
        "all_sst_steps_converged": all(x["converged"] for x in sst),
        "last_relative_nut_change": post[-1]["relative_nut_change"],
        "solver_qualified_last": rows[-1]["qualified"],
        "solver_converged_last": rows[-1]["converged"],
        "iterations": rows,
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


def _check_output(source: Path, output: Path) -> None:
    if output.is_symlink():
        raise ValueError("output must not be a symlink")
    for protected in (source, Path(__file__)):
        if protected.resolve() == output.resolve():
            raise ValueError("output must not overwrite the V64 evidence")
        if (
            output.exists()
            and protected.exists()
            and os.path.samefile(protected, output)
        ):
            raise ValueError("output must not overwrite the V64 evidence")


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
        _check_output(args.log, args.output)
        report = audit(_read_log(args.log))
        serialized = (
            json.dumps(report, indent=2, sort_keys=True, allow_nan=False) + "\n"
        )
        _write_atomic(args.output, serialized)
    except (OSError, ValueError, TypeError) as error:
        print(f"V64 committed audit invalid: {error}", file=sys.stderr)
        return 3
    print(
        f"V64_COMMITTED_DIAG count={report['count']} "
        f"rises={report['nonmonotone_increases']} "
        f"last_qualified={int(report['solver_qualified_last'])}"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
