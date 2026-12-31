"""Classify the *first observed* BFS blocker using production stdout only.

A timeout is an incomplete observation, never an assertion that a solver
algorithm failed or that the experimental physics did not converge.  The
reported physical stage comes from opt-in BFS_PHASE_V10 markers emitted by the
C++ production implementation, not the requested Schur model name.

Evidence is fail-closed: phase markers must be one of the six exact producer
records anchored at line start, failure messages must be the exact producer
cores (bare, after ``CFDX production solver error: ``, or as the ``reason=``
of a nonlinear-retry line), numbers must be canonical and bounded, and a
campaign record cannot claim proof with a truthy non-bool.  Corrupt or
forged evidence is refused instead of reinterpreted; documentary text that
merely mentions a global nonlinear monitor is not a failure event.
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

_MAX_LOG_BYTES = 2 * 1024**3
_MAX_PATH_CHARS = 4096
_MAX_MARKERS = 1_000_000
_MAX_ITERATION = 10_000_000
_MAX_LINEAR_ITERATIONS = 100_000_000
_MAX_COUNT = 10**12
_MAX_WALL_SECONDS = 10**9

_INT = r"(?:0|[1-9][0-9]*)"
# Default-format C++ double (std::cerr << value): no leading zeros, no plus
# sign, exponent always signed with at least two digits; inf/nan possible.
_DOUBLE = r"-?(?:(?:0|[1-9][0-9]*)(?:\.[0-9]+)?(?:e[+-][0-9]{2,3})?|inf|nan)"
# std::scientific with setprecision(6) (coupled) / max_digits10 (pressure).
_SCIENTIFIC_6 = r"-?[0-9]\.[0-9]{6}e[+-][0-9]{2,3}"
_SCIENTIFIC_17 = r"-?[0-9]\.[0-9]{16}e[+-][0-9]{2,3}"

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

# The six exact BFS_PHASE_V10 producer records, in emission field order.
_PHASE_PATTERNS = (
    (
        "COUPLED_LINEAR_BEGIN",
        re.compile(
            rf"BFS_PHASE_V10 iteration=(?P<iteration>{_INT}) "
            r"phase=COUPLED_LINEAR_BEGIN"
        ),
    ),
    (
        "COUPLED_LINEAR_END",
        re.compile(
            rf"BFS_PHASE_V10 iteration=(?P<iteration>{_INT}) "
            rf"phase=COUPLED_LINEAR_END status=(?P<status>{_INT}) "
            rf"iterations=(?P<iterations>{_INT}) "
            rf"true_relative=(?P<true_relative>{_DOUBLE}) "
            r"actual_krylov=(?P<actual_krylov>[a-z0-9_]+) "
            r"actual_preconditioner=(?P<actual_preconditioner>[a-z0-9_]+) "
            r"resolved_schur=(?P<resolved_schur>[a-z0-9_]+)"
        ),
    ),
    (
        "PRESSURE_LINEAR_BEGIN",
        re.compile(
            rf"BFS_PHASE_V10 iteration=(?P<iteration>{_INT}) "
            rf"corrector=(?P<corrector>{_INT}) phase=PRESSURE_LINEAR_BEGIN"
        ),
    ),
    (
        "PRESSURE_LINEAR_END",
        re.compile(
            rf"BFS_PHASE_V10 iteration=(?P<iteration>{_INT}) "
            rf"corrector=(?P<corrector>{_INT}) phase=PRESSURE_LINEAR_END "
            rf"status=(?P<status>{_INT}) iterations=(?P<iterations>{_INT}) "
            rf"true_relative=(?P<true_relative>{_DOUBLE})"
        ),
    ),
    (
        "SST_TRANSPORT_BEGIN",
        re.compile(
            rf"BFS_PHASE_V10 iteration=(?P<iteration>{_INT}) "
            rf"phase=SST_TRANSPORT_BEGIN budget=(?P<budget>{_INT}) "
            rf"target=(?P<target>{_DOUBLE})"
        ),
    ),
    (
        "SST_TRANSPORT_END",
        re.compile(
            rf"BFS_PHASE_V10 iteration=(?P<iteration>{_INT}) "
            rf"phase=SST_TRANSPORT_END committed=(?P<committed>[01]) "
            rf"converged=(?P<converged>[01]) iterations=(?P<iterations>{_INT}) "
            rf"k_residual=(?P<k_residual>{_DOUBLE}) "
            rf"omega_residual=(?P<omega_residual>{_DOUBLE}) "
            rf"k_floor_events=(?P<k_floor_events>{_INT}) "
            rf"omega_floor_events=(?P<omega_floor_events>{_INT})"
        ),
    ),
)

_INCOMPRESSIBLE_ITER = re.compile(
    rf"INCOMPRESSIBLE_ITER iter=(?P<iter>{_INT}) "
    rf"momentum_residual_rhs_relative={_DOUBLE} "
    rf"momentum_residual_reference_relative={_DOUBLE} "
    rf"momentum_residual_raw={_DOUBLE} momentum_rhs_scale={_DOUBLE} "
    rf"momentum_residual_reference={_DOUBLE} "
    rf"momentum_active_component_residual_max={_DOUBLE} "
    rf"momentum_rhs_scale_components=\({_DOUBLE},{_DOUBLE},{_DOUBLE}\) "
    rf"momentum_rhs_relative_components=\({_DOUBLE},{_DOUBLE},{_DOUBLE}\) "
    rf"continuity_normalized={_DOUBLE} velocity_change_inf={_DOUBLE} "
    rf"pressure_change_inf={_DOUBLE} alpha_u={_DOUBLE} alpha_p={_DOUBLE} "
    rf"pressure_linear_iterations=(?P<pressure_iterations>{_INT}) "
    rf"pressure_relative_residual={_DOUBLE} "
    rf"momentum_linear_iterations=(?P<momentum_iterations>{_INT}) "
    rf"flux_velocity_mismatch_linf={_DOUBLE} "
    rf"worst_momentum_cell=(?P<worst_cell>{_INT}) "
    r"worst_momentum_patch=[A-Za-z0-9_.\-]* "
    rf"high_order_fraction={_DOUBLE} full_order_eligible=[01]"
)

# Exact producer failure cores.  The reported message keeps the historical
# form (without the solve_steady_incompressible: prefix).
_COUPLED_FAILURE = re.compile(
    r"solve_steady_incompressible: (?P<message>coupled momentum-continuity "
    rf"solve did not converge \(status=(?P<status>{_INT}), "
    rf"iterations=(?P<iterations>{_INT}), residual=(?P<residual>{_SCIENTIFIC_6}), "
    rf"relative=(?P<relative>{_SCIENTIFIC_6})\))"
)
_PRESSURE_FAILURE = re.compile(
    r"solve_steady_incompressible: (?P<message>pressure-correction "
    rf"solve did not converge \(status=(?P<status>{_INT}), "
    rf"iterations=(?P<iterations>{_INT}), "
    rf"residual=(?P<residual>{_SCIENTIFIC_17}), "
    rf"relative=(?P<relative>{_SCIENTIFIC_17})\))"
)
_SST_FAILURE = re.compile(
    r"solve_steady_incompressible: (?P<message>SST update rejected: coupled "
    r"SST production iterate rejected and fully rolled back: SST transport "
    r"did not satisfy convergence and finite-state gates "
    rf"\(iterations=(?P<iterations>{_INT}), converged=[01], "
    rf"k_residual=(?P<k_residual>{_DOUBLE}), "
    rf"omega_residual=(?P<omega_residual>{_DOUBLE}), "
    rf"k_floor_events=(?P<k_floor_events>{_INT}), "
    rf"omega_floor_events=(?P<omega_floor_events>{_INT}), "
    rf"nonfinite_bound_events=(?P<nonfinite_bound_events>{_INT})\))"
)
_SST_GATE_FAILURE = re.compile(
    r"solve_steady_incompressible: "
    r"(?P<message>SST residual/boundedness gate failed)"
)
_POST_SST_FAILURE = re.compile(
    r"(?P<message>post-SST physical momentum residual growth: "
    r"retry full U/p/SST step)"
)
_FAILURE_CORES = (
    ("KRYLOV_SCHUR", _COUPLED_FAILURE),
    ("PRESSURE", _PRESSURE_FAILURE),
    ("SST", _SST_FAILURE),
    ("GLOBAL_U_P_K_OMEGA", _SST_GATE_FAILURE),
    ("GLOBAL_U_P_K_OMEGA", _POST_SST_FAILURE),
)
_FAILURE_MARKERS = (
    "coupled momentum-continuity solve did not converge",
    "pressure-correction solve did not converge",
    "SST update rejected:",
    "SST residual/boundedness gate failed",
    "post-SST physical momentum residual growth",
)
_RETRY_LINE = re.compile(
    rf"CFDX nonlinear iteration (?P<iteration>{_INT}) rejected; "
    rf"retry=(?P<retry>{_INT})"
    rf"(?: alpha_u=(?P<alpha_u>{_DOUBLE}) alpha_p=(?P<alpha_p>{_DOUBLE}))?"
    r" reason=(?P<core>.+)"
)
_PRODUCTION_ERROR_PREFIX = "CFDX production solver error: "

# execution -> required exit_code relation, as emitted by the consumers
# (run_cfdx_coupled_campaign rewrites EXIT_ZERO after classify_log, so the
# transformed value only reaches diagnose_campaign, never a live consumer).
_EXECUTIONS = frozenset(
    {
        "EXIT_ZERO",
        "EXIT_ZERO_BUT_BFS_V8_EVIDENCE_INVALID",
        "FAILED",
        "TIMEOUT_INCOMPLETE",
        "FAILED_TO_START",
        "NOT_RUN",
        "PREPARED_NOT_RUN",
    }
)
_SHA256 = re.compile(r"[0-9a-f]{64}")
_CASE_NAME = re.compile(r"[a-z0-9][a-z0-9_]*")


def _count(raw: str, maximum: int, label: str, minimum: int = 0) -> int:
    if len(raw) > 16:
        raise ValueError(f"{label} count out of bounds")
    value = int(raw)
    if value < minimum or value > maximum:
        raise ValueError(f"{label} count out of bounds")
    return value


def _double(
    raw: str,
    label: str,
    *,
    allow_nonfinite: bool = False,
    nonnegative: bool = False,
) -> float:
    if len(raw) > 32:
        raise ValueError(f"{label} number out of bounds")
    value = float(raw)
    if not math.isfinite(value):
        if allow_nonfinite and raw.lstrip("-") in ("inf", "nan"):
            return value
        raise ValueError(f"{label} number is not finite")
    if value == 0.0 and any(char in "123456789" for char in raw):
        raise ValueError(f"{label} number underflows to zero")
    if nonnegative and value < 0:
        raise ValueError(f"{label} number is negative")
    return value + 0.0  # normalize -0.0


def _validate_execution(execution: object, exit_code: object) -> None:
    if type(execution) is not str or execution not in _EXECUTIONS:
        raise ValueError(f"unknown execution state: {execution!r}")
    if exit_code is not None and (
        type(exit_code) is not int or not -1024 <= exit_code <= 65535
    ):
        raise ValueError(f"invalid exit code: {exit_code!r}")
    if execution in ("EXIT_ZERO", "EXIT_ZERO_BUT_BFS_V8_EVIDENCE_INVALID"):
        consistent = exit_code == 0
    elif execution == "FAILED":
        consistent = exit_code is not None and exit_code != 0
    else:
        consistent = exit_code is None
    if not consistent:
        raise ValueError(
            f"execution {execution} is inconsistent with exit code {exit_code!r}"
        )


def _parse_phase(line: str) -> tuple[str, int, dict | None]:
    for phase, pattern in _PHASE_PATTERNS:
        match = pattern.fullmatch(line)
        if match is None:
            continue
        groups = match.groupdict()
        iteration = _count(
            groups["iteration"], _MAX_ITERATION, "phase iteration", minimum=1
        )
        plan = None
        if "corrector" in groups:
            _count(groups["corrector"], 1_000_000, "pressure corrector")
        if "status" in groups:
            _count(groups["status"], 3, "linear solver status")
            _count(groups["iterations"], _MAX_LINEAR_ITERATIONS, "linear iterations")
            _double(groups["true_relative"], "true_relative", allow_nonfinite=True)
        if phase == "COUPLED_LINEAR_END":
            if groups["actual_krylov"] not in _KRYLOV_MODELS:
                raise ValueError("unknown actual_krylov model")
            if groups["actual_preconditioner"] not in _PRECONDITIONER_MODELS:
                raise ValueError("unknown actual_preconditioner model")
            if groups["resolved_schur"] not in _SCHUR_MODELS:
                raise ValueError("unknown resolved_schur model")
            plan = {
                "iteration": iteration,
                "actual_krylov": groups["actual_krylov"],
                "actual_preconditioner": groups["actual_preconditioner"],
                "resolved_schur": groups["resolved_schur"],
            }
        elif phase == "SST_TRANSPORT_BEGIN":
            _count(groups["budget"], _MAX_LINEAR_ITERATIONS, "SST budget", minimum=1)
            if _double(groups["target"], "SST target") <= 0:
                raise ValueError("SST target is not positive")
        elif phase == "SST_TRANSPORT_END":
            _count(groups["iterations"], _MAX_LINEAR_ITERATIONS, "SST iterations")
            _double(groups["k_residual"], "k_residual", allow_nonfinite=True)
            _double(groups["omega_residual"], "omega_residual", allow_nonfinite=True)
            _count(groups["k_floor_events"], _MAX_COUNT, "k floor events")
            _count(groups["omega_floor_events"], _MAX_COUNT, "omega floor events")
        return phase, iteration, plan
    raise ValueError(f"malformed or unanchored BFS_PHASE_V10 record {line[:64]!r}")


def _parse_failure_core(core: str) -> tuple[str, str, dict] | None:
    for stage, pattern in _FAILURE_CORES:
        match = pattern.fullmatch(core)
        if match is None:
            continue
        groups = match.groupdict()
        details: dict = {}
        if stage in ("KRYLOV_SCHUR", "PRESSURE"):
            status = _count(groups["status"], 3, "linear solver status", minimum=1)
            details = {
                "solver_status_code": status,
                "linear_iterations": _count(
                    groups["iterations"], _MAX_LINEAR_ITERATIONS, "linear iterations"
                ),
                "true_residual": _double(
                    groups["residual"], "true residual", nonnegative=True
                ),
                "true_residual_relative": _double(
                    groups["relative"], "true relative residual", nonnegative=True
                ),
            }
        elif stage == "SST":
            _count(groups["iterations"], _MAX_LINEAR_ITERATIONS, "SST iterations")
            _double(groups["k_residual"], "k_residual", allow_nonfinite=True)
            _double(groups["omega_residual"], "omega_residual", allow_nonfinite=True)
            for key in (
                "k_floor_events",
                "omega_floor_events",
                "nonfinite_bound_events",
            ):
                _count(groups[key], _MAX_COUNT, key.replace("_", " "))
        return stage, groups["message"], details
    return None


def _parse_failure_line(line: str) -> tuple[str, str, dict]:
    core = line
    if line.startswith(_PRODUCTION_ERROR_PREFIX):
        core = line[len(_PRODUCTION_ERROR_PREFIX) :]
    else:
        retry = _RETRY_LINE.fullmatch(line)
        if retry is not None:
            _count(retry.group("iteration"), _MAX_ITERATION, "retry iteration", 1)
            _count(retry.group("retry"), _MAX_ITERATION, "retry count", minimum=1)
            for key in ("alpha_u", "alpha_p"):
                if retry.group(key) is not None:
                    _double(retry.group(key), key)
            core = retry.group("core")
    parsed = _parse_failure_core(core)
    if parsed is None:
        raise ValueError(f"malformed or unanchored failure record {line[:64]!r}")
    return parsed


def classify_log(content: str, *, execution: str, exit_code: int | None) -> dict:
    """Fail closed; a stopped run has only an observed stage, not convergence."""
    if type(content) is not str:
        raise TypeError("log content must be text")
    if len(content) > _MAX_LOG_BYTES:
        raise ValueError("log content exceeds the size cap")
    _validate_execution(execution, exit_code)
    phases: list[tuple[str, int]] = []
    resolved_plans: list[dict] = []
    events: list[tuple[str, str, dict]] = []
    incompressible_iter = False
    for line in content.splitlines():
        if "BFS_PHASE_V10" in line:
            phase, iteration, plan = _parse_phase(line)
            phases.append((phase, iteration))
            if len(phases) > _MAX_MARKERS:
                raise ValueError("too many BFS_PHASE_V10 records")
            if plan is not None:
                resolved_plans.append(plan)
            continue
        if "INCOMPRESSIBLE_ITER" in line:
            match = _INCOMPRESSIBLE_ITER.fullmatch(line)
            if match is None:
                raise ValueError(
                    f"malformed or unanchored INCOMPRESSIBLE_ITER record {line[:64]!r}"
                )
            _count(match.group("iter"), _MAX_ITERATION, "nonlinear iteration", 1)
            _count(
                match.group("pressure_iterations"),
                _MAX_LINEAR_ITERATIONS,
                "pressure iterations",
            )
            _count(
                match.group("momentum_iterations"),
                _MAX_LINEAR_ITERATIONS,
                "momentum iterations",
            )
            _count(match.group("worst_cell"), _MAX_COUNT, "worst momentum cell")
            incompressible_iter = True
            continue
        if any(marker in line for marker in _FAILURE_MARKERS):
            events.append(_parse_failure_line(line))
            if len(events) > _MAX_MARKERS:
                raise ValueError("too many failure records")
    result: dict = {
        "schema": "CFDX-BFS-FIRST-BLOCKER/v10",
        "first_blocker": "UNRESOLVED",
        "first_failure_message": None,
        "last_observed_phase": phases[-1][0] if phases else None,
        "phase_marker_count": len(phases),
        "first_resolved_linear_plan": resolved_plans[0] if resolved_plans else None,
        "resolved_linear_plan_observations": len(resolved_plans),
        "observed_nonlinear_iteration": phases[-1][1] if phases else None,
        "linear_evidence": None,
        "proof_status": "NOT_QUALIFIED",
    }
    if events:
        result["first_blocker"], result["first_failure_message"], details = events[0]
        result["linear_evidence"] = details or None
        return result
    if execution == "TIMEOUT_INCOMPLETE":
        last = result["last_observed_phase"]
        stage = {
            "PRESSURE_LINEAR_BEGIN": "PRESSURE_RUNNING_TIMEOUT",
            "COUPLED_LINEAR_BEGIN": "KRYLOV_SCHUR_RUNNING_TIMEOUT",
            "SST_TRANSPORT_BEGIN": "SST_RUNNING_TIMEOUT",
        }.get(last, "UNRESOLVED_SETUP_OR_ASSEMBLY_TIMEOUT")
        result["first_blocker"] = stage
        return result
    if exit_code == 0:
        result["first_blocker"] = "NO_FAILURE_REPORTED_REQUIRES_INDEPENDENT_GATE"
    elif incompressible_iter:
        result["first_blocker"] = "POST_MOMENTUM_NOT_CERTIFIED"
    else:
        result["first_blocker"] = "UNRESOLVED_START_OR_ASSEMBLY"
    return result


def _checked_path(path: object) -> str:
    if isinstance(path, (str, os.PathLike)):
        text = os.fspath(path)
        if type(text) is not str:
            raise ValueError("path must be a text path")
    else:
        raise TypeError("path must be a path")
    if not text or len(text) > _MAX_PATH_CHARS or "\x00" in text:
        raise ValueError("path must be a bounded non-empty path")
    if any(ord(char) < 0x20 or ord(char) == 0x7F for char in text):
        raise ValueError("path must not contain control characters")
    return text


def _read_bounded(path: str, *, follow_symlinks: bool) -> bytes:
    flags = os.O_RDONLY | getattr(os, "O_NONBLOCK", 0)
    if not follow_symlinks:
        flags |= getattr(os, "O_NOFOLLOW", 0)
    try:
        fd = os.open(path, flags)
    except (FileNotFoundError, NotADirectoryError):
        raise
    except OSError as exc:
        raise ValueError(f"cannot open {path}: {exc.strerror or exc}") from None
    try:
        info = os.fstat(fd)
        if not stat.S_ISREG(info.st_mode):
            raise ValueError(f"{path} is not a regular file")
        if info.st_size > _MAX_LOG_BYTES:
            raise ValueError(f"{path} exceeds the {_MAX_LOG_BYTES}-byte cap")
        chunks: list[bytes] = []
        remaining = _MAX_LOG_BYTES + 1
        while remaining > 0:
            chunk = os.read(fd, min(1024 * 1024, remaining))
            if not chunk:
                break
            chunks.append(chunk)
            remaining -= len(chunk)
        data = b"".join(chunks)
        if len(data) > _MAX_LOG_BYTES:
            raise ValueError(f"{path} exceeds the {_MAX_LOG_BYTES}-byte cap")
        return data
    finally:
        os.close(fd)


def _strict_object(pairs: list[tuple[str, object]]) -> dict:
    record: dict = {}
    for key, value in pairs:
        if key in record:
            raise ValueError(f"duplicate JSON key: {key}")
        record[key] = value
    return record


def _reject_constant(name: str) -> object:
    raise ValueError(f"non-finite JSON constant: {name}")


def _sha256_or_none(value: object, label: str) -> str | None:
    if value is None:
        return None
    if type(value) is not str or _SHA256.fullmatch(value) is None:
        raise ValueError(f"{label} must be a lowercase sha256 hex digest or null")
    return value


def _diagnose_campaign(path: Path) -> tuple[dict, list[str]]:
    campaign_path = _checked_path(path)
    raw = _read_bounded(campaign_path, follow_symlinks=True)
    try:
        campaign = json.loads(
            raw.decode("utf-8"),
            object_pairs_hook=_strict_object,
            parse_constant=_reject_constant,
        )
    except (UnicodeDecodeError, json.JSONDecodeError) as exc:
        raise ValueError(f"invalid campaign JSON: {exc}") from None
    if type(campaign) is not dict or type(campaign.get("cases")) is not list:
        raise ValueError("campaign record must carry a cases list")
    cases = []
    protected = [campaign_path]
    seen: set[str] = set()
    for item in campaign["cases"]:
        if type(item) is not dict:
            raise ValueError("campaign case must be an object")
        name = item.get("case")
        if type(name) is not str or _CASE_NAME.fullmatch(name) is None:
            raise ValueError(f"invalid campaign case name: {name!r}")
        if name in seen:
            raise ValueError(f"duplicate campaign case: {name}")
        seen.add(name)
        if not name.startswith("bfs_"):
            continue
        if len(name) == len("bfs_"):
            raise ValueError("BFS campaign case has no variant")
        for key in (
            "log",
            "execution",
            "exit_code",
            "wall_seconds",
            "mesh_sha256",
            "binary_sha256",
            "bfs_v8_gate",
        ):
            if key not in item:
                raise ValueError(f"BFS campaign case {name} is missing {key}")
        _validate_execution(item["execution"], item["exit_code"])
        wall = item["wall_seconds"]
        if wall is not None and (
            type(wall) not in (int, float)
            or not math.isfinite(wall)
            or not 0 <= wall <= _MAX_WALL_SECONDS
        ):
            raise ValueError(f"invalid wall_seconds for {name}: {wall!r}")
        mesh_sha = _sha256_or_none(item["mesh_sha256"], "mesh_sha256")
        binary_sha = _sha256_or_none(item["binary_sha256"], "binary_sha256")
        gate = item["bfs_v8_gate"]
        if type(gate) is not dict or type(gate.get("nonlinear_v8_proven")) is not bool:
            raise ValueError(
                f"bfs_v8_gate.nonlinear_v8_proven for {name} must be a boolean"
            )
        log_path = _checked_path(item["log"])
        protected.append(log_path)
        try:
            contents = _read_bounded(log_path, follow_symlinks=False)
        except (FileNotFoundError, NotADirectoryError):
            contents = None
        if contents is None:
            diagnostic = {
                "first_blocker": "LOG_MISSING",
                "proof_status": "NOT_QUALIFIED",
            }
            sha = None
        else:
            sha = hashlib.sha256(contents).hexdigest()
            diagnostic = classify_log(
                contents.decode("utf-8", "replace"),
                execution=item["execution"],
                exit_code=item["exit_code"],
            )
        cases.append(
            {
                "case": name,
                "execution": item["execution"],
                "exit_code": item["exit_code"],
                "wall_seconds": wall,
                "case_hdf5_sha256": mesh_sha,
                "binary_sha256": binary_sha,
                "log_sha256": sha,
                "nonlinear_v8_proven": gate["nonlinear_v8_proven"],
                "independent_observation": diagnostic,
            }
        )
    record = {
        "schema": "CFDX-BFS-DIAGNOSTIC-MATRIX/v10",
        "physical_qualification": "NOT_EVALUATED",
        "cases": cases,
    }
    return record, protected


def diagnose_campaign(path: Path) -> dict:
    record, _protected = _diagnose_campaign(path)
    return record


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--campaign", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    try:
        args = parser.parse_args(argv)
    except SystemExit as exc:  # argparse already printed usage/help
        return exc.code if type(exc.code) is int else 2
    try:
        record, protected = _diagnose_campaign(args.campaign)
        rendered = json.dumps(record, indent=2, allow_nan=False) + "\n"
        output_path = _checked_path(args.output)
        for protected_path in (*protected, __file__):
            try:
                same = os.path.samefile(output_path, protected_path)
            except OSError:
                same = os.path.realpath(output_path) == os.path.realpath(protected_path)
            if same:
                raise ValueError("output would overwrite an input or the script")
        if os.path.islink(output_path) or (
            os.path.lexists(output_path) and not os.path.isfile(output_path)
        ):
            raise ValueError("output is not a regular file")
        parent = Path(output_path).parent
        parent.mkdir(parents=True, exist_ok=True)
        fd, temporary = tempfile.mkstemp(
            dir=parent, prefix=".diagnose_bfs_failure_v10-", suffix=".tmp"
        )
        try:
            with os.fdopen(fd, "w", encoding="utf-8") as stream:
                stream.write(rendered)
            mode = (
                stat.S_IMODE(os.stat(output_path).st_mode)
                if os.path.exists(output_path)
                else 0o644
            )
            os.chmod(temporary, mode)
            os.replace(temporary, output_path)
        except BaseException:
            try:
                os.unlink(temporary)
            except OSError:
                pass
            raise
        for item in record["cases"]:
            print(
                item["case"],
                item["execution"],
                item["independent_observation"]["first_blocker"],
            )
    except BrokenPipeError:
        return 2
    except (TypeError, ValueError, OSError) as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 2
    return (
        0
        if record["cases"] and all(x["nonlinear_v8_proven"] for x in record["cases"])
        else 2
    )


if __name__ == "__main__":
    raise SystemExit(main())
