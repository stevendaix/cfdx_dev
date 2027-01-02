"""V47 read-only fail-closed trial/rollback evidence (never a BFS qualification).

Only exact producer records are counted, in producer order per attempt:
COUPLED_COMPOSITE_TRIAL_V47, then GLOBAL_JOINT_V13 (iteration > 1; its
failed_equation is empty when accepted, one of the six equation names when
rejected), GLOBAL_CONTRACTION_TRIAL_V14, GLOBAL_NONLINEAR_V8 (COUPLED
method=5) and, for the accepted attempt only,
GLOBAL_NONLINEAR_COMMITTED_V13.  A rejected attempt ends at its rejecting
gate; the next trial is retry+1.  The V8/V13 merit also maxes the unprinted
U_global component, so it may exceed every printed component but must never
hide one.  Terminal evidence is exactly one ``Converged NO Iterations N``
line (N = committed steps) or one anchored production-error line, never
both, with no evidence record after either.  Beta is the geometric
shrink**retry step, except retry 3 after three joint rejections, where the
producer's safeguarded quadratic proposal (when valid) is labelled
search_kind=quadratic and must be used.
"""

from __future__ import annotations

import argparse
import json
import math
import os
import re
import stat
import sys
from pathlib import Path
from typing import Any

MAX_LOG_BYTES = 64 * 1024 * 1024
MAX_LINE_CHARS = 1024 * 1024
MAX_RECORDS = 1_000_000
MAX_PATH_CHARS = 4096
MAX_ITERATION = 10_000_000
_PRINT_SLACK = 2e-5
_COMPONENTS = ("U", "p_continuity", "k", "omega", "nut_closure")
_SCHUR_MODELS = ("block_local", "pcd", "lsc", "bfbt", "simple", "simplec")
_FAILED_EQUATIONS = (
    "U_component",
    "p_continuity",
    "k",
    "omega",
    "nu_t_closure",
    "U_global",
)
_TRIAL_KEYS = (
    "iteration",
    "retry",
    "beta",
    "search_kind",
    "carrier_linear_candidate_certified",
    "damped_linear_solution_certified",
    "flux_rederived",
    "sst_transport_pending",
    "physical_qualified",
    "committed",
)
_JOINT_KEYS = ("iteration", "growth", "accepted", "failed_equation", "qualified")
_V14_KEYS = ("iteration", "baseline", "old", "new", "ratio", "allowed", "qualified")
_V8_KEYS = (
    "iteration",
    "schur",
    "method",
    *_COMPONENTS,
    "merit",
    "accepted",
    "v83_progress_only",
    "qualified",
)
_COMMIT_KEYS = ("iteration", *_COMPONENTS, "merit", "converged", "qualified")
_MARKERS = {
    "COUPLED_COMPOSITE_TRIAL_V47": _TRIAL_KEYS,
    "GLOBAL_JOINT_V13": _JOINT_KEYS,
    "GLOBAL_CONTRACTION_TRIAL_V14": _V14_KEYS,
    "GLOBAL_NONLINEAR_V8": _V8_KEYS,
    "GLOBAL_NONLINEAR_COMMITTED_V13": _COMMIT_KEYS,
}
_INT_RE = re.compile(r"(?:0|[1-9][0-9]*)\Z")
_FLOAT_RE = re.compile(r"-?(?:0|[1-9][0-9]*)(?:\.[0-9]+)?(?:[eE][+-]?[0-9]+)?\Z")
_SUMMARY_RE = re.compile(r"Converged (YES|NO) Iterations (0|[1-9][0-9]*)\Z")
_ERROR_PREFIX = "CFDX production solver error: "


def _parse_record(line: str, marker: str, keys: tuple[str, ...]) -> dict[str, str]:
    parts = line.split(" ")
    if len(parts) != len(keys) + 1 or parts[0] != marker:
        raise ValueError("incomplete V47 evidence record")
    raw: dict[str, str] = {}
    for piece, key in zip(parts[1:], keys, strict=True):
        name, separator, value = piece.partition("=")
        # Only the joint failed_equation may be empty (accepted trial).
        if (
            separator != "="
            or name != key
            or "=" in value
            or (not value and key != "failed_equation")
        ):
            raise ValueError("incomplete V47 evidence record")
        raw[key] = value
    return raw


def _int_token(token: str, key: str, low: int, high: int) -> int:
    if len(token) > 16 or _INT_RE.fullmatch(token) is None:
        raise ValueError(f"invalid {key} in V47 evidence")
    value = int(token)
    if not low <= value <= high:
        raise ValueError(f"invalid {key} in V47 evidence")
    return value


def _float_token(token: str, key: str) -> float:
    if len(token) > 40 or _FLOAT_RE.fullmatch(token) is None:
        raise ValueError(f"invalid {key} in V47 evidence")
    value = float(token)
    if not math.isfinite(value):
        raise ValueError(f"nonfinite {key} in V47 evidence")
    if value == 0.0 and any(char in "123456789" for char in token):
        raise ValueError(f"underflowing {key} in V47 evidence")
    if value < 0 or (value == 0.0 and token.startswith("-")):
        raise ValueError(f"invalid {key} in V47 evidence")
    return value + 0.0


def _close(observed: float, expected: float) -> bool:
    return abs(observed - expected) <= max(1e-12, _PRINT_SLACK * abs(expected))


def _quadratic_proposal(samples: list[float], shrink: float) -> float | None:
    """Producer CoupledCompositeSearchV47 proposal, or None if geometric."""
    x0, x1, x2 = 1.0, shrink, shrink * shrink
    y0, y1, y2 = samples
    slope01 = (y0 - y1) / (x0 - x1)
    slope12 = (y1 - y2) / (x1 - x2)
    a = (slope01 - slope12) / (x0 - x2)
    b = slope01 - a * (x0 + x1)
    if not math.isfinite(a) or not math.isfinite(b) or not a > 0:
        return None
    proposal = -b / (2 * a)
    margin = 0.10 * (x1 - x2)
    if (
        not math.isfinite(proposal)
        or proposal <= x2 + margin
        or proposal >= x1 - margin
    ):
        return None
    return proposal


def audit(
    text: str,
    *,
    shrink: float = 0.5,
    expected_first_beta: float = 1.0,
    require_deep_retry: bool = False,
    require_complete_log: bool = False,
) -> dict[str, Any]:
    if type(require_deep_retry) is not bool or type(require_complete_log) is not bool:
        raise ValueError("invalid require flag argument")
    if (
        type(shrink) not in (int, float)
        or not math.isfinite(shrink)
        or not 0 < shrink < 1
    ):
        raise ValueError("invalid shrink")
    shrink = float(shrink)
    # The producer's first trial beta is shrink**0 = 1 exactly; any other
    # expectation (including NaN, which used to disable the beta check)
    # is not producer evidence.
    if (
        type(expected_first_beta) not in (int, float)
        or not math.isfinite(expected_first_beta)
        or expected_first_beta != 1.0
    ):
        raise ValueError("invalid expected_first_beta")
    if type(text) is not str:
        raise ValueError("invalid V47 log argument")
    if len(text) > MAX_LOG_BYTES or "\x00" in text or "\r" in text:
        raise ValueError("V47 log is oversized or holds NUL/CR bytes")
    lines = text.split("\n")
    if len(lines) > 4 * MAX_RECORDS + 1 or any(
        len(line) > MAX_LINE_CHARS for line in lines
    ):
        raise ValueError("V47 log holds too many or overlong lines")

    commits = 0
    previous_merit: float | None = None
    trial_counts: dict[int, int] = {}
    total_trials = 0
    quadratic_proposals = 0
    deepest_retry = 0
    schur: str | None = None
    samples: list[float] = []  # joint-rejection growths, current iteration
    attempt: dict[str, Any] | None = None
    finished: str | None = None  # "terminal" or "error"
    terminal_iterations: int | None = None
    records = 0

    for line in lines:
        if line.startswith(_ERROR_PREFIX):
            if finished is not None or not line[len(_ERROR_PREFIX) :].strip():
                raise ValueError("invalid production error evidence")
            finished = "error"
            continue
        if "CFDX production solver error:" in line:
            raise ValueError("unanchored production error evidence")
        summary = _SUMMARY_RE.fullmatch(line)
        if summary is not None or "Converged " in line:
            if summary is None or finished is not None:
                raise ValueError("invalid execution summary evidence")
            if summary.group(1) != "NO":
                raise ValueError("unverified physical convergence claim")
            finished = "terminal"
            terminal_iterations = _int_token(
                summary.group(2), "iterations", 0, MAX_ITERATION
            )
            continue
        marker = next((name for name in _MARKERS if name in line), None)
        if marker is None:
            continue
        if finished is not None:
            raise ValueError("evidence record after terminal evidence")
        if not line.startswith(marker + " "):
            raise ValueError("unanchored V47 evidence")
        records += 1
        if records > MAX_RECORDS:
            raise ValueError("too many V47 evidence records")
        raw = _parse_record(line, marker, _MARKERS[marker])
        iteration = _int_token(raw["iteration"], "iteration", 1, MAX_ITERATION)
        current = commits + 1

        if marker == "COUPLED_COMPOSITE_TRIAL_V47":
            if iteration != current:
                raise ValueError("V47 trial out of producer order")
            if (
                attempt is not None
                and attempt.get("v14_allowed")
                and "v8" not in attempt
            ):
                raise ValueError("V14-allowed attempt without its V8 record")
            retry = _int_token(raw["retry"], "retry", 0, 12)
            if retry != trial_counts.get(iteration, 0):
                raise ValueError("noncontiguous V47 trial history")
            if (
                raw["carrier_linear_candidate_certified"] != "1"
                or raw["damped_linear_solution_certified"] != "0"
                or raw["flux_rederived"] != "1"
                or raw["sst_transport_pending"] != "1"
                or raw["physical_qualified"] != "0"
                or raw["committed"] != "0"
            ):
                raise ValueError("V47 claimed unsupported state certification")
            beta = _float_token(raw["beta"], "beta")
            geometric = shrink**retry
            if geometric < 1e-8:
                raise ValueError("V47 trial beta below producer safety floor")
            expected = geometric
            expected_kind = "geometric"
            if retry == 3 and len(samples) == 3:
                proposal = _quadratic_proposal(samples, shrink)
                if proposal is not None and abs(proposal - geometric) > 1e-13:
                    expected = proposal
                    expected_kind = "quadratic"
            if raw["search_kind"] != expected_kind:
                raise ValueError("V47 search kind contradicts step selection")
            if (
                beta > 1.0
                or beta < 1e-8 * (1 - _PRINT_SLACK)
                or not _close(beta, expected)
            ):
                raise ValueError("V47 beta violates physical-trial step selection")
            if expected_kind == "quadratic":
                quadratic_proposals += 1
            trial_counts[iteration] = retry + 1
            total_trials += 1
            deepest_retry = max(deepest_retry, retry)
            attempt = {"iteration": iteration, "retry": retry, "beta": beta}
            continue

        if attempt is None or iteration != current:
            raise ValueError("V47 evidence without its trial or out of order")

        if marker == "GLOBAL_JOINT_V13":
            if iteration == 1 or "joint" in attempt:
                raise ValueError("duplicate or first-iteration joint evidence")
            if raw["qualified"] != "0" or raw["accepted"] not in ("0", "1"):
                raise ValueError("invalid joint acceptance evidence")
            growth = _float_token(raw["growth"], "growth")
            accepted = raw["accepted"] == "1"
            if accepted:
                if raw["failed_equation"] or growth > 1.20 * (1 + _PRINT_SLACK):
                    raise ValueError("joint acceptance contradicts growth envelope")
            else:
                if raw["failed_equation"] not in _FAILED_EQUATIONS or (
                    growth <= 1.20 * (1 - _PRINT_SLACK)
                ):
                    raise ValueError("joint rejection contradicts growth envelope")
                if len(samples) < 3:
                    samples.append(growth)
            attempt["joint"] = accepted
        elif marker == "GLOBAL_CONTRACTION_TRIAL_V14":
            if "v14" in attempt or attempt.get("joint") is False:
                raise ValueError("V14 evidence after joint rejection or duplicate")
            if raw["qualified"] != "0" or raw["baseline"] not in ("0", "1"):
                raise ValueError("invalid V14 evidence")
            if raw["allowed"] not in ("0", "1"):
                raise ValueError("invalid V14 evidence")
            baseline = raw["baseline"] == "1"
            old = _float_token(raw["old"], "old")
            new = _float_token(raw["new"], "new")
            ratio = _float_token(raw["ratio"], "ratio")
            allowed = raw["allowed"] == "1"
            if baseline:
                if old != 0.0 or ratio != 0.0 or not allowed:
                    raise ValueError("V14 baseline record is incoherent")
            else:
                if previous_merit is None or not _close(old, previous_merit):
                    raise ValueError("V14 old merit is not the committed merit")
                if old > 0 and not _close(ratio, new / old):
                    raise ValueError("V14 ratio contradicts old/new merits")
                if allowed and ratio > 0.995 * (1 + _PRINT_SLACK):
                    raise ValueError("V14 allowed a non-contracting merit")
                if not allowed and ratio < 0.995 * (1 - _PRINT_SLACK):
                    raise ValueError("V14 rejected a contracting merit")
            attempt["v14"] = True
            attempt["v14_allowed"] = allowed
            attempt["v14_baseline"] = baseline
            attempt["v14_new"] = new
        elif marker == "GLOBAL_NONLINEAR_V8":
            if "v8" in attempt or not attempt.get("v14_allowed"):
                raise ValueError("V8 evidence without allowed V14 or duplicate")
            if raw["schur"] not in _SCHUR_MODELS or raw["method"] != "5":
                raise ValueError("V8 evidence is not from the COUPLED producer")
            if schur is None:
                schur = raw["schur"]
            elif raw["schur"] != schur:
                raise ValueError("V8 Schur model changed within the log")
            if (
                raw["accepted"] != "0"
                or raw["v83_progress_only"] not in ("0", "1")
                or raw["qualified"] != "0"
            ):
                raise ValueError("V8 claimed unsupported state certification")
            components = {key: _float_token(raw[key], key) for key in _COMPONENTS}
            merit = _float_token(raw["merit"], "merit")
            if merit + 1e-12 < (1 - 1e-5) * max(components.values()):
                raise ValueError("V8 merit hides a physical component")
            if not _close(merit, attempt["v14_new"]):
                raise ValueError("V14/V8 merit disagreement")
            attempt["v8"] = components
            attempt["v8_merit"] = merit
        else:  # GLOBAL_NONLINEAR_COMMITTED_V13
            if "v8" not in attempt:
                raise ValueError("committed state without independent V8 evidence")
            if (
                iteration > 1
                and not attempt.get("v14_baseline")
                and attempt.get("joint") is not True
            ):
                raise ValueError("missing V13 accepted trial for committed state")
            if iteration == 1 and not attempt.get("v14_baseline"):
                raise ValueError("first committed state is not the V14 baseline")
            if raw["converged"] != "0" or raw["qualified"] != "0":
                raise ValueError("committed state claimed convergence/qualification")
            components = {key: _float_token(raw[key], key) for key in _COMPONENTS}
            merit = _float_token(raw["merit"], "merit")
            if merit + 1e-12 < (1 - 1e-5) * max(components.values()):
                raise ValueError("global merit hides a physical component")
            for key in _COMPONENTS:
                if not _close(components[key], attempt["v8"][key]):
                    raise ValueError("V8/V13 physical component disagreement")
            if not _close(merit, attempt["v8_merit"]):
                raise ValueError("V8/V13 merit disagreement")
            commits += 1
            previous_merit = merit
            attempt = None
            samples = []

    if not total_trials:
        raise ValueError("no V47 carrier trials in production log")
    if not commits:
        raise ValueError("no committed physical state")
    if attempt is not None and attempt.get("v14_allowed") and "v8" not in attempt:
        raise ValueError("V14-allowed attempt without its V8 record")
    if finished == "terminal" and (
        attempt is not None or terminal_iterations != commits
    ):
        raise ValueError("termination count disagrees with committed states")
    if require_complete_log and finished != "terminal":
        raise ValueError("missing explicit non-converged production termination")
    if require_deep_retry and deepest_retry < 4 and not quadratic_proposals:
        raise ValueError("insufficient backtracking or interpolated evidence")
    return {
        "status": "ABORTED_UNQUALIFIED"
        if finished == "error"
        else "INCOMPLETE_UNQUALIFIED",
        "physical_converged": False,
        "committed_outer_steps": commits,
        "total_trial_steps": total_trials,
        "quadratic_proposals": quadratic_proposals,
        "deepest_retry": deepest_retry,
        "last_committed_merit": previous_merit,
        "trial_counts": {str(i): n for i, n in trial_counts.items()},
        "note": "V14 physical merit contract; no physical BFS certificate",
    }


def _clean_path(value: object, label: str) -> Path:
    if type(value) is str:
        text = value
    elif isinstance(value, os.PathLike):
        text = os.fspath(value)
        if type(text) is not str:
            raise ValueError(f"{label}: invalid path")
    else:
        raise ValueError(f"{label}: invalid path")
    if not text or len(text) > MAX_PATH_CHARS:
        raise ValueError(f"{label}: invalid path")
    if any(ord(char) < 32 or ord(char) == 127 for char in text):
        raise ValueError(f"{label}: invalid path")
    return Path(text)


def _read_log(path: Path) -> str:
    try:
        info = path.lstat()
    except OSError as exc:
        raise ValueError("missing or empty CFDX production log") from exc
    if stat.S_ISLNK(info.st_mode) or not stat.S_ISREG(info.st_mode) or not info.st_size:
        raise ValueError("missing or empty CFDX production log")
    if info.st_size > MAX_LOG_BYTES:
        raise ValueError(f"production log exceeds the {MAX_LOG_BYTES}-byte bound")
    descriptor = os.open(path, os.O_RDONLY | os.O_NOFOLLOW | os.O_NONBLOCK)
    chunks: list[bytes] = []
    total = 0
    try:
        opened = os.fstat(descriptor)
        if not stat.S_ISREG(opened.st_mode) or opened.st_size > MAX_LOG_BYTES:
            raise ValueError("production log must be a bounded regular file")
        while True:
            chunk = os.read(descriptor, min(1024 * 1024, MAX_LOG_BYTES + 1 - total))
            if not chunk:
                break
            total += len(chunk)
            if total > MAX_LOG_BYTES:
                raise ValueError("production log exceeds the size bound")
            chunks.append(chunk)
    finally:
        os.close(descriptor)
    if not total:
        raise ValueError("missing or empty CFDX production log")
    try:
        return b"".join(chunks).decode("utf-8")
    except UnicodeDecodeError as exc:
        raise ValueError("production log is not UTF-8 text") from exc


def _check_ancestors(path: Path, label: str) -> None:
    absolute = path if path.is_absolute() else Path.cwd() / path
    current = Path(absolute.anchor)
    for part in absolute.parts[1:-1]:
        current = current / part
        try:
            info = current.lstat()
        except FileNotFoundError:
            return
        except OSError as exc:
            raise ValueError(f"{label}: ancestor is not accessible") from exc
        if stat.S_ISLNK(info.st_mode) or not stat.S_ISDIR(info.st_mode):
            raise ValueError(f"{label}: ancestor must be a real directory")


def _write_output(path: Path, log_path: Path, data: str) -> None:
    if os.path.abspath(path) == os.path.abspath(log_path):
        raise ValueError("output must not overwrite the input log")
    try:
        log_info = log_path.lstat()
    except OSError as exc:
        raise ValueError("missing or empty CFDX production log") from exc
    if os.path.lexists(path):
        try:
            out_info = path.lstat()
        except OSError:
            out_info = None
        if out_info is not None and (out_info.st_dev, out_info.st_ino) == (
            log_info.st_dev,
            log_info.st_ino,
        ):
            raise ValueError("output must not overwrite the input log")
        raise ValueError("output already exists; refusing to overwrite")
    _check_ancestors(path, "output")
    path.parent.mkdir(parents=True, exist_ok=True)
    _check_ancestors(path, "output")
    if os.path.lexists(path):
        raise ValueError("output already exists; refusing to overwrite")
    temporary = path.parent / f".{path.name}.tmp-{os.getpid()}"
    descriptor = os.open(
        temporary, os.O_WRONLY | os.O_CREAT | os.O_EXCL | os.O_NOFOLLOW, 0o644
    )
    try:
        with os.fdopen(descriptor, "w", encoding="utf-8") as stream:
            stream.write(data)
            stream.flush()
            os.fsync(stream.fileno())
        os.link(temporary, path, follow_symlinks=False)
    finally:
        try:
            temporary.unlink()
        except OSError:
            pass


class _Parser(argparse.ArgumentParser):
    def error(self, message: str) -> None:
        raise ValueError(message)


def main(argv: list[str] | tuple[str, ...] | None = None) -> int:
    if argv is not None and (
        type(argv) not in (list, tuple) or not all(type(item) is str for item in argv)
    ):
        print("V47_COMPOSITE_ERROR: invalid argument list", file=sys.stderr)
        return 2
    tokens = list(sys.argv[1:] if argv is None else argv)
    parser = _Parser(description=__doc__, allow_abbrev=False)
    parser.add_argument("--log", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--require-deep-retry", action="store_true")
    parser.add_argument("--require-complete-log", action="store_true")
    try:
        seen: set[str] = set()
        for token in tokens:
            name = token.split("=", 1)[0]
            if name.startswith("--"):
                if name in seen:
                    raise ValueError(f"duplicate option {name}")
                seen.add(name)
        args = parser.parse_args(tokens)
        log_path = _clean_path(args.log, "log")
        output_path = _clean_path(args.output, "output")
        result = audit(
            _read_log(log_path),
            require_deep_retry=args.require_deep_retry,
            require_complete_log=args.require_complete_log,
        )
        payload = json.dumps(result, indent=2, sort_keys=True, allow_nan=False) + "\n"
        _write_output(output_path, log_path, payload)
    except SystemExit as exc:  # --help
        return int(exc.code or 0)
    except (ValueError, OSError) as exc:
        print(f"V47_COMPOSITE_ERROR: {exc}", file=sys.stderr)
        return 2
    print(json.dumps(result, sort_keys=True, allow_nan=False))
    return 0


if __name__ == "__main__":
    sys.exit(main())
