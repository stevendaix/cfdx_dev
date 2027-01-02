"""Fail-closed forensic verifier for the experimental V48 Rhie-Chow path.

No SST internal certificate or V13/V14 commit by itself qualifies Driver-Seegmiller.
This parser deliberately never promotes a path-dependent homotopy result to
physical qualification without a separate state-only F(X) oracle.

Only exact producer records are counted, in producer order per attempt:
COUPLED_COMPOSITE_TRIAL_V47, then (iteration > 1, once a committed rAU
exists) COUPLED_RAU_HOMOTOPY_V48 and, for retry >= 1 (beta < 1),
COUPLED_NATIVE_FLUX_GAP_V48.  A rejected attempt is closed by the exact
``CFDX nonlinear iteration N rejected; retry=R ...`` line before the next
trial; that also covers attempts rejected before the V47 record (coupled
linear failure) or between trial and homotopy (previous-identity failure,
which throws before the homotopy record is printed).  Only the accepted
attempt is followed by GLOBAL_NONLINEAR_COMMITTED_V13.  The committed
merit also maxes the unprinted U_global component, so it may exceed every
printed component but must never hide one; merit monotonicity is V14's
contract (a baseline reset on operator change may commit a
non-contracting merit) and is not rechecked here.  Terminal evidence is
exactly one ``Converged YES|NO Iterations N`` line (N = committed steps)
or one anchored production-error line, never both, with no evidence
record after either.  Beta is 1 at retry 0 and in [1e-8, 1) afterwards,
labelled quadratic only at retry 3.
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
_HOMOTOPY_KEYS = (
    "iteration",
    "retry",
    "beta",
    "previous_identity_l1",
    "previous_identity_linf",
    "effective_rAU_rederived",
    "exact_physical_residual_oracle",
    "committed",
    "qualified",
)
_NATIVE_KEYS = (
    "iteration",
    "retry",
    "beta",
    "relative_l1",
    "absolute_linf",
    "worst_face",
    "native_operator_qualified",
    "committed",
)
_COMMIT_KEYS = ("iteration", *_COMPONENTS, "merit", "converged", "qualified")
_MARKERS = {
    "COUPLED_COMPOSITE_TRIAL_V47": _TRIAL_KEYS,
    "COUPLED_RAU_HOMOTOPY_V48": _HOMOTOPY_KEYS,
    "COUPLED_NATIVE_FLUX_GAP_V48": _NATIVE_KEYS,
    "GLOBAL_NONLINEAR_COMMITTED_V13": _COMMIT_KEYS,
}
_INT_RE = re.compile(r"(?:0|[1-9][0-9]*)\Z")
_FLOAT_RE = re.compile(r"-?(?:0|[1-9][0-9]*)(?:\.[0-9]+)?(?:[eE][+-]?[0-9]+)?\Z")
_SUMMARY_RE = re.compile(r"Converged (YES|NO) Iterations (0|[1-9][0-9]*)\Z")
_REJECTED_RE = re.compile(
    r"CFDX nonlinear iteration (0|[1-9][0-9]*) rejected; "
    r"retry=(0|[1-9][0-9]*) alpha_u=(\S+) alpha_p=(\S+) reason=(.+)\Z"
)
_ERROR_PREFIX = "CFDX production solver error: "


def _parse_record(line: str, marker: str, keys: tuple[str, ...]) -> dict[str, str]:
    parts = line.split(" ")
    if len(parts) != len(keys) + 1 or parts[0] != marker:
        raise ValueError("incomplete V48 evidence record")
    raw: dict[str, str] = {}
    for piece, key in zip(parts[1:], keys, strict=True):
        name, separator, value = piece.partition("=")
        if separator != "=" or name != key or "=" in value or not value:
            raise ValueError("incomplete V48 evidence record")
        raw[key] = value
    return raw


def _int_token(token: str, key: str, low: int, high: int) -> int:
    if len(token) > 16 or _INT_RE.fullmatch(token) is None:
        raise ValueError(f"invalid {key} in V48 evidence")
    value = int(token)
    if not low <= value <= high:
        raise ValueError(f"invalid {key} in V48 evidence")
    return value


def _float_token(token: str, key: str) -> float:
    if len(token) > 40 or _FLOAT_RE.fullmatch(token) is None:
        raise ValueError(f"invalid {key} in V48 evidence")
    value = float(token)
    if not math.isfinite(value):
        raise ValueError(f"nonfinite {key} in V48 evidence")
    if value == 0.0 and any(char in "123456789" for char in token):
        raise ValueError(f"underflowing {key} in V48 evidence")
    if value < 0 or (value == 0.0 and token.startswith("-")):
        raise ValueError(f"invalid {key} in V48 evidence")
    return value + 0.0


def _close(observed: float, expected: float) -> bool:
    return abs(observed - expected) <= max(1e-12, _PRINT_SLACK * abs(expected))


def inspect(log: str, min_commits: int = 1) -> dict[str, Any]:
    if type(min_commits) is not int or not 1 <= min_commits <= MAX_ITERATION:
        raise ValueError("invalid min_commits argument")
    if type(log) is not str:
        raise ValueError("invalid V48 log argument")
    if len(log) > MAX_LOG_BYTES or "\x00" in log or "\r" in log:
        raise ValueError("V48 log is oversized or holds NUL/CR bytes")
    lines = log.split("\n")
    if len(lines) > 4 * MAX_RECORDS + 1 or any(
        len(line) > MAX_LINE_CHARS for line in lines
    ):
        raise ValueError("V48 log holds too many or overlong lines")

    commits = 0
    trials = 0
    homotopy_trials = 0
    native_samples = 0
    partial_beta_attempts = 0
    last: dict[str, Any] | None = None
    # Attempt state for the current (uncommitted) iteration: the retry the
    # next trial record must carry, and the pending attempt's stage
    # ("trial", "homotopy" or "native") once its V47 record was seen.
    next_retry = 0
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
            finished = "terminal"
            terminal_iterations = _int_token(
                summary.group(2), "iterations", 0, MAX_ITERATION
            )
            continue
        if line.startswith("CFDX nonlinear iteration "):
            rejected = _REJECTED_RE.fullmatch(line)
            if rejected is None or finished is not None:
                raise ValueError("invalid nonlinear rejection evidence")
            iteration = _int_token(rejected.group(1), "iteration", 1, MAX_ITERATION)
            retry = _int_token(rejected.group(2), "retry", 1, 12)
            _float_token(rejected.group(3), "alpha_u")
            _float_token(rejected.group(4), "alpha_p")
            if iteration != commits + 1 or retry != next_retry + 1:
                raise ValueError("nonlinear rejection out of producer order")
            # Closes the pending attempt, or an attempt rejected before
            # its V47 record was ever printed.
            attempt = None
            next_retry = retry
            continue
        marker = next((name for name in _MARKERS if name in line), None)
        if marker is None:
            continue
        if finished is not None:
            raise ValueError("evidence record after terminal evidence")
        if not line.startswith(marker + " "):
            raise ValueError("unanchored V48 evidence")
        records += 1
        if records > MAX_RECORDS:
            raise ValueError("too many V48 evidence records")
        raw = _parse_record(line, marker, _MARKERS[marker])
        iteration = _int_token(raw["iteration"], "iteration", 1, MAX_ITERATION)
        current = commits + 1

        if marker == "COUPLED_COMPOSITE_TRIAL_V47":
            if iteration != current or attempt is not None:
                raise ValueError("V47 trial out of producer order")
            retry = _int_token(raw["retry"], "retry", 0, 12)
            if retry != next_retry:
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
            if retry == 0:
                if not _close(beta, 1.0) or beta > 1.0:
                    raise ValueError("first V47 trial beta is not the full step")
            elif beta >= 1.0 or beta < 1e-8 * (1 - _PRINT_SLACK):
                raise ValueError("V47 retry beta outside producer step bounds")
            if raw["search_kind"] not in ("geometric", "quadratic") or (
                raw["search_kind"] == "quadratic" and retry != 3
            ):
                raise ValueError("V47 search kind contradicts step selection")
            trials += 1
            attempt = {"retry": retry, "beta": beta, "stage": "trial"}
            continue

        if attempt is None or iteration != current:
            raise ValueError("V48 evidence without its trial or out of order")
        retry = attempt["retry"]
        if marker != "GLOBAL_NONLINEAR_COMMITTED_V13":
            if _int_token(raw["retry"], "retry", 0, 12) != retry:
                raise ValueError("V47 and V48 attempt identity mismatch")
            if not _close(_float_token(raw["beta"], "beta"), attempt["beta"]):
                raise ValueError("V47 and V48 attempt beta mismatch")

        if marker == "COUPLED_RAU_HOMOTOPY_V48":
            if iteration == 1 or attempt["stage"] != "trial":
                raise ValueError("duplicate or first-iteration homotopy evidence")
            identity_l1 = _float_token(raw["previous_identity_l1"], "identity_l1")
            _float_token(raw["previous_identity_linf"], "identity_linf")
            # The producer throws before printing when the identity is
            # lost, so a printed record never exceeds its 1e-10 bound
            # (up to print rounding).  The linf bound is relative to the
            # unprinted reference flux and cannot be rechecked here.
            if identity_l1 > 1e-10 * (1 + _PRINT_SLACK):
                raise ValueError("previous committed RC flux identity broken")
            if (
                raw["effective_rAU_rederived"] != "1"
                or raw["exact_physical_residual_oracle"] != "0"
                or raw["committed"] != "0"
                or raw["qualified"] != "0"
            ):
                raise ValueError("V48 operator provenance missing")
            homotopy_trials += 1
            if retry >= 1:
                partial_beta_attempts += 1
            attempt["stage"] = "homotopy"
        elif marker == "COUPLED_NATIVE_FLUX_GAP_V48":
            if attempt["stage"] != "homotopy" or retry == 0:
                raise ValueError("native gap without partial-beta homotopy trial")
            _float_token(raw["relative_l1"], "relative_l1")
            _float_token(raw["absolute_linf"], "absolute_linf")
            _int_token(raw["worst_face"], "worst_face", 0, 10**15)
            if raw["native_operator_qualified"] != "0" or raw["committed"] != "0":
                raise ValueError("homotopy native operator promoted without oracle")
            native_samples += 1
            attempt["stage"] = "native"
        else:  # GLOBAL_NONLINEAR_COMMITTED_V13
            complete = attempt["stage"] == (
                "trial" if iteration == 1 else "native" if retry >= 1 else "homotopy"
            )
            if not complete:
                raise ValueError("committed state without complete V48 evidence")
            if raw["converged"] not in ("0", "1") or raw["qualified"] != "0":
                raise ValueError(
                    "experimental homotopy cannot claim physical qualification"
                )
            components = [_float_token(raw[key], key) for key in _COMPONENTS]
            merit = _float_token(raw["merit"], "merit")
            if merit + 1e-12 < (1 - 1e-5) * max(components):
                raise ValueError("global merit hides a physical component")
            commits += 1
            last = {
                "iteration": iteration,
                "merit": merit,
                "converged_flag": raw["converged"],
                "continuity": components[1],
            }
            attempt = None
            next_retry = 0

    if not trials or not homotopy_trials or not commits:
        raise ValueError(
            "missing V48 trials, V47 carrier trials or committed V13 evidence"
        )
    if finished == "terminal" and (
        attempt is not None or terminal_iterations != commits
    ):
        raise ValueError("termination count disagrees with committed states")
    if commits < min_commits:
        raise ValueError(f"only {commits} committed states (<{min_commits})")
    return {
        "status": "ABORTED_UNQUALIFIED"
        if finished == "error"
        else "INCOMPLETE_UNQUALIFIED"
        if finished == "terminal"
        else "TRUNCATED_UNQUALIFIED",
        "physical_qualification": False,
        "path_dependent_rau": True,
        "commits": commits,
        "last": last,
        "native_gap_samples": native_samples,
        "v48_coefficient_identity_trials": homotopy_trials,
        "attempts": trials,
        "partial_beta_attempts": partial_beta_attempts,
        "default_behavior_modified": False,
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
        print("V48_HOMOTOPY_ERROR: invalid argument list", file=sys.stderr)
        return 2
    tokens = list(sys.argv[1:] if argv is None else argv)
    parser = _Parser(description=__doc__, allow_abbrev=False)
    parser.add_argument("--log", required=True)
    parser.add_argument("--output")
    parser.add_argument("--min-commits", default="1")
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
        output_path = (
            _clean_path(args.output, "output") if args.output is not None else None
        )
        min_commits = _int_token(args.min_commits, "min-commits", 1, MAX_ITERATION)
        result = inspect(_read_log(log_path), min_commits)
        payload = json.dumps(result, indent=2, sort_keys=True, allow_nan=False) + "\n"
        if output_path is not None:
            _write_output(output_path, log_path, payload)
    except SystemExit as exc:  # --help
        return int(exc.code or 0)
    except (ValueError, OSError) as exc:
        print(f"V48_HOMOTOPY_ERROR: {exc}", file=sys.stderr)
        return 2
    print(json.dumps(result, sort_keys=True, allow_nan=False))
    return 0


if __name__ == "__main__":
    sys.exit(main())
