"""Compare two real production logs at committed-state level (V44 vs V43).

A four-phase predictor is *not* a new physical oracle. We require matching
frozen initial COUPLED A,b,x0 and identical committed merits before the first
full-state intervention. After that intervention, report both trajectories
without labelling either as physically qualified. No raw Krylov residual can
substitute for a committed reassembled U/p/k/omega defect.

Only exact producer records are counted, in producer order:
  COUPLED_MATRIX_FINGERPRINT_V40 A=<16-hex> b=<16-hex> x0=<16-hex>
      rows=<> nnz=<> fnv64_not_sha256=1 physical_converged=0
  OUTER_FIELD_PERIOD_V43 ... (from iteration 5, before its V13 commit;
      period_four_candidate only after eight consecutive near returns)
  COUPLED_PERIOD4_FULL_V44 iteration=<> retry=<> k_omega_averaged=1
      nut_recomputed=1 strain_recomputed=1 pressure_gauge_preserved=1
      committed=0 physical_qualified=0, immediately followed (among
      evidence records) by its COUPLED_PERIOD4_PREDICTOR_V43 line, before
      the commit of that iteration and only after a candidate sample
  GLOBAL_NONLINEAR_COMMITTED_V13 iteration=<> U=<> p_continuity=<> k=<>
      omega=<> nut_closure=<> merit=<> converged=0 qualified=0
  Converged NO Iterations <> (last evidence record; YES is not a
      validated converged BFS experiment for this comparison)
A predictor line without the V44 line is the distinct V43 mean intervention
and is rejected in either log. Anything else is incomplete/forged evidence.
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

MAX_LOG_BYTES = 64 * 1024 * 1024
MAX_LINE_CHARS = 1024 * 1024
MAX_RECORDS = 1_000_000
MAX_PATH_CHARS = 4096
MAX_ITERATION = 10_000_000
MAX_CELLS = 500_000
MAX_FACES = 3_000_000
_PRINT_SLACK = 2e-5

_FINGERPRINT_KEYS = (
    "A",
    "b",
    "x0",
    "rows",
    "nnz",
    "fnv64_not_sha256",
    "physical_converged",
)
_COMMITTED_KEYS = (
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
_COMPONENTS = ("U", "p_continuity", "k", "omega", "nut_closure")
_FIELD_KEYS = (
    "iteration",
    "Ux_four",
    "Uy_four",
    "Uz_four",
    "p_gauge_four",
    "phi_four",
    "k_four",
    "omega_four",
    "nut_four",
    "max_four",
    "max_previous",
    "worst_channel",
    "worst_index",
    "same_phase_count",
    "period_four_candidate",
    "physical_qualified",
)
_TRIGGER_KEYS = (
    "iteration",
    "retry",
    "k_omega_averaged",
    "nut_recomputed",
    "strain_recomputed",
    "pressure_gauge_preserved",
    "committed",
    "physical_qualified",
)
_PREDICTOR_KEYS = (
    "iteration",
    "retry",
    "mean_phases",
    "predicted_accepted",
    "true_residual_must_be_reassembled",
    "final_flux_rederived_by_coupled",
)
_MARKERS = (
    "COUPLED_MATRIX_FINGERPRINT_V40",
    "GLOBAL_NONLINEAR_COMMITTED_V13",
    "COUPLED_PERIOD4_FULL_V44",
    "COUPLED_PERIOD4_PREDICTOR_V43",
    "OUTER_FIELD_PERIOD_V43",
)
_INT_RE = re.compile(r"(?:0|[1-9][0-9]*)\Z")
_FLOAT_RE = re.compile(r"-?(?:0|[1-9][0-9]*)(?:\.[0-9]+)?(?:[eE][+-]?[0-9]+)?\Z")
_HEX_RE = re.compile(r"[0-9a-f]{16}\Z")
_SUMMARY_RE = re.compile(r"Converged (YES|NO) Iterations (0|[1-9][0-9]*)\Z")
_KEY_RE = re.compile(r"[A-Za-z0-9_]+\Z")


def parse_pairs(value: str) -> dict[str, str]:
    """Strict canonical key=value tokens (single-space separated)."""
    if type(value) is not str or not value or value != value.strip():
        raise ValueError("invalid evidence token list")
    values: dict[str, str] = {}
    for token in value.split(" "):
        name, separator, item = token.partition("=")
        if (
            separator != "="
            or _KEY_RE.fullmatch(name) is None
            or not item
            or "=" in item
            or name in values
        ):
            raise ValueError("invalid or duplicate evidence token")
        values[name] = item
    return values


def _int_token(token: str, key: str, low: int, high: int) -> int:
    if len(token) > 16 or _INT_RE.fullmatch(token) is None:
        raise ValueError(f"invalid {key} in V44 evidence")
    value = int(token)
    if not low <= value <= high:
        raise ValueError(f"invalid {key} in V44 evidence")
    return value


def _float_token(token: str, key: str, high: float | None = None) -> float:
    if len(token) > 40 or _FLOAT_RE.fullmatch(token) is None:
        raise ValueError(f"invalid {key} in V44 evidence")
    value = float(token)
    if not math.isfinite(value):
        raise ValueError(f"nonfinite {key} in V44 evidence")
    if value == 0.0 and any(char in "123456789" for char in token):
        raise ValueError(f"underflowing {key} in V44 evidence")
    if value < 0 or (value == 0.0 and token.startswith("-")):
        raise ValueError(f"invalid {key} in V44 evidence")
    if high is not None and value > high:
        raise ValueError(f"invalid {key} in V44 evidence")
    return value + 0.0


def _parse_record(line: str, marker: str, keys: tuple[str, ...]) -> dict[str, str]:
    parts = line.split(" ")
    if len(parts) != len(keys) + 1 or parts[0] != marker:
        raise ValueError("incomplete V44 evidence record")
    raw = {}
    for piece, key in zip(parts[1:], keys, strict=True):
        name, separator, value = piece.partition("=")
        if separator != "=" or name != key or not value or "=" in value:
            raise ValueError("incomplete V44 evidence record")
        raw[key] = value
    return raw


def _parse_fingerprint(line: str) -> dict[str, str]:
    raw = _parse_record(line, _MARKERS[0], _FINGERPRINT_KEYS)
    if raw["fnv64_not_sha256"] != "1" or raw["physical_converged"] != "0":
        raise ValueError("invalid coupled matrix fingerprint disclosure")
    for key in ("A", "b", "x0"):
        if _HEX_RE.fullmatch(raw[key]) is None:
            raise ValueError("invalid coupled matrix fingerprint digest")
    _int_token(raw["rows"], "rows", 1, 100_000_000)
    _int_token(raw["nnz"], "nnz", 0, 10_000_000_000)
    return {key: raw[key] for key in ("A", "b", "x0", "rows", "nnz")}


def _parse_committed(line: str) -> tuple[int, float]:
    raw = _parse_record(line, _MARKERS[1], _COMMITTED_KEYS)
    if raw["qualified"] != "0":
        raise ValueError("unjustified global physical certification")
    if raw["converged"] != "0":
        raise ValueError("converged state needs separate complete qualification")
    fields = {key: _float_token(raw[key], key) for key in (*_COMPONENTS, "merit")}
    physical_max = max(fields[key] for key in _COMPONENTS)
    # The producer merit also maxes an unprinted component: it may exceed
    # every printed component but must never hide one (rounding slack only).
    if fields["merit"] + 1e-12 < (1 - 1e-5) * physical_max:
        raise ValueError("claimed global merit hides a physical component")
    iteration = _int_token(raw["iteration"], "iteration", 1, MAX_ITERATION)
    return iteration, fields["merit"]


def _parse_field(line: str) -> dict:
    raw = _parse_record(line, _MARKERS[4], _FIELD_KEYS)
    if raw["physical_qualified"] != "0":
        raise ValueError("field cycle observation cannot certify convergence")
    measurements = [
        _float_token(raw[name], name, high=2.0) for name in _FIELD_KEYS[1:9]
    ]
    four = _float_token(raw["max_four"], "max_four", high=2.0)
    previous = _float_token(raw["max_previous"], "max_previous", high=2.0)
    if abs(four - max(measurements)) > 1e-10 * max(1.0, four):
        raise ValueError("V43 field comparisons are internally inconsistent")
    worst_channel = _int_token(raw["worst_channel"], "worst_channel", 0, 7)
    index_bound = MAX_FACES if worst_channel == 4 else MAX_CELLS
    worst_index = _int_token(raw["worst_index"], "worst_index", 0, index_bound - 1)
    if four == 0.0:
        if worst_channel != 0 or worst_index != 0:
            raise ValueError("V43 worst channel inconsistent with zero maximum")
    elif abs(measurements[worst_channel] - four) > 1e-10 * max(1.0, four):
        raise ValueError("V43 worst channel does not attain the maximum")
    return {
        "iteration": _int_token(raw["iteration"], "iteration", 1, MAX_ITERATION),
        "maximum_four_back": four,
        "maximum_previous": previous,
        "same_phase_count": _int_token(
            raw["same_phase_count"], "same_phase_count", 0, MAX_RECORDS
        ),
        "period_four_candidate": bool(
            _int_token(raw["period_four_candidate"], "period_four_candidate", 0, 1)
        ),
    }


def _parse_trigger(line: str) -> tuple[int, int]:
    raw = _parse_record(line, _MARKERS[2], _TRIGGER_KEYS)
    if (
        raw["k_omega_averaged"] != "1"
        or raw["nut_recomputed"] != "1"
        or raw["strain_recomputed"] != "1"
        or raw["pressure_gauge_preserved"] != "1"
        or raw["committed"] != "0"
        or raw["physical_qualified"] != "0"
    ):
        raise ValueError("invalid full-phase predictor disclosure")
    return (
        _int_token(raw["iteration"], "iteration", 1, MAX_ITERATION),
        _int_token(raw["retry"], "retry", 0, 10_000),
    )


def _parse_predictor(line: str) -> tuple[int, int]:
    raw = _parse_record(line, _MARKERS[3], _PREDICTOR_KEYS)
    if (
        raw["mean_phases"] != "4"
        or raw["predicted_accepted"] != "0"
        or raw["true_residual_must_be_reassembled"] != "1"
        or raw["final_flux_rederived_by_coupled"] != "1"
    ):
        raise ValueError("invalid period-four predictor disclosure")
    return (
        _int_token(raw["iteration"], "iteration", 1, MAX_ITERATION),
        _int_token(raw["retry"], "retry", 0, 10_000),
    )


def extract(text: str) -> dict:
    if type(text) is not str:
        raise ValueError("invalid V44 log argument")
    if len(text) > MAX_LOG_BYTES or "\x00" in text or "\r" in text:
        raise ValueError("V44 log is oversized or holds NUL/CR bytes")
    lines = text.split("\n")
    if len(lines) > 4 * MAX_RECORDS + 1 or any(
        len(line) > MAX_LINE_CHARS for line in lines
    ):
        raise ValueError("V44 log holds too many or overlong lines")
    initial = None
    commits: dict[int, float] = {}
    states: dict[int, dict] = {}
    triggers: list[int] = []
    trigger_retries: dict[int, int] = {}
    pending_predictor: tuple[int, int] | None = None
    final = None
    for line in lines:
        marker = next((name for name in _MARKERS if name in line), None)
        summary = _SUMMARY_RE.fullmatch(line)
        if marker is None and summary is None:
            if "Converged " in line:
                raise ValueError("unanchored execution summary")
            continue
        if final is not None:
            raise ValueError("evidence record after execution summary")
        if summary is not None:
            if pending_predictor is not None:
                raise ValueError("V44 trigger without its predictor record")
            if summary.group(1) != "NO":
                raise ValueError(
                    "candidate is not a validated converged BFS experiment"
                )
            final = (
                summary.group(1),
                _int_token(summary.group(2), "iterations", 0, MAX_ITERATION),
            )
            continue
        assert marker is not None
        if not (line == marker or line.startswith(marker + " ")):
            raise ValueError("unanchored V44 evidence")
        if marker == _MARKERS[3]:
            if pending_predictor is None or _parse_predictor(line) != pending_predictor:
                raise ValueError(
                    "period-four predictor without matching V44 full-phase record"
                )
            pending_predictor = None
            continue
        if pending_predictor is not None:
            raise ValueError("V44 trigger without its predictor record")
        if marker == _MARKERS[0]:
            if initial is not None:
                raise ValueError("multiple matrix fingerprints")
            if commits or states or triggers:
                raise ValueError("matrix fingerprint after committed evidence")
            initial = _parse_fingerprint(line)
        elif marker == _MARKERS[1]:
            iteration, merit = _parse_committed(line)
            if initial is None:
                raise ValueError("committed state before matrix fingerprint")
            if iteration != len(commits) + 1:
                raise ValueError("committed iteration gap or out of order")
            if states and iteration >= 5 and iteration not in states:
                raise ValueError("missing V43 field sample for committed state")
            commits[iteration] = merit
        elif marker == _MARKERS[4]:
            record = _parse_field(line)
            iteration = record["iteration"]
            if initial is None or iteration != len(commits) + 1 or iteration < 5:
                raise ValueError("field period sample out of producer order")
            if states and iteration != max(states) + 1:
                raise ValueError("field period sample sequence gap")
            if not states and iteration != 5:
                raise ValueError("field period sample sequence gap")
            states[iteration] = record
        else:  # V44 trigger
            iteration, retry = _parse_trigger(line)
            if initial is None or iteration != len(commits) + 1:
                raise ValueError("phase predictor out of producer order")
            if retry <= trigger_retries.get(iteration, -1):
                raise ValueError("duplicate phase predictor attempt")
            trigger_retries[iteration] = retry
            triggers.append(iteration)
            pending_predictor = (iteration, retry)
        if len(commits) > MAX_RECORDS or len(states) > MAX_RECORDS:
            raise ValueError("too many V44 evidence records")
        if len(triggers) > MAX_RECORDS:
            raise ValueError("too many V44 evidence records")
    if pending_predictor is not None:
        raise ValueError("V44 trigger without its predictor record")
    if initial is None or not commits or final is None:
        raise ValueError("missing frozen-system, physical commit or execution summary")
    if max(commits) != final[1]:
        raise ValueError("uncommitted final iteration")
    for iteration in triggers:
        previous = states.get(iteration - 1)
        if not previous or not previous["period_four_candidate"]:
            raise ValueError("phase predictor lacks a preceding committed orbit")
    chain = 0
    for iteration in sorted(states):
        record = states[iteration]
        four = record["maximum_four_back"]
        previous = record["maximum_previous"]
        threshold = max(1e-4, 10.0 * four)
        near_definite = four <= 1e-3 * (1 - _PRINT_SLACK) and previous >= threshold * (
            1 + _PRINT_SLACK
        )
        near_possible = four <= 1e-3 * (1 + _PRINT_SLACK) and previous >= threshold * (
            1 - _PRINT_SLACK
        )
        if near_definite:
            allowed = {chain + 1}
        elif near_possible:
            allowed = {chain + 1, 0}
        else:
            allowed = {0}
        count = record["same_phase_count"]
        if count not in allowed or record["period_four_candidate"] != (count >= 8):
            raise ValueError("inconsistent V43 four-phase confirmation counter")
        chain = count
    return {
        "initial": initial,
        "commits": commits,
        "trigger_iterations": triggers,
        "final": final,
        "field_samples": len(states),
    }


def compare(baseline_text: str, trial_text: str, require_trigger: bool = False) -> dict:
    if type(require_trigger) is not bool:
        raise ValueError("invalid require_trigger argument")
    baseline = extract(baseline_text)
    trial = extract(trial_text)
    if baseline["initial"] != trial["initial"]:
        raise ValueError("initial coupled A,b,x0 fingerprint differs")
    if baseline["trigger_iterations"]:
        raise ValueError("baseline used full V44 predictor")
    triggers = trial["trigger_iterations"]
    if require_trigger and not triggers:
        raise ValueError("V44 full-field predictor never triggered")
    first = min(triggers) if triggers else None
    common = sorted(set(baseline["commits"]) & set(trial["commits"]))
    if not common or common != list(range(1, max(common) + 1)):
        raise ValueError("unmatched committed-state history")
    # No V44 intervention should change physical results at earlier states.
    if first:
        for i in common:
            if i >= first:
                break
            if abs(trial["commits"][i] - baseline["commits"][i]) > 1e-10 * max(
                1.0, abs(baseline["commits"][i])
            ):
                raise ValueError("physical trajectory drifted BEFORE first V44 trial")
    last = common[-1]
    data = {
        "status": "UNQUALIFIED_EXPERIMENTAL_PREDICTOR",
        "physical_converged": False,
        "initial_A_b_x0": baseline["initial"],
        "common_committed_states": len(common),
        "first_full_sst_predictor": first,
        "v44_predictor_attempts": len(triggers),
        "common_last_iteration": last,
        "baseline_common_last_merit": baseline["commits"][last],
        "trial_common_last_merit": trial["commits"][last],
        "baseline_final_iteration": baseline["final"][1],
        "trial_final_iteration": trial["final"][1],
    }
    if first and first in baseline["commits"]:
        ratio = trial["commits"][first] / max(baseline["commits"][first], 1e-300)
        if not math.isfinite(ratio):
            raise ValueError("nonfinite merit ratio at first V44 trial")
        data["baseline_first_trial_merit"] = baseline["commits"][first]
        data["v44_first_trial_merit"] = trial["commits"][first]
        data["merit_ratio_at_first_trial"] = ratio
    return data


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


def _write_output(path: Path, inputs: tuple[Path, Path], data: str) -> None:
    for log_path in inputs:
        if os.path.abspath(path) == os.path.abspath(log_path):
            raise ValueError("output must not overwrite an input log")
    _check_ancestors(path, "output")
    if os.path.lexists(path):
        raise ValueError("output already exists; refusing to overwrite")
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
        # Hard-link publication is atomic and cannot clobber an existing
        # file or follow a symlink planted at the output path.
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
        print("V44_COMPARE_ERROR: invalid argument list", file=sys.stderr)
        return 2
    tokens = list(sys.argv[1:] if argv is None else argv)
    parser = _Parser(description=__doc__, allow_abbrev=False)
    parser.add_argument("--baseline", required=True)
    parser.add_argument("--trial", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--require-trigger", action="store_true")
    try:
        seen: set[str] = set()
        for token in tokens:
            name = token.split("=", 1)[0]
            if name.startswith("--"):
                if name in seen:
                    raise ValueError(f"duplicate option {name}")
                seen.add(name)
        args = parser.parse_args(tokens)
        baseline_path = _clean_path(args.baseline, "baseline")
        trial_path = _clean_path(args.trial, "trial")
        output_path = _clean_path(args.output, "output")
        if os.path.abspath(baseline_path) == os.path.abspath(trial_path):
            raise ValueError("baseline and trial must be distinct logs")
        try:
            baseline_info = baseline_path.lstat()
            trial_info = trial_path.lstat()
        except OSError as exc:
            raise ValueError("missing or empty CFDX production log") from exc
        if (baseline_info.st_dev, baseline_info.st_ino) == (
            trial_info.st_dev,
            trial_info.st_ino,
        ):
            raise ValueError("baseline and trial must be distinct logs")
        result = compare(
            _read_log(baseline_path),
            _read_log(trial_path),
            args.require_trigger,
        )
        payload = json.dumps(result, indent=2, sort_keys=True, allow_nan=False) + "\n"
        _write_output(output_path, (baseline_path, trial_path), payload)
    except SystemExit as exc:  # --help
        return int(exc.code or 0)
    except (ValueError, OSError) as exc:
        print(f"V44_COMPARE_ERROR: {exc}", file=sys.stderr)
        return 2
    print(
        f"V44_COMPARE {result['status']} common={result['common_committed_states']} "
        f"trigger={result['first_full_sst_predictor']}"
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
