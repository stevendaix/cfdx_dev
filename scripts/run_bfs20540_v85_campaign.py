"""Run bounded V85 native BFS campaign with fail-closed evidence summary.

Native progress does NOT imply convergence or a valid NASA comparison.
The operator's maximum outer iteration count is also capped in the case H5.

Fail-closed contract (producer: steady_incompressible_solver.h V85 trial /
committed markers, then the production_solver field callback + VTU write):
- ``max_seconds`` is an integer in [1, 86400], ``limit`` an integer in
  [1, 100]; booleans/floats/strings are refused before anything is created;
- binary and case must be regular files (no symlink/FIFO/device), the
  binary executable; both are hashed before launch and re-hashed after,
  so an input changed during the run is refused, never credited;
- the output directory must be fresh (absent or empty, never a symlink);
  pre-existing evidence is never overwritten, truncated or credited;
- inherited ``CFDX_*`` environment is scrubbed (only the three declared
  diagnostics are set) and ``OMP_NUM_THREADS`` is bounded to [1, 64],
  defaulting to 2 when absent or invalid;
- the solver runs in its own process group; timeout or a stream cap
  (128 MiB per stream, 1 MiB per line) stops the whole group;
- only exact producer-shaped trial/commit/field records count, in
  producer order: trials for the next iteration (retries included, the
  last one accepted), then its commit (``committed`` == iteration, debts
  and residuals matching the accepted trial), then its field record
  (20540 cells, coherent extrema/span). Committed iterations are
  consecutive from 1. Reasons, flags and debts follow the V85 ledger:
  rejected trials print zero debts, accepted debts are <= 5, and a
  ``converged=1`` commit is final with a final-certificate reason;
- VTU snapshots are exactly the committed iterations the callback writes
  (<= 10, multiples of 10, or the iteration limit), regular files with a
  VTKFile header/footer; a missing or partial last snapshot is tolerated
  only on a timed-out / native-error run and is then not credited;
- the report keeps its historical keys and adds an explicit
  ``campaign_outcome``: only ``converged`` (native code 0) and
  ``limit_reached_not_converged`` (native code 1 at the limit) are
  completed campaigns; timeout, native error (code 2 / signal), early
  exit and zero accepted states are reported as incomplete, and the CLI
  then exits 2. ``status`` stays ``not_finally_qualified`` throughout.
"""

import argparse
import csv
import hashlib
import json
import math
import os
import re
import selectors
import signal
import stat
import subprocess
import sys
import time
from pathlib import Path

MAX_SECONDS = 86400
MAX_LIMIT = 100
EXPECTED_CELLS = 20540
MAX_STREAM_BYTES = 128 * 1024 * 1024
MAX_LINE_BYTES = 1024 * 1024
MAX_OMP_THREADS = 64

_INT = r"(?:0|[1-9][0-9]*)"
_NUM = r"-?(?:0|[1-9][0-9]*)(?:\.[0-9]+)?(?:[eE][+-][0-9]+)?"
_RESIDUALS = ("U", "U_global", "p_continuity", "k", "omega", "merit")
TRIAL_RE = re.compile(
    rf"^GLOBAL_PROGRESS_TRIAL_V85 iteration=({_INT}) accepted=([01]) "
    rf"baseline=([01]) nonmonotone=([01]) reason=([a-z0-9_]+) "
    rf"U=({_NUM}) U_global=({_NUM}) p_continuity=({_NUM}) k=({_NUM}) "
    rf"omega=({_NUM}) merit=({_NUM}) k_debt=({_INT}) omega_debt=({_INT}) "
    rf"qualified=0$"
)
COMMIT_RE = re.compile(
    rf"^GLOBAL_PROGRESS_COMMITTED_V85 iteration=({_INT}) committed=({_INT}) "
    rf"k_debt=({_INT}) omega_debt=({_INT}) merit=({_NUM}) U=({_NUM}) "
    rf"U_global=({_NUM}) k=({_NUM}) omega=({_NUM}) "
    rf"p_continuity=({_NUM}) converged=([01]) qualified=0$"
)
FIELD_RE = re.compile(
    rf"^BFS_FIELD_COMMITTED_V85 iteration=({_INT}) cells=({_INT}) "
    rf"reverse_ux_cells=({_INT}) ux_min=({_NUM}) ux_min_cell=({_INT}) "
    rf"speed_max=({_NUM}) speed_max_cell=({_INT}) ux_max=({_NUM}) "
    rf"pressure_min_pa=({_NUM}) pressure_max_pa=({_NUM}) "
    rf"pressure_span_pa=({_NUM}) converged=0_or_pending$"
)
VTU_RE = re.compile(r"^result_(0|[1-9][0-9]*)\.vtu$")
MARKERS = (
    b"GLOBAL_PROGRESS_TRIAL_V85",
    b"GLOBAL_PROGRESS_COMMITTED_V85",
    b"BFS_FIELD_COMMITTED_V85",
)
ACCEPTED_REASONS = {
    "provisional_baseline",
    "v8_final_residual_verified",
    "bounded_progress",
    "bounded_provisional_sst_excursion",
}
REJECTED_REASONS = {
    "initial_continuity_guard",
    "false_final_certificate",
    "continuity_guard",
    "momentum_guard",
    "nut_closure_guard",
    "merit_window_guard",
    "k_excursion_guard",
    "omega_excursion_guard",
    "sst_exhausted_recovery_window",
    "excursion_without_momentum_progress",
    "no_physical_progress",
    "no_net_window_merit_progress",
}


class CampaignError(RuntimeError):
    """Clean refusal: invalid input or incoherent campaign evidence."""


def _require_regular_file(path, label, executable=False):
    path = Path(path)
    try:
        info = path.lstat()
    except OSError as exc:
        raise CampaignError(f"{label} is not accessible: {path}") from exc
    if stat.S_ISLNK(info.st_mode) or not stat.S_ISREG(info.st_mode):
        raise CampaignError(f"{label} must be a regular file, not a link: {path}")
    if executable and not os.access(path, os.X_OK):
        raise CampaignError(f"{label} is not executable: {path}")
    return path


def sha256(path):
    """SHA-256 of a regular file, read through a no-follow descriptor."""
    path = _require_regular_file(path, "hashed file")
    digest = hashlib.sha256()
    fd = os.open(path, os.O_RDONLY | getattr(os, "O_NOFOLLOW", 0))
    try:
        if not stat.S_ISREG(os.fstat(fd).st_mode):
            raise CampaignError(f"hashed file is not regular: {path}")
        while True:
            block = os.read(fd, 1024 * 1024)
            if not block:
                break
            digest.update(block)
    finally:
        os.close(fd)
    return digest.hexdigest()


# Historical helper name, kept for any external importer.
sha = sha256


def _prepare_output_dir(out):
    out = Path(out)
    if out.is_symlink():
        raise CampaignError(f"output directory must not be a symlink: {out}")
    if out.exists():
        if not out.is_dir() or any(out.iterdir()):
            raise CampaignError(f"output directory must be absent or empty: {out}")
    else:
        try:
            out.mkdir(parents=True)
        except OSError as exc:
            raise CampaignError(f"cannot create output directory: {out}") from exc
    return out


def _omp_threads():
    raw = os.environ.get("OMP_NUM_THREADS", "")
    if re.fullmatch(r"[1-9][0-9]*", raw) and int(raw) <= MAX_OMP_THREADS:
        return int(raw)
    return 2


def _stop_group(child):
    """Stop the whole process group so no solver child survives."""
    if child.poll() is None:
        for sig, grace in ((signal.SIGTERM, 5.0), (signal.SIGKILL, 5.0)):
            try:
                os.killpg(child.pid, sig)
            except (ProcessLookupError, PermissionError):
                break
            try:
                child.wait(timeout=grace)
                break
            except subprocess.TimeoutExpired:
                continue
    else:
        # Main process done; still reap any group member holding the pipes.
        try:
            os.killpg(child.pid, signal.SIGTERM)
        except (ProcessLookupError, PermissionError):
            pass
    return child.wait()


def _launch(cmd, env, stdout_path, stderr_path, max_seconds):
    """Run the solver draining both streams under caps; return (code, timeout)."""
    deadline = time.monotonic() + max_seconds
    timed_out = False
    cap_error = None
    with stdout_path.open("xb") as stdout_file, stderr_path.open("xb") as stderr_file:
        try:
            child = subprocess.Popen(
                cmd,
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
                env=env,
                start_new_session=True,
            )
        except OSError as exc:
            raise CampaignError(f"cannot launch solver: {exc}") from exc
        selector = selectors.DefaultSelector()
        streams = {}
        for stream, sink in ((child.stdout, stdout_file), (child.stderr, stderr_file)):
            selector.register(stream, selectors.EVENT_READ)
            streams[stream.fileno()] = {"stream": stream, "sink": sink, "total": 0}

        def drain(fd, blocking):
            state = streams[fd]
            if not blocking:
                os.set_blocking(fd, False)
            while True:
                try:
                    chunk = os.read(fd, 65536)
                except BlockingIOError:
                    return True
                if not chunk:
                    return False
                state["total"] += len(chunk)
                if state["total"] > MAX_STREAM_BYTES:
                    return None
                state["sink"].write(chunk)
                if not blocking:
                    continue
                return True

        try:
            while streams and cap_error is None:
                if child.poll() is not None:
                    break
                remaining = deadline - time.monotonic()
                if remaining <= 0:
                    timed_out = True
                    break
                events = selector.select(timeout=min(0.25, remaining))
                for key, _ in events:
                    result = drain(key.fd, blocking=True)
                    if result is None:
                        cap_error = "solver stream exceeds the size cap"
                        break
                    if result is False:
                        selector.unregister(key.fileobj)
                        del streams[key.fd]
            code = _stop_group(child)
            # Preserve whatever was already written before the stop.
            for fd in list(streams):
                if drain(fd, blocking=False) is None and cap_error is None:
                    cap_error = "solver stream exceeds the size cap"
        finally:
            selector.close()
            child.stdout.close()
            child.stderr.close()
    if cap_error is not None:
        raise CampaignError(cap_error)
    return code, timed_out


def _residuals(values):
    entry = {}
    for key, raw in zip(_RESIDUALS, values, strict=True):
        value = float(raw)
        if not math.isfinite(value) or value < 0:
            raise CampaignError(f"V85 residual {key} is not finite/nonnegative")
        entry[key] = (raw, value)
    return entry


def _parse_trial(match):
    iteration = int(match.group(1))
    accepted = match.group(2) == "1"
    baseline = match.group(3) == "1"
    nonmonotone = match.group(4) == "1"
    reason = match.group(5)
    residuals = _residuals(match.groups()[5:11])
    debts = (int(match.group(12)), int(match.group(13)))
    if accepted != (reason in ACCEPTED_REASONS) or (
        not accepted and reason not in REJECTED_REASONS
    ):
        raise CampaignError(f"V85 trial reason/accepted mismatch: {reason}")
    if baseline != (reason == "provisional_baseline"):
        raise CampaignError("V85 trial baseline flag does not match its reason")
    if reason in ("provisional_baseline", "initial_continuity_guard") and (
        iteration != 1
    ):
        raise CampaignError("V85 baseline trial is not iteration 1")
    if iteration == 1 and reason not in (
        "provisional_baseline",
        "initial_continuity_guard",
    ):
        raise CampaignError("V85 first trial is not a baseline trial")
    if not accepted and (debts != (0, 0) or nonmonotone):
        # The ledger's rejection path prints zero debts / nonmonotone=0.
        raise CampaignError("rejected V85 trial carries debts/nonmonotone")
    if accepted and max(debts) > 5:
        raise CampaignError("accepted V85 trial debt exceeds the ledger window")
    if reason == "bounded_provisional_sst_excursion" and debts == (0, 0):
        raise CampaignError("V85 excursion trial without debt")
    if reason in (
        "provisional_baseline",
        "v8_final_residual_verified",
        "bounded_progress",
    ) and debts != (0, 0):
        raise CampaignError(f"V85 {reason} trial carries debt")
    if nonmonotone and reason not in (
        "bounded_progress",
        "bounded_provisional_sst_excursion",
    ):
        raise CampaignError("V85 nonmonotone flag outside bounded progress")
    return {
        "iteration": iteration,
        "accepted": accepted,
        "reason": reason,
        "residuals": residuals,
        "debts": debts,
    }


def _parse_commit(match, trial):
    iteration = int(match.group(1))
    if int(match.group(2)) != iteration:
        raise CampaignError("V85 committed count differs from its iteration")
    debts = (int(match.group(3)), int(match.group(4)))
    if debts != trial["debts"]:
        raise CampaignError("V85 commit debts differ from the accepted trial")
    raw = match.groups()[4:10]  # merit U U_global k omega p_continuity
    ordered = (raw[1], raw[2], raw[5], raw[3], raw[4], raw[0])
    residuals = _residuals(ordered)
    for key in _RESIDUALS:
        if not math.isclose(
            residuals[key][1],
            trial["residuals"][key][1],
            rel_tol=1e-4,
            abs_tol=1e-15,
        ):
            raise CampaignError(f"V85 commit {key} differs from its trial")
    converged = match.group(11) == "1"
    if trial["reason"] == "v8_final_residual_verified" and not converged:
        raise CampaignError("V85 final-certificate trial did not converge")
    if converged and trial["reason"] not in (
        "provisional_baseline",
        "v8_final_residual_verified",
    ):
        raise CampaignError("V85 converged commit without a final trial reason")
    return {
        "iteration": iteration,
        "converged": converged,
        "residuals": residuals,
        "raw": {key: residuals[key][0] for key in _RESIDUALS},
    }


def _parse_field(match):
    iteration = int(match.group(1))
    cells = int(match.group(2))
    reverse = int(match.group(3))
    ux_min, ux_min_cell = float(match.group(4)), int(match.group(5))
    speed_max, speed_max_cell = float(match.group(6)), int(match.group(7))
    ux_max = float(match.group(8))
    p_min, p_max, span = (float(match.group(i)) for i in (9, 10, 11))
    values = (ux_min, speed_max, ux_max, p_min, p_max, span)
    if not all(math.isfinite(value) for value in values):
        raise CampaignError("V85 field record is not finite")
    if cells != EXPECTED_CELLS:
        raise CampaignError(f"V85 field cells={cells}, expected {EXPECTED_CELLS}")
    if reverse > cells or ux_min_cell >= cells or speed_max_cell >= cells:
        raise CampaignError("V85 field count/cell index out of range")
    tol = 1e-4 * max(1.0, abs(ux_min), abs(ux_max), abs(speed_max))
    if ux_min > ux_max + tol or speed_max < 0:
        raise CampaignError("V85 field velocity extrema are incoherent")
    if speed_max + tol < max(abs(ux_min), abs(ux_max)):
        raise CampaignError("V85 speed_max below a velocity extremum")
    if (reverse > 0) != (ux_min < 0) or (reverse < cells) != (ux_max >= 0):
        raise CampaignError("V85 reverse-cell count contradicts ux extrema")
    span_tol = 1e-4 * max(1.0, abs(span), abs(p_max - p_min))
    if p_min > p_max + span_tol or abs(span - (p_max - p_min)) > span_tol:
        raise CampaignError("V85 pressure span contradicts its extrema")
    raw_keys = (
        "reverse_ux_cells",
        "ux_min",
        "ux_max",
        "pressure_min_pa",
        "pressure_max_pa",
        "pressure_span_pa",
    )
    raw_values = (
        match.group(3),
        match.group(4),
        match.group(8),
        match.group(9),
        match.group(10),
        match.group(11),
    )
    return {"iteration": iteration, "raw": dict(zip(raw_keys, raw_values))}


def _parse_ledger(stderr_path, limit, incomplete_allowed, timed_out):
    """Strict producer-order state machine over the native stderr evidence."""
    data = stderr_path.read_bytes()
    if len(data) > MAX_STREAM_BYTES:
        raise CampaignError("native stderr exceeds the size cap")
    lines = data.split(b"\n")
    commits, fields, trials = [], {}, []
    rejected = 0
    expected = 1
    pending_trial = None
    awaiting_field = None
    converged_done = False
    for index, raw_line in enumerate(lines):
        if len(raw_line) > MAX_LINE_BYTES:
            raise CampaignError("native stderr line exceeds the size cap")
        if not any(marker in raw_line for marker in MARKERS):
            continue
        is_last = index == len(lines) - 1
        if timed_out and is_last and raw_line and data[-1:] != b"\n":
            # The timeout kill can truncate the final marker line; the run
            # is already reported incomplete, so do not credit the fragment.
            continue
        try:
            line = raw_line.decode("ascii")
        except UnicodeDecodeError as exc:
            raise CampaignError("V85 record is not ASCII") from exc
        if converged_done:
            raise CampaignError("V85 record after the converged commit")
        trial_match = TRIAL_RE.match(line)
        commit_match = COMMIT_RE.match(line)
        field_match = FIELD_RE.match(line)
        if trial_match:
            if awaiting_field is not None:
                raise CampaignError("V85 trial before the previous field record")
            trial = _parse_trial(trial_match)
            if trial["iteration"] != expected or trial["iteration"] > limit:
                raise CampaignError("V85 trial iteration out of sequence/limit")
            trials.append(trial)
            pending_trial = trial
            rejected += 0 if trial["accepted"] else 1
        elif commit_match:
            if awaiting_field is not None:
                raise CampaignError("V85 commit before the previous field record")
            if pending_trial is None or not pending_trial["accepted"]:
                raise CampaignError("V85 commit without an accepted trial")
            if int(commit_match.group(1)) != expected:
                raise CampaignError("V85 committed iterations are not consecutive")
            commit = _parse_commit(commit_match, pending_trial)
            commits.append(commit)
            awaiting_field = commit["iteration"]
            pending_trial = None
            expected += 1
        elif field_match:
            field = _parse_field(field_match)
            if awaiting_field != field["iteration"]:
                raise CampaignError("V85 field record without its commit")
            fields[field["iteration"]] = field
            awaiting_field = None
            if commits[-1]["converged"]:
                converged_done = True
        else:
            raise CampaignError(f"malformed V85 record: {line[:120]!r}")
    if awaiting_field is not None and not incomplete_allowed:
        raise CampaignError("V85 commit without its field record")
    if pending_trial is not None and not incomplete_allowed:
        raise CampaignError("V85 trial without its commit on a completed run")
    return commits, fields, trials, rejected


def _check_vtu(out, commits, limit, incomplete_allowed):
    snapshots = [
        commit["iteration"]
        for commit in commits
        if commit["iteration"] <= 10
        or commit["iteration"] % 10 == 0
        or commit["iteration"] == limit
    ]
    found = {}
    for entry in sorted(out.iterdir()):
        if not (entry.name.startswith("result_") and entry.name.endswith(".vtu")):
            continue
        match = VTU_RE.match(entry.name)
        if not match:
            raise CampaignError(f"malformed VTU snapshot name: {entry.name}")
        iteration = int(match.group(1))
        if iteration not in snapshots:
            raise CampaignError(
                f"VTU {entry.name} is not a permitted committed snapshot"
            )
        found[iteration] = entry
    credited, missing, incomplete = [], [], []
    for iteration in snapshots:
        entry = found.get(iteration)
        last = iteration == snapshots[-1]
        if entry is None:
            if incomplete_allowed and last:
                missing.append(iteration)
                continue
            raise CampaignError(f"missing VTU snapshot result_{iteration}.vtu")
        _require_regular_file(entry, "VTU snapshot")
        size = entry.stat().st_size
        with entry.open("rb") as handle:
            head = handle.read(4096)
            handle.seek(max(0, size - 4096))
            tail = handle.read(4096)
        if b"<VTKFile" not in head or b"</VTKFile>" not in tail:
            if incomplete_allowed and last:
                incomplete.append(iteration)
                continue
            raise CampaignError(f"VTU snapshot {entry.name} is not VTKFile-shaped")
        credited.append({"name": entry.name, "sha256": sha256(entry)})
    return credited, missing, incomplete


def run(binary, case, out, max_seconds=900, limit=100):
    if type(max_seconds) is not int or not 1 <= max_seconds <= MAX_SECONDS:
        raise CampaignError(f"max_seconds must be an integer in [1,{MAX_SECONDS}]")
    if type(limit) is not int or not 1 <= limit <= MAX_LIMIT:
        raise CampaignError(f"limit must be an integer in [1,{MAX_LIMIT}]")
    binary = _require_regular_file(binary, "binary", executable=True)
    case = _require_regular_file(case, "case")
    binary_sha256 = sha256(binary)
    case_sha256 = sha256(case)
    out = _prepare_output_dir(out)

    omp = _omp_threads()
    env = {k: v for k, v in os.environ.items() if not k.startswith("CFDX_")}
    env.update(
        OMP_NUM_THREADS=str(omp),
        CFDX_V80_NATIVE_FACE_DEFECT="1",
        CFDX_SST_DIAGNOSTICS="1",
        CFDX_BFS_STAGE_TRACE="1",
    )
    cmd = [
        str(binary.resolve()),
        "--mesh",
        str(case.resolve()),
        "--experimental-sst",
        "--iterations",
        str(limit),
        "--output-dir",
        str(out.resolve()),
    ]
    stdout = out / "native.stdout"
    stderr = out / "native.stderr"
    start = time.monotonic()
    code, timed_out = _launch(cmd, env, stdout, stderr, max_seconds)
    if sha256(binary) != binary_sha256 or sha256(case) != case_sha256:
        raise CampaignError("binary or case changed during the run")

    incomplete_allowed = timed_out or code not in (0, 1)
    commits, fields, trials, rejected = _parse_ledger(
        stderr, limit, incomplete_allowed, timed_out
    )
    vtu_files, vtu_missing, vtu_incomplete = _check_vtu(
        out, commits, limit, incomplete_allowed
    )
    iterations = [commit["iteration"] for commit in commits]
    converged = bool(commits and commits[-1]["converged"])
    if timed_out:
        outcome = "incomplete_timeout"
    elif code not in (0, 1):
        outcome = "incomplete_native_error"
    elif code == 0 and (converged or len(commits) == limit):
        outcome = "converged"
    elif converged:
        outcome = "flow_converged_native_not_success"
    elif code == 1 and len(commits) == limit:
        outcome = "limit_reached_not_converged"
    else:
        outcome = "incomplete_early_exit"
    native_completed = outcome in ("converged", "limit_reached_not_converged")

    columns = [
        "iteration",
        "U",
        "U_global",
        "p_continuity",
        "k",
        "omega",
        "merit",
        "reverse_ux_cells",
        "ux_min",
        "ux_max",
        "pressure_min_pa",
        "pressure_max_pa",
        "pressure_span_pa",
    ]
    with (out / "accepted_100_monitor.csv").open("x", newline="") as handle:
        writer = csv.DictWriter(handle, columns)
        writer.writeheader()
        for commit in commits:
            row = {"iteration": commit["iteration"], **commit["raw"]}
            field = fields.get(commit["iteration"])
            for key in columns[7:]:
                row[key] = field["raw"][key] if field else ""
            writer.writerow(row)
    report = {
        "schema": "CFDX_V85_BFS20540_NATIVE_CAMPAIGN_1",
        "status": "not_finally_qualified",
        "campaign_outcome": outcome,
        "native_completed": native_completed,
        "converged": converged,
        "max_outer_requested": limit,
        "max_seconds": max_seconds,
        "omp_num_threads": omp,
        "outer_states_accepted": len(commits),
        "last_accepted_iteration": max(iterations, default=0),
        "native_process_code": code,
        "timed_out": timed_out,
        "elapsed_seconds": round(time.monotonic() - start, 2),
        "command": cmd,
        "committed_records": len(commits),
        "trial_records": len(trials),
        "rejected_proposals": rejected,
        "native_vtu_files": vtu_files,
        "native_vtu_missing": vtu_missing,
        "native_vtu_incomplete": vtu_incomplete,
        "native_stderr_sha256": sha256(stderr),
        "input_binary_sha256": binary_sha256,
        "input_case_sha256": case_sha256,
        "targets": [10, 20, 50, 100],
        "physical_validation": "none: provisional SST, final V8 criteria must be independently satisfied",
    }
    with (out / "campaign_report.json").open("x", encoding="utf-8") as handle:
        handle.write(json.dumps(report, indent=2) + "\n")
    return report


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    parser.add_argument("--binary", type=Path, required=True)
    parser.add_argument("--case", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--max-runtime", type=int, default=900)
    parser.add_argument("--max-outer", type=int, default=100)
    args = parser.parse_args(argv)
    try:
        report = run(args.binary, args.case, args.out, args.max_runtime, args.max_outer)
    except CampaignError as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 2
    print(json.dumps(report, indent=2))
    return 0 if report["native_completed"] else 2


if __name__ == "__main__":
    raise SystemExit(main())
