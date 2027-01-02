"""Run ONE bounded, private first SST transport on a given CFDX HDF5 case.

Stops immediately after the first SST_TRANSPORT_END (even if CFDX intends
nonlinear retries). It is a DIAGNOSTIC, never a convergence certification:
observing the strict producer END line is not outer acceptance, and the
manifest records committed/converged exactly as printed.

Fail-closed contract:
- the wall-clock bound must be an integer in [1, 3600] seconds;
- solver and case must be regular files (no symlink/FIFO/device), the
  solver executable, validated before any output is created;
- the output directory must be fresh (absent or empty, never a symlink);
  nothing pre-existing is overwritten or truncated;
- inherited ``CFDX_*`` environment is scrubbed so only the declared
  diagnostics alter the run;
- only the exact producer BEGIN/END lines count, at outer iteration 1,
  END after its BEGIN, iterations within the printed budget, residuals
  finite and nonnegative; a ``qualified=1`` claim anywhere before the END
  is refused; stdout/stderr and any single line are capped;
- hashes are taken before launch, and a solver or case changed during
  the run is reported instead of credited.
"""

import argparse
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

MAX_SECONDS = 3600
MAX_LINE_BYTES = 1024 * 1024
MAX_STREAM_BYTES = 64 * 1024 * 1024

_INT = r"(?:0|[1-9][0-9]*)"
_NUM = r"-?(?:0|[1-9][0-9]*)(?:\.[0-9]+)?(?:[eE][+-]?[0-9]+)?"
BEGIN_RE = re.compile(
    rf"^BFS_PHASE_V10 iteration=({_INT}) phase=SST_TRANSPORT_BEGIN "
    rf"budget=({_INT}) target=({_NUM})$"
)
END_RE = re.compile(
    rf"^BFS_PHASE_V10 iteration=({_INT}) phase=SST_TRANSPORT_END "
    rf"committed=([01]) converged=([01]) iterations=({_INT}) "
    rf"k_residual=({_NUM}) omega_residual=({_NUM}) "
    rf"k_floor_events=({_INT}) omega_floor_events=({_INT})$"
)


class FirstTransactionError(RuntimeError):
    """Clean refusal: invalid input, incoherent evidence, or capped stream."""


def _require_regular_file(path, label, executable=False):
    path = Path(path)
    try:
        info = path.lstat()
    except OSError as exc:
        raise FirstTransactionError(f"{label} is not accessible: {path}") from exc
    if stat.S_ISLNK(info.st_mode) or not stat.S_ISREG(info.st_mode):
        raise FirstTransactionError(
            f"{label} must be a regular file, not a link: {path}"
        )
    if executable and not os.access(path, os.X_OK):
        raise FirstTransactionError(f"{label} is not executable: {path}")
    return path


def sha256(path):
    """SHA-256 of a regular file, read through a no-follow descriptor."""
    path = _require_regular_file(path, "hashed file")
    h = hashlib.sha256()
    fd = os.open(path, os.O_RDONLY | getattr(os, "O_NOFOLLOW", 0))
    try:
        if not stat.S_ISREG(os.fstat(fd).st_mode):
            raise FirstTransactionError(f"hashed file is not regular: {path}")
        while True:
            block = os.read(fd, 1024 * 1024)
            if not block:
                break
            h.update(block)
    finally:
        os.close(fd)
    return h.hexdigest()


def _prepare_output_dir(output):
    output = Path(output)
    if output.is_symlink():
        raise FirstTransactionError(f"output directory must not be a symlink: {output}")
    if output.exists():
        if not output.is_dir() or any(output.iterdir()):
            raise FirstTransactionError(
                f"output directory must be absent or empty: {output}"
            )
    else:
        try:
            output.mkdir(parents=True)
        except OSError as exc:
            raise FirstTransactionError(
                f"cannot create output directory: {output}"
            ) from exc
    return output


def _parse_begin(line):
    match = BEGIN_RE.match(line)
    if not match:
        return None
    iteration, budget, target = (
        int(match.group(1)),
        int(match.group(2)),
        float(match.group(3)),
    )
    if iteration != 1:
        raise FirstTransactionError("SST BEGIN is not the first outer iteration")
    if budget < 1:
        raise FirstTransactionError("SST BEGIN budget must be positive")
    if not math.isfinite(target) or target <= 0:
        raise FirstTransactionError("SST BEGIN target must be finite and positive")
    return budget


def _parse_end(line, budget):
    match = END_RE.match(line)
    if not match:
        return None
    iteration, iterations = int(match.group(1)), int(match.group(4))
    k_residual, omega_residual = float(match.group(5)), float(match.group(6))
    if iteration != 1:
        raise FirstTransactionError("SST END is not the first outer iteration")
    if not 1 <= iterations <= budget:
        raise FirstTransactionError("SST END iterations exceed the printed budget")
    if not (
        math.isfinite(k_residual)
        and math.isfinite(omega_residual)
        and k_residual >= 0
        and omega_residual >= 0
    ):
        raise FirstTransactionError("SST END residuals must be finite and nonnegative")
    return {
        "sst_committed": match.group(2) == "1",
        "sst_converged": match.group(3) == "1",
        "sst_iterations": iterations,
        "sst_k_residual": k_residual,
        "sst_omega_residual": omega_residual,
        "sst_k_floor_events": int(match.group(7)),
        "sst_omega_floor_events": int(match.group(8)),
    }


def _stop(child):
    """Stop the whole process group so no retry survives the diagnostic."""
    if child.poll() is None:
        for sig, grace in ((signal.SIGTERM, 2.0), (signal.SIGKILL, 5.0)):
            try:
                os.killpg(child.pid, sig)
            except (ProcessLookupError, PermissionError):
                break
            try:
                child.wait(timeout=grace)
                break
            except subprocess.TimeoutExpired:
                continue
    return child.wait()


def run(solver, case, output, seconds=240):
    if type(seconds) is not int or not 1 <= seconds <= MAX_SECONDS:
        raise FirstTransactionError(
            f"timeout must be an integer in [1,{MAX_SECONDS}] seconds"
        )
    solver = _require_regular_file(solver, "solver", executable=True)
    case = _require_regular_file(case, "case")
    solver_sha256 = sha256(solver)
    case_sha256 = sha256(case)
    output = _prepare_output_dir(output)

    env = {k: v for k, v in os.environ.items() if not k.startswith("CFDX_")}
    env.update(
        CFDX_V80_NATIVE_FACE_DEFECT="1",
        CFDX_SST_DIAGNOSTICS="1",
        CFDX_BFS_STAGE_TRACE="1",
    )
    cmd = [
        str(solver.resolve()),
        "--mesh",
        str(case.resolve()),
        "--experimental-sst",
        "--iterations",
        "1",
        "--output-dir",
        str(output),
    ]
    stderr = output / "native_first_sst.stderr"
    stdout = output / "native_first_sst.stdout"
    start = time.monotonic()
    deadline = start + seconds
    budget = None
    end_evidence = None
    protocol_error = None
    timed_out = False
    with stdout.open("xb") as stdout_file, stderr.open("xb") as stderr_file:
        try:
            child = subprocess.Popen(
                cmd,
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
                env=env,
                start_new_session=True,
            )
        except OSError as exc:
            raise FirstTransactionError(f"cannot launch solver: {exc}") from exc
        selector = selectors.DefaultSelector()
        streams = {}
        for stream, sink in ((child.stdout, stdout_file), (child.stderr, stderr_file)):
            selector.register(stream, selectors.EVENT_READ)
            streams[stream.fileno()] = {
                "stream": stream,
                "sink": sink,
                "buffer": b"",
                "total": 0,
                "is_stderr": stream is child.stderr,
            }
        try:
            while end_evidence is None and protocol_error is None:
                remaining = deadline - time.monotonic()
                if remaining <= 0:
                    timed_out = True
                    break
                if not selector.get_map():
                    break
                events = selector.select(timeout=min(0.25, remaining))
                if not events:
                    if child.poll() is not None:
                        break
                    continue
                for key, _ in events:
                    state = streams[key.fd]
                    chunk = os.read(key.fd, 32768)
                    if not chunk:
                        selector.unregister(key.fileobj)
                        continue
                    state["total"] += len(chunk)
                    if state["total"] > MAX_STREAM_BYTES:
                        protocol_error = "solver stream exceeds the size cap"
                        break
                    state["sink"].write(chunk)
                    state["sink"].flush()
                    if not state["is_stderr"]:
                        continue
                    state["buffer"] += chunk
                    if len(state["buffer"]) > MAX_LINE_BYTES and (
                        b"\n" not in state["buffer"]
                    ):
                        protocol_error = "solver stderr line exceeds the size cap"
                        break
                    while b"\n" in state["buffer"]:
                        raw_line, state["buffer"] = state["buffer"].split(b"\n", 1)
                        if len(raw_line) > MAX_LINE_BYTES:
                            protocol_error = "solver stderr line exceeds the size cap"
                            break
                        try:
                            line = raw_line.decode("utf-8").rstrip("\r")
                        except UnicodeDecodeError:
                            if b"SST_TRANSPORT" in raw_line:
                                protocol_error = "SST trace line is not UTF-8"
                            continue
                        if "qualified=1" in line.split():
                            protocol_error = "solver log claims qualification"
                            break
                        if "SST_TRANSPORT_BEGIN" in line:
                            if budget is not None:
                                protocol_error = "duplicate SST_TRANSPORT_BEGIN line"
                                break
                            try:
                                budget = _parse_begin(line)
                            except FirstTransactionError as exc:
                                protocol_error = str(exc)
                            if budget is None and protocol_error is None:
                                protocol_error = "malformed SST_TRANSPORT_BEGIN line"
                            if protocol_error is not None:
                                break
                        elif "SST_TRANSPORT_END" in line:
                            if budget is None:
                                protocol_error = "SST_TRANSPORT_END without its BEGIN"
                                break
                            try:
                                end_evidence = _parse_end(line, budget)
                            except FirstTransactionError as exc:
                                protocol_error = str(exc)
                            if end_evidence is None and protocol_error is None:
                                protocol_error = "malformed SST_TRANSPORT_END line"
                            break
                    if end_evidence is not None or protocol_error is not None:
                        break
        finally:
            process_exit = _stop(child)
            # Preserve whatever the child already wrote before the stop.
            for state in streams.values():
                fd = state["stream"].fileno()
                os.set_blocking(fd, False)
                while state["total"] <= MAX_STREAM_BYTES:
                    try:
                        chunk = os.read(fd, 32768)
                    except BlockingIOError:
                        break
                    if not chunk:
                        break
                    state["total"] += len(chunk)
                    state["sink"].write(chunk)
                state["sink"].flush()
            selector.close()
            child.stdout.close()
            child.stderr.close()
    if protocol_error is None and (
        sha256(solver) != solver_sha256 or sha256(case) != case_sha256
    ):
        protocol_error = "solver or case changed during the run"
        end_evidence = None
    status = {
        "version": "V82-first-private-sst",
        "solver_sha256": solver_sha256,
        "case_sha256": case_sha256,
        "first_sst_end_observed": end_evidence is not None,
        "process_exit_after_diagnostic_stop": process_exit,
        "elapsed_s": round(time.monotonic() - start, 2),
        "outer_convergence_qualified": False,
        "reason": "bounded first private transaction; NOT a physical solution",
        "timed_out": timed_out,
        "protocol_error": protocol_error,
        "stderr": str(stderr),
        "stdout": str(stdout),
    }
    if end_evidence is not None:
        status.update(end_evidence)
    text = json.dumps(status, indent=2)
    with (output / "diagnostic_manifest_v82.json").open(
        "x", encoding="utf-8"
    ) as handle:
        handle.write(text + "\n")
    print(text)
    if end_evidence is None:
        raise FirstTransactionError(
            protocol_error or "first native SST transaction incomplete"
        )
    return status


def main(argv=None):
    parser = argparse.ArgumentParser(allow_abbrev=False)
    parser.add_argument("--solver", required=True)
    parser.add_argument("--case", required=True)
    parser.add_argument("--out", required=True)
    parser.add_argument("--timeout", type=int, default=240)
    args = parser.parse_args(argv)
    try:
        run(args.solver, args.case, args.out, args.timeout)
    except FirstTransactionError as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
