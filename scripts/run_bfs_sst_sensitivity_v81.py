"""Bounded, first-private-SST-cycle sensitivity runner for an existing CFDX case.

No change to convergence tolerances or physical models. A truncated run is NOT
certification. Designed to observe only the first private SST cycle, including
a rejected candidate: observing its strict producer END line is not outer
acceptance, and the verdict records committed/converged exactly as printed.

Fail-closed contract:
- the SST budget must satisfy the production solver range [10, 2000], capped
  here at 800, and the wall-clock bound must be in [1, 3600] seconds;
- source case and solver must be regular files (no symlink/FIFO/device),
  the solver executable, validated before any output is created;
- the output directory must be fresh (absent or empty, never a symlink);
  nothing pre-existing is overwritten, and the source case is never the
  variant destination;
- ``case_setup_json`` is strict JSON (no duplicate keys, no NaN/Infinity,
  ``numerics.raw_settings`` a string-to-string mapping) validated before
  the variant file is created; external/soft HDF5 links are refused;
- inherited ``CFDX_*`` environment is scrubbed so only the declared
  diagnostics alter the run;
- only the exact producer BEGIN/END lines count, with the requested budget
  and outer iteration 1; stdout/stderr and any single line are capped;
- hashes are taken before launch, and a changed source case is reported.
"""

import argparse
import hashlib
import json
import math
import os
import re
import selectors
import stat
import subprocess
import sys
import tempfile
import time
from pathlib import Path

MIN_BUDGET = 10  # production_solver rejects sst_transport_max_iterations < 10
MAX_BUDGET = 800
MAX_SECONDS = 3600
MAX_CASE_SETUP_BYTES = 16 * 1024 * 1024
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


class SensitivityError(RuntimeError):
    """Clean refusal: invalid input, incoherent evidence, or capped stream."""


def _require_regular_file(path, label, executable=False):
    path = Path(path)
    try:
        info = path.lstat()
    except OSError as exc:
        raise SensitivityError(f"{label} is not accessible: {path}") from exc
    if stat.S_ISLNK(info.st_mode) or not stat.S_ISREG(info.st_mode):
        raise SensitivityError(f"{label} must be a regular file, not a link: {path}")
    if executable and not os.access(path, os.X_OK):
        raise SensitivityError(f"{label} is not executable: {path}")
    return path


def hexdigest(path):
    """SHA-256 of a regular file, read through a no-follow descriptor."""
    path = _require_regular_file(path, "hashed file")
    h = hashlib.sha256()
    fd = os.open(path, os.O_RDONLY | getattr(os, "O_NOFOLLOW", 0))
    try:
        if not stat.S_ISREG(os.fstat(fd).st_mode):
            raise SensitivityError(f"hashed file is not regular: {path}")
        while True:
            block = os.read(fd, 1024 * 1024)
            if not block:
                break
            h.update(block)
    finally:
        os.close(fd)
    return h.hexdigest()


def _validate_variant(iterations, molecular, newton, omega_first):
    if type(iterations) is not int or not MIN_BUDGET <= iterations <= MAX_BUDGET:
        raise SensitivityError(
            f"diagnostic SST budget must be an integer in "
            f"[{MIN_BUDGET},{MAX_BUDGET}] (production solver minimum is "
            f"{MIN_BUDGET})"
        )
    for label, value in (
        ("molecular", molecular),
        ("omega_newton_sink", newton),
        ("omega_first", omega_first),
    ):
        if type(value) is not bool:
            raise SensitivityError(f"{label} must be a boolean")


def _strict_json(text):
    def no_duplicates(pairs):
        obj = {}
        for key, value in pairs:
            if key in obj:
                raise SensitivityError(f"duplicate key in case_setup_json: {key!r}")
            obj[key] = value
        return obj

    def no_constant(name):
        raise SensitivityError(f"non-finite constant in case_setup_json: {name}")

    try:
        return json.loads(
            text, object_pairs_hook=no_duplicates, parse_constant=no_constant
        )
    except SensitivityError:
        raise
    except (ValueError, RecursionError) as exc:
        raise SensitivityError("case_setup_json is not strict JSON") from exc


def _read_case_setup(h5):
    if "case_setup_json" not in h5.attrs:
        raise SensitivityError("source case has no case_setup_json attribute")
    raw = h5.attrs["case_setup_json"]
    if isinstance(raw, bytes):
        if len(raw) > MAX_CASE_SETUP_BYTES:
            raise SensitivityError("case_setup_json exceeds the size cap")
        try:
            raw = raw.decode("utf-8")
        except UnicodeDecodeError as exc:
            raise SensitivityError("case_setup_json is not valid UTF-8") from exc
    if not isinstance(raw, str) or len(raw.encode("utf-8")) > MAX_CASE_SETUP_BYTES:
        raise SensitivityError("case_setup_json must be bounded text")
    settings = _strict_json(raw)
    if not isinstance(settings, dict):
        raise SensitivityError("case_setup_json must be a JSON object")
    numerics = settings.get("numerics")
    if not isinstance(numerics, dict):
        raise SensitivityError("case_setup_json has no numerics object")
    raw_settings = numerics.get("raw_settings")
    if not isinstance(raw_settings, dict) or not all(
        isinstance(k, str) and isinstance(v, str) for k, v in raw_settings.items()
    ):
        raise SensitivityError(
            "case_setup_json numerics.raw_settings must map strings to strings"
        )
    return settings


def _refuse_indirect_links(h5):
    import h5py

    def check(name):
        link = h5.get(name, getlink=True)
        if isinstance(link, (h5py.ExternalLink, h5py.SoftLink)):
            raise SensitivityError(
                f"source case contains an indirect HDF5 link: {name}"
            )

    for key in h5:
        check(key)
    h5.visit(check)


def change_case(source, destination, iterations, molecular, newton, omega_first):
    """Write the variant case; never overwrite, never truncate the source."""
    import h5py

    _validate_variant(iterations, molecular, newton, omega_first)
    source = _require_regular_file(source, "source case")
    destination = Path(destination)
    if os.path.lexists(destination):
        raise SensitivityError(f"destination already exists: {destination}")
    if not destination.parent.is_dir() or destination.parent.is_symlink():
        raise SensitivityError(
            f"destination parent must be an existing directory: {destination.parent}"
        )
    # Validate the source completely before creating anything.
    try:
        with h5py.File(source, "r") as old:
            _refuse_indirect_links(old)
            settings = _read_case_setup(old)
    except SensitivityError:
        raise
    except Exception as exc:
        raise SensitivityError(f"source case is not readable HDF5: {exc}") from exc
    raw = settings["numerics"]["raw_settings"]
    raw.update(
        {
            "sst_transport_max_iterations": str(iterations),
            "sst_molecular_wall_diffusion": str(molecular).lower(),
            "sst_omega_newton_sink": str(newton).lower(),
            "sst_sequential_omega_first": str(omega_first).lower(),
        }
    )
    # Do not alter pressure, momentum, SST acceptance thresholds, wall
    # omega factor, Rhie-Chow, or source physics coefficients.
    fd, tmp_name = tempfile.mkstemp(
        dir=destination.parent, prefix=".sensitivity-", suffix=".tmp"
    )
    os.close(fd)
    tmp = Path(tmp_name)
    try:
        with h5py.File(source, "r") as old, h5py.File(tmp, "w") as new:
            for key in old:
                old.copy(key, new)
            for key, value in old.attrs.items():
                new.attrs[key] = value
            new.attrs["case_setup_json"] = json.dumps(settings)
        with h5py.File(tmp, "r") as check:
            written = _read_case_setup(check)["numerics"]["raw_settings"]
        for key in (
            "sst_transport_max_iterations",
            "sst_molecular_wall_diffusion",
            "sst_omega_newton_sink",
            "sst_sequential_omega_first",
        ):
            if written.get(key) != raw[key]:
                raise SensitivityError(f"variant case verification failed: {key}")
        # Publish without overwriting: link fails if the name appeared.
        os.link(tmp, destination)
    except SensitivityError:
        raise
    except Exception as exc:
        raise SensitivityError(f"cannot write variant case: {exc}") from exc
    finally:
        tmp.unlink(missing_ok=True)
    return destination


def _prepare_output_dir(root):
    if root.is_symlink():
        raise SensitivityError(f"output directory must not be a symlink: {root}")
    if root.exists():
        if not root.is_dir() or any(root.iterdir()):
            raise SensitivityError(f"output directory must be absent or empty: {root}")
    else:
        root.mkdir(parents=True)
    return root


def _parse_end(line, budget):
    match = END_RE.match(line)
    if not match:
        return None
    iteration, committed, converged, iterations = (
        int(match.group(1)),
        match.group(2) == "1",
        match.group(3) == "1",
        int(match.group(4)),
    )
    k_residual, omega_residual = float(match.group(5)), float(match.group(6))
    if iteration != 1:
        raise SensitivityError("SST END is not the first outer iteration")
    if not 1 <= iterations <= budget:
        raise SensitivityError("SST END iterations exceed the requested budget")
    if not (
        math.isfinite(k_residual)
        and math.isfinite(omega_residual)
        and k_residual >= 0
        and omega_residual >= 0
    ):
        raise SensitivityError("SST END residuals must be finite and nonnegative")
    return {
        "sst_committed": committed,
        "sst_converged": converged,
        "sst_iterations": iterations,
        "sst_k_residual": k_residual,
        "sst_omega_residual": omega_residual,
        "sst_k_floor_events": int(match.group(7)),
        "sst_omega_floor_events": int(match.group(8)),
    }


def launch(args):
    _validate_variant(
        args.iterations, args.molecular, args.omega_newton, args.omega_first
    )
    if type(args.seconds) is not int or not 1 <= args.seconds <= MAX_SECONDS:
        raise SensitivityError(f"--seconds must be an integer in [1,{MAX_SECONDS}]")
    source = _require_regular_file(args.case, "source case")
    solver = _require_regular_file(args.solver, "solver", executable=True)
    solver_sha256 = hexdigest(solver)
    source_sha256 = hexdigest(source)

    root = _prepare_output_dir(Path(args.output_dir))
    target = root / "sensitivity.cfdx.h5"
    change_case(
        source,
        target,
        args.iterations,
        args.molecular,
        args.omega_newton,
        args.omega_first,
    )
    variant_sha256 = hexdigest(target)

    env = {k: v for k, v in os.environ.items() if not k.startswith("CFDX_")}
    env.update(
        {
            "CFDX_V80_NATIVE_FACE_DEFECT": "1",
            "CFDX_SST_DIAGNOSTICS": "1",
            "CFDX_BFS_STAGE_TRACE": "1",
            "OMP_NUM_THREADS": "2",
        }
    )
    cmd = [
        str(solver.resolve()),
        "--mesh",
        str(target.resolve()),
        "--experimental-sst",
        "--iterations",
        "1",
        "--output-dir",
        str(root / "outputs"),
    ]
    start = time.monotonic()
    deadline = start + args.seconds
    end_evidence = None
    protocol_error = None
    timed_out = False
    child_exited_without_end = False
    seen_begin = False
    with (
        (root / "native.stdout").open("xb") as stdout_file,
        (root / "native.stderr").open("xb") as stderr_file,
    ):
        child = subprocess.Popen(
            cmd,
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            env=env,
        )
        selector = selectors.DefaultSelector()
        streams = {}
        for stream, sink in (
            (child.stdout, stdout_file),
            (child.stderr, stderr_file),
        ):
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
                    if child.poll() is not None and not selector.get_map():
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
                        if "SST_TRANSPORT_BEGIN" in line:
                            match = BEGIN_RE.match(line)
                            if (
                                not match
                                or int(match.group(1)) != 1
                                or int(match.group(2)) != args.iterations
                                or float(match.group(3)) != 1e-8
                                or seen_begin
                            ):
                                protocol_error = "incoherent SST_TRANSPORT_BEGIN line"
                                break
                            seen_begin = True
                        elif "SST_TRANSPORT_END" in line:
                            if not seen_begin:
                                protocol_error = "SST_TRANSPORT_END without its BEGIN"
                                break
                            try:
                                end_evidence = _parse_end(line, args.iterations)
                            except SensitivityError as exc:
                                protocol_error = str(exc)
                            if end_evidence is None and protocol_error is None:
                                protocol_error = "malformed SST_TRANSPORT_END line"
                            break
                    if end_evidence is not None or protocol_error is not None:
                        break
        finally:
            if child.poll() is None:
                child.terminate()
                try:
                    child.wait(timeout=2.0)
                except subprocess.TimeoutExpired:
                    child.kill()
                    child.wait(timeout=5.0)
            else:
                child.wait()
            selector.close()
            child.stdout.close()
            child.stderr.close()
    if end_evidence is None and not timed_out and protocol_error is None:
        child_exited_without_end = True
    source_changed = hexdigest(source) != source_sha256
    if source_changed and protocol_error is None:
        protocol_error = "source case changed during the run"
    verdict = {
        "provenance": "native CFDX private SST cycle; no accepted flow state",
        "solver_sha256": solver_sha256,
        "source_h5_sha256": source_sha256,
        "variant_h5_sha256": variant_sha256,
        "variant": {
            "molecular": args.molecular,
            "omega_newton_sink": args.omega_newton,
            "omega_first": args.omega_first,
            "sst_budget": args.iterations,
        },
        "full_SST_TRANSPORT_END_seen": end_evidence is not None,
        "timeout_or_incomplete": end_evidence is None,
        "timed_out": timed_out,
        "child_exited_without_end": child_exited_without_end,
        "protocol_error": protocol_error,
        "outer_accepted": False,
        "elapsed_seconds": time.monotonic() - start,
        "native_returncode_after_stopping": child.returncode,
    }
    if end_evidence is not None:
        verdict.update(end_evidence)
    text = json.dumps(verdict, indent=2) + "\n"
    with (root / "verdict.json").open("x", encoding="utf-8") as handle:
        handle.write(text)
    print(text, end="")
    return 0 if end_evidence is not None and protocol_error is None else 2


def main(argv=None):
    parser = argparse.ArgumentParser()
    parser.add_argument("--case", required=True)
    parser.add_argument("--solver", required=True)
    parser.add_argument("--output-dir", required=True)
    parser.add_argument("--iterations", type=int, default=40)
    parser.add_argument("--seconds", type=int, default=90)
    parser.add_argument("--molecular", action="store_true")
    parser.add_argument("--omega-newton", action="store_true")
    parser.add_argument("--omega-first", action="store_true")
    args = parser.parse_args(argv)
    try:
        return launch(args)
    except SensitivityError as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
