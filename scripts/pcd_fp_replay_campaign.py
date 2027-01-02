"""Compare native PCD Fp preconditioners on exactly the SAME captured systems.

Each capture is a byte-exact production CSR, RHS and initial iterate. Results
are diagnostic and never qualify the COUPLED solver or a physical benchmark.
No silent fallbacks, fictitious convergence, or changed physical thresholds.

The replay executable (tests/validation/test_pcd_fp_replay.cpp) emits exactly
26 JSON fields per method, in METHODS order, with SolverStatus 0..3 and
non-finite doubles printed as the -1 sentinel. Anything else -- a forged,
truncated, reordered or internally inconsistent report, a malformed CFP01
capture, or a capture/executable mutated during the run -- is refused
fail-closed instead of being promoted into the campaign report. A row that
carries an error (setup failure or exception) is kept as data but can never
meet the true-residual tolerance.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import io
import json
import math
import os
import re
import selectors
import stat
import struct
import subprocess
import sys
import tempfile
from pathlib import Path

METHODS = (
    "ilu0",
    "ilu0_equilibrated",
    "amg",
    "amg_robust",
    "amg_equilibrated",
    "amg_sa",
    "amg_lines",
    "amg_semicoarsen",
    "jacobi",
)

# Field order printed by print_json() in tests/validation/test_pcd_fp_replay.cpp.
_ROW_KEYS = (
    "capture",
    "method",
    "rows",
    "nnz",
    "setup_ok",
    "setup_seconds",
    "first_seconds",
    "second_seconds",
    "preconditioner_probe_ok",
    "probe_correction_l2",
    "probe_A_correction_l2",
    "bounded_action_fallbacks",
    "probe_cosine",
    "first_status",
    "first_iterations",
    "first_true_relative_rhs",
    "first_true_relative_initial",
    "first_true_l2",
    "second_attempted",
    "second_improved",
    "second_status",
    "second_iterations",
    "best_true_relative_rhs",
    "best_true_l2",
    "total_seconds_two_passes",
    "error",
)
_BOOL_KEYS = (
    "setup_ok",
    "preconditioner_probe_ok",
    "second_attempted",
    "second_improved",
)
# Doubles the producer prints through safe(): finite, or exactly -1 when the
# underlying value was non-finite. -1 is a sentinel, never a small residual.
_SENTINEL_KEYS = (
    "setup_seconds",
    "first_seconds",
    "second_seconds",
    "probe_correction_l2",
    "probe_A_correction_l2",
    "first_true_relative_rhs",
    "first_true_relative_initial",
    "first_true_l2",
    "best_true_relative_rhs",
    "best_true_l2",
    "total_seconds_two_passes",
)
_MAX_CAPTURES = 1024
_MAX_PATH_CHARS = 4096
_MAX_ROWS = 1_000_000  # pcd_fp_capture.h read bound
_MAX_NNZ = 20_000_000  # pcd_fp_capture.h read bound
_MAX_BUDGET = 5000  # test_pcd_fp_replay.cpp main() bound
_MAX_STDOUT_CHARS = 1024 * 1024
_MAX_STDERR_BYTES = 64 * 1024
_MAX_ERROR_CHARS = 4096
_MAX_DIGEST_BYTES = 2 * 1024 * 1024 * 1024
_INT_TOKEN = re.compile(r"(?:0|[1-9][0-9]*)\Z")
_FLOAT_TOKEN = re.compile(r"(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[eE][+-]?[0-9]+)?\Z")
_OPTIONS = {
    "--capture",
    "--capture-dir",
    "--executable",
    "--output-dir",
    "--budget",
    "--tolerance",
    "--require-all-true-residuals",
}


def _checked_path(value: object, what: str) -> str:
    if isinstance(value, (str, os.PathLike)):
        text = os.fspath(value)
        if type(text) is not str:
            raise TypeError(f"{what} must be a text path")
    else:
        raise TypeError(f"{what} must be a text path")
    if not text or len(text) > _MAX_PATH_CHARS or "\x00" in text:
        raise ValueError(f"{what} must be a bounded non-empty path")
    if any(ord(char) < 0x20 or ord(char) == 0x7F for char in text):
        raise ValueError(f"{what} must not contain control characters")
    return text


def _open_regular(text: str, what: str) -> tuple[int, os.stat_result]:
    # O_NONBLOCK so a FIFO/device can never hang the audit; the fstat check
    # then refuses anything that is not a plain regular file.
    fd = os.open(text, os.O_RDONLY | os.O_NONBLOCK | os.O_CLOEXEC)
    try:
        info = os.fstat(fd)
        if not stat.S_ISREG(info.st_mode):
            raise ValueError(f"{what} is not a regular file: {text}")
    except BaseException:
        os.close(fd)
        raise
    return fd, info


def _digest_fd(fd: int, size: int, what: str) -> str:
    if size > _MAX_DIGEST_BYTES:
        raise ValueError(f"{what} is too large to digest")
    os.lseek(fd, 0, os.SEEK_SET)
    h = hashlib.sha256()
    total = 0
    while block := os.read(fd, 1024 * 1024):
        total += len(block)
        if total > size:
            raise ValueError(f"{what} changed size while being read")
        h.update(block)
    if total != size:
        raise ValueError(f"{what} changed size while being read")
    return h.hexdigest()


def digest(path: Path) -> str:
    text = _checked_path(path, "digest path")
    fd, info = _open_regular(text, "digest path")
    try:
        return _digest_fd(fd, info.st_size, "digest path")
    finally:
        os.close(fd)


def _capture_info(text: str) -> tuple[int, int, str, tuple[int, int]]:
    """Validate the CFP01 header/exact size and digest one capture."""
    fd, info = _open_regular(text, "capture")
    try:
        header = os.pread(fd, 24, 0)
        if len(header) != 24 or header[:8] != b"CFDXFP01":
            raise ValueError(f"{text}: not a CFDXFP01 capture")
        n, nnz = struct.unpack("<QQ", header[8:24])
        if not 1 <= n <= _MAX_ROWS or not n <= nnz <= _MAX_NNZ:
            raise ValueError(f"{text}: unreasonable CFP01 dimensions")
        # magic + counts + (n+1) uint32 offsets + nnz uint32 columns
        # + nnz doubles + rhs/initial doubles (pcd_fp_capture.h).
        if info.st_size != 28 + 20 * n + 12 * nnz:
            raise ValueError(f"{text}: CFP01 size does not match its header")
        sha = _digest_fd(fd, info.st_size, "capture")
        return n, nnz, sha, (info.st_dev, info.st_ino)
    finally:
        os.close(fd)


def _executable_info(text: str) -> tuple[str, tuple[int, int], int]:
    try:
        fd, info = _open_regular(text, "replay executable")
    except (FileNotFoundError, NotADirectoryError):
        raise ValueError("missing replay executable or production captures") from None
    try:
        sha = _digest_fd(fd, info.st_size, "replay executable")
        return sha, (info.st_dev, info.st_ino), info.st_mode
    finally:
        os.close(fd)


def _checked_controls(budget: object, tolerance: object) -> tuple[int, float]:
    if type(budget) is not int or not 1 <= budget <= _MAX_BUDGET:
        raise ValueError("invalid replay controls")
    if (
        type(tolerance) not in (int, float)
        or not math.isfinite(tolerance)
        or not 1e-14 <= tolerance <= 1e-4
    ):
        raise ValueError("invalid replay controls")
    return budget, float(tolerance)


def _is_number(value: object) -> bool:
    return type(value) in (int, float) and math.isfinite(value)


def _validate_row(
    row: dict, capture_text: str, n: int, nnz: int, budget: int, tolerance: float
) -> dict:
    def bad(reason: str) -> ValueError:
        return ValueError(f"{capture_text}: {reason}")

    if set(row) != set(_ROW_KEYS):
        raise bad("replay row fields do not match the producer contract")
    if row["capture"] != capture_text:
        raise bad("replay row reports a different capture")
    if type(row["rows"]) is not int or type(row["nnz"]) is not int:
        raise bad("replay dimensions must be integers")
    if row["rows"] != n or row["nnz"] != nnz:
        raise bad("replay dimensions disagree with the CFP01 capture header")
    for key in _BOOL_KEYS:
        if type(row[key]) is not bool:
            raise bad(f"{key} must be a boolean")
    for key in _SENTINEL_KEYS:
        value = row[key]
        if not _is_number(value) or not (value >= 0 or value == -1):
            raise bad(f"{key} must be finite and non-negative or the -1 sentinel")
    cosine = row["probe_cosine"]
    if not _is_number(cosine) or not -1.0 - 1e-9 <= cosine <= 1.0 + 1e-9:
        raise bad("probe_cosine is outside [-1, 1]")
    fallbacks = row["bounded_action_fallbacks"]
    if type(fallbacks) is not int or not 0 <= fallbacks <= 1_000_000_000:
        raise bad("bounded_action_fallbacks must be a bounded count")
    for key in ("first_status", "second_status"):
        if type(row[key]) is not int or not 0 <= row[key] <= 3:
            raise bad(f"{key} must be a SolverStatus in 0..3")
    for key in ("first_iterations", "second_iterations"):
        if type(row[key]) is not int or not 0 <= row[key] <= budget:
            raise bad(f"{key} must be within the iteration budget")
    error = row["error"]
    if (
        type(error) is not str
        or len(error) > _MAX_ERROR_CHARS
        or any(ord(char) < 0x20 or ord(char) == 0x7F for char in error)
    ):
        raise bad("error must be bounded printable text")

    components = (row["setup_seconds"], row["first_seconds"], row["second_seconds"])
    total = row["total_seconds_two_passes"]
    if any(value == -1 for value in components):
        if total != -1:
            raise bad("total_seconds_two_passes hides a non-finite component")
    elif total == -1:
        if math.isfinite(sum(components)):
            raise bad("total_seconds_two_passes is a spurious sentinel")
    elif abs(total - sum(components)) > 1e-9 * max(1.0, total):
        raise bad("total_seconds_two_passes is not the sum of the passes")

    if not row["preconditioner_probe_ok"] and (
        row["probe_correction_l2"] != 0
        or row["probe_A_correction_l2"] != 0
        or cosine != 0
    ):
        raise bad("failed preconditioner probe reports probe values")
    if row["probe_A_correction_l2"] == 0 and cosine != 0:
        raise bad("probe_cosine without a probe correction")

    # Setup failure or an exception before setup completed: the producer
    # returns the default-constructed result (status 3, zero residuals).
    if not row["setup_ok"] and (
        not error
        or row["first_status"] != 3
        or row["second_status"] != 3
        or row["first_iterations"] != 0
        or row["second_iterations"] != 0
        or row["first_seconds"] != 0
        or row["second_seconds"] != 0
        or row["preconditioner_probe_ok"]
        or row["second_attempted"]
        or row["second_improved"]
        or fallbacks != 0
        or row["first_true_relative_rhs"] != 0
        or row["first_true_relative_initial"] != 0
        or row["first_true_l2"] != 0
        or row["best_true_relative_rhs"] != 0
        or row["best_true_l2"] != 0
    ):
        raise bad("setup failure row does not carry producer defaults")

    first_rel = row["first_true_relative_rhs"]
    best_rel = row["best_true_relative_rhs"]
    first_l2 = row["first_true_l2"]
    best_l2 = row["best_true_l2"]
    if row["second_improved"] and not row["second_attempted"]:
        raise bad("second pass improved without being attempted")
    if (
        row["second_attempted"]
        and first_rel >= 0
        and first_rel < tolerance * (1 - 1e-12)
    ):
        # The producer only attempts a second pass above the tolerance.
        raise bad("second pass attempted below the tolerance")
    if not error:
        if not row["second_attempted"]:
            if (
                row["second_status"] != row["first_status"]
                or row["second_iterations"] != row["first_iterations"]
                or row["second_seconds"] != 0
                or best_rel != first_rel
                or best_l2 != first_l2
            ):
                raise bad("unattempted second pass does not copy the first")
        elif row["second_improved"]:
            if best_rel < 0 or best_l2 < 0:
                raise bad("improved second pass reports a sentinel residual")
            if (first_rel >= 0 and best_rel > first_rel) or (
                first_l2 >= 0 and best_l2 > first_l2
            ):
                raise bad("best residual is worse than the first pass")
            if not (
                first_rel == -1
                or first_l2 == -1
                or best_rel < first_rel
                or best_l2 < first_l2
            ):
                raise bad("improved second pass did not improve the residual")
        elif best_rel != first_rel or best_l2 != first_l2:
            # A non-improving second pass is reset to the first residual.
            raise bad("non-improving second pass does not keep the first residual")
    elif row["second_improved"]:
        raise bad("error row claims an improved second pass")

    record = {key: row[key] for key in _ROW_KEYS}
    eligible = row["setup_ok"] and not error
    record["first_meets_true_tolerance"] = bool(
        eligible and row["first_status"] == 0 and 0 <= first_rel <= tolerance
    )
    record["two_pass_meets_true_tolerance"] = bool(
        eligible
        and 0 <= best_rel <= tolerance
        and (
            row["first_status"] == 0
            or (
                row["second_attempted"]
                and row["second_improved"]
                and row["second_status"] == 0
            )
        )
    )
    return record


def _parse_int(token: str) -> int:
    if len(token.lstrip("-")) > 18:
        raise ValueError("integer field is out of range")
    return int(token)


def _parse_float(token: str) -> float:
    value = float(token)
    if not math.isfinite(value):
        raise ValueError("non-finite numeric field")
    if value == 0.0 and any(
        char in "123456789" for char in token.split("e")[0].split("E")[0]
    ):
        raise ValueError("numeric field underflows to zero")
    return value


def _object_no_duplicates(pairs: list) -> dict:
    obj = {}
    for key, value in pairs:
        if key in obj:
            raise ValueError(f"duplicate JSON field {key!r}")
        obj[key] = value
    return obj


def _parse_rows(stdout: str, capture_text: str) -> list[dict]:
    if len(stdout) > _MAX_STDOUT_CHARS:
        raise ValueError(f"{capture_text}: replay output is too large")
    if any((ord(char) < 0x20 and char != "\n") or ord(char) == 0x7F for char in stdout):
        raise ValueError(f"{capture_text}: replay output has control characters")
    lines = stdout.split("\n")
    if lines and lines[-1] == "":
        lines.pop()
    if len(lines) != len(METHODS) or any(not line.strip() for line in lines):
        raise ValueError(f"{capture_text}: incomplete or duplicate method report")
    rows = []
    for line, method in zip(lines, METHODS, strict=True):
        try:
            row = json.loads(
                line,
                object_pairs_hook=_object_no_duplicates,
                parse_int=_parse_int,
                parse_float=_parse_float,
                parse_constant=_raise_constant,
            )
        except ValueError as exc:
            raise ValueError(f"{capture_text}: invalid replay JSON: {exc}") from None
        if not isinstance(row, dict) or row.get("method") != method:
            raise ValueError(f"{capture_text}: incomplete or duplicate method report")
        rows.append(row)
    return rows


def _raise_constant(token: str) -> None:
    raise ValueError(f"non-finite JSON constant {token}")


def _run_bounded(
    executable_text: str, capture_text: str, budget: int, tolerance: float
) -> tuple[int, str, str]:
    """Run the replay executable with bounded stdout/stderr (no timeout: a
    legitimate campaign pass may legitimately take a long time)."""
    proc = subprocess.Popen(
        [executable_text, capture_text, str(budget), str(tolerance)],
        stdin=subprocess.DEVNULL,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
    )
    assert proc.stdout is not None and proc.stderr is not None
    out_fd, err_fd = proc.stdout.fileno(), proc.stderr.fileno()
    caps = {out_fd: _MAX_STDOUT_CHARS, err_fd: _MAX_STDERR_BYTES}
    chunks: dict[int, list[bytes]] = {fd: [] for fd in caps}
    sizes = dict.fromkeys(caps, 0)
    selector = selectors.DefaultSelector()
    for fd in caps:
        os.set_blocking(fd, False)
        selector.register(fd, selectors.EVENT_READ)
    try:
        while selector.get_map():
            for key, _mask in selector.select():
                block = os.read(key.fd, 65536)
                if not block:
                    selector.unregister(key.fd)
                    continue
                sizes[key.fd] += len(block)
                if sizes[key.fd] > caps[key.fd]:
                    proc.kill()
                    proc.wait()
                    raise ValueError(f"{capture_text}: replay output exceeds its bound")
                chunks[key.fd].append(block)
    finally:
        selector.close()
        proc.stdout.close()
        proc.stderr.close()
    returncode = proc.wait()
    try:
        stdout = b"".join(chunks[out_fd]).decode("utf-8")
        stderr = b"".join(chunks[err_fd]).decode("utf-8")
    except UnicodeDecodeError:
        raise ValueError(f"{capture_text}: replay output is not UTF-8") from None
    return returncode, stdout, stderr


def compare(
    captures: list[Path],
    executable: Path,
    *,
    budget: int = 100,
    tolerance: float = 1e-8,
    runner=subprocess.run,
) -> dict:
    budget, tolerance = _checked_controls(budget, tolerance)
    if type(captures) not in (list, tuple):
        raise ValueError("captures must be a list of paths")
    if not captures or len(captures) > _MAX_CAPTURES:
        raise ValueError("missing replay executable or production captures")
    executable_text = _checked_path(executable, "replay executable")
    executable_sha, executable_id, executable_mode = _executable_info(executable_text)
    if runner is subprocess.run and not executable_mode & 0o111:
        raise ValueError("replay executable is not executable")

    infos = []
    seen: set[tuple[int, int]] = set()
    for capture in captures:
        text = _checked_path(capture, "capture")
        n, nnz, sha, identity = _capture_info(text)
        if identity in seen:
            raise ValueError(f"duplicate capture: {text}")
        if identity == executable_id:
            raise ValueError("capture and replay executable are the same file")
        seen.add(identity)
        infos.append((text, n, nnz, sha))

    records = []
    for text, n, nnz, sha in infos:
        if runner is subprocess.run:
            returncode, stdout, stderr = _run_bounded(
                executable_text, text, budget, tolerance
            )
        else:
            invocation = runner(
                [executable_text, text, str(budget), str(tolerance)],
                text=True,
                capture_output=True,
                check=False,
            )
            returncode = getattr(invocation, "returncode", None)
            stdout = getattr(invocation, "stdout", None)
            stderr = getattr(invocation, "stderr", None)
            if (
                type(returncode) is not int
                or type(stdout) is not str
                or type(stderr) is not str
            ):
                raise ValueError(f"{text}: malformed replay invocation result")
        if returncode:
            excerpt = "".join(
                char if char in "\n\t" or 0x20 <= ord(char) != 0x7F else "?"
                for char in stderr[:500]
            )
            raise RuntimeError(f"{text}: replay failed: {excerpt}")
        for row in _parse_rows(stdout, text):
            record = _validate_row(row, text, n, nnz, budget, tolerance)
            # Keep the historical key order: producer fields, capture digest,
            # then the two tolerance verdicts.
            ordered = {key: record[key] for key in _ROW_KEYS}
            ordered["capture_sha256"] = sha
            ordered["first_meets_true_tolerance"] = record["first_meets_true_tolerance"]
            ordered["two_pass_meets_true_tolerance"] = record[
                "two_pass_meets_true_tolerance"
            ]
            records.append(ordered)
        if _capture_info(text)[2] != sha:
            raise ValueError(f"{text}: capture changed during the replay")
    if _executable_info(executable_text)[0] != executable_sha:
        raise ValueError("replay executable changed during the campaign")
    return {
        "schema": "cfdx-pcd-fp-replay/v1",
        "method": "original_CSR_and_rhs_independent_true_residual",
        "replay_executable_sha256": executable_sha,
        "inner_max_iterations_per_pass": budget,
        "inner_tolerance": tolerance,
        "capture_count": len(infos),
        "records": records,
        "note": (
            "Results qualify the Fp replay only; no Schur or physical NACA/N9"
            " qualification, no convergence inferred from CTest or history."
        ),
    }


def _cli_int(token: str) -> int:
    if not _INT_TOKEN.match(token):
        raise argparse.ArgumentTypeError(f"invalid integer: {token!r}")
    return int(token)


def _cli_float(token: str) -> float:
    if not _FLOAT_TOKEN.match(token):
        raise argparse.ArgumentTypeError(f"invalid number: {token!r}")
    value = float(token)
    if not math.isfinite(value):
        raise argparse.ArgumentTypeError(f"invalid number: {token!r}")
    return value


def _capture_dir_entries(text: str) -> list[str]:
    try:
        info = os.stat(text)
    except OSError:
        raise ValueError(f"capture directory does not exist: {text}") from None
    if not stat.S_ISDIR(info.st_mode):
        raise ValueError(f"capture directory is not a directory: {text}")
    names = []
    with os.scandir(text) as entries:
        for entry in entries:
            if entry.name.endswith(".cfp"):
                names.append(entry.name)
                if len(names) > _MAX_CAPTURES:
                    raise ValueError("too many captures in capture directory")
    if not names:
        raise ValueError(f"capture directory holds no .cfp capture: {text}")
    return [os.path.join(text, name) for name in sorted(names)]


def _write_report(
    output_dir: str, report: dict, protected: set[tuple[int, int]]
) -> None:
    if os.path.lexists(output_dir):
        info = os.lstat(output_dir)
        if stat.S_ISLNK(info.st_mode) or not stat.S_ISDIR(info.st_mode):
            raise ValueError("output directory is not a plain directory")
    else:
        os.makedirs(output_dir)
    targets = {}
    for name in ("pcd_fp_replay.json", "pcd_fp_replay.csv"):
        target = os.path.join(output_dir, name)
        if os.path.lexists(target):
            info = os.lstat(target)
            if stat.S_ISLNK(info.st_mode) or not stat.S_ISREG(info.st_mode):
                raise ValueError(f"refusing to overwrite non-regular {target}")
            if (info.st_dev, info.st_ino) in protected:
                raise ValueError(f"refusing to overwrite input file {target}")
            targets[name] = stat.S_IMODE(info.st_mode)
        else:
            targets[name] = 0o644

    cols = [
        "capture",
        "capture_sha256",
        "rows",
        "nnz",
        "method",
        "setup_ok",
        "first_iterations",
        "first_true_relative_rhs",
        "best_true_relative_rhs",
        "second_attempted",
        "second_improved",
        "first_meets_true_tolerance",
        "two_pass_meets_true_tolerance",
        "total_seconds_two_passes",
        "probe_A_correction_l2",
        "probe_cosine",
        "bounded_action_fallbacks",
        "error",
    ]
    json_text = json.dumps(report, indent=2, allow_nan=False) + "\n"
    buffer = io.StringIO(newline="")
    writer = csv.DictWriter(buffer, fieldnames=cols, extrasaction="ignore")
    writer.writeheader()
    for record in report["records"]:
        row = dict(record)
        for key in ("capture", "error"):
            value = row[key]
            if value[:1] in ("=", "+", "-", "@", "\t", "\r"):
                row[key] = "'" + value  # spreadsheet formula injection
        writer.writerow(row)
    payloads = {
        "pcd_fp_replay.json": json_text,
        "pcd_fp_replay.csv": buffer.getvalue(),
    }
    temps: dict[str, str] = {}
    try:
        for name, payload in payloads.items():
            fd, temp = tempfile.mkstemp(
                dir=output_dir, prefix=".pcd_fp_replay.", suffix=".tmp"
            )
            temps[name] = temp
            with os.fdopen(fd, "w", newline="") as fh:
                fh.write(payload)
                fh.flush()
                os.fsync(fh.fileno())
            os.chmod(temp, targets[name])
        for name, temp in temps.items():
            os.replace(temp, os.path.join(output_dir, name))
        temps.clear()
    finally:
        for temp in temps.values():
            try:
                os.unlink(temp)
            except OSError:
                pass


def main(argv: list[str] | None = None) -> int:
    if argv is not None and (
        type(argv) not in (list, tuple) or any(type(item) is not str for item in argv)
    ):
        print("PCD_FP_REPLAY: ERROR argv must be a list of strings", file=sys.stderr)
        return 2
    if argv is not None:
        seen: set[str] = set()
        for token in argv:
            if token == "--":
                break
            name = token.split("=", 1)[0]
            # --capture is repeatable by design; the others are not.
            if name in _OPTIONS and name != "--capture":
                if name in seen:
                    print(
                        f"PCD_FP_REPLAY: ERROR duplicate option {name}",
                        file=sys.stderr,
                    )
                    return 2
                seen.add(name)
    ap = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    ap.add_argument("--capture", action="append", default=[])
    ap.add_argument("--capture-dir")
    ap.add_argument("--executable", required=True)
    ap.add_argument("--output-dir", required=True)
    ap.add_argument("--budget", type=_cli_int, default=100)
    ap.add_argument("--tolerance", type=_cli_float, default=1e-8)
    ap.add_argument("--require-all-true-residuals", action="store_true")
    try:
        args = ap.parse_args(argv)
    except SystemExit as exc:
        return exc.code if type(exc.code) is int else 2
    try:
        captures = [_checked_path(item, "capture") for item in args.capture]
        if args.capture_dir is not None:
            captures += _capture_dir_entries(
                _checked_path(args.capture_dir, "capture directory")
            )
        if len(captures) != len(set(captures)):
            raise ValueError("duplicate capture paths")
        executable = _checked_path(args.executable, "replay executable")
        output_dir = _checked_path(args.output_dir, "output directory")
        report = compare(
            captures, executable, budget=args.budget, tolerance=args.tolerance
        )
        protected = set()
        for path in [*captures, executable]:
            info = os.stat(path)
            protected.add((info.st_dev, info.st_ino))
        _write_report(output_dir, report, protected)
        passes = sum(r["two_pass_meets_true_tolerance"] for r in report["records"])
        print(
            f"PCD_FP_REPLAY: captures={len(captures)} entries={len(report['records'])} "
            f"strict_inner_pass={passes} (NOT physical certification)"
        )
        if args.require_all_true_residuals and passes != len(report["records"]):
            return 2
        return 0
    except (ValueError, OSError, RuntimeError) as exc:
        print(f"PCD_FP_REPLAY: ERROR {exc}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
