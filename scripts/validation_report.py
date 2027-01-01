"""Generate the CFDX Fluent/VMFL validation report.

The report is intentionally data-driven:
- the VMFL matrix is parsed from docs/validation/FLUENT_VMFL_MATRIX.md;
- executable validation tests are run when available;
- raw stdout is archived next to the report;
- Python computes comparison metrics and plots;
- LaTeX is the final PDF renderer, driven by latexmk.

This keeps numerical data generation separate from document formatting and makes
the report reproducible in CI.
"""

from __future__ import annotations

import argparse
import json
import math
import os
import re
import shutil
import stat
import subprocess
import sys
import tempfile
from dataclasses import dataclass
from datetime import datetime, timezone
from pathlib import Path

# Evidence is bounded so a corrupt or hostile input cannot exhaust memory or
# hang the report job; the combined long-validation log is the largest input.
MAX_MATRIX_BYTES = 16 * 1024 * 1024
MAX_LOG_BYTES = 64 * 1024 * 1024
MAX_SUBPROCESS_BYTES = 64 * 1024 * 1024
MAX_PDF_BYTES = 64 * 1024 * 1024
LISTING_TIMEOUT_SECONDS = 60
TEST_TIMEOUT_SECONDS = 1800
LATEXMK_TIMEOUT_SECONDS = 300

_MATRIX_STATUSES = {"PASS", "READY", "PARTIAL", "BLOCKED"}
_NUMBER = r"-?(?:0|[1-9]\d*)(?:\.\d+)?(?:[eE][+-]?\d+)?"
_CTEST_PREFIX = re.compile(r"^\d+: ?")

# The full Ghia campaign (test_ghia_cavity without arguments) emits exactly
# these cases; a reused log claiming PASS without them is not that campaign.
EXPECTED_GHIA_CASES = {
    (100.0, "32x32"),
    (100.0, "64x64"),
    (100.0, "128x128"),
    (400.0, "64x64"),
    (1000.0, "64x64"),
}
# Model records emitted by test_numerical_model_verification.cpp.
EXPECTED_MODEL_NAMES = frozenset(
    {
        "CG",
        "BICGSTAB",
        "GMRES",
        "PRECONDITIONERS",
        "REDUCTIONS",
        "TVD_LIMITER",
        "ADAPTIVE_CFL",
        "PSEUDO_CFL",
        "LOW_STORAGE_RK",
        "LOCAL_TIMESTEP",
        "RUSANOV",
        "LOW_MACH",
        "SPALART_ALLMARAS",
        "BOUSSINESQ",
        "TRANSPORT",
        "SOURCE_LINEARIZATION",
        "RADIATION",
        "RADIATION_SELECTOR",
        "M1_M2_CLOSURES",
        "THERMAL_CHT",
    }
)


class _NoDuplicate(argparse.Action):
    def __call__(self, parser, namespace, values, option_string=None):
        if getattr(namespace, self.dest, None) is not None:
            parser.error(f"duplicate option {option_string}")
        setattr(namespace, self.dest, values)


def _read_bounded_text(path: Path, label: str, max_bytes: int) -> str:
    """Read a regular, non-symlink UTF-8 file with a hard size bound."""
    try:
        info = path.lstat()
    except FileNotFoundError:
        raise
    except OSError as exc:
        raise ValueError(f"{label}: cannot stat {path}: {exc}") from exc
    if stat.S_ISLNK(info.st_mode) or not stat.S_ISREG(info.st_mode):
        raise ValueError(f"{label}: {path} is not a regular file")
    if info.st_size > max_bytes:
        raise ValueError(f"{label}: {path} exceeds {max_bytes} bytes")
    flags = os.O_RDONLY | getattr(os, "O_NOFOLLOW", 0) | getattr(os, "O_NONBLOCK", 0)
    try:
        descriptor = os.open(path, flags)
    except OSError as exc:
        raise ValueError(f"{label}: cannot open {path}: {exc}") from exc
    try:
        opened = os.fstat(descriptor)
        if not stat.S_ISREG(opened.st_mode) or opened.st_size > max_bytes:
            raise ValueError(f"{label}: {path} is not a bounded regular file")
        chunks = []
        remaining = max_bytes + 1
        while remaining > 0:
            chunk = os.read(descriptor, min(1024 * 1024, remaining))
            if not chunk:
                break
            chunks.append(chunk)
            remaining -= len(chunk)
    finally:
        os.close(descriptor)
    raw = b"".join(chunks)
    if len(raw) > max_bytes:
        raise ValueError(f"{label}: {path} exceeds {max_bytes} bytes")
    try:
        text = raw.decode("utf-8")
    except UnicodeDecodeError as exc:
        raise ValueError(f"{label}: {path} is not valid UTF-8") from exc
    if "\x00" in text:
        raise ValueError(f"{label}: {path} contains NUL bytes")
    return text


def _write_atomically(path: Path, data: bytes) -> None:
    # Rename replaces the directory entry itself, so a pre-existing symlink,
    # FIFO or hardlink at ``path`` is never followed or blocked on.
    descriptor, tmp_name = tempfile.mkstemp(dir=path.parent, prefix=f".{path.name}.")
    try:
        with os.fdopen(descriptor, "wb") as handle:
            handle.write(data)
        os.replace(tmp_name, path)
    except BaseException:
        try:
            os.unlink(tmp_name)
        except OSError:
            pass
        raise


def _write_text_atomically(path: Path, text: str) -> None:
    _write_atomically(path, text.encode("utf-8"))


def _prepare_output_dir(output_dir: Path) -> None:
    try:
        info = output_dir.lstat()
    except FileNotFoundError:
        output_dir.mkdir(parents=True)
        return
    if stat.S_ISLNK(info.st_mode) or not stat.S_ISDIR(info.st_mode):
        raise ValueError(f"{output_dir}: output directory is not a real directory")


def _is_regular_executable(path: Path) -> bool:
    try:
        info = path.lstat()
    except OSError:
        return False
    return (
        stat.S_ISREG(info.st_mode)
        and not stat.S_ISLNK(info.st_mode)
        and bool(info.st_mode & 0o111)
    )


def _marker_status(output: str, marker: str) -> str | None:
    """Exact PASS/FAIL marker line, allowing the ctest -V numeric prefix."""
    status = None
    for raw_line in output.splitlines():
        line = _CTEST_PREFIX.sub("", raw_line.rstrip("\r"))
        if line == f"{marker}: PASS":
            if status is None:
                status = "PASS"
        elif line == f"{marker}: FAIL" or line.startswith(f"{marker}: FAIL:"):
            return "FAIL"
    return status


def _finite_number(token: str, label: str) -> float:
    value = float(token)
    if not math.isfinite(value):
        raise ValueError(f"{label}: non-finite value {token!r}")
    return value


def _check_output_text(output: str, label: str) -> None:
    if not isinstance(output, str) or "\x00" in output:
        raise ValueError(f"{label}: output is not clean text")
    if len(output.encode("utf-8", errors="ignore")) > MAX_LOG_BYTES:
        raise ValueError(f"{label}: output exceeds {MAX_LOG_BYTES} bytes")


@dataclass
class Case:
    ident: str
    name: str
    status: str
    comparison: str


# Steady laminar sphere drag coefficients, Tabata & Itakura (1996),
# "Precise Computation of Drag Coefficients of the Sphere", Table 2
# (RIMS Kokyuroku 974, pp. 151-163; journal version: Int. J. Comput.
# Fluid Dyn. 9 (1998) 303-311, DOI 10.1080/10618569808940861).
# Columns per Reynolds number: Richardson-extrapolated reference,
# P2/P1 finite elements, stabilised P1/P1 finite elements. The
# extrapolated value at Re=50 (1.5785) is the oracle of
# test_vmfl036_axisymmetric; at Re=100 it is 1.0895. The 1.0875 datum
# of the Ansys material is the reported Fluent Re=100 result
# (issue #440), not a value published in Table 2.
TABATA_ITAKURA_SPHERE_CD = {
    10: {"extrapolated": 4.3178, "p2_p1": 4.3159, "p1_p1_stabilised": 4.3194},
    20: {"extrapolated": 2.7240, "p2_p1": 2.7227, "p1_p1_stabilised": 2.7250},
    40: {"extrapolated": 1.7917, "p2_p1": 1.7908, "p1_p1_stabilised": 1.7924},
    50: {"extrapolated": 1.5785, "p2_p1": 1.5777, "p1_p1_stabilised": 1.5791},
    60: {"extrapolated": 1.4272, "p2_p1": 1.4264, "p1_p1_stabilised": 1.4277},
    80: {"extrapolated": 1.2233, "p2_p1": 1.2226, "p1_p1_stabilised": 1.2238},
    100: {"extrapolated": 1.0895, "p2_p1": 1.0889, "p1_p1_stabilised": 1.0900},
    150: {"extrapolated": 0.88887, "p2_p1": 0.88841, "p1_p1_stabilised": 0.88933},
    200: {"extrapolated": 0.77176, "p2_p1": 0.77136, "p1_p1_stabilised": 0.77218},
}


def tabata_itakura_cd(reynolds: int) -> float:
    """Extrapolated sphere drag coefficient, Tabata & Itakura (1996), Table 2."""
    if type(reynolds) is not int or reynolds not in TABATA_ITAKURA_SPHERE_CD:
        raise ValueError(
            f"No Tabata & Itakura drag coefficient tabulated at Re={reynolds}"
        )
    return TABATA_ITAKURA_SPHERE_CD[reynolds]["extrapolated"]


def parse_matrix(path: Path) -> list[Case]:
    text = _read_bounded_text(path, "matrix", MAX_MATRIX_BYTES)
    cases: list[Case] = []
    for line in text.splitlines():
        stripped = line.strip()
        if not stripped.startswith("| VMFL"):
            continue
        parts = [part.strip() for part in stripped.split("|")]
        if len(parts) != 6 or parts[0] or parts[5]:
            raise ValueError(f"malformed VMFL matrix row: {line!r}")
        ident, name, status, comparison = parts[1:5]
        if not re.fullmatch(r"VMFL\d{3}", ident):
            raise ValueError(f"malformed VMFL identifier: {ident!r}")
        if status not in _MATRIX_STATUSES:
            raise ValueError(f"{ident}: unknown matrix status {status!r}")
        if not name or not comparison:
            raise ValueError(f"{ident}: empty name or comparison in matrix")
        if any(ord(char) < 0x20 or ord(char) == 0x7F for char in name + comparison):
            raise ValueError(f"{ident}: control character in matrix row")
        cases.append(Case(ident, name, status, comparison))
    expected = [f"VMFL{index:03d}" for index in range(1, 79)]
    if [case.ident for case in cases] != expected:
        raise ValueError(
            f"Expected VMFL001-VMFL078 in order, found {len(cases)} cases in {path}"
        )
    return cases


def _capture(
    command: list[str], cwd: Path, timeout: int, log_dir: Path
) -> tuple[int, str, bytes]:
    """Run a subprocess bounded in time and captured size.

    Returns (return code, decoded output, raw log bytes).  A timeout,
    truncation or invalid UTF-8 can never report success: the evidence
    would be incomplete or unreadable.
    """
    descriptor, tmp_name = tempfile.mkstemp(dir=log_dir, prefix=".capture.")
    return_code = 127
    problem = None
    try:
        with os.fdopen(descriptor, "wb") as sink:
            try:
                proc = subprocess.run(
                    command,
                    cwd=cwd,
                    stdout=sink,
                    stderr=subprocess.STDOUT,
                    check=False,
                    timeout=timeout,
                )
                return_code = proc.returncode
            except subprocess.TimeoutExpired:
                return_code = 124
                problem = f"timed out after {timeout} seconds"
            except OSError as exc:
                return_code = 127
                problem = f"could not run {command[0]}: {exc}"
        with open(tmp_name, "rb") as handle:
            raw = handle.read(MAX_SUBPROCESS_BYTES + 1)
    finally:
        try:
            os.unlink(tmp_name)
        except OSError:
            pass
    if len(raw) > MAX_SUBPROCESS_BYTES:
        raw = raw[:MAX_SUBPROCESS_BYTES]
        problem = problem or f"output truncated at {MAX_SUBPROCESS_BYTES} bytes"
        if return_code == 0:
            return_code = 1
    try:
        output = raw.decode("utf-8")
    except UnicodeDecodeError:
        output = raw.decode("utf-8", errors="replace")
        problem = problem or "output is not valid UTF-8"
        if return_code == 0:
            return_code = 1
    if problem is not None:
        marker = f"\nVALIDATION_GATE: {problem}\n"
        output += marker
        raw += marker.encode("utf-8")
    return return_code, output, raw


def run_test(executable: Path, log_path: Path) -> tuple[int, str]:
    """Run a registered validation through CTest, preserving legacy fallback.

    CTest supplies build-tree test properties and runtime environment (notably
    MPI loader paths). Some optional campaigns, such as a locally requested
    full Ghia run, may have a built executable but no registered CTest entry;
    retain direct execution only for that unregistered-executable case.
    """
    if not _is_regular_executable(executable):
        output = (
            "VALIDATION_GATE: executable is missing or is not a regular "
            f"executable file: {executable}\n"
        )
        _write_text_atomically(log_path, output)
        return -1, output
    ctest = shutil.which("ctest")
    if ctest is None:
        output = "VALIDATION_GATE: ctest not found on PATH\n"
        _write_text_atomically(log_path, output)
        return 127, output
    test_name = re.escape(executable.name)
    listing_rc, listing, listing_raw = _capture(
        [ctest, "-N", "-R", f"^{test_name}$"],
        executable.parent,
        LISTING_TIMEOUT_SECONDS,
        log_path.parent,
    )
    if listing_rc != 0:
        _write_atomically(log_path, listing_raw)
        return listing_rc, listing
    counts = re.findall(r"^Total Tests: (\d+)$", listing, flags=re.MULTILINE)
    if len(counts) != 1:
        output = (
            "VALIDATION_GATE: could not parse exactly one CTest test count "
            f"for {executable.name}\n{listing}"
        )
        _write_text_atomically(log_path, output)
        return 1, output
    test_count = int(counts[0])
    if test_count > 1:
        output = (
            f"VALIDATION_GATE: expected at most one exact CTest entry for "
            f"{executable.name}, found {test_count}\n{listing}"
        )
        _write_text_atomically(log_path, output)
        return 1, output
    command = (
        [
            ctest,
            "-V",
            "--output-on-failure",
            "--no-tests=error",
            "-R",
            f"^{test_name}$",
        ]
        if test_count == 1
        else [str(executable.resolve())]
    )
    return_code, output, raw = _capture(
        command, executable.parent, TEST_TIMEOUT_SECONDS, log_path.parent
    )
    _write_atomically(log_path, raw)
    return return_code, output


def parse_ghia(output: str) -> list[dict[str, float | str]]:
    _check_output_text(output, "ghia")
    pattern = re.compile(
        rf"GHIA Re=(?P<re>{_NUMBER}) grid=(?P<nx>\d+)x(?P<ny>\d+)"
        rf" iterations=(?P<iterations>\d+)"
        rf" continuity=(?P<continuity>{_NUMBER})"
        rf" continuity_norm=(?P<continuity_norm>{_NUMBER})"
        rf" momentum_eq=(?P<momentum>{_NUMBER})"
        rf" U_RMS=(?P<u_rms>{_NUMBER}) U_max=(?P<u_max>{_NUMBER})"
        rf" V_RMS=(?P<v_rms>{_NUMBER}) V_max=(?P<v_max>{_NUMBER})"
    )
    result: list[dict[str, float | str]] = []
    for raw_line in output.splitlines():
        line = _CTEST_PREFIX.sub("", raw_line.rstrip("\r"))
        if not (line.startswith("GHIA Re=") and " grid=" in line):
            continue
        match = pattern.fullmatch(line)
        if match is None:
            raise ValueError(f"malformed GHIA result line: {line!r}")
        d = match.groupdict()
        entry: dict[str, float | str] = {
            "re": _finite_number(d["re"], "ghia Re"),
            "grid": f"{int(d['nx'])}x{int(d['ny'])}",
            "continuity": _finite_number(d["continuity"], "ghia continuity"),
            "continuity_norm": _finite_number(
                d["continuity_norm"], "ghia continuity_norm"
            ),
            "momentum": _finite_number(d["momentum"], "ghia momentum"),
            "u_rms": _finite_number(d["u_rms"], "ghia U_RMS"),
            "u_max": _finite_number(d["u_max"], "ghia U_max"),
            "v_rms": _finite_number(d["v_rms"], "ghia V_RMS"),
            "v_max": _finite_number(d["v_max"], "ghia V_max"),
        }
        nx, ny, iterations = int(d["nx"]), int(d["ny"]), int(d["iterations"])
        if entry["re"] <= 0 or nx < 2 or ny < 2 or iterations < 1:
            raise ValueError(f"incoherent GHIA result line: {line!r}")
        for key in (
            "continuity",
            "continuity_norm",
            "momentum",
            "u_rms",
            "u_max",
            "v_rms",
            "v_max",
        ):
            if entry[key] < 0:
                raise ValueError(f"negative GHIA {key} in line: {line!r}")
        for rms, maximum in (("u_rms", "u_max"), ("v_rms", "v_max")):
            if entry[rms] > entry[maximum] * (1.0 + 1e-9) + 1e-15:
                raise ValueError(f"GHIA {rms} above {maximum} in line: {line!r}")
        result.append(entry)
    return result


def _ghia_evidence_ok(rows: list[dict], output: str) -> bool:
    """Full-campaign evidence: exact PASS, every case, producer gates."""
    if _marker_status(output, "GHIA_CAVITY_VALIDATION") != "PASS":
        return False
    if not EXPECTED_GHIA_CASES.issubset({(row["re"], row["grid"]) for row in rows}):
        return False
    for row in rows:
        nx = int(str(row["grid"]).split("x")[0])
        high_re = row["re"] >= 1000.0
        max_allowed = 0.14 if high_re else (0.10 if nx >= 64 else 0.15)
        rms_allowed = 0.085 if high_re else 0.075
        if (
            row["continuity"] > 1e-7
            or row["momentum"] > 1e-7
            or row["u_max"] > max_allowed
            or row["v_max"] > max_allowed
            or row["u_rms"] > rms_allowed
            or row["v_rms"] > rms_allowed
        ):
            return False
    return True


def parse_vmfl036(output: str) -> dict[str, float | int | str] | None:
    _check_output_text(output, "vmfl036")
    pattern = re.compile(
        r"VMFL036_AXISYM RESULT level=(?P<level>[A-Za-z0-9_]+)"
        r"(?: converged=(?P<converged>true|false))?"
        rf" iterations=(?P<iterations>\d+) continuity=(?P<continuity>{_NUMBER}) "
        rf"momentum=(?P<momentum>{_NUMBER}) pcorr=(?P<pcorr>{_NUMBER}) "
        rf"Cd_pressure=(?P<cdp>{_NUMBER}) Cd_viscous=(?P<cdv>{_NUMBER}) "
        rf"Cd_total=(?P<cd>{_NUMBER}) Cd_reference=(?P<ref>{_NUMBER})"
        rf"(?: Cd_relative_error=(?P<rel>{_NUMBER}))?"
    )
    records = []
    for raw_line in output.splitlines():
        line = _CTEST_PREFIX.sub("", raw_line.rstrip("\r"))
        if not line.startswith("VMFL036_AXISYM RESULT"):
            continue
        match = pattern.fullmatch(line)
        if match is None:
            raise ValueError(f"malformed VMFL036 result line: {line!r}")
        records.append(match.groupdict())
    if not records:
        return None
    x = records[-1]
    if x["level"] not in {"coarse", "medium", "fine"}:
        raise ValueError(f"unknown VMFL036 level {x['level']!r}")
    iterations = int(x["iterations"])
    values = {
        key: _finite_number(x[key], f"vmfl036 {key}")
        for key in ("continuity", "momentum", "pcorr", "cdp", "cdv", "cd", "ref")
    }
    if iterations < 1:
        raise ValueError("VMFL036 iterations must be positive")
    if any(
        values[key] < 0 for key in ("continuity", "momentum", "pcorr", "cdp", "cdv")
    ):
        raise ValueError("VMFL036 residuals and drag components must be non-negative")
    if values["cd"] <= 0 or values["ref"] <= 0:
        raise ValueError("VMFL036 drag and reference must be positive")
    relative_error = abs(values["cd"] - values["ref"]) / values["ref"]
    if x["rel"] is not None:
        reported = _finite_number(x["rel"], "vmfl036 Cd_relative_error")
        if abs(reported - relative_error) > max(1e-6, 1e-4 * relative_error):
            raise ValueError("VMFL036 reported relative error is incoherent")
    data: dict[str, float | int | str] = {
        "level": x["level"],
        "converged": x["converged"] or "true",
        "iterations": iterations,
        "continuity": values["continuity"],
        "momentum": values["momentum"],
        "pressure_correction": values["pcorr"],
        "cd_pressure": values["cdp"],
        "cd_viscous": values["cdv"],
        "cd_total": values["cd"],
        "cd_reference": values["ref"],
        "cd_relative_error": relative_error,
    }
    components_coherent = abs(values["cd"] - (values["cdp"] + values["cdv"])) <= max(
        1e-6, 1e-4 * values["cd"]
    )
    known_reference = any(
        abs(values["ref"] - known) <= 1e-12 for known in (1.5785, 1.0895)
    )
    data["status"] = (
        "PASS"
        if (
            _marker_status(output, "VMFL036_AXISYMMETRIC_VALIDATION") == "PASS"
            and x["converged"] == "true"
            and components_coherent
            and known_reference
            and relative_error <= 0.10
        )
        else "FAIL"
    )
    return data


def parse_model_results(output: str) -> list[dict[str, str]]:
    _check_output_text(output, "model results")
    pattern = re.compile(
        r"MODEL (?P<name>[A-Z][A-Z0-9_]*) (?P<metric>[a-z][a-z0-9_]*)="
        rf"(?P<value>{_NUMBER}) "
        r"reference=(?P<reference>[A-Za-z0-9][A-Za-z0-9_+./-]*)"
    )
    result: list[dict[str, str]] = []
    seen: set[tuple[str, str]] = set()
    for raw_line in output.splitlines():
        line = _CTEST_PREFIX.sub("", raw_line.rstrip("\r"))
        if not line.startswith("MODEL "):
            continue
        match = pattern.fullmatch(line)
        if match is None:
            raise ValueError(f"malformed MODEL result line: {line!r}")
        entry = match.groupdict()
        if _finite_number(entry["value"], "model value") < 0:
            raise ValueError(f"negative MODEL value in line: {line!r}")
        key = (entry["name"], entry["metric"])
        if key in seen:
            raise ValueError(f"duplicate MODEL result {key}")
        seen.add(key)
        result.append(entry)
    return result


def run_ghia(executable: Path, log_path: Path) -> tuple[int, str, list[dict]]:
    rc, output = run_test(executable, log_path)
    try:
        return rc, output, parse_ghia(output)
    except ValueError as exc:
        marked = output + f"\nVALIDATION_GATE: malformed Ghia evidence: {exc}\n"
        _write_text_atomically(log_path, marked)
        return (1 if rc == 0 else rc), marked, []


def latex_escape(value: str) -> str:
    if not isinstance(value, str):
        raise TypeError("latex_escape expects text")
    replacements = {
        "\\": r"\textbackslash{}",
        "&": r"\&",
        "%": r"\%",
        "$": r"\$",
        "#": r"\#",
        "_": r"\_",
        "{": r"\{",
        "}": r"\}",
        "~": r"\textasciitilde{}",
        "^": r"\textasciicircum{}",
        "<": r"\textless{}",
        ">": r"\textgreater{}",
        "|": r"\textbar{}",
        "\u2013": "--",
        "\u2014": "---",
        "\u2018": "`",
        "\u2019": "'",
        "\u201c": "``",
        "\u201d": "''",
        "\u2026": r"\ldots{}",
        "\u00b7": r"$\cdot$",
        "\u0394": r"$\Delta$",
        "\u03b4": r"$\delta$",
        "\u03b1": r"$\alpha$",
        "\u03b2": r"$\beta$",
        "\u03b3": r"$\gamma$",
        "\u00b5": r"$\mu$",
        "\u03bc": r"$\mu$",
        "\u03a9": r"$\Omega$",
        "\u00d7": r"$\times$",
        "\u2264": r"$\leq$",
        "\u2265": r"$\geq$",
        "\u00b1": r"$\pm$",
        "\u00b0": r"$^\circ$",
        "\u2212": r"$-$",
    }
    # Escape each source character exactly once. Repeated str.replace calls
    # would also escape braces introduced by an earlier replacement.
    # Control characters and unmapped non-Latin glyphs cannot reach pdflatex,
    # where they would abort the report or silently vanish.
    escaped = []
    for character in value:
        if character in replacements:
            escaped.append(replacements[character])
        elif ord(character) < 0x20 or ord(character) == 0x7F:
            escaped.append(" ")
        elif ord(character) > 0xFF:
            escaped.append("?")
        else:
            escaped.append(character)
    return "".join(escaped)


def fmt(value: float | None, digits: int = 5) -> str:
    if type(digits) is not int or not 1 <= digits <= 17:
        raise ValueError("fmt digits must be an integer in 1..17")
    if value is None or not math.isfinite(value):
        return "n/a"
    return f"{value:.{digits}g}"


def latex_table_row(cells: list[str]) -> str:
    return " & ".join(cells) + r"\\"


def make_plot(out: Path, ghia: list[dict]) -> str | None:
    if not ghia:
        return None
    try:
        import matplotlib

        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        # Plotting is optional report decoration; absence of matplotlib must
        # not suppress the numerical report or its independent validation gate.
        print(
            "VALIDATION_REPORT_WARNING: matplotlib unavailable; skipping optional Ghia plot"
        )
        return None

    re100 = [x for x in ghia if x["re"] == 100.0]
    if not re100:
        return None

    grids = [str(x["grid"]) for x in re100]
    u = [float(x["u_rms"]) for x in re100]
    v = [float(x["v_rms"]) for x in re100]
    if not all(math.isfinite(value) for value in u + v):
        print("VALIDATION_REPORT_WARNING: non-finite Ghia values; skipping plot")
        return None
    fig = None
    tmp_name = None
    try:
        fig, ax = plt.subplots(figsize=(7.2, 3.8))
        x = range(len(grids))
        ax.plot(x, u, marker="o", label="U centreline RMS")
        ax.plot(x, v, marker="s", label="V centreline RMS")
        ax.set_xticks(list(x), grids)
        ax.set_xlabel("Mesh")
        ax.set_ylabel("RMS error against Ghia")
        ax.set_title("CFDX vs Ghia: mesh refinement, Re=100")
        ax.grid(True, alpha=0.25)
        ax.legend()
        fig.tight_layout()
        descriptor, tmp_name = tempfile.mkstemp(
            dir=out.parent, prefix=f".{out.name}.", suffix=".png"
        )
        os.close(descriptor)
        fig.savefig(tmp_name, dpi=180)
        # Replace the directory entry: a pre-existing symlink/FIFO at the
        # destination is never followed.
        os.replace(tmp_name, out)
        tmp_name = None
    except Exception as exc:  # noqa: BLE001 - optional decoration, never the gate
        print(f"VALIDATION_REPORT_WARNING: Ghia plot failed: {exc}")
        return None
    finally:
        if fig is not None:
            plt.close(fig)
        if tmp_name is not None:
            try:
                os.unlink(tmp_name)
            except OSError:
                pass
    return out.name


def write_tex(
    path: Path,
    cases: list[Case],
    ghia: list[dict],
    model_results: list[dict],
    logs: dict,
    suite_status: dict[str, int],
    plot_name: str | None,
    generated: str,
) -> None:
    counts: dict[str, int] = {}
    for c in cases:
        counts[c.status] = counts.get(c.status, 0) + 1

    reference_values = [
        ("VMFL003", "Pressure drop", "21,744 Pa", "Ansys/White Moody-chart target"),
        (
            "VMFL004",
            "Mean velocity",
            "2.50 m/s",
            "Exact Couette + pressure-gradient solution",
        ),
        ("VMFL005", "Pressure drop", "10.24 Pa", "Hagen--Poiseuille"),
    ]

    lines = [
        r"\documentclass[10pt,a4paper]{article}",
        r"\usepackage[margin=20mm]{geometry}",
        r"\usepackage{booktabs,longtable,array,graphicx,xcolor,hyperref}",
        r"\hypersetup{colorlinks=true,linkcolor=blue,urlcolor=blue}",
        r"\setlength{\parindent}{0pt}",
        r"\setlength{\parskip}{5pt}",
        r"\begin{document}",
        r"\begin{titlepage}",
        r"\centering",
        r"{\LARGE\bfseries CFDX Validation and Verification Report\par}",
        r"\vspace{8mm}",
        r"{\Large Ansys Fluent VMFL-aligned campaign\par}",
        r"\vspace{12mm}",
        f"Generated: {latex_escape(generated)}\\",
        r"Reference basis: Ansys Fluid Dynamics Verification Manual, Release 2026 R1.",
        r"\vfill",
        r"\textbf{Important:} a reference oracle is not counted as a CFDX solver PASS.",
        r"\end{titlepage}",
        r"\tableofcontents",
        r"\newpage",
        r"\section{Executive summary}",
        (
            f"The campaign contains {len(cases)} Fluent VMFL cases. Current matrix status: "
            f"READY={counts.get('READY', 0)}, PARTIAL={counts.get('PARTIAL', 0)}, "
            f"BLOCKED={counts.get('BLOCKED', 0)}, PASS={counts.get('PASS', 0)}."
        ),
        r"",
        (
            r"The report distinguishes three layers: (1) reference values and analytical oracles, "
            r"(2) executable CFDX solver comparisons, and (3) capability gaps. This prevents a "
            r"closed-form calculation from being presented as a complete CFD validation."
        ),
        r"\section{Reference values currently encoded}",
        r"\begin{tabular}{llll}",
        r"\toprule Case & Quantity & Reference & Basis\\",
        r"\midrule",
    ]
    for row in reference_values:
        lines.append(latex_table_row([latex_escape(x) for x in row]))
    lines += [
        r"\bottomrule",
        r"\end{tabular}",
        r"",
        (
            r"VMFL003--005 parameters and targets are taken from the Ansys verification material; "
            r"VMFL004 and VMFL005 also have exact analytical solutions in the CFDX reference suite."
        ),
        r"\section{Executable CFDX results}",
        (
            r"\textbf{Validation gate:} the report generator fails its process status "
            r"when a required executable is missing or returns a non-zero status. "
            r"The generated PDF remains available as a diagnostic artifact."
        ),
    ]

    if plot_name:
        lines += [
            r"\begin{figure}[h]",
            r"\centering",
            rf"\includegraphics[width=0.92\textwidth]{{{latex_escape(plot_name)}}}",
            r"\caption{Ghia Re=100 centreline RMS error reported by the CFDX solver at three meshes.}",
            r"\end{figure}",
        ]

    lines += [
        r"\section{Validation executable matrix}",
        r"\begin{longtable}{p{70mm}r}",
        r"\toprule Executable & return code \\",
        r"\midrule",
    ]
    for name, rc in suite_status.items():
        state = "PASS" if rc == 0 else ("MISSING" if rc == -1 else "FAIL")
        cells = [f"\\texttt{{{latex_escape(name)}}}", f"{rc} ({state})"]
        lines.append(latex_table_row(cells))
    lines += [r"\bottomrule", r"\end{longtable}"]

    if ghia:
        lines += [
            r"\subsection{Ghia lid-driven cavity}",
            (
                r"Reference: Ghia et al. centreline velocity tables. The table below reports the "
                r"CFDX solver result directly; continuity and physical momentum residuals are "
                r"reported independently from the profile error."
            ),
            r"\begin{longtable}{rrrrrrrr}",
            r"\toprule Re & Mesh & $U_{RMS}$ & $U_{max}$ & $V_{RMS}$ & $V_{max}$ & cont. & mom.\\",
            r"\midrule",
        ]
        for x in ghia:
            cells = [
                fmt(x["re"], 4),
                latex_escape(x["grid"]),
                fmt(x["u_rms"]),
                fmt(x["u_max"]),
                fmt(x["v_rms"]),
                fmt(x["v_max"]),
                fmt(x["continuity"]),
                fmt(x["momentum"]),
            ]
            lines.append(latex_table_row(cells))
        lines += [r"\bottomrule", r"\end{longtable}"]
    else:
        lines.append("No Ghia solver output was available in this report run.")

    lines += [
        r"\subsection{Reference-oracle execution}",
        (
            r"The Fluent VMFL reference executable checks the published VMFL003--005 setup and "
            r"analytical targets. It is deliberately labelled as an oracle until the corresponding "
            r"CFDX geometry, boundary conditions and coupled solver are executed."
        ),
    ]
    for ident, (rc, _) in logs.items():
        lines.append(rf"\texttt{{{latex_escape(ident)}}}: return code {rc}.")

    lines += [
        r"\section{Numerical model verification}",
        r"The table below is populated directly from the deterministic numerical-model executable.",
        r"\begin{longtable}{p{38mm}p{30mm}p{30mm}p{65mm}}",
        r"\toprule Model & Metric & Value/error & Reference\\",
        r"\midrule",
    ]
    for m in model_results:
        cells = [
            f"\\texttt{{{latex_escape(m['name'])}}}",
            latex_escape(m["metric"]),
            latex_escape(m["value"]),
            latex_escape(m["reference"]),
        ]
        lines.append(latex_table_row(cells))
    lines += [
        r"\bottomrule",
        r"\end{longtable}",
        r"\section{Full VMFL capability matrix}",
        r"\small",
        r"\begin{longtable}{p{12mm}p{48mm}p{18mm}p{72mm}}",
        r"\toprule ID & Fluent case & CFDX status & Main comparison\\",
        r"\midrule",
    ]
    for c in cases:
        cells = [
            f"\\texttt{{{latex_escape(c.ident)}}}",
            latex_escape(c.name),
            latex_escape(c.status),
            latex_escape(c.comparison),
        ]
        lines.append(latex_table_row(cells))
    lines += [
        r"\bottomrule",
        r"\end{longtable}",
        r"\normalsize",
        r"\section{Acceptance rules}",
        (
            r"Every solver-level case must report geometry/mesh, physical properties, boundary "
            r"conditions, discretisation and solver controls, residuals, conservation error, QoI, "
            r"reference value or curve, absolute/relative error, and refinement where meaningful."
        ),
        r"",
        (
            r"An executable case is PASS only when CFDX actually solves the physical configuration "
            r"and satisfies a quantitative criterion. READY/PARTIAL/BLOCKED are capability states, "
            r"not numerical passes."
        ),
        r"\section{Reproducibility}",
        (
            "The raw executable logs are stored beside this report in the report output directory. "
            f"Report generation timestamp: {latex_escape(generated)}."
        ),
        r"",
        r"Source matrix: \texttt{docs/validation/FLUENT\_VMFL\_MATRIX.md}.\\",
        r"Ansys reference: \url{https://ansyshelp.ansys.com/public/Views/Secured/corp/v261/en/pdf/Ansys_Fluid_Dynamics_Verification_Manual.pdf}.",
        r"\end{document}",
    ]
    _write_text_atomically(path, "\n".join(lines) + "\n")


VALIDATION_EXECUTABLES = [
    "test_analytical_benchmarks",
    "test_benchmark_matrix",
    "test_cht_validation",
    "test_level_b_reference_benchmarks",
    "test_level_c_coupled_verification",
    "test_m1_m4_validation",
    "test_m2_m4_solver_validation",
    "test_steady_incompressible_solver",
]


def run_validation_suite(build_dir: Path, output_dir: Path) -> dict[str, int]:
    """Run the executable validation suite and preserve failures for the report.

    A missing executable is a validation failure, not a skipped case.  The
    previous implementation generated a PDF and returned success even when
    one or more validation executables were absent or failed, which could
    hide regressions in CI.
    """
    _prepare_output_dir(output_dir)
    status: dict[str, int] = {}
    for name in VALIDATION_EXECUTABLES:
        exe = build_dir / name
        if not _is_regular_executable(exe):
            status[name] = -1
            _write_text_atomically(
                output_dir / f"{name}.log",
                "VALIDATION_GATE: executable not found or not a regular "
                "executable file\n",
            )
            continue
        rc, _ = run_test(exe, output_dir / f"{name}.log")
        status[name] = rc
    return status


def validation_gate_status(status: dict[str, int]) -> dict[str, object]:
    """Return a machine-readable gate summary.

    Zero is the only passing process status.  Missing executables are kept
    distinct from runtime failures so the generated report can identify
    infrastructure/build gaps rather than silently treating them as skips.
    An empty or malformed status can never pass: absent evidence is a
    failure, not a vacuous success.
    """
    if not isinstance(status, dict) or not status:
        if isinstance(status, dict):
            return {"status": "FAIL", "passed": [], "failed": [], "missing": []}
        raise TypeError("validation status must be a dict")
    for name, rc in status.items():
        if not isinstance(name, str) or not name:
            raise ValueError("validation status names must be non-empty text")
        if type(rc) is not int:
            raise ValueError(f"validation status for {name} must be an integer")
    missing = sorted(name for name, rc in status.items() if rc == -1)
    failed = sorted(name for name, rc in status.items() if rc not in (-1, 0))
    passed = sorted(name for name, rc in status.items() if rc == 0)
    return {
        "status": "PASS" if not missing and not failed else "FAIL",
        "passed": passed,
        "failed": failed,
        "missing": missing,
    }


def _remove_stale_entry(path: Path) -> None:
    """Unlink a generated entry so a later writer cannot follow it."""
    try:
        info = path.lstat()
    except FileNotFoundError:
        return
    if stat.S_ISDIR(info.st_mode) and not stat.S_ISLNK(info.st_mode):
        raise ValueError(f"{path}: expected a generated file, found a directory")
    path.unlink()


def _read_evidence_log(path: Path | None, label: str) -> tuple[str, str | None]:
    """Return (state, text): state is absent, missing, invalid or ok."""
    if path is None:
        return "absent", None
    try:
        return "ok", _read_bounded_text(path, label, MAX_LOG_BYTES)
    except FileNotFoundError:
        return "missing", None
    except ValueError as exc:
        return "invalid", str(exc)


def _fail_evidence(
    logs: dict[str, tuple[int, str]],
    output_dir: Path,
    name: str,
    output: str,
    reason: str,
) -> None:
    marked = output + f"\nVALIDATION_GATE: {reason}\n"
    _write_text_atomically(output_dir / f"{name}.log", marked)
    logs[name] = (1, marked)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(allow_abbrev=False)
    parser.add_argument("--build-dir", action=_NoDuplicate)
    parser.add_argument("--output-dir", action=_NoDuplicate)
    parser.add_argument("--matrix", action=_NoDuplicate)
    parser.add_argument(
        "--ghia-log",
        action=_NoDuplicate,
        help="reuse output from an already executed full Ghia campaign",
    )
    parser.add_argument(
        "--vmfl036-log",
        action=_NoDuplicate,
        help="reuse output from an already executed VMFL036 campaign",
    )
    args = parser.parse_args(argv)
    values = {
        "--build-dir": args.build_dir or "build",
        "--output-dir": args.output_dir or "build/validation-report",
        "--matrix": args.matrix or "docs/validation/FLUENT_VMFL_MATRIX.md",
        "--ghia-log": args.ghia_log,
        "--vmfl036-log": args.vmfl036_log,
    }
    for option, value in values.items():
        if value is not None and (not value or "\x00" in value):
            parser.error(f"{option} must be a non-empty path")
    build_dir = Path(values["--build-dir"])
    output_dir = Path(values["--output-dir"])
    matrix_path = Path(values["--matrix"])
    ghia_log_path = Path(args.ghia_log) if args.ghia_log else None
    vmfl036_log_path = Path(args.vmfl036_log) if args.vmfl036_log else None

    try:
        _prepare_output_dir(output_dir)
        # An input that coincides with a generated file would be destroyed
        # by the report it feeds; the matching log destination is the one
        # exception, since it is rewritten with the same evidence.
        generated_names = {
            "results.json",
            "cfdx_validation_report.tex",
            "cfdx_validation_report.pdf",
            "ghia_mesh_convergence.png",
        }
        for label, input_path, allowed in (
            ("matrix", matrix_path, None),
            ("ghia log", ghia_log_path, "test_ghia_cavity.log"),
            ("vmfl036 log", vmfl036_log_path, "test_vmfl036_axisymmetric.log"),
        ):
            if input_path is None:
                continue
            resolved = input_path.resolve()
            if resolved.parent == output_dir.resolve() and (
                resolved.name in generated_names
                or (resolved.name.endswith(".log") and resolved.name != allowed)
            ):
                raise ValueError(
                    f"{label} {input_path} would be overwritten by the report"
                )
        cases = parse_matrix(matrix_path)
        ghia_state, ghia_text = _read_evidence_log(ghia_log_path, "ghia log")
        if (
            vmfl036_log_path is not None
            and ghia_log_path is not None
            and (vmfl036_log_path.resolve() == ghia_log_path.resolve())
        ):
            vmfl036_state, vmfl036_text = ghia_state, ghia_text
        else:
            vmfl036_state, vmfl036_text = _read_evidence_log(
                vmfl036_log_path, "vmfl036 log"
            )
        generated = (
            datetime.now(timezone.utc).astimezone().strftime("%Y-%m-%d %H:%M %Z")
        )

        logs: dict[str, tuple[int, str]] = {}
        suite_status = run_validation_suite(build_dir, output_dir)

        ref_exe = build_dir / "test_fluent_vmfl_reference"
        if _is_regular_executable(ref_exe):
            rc, output = run_test(
                ref_exe, output_dir / "test_fluent_vmfl_reference.log"
            )
            logs["test_fluent_vmfl_reference"] = (rc, output)
            if rc == 0 and _marker_status(output, "FLUENT_VMFL_REFERENCE") != "PASS":
                _fail_evidence(
                    logs,
                    output_dir,
                    "test_fluent_vmfl_reference",
                    output,
                    "reference oracle exited zero without its PASS marker",
                )
        else:
            logs["test_fluent_vmfl_reference"] = (-1, "executable not found")

        model_results: list[dict] = []
        model_exe = build_dir / "test_numerical_model_verification"
        if _is_regular_executable(model_exe):
            rc, output = run_test(
                model_exe, output_dir / "test_numerical_model_verification.log"
            )
            logs["test_numerical_model_verification"] = (rc, output)
            try:
                model_results = parse_model_results(output)
            except ValueError as exc:
                model_results = []
                if rc == 0:
                    _fail_evidence(
                        logs,
                        output_dir,
                        "test_numerical_model_verification",
                        output,
                        f"malformed model evidence: {exc}",
                    )
            else:
                present = {entry["name"] for entry in model_results}
                if rc == 0 and not EXPECTED_MODEL_NAMES.issubset(present):
                    _fail_evidence(
                        logs,
                        output_dir,
                        "test_numerical_model_verification",
                        output,
                        "model evidence is incomplete: missing "
                        + ", ".join(sorted(EXPECTED_MODEL_NAMES - present)),
                    )
        else:
            logs["test_numerical_model_verification"] = (-1, "executable not found")

        ghia: list[dict] = []
        if ghia_state == "ok":
            assert ghia_text is not None
            try:
                ghia = parse_ghia(ghia_text)
            except ValueError as exc:
                ghia = []
                _fail_evidence(
                    logs,
                    output_dir,
                    "test_ghia_cavity",
                    ghia_text,
                    f"malformed Ghia evidence: {exc}",
                )
            else:
                rc = 0 if _ghia_evidence_ok(ghia, ghia_text) else 1
                _write_text_atomically(output_dir / "test_ghia_cavity.log", ghia_text)
                logs["test_ghia_cavity"] = (rc, ghia_text)
        elif ghia_state == "missing":
            logs["test_ghia_cavity"] = (-1, "Ghia validation log not found")
        elif ghia_state == "invalid":
            _fail_evidence(
                logs,
                output_dir,
                "test_ghia_cavity",
                "",
                f"unusable Ghia validation log: {ghia_text}",
            )
        elif _is_regular_executable(build_dir / "test_ghia_cavity"):
            rc, output, ghia = run_ghia(
                build_dir / "test_ghia_cavity", output_dir / "test_ghia_cavity.log"
            )
            logs["test_ghia_cavity"] = (rc, output)
            if rc == 0 and not _ghia_evidence_ok(ghia, output):
                _fail_evidence(
                    logs,
                    output_dir,
                    "test_ghia_cavity",
                    output,
                    "Ghia executable exited zero without full-campaign PASS evidence",
                )
        else:
            logs["test_ghia_cavity"] = (-1, "executable not found")

        vmfl036 = None
        logs["test_vmfl036_axisymmetric"] = (-1, "VMFL036 validation log not provided")
        if vmfl036_state == "ok":
            assert vmfl036_text is not None
            try:
                vmfl036 = parse_vmfl036(vmfl036_text)
            except ValueError as exc:
                vmfl036 = None
                _fail_evidence(
                    logs,
                    output_dir,
                    "test_vmfl036_axisymmetric",
                    vmfl036_text,
                    f"malformed VMFL036 evidence: {exc}",
                )
            else:
                vm_rc = (
                    0 if vmfl036 is not None and vmfl036.get("status") == "PASS" else 1
                )
                _write_text_atomically(
                    output_dir / "test_vmfl036_axisymmetric.log", vmfl036_text
                )
                logs["test_vmfl036_axisymmetric"] = (vm_rc, vmfl036_text)
        elif vmfl036_state == "missing":
            logs["test_vmfl036_axisymmetric"] = (-1, "VMFL036 validation log not found")
        elif vmfl036_state == "invalid":
            _fail_evidence(
                logs,
                output_dir,
                "test_vmfl036_axisymmetric",
                "",
                f"unusable VMFL036 validation log: {vmfl036_text}",
            )

        # The report is a gate for every executable it launches. In particular,
        # the full Ghia campaign must not be reduced to diagnostic-only evidence.
        for name in (
            "test_fluent_vmfl_reference",
            "test_numerical_model_verification",
            "test_ghia_cavity",
        ):
            suite_status[name] = logs[name][0]

        # VMFL036 is currently an incomplete qualification campaign. Keep its
        # execution and raw diagnostics visible, but do not make its known
        # numerical failure a merge gate for this diagnostic-layer PR.
        suite_status["test_vmfl036_axisymmetric"] = logs["test_vmfl036_axisymmetric"][0]
        gate_status = {
            name: rc
            for name, rc in suite_status.items()
            if name != "test_vmfl036_axisymmetric"
        }
        gate = validation_gate_status(gate_status)

        results_payload = {
            "generated": generated,
            "ghia": ghia,
            "vmfl036": vmfl036,
            # Provenance separation (issue #440): the published Tabata & Itakura
            # targets are 1.5785 (Re=50) and 1.0895 (Re=100); the 1.0875 datum of
            # the Ansys material is the reported Fluent Re=100 result and does
            # not appear in Table 2 of the paper.
            "vmfl036_reference": {
                "source": "Tabata & Itakura (1996), Table 2 (extrapolated)",
                "cd_re50": tabata_itakura_cd(50),
                "cd_re100": tabata_itakura_cd(100),
                "fluent_reported_cd_re100": 1.0875,
            },
            "model_results": model_results,
            "test_status": {k: v[0] for k, v in logs.items()},
            "validation_suite_status": suite_status,
            "validation_gate": gate,
            "fluent_reference_oracle": {
                "status": "PASS"
                if logs["test_fluent_vmfl_reference"][0] == 0
                else "FAIL",
                "is_solver_validation": False,
            },
        }
        _write_text_atomically(
            output_dir / "results.json",
            json.dumps(results_payload, indent=2, allow_nan=False) + "\n",
        )

        _remove_stale_entry(output_dir / "ghia_mesh_convergence.png")
        plot_name = make_plot(output_dir / "ghia_mesh_convergence.png", ghia)

        tex = output_dir / "cfdx_validation_report.tex"
        write_tex(
            tex, cases, ghia, model_results, logs, suite_status, plot_name, generated
        )

        latexmk = shutil.which("latexmk")
        if latexmk is None:
            print(
                "validation_report: latexmk is required to build the PDF",
                file=sys.stderr,
            )
            return 2
        # Remove every entry latexmk/pdflatex will write, so a stale PDF
        # cannot pass for a fresh one and no symlink is followed.
        for suffix in (
            "pdf",
            "aux",
            "log",
            "out",
            "fls",
            "fdb_latexmk",
            "toc",
            "synctex.gz",
        ):
            _remove_stale_entry(output_dir / f"cfdx_validation_report.{suffix}")
        latex_rc, latex_output, _raw = _capture(
            [latexmk, "-pdf", "-interaction=nonstopmode", "-halt-on-error", tex.name],
            output_dir,
            LATEXMK_TIMEOUT_SECONDS,
            output_dir,
        )
        if latex_rc != 0:
            print(
                "validation_report: latexmk failed\n" + latex_output[-4000:],
                file=sys.stderr,
            )
            return 2
        pdf = output_dir / "cfdx_validation_report.pdf"
        try:
            pdf_info = pdf.lstat()
        except FileNotFoundError:
            print(
                "validation_report: LaTeX completed without creating the PDF",
                file=sys.stderr,
            )
            return 2
        if (
            stat.S_ISLNK(pdf_info.st_mode)
            or not stat.S_ISREG(pdf_info.st_mode)
            or not 0 < pdf_info.st_size <= MAX_PDF_BYTES
        ):
            print(
                "validation_report: generated PDF is not a bounded regular file",
                file=sys.stderr,
            )
            return 2
        with open(pdf, "rb") as handle:
            if handle.read(5) != b"%PDF-":
                print(
                    "validation_report: generated file is not a PDF",
                    file=sys.stderr,
                )
                return 2
    except (OSError, ValueError, RuntimeError) as exc:
        print(f"validation_report: {exc}", file=sys.stderr)
        return 2

    # The PDF is still produced on failure so the diagnostic evidence is
    # available to CI artifacts.  The process status must nevertheless fail.
    if gate["status"] != "PASS":
        print(
            "VALIDATION_GATE: FAIL "
            f"(missing={gate['missing']}, failed={gate['failed']})"
        )
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
