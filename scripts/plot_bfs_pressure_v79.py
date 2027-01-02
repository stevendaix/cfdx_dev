"""Reproducible plots from native V79 physical-face and CSR oracle logs.

Not a claim of accepted CFDX iterations or validation of Cf/Cp/uv.

The only accepted evidence lines are the exact producer form emitted by
``steady_incompressible_solver.h`` (``std::scientific`` with
``std::setprecision(16)``, boolean flags as ``0``/``1`` and the fixed
``production_commit_authorized=0 read_only=1`` tail); surrounding solver log
lines are ignored, but a line carrying the oracle marker in any other form
is rejected rather than skipped or partially parsed. Each log is read once
as a bounded regular non-symlink file. The comparison only covers the
first pressure corrector (``iter=1 corrector=0``) its report names, at one
unchanged tolerance. Outputs are rendered and validated before anything is
written, then written atomically, never through a symlink, onto a
non-regular file, or over an input log.
"""

from __future__ import annotations

import argparse
import io
import json
import math
import os
import re
import stat
import sys
import tempfile
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

_MAX_FILE_BYTES = 512 * 1024**2
_MAX_PATH_CHARS = 4096
_MARKER = "PRESSURE_SPLIT_ORACLE_V79"
# Producer float form: one digit, point, 16 digits, exponent with sign and
# at least two digits, e.g. ``1.0000000000000000e-11``. Shorthands, a
# leading ``+``, underscores and nan/inf spellings are not producer output.
_SCI = r"[0-9]\.[0-9]{16}e[+-][0-9]{2,}"
_ORACLE_LINE = re.compile(
    r"PRESSURE_SPLIT_ORACLE_V79"
    r" iter=(?P<iter>0|[1-9][0-9]*)"
    r" corrector=(?P<corrector>0|[1-9][0-9]*)"
    rf" csr_relative=(?P<csr_relative>{_SCI})"
    rf" double_only_relative=(?P<double_only_relative>{_SCI})"
    rf" physical_face_relative=(?P<physical_face_relative>{_SCI})"
    r" csr_closed=(?P<csr_closed>[01])"
    r" physical_face_closed=(?P<physical_face_closed>[01])"
    rf" requested_tolerance=(?P<requested_tolerance>{_SCI})"
    r" production_commit_authorized=0 read_only=1\Z"
)
_OUTPUT_NAMES = (
    "native_pressure_oracle_comparison_v79.json",
    "01_csr_vs_rhie_chow_v79.png",
    "02_physical_face_contraction_v79.png",
)


def _checked_path(path):
    try:
        text = os.fspath(path)
    except TypeError:
        raise ValueError("path must be a text path") from None
    if type(text) is not str:
        raise ValueError("path must be a text path")
    if not text or len(text) > _MAX_PATH_CHARS or "\x00" in text:
        raise ValueError("path must be a bounded non-empty path")
    if any(ord(char) < 0x20 or ord(char) == 0x7F for char in text):
        raise ValueError("path must not contain control characters")
    return text


def _read_bounded(path):
    """Read one bounded regular non-symlink file once; return bytes+identity."""
    flags = os.O_RDONLY | getattr(os, "O_NONBLOCK", 0) | getattr(os, "O_NOFOLLOW", 0)
    try:
        fd = os.open(path, flags)
    except OSError as exc:
        raise ValueError(f"cannot open {path}: {exc.strerror or exc}") from None
    try:
        info = os.fstat(fd)
        if not stat.S_ISREG(info.st_mode):
            raise ValueError(f"{path} is not a regular file")
        if info.st_size > _MAX_FILE_BYTES:
            raise ValueError(f"{path} exceeds the {_MAX_FILE_BYTES}-byte cap")
        chunks = []
        remaining = _MAX_FILE_BYTES + 1
        while remaining > 0:
            chunk = os.read(fd, min(1024 * 1024, remaining))
            if not chunk:
                break
            chunks.append(chunk)
            remaining -= len(chunk)
        data = b"".join(chunks)
        if len(data) > _MAX_FILE_BYTES:
            raise ValueError(f"{path} exceeds the {_MAX_FILE_BYTES}-byte cap")
        return data, (info.st_dev, info.st_ino)
    finally:
        os.close(fd)


def _parse_positive(token, label):
    value = float(token)
    if not math.isfinite(value):
        raise ValueError(f"{label} overflows to non-finite: {token!r}")
    if value == 0.0:
        # A producer token with a nonzero mantissa underflowing to zero, and
        # an exact zero residual/tolerance, cannot be plotted on the log
        # scale or used as a ratio denominator: refuse instead of faking it.
        raise ValueError(f"{label} must be positive: {token!r}")
    return value


def _extract(data, label):
    try:
        text = data.decode("utf-8")
    except UnicodeDecodeError:
        raise ValueError(f"{label} must be UTF-8 text") from None
    if "\x00" in text or "\r" in text:
        raise ValueError(f"{label} must use LF line endings without NUL bytes")
    if text and not text.endswith("\n"):
        raise ValueError(f"{label} must end with a newline")
    observed = []
    seen = set()
    for line in text.split("\n"):
        if _MARKER not in line:
            continue
        match = _ORACLE_LINE.match(line)
        if match is None:
            raise ValueError(f"malformed native pressure oracle line in {label}")
        fields = match.groupdict()
        iteration = int(fields["iter"])
        corrector = int(fields["corrector"])
        if iteration < 1:
            raise ValueError("native pressure oracle iter must be at least 1")
        if (iteration, corrector) in seen:
            raise ValueError(
                "duplicate native pressure oracle line for one iter/corrector"
            )
        seen.add((iteration, corrector))
        vals = {"iter": iteration, "corrector": corrector}
        for key in (
            "csr_relative",
            "double_only_relative",
            "physical_face_relative",
            "requested_tolerance",
        ):
            vals[key] = _parse_positive(fields[key], key)
        vals["csr_closed"] = fields["csr_closed"] == "1"
        vals["physical_face_closed"] = fields["physical_face_closed"] == "1"
        vals["production_commit_authorized"] = False
        vals["read_only"] = True
        if vals["csr_closed"] != (vals["csr_relative"] <= vals["requested_tolerance"]):
            raise ValueError("native CSR gate contradiction")
        if vals["physical_face_closed"] != (
            vals["physical_face_relative"] <= vals["requested_tolerance"]
        ):
            raise ValueError("native face gate contradiction")
        observed.append(vals)
    if not observed:
        raise ValueError("no native V79 pressure lines")
    return observed


def extract_native_oracle(log_path):
    text = _checked_path(log_path)
    data, _identity = _read_bounded(text)
    return _extract(data, text)


def _check_output_target(target, protected):
    if target.is_symlink():
        raise ValueError(f"output must not be a symlink: {target}")
    if target.exists():
        info = target.stat()
        if not stat.S_ISREG(info.st_mode):
            raise ValueError(f"output is not a regular file: {target}")
        if (info.st_dev, info.st_ino) in protected:
            raise ValueError("output must not overwrite an input file")
    if str(target.resolve()) in protected:
        raise ValueError("output must not overwrite an input file")


def _atomic_write(target, payload):
    fd, tmp_name = tempfile.mkstemp(
        dir=target.parent, prefix=target.name + ".", suffix=".partial"
    )
    try:
        os.fchmod(fd, 0o644)
        with os.fdopen(fd, "wb") as stream:
            stream.write(payload)
        os.replace(tmp_name, target)
    except BaseException:
        Path(tmp_name).unlink(missing_ok=True)
        raise


def _log_limits(values):
    low = min(values)
    high = max(values)
    lower = 10.0 ** max(-323, math.floor(math.log10(low)) - 1)
    upper = 10.0 ** min(308, math.ceil(math.log10(high)) + 1)
    if lower >= low:
        lower = low / 10.0
    upper = max(high, upper)
    return lower, upper


def _render_png(fig):
    buffer = io.BytesIO()
    try:
        fig.tight_layout()
        fig.savefig(buffer, format="png", dpi=190)
    finally:
        plt.close(fig)
    return buffer.getvalue()


def _first_corrector(rows, predicate, label):
    candidates = [r for r in rows if predicate(r)]
    if not candidates:
        raise ValueError(f"missing {label} closure mode")
    selected = [r for r in candidates if r["iter"] == 1 and r["corrector"] == 0]
    if not selected:
        raise ValueError(
            f"{label} closure is not at the first pressure corrector "
            "(iter=1 corrector=0) this comparison reports"
        )
    return selected[0]


def run(csr_log, face_log, report_dir):
    csr_text = _checked_path(csr_log)
    face_text = _checked_path(face_log)
    out = Path(_checked_path(report_dir))
    if out.is_symlink():
        raise ValueError("output directory must not be a symlink")
    if out.exists() and not out.is_dir():
        raise ValueError(f"output directory is not a directory: {out}")
    csr_bytes, csr_identity = _read_bounded(csr_text)
    face_bytes, face_identity = _read_bounded(face_text)
    before = _first_corrector(
        _extract(csr_bytes, csr_text),
        lambda r: r["csr_closed"] and not r["physical_face_closed"],
        "CSR-only",
    )
    after = _first_corrector(
        _extract(face_bytes, face_text),
        lambda r: r["physical_face_closed"] and not r["csr_closed"],
        "physical-face-only",
    )
    if before["requested_tolerance"] != after["requested_tolerance"]:
        raise ValueError("changed physical pressure gate")
    tolerance = before["requested_tolerance"]
    factor = before["physical_face_relative"] / after["physical_face_relative"]
    if not math.isfinite(factor):
        raise ValueError("physical face improvement factor is not finite")
    data = {
        "schema": "CFDX-PRESSURE-ORACLE-COMPARISON-V79/1",
        "state": "BFS20540_FIRST_PRESSURE_CORRECTOR_ONLY",
        "first_csr_oracle": before,
        "face_defect_corrected": after,
        "physical_face_improvement_factor": factor,
        "native_linear_certificates": False,
        "production_commit_authorized": False,
        "physical_validation_authorized": False,
    }
    json_payload = (json.dumps(data, indent=2, allow_nan=False) + "\n").encode()

    values = [
        [
            before["csr_relative"],
            before["physical_face_relative"],
            before["double_only_relative"],
        ],
        [
            after["csr_relative"],
            after["physical_face_relative"],
            after["double_only_relative"],
        ],
    ]
    gate_label = f"Unchanged {tolerance:.3g} gate"
    fig, ax = plt.subplots(figsize=(9.3, 5.1))
    labels = ["CSR high/low", "Rhie-Chow face", "CSR double only"]
    x = np.arange(2)
    width = 0.22
    for i, label in enumerate(labels):
        ax.bar(x + (i - 1) * width, [values[0][i], values[1][i]], width, label=label)
    ax.axhline(tolerance, ls="--", color="black", lw=1, label=gate_label)
    ax.set_yscale("log")
    ax.set_ylim(*_log_limits([v for row in values for v in row] + [tolerance]))
    ax.set_xticks(
        x, ["After direct high/low solve", "After one physical-face defect step"]
    )
    ax.set_ylabel("Independent relative L2 residual (original operators)")
    ax.set_title("CFDX BFS20540: CSR closure is not physical-face closure")
    ax.legend(loc="upper left", fontsize=8)
    ax.grid(axis="y", alpha=0.2)
    first_png = _render_png(fig)

    fig, ax = plt.subplots(figsize=(8.5, 4.5))
    face_values = [before["physical_face_relative"], after["physical_face_relative"]]
    ax.plot(
        [0, 1],
        face_values,
        marker="o",
        lw=2,
        label="True Rhie-Chow face continuity",
    )
    ax.axhline(tolerance, ls="--", color="black", label="Unchanged gate")
    ax.set_yscale("log")
    ax.set_ylim(*_log_limits(face_values + [tolerance]))
    ax.set_xticks(
        [0, 1], ["CSR high/low oracle", "One additional full-face Newton correction"]
    )
    ax.set_ylabel("Relative cell-divergence L2")
    ax.set_title("Physical continuity reduction on the same 20,540-cell BFS")
    ax.legend()
    ax.grid(alpha=0.2)
    second_png = _render_png(fig)

    protected = {
        str(Path(csr_text).resolve()),
        str(Path(face_text).resolve()),
        csr_identity,
        face_identity,
    }
    for name in _OUTPUT_NAMES:
        _check_output_target(out / name, protected)
    out.mkdir(parents=True, exist_ok=True)
    if out.is_symlink() or not out.is_dir():
        raise ValueError(f"output directory is not a directory: {out}")
    for name in _OUTPUT_NAMES:
        _check_output_target(out / name, protected)
    payloads = (json_payload, first_png, second_png)
    for name, payload in zip(_OUTPUT_NAMES, payloads):
        _atomic_write(out / name, payload)
    return data


def main(argv=None):
    argv = list(sys.argv[1:] if argv is None else argv)
    seen = [
        token.split("=", 1)[0]
        for token in argv
        if token.startswith("--") and token != "--"
    ]
    if len(seen) != len(set(seen)):
        print("error: duplicate option", file=sys.stderr)
        return 2
    p = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    p.add_argument("--csr-log", required=True, type=Path)
    p.add_argument("--face-log", required=True, type=Path)
    p.add_argument("--output-dir", required=True, type=Path)
    try:
        args = p.parse_args(argv)
    except SystemExit as exc:
        return int(exc.code or 0)
    try:
        data = run(args.csr_log, args.face_log, args.output_dir)
    except (ValueError, OSError, RuntimeError) as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 2
    print(json.dumps(data, indent=2, allow_nan=False))
    return 0


if __name__ == "__main__":
    sys.exit(main())
