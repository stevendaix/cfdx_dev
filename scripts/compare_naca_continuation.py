#!/usr/bin/env python3
"""Validate independently produced CFDX NACA run summaries.

The CSV is user-supplied (no in-repo producer), so it is parsed strictly
and fail-closed: the exact header below, one plain row per
(mesh, strategy) run, literal ``true``/``false`` flags and plain decimal
numeric tokens. Unknown, duplicated or reordered columns, extra or
missing values, blank lines, quoted fields, non-canonical numeric
tokens (spaces, signs, underscores, leading zeros, ``nan``/``inf``,
overflow or underflow such as ``1e-999`` silently flushing a residual
to zero, ``-0`` in a nonnegative measurement) and duplicated
(mesh, strategy) runs are rejected, never credited. The CSV is read
once as a bounded regular non-symlink file and the JSON output is
written atomically, never through a symlink or over the input.
"""

from __future__ import annotations

import argparse
import json
import math
import os
import re
import stat
import sys
import tempfile

FIELDS = (
    "mesh",
    "strategy",
    "converged",
    "wall_seconds",
    "true_momentum_residual",
    "true_continuity_residual",
    "mass_imbalance",
    "cl",
    "cd",
    "cp_error",
    "cf_error",
)

_HEADER = ",".join(FIELDS)
_MESHES = ("N64", "N128", "N256")
_NONNEGATIVE = (
    "wall_seconds",
    "true_momentum_residual",
    "true_continuity_residual",
    "mass_imbalance",
    "cp_error",
    "cf_error",
)
_MAX_FILE_BYTES = 16 * 1024**2
_MAX_ROWS = 100_000
_MAX_PATH_CHARS = 4096
_MAX_STRATEGY_CHARS = 128
_NUMBER_TOKEN = re.compile(r"-?(?:0|[1-9][0-9]*)(?:\.[0-9]+)?(?:[eE][+-]?[0-9]+)?\Z")


def _checked_path(path: object) -> str:
    if isinstance(path, (str, os.PathLike)):
        text = os.fspath(path)
        if type(text) is not str:
            raise ValueError("path must be a text path")
    else:
        raise ValueError("path must be a path")  # noqa: TRY004 - uniform contract
    if not text or len(text) > _MAX_PATH_CHARS or "\x00" in text:
        raise ValueError("path must be a bounded non-empty path")
    if any(ord(char) < 0x20 or ord(char) == 0x7F for char in text):
        raise ValueError("path must not contain control characters")
    return text


def _read_bounded(path: str) -> tuple[bytes, tuple[int, int]]:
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


def _parse_number(token: str, mesh: str, key: str) -> float:
    if len(token) > 64 or not _NUMBER_TOKEN.match(token):
        raise ValueError(f"{mesh}: {key} is not a plain decimal number")
    value = float(token)
    if not math.isfinite(value):
        raise ValueError(f"{mesh}: {key} nonfinite")
    mantissa = token.lower().split("e", 1)[0].replace("-", "").replace(".", "")
    if value == 0.0 and mantissa.strip("0"):
        # e.g. 1e-999: a nonzero measurement must not flush to zero.
        raise ValueError(f"{mesh}: {key} underflows to zero")
    if value == 0.0 and token.startswith("-"):
        raise ValueError(f"{mesh}: {key} must not be -0")
    return value


def _analyze_text(text: str) -> dict:
    if "\x00" in text:
        raise ValueError("run summary contains NUL")
    lines = text.split("\n")
    if lines and lines[-1] == "":
        lines.pop()
    lines = [line.removesuffix("\r") for line in lines]
    if not lines or lines[0] != _HEADER:
        raise ValueError("Required columns: " + ", ".join(FIELDS))
    raw_rows = lines[1:]
    if not raw_rows:
        raise ValueError("No runs found")
    if len(raw_rows) > _MAX_ROWS:
        raise ValueError("too many runs")

    output = []
    seen: set[tuple[str, str]] = set()
    for line in raw_rows:
        values = line.split(",")
        if len(values) != len(FIELDS) or any('"' in value for value in values):
            raise ValueError("each run row must have exactly the required columns")
        row = dict(zip(FIELDS, values, strict=True))
        mesh = row["mesh"]
        if mesh not in _MESHES:
            raise ValueError("Unknown mesh " + mesh)
        strategy = row["strategy"]
        if (
            not strategy
            or len(strategy) > _MAX_STRATEGY_CHARS
            or strategy != strategy.strip()
            or any(ord(char) < 0x20 or ord(char) == 0x7F for char in strategy)
        ):
            raise ValueError("strategy must be a bounded plain label")
        if (mesh, strategy) in seen:
            raise ValueError(f"duplicate run {mesh}/{strategy}")
        seen.add((mesh, strategy))
        if row["converged"] not in ("true", "false"):
            raise ValueError("converged must be true or false")

        numeric = {key: _parse_number(row[key], mesh, key) for key in FIELDS[3:]}
        if any(numeric[key] < 0.0 for key in _NONNEGATIVE):
            raise ValueError("Invalid negative measurement")

        output.append(
            {
                "mesh": mesh,
                "strategy": strategy,
                "converged": row["converged"] == "true",
                **numeric,
            }
        )

    return {
        "results": output,
        "note": (
            "Input data reproduced only. Converged flags are user-supplied, "
            "not independently certified."
        ),
    }


def analyze(path):
    text_path = _checked_path(path)
    data, _identity = _read_bounded(text_path)
    try:
        text = data.decode("utf-8")
    except UnicodeDecodeError:
        raise ValueError("run summary is not valid UTF-8") from None
    return _analyze_text(text)


def _write_output(out_path: str, payload: str, input_identity) -> None:
    try:
        info = os.lstat(out_path)
    except FileNotFoundError:
        info = None
    except OSError as exc:
        raise ValueError(f"cannot stat {out_path}: {exc.strerror or exc}") from None
    if info is not None:
        if stat.S_ISLNK(info.st_mode) or not stat.S_ISREG(info.st_mode):
            raise ValueError("output must be a regular file, not a symlink")
        if (info.st_dev, info.st_ino) == input_identity:
            raise ValueError("output must not overwrite the input CSV")
    directory = os.path.dirname(os.path.abspath(out_path))
    fd, temporary = tempfile.mkstemp(dir=directory, prefix=".naca-", suffix=".tmp")
    try:
        with os.fdopen(fd, "w", encoding="utf-8", newline="\n") as stream:
            stream.write(payload)
        os.replace(temporary, out_path)
    except BaseException:
        try:
            os.unlink(temporary)
        except OSError:
            pass
        raise


class _OnceAction(argparse.Action):
    def __call__(self, parser, namespace, values, option_string=None):
        if getattr(namespace, "_seen_" + self.dest, False):
            parser.error(f"argument {option_string}: may only be given once")
        setattr(namespace, "_seen_" + self.dest, True)
        setattr(namespace, self.dest, values)


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(allow_abbrev=False)
    parser.add_argument("csv")
    parser.add_argument("--out", default="naca_comparison.json", action=_OnceAction)
    args = parser.parse_args(argv)
    try:
        csv_path = _checked_path(args.csv)
        out_path = _checked_path(args.out)
        data, identity = _read_bounded(csv_path)
        try:
            text = data.decode("utf-8")
        except UnicodeDecodeError:
            raise ValueError("run summary is not valid UTF-8") from None
        report = _analyze_text(text)
        payload = json.dumps(report, indent=2, allow_nan=False) + "\n"
        _write_output(out_path, payload, identity)
    except (ValueError, OSError) as error:
        print(str(error), file=sys.stderr)
        return 2
    print(f"Validated {len(report['results'])} rows; wrote {args.out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
