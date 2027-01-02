"""Generic computed-vs-reference QoI comparison for CFDX validation campaigns."""

from __future__ import annotations

import argparse
import csv
import io
import json
import math
import os
import re
import stat
import sys
import tempfile
from pathlib import Path

MAX_FILE_BYTES = 16 * 1024 * 1024
# aggregate_validation_runs.py appends this provenance column; it is the only
# non-numeric column a comparison input may carry.
PROVENANCE_COLUMN = "source_file"
_NUMBER = re.compile(r"[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?")


class _NoDuplicate(argparse.Action):
    def __call__(self, parser, namespace, values, option_string=None):
        if getattr(namespace, self.dest, None) is not None:
            parser.error(f"duplicate option {option_string}")
        setattr(namespace, self.dest, values)


def _read_regular_file(path: Path) -> bytes:
    info = path.lstat()
    if not stat.S_ISREG(info.st_mode):
        raise ValueError(f"{path}: input is not a regular file")
    if info.st_size > MAX_FILE_BYTES:
        raise ValueError(f"{path}: input exceeds {MAX_FILE_BYTES} bytes")
    fd = os.open(path, os.O_RDONLY | os.O_NOFOLLOW | os.O_NONBLOCK)
    try:
        if not stat.S_ISREG(os.fstat(fd).st_mode):
            raise ValueError(f"{path}: input is not a regular file")
        with os.fdopen(fd, "rb") as handle:
            fd = -1
            raw = handle.read(MAX_FILE_BYTES + 1)
    finally:
        if fd >= 0:
            os.close(fd)
    if len(raw) > MAX_FILE_BYTES:
        raise ValueError(f"{path}: input exceeds {MAX_FILE_BYTES} bytes")
    return raw


def read_csv(path: Path) -> dict[str, dict[str, float]]:
    raw = _read_regular_file(path)
    if raw.startswith(b"\xef\xbb\xbf"):
        raise ValueError(f"{path}: BOM is not allowed in CSV header")
    try:
        text = raw.decode("utf-8")
    except UnicodeDecodeError as exc:
        raise ValueError(f"{path}: input is not valid UTF-8") from exc
    if "\x00" in text:
        raise ValueError(f"{path}: NUL byte in CSV input")
    result: dict[str, dict[str, float]] = {}
    try:
        reader = csv.DictReader(io.StringIO(text, newline=""), strict=True)
        fieldnames = reader.fieldnames
        if not fieldnames or any(
            not name or name != name.strip() for name in fieldnames
        ):
            raise ValueError(f"{path}: missing or invalid CSV header")
        if len(set(fieldnames)) != len(fieldnames):
            raise ValueError(f"{path}: duplicate CSV header")
        if "case" not in fieldnames:
            raise ValueError(f"{path}: CSV must contain a 'case' column")
        for row_number, row in enumerate(reader, start=2):
            if None in row or any(value is None for value in row.values()):
                raise ValueError(
                    f"{path}:{row_number}: row does not match the CSV header"
                )
            case = row["case"]
            if not case or case != case.strip():
                raise ValueError(
                    f"{path}:{row_number}: empty or padded case identifier"
                )
            if case in result:
                raise ValueError(f"{path}:{row_number}: duplicate case '{case}'")
            values: dict[str, float] = {}
            for name, value in row.items():
                if name == "case" or value == "":
                    continue
                if name == PROVENANCE_COLUMN:
                    continue
                if value.lower() in (
                    "nan",
                    "inf",
                    "+inf",
                    "-inf",
                    "infinity",
                    "+infinity",
                    "-infinity",
                ):
                    raise ValueError(f"{path}:{row_number}: QoI '{name}' is not finite")
                if _NUMBER.fullmatch(value) is None:
                    raise ValueError(
                        f"{path}:{row_number}: non-numeric QoI '{name}'={value!r}"
                    )
                number = float(value)
                if not math.isfinite(number):
                    raise ValueError(f"{path}:{row_number}: QoI '{name}' is not finite")
                # A nonzero source decimal rounded all the way to binary64 zero
                # would erase an error or change the zero-reference convention.
                mantissa = value.lower().partition("e")[0]
                if number == 0.0 and any(
                    digit.isdecimal() and int(digit) != 0 for digit in mantissa
                ):
                    raise ValueError(
                        f"{path}:{row_number}: QoI '{name}' underflows to zero"
                    )
                values[name] = number
            result[case] = values
    except csv.Error as exc:
        raise ValueError(f"{path}: invalid CSV: {exc}") from exc
    if not result:
        raise ValueError(f"{path}: no data rows")
    return result


def _validate_qoi(qoi: list[str]) -> None:
    if len(set(qoi)) != len(qoi) or any(
        not name or name != name.strip() or name in ("case", PROVENANCE_COLUMN)
        for name in qoi
    ):
        raise ValueError(f"invalid --qoi values: {qoi!r}")


def _validate_output(output: Path, inputs: tuple[Path, Path]) -> None:
    if output.is_symlink():
        raise ValueError(f"output must not be a symlink: {output}")
    if output.exists():
        if not output.is_file():
            raise ValueError(f"output is not a regular file: {output}")
        for path in inputs:
            if path.exists() and os.path.samefile(output, path):
                raise ValueError(f"output aliases an input file: {path}")
    resolved = output.resolve()
    for path in inputs:
        if resolved == path.resolve():
            raise ValueError(f"output aliases an input file: {path}")


def _write_output(output: Path, data: str) -> None:
    output.parent.mkdir(parents=True, exist_ok=True)
    mode = stat.S_IMODE(output.stat().st_mode) if output.exists() else 0o644
    tmp_path: Path | None = None
    try:
        with tempfile.NamedTemporaryFile(
            mode="w",
            encoding="utf-8",
            dir=output.parent,
            prefix=output.name + ".",
            suffix=".tmp",
            delete=False,
        ) as handle:
            tmp_path = Path(handle.name)
            handle.write(data)
        tmp_path.chmod(mode)
        os.replace(tmp_path, output)
    except BaseException:
        if tmp_path is not None:
            tmp_path.unlink(missing_ok=True)
        raise


def compare(
    computed_path: Path, reference_path: Path, qoi: list[str], output: Path | None
) -> str:
    _validate_qoi(qoi)
    if (
        computed_path.exists()
        and reference_path.exists()
        and os.path.samefile(computed_path, reference_path)
    ):
        raise ValueError("computed and reference alias the same file")
    if output is not None:
        _validate_output(output, (computed_path, reference_path))
    computed = read_csv(computed_path)
    reference = read_csv(reference_path)
    computed_cases = set(computed)
    reference_cases = set(reference)
    missing_computed = sorted(reference_cases - computed_cases)
    missing_reference = sorted(computed_cases - reference_cases)
    if missing_computed or missing_reference:
        raise ValueError(
            "case-set mismatch: "
            f"missing computed={missing_computed}; "
            f"missing reference={missing_reference}"
        )

    results = []
    for case in sorted(computed_cases):
        for name in qoi:
            if name not in computed[case] or name not in reference[case]:
                raise ValueError(f"missing QoI '{name}' for case '{case}'")
            cv = computed[case][name]
            rv = reference[case][name]
            absolute_error = abs(cv - rv)
            relative_error = absolute_error / abs(rv) if rv != 0.0 else None
            if not math.isfinite(absolute_error) or (
                relative_error is not None and not math.isfinite(relative_error)
            ):
                raise ValueError(f"non-finite error for QoI '{name}' case '{case}'")
            results.append(
                {
                    "case": case,
                    "qoi": name,
                    "computed": cv,
                    "reference": rv,
                    "absolute_error": absolute_error,
                    "relative_error": relative_error,
                }
            )

    report = {
        "computed": str(computed_path),
        "reference": str(reference_path),
        "qoi": qoi,
        "results": results,
    }
    data = json.dumps(report, indent=2, allow_nan=False) + "\n"
    if output is not None:
        _write_output(output, data)
    return data


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(allow_abbrev=False)
    parser.add_argument("--computed", type=Path, required=True, action=_NoDuplicate)
    parser.add_argument("--reference", type=Path, required=True, action=_NoDuplicate)
    parser.add_argument("--qoi", nargs="+", required=True, action=_NoDuplicate)
    parser.add_argument("--output", type=Path, action=_NoDuplicate)
    args = parser.parse_args(argv)
    try:
        data = compare(args.computed, args.reference, args.qoi, args.output)
    except (ValueError, OSError) as exc:
        print(str(exc), file=sys.stderr)
        return 2
    if args.output is None:
        print(data, end="")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
