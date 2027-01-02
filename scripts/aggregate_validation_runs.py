"""Aggregate validation CSV files deterministically with provenance checks."""

from __future__ import annotations

import argparse
import csv
import io
import os
import stat
import sys
import tempfile
from pathlib import Path, PurePosixPath

MAX_FILE_BYTES = 16 * 1024 * 1024
MAX_TOTAL_BYTES = 64 * 1024 * 1024


class _NoDuplicate(argparse.Action):
    def __call__(self, parser, namespace, values, option_string=None):
        if getattr(namespace, self.dest, None) is not None:
            parser.error(f"duplicate option {option_string}")
        setattr(namespace, self.dest, values)


def read_rows(path: Path) -> tuple[list[str], list[dict[str, str]]]:
    info = path.lstat()
    if not stat.S_ISREG(info.st_mode):
        raise ValueError(f"{path}: input is not a regular file")
    if info.st_size > MAX_FILE_BYTES:
        raise ValueError(f"{path}: input exceeds {MAX_FILE_BYTES} bytes")
    raw = path.read_bytes()
    if len(raw) > MAX_FILE_BYTES:
        raise ValueError(f"{path}: input exceeds {MAX_FILE_BYTES} bytes")
    if raw.startswith(b"\xef\xbb\xbf"):
        raise ValueError(f"{path}: BOM is not allowed in CSV header")
    try:
        text = raw.decode("utf-8")
    except UnicodeDecodeError as exc:
        raise ValueError(f"{path}: input is not valid UTF-8") from exc
    if "\x00" in text:
        raise ValueError(f"{path}: NUL byte in CSV input")
    try:
        reader = csv.DictReader(io.StringIO(text, newline=""), strict=True)
        fieldnames = reader.fieldnames
        if not fieldnames or any(
            not name or name != name.strip() for name in fieldnames
        ):
            raise ValueError(f"{path}: missing or invalid CSV header")
        if len(set(fieldnames)) != len(fieldnames):
            raise ValueError(f"{path}: duplicate CSV header")
        if "source_file" in fieldnames:
            raise ValueError(
                f"{path}: input cannot override reserved source_file provenance"
            )
        rows = list(reader)
    except csv.Error as exc:
        raise ValueError(f"{path}: invalid CSV: {exc}") from exc
    if any(None in row or any(value is None for value in row.values()) for row in rows):
        raise ValueError(f"{path}: row does not match the CSV header")
    if not rows:
        raise ValueError(f"{path}: no data rows")
    return list(fieldnames), rows


def _validate_pattern(pattern: str) -> None:
    parts = PurePosixPath(pattern).parts
    if (
        not pattern
        or pattern.startswith(("/", "\\"))
        or ".." in parts
        or "\x00" in pattern
    ):
        raise ValueError(f"invalid --pattern {pattern!r}: must stay in input dir")


def aggregate(input_dir: Path, pattern: str, output: Path, keys: list[str]) -> None:
    if len(set(keys)) != len(keys) or any(
        not key or key != key.strip() or key == "source_file" for key in keys
    ):
        raise ValueError(f"invalid --key values: {keys!r}")
    _validate_pattern(pattern)
    if not input_dir.is_dir():
        raise ValueError(f"Input directory does not exist: {input_dir}")
    if output.is_symlink():
        raise ValueError(f"output must not be a symlink: {output}")
    if output.exists() and not output.is_file():
        raise ValueError(f"output is not a regular file: {output}")

    resolved_output = output.resolve()
    matched = sorted(
        input_dir.glob(pattern),
        key=lambda p: p.relative_to(input_dir).as_posix(),
    )
    files: list[Path] = []
    for path in matched:
        if path.resolve() == resolved_output and not path.is_symlink():
            continue  # rerun onto a previous aggregate inside the input dir
        info = path.lstat()
        if not stat.S_ISREG(info.st_mode):
            raise ValueError(f"{path}: input is not a regular file")
        if not path.resolve().is_relative_to(input_dir.resolve()):
            raise ValueError(f"{path}: input escapes the input directory")
        if output.exists() and os.path.samefile(path, output):
            raise ValueError(f"{path}: output aliases an input file")
        files.append(path)
    if not files:
        raise ValueError(f"No files matching {pattern} in {input_dir}")

    rows: list[dict[str, str]] = []
    fields: list[str] = []
    seen: set[tuple[str, ...]] = set()
    total_bytes = 0

    for path in files:
        total_bytes += path.lstat().st_size
        if total_bytes > MAX_TOTAL_BYTES:
            raise ValueError(f"inputs exceed {MAX_TOTAL_BYTES} bytes in total")
        file_fields, file_rows = read_rows(path)
        if not fields:
            fields = file_fields
        elif set(file_fields) != set(fields):
            raise ValueError(f"{path}: schema {file_fields} does not match {fields}")
        missing = [key for key in keys if key not in file_fields]
        if missing:
            raise ValueError(f"{path}: missing key columns: {', '.join(missing)}")
        for row in file_rows:
            key = tuple(row[name] for name in keys)
            if any(not part or part != part.strip() for part in key):
                raise ValueError(
                    f"{path}: validation key contains an empty value or padded value"
                )
            if key in seen:
                raise ValueError(
                    f"duplicate validation key {key} found while reading {path}"
                )
            seen.add(key)
            merged = {field: row[field] for field in fields}
            merged["source_file"] = path.relative_to(input_dir).as_posix()
            rows.append(merged)

    output.parent.mkdir(parents=True, exist_ok=True)
    tmp_path: Path | None = None
    try:
        with tempfile.NamedTemporaryFile(
            mode="w",
            newline="",
            encoding="utf-8",
            dir=output.parent,
            prefix=output.name + ".",
            suffix=".tmp",
            delete=False,
        ) as handle:
            tmp_path = Path(handle.name)
            writer = csv.DictWriter(
                handle, fieldnames=[*fields, "source_file"], extrasaction="raise"
            )
            writer.writeheader()
            writer.writerows(rows)
        os.replace(tmp_path, output)
    except BaseException:
        if tmp_path is not None:
            tmp_path.unlink(missing_ok=True)
        raise


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(allow_abbrev=False)
    parser.add_argument("--input-dir", type=Path, required=True, action=_NoDuplicate)
    parser.add_argument("--pattern", default=None, action=_NoDuplicate)
    parser.add_argument("--output", type=Path, required=True, action=_NoDuplicate)
    parser.add_argument("--key", nargs="+", default=None, action=_NoDuplicate)
    args = parser.parse_args(argv)
    try:
        aggregate(
            args.input_dir,
            args.pattern if args.pattern is not None else "*.csv",
            args.output,
            args.key if args.key is not None else ["case"],
        )
    except (ValueError, OSError) as exc:
        print(str(exc), file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
