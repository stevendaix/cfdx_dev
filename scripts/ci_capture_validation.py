"""Create CI metadata/inventory for the numerical evidence artifact.

The actual solver output is captured by the authoritative verbose CTest step
in cfdx-validation.yml.  This helper never reruns a solver; it records the
test inventory and CI provenance even when the preceding gate failed.
"""

from __future__ import annotations

import argparse
import json
import os
import platform
import stat
import subprocess
import sys
import tempfile
from pathlib import Path

# ``ctest -N`` only lists tests; a bounded wait keeps a hung inventory from
# suppressing the evidence upload this step exists to feed.
INVENTORY_TIMEOUT_SECONDS = 300
MAX_INVENTORY_BYTES = 16 * 1024 * 1024


class _NoDuplicate(argparse.Action):
    def __call__(self, parser, namespace, values, option_string=None):
        if getattr(namespace, self.dest, None) is not None:
            parser.error(f"duplicate option {option_string}")
        setattr(namespace, self.dest, values)


def _prepare_output_dir(output_dir: Path) -> None:
    try:
        info = output_dir.lstat()
    except FileNotFoundError:
        output_dir.mkdir(parents=True)
        return
    if stat.S_ISLNK(info.st_mode) or not stat.S_ISDIR(info.st_mode):
        raise ValueError(f"{output_dir}: output directory is not a real directory")


def _write_atomically(path: Path, data: bytes) -> None:
    # Rename replaces the directory entry itself, so a pre-existing symlink,
    # FIFO or hardlink at ``path`` is never followed or blocked on.
    fd, tmp_name = tempfile.mkstemp(dir=path.parent, prefix=f".{path.name}.")
    try:
        with os.fdopen(fd, "wb") as handle:
            handle.write(data)
        os.replace(tmp_name, path)
    except BaseException:
        try:
            os.unlink(tmp_name)
        except OSError:
            pass
        raise


def _capture_inventory(
    build_dir: Path, output_dir: Path
) -> tuple[bytes, int | None, str | None]:
    """Run ``ctest -N`` bounded in time and size; record, never raise."""
    fd, tmp_name = tempfile.mkstemp(dir=output_dir, prefix=".ctest-inventory.")
    return_code: int | None = None
    error: str | None = None
    try:
        with os.fdopen(fd, "wb") as sink:
            try:
                proc = subprocess.run(
                    ["ctest", "--test-dir", str(build_dir), "-N"],
                    stdout=sink,
                    stderr=subprocess.STDOUT,
                    check=False,
                    timeout=INVENTORY_TIMEOUT_SECONDS,
                )
                return_code = proc.returncode
            except subprocess.TimeoutExpired:
                error = (
                    f"ctest inventory timed out after "
                    f"{INVENTORY_TIMEOUT_SECONDS} seconds"
                )
            except OSError as exc:
                error = f"ctest inventory could not run: {exc}"
        with open(tmp_name, "rb") as handle:
            inventory = handle.read(MAX_INVENTORY_BYTES + 1)
    finally:
        try:
            os.unlink(tmp_name)
        except OSError:
            pass
    if len(inventory) > MAX_INVENTORY_BYTES:
        inventory = inventory[:MAX_INVENTORY_BYTES] + (
            f"\n[ci_capture_validation: inventory truncated at "
            f"{MAX_INVENTORY_BYTES} bytes]\n".encode()
        )
    if error is not None:
        inventory += f"[ci_capture_validation: {error}]\n".encode()
    return inventory, return_code, error


def _environment_value(name: str) -> str | None:
    value = os.environ.get(name)
    if value is None:
        return None
    # A non-UTF-8 environment byte arrives as a lone surrogate; recording it
    # verbatim would emit JSON that strict parsers reject.
    return "".join(
        "\ufffd" if 0xD800 <= ord(char) <= 0xDFFF else char for char in value
    )


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(allow_abbrev=False)
    parser.add_argument("--build-dir", action=_NoDuplicate, required=True)
    parser.add_argument("--output-dir", action=_NoDuplicate, required=True)
    args = parser.parse_args(argv)
    for option, value in (
        ("--build-dir", args.build_dir),
        ("--output-dir", args.output_dir),
    ):
        if not value or "\x00" in value:
            parser.error(f"{option} must be a non-empty path")
    build_dir = Path(args.build_dir)
    output_dir = Path(args.output_dir)

    try:
        _prepare_output_dir(output_dir)
        inventory, return_code, error = _capture_inventory(build_dir, output_dir)
        _write_atomically(output_dir / "ctest-inventory.log", inventory)

        metadata: dict[str, object] = {
            "status": "DIAGNOSTIC_ONLY",
            "inventory_return_code": return_code,
            "python": platform.python_version(),
            "platform": platform.platform(),
            "commit": _environment_value("GITHUB_SHA"),
            "workflow": _environment_value("GITHUB_WORKFLOW"),
            "run_id": _environment_value("GITHUB_RUN_ID"),
            "run_attempt": _environment_value("GITHUB_RUN_ATTEMPT"),
            "ref": _environment_value("GITHUB_REF"),
            "full_solver_log": "../ctest-full.log",
        }
        if error is not None:
            metadata["inventory_error"] = error
        _write_atomically(
            output_dir / "diagnostic_metadata.json",
            (json.dumps(metadata, indent=2, allow_nan=False) + "\n").encode("utf-8"),
        )
    except (OSError, ValueError) as exc:
        print(f"ci_capture_validation: {exc}", file=sys.stderr)
        return 2

    # This step is deliberately non-gating and must succeed after a failed
    # solver test so the evidence upload is not suppressed.
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
