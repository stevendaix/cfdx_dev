"""Collect evidence without ever inferring physical qualification from CTest PASS."""

import argparse
import json
import os
import stat
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src/cfdx/python"))
from cfdx.qualification_evidence import qualification_evidence_manifest


class _SingleAction(argparse.Action):
    """Scalar option that may be given at most once."""

    def __call__(self, parser, namespace, values, option_string=None):
        if getattr(namespace, self.dest) is not None:
            raise argparse.ArgumentError(
                self, f"{option_string} may be given only once"
            )
        setattr(namespace, self.dest, values)


def _path_arg(value: str) -> Path:
    if not value or "\x00" in value:
        raise argparse.ArgumentTypeError("path must not be empty")
    return Path(value)


def _check_output_target(output: Path, registry: Path, evidence_root: Path) -> None:
    """Refuse to write through a link/FIFO or over an input.

    The index must never overwrite the registry, a proof or an artifact:
    writing it inside the evidence root would destroy evidence (or let a
    later run collect its own index), and a symlink/FIFO target would
    redirect or block the write.
    """
    resolved = output.resolve()
    if resolved == registry.resolve():
        raise ValueError(f"output would overwrite the registry: {output}")
    root = evidence_root.resolve()
    if resolved == root or root in resolved.parents:
        raise ValueError(f"output must not be inside the evidence root: {output}")
    if os.path.lexists(output):
        info = output.lstat()
        if stat.S_ISLNK(info.st_mode) or not stat.S_ISREG(info.st_mode):
            raise ValueError(f"refusing to write output to non-regular file: {output}")
        if os.path.lexists(registry) and os.path.samefile(output, registry):
            raise ValueError(f"output would overwrite the registry: {output}")
    parent = output.parent
    if os.path.lexists(parent):
        info = parent.lstat()
        if stat.S_ISLNK(info.st_mode) or not stat.S_ISDIR(info.st_mode):
            raise ValueError(f"output parent is not a directory: {parent}")


def _write_output(output: Path, manifest: dict) -> None:
    parent = output.parent
    if not os.path.lexists(parent):
        parent.mkdir(parents=True)
    text = json.dumps(manifest, indent=2, sort_keys=True, allow_nan=False) + "\n"
    handle, temporary = tempfile.mkstemp(
        dir=parent, prefix=f".{output.name}.", suffix=".tmp"
    )
    try:
        with os.fdopen(handle, "w", encoding="utf-8") as stream:
            stream.write(text)
        os.replace(temporary, output)
    except BaseException:
        try:
            os.unlink(temporary)
        except OSError:
            pass
        raise


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    parser.add_argument(
        "--registry", required=True, type=_path_arg, action=_SingleAction
    )
    parser.add_argument(
        "--evidence-root", required=True, type=_path_arg, action=_SingleAction
    )
    parser.add_argument("--commit", required=True, action=_SingleAction)
    parser.add_argument("--output", required=True, type=_path_arg, action=_SingleAction)
    args = parser.parse_args(argv)
    try:
        _check_output_target(args.output, args.registry, args.evidence_root)
        manifest = qualification_evidence_manifest(
            args.registry, args.evidence_root, args.commit
        )
        _write_output(args.output, manifest)
    except (ValueError, OSError) as error:
        print(f"Cannot collect qualification evidence: {error}", file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
