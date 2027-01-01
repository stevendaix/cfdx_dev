"""Generate a deterministic body-fitted meridional VMFL036 axisymmetric mesh.

The mesh is an annular polar grid around the spherical body. The inner
boundary is the sphere meridian and the outer boundary is the documented
circular farfield of radius 50D. No Gmsh dependency is used.
"""

from __future__ import annotations

import argparse
import math
import os
import re
import stat
import sys
import tempfile
from pathlib import Path

MIN_NR = 8
MIN_NT = 16
MAX_SIZE = 2048
DEFAULT_NR = 80
DEFAULT_NT = 120


class _Once(argparse.Action):
    def __call__(self, parser, namespace, values, option_string=None):
        if getattr(namespace, self.dest, None) is not None:
            parser.error(f"argument {option_string}: may be given only once")
        setattr(namespace, self.dest, values)


def _size(minimum):
    def parse(value):
        if (
            not re.fullmatch(r"[0-9]+", value)
            or (len(value) > 1 and value.startswith("0"))
            or len(value) > len(str(MAX_SIZE))
        ):
            raise argparse.ArgumentTypeError(
                f"size must be a canonical integer: {value!r}"
            )
        size = int(value)
        if not minimum <= size <= MAX_SIZE:
            raise argparse.ArgumentTypeError(
                f"size must be between {minimum} and {MAX_SIZE}: {value!r}"
            )
        return size

    return parse


def _output(value):
    if not value:
        raise argparse.ArgumentTypeError("--output must not be empty")
    return Path(value)


def _check_parent(path):
    parent = path.parent
    # Refuse symlinked ancestors so meshes never land through a link.
    for ancestor in (parent, *parent.parents):
        try:
            mode = ancestor.lstat().st_mode
        except FileNotFoundError:
            continue
        if stat.S_ISLNK(mode):
            raise ValueError(f"output path contains a symlink: {ancestor}")
        if ancestor == parent and not stat.S_ISDIR(mode):
            raise ValueError(f"output parent is not a directory: {parent}")
    parent.mkdir(parents=True, exist_ok=True)
    if not parent.is_dir() or parent.is_symlink():
        raise ValueError(f"output parent is not a directory: {parent}")


def _check_destination(path):
    try:
        mode = path.lstat().st_mode
    except FileNotFoundError:
        return
    if not stat.S_ISREG(mode):
        raise ValueError(f"destination is not a regular file: {path}")


def _validate_size(name, value, minimum):
    if isinstance(value, bool) or not isinstance(value, int):
        raise TypeError(f"{name} must be an integer: {value!r}")
    if not minimum <= value <= MAX_SIZE:
        raise ValueError(f"{name} must be between {minimum} and {MAX_SIZE}: {value!r}")
    return value


def write_mesh(nr: int, nt: int, out: Path) -> None:
    nr = _validate_size("nr", nr, MIN_NR)
    nt = _validate_size("nt", nt, MIN_NT)
    if not isinstance(out, (str, os.PathLike)) or not os.fspath(out):
        raise TypeError(f"output must be a non-empty path: {out!r}")
    dest = Path(out)
    _check_parent(dest)
    _check_destination(dest)
    diameter = 1.0
    radius = 0.5 * diameter
    outer = 50.0 * diameter
    radii = [radius + (outer - radius) * (i / nr) ** 1.65 for i in range(nr + 1)]
    theta = [math.pi * j / nt for j in range(nt + 1)]
    # Write into a staging file first, so a failure cannot truncate an
    # existing mesh or leave a partial one behind.
    fd, tmp_name = tempfile.mkstemp(
        dir=dest.parent, prefix=f".{dest.name}.", suffix=".axmesh"
    )
    tmp = Path(tmp_name)
    try:
        with os.fdopen(fd, "w", encoding="utf-8") as handle:
            handle.write("CFDX_AXISYMMETRIC_POLAR_V2\n")
            handle.write(f"{nr} {nt} {diameter:.17g} {outer:.17g}\n")
            for s in radii:
                for t in theta:
                    handle.write(f"{s * math.cos(t):.17g} {s * math.sin(t):.17g}\n")
        _check_destination(dest)
        os.replace(tmp, dest)
    except BaseException:
        tmp.unlink(missing_ok=True)
        raise
    print(
        f"VMFL036_AXISYMESH: PASS nr={nr} nt={nt} "
        f"cells={nr * nt} nodes={(nr + 1) * (nt + 1)}",
        flush=True,
    )


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    parser.add_argument("--nr", type=_size(MIN_NR), action=_Once)
    parser.add_argument("--nt", type=_size(MIN_NT), action=_Once)
    parser.add_argument("--output", type=_output, action=_Once, required=True)
    args = parser.parse_args(argv)
    nr = DEFAULT_NR if args.nr is None else args.nr
    nt = DEFAULT_NT if args.nt is None else args.nt
    try:
        _check_parent(args.output)
        _check_destination(args.output)
    except (OSError, ValueError) as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 2
    try:
        write_mesh(nr, nt, args.output)
    except BrokenPipeError:
        return 1
    except (OSError, ValueError) as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
