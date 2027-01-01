"""Radial sensitivity family, not by itself a valid uniform refinement series."""

import argparse
import importlib.util
import os
import re
import stat
import sys
import tempfile
from pathlib import Path

SCRIPT = Path(__file__).resolve().parent / "generate_2d_validation_meshes.py"
RADIAL_LAYERS = (24, 36, 48, 72)
MIN_SURFACE_POINTS = 16
MAX_SURFACE_POINTS = 4096


class _Once(argparse.Action):
    def __call__(self, parser, namespace, values, option_string=None):
        if getattr(namespace, self.dest, None) is not None:
            parser.error(f"argument {option_string}: may be given only once")
        setattr(namespace, self.dest, values)


def _surface_points(value):
    if not re.fullmatch(r"[0-9]+", value) or (len(value) > 1 and value.startswith("0")):
        raise argparse.ArgumentTypeError(
            f"surface points must be a canonical integer: {value!r}"
        )
    points = int(value)
    if not MIN_SURFACE_POINTS <= points <= MAX_SURFACE_POINTS:
        raise argparse.ArgumentTypeError(
            f"at least 16 half-surface points required, at most {MAX_SURFACE_POINTS}"
        )
    return points


def _load_meshgen():
    spec = importlib.util.spec_from_file_location(
        "cfdx_generate_2d_validation_meshes", SCRIPT
    )
    if spec is None or spec.loader is None:
        raise RuntimeError(f"cannot load mesh generator: {SCRIPT}")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def _output_dir(value):
    if not value:
        raise argparse.ArgumentTypeError("--output-dir must not be empty")
    return Path(value)


def _check_output_dir(path):
    # Refuse symlinked ancestors so meshes never land through a link.
    for ancestor in (path, *path.parents):
        try:
            mode = ancestor.lstat().st_mode
        except FileNotFoundError:
            continue
        if stat.S_ISLNK(mode):
            raise ValueError(f"output path contains a symlink: {ancestor}")
        if ancestor == path and not stat.S_ISDIR(mode):
            raise ValueError(f"output path is not a directory: {path}")
    path.mkdir(parents=True, exist_ok=True)
    if not path.is_dir() or path.is_symlink():
        raise ValueError(f"output path is not a directory: {path}")


def _check_destination(path):
    try:
        mode = path.lstat().st_mode
    except FileNotFoundError:
        return
    if not stat.S_ISREG(mode):
        raise ValueError(f"destination is not a regular file: {path}")


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    parser.add_argument("--output-dir", type=_output_dir, required=True, action=_Once)
    parser.add_argument(
        "--surface-points",
        type=_surface_points,
        default=None,
        action=_Once,
    )
    args = parser.parse_args(argv)
    surface_points = 64 if args.surface_points is None else args.surface_points
    try:
        _check_output_dir(args.output_dir)
        destinations = [
            args.output_dir / f"naca0012_n{surface_points}_r{nr}.h5"
            for nr in RADIAL_LAYERS
        ]
        for dest in destinations:
            _check_destination(dest)
        meshgen = _load_meshgen()
        # Generate everything before writing, so a failure cannot leave a
        # partial family behind.
        meshes = [meshgen.naca_o_grid(surface_points, nr, 20.0) for nr in RADIAL_LAYERS]
        staged = []
        try:
            for dest, (points, cells, boundary) in zip(
                destinations, meshes, strict=True
            ):
                if not len(cells):
                    raise RuntimeError(f"empty mesh generated for {dest}")
                fd, tmp_name = tempfile.mkstemp(
                    dir=args.output_dir, prefix=f".{dest.name}.", suffix=".tmp"
                )
                os.close(fd)
                tmp = Path(tmp_name)
                staged.append((tmp, dest, len(cells)))
                meshgen.write_mesh(tmp, points, cells, boundary)
            for tmp, dest, _ in staged:
                _check_destination(dest)
                os.replace(tmp, dest)
        except BaseException:
            for tmp, _, _ in staged:
                tmp.unlink(missing_ok=True)
            raise
    except (OSError, RuntimeError, ValueError) as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 2
    try:
        for _, dest, cells in staged:
            print(f"WROTE {dest} cells={cells}", flush=True)
    except BrokenPipeError:
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
