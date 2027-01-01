"""Génération maillage 2D structuré en NumPy (durable - sans Gmsh).

Écrit un .msh v2.2 avec éléments 1D (frontières) EXPLICITES.
Usage:
  python3 scripts/generate_mms_mesh_numpy.py --n 16 --output /tmp/mms_meshes/mms_square_16x16.msh
"""

import argparse
import os
import re
import stat
import sys
import tempfile
from pathlib import Path

MIN_SIZE = 1
MAX_SIZE = 2048
DEFAULT_SIZE = 16
# Physical group tags, shared with generate_mms_meshes.py which writes
# the same files: 1=left, 2=right, 3=bottom, 4=top, 10=fluid.
PHYSICAL_NAMES = (
    (1, 1, "left"),
    (1, 2, "right"),
    (1, 3, "bottom"),
    (1, 4, "top"),
    (2, 10, "fluid"),
)


class _Once(argparse.Action):
    def __call__(self, parser, namespace, values, option_string=None):
        if getattr(namespace, self.dest, None) is not None:
            parser.error(f"argument {option_string}: may be given only once")
        setattr(namespace, self.dest, values)


def _size(value):
    if (
        not re.fullmatch(r"[0-9]+", value)
        or (len(value) > 1 and value.startswith("0"))
        or len(value) > len(str(MAX_SIZE))
    ):
        raise argparse.ArgumentTypeError(f"size must be a canonical integer: {value!r}")
    size = int(value)
    if not MIN_SIZE <= size <= MAX_SIZE:
        raise argparse.ArgumentTypeError(
            f"size must be between {MIN_SIZE} and {MAX_SIZE}: {value!r}"
        )
    return size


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


def _write_mesh(n, coords, handle):
    def pt(i, j):
        return j * (n + 1) + i + 1  # 1-based Gmsh

    handle.write("$MeshFormat\n2.2 0 8\n$EndMeshFormat\n")
    handle.write("$PhysicalNames\n5\n")
    for dim, tag, name in PHYSICAL_NAMES:
        handle.write(f'{dim} {tag} "{name}"\n')
    handle.write("$EndPhysicalNames\n")
    handle.write(f"$Nodes\n{(n + 1) ** 2}\n")
    for j in range(n + 1):
        for i in range(n + 1):
            handle.write(f"{pt(i, j)} {coords[i]:.10f} {coords[j]:.10f} 0.0000000000\n")
    handle.write("$EndNodes\n")
    handle.write(f"$Elements\n{4 * n + 2 * n * n}\n")
    elem_id = 1
    # Frontières (type 1 = ligne) : left, right, bottom, top.
    boundary = (
        (1, [(pt(0, k), pt(0, k + 1)) for k in range(n)]),
        (2, [(pt(n, k), pt(n, k + 1)) for k in range(n)]),
        (3, [(pt(k, 0), pt(k + 1, 0)) for k in range(n)]),
        (4, [(pt(k, n), pt(k + 1, n)) for k in range(n)]),
    )
    for tag, lines in boundary:
        for first, second in lines:
            handle.write(f"{elem_id} 1 1 {tag} {first} {second}\n")
            elem_id += 1
    # Cellules (type 2 = triangle, tag physique 10 = fluid), CCW.
    for j in range(n):
        for i in range(n):
            handle.write(f"{elem_id} 2 1 10 {pt(i, j)} {pt(i + 1, j)} {pt(i, j + 1)}\n")
            elem_id += 1
            handle.write(
                f"{elem_id} 2 1 10 {pt(i + 1, j)} {pt(i + 1, j + 1)} {pt(i, j + 1)}\n"
            )
            elem_id += 1
    handle.write("$EndElements\n")


def generate_structured_mesh_2d(n: int, output_path) -> None:
    """Write a structured n x n triangle square mesh to output_path."""
    if isinstance(n, bool) or not isinstance(n, int):
        raise TypeError(f"size must be an integer: {n!r}")
    if not MIN_SIZE <= n <= MAX_SIZE:
        raise ValueError(f"size must be between {MIN_SIZE} and {MAX_SIZE}: {n!r}")
    import numpy as np

    dest = Path(output_path)
    _check_parent(dest)
    _check_destination(dest)
    coords = np.linspace(0.0, 1.0, n + 1)
    # Write into a staging file first, so a failure cannot truncate
    # an existing mesh or leave a partial one behind.
    fd, tmp_name = tempfile.mkstemp(
        dir=dest.parent, prefix=f".{dest.name}.", suffix=".msh"
    )
    tmp = Path(tmp_name)
    try:
        with os.fdopen(fd, "w") as handle:
            _write_mesh(n, coords, handle)
        _check_destination(dest)
        os.replace(tmp, dest)
    except BaseException:
        tmp.unlink(missing_ok=True)
        raise


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    parser.add_argument("--n", type=_size, action=_Once)
    parser.add_argument("--output", type=_output, action=_Once, required=True)
    args = parser.parse_args(argv)
    n = DEFAULT_SIZE if args.n is None else args.n
    try:
        import numpy  # noqa: F401
    except Exception as exc:  # noqa: BLE001 - numpy missing or broken
        print(f"error: numpy is required: {exc}", file=sys.stderr)
        return 2
    try:
        _check_parent(args.output)
        _check_destination(args.output)
    except (OSError, ValueError) as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 2
    try:
        generate_structured_mesh_2d(n, args.output)
    except (OSError, ValueError) as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 1
    try:
        print(
            f"[OK] {args.output} : {2 * n * n} triangles, "
            f"{4 * n} lignes frontières, {(n + 1) ** 2} points",
            flush=True,
        )
    except BrokenPipeError:
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
