"""Génération des maillages carrés pour la validation MMS de Poisson 2D.

Usage : python3 scripts/generate_mms_meshes.py --output-dir /tmp/mms_meshes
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
DEFAULT_SIZES = (16, 32, 64)
# Gmsh element type 3 is the 4-node quadrilateral.
QUADRILATERAL = 3
# Physical group tags, shared with generate_mms_mesh_numpy.py which
# writes the same files: 1=left, 2=right, 3=bottom, 4=top, 10=fluid.
BOUNDARY_GROUPS = (("bottom", 3), ("right", 2), ("top", 4), ("left", 1))


class _Once(argparse.Action):
    def __call__(self, parser, namespace, values, option_string=None):
        if getattr(namespace, self.dest, None) is not None:
            parser.error(f"argument {option_string}: may be given only once")
        setattr(namespace, self.dest, values)


def _size(value):
    if not re.fullmatch(r"[0-9]+", value) or (len(value) > 1 and value.startswith("0")):
        raise argparse.ArgumentTypeError(f"size must be a canonical integer: {value!r}")
    size = int(value)
    if not MIN_SIZE <= size <= MAX_SIZE:
        raise argparse.ArgumentTypeError(
            f"size must be between {MIN_SIZE} and {MAX_SIZE}: {value!r}"
        )
    return size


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


def generate_square_mesh(gmsh, n_cells_per_side, output_path):
    """Write a structured n x n quadrilateral square; return the cell count."""
    gmsh.initialize()
    try:
        gmsh.option.setNumber("General.Verbosity", 1)
        gmsh.model.add("mms_square")
        p0 = gmsh.model.geo.addPoint(0.0, 0.0, 0.0)
        p1 = gmsh.model.geo.addPoint(1.0, 0.0, 0.0)
        p2 = gmsh.model.geo.addPoint(1.0, 1.0, 0.0)
        p3 = gmsh.model.geo.addPoint(0.0, 1.0, 0.0)
        lines = [
            gmsh.model.geo.addLine(p0, p1),  # bottom
            gmsh.model.geo.addLine(p1, p2),  # right
            gmsh.model.geo.addLine(p2, p3),  # top
            gmsh.model.geo.addLine(p3, p0),  # left
        ]
        loop = gmsh.model.geo.addCurveLoop(lines)
        surface = gmsh.model.geo.addPlaneSurface([loop])
        for line in lines:
            gmsh.model.geo.mesh.setTransfiniteCurve(line, n_cells_per_side + 1)
        gmsh.model.geo.mesh.setTransfiniteSurface(surface)
        # Recombine into quadrilaterals so the mesh really holds the
        # n x n cells the script announces, not 2 * n x n triangles.
        gmsh.model.geo.mesh.setRecombine(2, surface)
        # Boundary names must attach to 1D physical groups; naming a
        # bare line tag leaves the boundary patches empty on import.
        for line, (name, tag) in zip(lines, BOUNDARY_GROUPS, strict=True):
            group = gmsh.model.addPhysicalGroup(1, [line], tag)
            gmsh.model.setPhysicalName(1, group, name)
        group = gmsh.model.addPhysicalGroup(2, [surface], 10)
        gmsh.model.setPhysicalName(2, group, "fluid")
        gmsh.model.geo.synchronize()
        gmsh.model.mesh.generate(2)
        types, tags, _ = gmsh.model.mesh.getElements(2, surface)
        n_cells = sum(len(element_tags) for element_tags in tags)
        if list(types) != [QUADRILATERAL] or n_cells != n_cells_per_side**2:
            raise RuntimeError(
                f"expected {n_cells_per_side**2} quadrilaterals for size "
                f"{n_cells_per_side}, got {n_cells} cells of types {list(types)}"
            )
        gmsh.option.setNumber("Mesh.MshFileVersion", 2.2)
        gmsh.write(str(output_path))
        return n_cells
    finally:
        gmsh.finalize()


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    parser.add_argument("--output-dir", type=_output_dir, action=_Once)
    parser.add_argument("--sizes", nargs="+", type=_size, action=_Once)
    args = parser.parse_args(argv)
    output_dir = Path("/tmp/mms_meshes") if args.output_dir is None else args.output_dir
    sizes = list(DEFAULT_SIZES) if args.sizes is None else args.sizes
    if len(set(sizes)) != len(sizes):
        parser.error("--sizes must not contain duplicates")
    try:
        _check_output_dir(output_dir)
        destinations = [output_dir / f"mms_square_{n}x{n}.msh" for n in sizes]
        for dest in destinations:
            _check_destination(dest)
    except (OSError, ValueError) as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 2
    try:
        import gmsh
    except Exception as exc:  # noqa: BLE001 - gmsh missing or its native library broken
        print(f"error: gmsh is required: {exc}", file=sys.stderr)
        return 2
    staged = []
    try:
        # Generate the whole family into staging files first, so a failure
        # cannot leave a partial family behind.
        for n, dest in zip(sizes, destinations, strict=True):
            fd, tmp_name = tempfile.mkstemp(
                dir=output_dir, prefix=f".{dest.name}.", suffix=".msh"
            )
            os.close(fd)
            tmp = Path(tmp_name)
            staged.append((tmp, dest, n, None))
            n_cells = generate_square_mesh(gmsh, n, tmp)
            staged[-1] = (tmp, dest, n, n_cells)
        for tmp, dest, _, _ in staged:
            _check_destination(dest)
            os.replace(tmp, dest)
    except Exception as exc:  # noqa: BLE001 - gmsh raises plain Exception on failure
        for tmp, _, _, _ in staged:
            tmp.unlink(missing_ok=True)
        print(f"error: {exc}", file=sys.stderr)
        return 1
    try:
        for _, dest, _, n_cells in staged:
            print(f"[OK] {dest} : {n_cells} cellules", flush=True)
    except BrokenPipeError:
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
