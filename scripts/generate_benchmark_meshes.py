"""Génération des maillages cubiques 3D pour benchmark."""

import argparse
import os
import re
import stat
import sys
import tempfile
from pathlib import Path

MIN_SIZE = 1
MAX_SIZE = 100
DEFAULT_SIZES = (22, 47)
# Gmsh element type 5 is the 8-node hexahedron.
HEXAHEDRON = 5
# Outward-oriented face loops over the 12 cube edges (bottom, top, front,
# right, back, left); a negative entry traverses the edge in reverse.
FACE_LOOPS = (
    (-4, -3, -2, -1),
    (5, 6, 7, 8),
    (1, 10, -5, -9),
    (2, 11, -6, -10),
    (3, 12, -7, -11),
    (4, 9, -8, -12),
)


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


def generate_cube_mesh(gmsh, n_per_side, output_path):
    """Write a structured n x n x n hexahedral cube; return the cell count."""
    gmsh.initialize()
    try:
        gmsh.option.setNumber("General.Verbosity", 0)
        gmsh.model.add("bench_cube")
        pts = []
        for z in (0.0, 1.0):
            for x, y in ((0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0)):
                pts.append(gmsh.model.geo.addPoint(x, y, z))
        edges = []
        for layer in (0, 4):
            for i in range(4):
                edges.append(
                    gmsh.model.geo.addLine(pts[layer + i], pts[layer + (i + 1) % 4])
                )
        for i in range(4):
            edges.append(gmsh.model.geo.addLine(pts[i], pts[i + 4]))
        surfaces = []
        for face_idx, loop_edges in enumerate(FACE_LOOPS):
            loop = gmsh.model.geo.addCurveLoop(
                [
                    edges[abs(edge) - 1] if edge > 0 else -edges[abs(edge) - 1]
                    for edge in loop_edges
                ]
            )
            surface = gmsh.model.geo.addPlaneSurface([loop])
            surfaces.append(surface)
            group = gmsh.model.addPhysicalGroup(2, [surface], face_idx + 1)
            gmsh.model.setPhysicalName(2, group, f"face_{face_idx}")
        surface_loop = gmsh.model.geo.addSurfaceLoop(surfaces)
        volume = gmsh.model.geo.addVolume([surface_loop])
        group = gmsh.model.addPhysicalGroup(3, [volume], 1)
        gmsh.model.setPhysicalName(3, group, "fluid")
        # The requested size drives the mesh: n cells per side, structured.
        for edge in edges:
            gmsh.model.geo.mesh.setTransfiniteCurve(edge, n_per_side + 1)
        for surface in surfaces:
            gmsh.model.geo.mesh.setTransfiniteSurface(surface)
            gmsh.model.geo.mesh.setRecombine(2, surface)
        gmsh.model.geo.mesh.setTransfiniteVolume(volume)
        gmsh.model.geo.synchronize()
        gmsh.model.mesh.generate(3)
        types, tags, _ = gmsh.model.mesh.getElements(3, volume)
        n_cells = sum(len(element_tags) for element_tags in tags)
        if list(types) != [HEXAHEDRON] or n_cells != n_per_side**3:
            raise RuntimeError(
                f"expected {n_per_side**3} hexahedra for size "
                f"{n_per_side}, got {n_cells} cells of types {list(types)}"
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
    output_dir = (
        Path("/tmp/bench_meshes") if args.output_dir is None else args.output_dir
    )
    sizes = list(DEFAULT_SIZES) if args.sizes is None else args.sizes
    if len(set(sizes)) != len(sizes):
        parser.error("--sizes must not contain duplicates")
    try:
        _check_output_dir(output_dir)
        destinations = [output_dir / f"bench_cube_{n}x{n}x{n}.msh" for n in sizes]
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
            n_cells = generate_cube_mesh(gmsh, n, tmp)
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
            print(f"[OK] {dest} : {n_cells} cellules 3D", flush=True)
    except BrokenPipeError:
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
