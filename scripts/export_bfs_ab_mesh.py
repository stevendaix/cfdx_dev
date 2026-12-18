"""Export the project's reconstructed full six-block mesh for bfs_sst_ab."""

import sys

import numpy as np
from generate_th03_openfoam_blockmesh import H, make_structured_mesh


def export(stream):
    mesh = make_structured_mesh("full")
    nc, nf, npnt = (mesh[k] for k in ("n_cells", "n_faces", "n_points"))
    if (
        nc != 20540
        or not np.all(np.diff(mesh["cell_offsets"]) == 6)
        or not np.all(np.diff(mesh["face_offsets"]) == 4)
    ):
        raise ValueError("Expected 20540 hexahedra")
    print(npnt, nf, nc, file=stream)
    np.savetxt(stream, mesh["points"] / H, fmt="%.17g")
    np.savetxt(stream, mesh["face_vertices"].reshape(-1, 4), fmt="%d")
    np.savetxt(
        stream,
        np.column_stack((mesh["owner"].astype(np.int64), mesh["neighbour"])),
        fmt="%d",
    )
    np.savetxt(stream, mesh["cell_faces"].reshape(-1, 6), fmt="%d")
    groups = {}
    for patch in mesh["boundary_patch_assignment"]:
        name = {"wall": "wall", "symmetryPlane": "startup"}.get(
            patch["type"], patch["name"]
        )
        groups.setdefault(name, []).extend(patch["face_ids"])
    print(len(groups), file=stream)
    for name, ids in groups.items():
        print(name, len(ids), *ids, file=stream)


if __name__ == "__main__":
    export(sys.stdout)
