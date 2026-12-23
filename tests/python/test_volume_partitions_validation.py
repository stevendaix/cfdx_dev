"""Volume tile reader rejects degenerate/inverted cells and malformed types."""

import h5py
import numpy as np
import pytest
from cfdx.volume_partitions import read_volume_partition

_TETRA = [(0, 2, 1), (0, 1, 3), (1, 2, 3), (2, 0, 3)]


def _write(path, points, faces=_TETRA):
    vertices, offsets = [], [0]
    for face in faces:
        vertices.extend(face)
        offsets.append(len(vertices))
    with h5py.File(path, "w") as h5:
        h5["points"] = np.asarray(points, dtype=float)
        h5["face_vertices"] = np.asarray(vertices, dtype=np.int64)
        h5["face_offsets"] = np.asarray(offsets, dtype=np.int64)
        h5["cell_faces"] = np.arange(len(faces), dtype=np.int64)
        h5["cell_offsets"] = np.asarray([0, len(faces)], dtype=np.int64)
        h5["fields/scalar/T"] = np.asarray([1.0])
    return path


def test_valid_tetrahedron_at_extreme_scales(tmp_path):
    base = [(0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1)]
    for scale in (1e-200, 1.0, 1e200):
        path = _write(
            tmp_path / f"s{scale}.h5",
            [(x * scale, y * scale, z * scale) for x, y, z in base],
        )
        tile = read_volume_partition(path, np.int64(0), count=1)
        assert tile.total_cells == 1


@pytest.mark.parametrize(
    "points,faces",
    [
        # Flat (zero-volume) cell: closed topology, degenerate geometry.
        ([(0, 0, 0), (1, 0, 0), (0, 1, 0), (1, 1, 0)], _TETRA),
        # Duplicate coordinates collapse the cell to zero volume.
        ([(0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 0)], _TETRA),
        # One flipped face: undirected edges still pair up.
        (
            [(0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1)],
            [(0, 1, 2), *_TETRA[1:]],
        ),
        # All faces flipped: oriented but inverted (negative volume).
        (
            [(0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1)],
            [tuple(reversed(face)) for face in _TETRA],
        ),
    ],
)
def test_degenerate_or_inverted_cells_rejected(tmp_path, points, faces):
    path = _write(tmp_path / "bad.h5", points, faces)
    with pytest.raises(ValueError, match="degenerate|inverted|nonmanifold"):
        read_volume_partition(path, 0, count=1)


def test_malformed_argument_types(tmp_path):
    path = _write(tmp_path / "ok.h5", [(0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1)])
    with pytest.raises(TypeError, match="path"):
        read_volume_partition(123, 0, count=1)
    with pytest.raises(ValueError, match="field"):
        read_volume_partition(path, 0, count=1, field=123)
    with pytest.raises(ValueError, match="budget"):
        read_volume_partition(path, 0, count=True)
