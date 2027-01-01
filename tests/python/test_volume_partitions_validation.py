"""Volume tile reader rejects degenerate/inverted cells and malformed types."""

import os
from dataclasses import replace

import h5py
import numpy as np
import pytest
from cfdx.volume_partitions import VolumePartition, read_volume_partition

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


@pytest.mark.parametrize(
    "points,faces",
    [
        # Two disjoint tetrahedra claimed as one cell.
        (
            [
                (0, 0, 0),
                (1, 0, 0),
                (0, 1, 0),
                (0, 0, 1),
                (2, 0, 0),
                (3, 0, 0),
                (2, 1, 0),
                (2, 0, 1),
            ],
            [*_TETRA, *[(a + 4, b + 4, c + 4) for a, b, c in _TETRA]],
        ),
        # A reversed inner shell (hole) inside the outer tetrahedron.
        (
            [
                (0, 0, 0),
                (1, 0, 0),
                (0, 1, 0),
                (0, 0, 1),
                (0.1, 0.1, 0.1),
                (0.2, 0.1, 0.1),
                (0.1, 0.2, 0.1),
                (0.1, 0.1, 0.2),
            ],
            [*_TETRA, *[(a + 4, c + 4, b + 4) for a, b, c in _TETRA]],
        ),
        # Two tetrahedra touching at a single vertex (pinch point).
        (
            [
                (0, 0, 0),
                (1, 0, 0),
                (0, 1, 0),
                (0, 0, 1),
                (2, 0, 0),
                (2, 1, 0),
                (2, 0, 1),
            ],
            [
                *_TETRA,
                *[tuple(0 if v == 0 else v + 3 for v in face) for face in _TETRA],
            ],
        ),
    ],
)
def test_disconnected_cell_shells_rejected(tmp_path, points, faces):
    path = _write(tmp_path / "shells.h5", points, faces)
    with pytest.raises(ValueError, match="disconnected|nonmanifold"):
        read_volume_partition(path, 0, count=1)


def test_malformed_argument_types(tmp_path):
    path = _write(tmp_path / "ok.h5", [(0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1)])
    with pytest.raises(TypeError, match="path"):
        read_volume_partition(123, 0, count=1)
    with pytest.raises(ValueError, match="field"):
        read_volume_partition(path, 0, count=1, field=123)
    with pytest.raises(ValueError, match="budget"):
        read_volume_partition(path, 0, count=True)


@pytest.mark.parametrize("scale", [np.nextafter(0.0, 1.0), 1e308, np.finfo(float).max])
def test_volume_partition_finite_extreme_scale(tmp_path, scale):
    base = [(0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1)]
    path = _write(
        tmp_path / "finite.h5", [(x * scale, y * scale, z * scale) for x, y, z in base]
    )
    tile = read_volume_partition(path, 0, count=1)
    assert tile.total_cells == 1
    assert np.array_equal(tile.points, np.array(base) * scale)


@pytest.mark.parametrize("valid", [True, False])
def test_volume_partition_finite_coordinates_overflowing_difference(tmp_path, valid):
    points = [
        (-1e308, 0.0, 0.0),
        (1e308, 0.0, 0.0),
        (-1e308, 1e308, 0.0),
        (-1e308, 0.0, 1e308),
    ]
    faces = _TETRA if valid else [tuple(reversed(face)) for face in _TETRA]
    path = _write(tmp_path / "wide.h5", points, faces)
    if valid:
        tile = read_volume_partition(path, 0, count=1)
        assert tile.total_cells == 1
        assert np.array_equal(tile.points, np.array(points))
    else:
        with pytest.raises(ValueError, match="degenerate|inverted"):
            read_volume_partition(path, 0, count=1)


def _native_two_cells(path):
    from cfdx.io.hdf5_writer import _meshio_to_cfdx, _write_mesh_topology

    mesh = {
        "points": [
            (0.0, 0.0, 0.0),
            (1.0, 0.0, 0.0),
            (0.0, 1.0, 0.0),
            (0.0, 0.0, 1.0),
            (0.0, 0.0, -1.0),
        ],
        "cells": {"tetra": [[0, 1, 2, 3], [0, 2, 1, 4]]},
    }
    csr = _meshio_to_cfdx(mesh)
    assert csr["n_faces"] == 7
    assert np.count_nonzero(csr["neighbour"] >= 0) == 1
    with h5py.File(path, "w") as h5:
        _write_mesh_topology(h5, csr)
        h5["fields/scalar/T"] = np.asarray([10.0, 20.0])
    return path


def _global_face_rings(tile):
    stream = tile.polyhedron_stream.tolist()
    pos = 0
    cells = []
    for _ in tile.original_cell_ids:
        rings = []
        n_faces = stream[pos]
        pos += 1
        for _ in range(n_faces):
            n_vertices = stream[pos]
            pos += 1
            rings.append(
                tuple(
                    int(tile.original_point_ids[v])
                    for v in stream[pos : pos + n_vertices]
                )
            )
            pos += n_vertices
        cells.append(rings)
    assert pos == len(stream)
    return cells


def _signed_volume(points, rings):
    # Independent orientation check using origin-based triangle summation.
    return (
        sum(
            float(np.dot(points[a], np.cross(points[b], points[c])))
            for ring in rings
            for a, b, c in [
                (ring[0], ring[i], ring[i + 1]) for i in range(1, len(ring) - 1)
            ]
        )
        / 6.0
    )


def test_shared_native_face_is_oriented_outward_per_cell(tmp_path):
    path = _native_two_cells(tmp_path / "native.h5")
    for start, count in [(0, 1), (1, 1), (0, 2)]:
        tile = read_volume_partition(path, start, count=count, field="/fields/scalar/T")
        assert tile.original_cell_ids.tolist() == list(range(start, start + count))
        assert tile.field_values.tolist() == [10.0, 20.0][start : start + count]
        with h5py.File(path, "r") as h5:
            points = h5["points"][:]
        rings = _global_face_rings(tile)
        for cell in rings:
            assert _signed_volume(points, cell) == pytest.approx(1 / 6)
        if count == 2:
            shared = [next(r for r in cell if set(r) == {0, 1, 2}) for cell in rings]
            assert shared[0] == tuple(reversed(shared[1]))


@pytest.mark.parametrize(
    "malformed",
    [
        "missing",
        "both_missing",
        "same_cell",
        "not_incident",
        "bad_owner",
        "bad_neighbour",
        "wrong_size",
    ],
)
def test_shared_native_tile_ownership_contract(tmp_path, malformed):
    path = _native_two_cells(tmp_path / "invalid.h5")
    with h5py.File(path, "r+") as h5:
        shared = int(np.flatnonzero(h5["neighbour"][:] >= 0)[0])
        if malformed == "missing":
            del h5["owner"]
        elif malformed == "both_missing":
            del h5["owner"]
            del h5["neighbour"]
        elif malformed == "same_cell":
            h5["neighbour"][shared] = 0
        elif malformed == "not_incident":
            h5["neighbour"][shared] = -1
        elif malformed == "bad_owner":
            h5["owner"][shared] = 2
        elif malformed == "bad_neighbour":
            h5["neighbour"][shared] = -2
        elif malformed == "wrong_size":
            data = h5["owner"][:-1]
            del h5["owner"]
            h5["owner"] = data
    with pytest.raises(ValueError, match="ownership|incident"):
        read_volume_partition(path, 1, count=1)


def test_shared_native_hexahedra_tile_preserves_both_positive_volumes(tmp_path):
    from cfdx.io.hdf5_writer import _meshio_to_cfdx, _write_mesh_topology

    points = np.array(
        [(x, y, z) for x in range(3) for y in range(2) for z in range(2)], dtype=float
    )
    index = {tuple(p): i for i, p in enumerate(points)}
    cells = []
    for x in (0, 1):
        cells.append(
            [
                index[p]
                for p in [
                    (x, 0, 0),
                    (x + 1, 0, 0),
                    (x + 1, 1, 0),
                    (x, 1, 0),
                    (x, 0, 1),
                    (x + 1, 0, 1),
                    (x + 1, 1, 1),
                    (x, 1, 1),
                ]
            ]
        )
    csr = _meshio_to_cfdx({"points": points, "cells": {"hexahedron": cells}})
    assert csr["n_faces"] == 11
    path = tmp_path / "hexa.h5"
    with h5py.File(path, "w") as h5:
        _write_mesh_topology(h5, csr)
    for start, count in [(0, 2), (1, 1), (0, 1)]:
        tile = read_volume_partition(path, start, count=count)
        for rings in _global_face_rings(tile):
            assert _signed_volume(points, rings) == pytest.approx(1.0)
    # Check that a wrong owner-oriented shared ring is still rejected.
    with h5py.File(path, "r+") as h5:
        fid = int(np.flatnonzero(h5["neighbour"][:] >= 0)[0])
        a, b = map(int, h5["face_offsets"][fid : fid + 2])
        h5["face_vertices"][a:b] = h5["face_vertices"][a:b][::-1]
    with pytest.raises(ValueError, match="nonmanifold|inverted"):
        read_volume_partition(path, 0, count=2)


def test_hostile_arguments_and_direct_construction(tmp_path):
    import os

    path = _write(tmp_path / "ok.h5", [(0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1)])

    class HostilePath(os.PathLike):
        def __fspath__(self):
            raise RuntimeError("boom")

    class HostileIndex:
        def __index__(self):
            raise RuntimeError("boom")

    class HostileStr(str):
        def __eq__(self, other):
            raise RuntimeError("boom")

        __hash__ = str.__hash__

    with pytest.raises(TypeError, match="path"):
        read_volume_partition(HostilePath(), 0, count=1)
    with pytest.raises(ValueError, match="budget"):
        read_volume_partition(path, HostileIndex(), count=1)
    with pytest.raises(ValueError, match="budget"):
        read_volume_partition(path, 0, count=HostileIndex())
    for bad_path in ("   ", "/tmp/\u202eevil.h5", "/tmp/" + "a" * 5000):
        with pytest.raises(ValueError, match="path"):
            read_volume_partition(bad_path, 0, count=1)
    tile = read_volume_partition(path, 0, count=1, field=HostileStr("/fields/scalar/T"))
    assert type(tile.field_name) is str
    assert tile.field_name == "/fields/scalar/T"
    with pytest.raises(ValueError, match="field"):
        read_volume_partition(path, 0, count=1, field="/fields/scalar/T\u202e")

    base = {
        "source": str(path),
        "source_identity": (1, 2, 3, 4),
        "original_cell_ids": np.array([0]),
        "original_point_ids": np.array([0, 1, 2, 3]),
        "points": np.array([(0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1)], float),
        "polyhedron_stream": np.array(
            [4, 3, 0, 2, 1, 3, 0, 1, 3, 3, 1, 2, 3, 3, 2, 0, 3]
        ),
        "field_name": None,
        "field_values": None,
        "total_cells": 1,
        "max_bytes": 16 * 1024 * 1024,
    }
    assert VolumePartition(**base).fraction == 1.0
    for change in (
        {"total_cells": 0},
        {"total_cells": True},
        {"field_name": "/fields/scalar/T"},
        {"field_values": np.array([1.0])},
        {"source": "/tmp/\u202e.h5"},
        {"points": np.full((4, 3), np.nan)},
        {"original_cell_ids": np.array([-1])},
        {"original_point_ids": np.array([0, 0, 1, 2])},
        {"source_identity": (1, 2)},
        {"max_bytes": 1},
        {
            "polyhedron_stream": np.array(
                [4, 3, 0, 2, 1, 3, 0, 1, 3, 3, 1, 2, 3, 3, 2, 0, 3, 99]
            )
        },
    ):
        with pytest.raises(ValueError, match="volume partition"):
            VolumePartition(**{**base, **change})


def test_volume_partition_preserves_pre_epoch_mtime(tmp_path):
    path = _write(
        tmp_path / "archived.h5", [(0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1)]
    )
    timestamp = -86400 * 10**9
    try:
        os.utime(path, ns=(timestamp, timestamp))
    except (OSError, OverflowError):
        pytest.skip("filesystem does not permit pre-epoch timestamps")
    source_stat = path.stat()
    if source_stat.st_mtime_ns >= 0:
        pytest.skip("filesystem does not preserve pre-epoch timestamps")
    tile = read_volume_partition(path, 0, count=1, field="/fields/scalar/T")
    assert tile.source_identity == (
        source_stat.st_dev,
        source_stat.st_ino,
        source_stat.st_size,
        source_stat.st_mtime_ns,
    )
    assert tile.total_cells == 1
    assert np.array_equal(tile.field_values, [1.0])


@pytest.mark.parametrize("mtime", [-(2**63), -1, 0, 2**63 - 1])
def test_volume_partition_source_identity_accepts_signed_mtime(tmp_path, mtime):
    path = _write(
        tmp_path / "identity.h5", [(0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1)]
    )
    tile = read_volume_partition(path, 0, count=1)
    assert replace(tile, source_identity=(1, 2, 3, mtime)).source_identity == (
        1,
        2,
        3,
        mtime,
    )


@pytest.mark.parametrize(
    "identity",
    [
        (-1, 2, 3, -1),
        (1, -2, 3, -1),
        (1, 2, -3, -1),
        (2**63, 2, 3, 0),
        (1, 2**63, 3, 0),
        (1, 2, 2**63, 0),
        (1, 2, 3, -(2**63) - 1),
        (1, 2, 3, 2**63),
    ],
)
def test_volume_partition_source_identity_rejects_bad_component(tmp_path, identity):
    path = _write(
        tmp_path / "bad-identity.h5", [(0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1)]
    )
    tile = read_volume_partition(path, 0, count=1)
    with pytest.raises(ValueError, match="source identity"):
        replace(tile, source_identity=identity)
