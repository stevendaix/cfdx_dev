from pathlib import Path

import h5py
import numpy as np
import pytest
from cfdx.mesh_model import read_mesh_catalog


def write_mesh(path: Path) -> None:
    with h5py.File(path, "w") as h:
        h.attrs["format"] = "CFDX-HDF5-mesh-v1"
        h.attrs["n_cells"] = "4"
        h.create_dataset("points", data=np.zeros((8, 3)))
        h.create_dataset("owner", data=np.arange(6, dtype=np.uint64) % 4)
        h.create_dataset("neighbour", data=np.full(6, -1, dtype=np.int64))
        h.create_dataset("cell_offsets", data=np.arange(5, dtype=np.uint64))
        h.attrs["boundary_patches"] = "inlet:0:2:1;wall:2:4:0"
        h.create_dataset("patch_face_ids", data=np.arange(6, dtype=np.uint64))
        h.create_dataset(
            "patch_face_offsets", data=np.array([0, 2, 6], dtype=np.uint64)
        )


def test_catalog_reads_real_hdf5_patch_metadata(tmp_path):
    path = tmp_path / "mesh.h5"
    write_mesh(path)
    mesh = read_mesh_catalog(path)
    assert (mesh.n_points, mesh.n_faces, mesh.n_cells) == (8, 6, 4)
    assert mesh.patch_names == ("inlet", "wall")
    assert mesh.patch(0).type == "inlet"
    assert mesh.patch(0).face_count == 2
    assert mesh.patch(0).selection.index == 0


def test_catalog_rejects_missing_topology(tmp_path):
    path = tmp_path / "mesh.h5"
    with h5py.File(path, "w") as h:
        h.create_dataset("points", data=np.zeros((1, 3)))
    with pytest.raises(ValueError, match="mandatory topology"):
        read_mesh_catalog(path)


def test_patch_selection_has_stable_identity_independent_of_index(tmp_path):
    path = tmp_path / "mesh.h5"
    write_mesh(path)
    mesh = read_mesh_catalog(path)
    assert mesh.patch(0).stable_id == "patch:inlet"
    assert mesh.patch(0).selection.stable_id == "patch:inlet"


def test_catalog_rejects_duplicate_patch_names(tmp_path):
    path = tmp_path / "mesh.h5"
    write_mesh(path)
    with h5py.File(path, "a") as h:
        h.attrs["boundary_patches"] = "inlet:0:2:1;inlet:2:4:0"
    with pytest.raises(ValueError, match="unique"):
        read_mesh_catalog(path)


def test_cell_selection_has_stable_identity(tmp_path):
    path = tmp_path / "mesh.h5"
    write_mesh(path)
    mesh = read_mesh_catalog(path)
    assert mesh.cell(2).stable_id == "cell:2"
    assert mesh.cell(2).selection.stable_id == "cell:2"
    assert len(set(mesh.cell_ids)) == mesh.n_cells


def test_catalog_reads_multi_region_hdf5(tmp_path):
    path = tmp_path / "regions.h5"
    with h5py.File(path, "w") as h:
        regions = h.create_group("regions")
        for region_name, n_cells, patch_name in (
            ("fluid", 3, "inlet"),
            ("solid", 2, "wall"),
        ):
            g = regions.create_group(region_name)
            g.create_dataset("points", data=np.zeros((4, 3)))
            g.create_dataset("owner", data=np.arange(2, dtype=np.uint64))
            g.create_dataset("neighbour", data=np.full(2, -1, dtype=np.int64))
            g.create_dataset(
                "cell_offsets", data=np.arange(n_cells + 1, dtype=np.uint64)
            )
            g.attrs["n_cells"] = n_cells
            g.attrs["boundary_patches"] = f"{patch_name}:0:2:1"
            g.create_dataset("patch_face_ids", data=np.arange(2, dtype=np.uint64))
            g.create_dataset(
                "patch_face_offsets", data=np.array([0, 2], dtype=np.uint64)
            )
            g.create_dataset(
                "cell_ids",
                data=np.asarray(
                    [f"{region_name}-{i}" for i in range(n_cells)], dtype="S16"
                ),
            )
    mesh = read_mesh_catalog(path)
    assert tuple(r.name for r in mesh.regions) == ("fluid", "solid")
    assert mesh.n_cells == 5
    assert mesh.patch(0).stable_id == "region:fluid/patch:inlet"
    assert mesh.patch(1).stable_id == "region:solid/patch:wall"
    assert mesh.cell_ids[0] == "region:fluid/cell:fluid-0"
    assert mesh.cell_ids[-1] == "region:solid/cell:solid-1"


def _rewrite(path, mutate):
    write_mesh(path)
    with h5py.File(path, "a") as h:
        mutate(h)


def test_catalog_accepts_mesh_without_patch_schema(tmp_path):
    # The C++/Python writers omit the whole patch schema when there are no
    # boundary patches; that file must still open in the catalog.
    path = tmp_path / "mesh.h5"
    _rewrite(
        path,
        lambda h: (
            h.__delitem__("patch_face_ids"),
            h.__delitem__("patch_face_offsets"),
            h.attrs.__delitem__("boundary_patches"),
        ),
    )
    mesh = read_mesh_catalog(path)
    assert mesh.patches == ()
    assert mesh.n_cells == 4


@pytest.mark.parametrize(
    "mutate",
    [
        # owner/neighbour length mismatch and out-of-range cell indices
        lambda h: (
            h.__delitem__("neighbour"),
            h.create_dataset("neighbour", data=np.full(3, -1, dtype=np.int64)),
        ),
        lambda h: (
            h.__delitem__("owner"),
            h.create_dataset(
                "owner", data=np.array([0, 1, 2, 3, 99, 0], dtype=np.uint64)
            ),
        ),
        lambda h: (
            h.__delitem__("neighbour"),
            h.create_dataset(
                "neighbour", data=np.array([-2, -1, 0, 1, 2, 3], dtype=np.int64)
            ),
        ),
        # points must be (n_points, 3), not any shape whose len() is a count
        lambda h: (
            h.__delitem__("points"),
            h.create_dataset("points", data=np.zeros((8, 2))),
        ),
        lambda h: (
            h.__delitem__("points"),
            h.create_dataset("points", data=np.zeros(24)),
        ),
        # n_cells must not be truncated from a float/bool or disagree with CSR
        lambda h: h.attrs.__setitem__("n_cells", 2.9),
        lambda h: h.attrs.__setitem__("n_cells", True),
        lambda h: h.attrs.__setitem__("n_cells", 7),
        lambda h: (
            h.__delitem__("cell_offsets"),
            h.create_dataset(
                "cell_offsets", data=np.array([3, 1, 1, 1, 1], dtype=np.uint64)
            ),
        ),
        # boundary_patches is name:start:count:type and must agree with the CSR
        lambda h: h.attrs.__setitem__("boundary_patches", "inlet:0:99:1;wall:2:4:0"),
        lambda h: h.attrs.__setitem__("boundary_patches", "inlet:99:2:1;wall:2:4:0"),
        lambda h: h.attrs.__setitem__("boundary_patches", "inlet:0:2:99;wall:2:4:0"),
        lambda h: h.attrs.__setitem__(
            "boundary_patches", "inlet:0:2:1:extra;wall:2:4:0"
        ),
        lambda h: (
            h.__delitem__("patch_face_offsets"),
            h.create_dataset(
                "patch_face_offsets", data=np.array([0, 2, 4], dtype=np.uint64)
            ),
        ),
        lambda h: (
            h.__delitem__("patch_face_offsets"),
            h.create_dataset("patch_face_offsets", data=np.array([0.9, 2.9, 6.9])),
        ),
        lambda h: (
            h.__delitem__("patch_face_ids"),
            h.create_dataset("patch_face_ids", data=np.zeros(6, dtype=np.uint64)),
        ),
        # cell_ids must be a flat list of clean, unambiguous IDs
        lambda h: h.create_dataset(
            "cell_ids", data=np.array([[b"a"], [b"b"], [b"c"], [b"d"]])
        ),
        lambda h: h.create_dataset(
            "cell_ids", data=np.array([b"a/b", b"b", b"c", b"d"])
        ),
    ],
)
def test_catalog_rejects_inconsistent_topology(tmp_path, mutate):
    path = tmp_path / "mesh.h5"
    _rewrite(path, mutate)
    with pytest.raises(ValueError):
        read_mesh_catalog(path)


def test_catalog_indices_must_be_exact(tmp_path):
    path = tmp_path / "mesh.h5"
    write_mesh(path)
    mesh = read_mesh_catalog(path)
    for bad in (-1, True, 1.0, "0"):
        with pytest.raises(IndexError):
            mesh.patch(bad)
        with pytest.raises(IndexError):
            mesh.cell(bad)
    with pytest.raises(ValueError, match="mesh path"):
        read_mesh_catalog(123)
    with pytest.raises(ValueError):
        read_mesh_catalog("")


def test_catalog_rejects_malformed_path_at_the_boundary(tmp_path):
    class _PathLike:
        def __init__(self, value):
            self.value = value

        def __fspath__(self):
            return self.value

    class _HostileStr(str):
        def strip(self, *args):
            raise RuntimeError("hostile strip")

    for bad in (
        "   ",
        None,
        b"/tmp/mesh.h5",
        _PathLike(b"/tmp/mesh.h5"),
        _PathLike(123),
        _PathLike(""),
        "a\x00b",
        "a\nb",
        "a\u202eb",
        "a\ud800b",
        "a" * 5000,
        _HostileStr(str(tmp_path / "mesh.h5")),
    ):
        with pytest.raises(ValueError, match="mesh path"):
            read_mesh_catalog(bad)
    # Well-formed but missing/wrong-kind keeps the OSError contract.
    with pytest.raises(FileNotFoundError):
        read_mesh_catalog(tmp_path / "missing.h5")
    with pytest.raises(IsADirectoryError):
        read_mesh_catalog(tmp_path)


def test_catalog_rejects_names_downstream_cannot_use(tmp_path):
    # Whitespace/bidi/over-long names used to be accepted here, then the
    # selection stable id or the mesh browser rejected the whole catalog.
    path = tmp_path / "mesh.h5"
    for meta in (
        "my patch:0:2:1;wall:2:4:0",
        "in\u202elet:0:2:1;wall:2:4:0",
        "x" * 5000 + ":0:2:1;wall:2:4:0",
    ):
        _rewrite(
            path, lambda h, meta=meta: h.attrs.__setitem__("boundary_patches", meta)
        )
        with pytest.raises(ValueError, match="invalid boundary patch name"):
            read_mesh_catalog(path)
    for region in ("my fluid", "flu\u202eid", "r" * 5000):
        with h5py.File(path, "w") as h:
            g = h.create_group("regions").create_group(region)
            g.create_dataset("points", data=np.zeros((1, 3)))
            g.create_dataset("owner", data=np.zeros(0, dtype=np.uint64))
            g.create_dataset("neighbour", data=np.zeros(0, dtype=np.int64))
        with pytest.raises(ValueError, match="invalid region name"):
            read_mesh_catalog(path)
    for ids in (
        ["a b", "c", "d", "e"],
        ["a\u202eb", "c", "d", "e"],
        ["x" * 5000, "c", "d", "e"],
    ):
        _rewrite(
            path,
            lambda h, ids=ids: h.create_dataset(
                "cell_ids",
                data=np.asarray(ids, dtype=object),
                dtype=h5py.string_dtype(),
            ),
        )
        with pytest.raises(ValueError, match="invalid cell ID name"):
            read_mesh_catalog(path)


def test_catalog_rejects_unbounded_numbers_and_messages(tmp_path):
    path = tmp_path / "mesh.h5"
    for meta in (
        "inlet:" + "9" * 5000 + ":2:1;wall:2:4:0",
        "inlet:0:2:" + "9" * 5000 + ";wall:2:4:0",
        ";".join(f"p{i}:0:0:0" for i in range(100_001)),
    ):
        _rewrite(
            path, lambda h, meta=meta: h.attrs.__setitem__("boundary_patches", meta)
        )
        with pytest.raises(ValueError, match="boundary patch"):
            read_mesh_catalog(path)
    _rewrite(path, lambda h: h.attrs.__setitem__("n_cells", "9" * 5000))
    with pytest.raises(ValueError, match="invalid n_cells"):
        read_mesh_catalog(path)
    # The rejected value must not be echoed unbounded into the message.
    _rewrite(
        path,
        lambda h: h.attrs.__setitem__(
            "boundary_patches", "x" * 100_000 + "/y:0:2:1;wall:2:4:0"
        ),
    )
    with pytest.raises(ValueError) as excinfo:
        read_mesh_catalog(path)
    assert len(str(excinfo.value)) < 200


def test_catalog_rejects_patch_start_disagreeing_with_csr(tmp_path):
    # Both writers store the first face id as start; a different start is
    # metadata lying about the CSR segment it describes.
    path = tmp_path / "mesh.h5"
    _rewrite(
        path,
        lambda h: h.attrs.__setitem__("boundary_patches", "inlet:3:2:1;wall:2:4:0"),
    )
    with pytest.raises(ValueError, match="face count/range"):
        read_mesh_catalog(path)


def test_catalog_rejects_sparse_huge_topology_without_allocating(tmp_path):
    path = tmp_path / "sparse.h5"
    with h5py.File(path, "w") as h:
        h.attrs["n_cells"] = "4"
        h.create_dataset("points", data=np.zeros((8, 3)))
        h.create_dataset("owner", shape=(10**12,), dtype=np.uint64, chunks=(1024,))
        h.create_dataset("neighbour", shape=(10**12,), dtype=np.int64, chunks=(1024,))
        h.create_dataset("cell_offsets", data=np.arange(5, dtype=np.uint64))
    with pytest.raises(ValueError, match="too large"):
        read_mesh_catalog(path)


def test_catalog_rejects_huge_attr_cell_count_without_generating_ids(tmp_path):
    path = tmp_path / "empty.h5"
    with h5py.File(path, "w") as h:
        h.attrs["n_cells"] = "100000000000"
        h.create_dataset("points", data=np.zeros((0, 3)))
        h.create_dataset("owner", data=np.zeros(0, dtype=np.uint64))
        h.create_dataset("neighbour", data=np.zeros(0, dtype=np.int64))
    with pytest.raises(ValueError, match="too large"):
        read_mesh_catalog(path)


def test_catalog_hostile_index_and_pathlike_do_not_leak(tmp_path):
    import os

    from cfdx.mesh_model import MeshCatalog

    class _Hostile:
        def __repr__(self):
            raise RuntimeError("hostile repr")

    class _BadPath(os.PathLike):
        def __fspath__(self):
            raise RuntimeError("hostile fspath")

    catalog = MeshCatalog(1, 1, 1, ())
    with pytest.raises(IndexError):
        catalog.patch(_Hostile())
    with pytest.raises(IndexError):
        catalog.cell(_Hostile())
    with pytest.raises(ValueError, match="mesh path"):
        read_mesh_catalog(_BadPath())
    with pytest.raises(ValueError, match="mesh path"):
        read_mesh_catalog("a\u2028b.h5")
