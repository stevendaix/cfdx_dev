from __future__ import annotations

import importlib.util
from types import SimpleNamespace

import h5py
import numpy as np
import pytest
from cfdx.case_inspector import inspect_cfdx_file, read_hdf5_dataset_sample
from cfdx.case_io import save_case
from cfdx.gui_3d import PyVistaQtView
from cfdx.session import CFDXSession

from cfdx import dat_io
from cfdx.application import Application


def test_inspect_canonical_case_and_mesh_without_loading_arrays(tmp_path):
    path = tmp_path / "channel.cfdx.h5"
    with h5py.File(path, "w") as h5:
        h5.attrs["format"] = "CFDX"
        h5.attrs["schema_version"] = 1
        h5.attrs["n_cells"] = 4
        h5.create_dataset("points", shape=(50_000_000, 3), dtype="f8", chunks=(1024, 3))
        h5.create_dataset("owner", shape=(120_000_000,), dtype="u8", chunks=(4096,))
        h5.create_dataset("cell_offsets", data=np.arange(5, dtype=np.uint64))
        h5.create_dataset(
            "face_vertices", shape=(360_000_000,), dtype="u8", chunks=(4096,)
        )
        h5.create_dataset(
            "face_offsets", shape=(120_000_001,), dtype="u8", chunks=(4096,)
        )
        h5.create_dataset("patch_face_ids", shape=(10,), dtype="u8")
        h5.create_dataset("patch_face_offsets", data=[0, 10])
        h5.attrs["boundary_patches"] = "wall:0:10:0"
        h5.create_dataset(
            "case/config",
            data=(
                '{"name":"channel","physics":{"energy":true},'
                '"numerics":{"cfl":1.0},"boundaries":{"wall":{}}}'
            ),
        )
        h5.create_dataset("fields/scalar/p", shape=(4,), dtype="f8")
        h5.create_dataset("fields/vector/U", shape=(4, 3), dtype="f8")

    summary = Application().inspect_case_file(path)

    assert summary.is_cfdx
    assert summary.has_case_config
    assert summary.has_mesh
    assert not summary.preview_supported
    assert summary.n_points == 50_000_000
    assert summary.n_cells == 4
    assert summary.scalar_fields == ("p",)
    assert summary.vector_fields == ("U",)
    assert summary.case_name == "channel"
    assert summary.physics == ("energy",)
    assert summary.has_project_config
    assert summary.numerics == ("cfl",)
    assert summary.boundaries == ("wall",)
    assert any(
        item.path == "/points" and item.size_bytes == 1_200_000_000
        for item in summary.datasets
    )
    sample = read_hdf5_dataset_sample(path, "/points", max_values=30)
    assert len(sample.values) == 30
    assert sample.total_values == 150_000_000
    assert set(sample.values) == {"0.0"}


def test_dataset_sample_is_bounded_and_rejects_unsafe_or_expensive_reads(tmp_path):
    path = tmp_path / "samples.h5"
    with h5py.File(path, "w") as h5:
        h5.create_dataset("values", data=np.arange(1_000_000, dtype=np.float64))
        h5.create_dataset("strings", data=["one", "two"])
        h5.create_dataset(
            "oversized_chunk",
            shape=(1_000_000,),
            dtype=np.float64,
            chunks=(200_000,),
        )
        h5["soft_values"] = h5py.SoftLink("/values")
        h5["external_values"] = h5py.ExternalLink("external.h5", "/values")

    sample = read_hdf5_dataset_sample(path, "/values", max_values=12)
    assert len(sample.values) == 12
    assert sample.total_values == 1_000_000
    assert sample.values[0] == "0.0"
    assert sample.values[-1] == "11.0"

    with pytest.raises(ValueError, match="sampling dtype"):
        read_hdf5_dataset_sample(path, "/strings")
    with pytest.raises(ValueError, match="decompression sample budget"):
        read_hdf5_dataset_sample(path, "/oversized_chunk")
    with pytest.raises(ValueError, match="safe HDF5 path"):
        read_hdf5_dataset_sample(path, "/../outside")
    with pytest.raises(ValueError, match="between 1 and 256"):
        read_hdf5_dataset_sample(path, "/values", max_values=512)
    with pytest.raises(ValueError, match="internal HDF5 hard links"):
        read_hdf5_dataset_sample(path, "/soft_values")
    with pytest.raises(ValueError, match="internal HDF5 hard links"):
        read_hdf5_dataset_sample(path, "/external_values")


def test_inspect_case_written_by_canonical_case_io(tmp_path):
    path = tmp_path / "roundtrip.cfdx.h5"
    session = CFDXSession()

    save_case(session, path)
    summary = Application().inspect_case_file(path)

    assert summary.is_cfdx
    assert summary.has_project_config
    assert summary.case_name == session.case.name
    assert summary.physics == tuple(sorted(session.case.physics))
    assert summary.numerics == tuple(sorted(session.case.numerics))
    assert summary.boundaries == tuple(sorted(session.case.boundaries))
    assert not summary.has_mesh
    assert not summary.preview_supported


def test_inspect_converter_mesh_layout_without_case_config(tmp_path):
    path = tmp_path / "mesh.h5"
    with h5py.File(path, "w") as h5:
        h5.attrs["format"] = "CFDX-HDF5-mesh-v1"
        h5.attrs["n_points"] = 4
        h5.attrs["n_faces"] = 4
        h5.attrs["n_cells"] = 1
        h5.attrs["boundary_patches"] = "wall:0:4:0"
        h5.attrs["source_case_name"] = "converted-channel"
        h5.attrs["case_setup_json"] = (
            '{"name":"converted-channel","physics":{"energy":true},'
            '"numerics":{"scheme":"SIMPLE"},"boundaries":{"wall":{}}}'
        )
        h5.create_dataset("points", data=np.zeros((4, 3)))
        h5.create_dataset("owner", data=[0, 0, 0, 0])
        h5.create_dataset("neighbour", data=[-1, -1, -1, -1])
        h5.create_dataset("face_vertices", data=[0, 1, 1, 2, 2, 3, 3, 0])
        h5.create_dataset("face_offsets", data=[0, 2, 4, 6, 8])
        h5.create_dataset("patch_face_ids", data=[0, 1, 2, 3])
        h5.create_dataset("patch_face_offsets", data=[0, 4])

    summary = inspect_cfdx_file(path)

    assert summary.is_cfdx
    assert summary.has_mesh
    assert summary.has_case_config
    assert not summary.has_project_config
    assert summary.case_name == "converted-channel"
    assert summary.physics == ("energy",)
    assert summary.numerics == ("scheme",)
    assert summary.preview_supported
    assert summary.n_cells == 1

    application = Application()
    application.select("patch:stale", "mesh", "Stale patch")
    catalog = application.load_mesh(path)
    assert catalog.n_cells == 1
    assert application.selection.stable_id is None


def test_soft_linked_case_config_is_not_reported_as_project_config(tmp_path):
    path = tmp_path / "soft-linked-config.h5"
    with h5py.File(path, "w") as h5:
        h5.attrs["format"] = "CFDX"
        h5.attrs["case_setup_json"] = (
            '{"name":"imported","physics":{"energy":true},'
            '"numerics":{"scheme":"SIMPLE"},"boundaries":{}}'
        )
        h5.create_dataset(
            "metadata/decoy_config",
            data='{"name":"not-canonical","physics":{},"numerics":{},"boundaries":{}}',
        )
        h5.create_group("case")
        h5["case/config"] = h5py.SoftLink("/metadata/decoy_config")

    summary = inspect_cfdx_file(path)

    assert summary.has_case_config
    assert not summary.has_project_config
    assert summary.case_name == "imported"


def test_renderer_rejects_stale_inspection_summary_before_loading_arrays(
    tmp_path,
):
    path = tmp_path / "mesh-mutated-after-inspection.h5"
    with h5py.File(path, "w") as h5:
        h5.attrs["format"] = "CFDX-HDF5-mesh-v1"
        h5.attrs["n_cells"] = 1
        h5.create_dataset("points", shape=(4, 3), dtype="f8")
        h5.create_dataset("owner", shape=(4,), dtype="i8")

    summary = inspect_cfdx_file(path)
    assert summary.file_signature is not None

    with h5py.File(path, "a") as h5:
        h5.create_dataset("metadata/mutation", data=np.arange(4096, dtype=np.int64))

    with pytest.raises(ValueError, match="changed since metadata inspection"):
        PyVistaQtView.load_cfdx_mesh(None, str(path), summary=summary)
    with pytest.raises(ValueError, match="changed since metadata inspection"):
        PyVistaQtView.load_cfdx_dat(None, str(path), "unused.dat", summary=summary)


@pytest.mark.parametrize("missing_dataset", ["cell_faces", "cell_offsets"])
def test_dat_preview_reports_missing_cell_topology(
    tmp_path, monkeypatch, missing_dataset
):
    path = tmp_path / f"missing-{missing_dataset}.h5"
    with h5py.File(path, "w") as h5:
        h5.attrs["format"] = "CFDX-HDF5-mesh-v1"
        h5.attrs["n_cells"] = 1
        h5.attrs["boundary_patches"] = "wall:0:4:0"
        h5.create_dataset("points", data=np.zeros((4, 3)))
        h5.create_dataset("owner", data=np.zeros(4, dtype=np.int64))
        h5.create_dataset("neighbour", data=-np.ones(4, dtype=np.int64))
        h5.create_dataset("face_vertices", data=[0, 1, 1, 2, 2, 3, 3, 0])
        h5.create_dataset("face_offsets", data=[0, 2, 4, 6, 8])
        h5.create_dataset("patch_face_ids", data=[0, 1, 2, 3])
        h5.create_dataset("patch_face_offsets", data=[0, 4])
        h5.create_dataset("cell_faces", data=[0, 1, 2, 3])
        h5.create_dataset("cell_offsets", data=[0, 4])
        del h5[missing_dataset]

    summary = inspect_cfdx_file(path)
    assert summary.preview_supported

    monkeypatch.setattr(
        dat_io,
        "read_dat_restart",
        lambda _path: SimpleNamespace(cells=1, fields={}),
    )
    with pytest.raises(TypeError, match=f"requires an internal HDF5 {missing_dataset}"):
        PyVistaQtView.load_cfdx_dat(None, str(path), "unused.dat", summary=summary)


def test_dat_preview_rejects_oversized_cell_connectivity_before_reading(
    tmp_path, monkeypatch
):
    path = tmp_path / "oversized-cell-connectivity.h5"
    with h5py.File(path, "w") as h5:
        h5.attrs["format"] = "CFDX-HDF5-mesh-v1"
        h5.attrs["n_cells"] = 1
        h5.attrs["boundary_patches"] = "wall:0:4:0"
        h5.create_dataset("points", data=np.zeros((4, 3)))
        h5.create_dataset("owner", data=np.zeros(4, dtype=np.int64))
        h5.create_dataset("neighbour", data=-np.ones(4, dtype=np.int64))
        h5.create_dataset("face_vertices", data=[0, 1, 1, 2, 2, 3, 3, 0])
        h5.create_dataset("face_offsets", data=[0, 2, 4, 6, 8])
        h5.create_dataset("patch_face_ids", data=[0, 1, 2, 3])
        h5.create_dataset("patch_face_offsets", data=[0, 4])
        h5.create_dataset(
            "cell_faces",
            shape=(2_000_001,),
            dtype=np.int64,
            chunks=(4096,),
        )
        h5.create_dataset("cell_offsets", data=[0, 2_000_001])

    summary = inspect_cfdx_file(path)
    assert summary.preview_supported

    def unexpected_restart_read(_path):
        raise AssertionError(
            "DAT checkpoint must not be read after failed mesh preflight"
        )

    monkeypatch.setattr(dat_io, "read_dat_restart", unexpected_restart_read)
    with pytest.raises(ValueError, match="2M-entry eager-load budget"):
        PyVistaQtView.load_cfdx_dat(None, str(path), "unused.dat", summary=summary)


def test_inspect_does_not_preview_mesh_with_external_region_catalog(tmp_path):
    path = tmp_path / "external-regions.h5"
    with h5py.File(path, "w") as h5:
        h5.attrs["format"] = "CFDX-HDF5-mesh-v1"
        h5.attrs["n_cells"] = 1
        h5.create_dataset("points", shape=(4, 3), dtype="f8")
        h5.create_dataset("owner", data=[0, 0, 0, 0])
        h5.create_dataset("neighbour", data=[-1, -1, -1, -1])
        h5.create_dataset("face_vertices", data=[0, 1, 1, 2, 2, 3, 3, 0])
        h5.create_dataset("face_offsets", data=[0, 2, 4, 6, 8])
        h5.create_dataset("patch_face_ids", data=[0, 1, 2, 3])
        h5.create_dataset("patch_face_offsets", data=[0, 4])
        h5["regions"] = h5py.SoftLink("/missing")

    summary = inspect_cfdx_file(path)

    assert summary.has_mesh
    assert not summary.preview_supported
    assert "region catalog" in summary.preview_block_reason


def test_inspect_does_not_preview_when_region_group_contains_soft_links(tmp_path):
    path = tmp_path / "soft-region-entry.h5"
    with h5py.File(path, "w") as h5:
        h5.attrs["format"] = "CFDX-HDF5-mesh-v1"
        h5.attrs["n_cells"] = 1
        h5.create_dataset("points", shape=(4, 3), dtype="f8")
        h5.create_dataset("owner", data=[0, 0, 0, 0])
        h5.create_dataset("neighbour", data=[-1, -1, -1, -1])
        h5.create_dataset("face_vertices", data=[0, 1, 1, 2, 2, 3, 3, 0])
        h5.create_dataset("face_offsets", data=[0, 2, 4, 6, 8])
        h5.create_dataset("patch_face_ids", data=[0, 1, 2, 3])
        h5.create_dataset("patch_face_offsets", data=[0, 4])
        regions = h5.create_group("regions")
        regions["linked"] = h5py.SoftLink("/missing")

    summary = inspect_cfdx_file(path)

    assert summary.has_mesh
    assert summary.regions_truncated
    assert not summary.preview_supported
    assert "non-internal links" in summary.preview_block_reason


def test_inspect_refuses_small_mesh_with_huge_surface_connectivity(tmp_path):
    path = tmp_path / "oversized-connectivity.h5"
    with h5py.File(path, "w") as h5:
        h5.attrs["format"] = "CFDX-HDF5-mesh-v1"
        h5.attrs["n_cells"] = 1
        h5.create_dataset("points", data=np.zeros((4, 3)))
        h5.create_dataset("owner", data=np.zeros(4, dtype=np.int64))
        h5.create_dataset("neighbour", data=-np.ones(4, dtype=np.int64))
        h5.create_dataset(
            "face_vertices",
            shape=(2_000_001,),
            dtype=np.int64,
            chunks=(4096,),
        )
        h5.create_dataset("face_offsets", data=[0, 2, 4, 6, 8])
        h5.create_dataset("patch_face_ids", data=[0, 1, 2, 3])
        h5.create_dataset("patch_face_offsets", data=[0, 4])

    summary = inspect_cfdx_file(path)

    assert not summary.preview_supported
    assert "connectivity" in summary.preview_block_reason

    with pytest.raises(ValueError, match="preview deferred"):
        PyVistaQtView.load_cfdx_mesh(None, str(path), summary=summary)
    with pytest.raises(ValueError, match="preview deferred"):
        PyVistaQtView.load_cfdx_dat(None, str(path), "unused.dat", summary=summary)


def test_preview_rejects_non_integer_surface_connectivity(tmp_path):
    path = tmp_path / "invalid-connectivity-dtype.h5"
    with h5py.File(path, "w") as h5:
        h5.attrs["format"] = "CFDX-HDF5-mesh-v1"
        h5.attrs["n_cells"] = 1
        h5.create_dataset("points", data=np.zeros((4, 3)))
        h5.create_dataset("owner", data=np.zeros(4, dtype=np.float64))
        h5.create_dataset("neighbour", data=-np.ones(4, dtype=np.int64))
        h5.create_dataset("face_vertices", data=[0, 1, 1, 2, 2, 3, 3, 0])
        h5.create_dataset("face_offsets", data=[0, 2, 4, 6, 8])
        h5.create_dataset("patch_face_ids", data=[0, 1, 2, 3])
        h5.create_dataset("patch_face_offsets", data=[0, 4])

    summary = inspect_cfdx_file(path)

    assert not summary.preview_supported
    assert "integer dtypes" in summary.preview_block_reason


def test_preview_rejects_externally_stored_topology(tmp_path):
    path = tmp_path / "external-topology.h5"
    with h5py.File(path, "w") as h5:
        h5.attrs["format"] = "CFDX-HDF5-mesh-v1"
        h5.attrs["n_cells"] = 1
        h5.create_dataset(
            "points",
            shape=(4, 3),
            dtype=np.float64,
            external=[("external-points.raw", 0, h5py.h5f.UNLIMITED)],
        )
        h5.create_dataset("owner", data=np.zeros(4, dtype=np.int64))
        h5.create_dataset("neighbour", data=-np.ones(4, dtype=np.int64))
        h5.create_dataset("face_vertices", data=[0, 1, 1, 2, 2, 3, 3, 0])
        h5.create_dataset("face_offsets", data=[0, 2, 4, 6, 8])
        h5.create_dataset("patch_face_ids", data=[0, 1, 2, 3])
        h5.create_dataset("patch_face_offsets", data=[0, 4])

    summary = inspect_cfdx_file(path)

    assert not summary.preview_supported
    assert "externally stored" in summary.preview_block_reason


def test_inspect_bounds_dataset_tree(tmp_path):
    path = tmp_path / "many.h5"
    with h5py.File(path, "w") as h5:
        h5.attrs["format"] = "CFDX-HDF5-mesh-v1"
        for index in range(10):
            h5.create_dataset(f"fields/scalar/f{index}", data=[float(index)])

    summary = inspect_cfdx_file(path, max_datasets=3)

    assert len(summary.datasets) == 3
    assert summary.datasets_truncated


def test_inspect_bounds_soft_link_scans_in_region_and_field_groups(tmp_path):
    path = tmp_path / "many-soft-links.h5"
    with h5py.File(path, "w") as h5:
        h5.attrs["format"] = "CFDX-HDF5-mesh-v1"
        regions = h5.create_group("regions")
        scalar_fields = h5.create_group("fields/scalar")
        for index in range(1_205):
            link_name = f"link_{index:04d}"
            regions[link_name] = h5py.SoftLink("/missing")
            scalar_fields[link_name] = h5py.SoftLink("/missing")

    summary = inspect_cfdx_file(path)

    assert summary.regions == ()
    assert summary.regions_truncated
    assert summary.scalar_fields == ()
    assert summary.scalar_fields_truncated


def test_inspect_bounds_hdf5_group_only_trees(tmp_path):
    path = tmp_path / "many-groups.h5"
    with h5py.File(path, "w") as h5:
        h5.attrs["format"] = "CFDX-HDF5-mesh-v1"
        for index in range(1_005):
            h5.create_group(f"metadata/group_{index:04d}")

    summary = inspect_cfdx_file(path, max_datasets=1)

    assert summary.is_cfdx
    assert summary.datasets == ()
    assert summary.tree_truncated


def test_inspect_bounds_root_attribute_payloads_and_count(tmp_path):
    oversized_path = tmp_path / "oversized-attribute.h5"
    with h5py.File(oversized_path, "w") as h5:
        h5.attrs["format"] = "CFDX-HDF5-mesh-v1"
        h5.attrs["oversized"] = "x" * 8192

    oversized_summary = inspect_cfdx_file(oversized_path)
    assert dict(oversized_summary.attributes)["oversized"].startswith("<omitted:")

    path = tmp_path / "many-attributes.h5"
    with h5py.File(path, "w") as h5:
        h5.attrs["format"] = "CFDX-HDF5-mesh-v1"
        for index in range(105):
            h5.attrs[f"metadata_{index:03d}"] = index

    summary = inspect_cfdx_file(path)

    assert summary.is_cfdx
    assert summary.attributes_truncated
    assert len(summary.attributes) == 100


def test_inspect_falls_back_to_cell_offsets_for_invalid_count_attribute(tmp_path):
    path = tmp_path / "invalid-count.h5"
    with h5py.File(path, "w") as h5:
        h5.attrs["format"] = "CFDX-HDF5-mesh-v1"
        h5.attrs["n_cells"] = "not-a-count"
        h5.create_dataset("points", shape=(8, 3), dtype="f8")
        h5.create_dataset("owner", shape=(6,), dtype="u8")
        h5.create_dataset("cell_offsets", data=[0, 2, 4, 6, 8])

    summary = inspect_cfdx_file(path)

    assert summary.has_mesh
    assert summary.n_cells == 4


def test_inspect_marks_region_totals_as_partial_when_catalog_is_truncated(tmp_path):
    path = tmp_path / "many-regions.h5"
    with h5py.File(path, "w") as h5:
        h5.attrs["format"] = "CFDX-HDF5-mesh-v1"
        for index in range(301):
            group = h5.create_group(f"regions/region_{index:03d}")
            group.attrs["n_cells"] = 1
            group.create_dataset("points", shape=(4, 3), dtype="f8")
            group.create_dataset("owner", shape=(4,), dtype="u8")
            group.create_dataset("cell_offsets", data=[0, 4])

    summary = inspect_cfdx_file(path)

    assert summary.has_mesh
    assert len(summary.regions) == 300
    assert summary.regions_truncated
    assert not summary.mesh_counts_complete
    assert summary.n_cells == 300


def test_inspect_bounds_field_catalogs(tmp_path):
    path = tmp_path / "many-fields.h5"
    with h5py.File(path, "w") as h5:
        h5.attrs["format"] = "CFDX-HDF5-mesh-v1"
        for index in range(305):
            h5.create_dataset(f"fields/scalar/p{index:03d}", shape=(1,), dtype="f8")

    summary = inspect_cfdx_file(path)

    assert len(summary.scalar_fields) == 300
    assert summary.scalar_fields_truncated
    with pytest.raises(ValueError, match="between 1 and 5000"):
        inspect_cfdx_file(path, max_datasets=10_000)


def test_inspect_rejects_non_hdf5_file(tmp_path):
    path = tmp_path / "not-a-case.cfdx.h5"
    path.write_text("not hdf5")

    with pytest.raises(OSError):
        inspect_cfdx_file(path)


def test_streaming_statistics_match_reference_with_non_finite_values(tmp_path):
    from cfdx.case_inspector import read_hdf5_dataset_statistics

    path = tmp_path / "field-statistics.h5"
    values = np.array(
        [[1.0, 2.0, np.nan], [4.0, np.inf, -2.0], [3.0, -np.inf, 5.0]],
        dtype=np.float64,
    )
    with h5py.File(path, "w") as h5:
        h5.create_dataset(
            "fields/scalar/temperature",
            data=values,
            chunks=(1, 3),
            compression="gzip",
        )

    result = read_hdf5_dataset_statistics(
        path, "/fields/scalar/temperature", block_bytes=24
    )
    finite = values[np.isfinite(values)]

    assert result.shape == (3, 3)
    assert result.value_count == values.size
    assert result.finite_count == finite.size
    assert result.non_finite_count == 3
    assert result.minimum == pytest.approx(np.min(finite))
    assert result.maximum == pytest.approx(np.max(finite))
    assert result.mean == pytest.approx(np.mean(finite))
    assert result.rms == pytest.approx(np.sqrt(np.mean(finite**2)))
    assert result.scanned_bytes == values.nbytes


def test_streaming_statistics_enforce_read_and_chunk_budgets(tmp_path):
    from cfdx.case_inspector import read_hdf5_dataset_statistics

    path = tmp_path / "statistics-budget.h5"
    with h5py.File(path, "w") as h5:
        h5.create_dataset("large", shape=(1024,), dtype="f8")
        h5.create_dataset("large_chunk", shape=(1024,), dtype="f8", chunks=(256,))

    with pytest.raises(ValueError, match="statistics budget"):
        read_hdf5_dataset_statistics(path, "/large", max_scan_bytes=128, block_bytes=64)

    with pytest.raises(ValueError, match="chunk size"):
        read_hdf5_dataset_statistics(
            path, "/large_chunk", max_scan_bytes=16_384, block_bytes=128
        )


def test_streaming_statistics_handle_empty_and_all_non_finite_datasets(tmp_path):
    from cfdx.case_inspector import read_hdf5_dataset_statistics

    path = tmp_path / "empty-statistics.h5"
    with h5py.File(path, "w") as h5:
        h5.create_dataset("empty", shape=(0, 3), dtype="f8")
        h5.create_dataset("invalid", data=[np.nan, np.inf, -np.inf])

    empty = read_hdf5_dataset_statistics(path, "/empty")
    assert empty.value_count == 0
    assert empty.finite_count == 0
    assert empty.minimum is None
    assert empty.mean is None

    invalid = read_hdf5_dataset_statistics(path, "/invalid")
    assert invalid.finite_count == 0
    assert invalid.non_finite_count == 3
    assert invalid.minimum is None
    assert invalid.rms is None


def test_inspector_reports_logical_and_allocated_hdf5_storage(tmp_path):
    path = tmp_path / "storage-audit.h5"
    with h5py.File(path, "w") as h5:
        h5.attrs["format"] = "CFDX-HDF5-mesh-v1"
        h5.create_dataset("fields/scalar/contiguous", data=np.arange(128, dtype="f8"))
        h5.create_dataset(
            "fields/scalar/compressed",
            data=np.zeros(4096, dtype="f8"),
            chunks=(256,),
            compression="gzip",
            compression_opts=6,
        )
        h5.create_dataset(
            "fields/scalar/unallocated",
            shape=(10_000,),
            dtype="f8",
            chunks=(256,),
        )

    summary = inspect_cfdx_file(path)
    datasets = {item.path: item for item in summary.datasets}

    contiguous = datasets["/fields/scalar/contiguous"]
    assert contiguous.size_bytes == 128 * 8
    assert contiguous.storage_bytes == contiguous.size_bytes
    assert contiguous.storage_ratio == pytest.approx(1.0)

    compressed = datasets["/fields/scalar/compressed"]
    assert compressed.size_bytes == 4096 * 8
    assert compressed.storage_bytes is not None
    assert 0 <= compressed.storage_ratio < 1.0

    unallocated = datasets["/fields/scalar/unallocated"]
    assert unallocated.size_bytes == 10_000 * 8
    assert unallocated.storage_bytes == 0
    assert unallocated.storage_ratio == pytest.approx(0.0)


@pytest.mark.skipif(
    importlib.util.find_spec("PySide6") is None, reason="PySide6 optional"
)
def test_case_file_panel_runs_surface_quality_action(tmp_path):
    from cfdx.case_file_panel import CaseFilePanel
    from PySide6.QtWidgets import QApplication

    path = tmp_path / "surface-quality.cfdx.h5"
    with h5py.File(path, "w") as h5:
        h5.attrs["format"] = "CFDX-HDF5-mesh-v1"
        h5.attrs["n_cells"] = 1
        h5.create_dataset(
            "points",
            data=[[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [0.0, 1.0, 0.0]],
        )
        h5.create_dataset("owner", data=[0])
        h5.create_dataset("neighbour", data=[-1])
        h5.create_dataset("face_vertices", data=[0, 1, 2, 3])
        h5.create_dataset("face_offsets", data=[0, 4])
        h5.create_dataset("patch_face_ids", data=[0])
        h5.create_dataset("patch_face_offsets", data=[0, 1])

    app = QApplication.instance() or QApplication(["cfdx-case-file-quality-test"])
    panel = CaseFilePanel()
    summary = inspect_cfdx_file(path)
    assert summary.preview_supported
    panel.set_summary(summary)
    assert panel.mesh_quality_button.isEnabled()
    panel.mesh_quality_button.click()
    report = panel.preview.toPlainText()
    assert "faces: 1 · valid: 1 · degenerate: 0" in report
    assert "area min/max: 1.0 / 1.0" in report
    assert "Volume-cell skewness" in report
    panel.close()
    app.processEvents()


def test_inspect_scalar_topology_datasets_do_not_crash(tmp_path):
    # A scalar cell_offsets / region points dataset used to raise IndexError
    # from shape[0] instead of reporting incomplete mesh counts.
    path = tmp_path / "scalar-offsets.h5"
    with h5py.File(path, "w") as h5:
        h5.attrs["format"] = "CFDX"
        h5.create_dataset("points", data=np.zeros((4, 3)))
        h5.create_dataset("owner", data=[0, 0, 0, 0])
        h5.create_dataset("cell_offsets", data=np.array(5))
    summary = inspect_cfdx_file(path)
    assert summary.has_mesh
    assert summary.n_cells is None

    region_path = tmp_path / "scalar-region-points.h5"
    with h5py.File(region_path, "w") as h5:
        group = h5.create_group("regions/r1")
        group.attrs["n_cells"] = 1
        group.create_dataset("points", data=np.array(1.0))
        group.create_dataset("owner", data=[0])
    region_summary = inspect_cfdx_file(region_path)
    assert not region_summary.has_mesh
    assert region_summary.n_points is None


def test_inspect_rejects_bool_and_malformed_count_attributes(tmp_path):
    path = tmp_path / "bool-count.h5"
    with h5py.File(path, "w") as h5:
        h5.attrs["format"] = "CFDX"
        h5.attrs["n_cells"] = np.bool_(True)
        h5.create_dataset("points", data=np.zeros((4, 3)))
        h5.create_dataset("owner", data=[0, 0, 0, 0])
    assert inspect_cfdx_file(path).n_cells is None

    from cfdx.case_inspector import _nonnegative_count

    assert _nonnegative_count("4") == 4
    assert _nonnegative_count(np.int64(4)) == 4
    assert _nonnegative_count("4_0") is None
    assert _nonnegative_count(" +4 ") is None
    assert _nonnegative_count(np.bool_(True)) is None
    assert _nonnegative_count(1e308) is None


def test_inspect_malformed_embedded_config_is_ignored_not_raised(tmp_path):
    invalid_utf8 = tmp_path / "invalid-utf8-config.h5"
    with h5py.File(invalid_utf8, "w") as h5:
        h5.create_dataset(
            "case/config", data=np.array(b'\xff\xfe{"name":"x"}', dtype="S20")
        )
    assert not inspect_cfdx_file(invalid_utf8).has_case_config

    deep = tmp_path / "deep-config.h5"
    with h5py.File(deep, "w") as h5:
        h5.attrs["case_setup_json"] = '{"a":' * 20_000 + "1" + "}" * 20_000
    assert not inspect_cfdx_file(deep).has_case_config

    bad_name = tmp_path / "bad-name-config.h5"
    with h5py.File(bad_name, "w") as h5:
        h5.attrs["source_case_name"] = "fallback"
        h5.attrs["case_setup_json"] = (
            '{"name":["x"],"physics":{},"numerics":{},"boundaries":{}}'
        )
    assert inspect_cfdx_file(bad_name).case_name == "fallback"


def test_inspect_bounds_variable_length_array_attribute_text(tmp_path):
    # Storage size counts only string pointers (3,200 bytes here), so the
    # rendered attribute used to reach 2 MB despite the 4 KiB display bound.
    path = tmp_path / "vlen-array-attribute.h5"
    with h5py.File(path, "w") as h5:
        h5.attrs["format"] = np.array(["x" * 10_000] * 200, dtype=object)
    summary = inspect_cfdx_file(path)
    assert dict(summary.attributes)["format"].startswith("<omitted:")


def test_inspector_rejects_non_integer_budgets_and_dataset_paths(tmp_path):
    from cfdx.case_inspector import read_hdf5_dataset_statistics

    path = tmp_path / "values.h5"
    with h5py.File(path, "w") as h5:
        h5.create_dataset("values", data=[1.0, 2.0])

    for bad in (True, 3.5, "3", None):
        with pytest.raises(TypeError, match="max_datasets must be an integer"):
            inspect_cfdx_file(path, max_datasets=bad)
        with pytest.raises(TypeError, match="max_values must be an integer"):
            read_hdf5_dataset_sample(path, "/values", max_values=bad)
    with pytest.raises(TypeError, match="dataset_path must be a string"):
        read_hdf5_dataset_sample(path, None)
    with pytest.raises(TypeError, match="max_scan_bytes must be an integer"):
        read_hdf5_dataset_statistics(path, "/values", max_scan_bytes=100.5)
    with pytest.raises(TypeError, match="block_bytes must be an integer"):
        read_hdf5_dataset_statistics(path, "/values", block_bytes=True)
    # Numpy integers remain valid budgets.
    assert inspect_cfdx_file(path, max_datasets=np.int64(3)).datasets


def test_inspect_does_not_materialize_compressed_oversized_config(tmp_path):
    # A size-1 fixed-string config array can be chunked and gzip-compressed:
    # its allocated storage passed the 1 MiB check while inspection still
    # materialized the full 20 MB logical string before rejecting it.
    import tracemalloc

    path = tmp_path / "compressed-config.h5"
    payload = (
        b'{"name":"x","physics":{},"numerics":{},"boundaries":{}}' + b" " * 20_000_000
    )
    with h5py.File(path, "w") as h5:
        h5.create_dataset(
            "case/config",
            data=np.array([payload], dtype=f"S{len(payload)}"),
            chunks=(1,),
            compression="gzip",
            compression_opts=9,
        )
    assert path.stat().st_size < 1_048_576

    tracemalloc.start()
    try:
        summary = inspect_cfdx_file(path)
        _current, peak = tracemalloc.get_traced_memory()
    finally:
        tracemalloc.stop()
    assert not summary.has_case_config
    assert peak < 4_000_000


def test_inspect_bounds_shape_derived_counts_and_sizes(tmp_path):
    # Sparse chunked shapes can declare counts and logical sizes above the
    # int64 contract every summary consumer validates; the inspector used
    # to emit them verbatim, so its own panel rejected the whole summary.
    path = tmp_path / "huge-sparse.h5"
    with h5py.File(path, "w") as h5:
        h5.attrs["format"] = "CFDX"
        h5.create_dataset("points", shape=(2**62, 3), dtype="f8", chunks=(1024, 3))
        h5.create_dataset("owner", shape=(2**62,), dtype="u8", chunks=(4096,))
        h5.create_dataset("cell_offsets", shape=(2**62,), dtype="u8", chunks=(4096,))

    summary = inspect_cfdx_file(path)

    # Single-axis counts stay within the int64 contract (HDF5 dimensions
    # cap at 2**63 - 1); the logical byte sizes do not.
    assert summary.n_points == 2**62
    assert summary.n_faces == 2**62
    assert summary.n_cells == 2**62 - 1
    assert summary.has_mesh
    assert not summary.preview_supported
    assert all(item.size_bytes is None for item in summary.datasets)

    region_path = tmp_path / "region-sum-overflow.h5"
    with h5py.File(region_path, "w") as h5:
        for name in ("a", "b"):
            group = h5.create_group(f"regions/{name}")
            group.attrs["n_cells"] = 2**63 - 1
            group.create_dataset("points", shape=(4, 3), dtype="f8")
            group.create_dataset("owner", shape=(4,), dtype="u8")
    region_summary = inspect_cfdx_file(region_path)
    assert region_summary.n_cells is None
    assert not region_summary.has_mesh


def test_inspect_mesh_counts_require_plausible_topology_datasets(tmp_path):
    # Counts used to come from any non-scalar points/owner dataset: a 1-D
    # string array reported has_mesh with n_points=len, a 2-D owner
    # reported n_faces from its first axis, and string cell_offsets
    # invented a cell count.
    path = tmp_path / "implausible-topology.h5"
    with h5py.File(path, "w") as h5:
        h5.attrs["format"] = "CFDX"
        h5.create_dataset("points", data=np.array([b"a", b"b", b"c", b"d"]))
        h5.create_dataset("owner", data=np.zeros((4, 3)))
        h5.create_dataset("cell_offsets", data=np.array(["a", "b", "c"], dtype=object))

    summary = inspect_cfdx_file(path)

    assert not summary.has_mesh
    assert summary.n_points is None
    assert summary.n_faces is None
    assert summary.n_cells is None

    # An invalid first candidate must not mask a valid alternative layout.
    fallback_path = tmp_path / "fallback-layout.h5"
    with h5py.File(fallback_path, "w") as h5:
        h5.attrs["format"] = "CFDX"
        h5.create_dataset("points", data=np.array(1.0))
        h5.create_dataset("mesh/points", data=np.zeros((4, 3)))
        h5.create_dataset("owner", data=np.zeros((4, 3)))
        h5.create_dataset("mesh/owner", data=[0, 0, 0, 0])
        h5.attrs["n_cells"] = 1

    fallback = inspect_cfdx_file(fallback_path)
    assert fallback.has_mesh
    assert fallback.n_points == 4
    assert fallback.n_faces == 4


def test_inspector_bounds_summary_text_and_rejects_hostile_parameters(tmp_path):
    # The summary consumer (case file panel) caps every text at 65,536
    # characters and every name tuple at 10,000 entries; the inspector
    # used to emit config-derived names/keys beyond both caps, so its
    # own panel rejected the whole summary. Hostile parameter subclasses
    # also leaked raw errors or bypassed the dataset-path validation.
    import json

    from cfdx.case_inspector import read_hdf5_dataset_statistics

    path = tmp_path / "oversized-config-names.h5"
    with h5py.File(path, "w") as h5:
        h5.attrs["source_case_name"] = "fallback"
        h5.attrs["case_setup_json"] = json.dumps(
            {
                "name": "n" * 70_000,
                "physics": {f"k{i}": 0 for i in range(20_000)},
                "numerics": {"cfl": 1.0},
                "boundaries": {"b" * 70_000: {}},
            }
        )
        h5.create_dataset("values", data=[1.0, 2.0])

    summary = inspect_cfdx_file(path)
    assert summary.has_case_config
    assert summary.case_name == "fallback"
    assert summary.physics == ()
    assert summary.numerics == ("cfl",)
    assert summary.boundaries == ()

    class HostileInt(int):
        def __int__(self):
            raise RuntimeError("boom")

    class HostileRepr:
        def __repr__(self):
            raise RuntimeError("boom")

    class LyingStr(str):
        def startswith(self, *args):
            return True

        def strip(self, *args):
            return "values"

        def split(self, *args):
            return ["values"]

    class HostilePath:
        def __fspath__(self):
            raise RuntimeError("boom")

    # A lying int subclass is judged on its stored value.
    assert inspect_cfdx_file(path, max_datasets=HostileInt(3)).datasets
    with pytest.raises(TypeError, match="max_datasets must be an integer"):
        inspect_cfdx_file(path, max_datasets=HostileRepr())
    with pytest.raises(ValueError, match="absolute HDF5 dataset path"):
        read_hdf5_dataset_sample(path, LyingStr("not-a-path"))
    for bad_path in ("/values/", "//values", "/" + "x" * 70_000):
        with pytest.raises(ValueError, match="dataset_path"):
            read_hdf5_dataset_sample(path, bad_path)
        with pytest.raises(ValueError, match="dataset_path"):
            read_hdf5_dataset_statistics(path, bad_path)
    with pytest.raises(TypeError, match="path must be"):
        inspect_cfdx_file(HostilePath())
    with pytest.raises(TypeError, match="path must be"):
        inspect_cfdx_file(b"bytes-path")
    with pytest.raises(ValueError, match="path must not be empty"):
        inspect_cfdx_file("")
