"""Geometric/IO regression for the published OpenFOAM 2D BFS topology.

These tests verify mesh integrity and source BC mapping, not physical validity.
"""

from __future__ import annotations

import json
import subprocess
import sys
from pathlib import Path

import h5py
import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from cfdx.io.adapters.openfoam import OpenFOAMAdapter
from cfdx.io.schema import BCType

from scripts import generate_th03_openfoam_blockmesh as b
from scripts.require_th03_native_geometry import require_native_geometry


def _fake_ascii_polymesh(root: Path, mesh: dict) -> None:
    """Write a fixture with actual OpenFOAM ASCII list syntax and face ordering."""
    poly = root / "constant" / "polyMesh"
    poly.mkdir(parents=True)
    n_faces = mesh["n_faces"]
    internal = np.flatnonzero(mesh["neighbour"] >= 0).tolist()
    by_patch = [
        (patch["name"], patch["type"], patch["face_ids"])
        for patch in mesh["boundary_patch_assignment"]
    ]
    ordered = internal + [fid for _, _, faces in by_patch for fid in faces]
    assert len(ordered) == n_faces
    assert len(set(ordered)) == n_faces
    header = "FoamFile\n{ version 2.0; format ascii; class vectorField; }\n"

    def write_list(name: str, values: list[str]) -> None:
        (poly / name).write_text(
            header + f"{len(values)}\n(\n" + "\n".join(values) + "\n)\n"
        )

    write_list(
        "points",
        ["(" + " ".join(f"{x:.16g}" for x in pt) + ")" for pt in mesh["points"]],
    )

    def face(fid: int) -> str:
        first, last = mesh["face_offsets"][fid : fid + 2]
        ids = mesh["face_vertices"][first:last]
        return str(len(ids)) + "(" + " ".join(map(str, ids)) + ")"

    write_list("faces", [face(fid) for fid in ordered])
    write_list("owner", [str(mesh["owner"][fid]) for fid in ordered])
    write_list("neighbour", [str(mesh["neighbour"][fid]) for fid in internal])
    patches = []
    start = len(internal)
    for name, oftype, fids in by_patch:
        if name in ("inlet", "outlet"):
            oftype = "patch"
        patches.append(
            f"{name} {{ type {oftype}; nFaces {len(fids)}; startFace {start}; }}"
        )
        start += len(fids)
    (poly / "boundary").write_text(
        "FoamFile\n{ format ascii; }\n"
        + f"{len(patches)}\n(\n"
        + "\n".join(patches)
        + "\n)\n"
    )


def test_six_block_geometry_has_matching_interfaces():
    mesh = b.make_structured_mesh("coarse")
    assert mesh["n_cells"] == sum(
        block["nx"] * block["ny"] for block in b.block_specs("coarse")
    )
    assert mesh["n_cells"] == 1280
    assert mesh["n_faces"] > mesh["n_cells"]
    assert mesh["minimum_cell_area_m2"] > 0
    np.testing.assert_allclose(
        np.min(mesh["points"], axis=0), [-130 * b.H, 0, 0], atol=1.0e-13
    )
    np.testing.assert_allclose(
        np.max(mesh["points"], axis=0), [50 * b.H, 9 * b.H, b.H], atol=1.0e-13
    )
    assert int(np.count_nonzero(mesh["neighbour"] < 0)) == sum(
        len(p["face_ids"]) for p in mesh["boundary_patch_assignment"]
    )
    seen = set()
    for patch in mesh["boundary_patch_assignment"]:
        for fid in patch["face_ids"]:
            assert mesh["neighbour"][fid] == -1
            assert fid not in seen
            seen.add(fid)
    assert any(
        p["name"] == "lowerWallStartup" and len(p["face_ids"]) > 0
        for p in mesh["boundary_patch_assignment"]
    )
    x_h = np.unique(np.round(mesh["points"][:, 0] / b.H, 8))
    y_h = np.unique(np.round(mesh["points"][:, 1] / b.H, 8))
    assert all(np.any(np.isclose(x_h, v)) for v in (-130, -110, 0, 8, 50))
    assert all(np.any(np.isclose(y_h, v)) for v in (0, 1, 3.125, 9))


def test_full_six_block_mesh_counts_and_stretch():
    mesh = b.make_structured_mesh("full")
    assert mesh["n_cells"] == 20540
    assert len(mesh["boundary_patch_assignment"]) == 8
    assert all(len(p["face_ids"]) > 0 for p in mesh["boundary_patch_assignment"])
    assert mesh["minimum_cell_area_m2"] > 0


@pytest.mark.parametrize("openfoam_cap_order", [False, True])
def test_real_ascii_poly_mesh_roundtrip_and_patch_semantics(
    tmp_path: Path, openfoam_cap_order: bool
):
    original = b.make_structured_mesh("smoke")
    if openfoam_cap_order:
        patches = {p["name"]: p for p in original["boundary_patch_assignment"]}
        patches["front"]["face_ids"], patches["back"]["face_ids"] = (
            patches["back"]["face_ids"],
            patches["front"]["face_ids"],
        )
    _fake_ascii_polymesh(tmp_path, original)
    read = b.load_openfoam_polymesh(tmp_path)
    assert read["n_cells"] == original["n_cells"]
    assert read["n_faces"] == original["n_faces"]
    np.testing.assert_allclose(
        read["points"], original["points"], rtol=1.0e-14, atol=1.0e-14
    )
    assert {p["name"]: p["type"] for p in read["boundary_patch_assignment"]} == {
        p["name"]: (p["name"] if p["name"] in ("inlet", "outlet") else p["type"])
        for p in original["boundary_patch_assignment"]
    }
    output = tmp_path / "imported.h5"
    summary = b.write_case(
        output, read, mesh_source=f"OpenFOAM polyMesh, {tmp_path}", max_iterations=2
    )
    assert summary["cells"] == original["n_cells"]
    with h5py.File(output) as h5:
        setup = json.loads(h5.attrs["case_setup_json"])
        assert setup["turbulence_model"] == "k_omega_sst"
        # Verify *physical* outlet semantics, not just OpenFOAM patch names.
        # OUTLET_PRESSURE requires PRESSURE_OUTLET in the production adapter.
        outlet = next(
            p for p in setup["boundary_conditions"] if p["patch_name"] == "outlet"
        )
        assert outlet["type"] == BCType.PRESSURE_OUTLET.value
        assert outlet["value_type"] == "outlet_pressure"
        assert outlet["pressure"] == 0.0
        assert setup["materials"][0]["dynamic_viscosity"] == pytest.approx(b.RHO * b.NU)
        assert {p["patch_name"] for p in setup["boundary_conditions"]} == set(
            b.PATCH_TYPES
        )
        assert "lowerWallStartup:" in h5.attrs["boundary_patches"]
        assert "lowerWall:" in h5.attrs["boundary_patches"]
        assert len(h5["owner"]) == original["n_faces"]
        assert int(np.count_nonzero(h5["neighbour"][:] < 0)) == sum(
            summary["patch_faces"].values()
        )

    report = require_native_geometry(output)
    assert (
        report["geometry_provenance"]
        == "NATIVE_OPENFOAM_POLYMESH_REIMPORTED_AND_HASH_MATCHED"
    )
    with h5py.File(output, "r+") as h5:
        ids = h5["patch_face_ids"]
        ids[0] = ids[-1]
    with pytest.raises(ValueError, match="patch assignments do not match"):
        require_native_geometry(output)


def test_openfoam_import_does_not_accept_mixed_empty_caps(tmp_path: Path):
    mesh = b.make_structured_mesh("smoke")
    patches = {p["name"]: p["face_ids"] for p in mesh["boundary_patch_assignment"]}
    patches["front"][0], patches["back"][0] = patches["back"][0], patches["front"][0]
    _fake_ascii_polymesh(tmp_path, mesh)
    imported = b.load_openfoam_polymesh(tmp_path)
    assert b.count_invalid_extrusion_patch_faces(imported) == 2
    with pytest.raises(ValueError, match="EMPTY/wall patch geometry"):
        b.write_case(tmp_path / "rejected.h5", imported, mesh_source="mixed caps")
    assert not (tmp_path / "rejected.h5").exists()


def test_generic_openfoam_patch_is_not_mapped_to_a_wall():
    adapter = OpenFOAMAdapter()
    assert adapter._map_patch_type("patch") == BCType.UNKNOWN
    assert adapter._map_patch_type("symmetryPlane") == BCType.SYMMETRY
    assert adapter._map_patch_type("pressureOutlet") == BCType.PRESSURE_OUTLET


def test_import_rejects_invalid_patch_and_binary(tmp_path: Path):
    mesh = b.make_structured_mesh("smoke")
    _fake_ascii_polymesh(tmp_path, mesh)
    boundary = tmp_path / "constant/polyMesh/boundary"
    boundary.write_text(
        boundary.read_text().replace("lowerWallStartup", "incorrectPatch")
    )
    with pytest.raises(ValueError, match="unexpected OpenFOAM patch"):
        b.load_openfoam_polymesh(tmp_path)
    boundary.write_text(
        boundary.read_text().replace("incorrectPatch", "lowerWallStartup")
    )
    points = tmp_path / "constant/polyMesh/points"
    points.write_text(points.read_text().replace("format ascii;", "format binary;"))
    with pytest.raises(ValueError, match="mesh parse failed"):
        b.load_openfoam_polymesh(tmp_path)


def test_independent_mesh_quality_check_passes_real_geometry():
    from scripts import audit_th03_openfoam_mesh as inspect

    result = inspect.audit(b.make_structured_mesh("coarse"))
    assert result["status"] == "PASS_GEOMETRY_ONLY"
    assert result["qualification"] == "NOT_QUALIFIED"
    assert result["flipped_internal_faces"] == 0
    assert result["flipped_boundary_faces"] == 0
    assert result["max_nonorthogonality_deg"] < 90


def test_quality_check_fails_closed_on_inverted_internal_face():
    from scripts import audit_th03_openfoam_mesh as inspect

    mesh = b.make_structured_mesh("smoke")
    f = int(np.flatnonzero(mesh["neighbour"] >= 0)[10])
    a = int(mesh["face_offsets"][f])
    z = int(mesh["face_offsets"][f + 1])
    mesh["face_vertices"][a:z] = mesh["face_vertices"][a:z][::-1]
    result = inspect.audit(mesh)
    assert result["status"] == "FAIL_GEOMETRY"
    assert result["flipped_internal_faces"] >= 1


def test_empty_patches_are_only_extrusion_caps():
    from scripts import audit_th03_openfoam_mesh as inspect

    for resolution in ("smoke", "coarse"):
        result = inspect.audit(b.make_structured_mesh(resolution))
        assert result["status"] == "PASS_GEOMETRY_ONLY"
        assert result["invalid_extrusion_patch_faces"] == 0


def test_mesh_audit_rejects_swapped_empty_and_wall_labels():
    from scripts import audit_th03_openfoam_mesh as inspect

    mesh = b.make_structured_mesh("smoke")
    patches = {p["name"]: p["face_ids"] for p in mesh["boundary_patch_assignment"]}
    # Keep patch coverage perfect: an index/duplicate-only audit would PASS.
    patches["front"][0], patches["lowerWall"][0] = (
        patches["lowerWall"][0],
        patches["front"][0],
    )
    result = inspect.audit(mesh)
    assert result["status"] == "FAIL_GEOMETRY"
    assert result["invalid_extrusion_patch_faces"] == 2
    with pytest.raises(ValueError, match="EMPTY/wall patch geometry"):
        b.write_case(
            Path("never_created.h5"), mesh, mesh_source="intentionally invalid fixture"
        )
    assert any("incompatible extrusion patch" in issue for issue in result["issues"])


def test_krylov_config_is_exported_and_rejects_invalid_entries(tmp_path):
    with pytest.raises(ValueError, match="invalid pressure Krylov controls"):
        b.make_case_setup(5, 0.25, 0.1, pressure_restart=0)
    with pytest.raises(ValueError, match="invalid pressure Krylov controls"):
        b.make_case_setup(5, 0.25, 0.1, pressure_scaling="bad")
    mesh = b.make_structured_mesh("smoke")
    dest = tmp_path / "case.h5"
    b.write_case(
        dest,
        mesh,
        mesh_source="test",
        pressure_restart=192,
        pressure_scaling="symmetric_diagonal",
    )
    with h5py.File(dest) as h:
        settings = json.loads(h.attrs["case_setup_json"])["numerics"]["raw_settings"]
    assert settings["pressure_gmres_restart"] == "192"
    assert settings["pressure_linear_scaling"] == "symmetric_diagonal"


@pytest.mark.parametrize(
    ("scaling", "krylov"),
    [
        ("row_column", "fgmres"),
        ("symmetric_diagonal", "cg"),
        ("symmetric_diagonal", "auto"),
    ],
)
def test_pressure_refinement_rejects_unsupported_case_before_writing(
    tmp_path, scaling, krylov
):
    dest = tmp_path / "incompatible.h5"
    with pytest.raises(ValueError, match="pressure refinement requires GMRES/FGMRES"):
        b.write_case(
            dest,
            b.make_structured_mesh("smoke"),
            mesh_source="test",
            pressure_krylov=krylov,
            pressure_scaling=scaling,
            pressure_refinement_steps=3,
        )
    assert not dest.exists()


@pytest.mark.parametrize("scaling", ["none", "symmetric_diagonal"])
def test_pressure_refinement_is_explicit_and_preserves_original_tolerance(
    tmp_path, scaling
):
    dest = tmp_path / "refined.h5"
    summary = b.write_case(
        dest,
        b.make_structured_mesh("smoke"),
        mesh_source="test",
        pressure_krylov="fgmres",
        pressure_scaling=scaling,
        pressure_refinement_steps=3,
    )
    with h5py.File(dest) as h:
        settings = json.loads(h.attrs["case_setup_json"])["numerics"]["raw_settings"]
    assert settings["pressure_iterative_refinement_steps"] == "3"
    assert settings["pressure_linear_scaling"] == scaling
    assert settings["pressure_linear_tolerance"] == "1e-11"
    assert summary["pressure_refinement_steps"] == 3


def test_th03_certificate_ready_requires_exact_second_order_selection():
    for scheme in ("upwind", "tvd_minmod"):
        with pytest.raises(ValueError, match="requires explicit second_order_upwind"):
            b.make_case_setup(
                5, 0.25, 0.1, certificate_ready=True, convection_scheme=scheme
            )


def test_th03_certificate_ready_is_opt_in_and_does_not_change_physics(tmp_path):
    import hashlib

    from scripts.qualify_bfs_schur_evidence import validate_bfs_evidence

    mesh = b.make_structured_mesh("smoke")
    paths = [tmp_path / "baseline.cfdx.h5", tmp_path / "opt-in.cfdx.h5"]
    for enabled, path in zip((False, True), paths, strict=True):
        report = b.write_case(
            path,
            mesh,
            mesh_source="same native-form diagnostic fixture",
            convection_scheme="second_order_upwind" if enabled else "upwind",
            certificate_ready=enabled,
        )
        assert report["qualification"] == "NOT_QUALIFIED"
        proof = validate_bfs_evidence(
            tmp_path,
            None,
            algorithm="simple",
            schur=None,
            preconditioner=None,
            case_path=path,
            case_sha256=hashlib.sha256(path.read_bytes()).hexdigest(),
        )
        assert not proof["nonlinear_v8_proven"]
        assert proof["physical_validation"] != "PASS"
        assert ("case_sha256_mesh_and_numerics_verified" in proof["checks"]) is enabled
        if enabled:
            assert proof["defects"] == ["process_not_completed"]

    with h5py.File(paths[0]) as baseline, h5py.File(paths[1]) as candidate:
        old = json.loads(baseline.attrs["case_setup_json"])
        new = json.loads(candidate.attrs["case_setup_json"])
        for entry in old["numerics"]["selection"]["entries"]:
            if entry["family"] == "convection":
                entry["configuration_key"] = "numerics.convection.second_order_upwind"
        old["numerics"]["raw_settings"].update(
            v7_post_sst_momentum_gate="true", v8_global_nonlinear_residual="true"
        )
        for field in (
            "numerics",
            "boundary_conditions",
            "materials",
            "initial_condition",
        ):
            assert new[field] == old[field]
        assert set(baseline) == set(candidate)
        for key in baseline:
            np.testing.assert_array_equal(baseline[key][()], candidate[key][()])


def test_th03_consistent_inner_requires_exact_compatible_options():
    options = {
        "certificate_ready": True,
        "convection_scheme": "second_order_upwind",
        "sst_relative_gate": True,
        "sst_omega_first": True,
        "v17_active_wall_operator": True,
        "v18_omega_owner_cells": False,
        "consistent_inner_sst": True,
    }
    for key in (
        "certificate_ready",
        "sst_relative_gate",
        "sst_omega_first",
        "v17_active_wall_operator",
        "v18_omega_owner_cells",
    ):
        with pytest.raises(ValueError, match="consistent inner SST requires"):
            b.make_case_setup(5, 0.25, 0.1, **(options | {key: not options[key]}))


def test_th03_consistent_inner_generator_matches_paired_proof(tmp_path):
    from scripts.verify_th03_sst_pair import SETTING, verify

    mesh = b.make_structured_mesh("smoke")
    paths = [tmp_path / "baseline.cfdx.h5", tmp_path / "opt-in.cfdx.h5"]
    for enabled, path in zip((False, True), paths, strict=True):
        report = b.write_case(
            path,
            mesh,
            mesh_source="paired verification fixture",
            convection_scheme="second_order_upwind",
            certificate_ready=True,
            sst_relative_gate=True,
            v17_active_wall_operator=True,
            openfoam_kqr_wall_v16=True,
            sst_molecular_wall_diffusion=True,
            consistent_inner_sst=enabled,
        )
        assert report["qualification"] == "NOT_QUALIFIED"
    assert verify(*paths)["only_setting_changed"] == SETTING


@pytest.mark.parametrize(
    ("profile", "fail_call", "expected_status", "expected_calls"),
    [
        ("legacy", 0, 0, 1),
        ("consistent-sst-pair", 0, 0, 3),
        ("consistent-sst-pair", 1, 21, 1),
        ("consistent-sst-pair", 2, 22, 2),
        ("consistent-sst-pair", 3, 23, 3),
        ("invalid", 0, 2, 0),
    ],
)
def test_native_matched_input_profile_sequence(
    tmp_path, profile, fail_call, expected_status, expected_calls
):
    calls_file = tmp_path / "called"
    result = subprocess.run(
        [
            "bash",
            "-c",
            """
            source scripts/th03_native_input_profile.sh
            call=0
            python() {
                call=$((call + 1))
                printf '%s\\t' "$@" >> "$four_log"
                printf '\\n' >> "$four_log"
                if [[ "$call" -eq "$fail_call" ]]; then return "$((20+call))"; fi
            }
            fail_call="$4"
            four_log="$3/called"
            th03_native_input_profile "$1" "$2" "$3"
            """,
            "_",
            profile,
            str(tmp_path / "immutable source"),
            str(tmp_path),
            str(fail_call),
        ],
        cwd=ROOT,
        check=False,
        text=True,
        capture_output=True,
    )
    assert result.returncode == expected_status, result.stderr
    calls = [
        line.rstrip("\t").split("\t")
        for line in (calls_file.read_text().splitlines() if calls_file.exists() else [])
    ]
    assert len(calls) == expected_calls
    if profile == "legacy":
        assert "--certificate-ready" not in calls[0]
        assert calls[0][-2:] == ["--output", str(tmp_path / "bfs.cfdx.h5")]
    if profile == "consistent-sst-pair" and expected_calls >= 2:
        assert "--certificate-ready" in calls[0]
        assert calls[0][-2:] == ["--output", str(tmp_path / "bfs-control.cfdx.h5")]
        assert calls[1][:-3] == calls[0][:-2]
        assert calls[1][-3:] == [
            "--consistent-inner-sst",
            "--output",
            str(tmp_path / "bfs.cfdx.h5"),
        ]
    if expected_calls == 3:
        assert calls[2] == [
            "scripts/verify_th03_sst_pair.py",
            str(tmp_path / "bfs-control.cfdx.h5"),
            str(tmp_path / "bfs.cfdx.h5"),
        ]


def test_direct_sst_progress_requires_the_full_contract():
    flags = {
        "certificate_ready": True,
        "convection_scheme": "second_order_upwind",
        "v18_sparse_flux_pressure_jacobian": True,
        "v19_full_pressure_flux_step": True,
        "sst_provisional": True,
    }
    reference = b.make_case_setup(1500, 0.25, 0.1, **flags)
    candidate = b.make_case_setup(1500, 0.25, 0.1, **flags, direct_sst_progress=True)
    raw = candidate.numerics.raw_settings
    assert raw == {
        **reference.numerics.raw_settings,
        "pressure_high_low_production": "true",
        "v18_umfpack_pressure": "true",
        "sst_bootstrap_iterations": "1",
        "sst_transport_loose_iterations": "1",
        "sst_frozen_blending_sweeps": "1",
    }
    for key in flags:
        options = flags.copy()
        del options[key]
        with pytest.raises(ValueError):
            b.make_case_setup(1500, 0.25, 0.1, **options, direct_sst_progress=True)


def test_balanced_mesh_uses_only_verified_v2606_input():
    from scripts import regrade_th03_openfoam_mesh as grading

    with pytest.raises(ValueError, match="unrecognized"):
        grading.regrade(b"unverified", balanced=True)


def test_wall_refined_mesh_is_explicit_and_has_consistent_cell_count():
    import re

    from scripts import regrade_th03_openfoam_mesh as grading

    with pytest.raises(ValueError, match="unrecognized"):
        grading.regrade(b"unverified", wall_refined=True)
    with pytest.raises(ValueError, match="single mesh variant"):
        grading.regrade(b"unverified", balanced=True, wall_refined=True)
    counts = [
        tuple(map(int, match.groups()))
        for _, updated, _ in grading._WALL_REFINED_EDITS
        if (match := re.match(rb"\((\d+) (\d+) (\d+)\)", updated))
    ]
    assert len(counts) == 6
    assert sum(nx * ny * nz for nx, ny, nz in counts) == grading.WALL_REFINED_CELLS
    assert grading.WALL_REFINED_CELLS == 397044
    assert counts[2][0] == counts[4][0]  # same streamwise divisions
    assert counts[3][0] == counts[5][0]
    assert counts[0][1] == counts[1][1] == counts[4][1] == counts[5][1]
    assert counts[2][1] == counts[3][1]


def test_short_provisional_sst_does_not_require_segregated_pressure():
    flags = {
        "sst_provisional": True,
        "certificate_ready": True,
        "convection_scheme": "second_order_upwind",
    }
    reference = b.make_case_setup(1500, 0.25, 0.1, **flags)
    candidate = b.make_case_setup(1500, 0.25, 0.1, **flags, short_provisional_sst=True)
    assert candidate.numerics.raw_settings == {
        **reference.numerics.raw_settings,
        "sst_bootstrap_iterations": "1",
        "sst_transport_loose_iterations": "1",
        "sst_frozen_blending_sweeps": "1",
    }
    for key in ("sst_provisional", "certificate_ready"):
        bad = {**flags, key: False}
        with pytest.raises(ValueError, match="short provisional"):
            b.make_case_setup(1500, 0.25, 0.1, **bad, short_provisional_sst=True)
