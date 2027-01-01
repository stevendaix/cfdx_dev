"""Fail-closed regressions for the BFS V11 numerical A/B matrix runner."""

from __future__ import annotations

import json
import os
import sys
from pathlib import Path

import h5py
import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts"))
sys.path.insert(0, str(ROOT / "src/cfdx/python"))
import qualify_bfs_v11_numerical_matrix as v11
from generate_th03_openfoam_blockmesh import make_structured_mesh, write_case
from qualify_bfs_v11_numerical_matrix import (
    case_physics_signature,
    joint_returned_residual_summary,
    main,
    nested_pcd_summary,
    prepare_case,
    run_one,
    sha,
)

FP = (
    "COUPLED_NESTED_PCD_FP status=0 iterations=12 reported_residual=1e-09 "
    "reported_relative=1e-10 original_initial_l2=2 original_true_l2=0.001 "
    "original_true_relative_rhs=0.0005 original_true_relative_initial=0.0005 "
    "original_true_linf=1e-06 bilateral_deflation=0 full_rank_action=0 "
    "left_incompatible_floor=0 projected_original_true_relative=-1 "
    "auxiliary_operator=original auxiliary_anchored=0 "
    "preconditioner_anchored=0 auxiliary_true_relative_rhs=0.0005 "
    "auxiliary_anchors=0 accepted=1"
)
KP = (
    "COUPLED_NESTED_PCD_KP requested_tolerance=1e-08 effective_tolerance=1e-08 "
    "status=0 iterations=9 reported_residual=1e-09 reported_relative=1e-10 "
    "independent_true_l2=0.001 independent_true_relative_rhs=1e-09 "
    "independent_true_linf=1e-06 accepted=1"
)
GLOBAL = (
    "GLOBAL_NONLINEAR_V8 iteration=1 schur=pcd method=5 U=0.2 "
    "p_continuity=0.01 k=1e-13 omega=4e-14 nut_closure=0 merit=0.2 "
    "accepted=0 v83_progress_only=0 qualified=0"
)
SST_END = (
    "BFS_PHASE_V10 iteration=1 phase=SST_TRANSPORT_END committed=1 converged=1 "
    "iterations=42 k_residual=1e-09 omega_residual=2e-09 k_floor_events=0 "
    "omega_floor_events=0"
)
HILO = (
    "PRESSURE_HILO_PRODUCTION iteration=1 corrector=0 "
    "original_csr_relative=1e-12 initial_face_relative=1e-09 "
    "final_face_relative=1e-13 refinements_attempted=1 refinements_accepted=1 "
    "true_face_converged=1 requested_tolerance=1e-11 qualified_bfs=0"
)


@pytest.fixture(scope="module")
def reference(tmp_path_factory):
    root = tmp_path_factory.mktemp("bfs_v11_validation")
    src = root / "reference.cfdx.h5"
    write_case(
        src,
        make_structured_mesh("smoke"),
        mesh_source="v11 validation fixture",
        convection_scheme="second_order_upwind",
        sst_inner_iterations=800,
    )
    return src


def test_exact_producer_traces_still_parse():
    metric = nested_pcd_summary(FP + "\n" + KP + "\n")
    assert metric["COUPLED_NESTED_PCD_FP"]["count"] == 1
    assert metric["COUPLED_NESTED_PCD_KP"]["count"] == 1
    joint = joint_returned_residual_summary(f"{HILO}\n{SST_END}\n{GLOBAL}\n")
    assert joint["independent_global_observations"] == 1
    assert joint["sst_inner_completed_observations"] == 1
    assert joint["true_face_pressure_converged_observations"] == 1


@pytest.mark.parametrize(
    "bad",
    [
        FP.replace("accepted=1", "accepted=1 accepted=0"),
        FP + " forged=1",
        FP + " garbage",
        FP.replace("status=0", "status=4"),
        FP.replace("iterations=12", "iterations=1_2"),
        FP.replace(
            "original_true_relative_rhs=0.0005", "original_true_relative_rhs=+0.0005"
        ),
        FP.replace(
            "original_true_relative_rhs=0.0005", "original_true_relative_rhs=00.0005"
        ),
        FP.replace(
            "original_true_relative_rhs=0.0005", "original_true_relative_rhs=1e999"
        ),
        FP.replace(
            "original_true_relative_rhs=0.0005", "original_true_relative_rhs=1e-999"
        ),
        FP.replace("auxiliary_operator=original", "auxiliary_operator=anchored"),
        FP.replace("auxiliary_anchors=0", "auxiliary_anchors=3"),
        FP.replace("bilateral_deflation=0", "bilateral_deflation=2"),
        " " + FP,
        KP.replace("accepted=1", "accepted=01"),
        KP.replace("requested_tolerance=1e-08", "requested_tolerance=0"),
        KP.replace("status=0", "status=-1"),
        KP.replace("independent_true_l2=0.001", "independent_true_l2=-0.001"),
    ],
)
def test_nested_pcd_rejects_forged_or_lax_traces(bad):
    with pytest.raises(ValueError):
        nested_pcd_summary(bad)


@pytest.mark.parametrize(
    "bad",
    [
        GLOBAL.replace("qualified=0", "qualified=1"),
        GLOBAL.replace("accepted=0", "accepted=1 accepted=0"),
        GLOBAL + " forged=1",
        GLOBAL.replace("schur=pcd", "schur=forged"),
        GLOBAL.replace("method=5", "method=6"),
        GLOBAL.replace("U=0.2", "U=.2"),
        GLOBAL.replace("iteration=1", "iteration=0"),
        GLOBAL.replace("v83_progress_only=0", "v83_progress_only=2"),
        SST_END.replace("converged=1", "converged=1 converged=0"),
        SST_END.replace("k_residual=1e-09", "k_residual=nan"),
        "BFS_PHASE_V10 iteration=1 phase=FORGED",
        "BFS_PHASE_V10 iteration=1 phase=SST_TRANSPORT_BEGIN budget=800",
        HILO.replace("qualified_bfs=0", "qualified_bfs=1"),
        HILO.replace("true_face_converged=1", "true_face_converged=0"),
        HILO.replace("refinements_attempted=1", "refinements_attempted=13"),
        HILO.replace("refinements_accepted=1", "refinements_accepted=2"),
        HILO.replace("final_face_relative=1e-13", "final_face_relative=1e-08"),
        HILO.replace("requested_tolerance=1e-11", "requested_tolerance=0"),
    ],
)
def test_joint_summary_rejects_forged_or_lax_traces(bad):
    with pytest.raises(ValueError):
        joint_returned_residual_summary(bad)


@pytest.mark.parametrize("log", [None, 42, b"GLOBAL_NONLINEAR_V8"])
def test_parsers_reject_non_string_logs(log):
    with pytest.raises(ValueError):
        nested_pcd_summary(log)
    with pytest.raises(ValueError):
        joint_returned_residual_summary(log)


@pytest.mark.parametrize(
    "kwargs",
    [
        {"profile": "simple_baseline", "iterations": True},
        {"profile": "simple_baseline", "iterations": 1.0},
        {"profile": "simple_baseline", "iterations": 0},
        {"profile": "simple_baseline", "iterations": 100001},
        {"profile": ["simple_baseline"], "iterations": 1},
        {"profile": "simple_baseline", "iterations": 1, "sst_inner_budget": True},
        {"profile": "simple_baseline", "iterations": 1, "sst_inner_budget": 9},
        {"profile": "simple_baseline", "iterations": 1, "sst_inner_budget": 2001},
        {"profile": "simple_baseline", "iterations": 1, "sst_inner_budget": 1.5},
    ],
)
def test_prepare_case_rejects_invalid_parameters(reference, tmp_path, kwargs):
    kwargs.setdefault("sst_inner_budget", 800)
    with pytest.raises(ValueError):
        prepare_case(reference, tmp_path / "out.cfdx.h5", **kwargs)
    assert not (tmp_path / "out.cfdx.h5").exists()


def test_prepare_case_refuses_symlink_reference_and_existing_output(
    reference, tmp_path
):
    link = tmp_path / "link.cfdx.h5"
    link.symlink_to(reference)
    with pytest.raises(ValueError):
        prepare_case(
            link, tmp_path / "out.cfdx.h5", "simple_baseline", 1, sst_inner_budget=800
        )
    existing = tmp_path / "existing.cfdx.h5"
    existing.write_bytes(b"keep")
    with pytest.raises((ValueError, FileExistsError)):
        prepare_case(reference, existing, "simple_baseline", 1, sst_inner_budget=800)
    assert existing.read_bytes() == b"keep"


def test_signature_covers_nested_objects_and_attrs(reference, tmp_path):
    import shutil

    changed = tmp_path / "changed.cfdx.h5"
    shutil.copy2(reference, changed)
    before = case_physics_signature(changed)
    with h5py.File(changed, "r+") as f:
        group = f.create_group("extra")
        group.create_dataset("values", data=[1.0, 2.0])
        group.attrs["note"] = "forged"
    assert case_physics_signature(changed) != before
    with h5py.File(changed, "r+") as f:
        f.attrs["extra_attr"] = "forged"
    assert case_physics_signature(changed) != before


def test_signature_and_sha_reject_symlink_and_fifo(reference, tmp_path):
    link = tmp_path / "link.cfdx.h5"
    link.symlink_to(reference)
    with pytest.raises(ValueError):
        case_physics_signature(link)
    with pytest.raises(ValueError):
        sha(link)
    fifo = tmp_path / "fifo"
    os.mkfifo(fifo)
    with pytest.raises(ValueError):
        sha(fifo)


def _fake_solver(tmp_path, body):
    script = tmp_path / "solver.py"
    script.write_text("#!/usr/bin/env python3\n" + body)
    script.chmod(0o755)
    return script


def test_run_one_refuses_existing_output_and_symlink_log(reference, tmp_path):
    solver = _fake_solver(tmp_path, "print('ok')\n")
    out = tmp_path / "run"
    out.mkdir()
    (out / "production.log").write_text("previous evidence")
    with pytest.raises(ValueError):
        run_one(solver, reference, out, 1, 5.0, inner_trace=False)
    assert (out / "production.log").read_text() == "previous evidence"


@pytest.mark.parametrize(
    "iterations,timeout,inner",
    [
        (True, 5.0, False),
        (1, float("nan"), False),
        (1, float("inf"), False),
        (1, 0, False),
        (1, -1, False),
        (1, 5.0, 1),
        (1, "5", False),
    ],
)
def test_run_one_rejects_invalid_parameters(
    reference, tmp_path, iterations, timeout, inner
):
    solver = _fake_solver(tmp_path, "print('ok')\n")
    with pytest.raises(ValueError):
        run_one(
            solver, reference, tmp_path / "run", iterations, timeout, inner_trace=inner
        )


def test_run_one_counts_only_anchored_records(reference, tmp_path):
    solver = _fake_solver(
        tmp_path,
        f"print('mention COUPLED_NESTED_PCD_FP in prose')\nprint({FP!r})\n",
    )
    record = run_one(solver, reference, tmp_path / "run", 1, 5.0, inner_trace=True)
    assert record["execution"] == "EXIT_ZERO"
    assert record["pcd_fp_nested_records"] == 1
    assert record["nested_pcd_true_residuals"]["COUPLED_NESTED_PCD_FP"]["count"] == 1


def test_run_one_log_cap_kills_spewing_solver(reference, tmp_path, monkeypatch):
    monkeypatch.setattr(v11, "MAX_LOG_BYTES", 1024 * 1024)
    solver = _fake_solver(
        tmp_path,
        "import sys\n"
        "while True:\n"
        "    sys.stdout.write('x' * 65536)\n"
        "    sys.stdout.flush()\n",
    )
    record = run_one(solver, reference, tmp_path / "run", 1, 20.0, inner_trace=False)
    assert record["execution"] == "FAILED"
    assert record["exit_code"] is None
    assert (tmp_path / "run" / "production.log").stat().st_size <= (2 * 1024 * 1024)


def test_run_one_missing_solver_is_clean_failure(reference, tmp_path):
    record = run_one(
        tmp_path / "missing", reference, tmp_path / "run", 1, 5.0, inner_trace=False
    )
    assert record["execution"] == "FAILED_TO_START"
    assert record["exit_code"] is None


def test_main_rejects_abbreviation_duplicate_and_bad_numbers(reference, tmp_path):
    out = tmp_path / "matrix"
    base = [
        "--reference-case",
        str(reference),
        "--binary",
        str(reference),
        "--out",
        str(out),
        "--prepare-only",
        "--profiles",
        "simple_baseline",
    ]
    assert main(base + ["--outer-iterations", "1_0"]) == 2
    assert main(base + ["--wall-timeout", "nan"]) == 2
    assert main(base + ["--sst-inner-budget", "9"]) == 2
    assert (
        main(
            [
                "--reference-case",
                str(reference),
                "--binary",
                str(reference),
                "--out",
                str(out),
                "--prepare-only",
                "--prof",
                "simple_baseline",
            ]
        )
        == 2
    )
    assert main(base + ["--out", str(tmp_path / "other")]) == 2
    assert not out.exists()


def test_main_refuses_non_fresh_output(reference, tmp_path):
    out = tmp_path / "matrix"
    out.mkdir()
    (out / "matrix_v11.json").write_text("previous")
    code = main(
        [
            "--reference-case",
            str(reference),
            "--binary",
            str(reference),
            "--out",
            str(out),
            "--prepare-only",
            "--profiles",
            "simple_baseline",
        ]
    )
    assert code == 2
    assert (out / "matrix_v11.json").read_text() == "previous"


def test_main_prepare_only_writes_bound_matrix(reference, tmp_path):
    out = tmp_path / "matrix"
    code = main(
        [
            "--reference-case",
            str(reference),
            "--binary",
            str(reference),
            "--out",
            str(out),
            "--prepare-only",
            "--profiles",
            "simple_baseline",
        ]
    )
    assert code == 0
    payload = json.loads((out / "matrix_v11.json").read_text())
    assert payload["reference_case_sha256"] == sha(reference)
    assert payload["results"][0]["execution"] == "PREPARED_NOT_RUN"
    assert payload["results"][0]["prepared"]["case_sha256"] == sha(
        out / "cases" / "simple_baseline.cfdx.h5"
    )


def _native_scalar_attribute(handle, key, payload):
    """Match case_write_attr_str: scalar, H5T_C_S1, length + NUL."""
    if key in handle.attrs:
        del handle.attrs[key]
    dtype = h5py.h5t.C_S1.copy()
    dtype.set_size(len(payload) + 1)
    space = h5py.h5s.create(h5py.h5s.SCALAR)
    attr = h5py.h5a.create(handle.id, key.encode("ascii"), dtype, space)
    memory = np.asarray(payload, dtype=f"S{len(payload) + 1}")
    attr.write(memory, mtype=dtype)


@pytest.fixture
def native_reference(reference, tmp_path):
    import shutil

    native = tmp_path / "native.cfdx.h5"
    shutil.copy2(reference, native)
    with h5py.File(native, "r+") as handle:
        for key in list(handle.attrs):
            value = handle.attrs[key]
            if isinstance(value, str):
                _native_scalar_attribute(handle, key, value.encode("utf-8"))
    with h5py.File(native) as handle:
        assert type(handle.attrs["case_setup_json"]) is np.bytes_
        assert isinstance(handle.attrs["case_setup_json"], bytes)
    return native


@pytest.mark.parametrize("profile", list(v11.PROFILES))
def test_native_fixed_length_case_preserves_physics(
    native_reference, tmp_path, profile
):
    original_sha = sha(native_reference)
    original_signature = case_physics_signature(native_reference)
    output = tmp_path / f"{profile}.h5"
    result = prepare_case(native_reference, output, profile, 1, sst_inner_budget=800)
    assert result["physics_signature_sha256"] == original_signature
    assert case_physics_signature(output) == original_signature
    assert sha(native_reference) == original_sha
    with h5py.File(native_reference) as before, h5py.File(output) as after:
        for name in before.attrs:
            if name != "case_setup_json":
                assert before.attrs[name] == after.attrs[name]
        for name in before:
            assert np.array_equal(before[name][()], after[name][()])


@pytest.mark.parametrize(
    "payload",
    [
        b"\xff",
        b'{"a":1,"a":2}',
        b'{"a":NaN}',
        b'{"a":1e999}',
        b"[]",
        b"",
        b'{"a":',
    ],
)
def test_native_fixed_length_invalid_setup_still_fails(native_reference, payload):
    with h5py.File(native_reference, "r+") as handle:
        _native_scalar_attribute(handle, "case_setup_json", payload)
    with pytest.raises(ValueError):
        case_physics_signature(native_reference)


def test_native_fixed_length_compare_rewrites_only_settings(native_reference):
    from compare_th03_v11 import _patch_case_setup

    before = case_physics_signature(native_reference)
    _patch_case_setup(str(native_reference), 100, True)
    assert case_physics_signature(native_reference) == before
    with h5py.File(native_reference) as handle:
        setup = json.loads(handle.attrs["case_setup_json"])
    raw = setup["numerics"]["raw_settings"]
    assert raw["sst_transport_max_iterations"] == "100"
    assert raw["sst_scale_aware_convergence"] == "true"
