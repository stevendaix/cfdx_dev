"""Fail-closed validation regressions for the BFS SST wall-contract gate.

Producer forms enforced here, from the repository itself:
- case JSON: ``src/cfdx/python/cfdx/io/schema.py`` (BCType,
  SSTScalarBoundarySpec, raw_settings dict[str, str]) and
  ``apps/production_solver/main.cpp`` (sst_wall_omega_factor is exactly
  "6" or "60", sst_molecular_wall_diffusion exactly "true"/"false");
- pressure record: ``src/cfdx/physics/steady_incompressible_solver.h``
  emits one exact ``PRESSURE_HILO_PHYSICAL_FLUX`` line, doubles in
  ``std::scientific << std::setprecision(16)`` form, accepted_iteration=0.
"""

from __future__ import annotations

import copy
import importlib.util
import json
import os
import signal
import sys
import time
from pathlib import Path

import pytest

SCRIPT = (
    Path(__file__).resolve().parents[2] / "scripts/qualify_bfs_sst_wall_contract_v6.py"
)
spec = importlib.util.spec_from_file_location(
    "qualify_bfs_sst_wall_contract_v6_validation", SCRIPT
)
assert spec and spec.loader
mod = importlib.util.module_from_spec(spec)
spec.loader.exec_module(mod)

GOOD_FLUX = (
    "PRESSURE_HILO_PHYSICAL_FLUX iteration=1 corrector=0 "
    "exact_relative=8.4000000000000000e-14 "
    "stored_fp64_relative=8.5000000000000000e-14 "
    "alpha_p=1.0000000000000000e-01 "
    "physical_pressure_low_max=1.0000000000000000e-16 accepted_iteration=0"
)


def native_case():
    return {
        "turbulence_model": "k_omega_sst",
        "boundary_conditions": [
            {
                "patch_name": "lowerWall",
                "type": "wall",
                "sst_scalar_conditions": [
                    {"field": "k", "type": "wall_k_zero", "value": 0.0},
                    {"field": "omega", "type": "wall_omega_sst", "value": 0.0},
                ],
            },
            {"patch_name": "inlet", "type": "inlet", "sst_scalar_conditions": []},
        ],
        "numerics": {
            "momentum_scheme": "first_order",
            "raw_settings": {"sst_wall_omega_factor": "6"},
        },
    }


def mutated(mutate):
    case = native_case()
    mutate(case)
    return case


# ---------------------------------------------------------------- case JSON


@pytest.mark.parametrize(
    "case",
    [
        mutated(lambda c: c["boundary_conditions"].append("wall")),
        mutated(lambda c: c["boundary_conditions"].append({"type": "wll"})),
        mutated(lambda c: c["boundary_conditions"].append({"type": 123})),
        mutated(lambda c: c["boundary_conditions"].append({"patch_name": "x"})),
        mutated(
            lambda c: c["boundary_conditions"].append(
                copy.deepcopy(c["boundary_conditions"][0])
            )
        ),
        mutated(lambda c: c["boundary_conditions"][0].pop("patch_name")),
        mutated(lambda c: c["boundary_conditions"][0].update(patch_name="")),
        mutated(lambda c: c["boundary_conditions"][0].update(patch_name=7)),
        mutated(lambda c: c["boundary_conditions"][0].update(patch_name=["w"])),
        mutated(lambda c: c["boundary_conditions"][0].pop("sst_scalar_conditions")),
        mutated(
            lambda c: c["boundary_conditions"][0].update(
                sst_scalar_conditions={"field": "k"}
            )
        ),
        mutated(
            lambda c: c["boundary_conditions"][0].update(sst_scalar_conditions="k")
        ),
        mutated(lambda c: c["boundary_conditions"][0].update(sst_scalar_conditions=3)),
        mutated(
            lambda c: c["boundary_conditions"][0].update(
                sst_scalar_conditions=["k", "omega"]
            )
        ),
        mutated(lambda c: c["boundary_conditions"][0]["sst_scalar_conditions"].pop()),
        mutated(
            lambda c: c["boundary_conditions"][0]["sst_scalar_conditions"].append(
                {"field": "k", "type": "fixed_value"}
            )
        ),
        mutated(
            lambda c: c["boundary_conditions"][0]["sst_scalar_conditions"].append(
                {"field": "nut", "type": "fixed_value"}
            )
        ),
        mutated(
            lambda c: c["boundary_conditions"][0]["sst_scalar_conditions"][0].update(
                type="nutUSpaldingWallFunction"
            )
        ),
        mutated(
            lambda c: c["boundary_conditions"][0]["sst_scalar_conditions"][0].update(
                type="unknown"
            )
        ),
        mutated(
            lambda c: c["boundary_conditions"][0]["sst_scalar_conditions"][0].update(
                type=None
            )
        ),
        mutated(
            lambda c: c["boundary_conditions"][0]["sst_scalar_conditions"][0].update(
                value=-1.0
            )
        ),
        mutated(
            lambda c: c["boundary_conditions"][0]["sst_scalar_conditions"][0].update(
                value=True
            )
        ),
        mutated(
            lambda c: c["boundary_conditions"][0]["sst_scalar_conditions"][0].update(
                value="0"
            )
        ),
        mutated(
            lambda c: c["boundary_conditions"][0]["sst_scalar_conditions"][0].update(
                value=float("nan")
            )
        ),
        mutated(
            lambda c: c["boundary_conditions"][0]["sst_scalar_conditions"][0].update(
                extra=1
            )
        ),
        mutated(
            lambda c: c.update(boundary_conditions=tuple(c["boundary_conditions"]))
        ),
        mutated(lambda c: c["numerics"].pop("momentum_scheme")),
        mutated(lambda c: c["numerics"].update(momentum_scheme=2)),
        mutated(lambda c: c["numerics"].update(momentum_scheme="")),
        mutated(lambda c: c["numerics"].update(momentum_scheme="banana")),
        mutated(lambda c: c.pop("turbulence_model")),
        mutated(lambda c: c.update(turbulence_model="laminar")),
        mutated(lambda c: c.update(turbulence_model=None)),
    ],
)
def test_malformed_case_is_rejected(case):
    with pytest.raises(mod.BFSWallContractError):
        mod.inspect(case)


@pytest.mark.parametrize(
    "raw",
    [
        {"sst_wall_omega_factor": "6.0"},
        {"sst_wall_omega_factor": "06"},
        {"sst_wall_omega_factor": "600"},
        {"sst_wall_omega_factor": " 6"},
        {"sst_wall_omega_factor": 6},
        {"sst_wall_omega_factor": True},
        {"sst_wall_omega_factor": None},
        {"sst_molecular_wall_diffusion": "True"},
        {"sst_molecular_wall_diffusion": "TRUE"},
        {"sst_molecular_wall_diffusion": "yes"},
        {"sst_molecular_wall_diffusion": 1},
        {"sst_molecular_wall_diffusion": True},
        {"unrelated_setting": 42},
        {7: "6"},
    ],
)
def test_noncanonical_raw_settings_are_rejected(raw):
    case = native_case()
    case["numerics"]["raw_settings"] = raw
    with pytest.raises(mod.BFSWallContractError):
        mod.inspect(case)


def test_producer_raw_settings_are_accepted_verbatim():
    case = native_case()
    case["numerics"]["raw_settings"] = {
        "sst_wall_omega_factor": "60",
        "sst_molecular_wall_diffusion": "true",
    }
    case["numerics"]["momentum_scheme"] = "second_order_upwind"
    result = mod.inspect(case)
    config = result["cfdx_wall_contract"]
    assert config["wall_omega_factor"] == "60"
    assert config["sst_molecular_wall_diffusion"] == "true"
    assert config["sst_boundary_methods"] == {
        "lowerWall": {"k": "wall_k_zero", "omega": "wall_omega_sst"}
    }
    assert not any("molecular" in reason for reason in result["reasons"])
    assert not any("first order" in reason for reason in result["reasons"])
    assert not result["physical_qualification"]


def test_reference_is_not_shared_with_caller():
    result = mod.inspect(native_case())
    result["reference"]["h_m"] = 999.0
    assert mod.REFERENCE["h_m"] == 0.0127


# ------------------------------------------------------------------ run log


@pytest.mark.parametrize(
    "log",
    [
        # duplicate field: the huge first value must not be overwritten
        GOOD_FLUX.replace(
            "exact_relative=8.4000000000000000e-14",
            "exact_relative=1.0000000000000000e-05 "
            "exact_relative=8.4000000000000000e-14",
        ),
        GOOD_FLUX.replace("8.4000000000000000e-14", "1.0000000000000000e-999"),
        GOOD_FLUX.replace("8.4000000000000000e-14", "-1.0000000000000000e-13"),
        GOOD_FLUX.replace("8.4000000000000000e-14", "-0.0000000000000000e+00"),
        GOOD_FLUX.replace("8.4000000000000000e-14", "8_4e-14"),
        GOOD_FLUX.replace("8.4000000000000000e-14", "+8.4000000000000000e-14"),
        GOOD_FLUX.replace("8.4000000000000000e-14", ".84e-13"),
        GOOD_FLUX.replace("8.4000000000000000e-14", "8.4e-14"),
        GOOD_FLUX.replace("8.4000000000000000e-14", "8.4000000000000000e-1"),
        GOOD_FLUX.replace("8.4000000000000000e-14", "nan"),
        GOOD_FLUX.replace("8.4000000000000000e-14", "inf"),
        GOOD_FLUX.replace(" physical_pressure_low_max=1.0000000000000000e-16", ""),
        GOOD_FLUX + " extra=1",
        GOOD_FLUX.replace("accepted_iteration=0", "accepted_iteration=1"),
        GOOD_FLUX.replace("iteration=1", "iteration=0"),
        GOOD_FLUX.replace("iteration=1", "iteration=01"),
        GOOD_FLUX.replace("corrector=0", "corrector=-1"),
        GOOD_FLUX.replace(
            "alpha_p=1.0000000000000000e-01", "alpha_p=0.0000000000000000e+00"
        ),
        GOOD_FLUX.replace(
            "alpha_p=1.0000000000000000e-01", "alpha_p=2.0000000000000000e+00"
        ),
        GOOD_FLUX.replace(
            "physical_pressure_low_max=1.0000000000000000e-16",
            "physical_pressure_low_max=-1.0000000000000000e-16",
        ),
        # fields out of producer order
        GOOD_FLUX.replace("iteration=1 corrector=0", "corrector=0 iteration=1"),
        " " + GOOD_FLUX,
        GOOD_FLUX + " ",
        GOOD_FLUX.replace(" iteration=", "\titeration="),
        GOOD_FLUX.replace(" iteration=", "  iteration="),
        "PRESSURE_HILO_PHYSICAL_FLUX",
        "see PRESSURE_HILO_PHYSICAL_FLUX record above",
        GOOD_FLUX
        + "\n "
        + GOOD_FLUX.replace("8.4000000000000000e-14", "9.0000000000000000e-05"),
    ],
)
def test_malformed_pressure_record_is_rejected(log):
    with pytest.raises(mod.BFSWallContractError):
        mod.inspect(native_case(), log)


@pytest.mark.parametrize("log", [None, b"bytes", 42, ["line"]])
def test_nontext_log_is_rejected(log):
    with pytest.raises(mod.BFSWallContractError):
        mod.inspect(native_case(), log)


def test_producer_pressure_record_passes_substep_only():
    result = mod.inspect(native_case(), GOOD_FLUX + "\n", {"converged": False})
    assert result["pressure_substeps_pass_original_1e_11"]
    assert result["pressure_substep_records"][0]["exact_relative"] == pytest.approx(
        8.4e-14
    )
    assert not result["physical_qualification"]


def test_above_tolerance_record_is_reported_not_rejected():
    log = GOOD_FLUX.replace("8.4000000000000000e-14", "3.0000000000000000e-10")
    result = mod.inspect(native_case(), log)
    assert not result["pressure_substeps_pass_original_1e_11"]


# -------------------------------------------------------------- convergence


@pytest.mark.parametrize(
    "convergence",
    [
        {},
        {"converged": "true"},
        {"converged": 1},
        {"converged": None},
        {"converged": True, "extra": 1},
        {"Converged": True},
        [],
        "converged",
    ],
)
def test_malformed_convergence_certificate_is_rejected(convergence):
    with pytest.raises(mod.BFSWallContractError):
        mod.inspect(native_case(), "", convergence)


# -------------------------------------------------------------------- HDF5


def write_case_hdf5(path, payload):
    h5py = pytest.importorskip("h5py")
    with h5py.File(path, "w") as stream:
        if isinstance(payload, bytes):
            # Fixed-length byte attribute, as the C++ writer emits; a
            # variable-length string attribute cannot carry these bytes.
            numpy = pytest.importorskip("numpy")
            stream.attrs.create("case_setup_json", data=numpy.bytes_(payload))
        else:
            stream.attrs["case_setup_json"] = payload
    return path


def test_missing_hdf5_is_not_created(tmp_path):
    pytest.importorskip("h5py")
    path = tmp_path / "missing.h5"
    with pytest.raises(mod.BFSWallContractError):
        mod.load_case(path)
    assert not path.exists()


def test_symlink_hdf5_is_rejected(tmp_path):
    real = write_case_hdf5(tmp_path / "real.h5", json.dumps(native_case()))
    link = tmp_path / "link.h5"
    link.symlink_to(real)
    with pytest.raises(mod.BFSWallContractError):
        mod.load_case(link)


def test_fifo_hdf5_does_not_block(tmp_path):
    pytest.importorskip("h5py")
    fifo = tmp_path / "case.fifo"
    os.mkfifo(fifo)

    def handler(signum, frame):  # pragma: no cover - only on regression
        raise TimeoutError("load_case blocked on FIFO")

    previous = signal.signal(signal.SIGALRM, handler)
    signal.setitimer(signal.ITIMER_REAL, 5)
    started = time.monotonic()
    try:
        with pytest.raises(mod.BFSWallContractError):
            mod.load_case(fifo)
        # A regular-file check rejects the FIFO at once; it must not wait
        # for a writer (the alarm above is only a regression guard).
        assert time.monotonic() - started < 4
    finally:
        signal.setitimer(signal.ITIMER_REAL, 0)
        signal.signal(signal.SIGALRM, previous)


def test_directory_hdf5_is_rejected(tmp_path):
    pytest.importorskip("h5py")
    with pytest.raises(mod.BFSWallContractError):
        mod.load_case(tmp_path)


@pytest.mark.parametrize(
    "payload",
    [
        b"\xff\xfe{\x00}\x00",  # not UTF-8
        json.dumps(native_case()).encode("utf-16"),
        '{"turbulence_model": "k_omega_sst", "turbulence_model": "laminar"}',
        '{"turbulence_model": NaN}',
        '{"turbulence_model": Infinity}',
        "[1, 2]",
        "not json",
        42,
    ],
)
def test_malformed_case_attribute_is_rejected(tmp_path, payload):
    path = write_case_hdf5(tmp_path / "case.h5", payload)
    with pytest.raises(mod.BFSWallContractError):
        mod.load_case(path)


def test_oversized_case_attribute_is_rejected(tmp_path, monkeypatch):
    monkeypatch.setattr(mod, "MAX_CASE_JSON_BYTES", 1024, raising=False)
    path = write_case_hdf5(tmp_path / "case.h5", json.dumps(native_case()) + " " * 4096)
    with pytest.raises(mod.BFSWallContractError):
        mod.load_case(path)


def test_missing_h5py_is_a_clean_error(tmp_path, monkeypatch):
    monkeypatch.setitem(sys.modules, "h5py", None)
    with pytest.raises(mod.BFSWallContractError):
        mod.load_case(tmp_path / "case.h5")


def test_utf8_bytes_case_attribute_is_accepted(tmp_path):
    payload = json.dumps(native_case()).encode("utf-8")
    path = write_case_hdf5(tmp_path / "case.h5", payload)
    assert mod.load_case(path) == native_case()


# ---------------------------------------------------------------------- CLI


def cli_args(tmp_path, **overrides):
    case_path = write_case_hdf5(tmp_path / "case.h5", json.dumps(native_case()))
    args = {
        "--case-hdf5": str(case_path),
        "--output": str(tmp_path / "report.json"),
    }
    args.update(overrides)
    argv = []
    for name, value in args.items():
        if value is not None:
            argv += [name, value]
    return argv, case_path


def test_cli_blocked_gate_writes_report_and_returns_2(tmp_path):
    argv, _ = cli_args(tmp_path)
    assert mod.main(argv) == 2
    report = json.loads((tmp_path / "report.json").read_text(encoding="utf-8"))
    assert report["qualification_status"] == "BLOCKED_MODEL_AND_PHYSICAL_EVIDENCE"
    assert not report["physical_qualification"]


def test_cli_rejects_abbreviated_options(tmp_path):
    argv, _ = cli_args(tmp_path)
    argv = [
        token.replace("--case-hdf5", "--case").replace("--output", "--out")
        for token in argv
    ]
    with pytest.raises(SystemExit) as excinfo:
        mod.main(argv)
    assert excinfo.value.code == 2
    assert not (tmp_path / "report.json").exists()


def test_cli_rejects_duplicate_options(tmp_path):
    argv, _ = cli_args(tmp_path)
    argv += ["--output", str(tmp_path / "other.json")]
    assert mod.main(argv) == 2
    assert not (tmp_path / "report.json").exists()
    assert not (tmp_path / "other.json").exists()


def test_cli_output_must_not_overwrite_case(tmp_path):
    argv, case_path = cli_args(tmp_path)
    before = case_path.read_bytes()
    argv, _ = cli_args(tmp_path, **{"--output": str(case_path)})
    assert mod.main(argv) == 2
    assert case_path.read_bytes() == before


def test_cli_output_must_not_follow_symlink(tmp_path):
    target = tmp_path / "target.json"
    target.write_text("keep\n", encoding="utf-8")
    link = tmp_path / "report.json"
    link.symlink_to(target)
    argv, _ = cli_args(tmp_path, **{"--output": str(link)})
    assert mod.main(argv) == 2
    assert target.read_text(encoding="utf-8") == "keep\n"


def test_cli_output_must_not_overwrite_run_log(tmp_path):
    log = tmp_path / "run.log"
    log.write_text(GOOD_FLUX + "\n", encoding="utf-8")
    argv, _ = cli_args(tmp_path, **{"--run-log": str(log), "--output": str(log)})
    assert mod.main(argv) == 2
    assert log.read_text(encoding="utf-8") == GOOD_FLUX + "\n"


def test_cli_rejects_symlink_run_log(tmp_path):
    real = tmp_path / "real.log"
    real.write_text(GOOD_FLUX + "\n", encoding="utf-8")
    link = tmp_path / "run.log"
    link.symlink_to(real)
    argv, _ = cli_args(tmp_path, **{"--run-log": str(link)})
    assert mod.main(argv) == 2
    assert not (tmp_path / "report.json").exists()


@pytest.mark.parametrize(
    "payload",
    ['{"converged": true, "converged": false}', '{"converged": NaN}', "[true]"],
)
def test_cli_rejects_malformed_convergence_json(tmp_path, payload):
    convergence = tmp_path / "convergence.json"
    convergence.write_text(payload, encoding="utf-8")
    argv, _ = cli_args(tmp_path, **{"--convergence-json": str(convergence)})
    assert mod.main(argv) == 2
    assert not (tmp_path / "report.json").exists()


def test_cli_output_parent_is_a_file_is_clean_error(tmp_path):
    blocker = tmp_path / "blocker"
    blocker.write_text("x", encoding="utf-8")
    argv, _ = cli_args(tmp_path, **{"--output": str(blocker / "report.json")})
    assert mod.main(argv) == 2


@pytest.mark.parametrize("argv", [[42], "--case-hdf5", [None]])
def test_cli_rejects_nontext_argv(argv):
    assert mod.main(argv) == 2
