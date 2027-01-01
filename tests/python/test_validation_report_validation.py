import json
import os
import stat
import subprocess
import sys
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[2]
SPEC = spec_from_file_location(
    "validation_report_validation",
    ROOT / "scripts" / "validation_report.py",
)
assert SPEC is not None and SPEC.loader is not None
MODULE = module_from_spec(SPEC)
sys.modules[SPEC.name] = MODULE
SPEC.loader.exec_module(MODULE)

GHIA_ROW = (
    "GHIA Re=100 grid=32x32 iterations=100 continuity=1e-9 "
    "continuity_norm=1e-9 momentum_eq=1e-9 U_RMS=0.01 U_max=0.02 "
    "V_RMS=0.01 V_max=0.02"
)
VMFL_ROW = (
    "VMFL036_AXISYM RESULT level=fine converged=true iterations=25 "
    "continuity=1e-10 momentum=2e-9 pcorr=3e-8 Cd_pressure=0.5 "
    "Cd_viscous=0.6 Cd_total=1.1 Cd_reference=1.0895 "
    "Cd_relative_error=0.00963717"
)


def _matrix(tmp_path: Path, mutate=None) -> Path:
    lines = []
    for index in range(1, 79):
        lines.append(f"| VMFL{index:03d} | Case {index} | READY | comparison |")
    if mutate is not None:
        lines = mutate(lines)
    path = tmp_path / "matrix.md"
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return path


def test_gate_never_passes_on_empty_or_malformed_status() -> None:
    assert MODULE.validation_gate_status({})["status"] == "FAIL"
    for status in ({"test_a": True}, {"": 0}, {"test_a": "0"}, {"test_a": 0.0}):
        with pytest.raises((TypeError, ValueError)):
            MODULE.validation_gate_status(status)


def test_matrix_requires_exact_ids_statuses_and_columns(tmp_path: Path) -> None:
    assert len(MODULE.parse_matrix(_matrix(tmp_path))) == 78

    def duplicate(lines):
        lines[-1] = lines[0]
        return lines

    def bad_status(lines):
        lines[0] = "| VMFL001 | Case | DONE | comparison |"
        return lines

    def extra_column(lines):
        lines[0] = "| VMFL001 | Case | READY | comparison | extra |"
        return lines

    def empty_name(lines):
        lines[0] = "| VMFL001 |  | READY | comparison |"
        return lines

    for mutate in (duplicate, bad_status, extra_column, empty_name):
        with pytest.raises((TypeError, ValueError, RuntimeError)):
            MODULE.parse_matrix(_matrix(tmp_path, mutate))


def test_matrix_rejects_symlink_and_fifo_without_hanging(tmp_path: Path) -> None:
    target = _matrix(tmp_path)
    link = tmp_path / "link.md"
    link.symlink_to(target)
    with pytest.raises((TypeError, ValueError, RuntimeError, OSError)):
        MODULE.parse_matrix(link)

    fifo = tmp_path / "fifo.md"
    os.mkfifo(fifo)
    code = (
        "import sys; sys.path.insert(0, sys.argv[1]);"
        "from pathlib import Path; import validation_report;"
        "validation_report.parse_matrix(Path(sys.argv[2]))"
    )
    proc = subprocess.run(
        [sys.executable, "-c", code, str(ROOT / "scripts"), str(fifo)],
        capture_output=True,
        text=True,
        timeout=10,
        check=False,
    )
    assert proc.returncode != 0
    assert "not a regular file" in proc.stderr


@pytest.mark.parametrize(
    "row",
    [
        GHIA_ROW.replace("continuity=1e-9", "continuity=1e999"),
        GHIA_ROW.replace("continuity=1e-9", "continuity=1..2"),
        GHIA_ROW.replace("U_RMS=0.01", "U_RMS=-0.01"),
        GHIA_ROW.replace("U_RMS=0.01", "U_RMS=0.03"),  # RMS above max
        GHIA_ROW.replace("grid=32x32", "grid=0x32"),
        GHIA_ROW.replace(" iterations=100", ""),
        GHIA_ROW + " trailing=junk",
        GHIA_ROW.replace("Re=100", "Re=1.2.3"),
    ],
)
def test_parse_ghia_rejects_malformed_or_incoherent_rows(row: str) -> None:
    with pytest.raises((TypeError, ValueError)):
        MODULE.parse_ghia(row)


def test_unanchored_evidence_lines_are_not_evidence() -> None:
    assert MODULE.parse_ghia("NOT" + GHIA_ROW) == []
    assert MODULE.parse_model_results("NOTMODEL CG rel_error=0 reference=0") == []
    assert MODULE.parse_vmfl036("NOT" + VMFL_ROW) is None


def test_parse_ghia_accepts_ctest_prefix_and_observed_order_line() -> None:
    output = f"12: {GHIA_ROW}\n12: GHIA Re=100 observed_order U_RMS=1\n"
    rows = MODULE.parse_ghia(output)
    assert len(rows) == 1
    assert rows[0]["grid"] == "32x32"


@pytest.mark.parametrize(
    "output",
    [
        VMFL_ROW.replace("converged=true", "converged=false")
        + "\nVMFL036_AXISYMMETRIC_VALIDATION: PASS",
        VMFL_ROW + "\nVMFL036_AXISYMMETRIC_VALIDATION: PASSING",
        VMFL_ROW + "\nNOTVMFL036_AXISYMMETRIC_VALIDATION: PASS",
        VMFL_ROW.split(" Cd_relative_error=")[0].replace("Cd_total=1.1", "Cd_total=1.5")
        + "\nVMFL036_AXISYMMETRIC_VALIDATION: PASS",
        VMFL_ROW.split(" Cd_relative_error=")[0].replace(
            "Cd_reference=1.0895", "Cd_reference=1.1"
        )
        + "\nVMFL036_AXISYMMETRIC_VALIDATION: PASS",
        VMFL_ROW
        + "\nVMFL036_AXISYMMETRIC_VALIDATION: PASS"
        + "\nVMFL036_AXISYMMETRIC_VALIDATION: FAIL: boom",
    ],
)
def test_parse_vmfl036_pass_requires_coherent_exact_evidence(output: str) -> None:
    result = MODULE.parse_vmfl036(output)
    assert result is not None
    assert result["status"] == "FAIL"


@pytest.mark.parametrize(
    "row",
    [
        VMFL_ROW.replace("Cd_reference=1.0895", "Cd_reference=0"),
        VMFL_ROW.replace("Cd_total=1.1", "Cd_total=1e999"),
        VMFL_ROW.replace("level=fine", "level=invented"),
        VMFL_ROW.replace("iterations=25", "iterations=0"),
    ],
)
def test_parse_vmfl036_rejects_malformed_rows(row: str) -> None:
    with pytest.raises((TypeError, ValueError)):
        MODULE.parse_vmfl036(row)


@pytest.mark.parametrize(
    "output",
    [
        "MODEL CG rel_error=1e999 reference=0",
        "MODEL CG rel_error=-1 reference=0",
        "MODEL CG rel_error=0 reference=",
        "MODEL CG rel_error=0 reference=exact trailing junk",
        "MODEL CG rel_error=0 reference=0\nMODEL CG rel_error=0 reference=0",
    ],
)
def test_parse_model_results_rejects_malformed_rows(output: str) -> None:
    with pytest.raises((TypeError, ValueError)):
        MODULE.parse_model_results(output)


def test_latex_escape_neutralises_controls_and_angle_brackets() -> None:
    escaped = MODULE.latex_escape("a<b>|c\x01\x7f")
    assert "<" not in escaped
    assert ">" not in escaped
    assert "|" not in escaped
    assert "\x01" not in escaped
    assert "\x7f" not in escaped


def _fake_executable(path: Path, body: str) -> Path:
    path.write_text("#!/bin/sh\n" + body, encoding="utf-8")
    path.chmod(0o755)
    return path


def test_run_test_rejects_symlink_executable_and_replaces_log_symlink(
    tmp_path: Path,
) -> None:
    build = tmp_path / "build"
    build.mkdir()
    (build / "CTestTestfile.cmake").write_text("", encoding="utf-8")
    exe = build / "test_fake"
    exe.symlink_to("/bin/true")
    victim = tmp_path / "victim.log"
    victim.write_text("keep\n", encoding="utf-8")
    log = tmp_path / "out.log"
    log.symlink_to(victim)

    rc, _output = MODULE.run_test(exe, log)

    assert rc != 0
    assert victim.read_text(encoding="utf-8") == "keep\n"
    assert not log.is_symlink()


def test_run_test_bounds_output_and_invalid_utf8(tmp_path: Path, monkeypatch) -> None:
    build = tmp_path / "build"
    build.mkdir()
    (build / "CTestTestfile.cmake").write_text("", encoding="utf-8")
    monkeypatch.setattr(MODULE, "MAX_SUBPROCESS_BYTES", 1024, raising=False)
    exe = _fake_executable(
        build / "test_fake",
        "python3 -c \"import sys; sys.stdout.buffer.write(b'x' * 100000)\"\n",
    )
    rc, output = MODULE.run_test(exe, tmp_path / "big.log")
    assert rc != 0
    assert len(output.encode("utf-8")) < 10000

    exe = _fake_executable(
        build / "test_fake2",
        "python3 -c \"import sys; sys.stdout.buffer.write(b'\\xff\\xfe')\"\n",
    )
    rc, _output = MODULE.run_test(exe, tmp_path / "bad.log")
    assert rc != 0


def test_run_test_timeout_is_a_failure_not_a_hang(tmp_path: Path, monkeypatch) -> None:
    build = tmp_path / "build"
    build.mkdir()
    (build / "CTestTestfile.cmake").write_text("", encoding="utf-8")
    monkeypatch.setattr(MODULE, "TEST_TIMEOUT_SECONDS", 1, raising=False)
    exe = _fake_executable(build / "test_slow", "sleep 5\n")
    rc, _output = MODULE.run_test(exe, tmp_path / "slow.log")
    assert rc != 0


def _run_cli(tmp_path: Path, *args: str) -> subprocess.CompletedProcess:
    return subprocess.run(
        [sys.executable, str(ROOT / "scripts" / "validation_report.py"), *args],
        capture_output=True,
        text=True,
        timeout=30,
        check=False,
        cwd=tmp_path,
    )


def test_cli_is_strict_and_never_tracebacks(tmp_path: Path) -> None:
    for args in (
        ("--build", "x"),
        ("--build-dir", "a", "--build-dir", "b"),
        ("--build-dir", ""),
        ("--matrix", str(tmp_path / "missing.md")),
    ):
        proc = _run_cli(tmp_path, *args)
        assert proc.returncode == 2, (args, proc.stdout, proc.stderr)
        assert "Traceback" not in proc.stderr


def test_main_forged_ghia_log_cannot_pass_gate(tmp_path: Path, monkeypatch) -> None:
    build = tmp_path / "build"
    build.mkdir()
    (build / "CTestTestfile.cmake").write_text("", encoding="utf-8")
    for name in MODULE.VALIDATION_EXECUTABLES:
        _fake_executable(build / name, "exit 0\n")
    _fake_executable(
        build / "test_fluent_vmfl_reference",
        "echo 'FLUENT_VMFL_REFERENCE: PASS'\n",
    )
    model_lines = "".join(
        f"echo 'MODEL {name} error=0 reference=exact'\n"
        for name in [
            "CG",
            "BICGSTAB",
            "GMRES",
            "PRECONDITIONERS",
            "REDUCTIONS",
            "TVD_LIMITER",
            "ADAPTIVE_CFL",
            "PSEUDO_CFL",
            "LOW_STORAGE_RK",
            "LOCAL_TIMESTEP",
            "RUSANOV",
            "LOW_MACH",
            "SPALART_ALLMARAS",
            "BOUSSINESQ",
            "TRANSPORT",
            "SOURCE_LINEARIZATION",
            "RADIATION",
            "RADIATION_SELECTOR",
            "M1_M2_CLOSURES",
            "THERMAL_CHT",
        ]
    )
    _fake_executable(build / "test_numerical_model_verification", model_lines)
    matrix = _matrix(tmp_path)
    ghia_log = tmp_path / "ghia.log"
    ghia_log.write_text(GHIA_ROW + "\nGHIA_CAVITY_VALIDATION: PASS\n", encoding="utf-8")
    fake_bin = tmp_path / "bin"
    fake_bin.mkdir()
    _fake_executable(
        fake_bin / "latexmk",
        "printf '%%PDF-fake\\n' > cfdx_validation_report.pdf\n",
    )
    monkeypatch.setenv("PATH", f"{fake_bin}:{os.environ['PATH']}")
    output = tmp_path / "out"
    output.mkdir()
    victim = tmp_path / "victim.json"
    victim.write_text("keep\n", encoding="utf-8")
    (output / "results.json").symlink_to(victim)
    (output / "cfdx_validation_report.pdf").write_text("stale", encoding="utf-8")

    rc = MODULE.main(
        [
            "--build-dir",
            str(build),
            "--output-dir",
            str(output),
            "--matrix",
            str(matrix),
            "--ghia-log",
            str(ghia_log),
        ]
    )

    # A single Ghia row is not the full campaign: the gate must fail even
    # though every executable exits zero and the log claims PASS.
    assert rc == 1
    assert victim.read_text(encoding="utf-8") == "keep\n"
    payload = json.loads((output / "results.json").read_text(encoding="utf-8"))
    assert payload["validation_gate"]["status"] == "FAIL"
    assert stat.S_ISREG((output / "cfdx_validation_report.pdf").lstat().st_mode)
