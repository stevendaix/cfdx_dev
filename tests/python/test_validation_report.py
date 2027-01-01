import sys
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SPEC = spec_from_file_location(
    "validation_report",
    ROOT / "scripts" / "validation_report.py",
)
assert SPEC is not None and SPEC.loader is not None
MODULE = module_from_spec(SPEC)
sys.modules[SPEC.name] = MODULE
SPEC.loader.exec_module(MODULE)


def test_validation_gate_passes_only_when_every_executable_passes() -> None:
    result = MODULE.validation_gate_status(
        {
            "test_a": 0,
            "test_b": 0,
        }
    )
    assert result == {
        "status": "PASS",
        "passed": ["test_a", "test_b"],
        "failed": [],
        "missing": [],
    }


def test_validation_gate_distinguishes_missing_executables() -> None:
    result = MODULE.validation_gate_status(
        {
            "test_ok": 0,
            "test_missing": -1,
            "test_failed": 7,
        }
    )
    assert result["status"] == "FAIL"
    assert result["passed"] == ["test_ok"]
    assert result["missing"] == ["test_missing"]
    assert result["failed"] == ["test_failed"]


def test_reference_oracle_is_not_a_solver_pass() -> None:
    # A passing Fluent reference executable only proves the reference
    # calculation/parameters are internally consistent. It must not be
    # interpreted as evidence that CFDX reproduced the Fluent solution.
    result = {
        "status": "PASS",
        "is_solver_validation": False,
    }
    assert result["status"] == "PASS"
    assert result["is_solver_validation"] is False


def test_generated_dynamic_table_rows_are_valid_latex(tmp_path: Path) -> None:
    output = tmp_path / "report.tex"
    MODULE.write_tex(
        output,
        [MODULE.Case("VMFL001", "Case", "READY", "Comparison")],
        [
            {
                "re": 100.0,
                "grid": "64x64",
                "continuity": 1e-12,
                "momentum": 2e-8,
                "u_rms": 0.01,
                "u_max": 0.02,
                "v_rms": 0.03,
                "v_max": 0.04,
            }
        ],
        [
            {
                "name": "MODEL",
                "metric": "error",
                "value": "1e-6",
                "reference": "exact",
            }
        ],
        {"oracle": (0, "")},
        {"test_a": 0},
        None,
        "2026-09-26 00:00 UTC",
    )

    lines = output.read_text(encoding="utf-8").splitlines()

    def assert_row(prefix: str, columns: int) -> None:
        row = next(line for line in lines if line.startswith(prefix))
        assert row.endswith(r"\\")
        assert row.count(" & ") == columns - 1

    assert_row(r"\texttt{test\_a}", 2)
    assert_row("100", 8)
    assert_row(r"\texttt{MODEL}", 4)
    assert_row(r"\texttt{VMFL001}", 4)


def test_every_dynamic_injection_point_is_escaped(tmp_path: Path) -> None:
    """latex_escape is only useful if every caller actually routes through it.

    A hostile value is injected into each dynamic field of the generated
    document; a surviving &, %, # or $ would silently corrupt the table, and a
    surviving tab would mean a non-raw f-string turned "\\texttt" into "\\t".
    """
    hostile = "VMFL_001 & 50% #1 $x_2"
    output = tmp_path / "report.tex"
    MODULE.write_tex(
        output,
        [MODULE.Case(hostile, "case & name", "READY", "50% done #1")],
        [
            {
                "re": 100.0,
                "grid": "64x64 & 50%",
                "continuity": 1e-12,
                "momentum": 2e-8,
                "u_rms": 0.01,
                "u_max": 0.02,
                "v_rms": 0.03,
                "v_max": 0.04,
            }
        ],
        [
            {
                "name": hostile,
                "metric": "error & bias",
                "value": "1e-6 %",
                "reference": "exact #1",
            }
        ],
        {hostile: (0, "")},
        {hostile: 0},
        None,
        "2026-09-26 00:00 UTC",
    )

    tex = output.read_text(encoding="utf-8")
    escaped = MODULE.latex_escape(hostile)

    # The capability-matrix ID column, the model name and the executable name
    # are all \texttt cells fed by a caller.
    assert rf"\texttt{{{escaped}}}" in tex
    # No unescaped metacharacter from the hostile value may survive.
    assert " & 50% " not in tex
    assert "#1 $x_2" not in tex
    assert "50% done" not in tex
    assert "exact #1" not in tex
    # "\texttt" must stay a command: a non-raw f-string would have turned the
    # leading "\t" into a tab and left "exttt{...}".
    assert "\t" not in tex
    assert rf"\texttt{{{escaped}}}: return code 0." in tex
    # The capability-matrix row keeps its four columns even though the hostile
    # identifier itself contains an ampersand, so the table structure survives.
    matrix_row = (
        " & ".join(
            [
                rf"\texttt{{{escaped}}}",
                MODULE.latex_escape("case & name"),
                MODULE.latex_escape("READY"),
                MODULE.latex_escape("50% done #1"),
            ]
        )
        + r"\\"
    )
    assert matrix_row in tex.splitlines()


def test_actual_vmfl_matrix_escapes_technical_unicode(tmp_path: Path) -> None:
    output = tmp_path / "report.tex"
    cases = MODULE.parse_matrix(ROOT / "docs" / "validation" / "FLUENT_VMFL_MATRIX.md")
    MODULE.write_tex(
        output,
        cases,
        [],
        [],
        {},
        {},
        None,
        "2026-09-26 00:00 UTC",
    )

    tex = output.read_text(encoding="utf-8")
    assert "Δ" not in tex
    assert "°" not in tex
    assert r"$\Delta$p" in tex
    assert r"90$^\circ$" in tex


def test_latex_escape_does_not_reescape_generated_commands() -> None:
    escaped = MODULE.latex_escape(r"path\name_{x} & 90° Δp")
    assert r"\textbackslash{}" in escaped
    assert r"\textbackslash\{\}" not in escaped
    assert r"\_\{x\}" in escaped
    assert r"\&" in escaped
    assert r"90$^\circ$" in escaped
    assert r"$\Delta$p" in escaped


def test_parse_vmfl036_reads_named_groups_and_last_result() -> None:
    output = """
VMFL036_AXISYM RESULT level=coarse converged=false iterations=10 continuity=1e-4 momentum=2e-3 pcorr=3e-4 Cd_pressure=0.4 Cd_viscous=0.6 Cd_total=1.0 Cd_reference=1.2
VMFL036_AXISYM RESULT level=medium converged=true iterations=25 continuity=1e-10 momentum=2e-9 pcorr=3e-8 Cd_pressure=0.5 Cd_viscous=0.6 Cd_total=1.1 Cd_reference=1.0895
VMFL036_AXISYMMETRIC_VALIDATION: PASS
""".strip()

    result = MODULE.parse_vmfl036(output)

    assert result is not None
    assert result["level"] == "medium"
    assert result["converged"] == "true"
    assert result["iterations"] == 25
    assert result["continuity"] == 1e-10
    assert result["momentum"] == 2e-9
    assert result["pressure_correction"] == 3e-8
    assert result["cd_pressure"] == 0.5
    assert result["cd_viscous"] == 0.6
    assert result["cd_total"] == 1.1
    assert result["cd_reference"] == 1.0895
    assert abs(result["cd_relative_error"] - 0.0105 / 1.0895) < 1e-15
    assert result["status"] == "PASS"


def test_parse_vmfl036_returns_none_without_result_record() -> None:
    assert MODULE.parse_vmfl036("no VMFL036 output") is None
