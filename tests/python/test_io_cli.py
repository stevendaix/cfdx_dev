"""Strict argument parsing for the CFDX I/O converter CLI.

Unknown options, extra positional arguments and missing option values
used to be silently ignored, so a mistyped ``--outpu DIR`` reported
success while writing no output.
"""

from __future__ import annotations

from pathlib import Path
from types import SimpleNamespace

import pytest

from cfdx.io import cli

_SU2_MESH = """\
NDIME= 2
NELEM= 1
5 0 1 2 0
NPOIN= 3
0.0 0.0 0
1.0 0.0 1
0.0 1.0 2
NMARK= 0
"""


@pytest.fixture()
def su2_case(tmp_path: Path) -> Path:
    case = tmp_path / "mesh.su2"
    case.write_text(_SU2_MESH, encoding="utf-8")
    return case


@pytest.mark.parametrize(
    "extra_args",
    [
        ["--outpu", "out"],
        ["--bogus"],
        ["extra-positional"],
        ["--output"],
        ["--output="],
        ["--solver"],
        ["--output", "--results"],
    ],
)
def test_convert_rejects_invalid_arguments(
    su2_case: Path, extra_args: list[str], capsys: pytest.CaptureFixture[str]
) -> None:
    assert cli.main(["convert", str(su2_case), *extra_args]) == 1
    assert "Conversion completed successfully" not in capsys.readouterr().out


def test_convert_valid_case_still_succeeds(
    su2_case: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    assert cli.main(["convert", str(su2_case)]) == 0
    out = capsys.readouterr().out
    assert "Conversion completed successfully" in out
    assert "Mesh: 3 vertices" in out


def test_convert_accepts_equals_option_form(
    su2_case: Path, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    captured: dict[str, object] = {}

    def fake_convert(case_path, output_path=None, solver=None, include_results=False):
        captured.update(
            case_path=case_path,
            output_path=output_path,
            solver=solver,
            include_results=include_results,
        )
        gap = SimpleNamespace(
            has_blocking=lambda: False,
            n_supported=lambda: 0,
            n_approximated=lambda: 0,
            n_unsupported_nonblocking=lambda: 0,
            n_unsupported_blocking=lambda: 0,
        )
        return SimpleNamespace(
            gap_report=gap,
            mesh=None,
            field_data_source="",
            scalar_fields=[],
            vec_fields=[],
        )

    monkeypatch.setattr(cli, "convert", fake_convert)
    output = tmp_path / "out"
    rc = cli.main(
        ["convert", str(su2_case), f"--output={output}", "--solver=su2", "--results"]
    )
    assert rc == 0
    assert captured == {
        "case_path": str(su2_case),
        "output_path": str(output),
        "solver": "su2",
        "include_results": True,
    }


def test_convert_output_path_is_a_file_is_an_error_not_a_traceback(
    su2_case: Path, tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    output = tmp_path / "afile"
    output.write_text("not a directory", encoding="utf-8")
    assert cli.main(["convert", str(su2_case), "--output", str(output)]) == 1
    assert "Error:" in capsys.readouterr().out


def test_list_adapters_rejects_extra_arguments() -> None:
    assert cli.main(["list-adapters", "extra"]) == 1
    assert cli.main(["list-adapters"]) == 0


def test_help_is_successful() -> None:
    assert cli.main(["--help"]) == 0
    assert cli.main(["convert", "--help"]) == 0
