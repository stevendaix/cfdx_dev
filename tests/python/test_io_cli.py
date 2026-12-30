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


def test_non_ascii_and_control_input_is_displayed_safely(
    capsys: pytest.CaptureFixture[str],
) -> None:
    # A non-ASCII path used to crash _display (utf-8 bytes decoded as
    # ascii) and abort a valid conversion; ESC/newline in user input
    # reached the terminal raw and could spoof a success line.
    assert cli.main(["café"]) == 1
    assert cli.main(["\x1b[2Jfake\nConversion completed successfully"]) == 1
    out = capsys.readouterr().out
    assert "\x1b" not in out
    assert "\nConversion completed successfully" not in out
    assert "caf" in out


def test_hostile_argument_types_are_rejected_not_crashing() -> None:
    class EvilStr(str):
        def startswith(self, *args: object, **kwargs: object) -> bool:
            raise RuntimeError("boom")

    class EqStr(str):
        def __eq__(self, other: object) -> bool:
            return True

        __hash__ = str.__hash__  # type: ignore[assignment]

    class FlipList(list):  # type: ignore[type-arg]
        calls = 0

        def __iter__(self):  # type: ignore[no-untyped-def]
            FlipList.calls += 1
            if FlipList.calls == 1:
                return iter(["convert", "case"])
            return iter([123, None])

    assert cli.main(["convert", EvilStr("case")]) == 1
    assert cli.main([EqStr("bogus")]) == 1
    assert cli.main(FlipList()) == 1
    assert cli.main(["x" * 5000]) == 1
    assert cli.main(["convert", "case"] + ["--results"] * 200) == 1


def _fake_gap(**overrides: object) -> SimpleNamespace:
    values: dict[str, object] = {
        "has_blocking": lambda: False,
        "n_supported": lambda: 0,
        "n_approximated": lambda: 0,
        "n_unsupported_nonblocking": lambda: 0,
        "n_unsupported_blocking": lambda: 0,
    }
    values.update(overrides)
    return SimpleNamespace(**values)


def test_corrupt_conversion_result_is_an_error_not_a_traceback(
    monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    def fake_convert(case_path, output_path=None, solver=None, include_results=False):
        return SimpleNamespace(
            gap_report=_fake_gap(n_supported=lambda: "lots"),
            mesh={"points": "abc"},
            field_data_source="src",
            scalar_fields=None,
            vec_fields=[],
        )

    monkeypatch.setattr(cli, "convert", fake_convert)
    assert cli.main(["convert", "case", "--solver", "su2"]) == 1
    out = capsys.readouterr().out
    assert "Conversion completed successfully" not in out
    assert "Mesh: 3 vertices" not in out


def test_corrupt_adapter_list_is_an_error_not_a_traceback(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    monkeypatch.setattr(cli, "get_available_adapters", lambda: "su2")
    assert cli.main(["list-adapters"]) == 1
    monkeypatch.setattr(cli, "get_available_adapters", lambda: None)
    assert cli.main(["list-adapters"]) == 1
