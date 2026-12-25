"""CFDX I/O converter CLI.

Usage:
    cfdx-io convert <case_path> [--output DIR] [--solver NAME] [--results]
    cfdx-io list-adapters
"""

from __future__ import annotations

import sys
from pathlib import Path

from cfdx.io.pipeline import convert, detect_adapter, get_available_adapters

_USAGE = (
    "Usage: cfdx-io convert <case_path> "
    "[--output DIR] [--solver NAME] [--results]\n"
    "       cfdx-io list-adapters"
)

_VALUE_OPTIONS = ("--output", "--solver")


def _display(value: object) -> str:
    """Render user input for the terminal without ever crashing on it.

    Paths coming from ``sys.argv`` may contain surrogateescape
    characters (non-UTF-8 file names); printing them verbatim raises
    ``UnicodeEncodeError`` when stdout is a pipe, which would turn a
    valid conversion into a traceback before it even starts.
    """
    return str(value).encode("utf-8", "backslashreplace").decode("ascii")


def _has_control(value: str) -> bool:
    return any(ord(ch) < 0x20 or ord(ch) == 0x7F for ch in value)


def _parse_convert_args(
    args: list[str],
) -> tuple[str, str | None, str | None, bool] | None:
    """Parse ``convert`` arguments strictly.

    Returns ``(case_path, output_path, solver, include_results)``, or
    ``None`` after printing an error. Unknown options, extra positional
    arguments, duplicated value options and missing option values are
    errors: silently ignoring them would report success while writing
    no output (for example a mistyped ``--outpu DIR``), and silently
    keeping the last of two ``--output`` values would write reports
    somewhere the user did not finally ask for. ``--`` separates the
    case path from the command so a path starting with a dash stays
    usable.
    """
    rest = args[1:]
    if rest and rest[0] == "--":
        rest = rest[1:]
        if not rest:
            print(_USAGE)
            return None
        case_path = rest[0]
        option_args = rest[1:]
    elif not rest or rest[0].startswith("-"):
        print(_USAGE)
        return None
    else:
        case_path = rest[0]
        option_args = rest[1:]

    if not case_path or "\x00" in case_path:
        print("Error: case_path must be a non-empty path")
        print(_USAGE)
        return None

    output_path = None
    solver = None
    include_results = False
    seen: set[str] = set()

    i = 0
    while i < len(option_args):
        arg = option_args[i]
        if arg == "--results":
            include_results = True
            i += 1
            continue

        name, sep, inline_value = arg.partition("=")
        if name in _VALUE_OPTIONS:
            if name in seen:
                print(f"Error: {name} given more than once")
                print(_USAGE)
                return None
            seen.add(name)
            if sep:
                value = inline_value
                i += 1
            elif i + 1 < len(option_args) and not option_args[i + 1].startswith("--"):
                value = option_args[i + 1]
                i += 2
            else:
                print(f"Error: {name} requires a value")
                print(_USAGE)
                return None
            if name == "--solver":
                value = value.strip()
            if (
                not value
                or "\x00" in value
                or (name == "--solver" and _has_control(value))
            ):
                print(f"Error: {name} requires a non-empty value")
                print(_USAGE)
                return None
            if name == "--output":
                output_path = value
            else:
                solver = value
            continue

        print(f"Error: unexpected argument: {_display(arg)}")
        print(_USAGE)
        return None

    return case_path, output_path, solver, include_results


def main(argv: list[str] | None = None) -> int:
    if argv is None:
        args = sys.argv[1:]
    elif isinstance(argv, (list, tuple)) and all(isinstance(arg, str) for arg in argv):
        args = list(argv)
    else:
        # A bare string would otherwise be read character by
        # character, and non-string items crash the parser with an
        # AttributeError instead of a usage error.
        print("Error: arguments must be a list of strings")
        print(_USAGE)
        return 1

    if not args:
        print(__doc__)
        return 1

    cmd = args[0]

    if cmd in ("-h", "--help", "help"):
        if len(args) > 1:
            print(f"Error: unexpected argument: {_display(args[1])}")
            print(_USAGE)
            return 1
        print(__doc__)
        return 0

    if cmd == "list-adapters":
        if len(args) > 1:
            print(f"Error: unexpected argument: {_display(args[1])}")
            print(_USAGE)
            return 1
        adapters = get_available_adapters()
        print("Available solver adapters:")
        for a in adapters:
            print(f"  {_display(a)}")
        return 0

    if cmd == "convert":
        if len(args) > 1 and args[1] in ("-h", "--help"):
            if len(args) > 2:
                print(f"Error: unexpected argument: {_display(args[2])}")
                print(_USAGE)
                return 1
            print(__doc__)
            return 0
        parsed = _parse_convert_args(args)
        if parsed is None:
            return 1
        case_path, output_path, solver, include_results = parsed

        try:
            detected = detect_adapter(case_path) if solver is None else solver
            print(f"Converting: {_display(case_path)}")
            print(f"Detected solver: {_display(detected)}")
            result = convert(
                case_path,
                output_path=output_path,
                solver=solver,
                include_results=include_results,
            )
        except (ValueError, OSError) as e:
            print(f"Error: {_display(e)}")
            return 1

        if result.gap_report.has_blocking():
            print("\nConversion BLOCKED due to blocking incompatibilities.")
            print("See gap_analysis.md for details.")
            return 1

        print("\nConversion completed successfully.")
        print(f"  Supported features: {result.gap_report.n_supported()}")
        print(f"  Approximated: {result.gap_report.n_approximated()}")
        print(
            f"  Unsupported (non-blocking): {result.gap_report.n_unsupported_nonblocking()}"
        )
        print(f"  Blocking issues: {result.gap_report.n_unsupported_blocking()}")

        if result.mesh:
            points = result.mesh.get("points")
            if points is not None:
                print(f"  Mesh: {len(points)} vertices")
        if result.field_data_source:
            print(f"  Results: {_display(result.field_data_source)}")
            print(f"  Scalar fields: {len(result.scalar_fields)}")
            print(f"  Vector fields: {len(result.vec_fields)}")

        if output_path:
            written = [
                name
                for name in (
                    "gap_analysis.md",
                    "gap_analysis.json",
                    "case_setup.json",
                    "mesh.vtk",
                    "case.cfdx.h5",
                )
                if (Path(output_path) / name).is_file()
            ]
            if written:
                print(f"\nReports written to: {_display(output_path)}")
                for name in written:
                    print(f"  - {name}")

        return 0

    print(f"Unknown command: {_display(cmd)}")
    print("Commands: convert, list-adapters")
    return 1


if __name__ == "__main__":
    sys.exit(main())
