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


def _parse_convert_args(
    args: list[str],
) -> tuple[str, str | None, str | None, bool] | None:
    """Parse ``convert`` arguments strictly.

    Returns ``(case_path, output_path, solver, include_results)``, or
    ``None`` after printing an error. Unknown options, extra positional
    arguments and missing option values are errors: silently ignoring
    them would report success while writing no output (for example a
    mistyped ``--outpu DIR``).
    """
    if len(args) < 2 or args[1].startswith("-"):
        print(_USAGE)
        return None

    case_path = args[1]
    output_path = None
    solver = None
    include_results = False

    i = 2
    while i < len(args):
        arg = args[i]
        if arg == "--results":
            include_results = True
            i += 1
            continue

        name, sep, inline_value = arg.partition("=")
        if name in _VALUE_OPTIONS:
            if sep:
                value = inline_value
                i += 1
            elif i + 1 < len(args) and not args[i + 1].startswith("--"):
                value = args[i + 1]
                i += 2
            else:
                print(f"Error: {name} requires a value")
                print(_USAGE)
                return None
            if not value:
                print(f"Error: {name} requires a non-empty value")
                print(_USAGE)
                return None
            if name == "--output":
                output_path = value
            else:
                solver = value
            continue

        print(f"Error: unexpected argument: {arg}")
        print(_USAGE)
        return None

    return case_path, output_path, solver, include_results


def main(argv: list[str] | None = None) -> int:
    args = argv if argv is not None else sys.argv[1:]

    if not args:
        print(__doc__)
        return 1

    cmd = args[0]

    if cmd in ("-h", "--help", "help"):
        print(__doc__)
        return 0

    if cmd == "list-adapters":
        if len(args) > 1:
            print(f"Error: unexpected argument: {args[1]}")
            print(_USAGE)
            return 1
        adapters = get_available_adapters()
        print("Available solver adapters:")
        for a in adapters:
            print(f"  {a}")
        return 0

    if cmd == "convert":
        if len(args) > 1 and args[1] in ("-h", "--help"):
            print(__doc__)
            return 0
        parsed = _parse_convert_args(args)
        if parsed is None:
            return 1
        case_path, output_path, solver, include_results = parsed

        detected = detect_adapter(case_path) if solver is None else solver
        print(f"Converting: {case_path}")
        print(f"Detected solver: {detected}")

        try:
            result = convert(
                case_path,
                output_path=output_path,
                solver=solver,
                include_results=include_results,
            )
        except (ValueError, OSError) as e:
            print(f"Error: {e}")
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
            print(f"  Results: {result.field_data_source}")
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
                print(f"\nReports written to: {output_path}")
                for name in written:
                    print(f"  - {name}")

        return 0

    print(f"Unknown command: {cmd}")
    print("Commands: convert, list-adapters")
    return 1


if __name__ == "__main__":
    sys.exit(main())
