"""CFDX I/O converter CLI.

Usage:
    cfdx-io convert <case_path> [--output DIR] [--solver NAME] [--results]
    cfdx-io list-adapters
"""

from __future__ import annotations

import sys
import unicodedata
from pathlib import Path

from cfdx.io.pipeline import convert, detect_adapter, get_available_adapters

_USAGE = (
    "Usage: cfdx-io convert <case_path> "
    "[--output DIR] [--solver NAME] [--results]\n"
    "       cfdx-io list-adapters"
)

_VALUE_OPTIONS = ("--output", "--solver")


_MAX_ARGS = 64
_MAX_ARG_LENGTH = 4096
_MAX_DISPLAY = 1024
_MAX_COUNT = 100_000


def _display(value: object) -> str:
    """Render user input for the terminal without ever crashing on it.

    Paths coming from ``sys.argv`` may contain surrogateescape
    characters (non-UTF-8 file names); printing them verbatim raises
    ``UnicodeEncodeError`` when stdout is a pipe, which would turn a
    valid conversion into a traceback before it even starts. Control,
    format (bidi/zero-width) and line-separator characters are escaped
    so a crafted path or error cannot clear the terminal or spoof a
    success line, non-ASCII is backslash-escaped (encoding to UTF-8
    first and decoding as ASCII crashed on any accented path), and
    the result is truncated so a huge value cannot flood the output.
    """
    try:
        text = value if type(value) is str else str(value)
    except Exception:  # noqa: BLE001 - display must never crash
        text = f"<{type(value).__name__}>"
    if type(text) is not str:
        text = f"<{type(value).__name__}>"
    truncated = len(text) > _MAX_DISPLAY
    if truncated:
        text = text[:_MAX_DISPLAY]
    escaped = "".join(
        ch
        if unicodedata.category(ch) not in ("Cc", "Cf", "Cs", "Zl", "Zp")
        else f"\\u{ord(ch):04x}"
        if ord(ch) <= 0xFFFF
        else f"\\U{ord(ch):08x}"
        for ch in text
    )
    rendered = escaped.encode("ascii", "backslashreplace").decode("ascii")
    return rendered + "...(truncated)" if truncated else rendered


def _has_control(value: str) -> bool:
    return any(
        unicodedata.category(ch) in ("Cc", "Cf", "Cs", "Zl", "Zp") for ch in value
    )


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
                or (name == "--solver" and (len(value) > 256 or _has_control(value)))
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


def _validated_summary(
    result: object,
) -> tuple[bool, int, int, int, int, int | None, str, int, int] | None:
    """Snapshot the display fields of a conversion result, or ``None``.

    The result comes from adapter code; a corrupt one (string counts,
    ``mesh`` as a string, ``scalar_fields=None``) used to print
    "Conversion completed successfully" and then traceback, or claim
    ``Mesh: 3 vertices`` for ``points="abc"``. Counts are read once so
    a flip-flopping gap report cannot disagree with itself.
    """
    try:
        gap = result.gap_report  # type: ignore[attr-defined]
        has_blocking = gap.has_blocking()
        counts = (
            gap.n_supported(),
            gap.n_approximated(),
            gap.n_unsupported_nonblocking(),
            gap.n_unsupported_blocking(),
        )
        mesh = result.mesh  # type: ignore[attr-defined]
        field_data_source = result.field_data_source  # type: ignore[attr-defined]
        scalar_fields = result.scalar_fields  # type: ignore[attr-defined]
        vec_fields = result.vec_fields  # type: ignore[attr-defined]
    except Exception:  # noqa: BLE001 - corrupt result, not a crash
        return None
    if type(has_blocking) is not bool or any(
        type(count) is not int or not 0 <= count <= _MAX_COUNT for count in counts
    ):
        return None
    if has_blocking != (counts[3] > 0):
        return None
    if type(field_data_source) is not str or any(
        type(fields) is not list or len(fields) > _MAX_COUNT
        for fields in (scalar_fields, vec_fields)
    ):
        return None
    vertices: int | None = None
    if mesh is not None:
        if type(mesh) is not dict:
            return None
        points = mesh.get("points")
        if points is not None:
            shape = getattr(points, "shape", None)
            if (
                type(shape) is tuple
                and shape
                and all(type(dim) is int and dim >= 0 for dim in shape)
            ):
                if len(shape) == 2 and shape[1] == 3:
                    vertices = shape[0]
                elif len(shape) == 1 and shape[0] % 3 == 0:
                    vertices = shape[0] // 3
                else:
                    return None
            elif type(points) in (list, tuple):
                vertices = len(points)
            else:
                return None
    return (
        has_blocking,
        counts[0],
        counts[1],
        counts[2],
        counts[3],
        vertices,
        field_data_source,
        len(scalar_fields),
        len(vec_fields),
    )


def main(argv: list[str] | None = None) -> int:
    if argv is None:
        argv = sys.argv[1:]
    if (
        type(argv) in (list, tuple)
        and len(argv) <= _MAX_ARGS
        and all(type(arg) is str and len(arg) <= _MAX_ARG_LENGTH for arg in argv)
    ):
        args = list(argv)
    else:
        # A bare string would otherwise be read character by
        # character, non-string items crash the parser, and a str
        # subclass can spoof commands via __eq__ or raise from
        # startswith/partition instead of giving a usage error.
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
        if (
            type(adapters) not in (list, tuple)
            or len(adapters) > 1000
            or any(
                type(a) is not str or not a or len(a) > 256 or _has_control(a)
                for a in adapters
            )
        ):
            print("Error: malformed adapter list")
            return 1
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
            if detected is not None and (
                type(detected) is not str
                or not detected
                or len(detected) > 256
                or _has_control(detected)
            ):
                print("Error: malformed detected solver")
                return 1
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

        summary = _validated_summary(result)
        if summary is None:
            print("Error: malformed conversion result")
            return 1
        (
            has_blocking,
            n_supported,
            n_approximated,
            n_unsupported_nonblocking,
            n_unsupported_blocking,
            vertices,
            field_data_source,
            n_scalar_fields,
            n_vec_fields,
        ) = summary

        if has_blocking:
            print("\nConversion BLOCKED due to blocking incompatibilities.")
            print("See gap_analysis.md for details.")
            return 1

        print("\nConversion completed successfully.")
        print(f"  Supported features: {n_supported}")
        print(f"  Approximated: {n_approximated}")
        print(f"  Unsupported (non-blocking): {n_unsupported_nonblocking}")
        print(f"  Blocking issues: {n_unsupported_blocking}")

        if vertices is not None:
            print(f"  Mesh: {vertices} vertices")
        if field_data_source:
            print(f"  Results: {_display(field_data_source)}")
            print(f"  Scalar fields: {n_scalar_fields}")
            print(f"  Vector fields: {n_vec_fields}")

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
