"""Read-only cross-case qualification snapshot, with explicit provenance limits.

Example:
  PYTHONPATH=src/cfdx/python python scripts/cfdx_qualification_status.py --status DIAGNOSTIC
"""

from __future__ import annotations

import argparse
import json
import os
import stat
import sys
from pathlib import Path

# This script is also usable from an uninstalled source checkout.
_PACKAGE_ROOT = Path(__file__).resolve().parents[1] / "src/cfdx/python"
# The repository also has scripts/cfdx.py; it would shadow the package when
# the source directory is present on PYTHONPATH but ordered after scripts/.
if str(_PACKAGE_ROOT) in sys.path:
    sys.path.remove(str(_PACKAGE_ROOT))
sys.path.insert(0, str(_PACKAGE_ROOT))

from cfdx.qualification_center import (
    STATUSES,
    discover_qualification_registry,
    read_qualification_registry,
)


def _safe_text(text: str) -> str:
    """Escape terminal controls so a path or token cannot forge output lines."""
    return "".join(
        char
        if char in "\t" or (ord(char) >= 0x20 and ord(char) != 0x7F)
        else f"\\x{ord(char):02x}"
        for char in text
    )


class _Parser(argparse.ArgumentParser):
    def error(self, message: str) -> None:
        super().error(_safe_text(message))


class _NoDuplicate(argparse.Action):
    def __call__(self, parser, namespace, values, option_string=None):
        if getattr(namespace, self.dest, None) is not None:
            parser.error(f"duplicate option {option_string}")
        if not values:
            parser.error(f"empty value for {option_string}")
        setattr(namespace, self.dest, values)


def _reconfigure_utf8() -> None:
    for stream in (sys.stdout, sys.stderr):
        encoding = getattr(stream, "encoding", None)
        if encoding and encoding.lower().replace("_", "-") in ("utf-8", "utf8"):
            continue
        reconfigure = getattr(stream, "reconfigure", None)
        if reconfigure is None:
            continue
        try:
            reconfigure(encoding="utf-8")
        except (OSError, ValueError):
            continue


def _display_path(path: Path) -> str:
    text = str(path)
    return text if _safe_text(text) == text else json.dumps(text, ensure_ascii=False)


def main(argv: list[str] | None = None) -> int:
    _reconfigure_utf8()
    if argv is not None and (
        type(argv) is not list or not all(type(item) is str for item in argv)
    ):
        print("error: invalid argument list", file=sys.stderr)
        return 2
    parser = _Parser(description=__doc__, allow_abbrev=False)
    parser.add_argument(
        "--registry", action=_NoDuplicate, help="registry JSON to inspect"
    )
    parser.add_argument("--status", action=_NoDuplicate, choices=STATUSES)
    parser.add_argument("--domain", action=_NoDuplicate, help="exact domain filter")
    parser.add_argument(
        "--query", action=_NoDuplicate, help="case-insensitive ID/name search"
    )
    parser.add_argument("--format", action=_NoDuplicate, choices=("table", "json"))
    args = parser.parse_args(argv)
    if args.registry is not None:
        source: Path | None = Path(args.registry)
    else:
        try:
            source = discover_qualification_registry()
        except (OSError, RuntimeError, ValueError, UnicodeError) as exc:
            parser.exit(
                2,
                f"qualification registry discovery failed: {_safe_text(str(exc))}\n",
            )
    if source is None:
        parser.error("qualification registry not found; pass --registry")
    try:
        info = source.stat()
    except (OSError, ValueError) as exc:
        parser.exit(2, f"qualification registry rejected: {_safe_text(str(exc))}\n")
    if not stat.S_ISREG(info.st_mode):
        parser.exit(
            2,
            "qualification registry rejected: "
            f"{_display_path(source)} is not a regular file\n",
        )
    try:
        registry = read_qualification_registry(source)
    except (OSError, RuntimeError, ValueError, UnicodeError) as exc:
        parser.exit(2, f"qualification registry rejected: {_safe_text(str(exc))}\n")
    cases = registry.filter(
        args.query or "", domain=args.domain or "", status=args.status or ""
    )
    if (args.format or "table") == "json":
        output = {
            "source": str(registry.source),
            "campaign": registry.campaign,
            "status_semantics": "declarations_only_not_certified_on_current_head",
            "total_cases": len(registry.cases),
            "counts": registry.counts(),
            "filtered_cases": [
                {
                    "id": case.id,
                    "case": case.name,
                    "domain": case.domain,
                    "declared_status": case.status,
                    "head_evidence": "unverified",
                }
                for case in cases
            ],
        }
        text = json.dumps(output, ensure_ascii=False, indent=2)
    else:
        lines = [
            f"CFDX Qualification Center — {len(cases)}/{len(registry.cases)} cases",
            "Registry declarations ONLY; current-HEAD evidence is NOT verified.",
            f"Registry: {_display_path(registry.source)}",
            "  ".join(f"{name}={count}" for name, count in registry.counts().items()),
        ]
        lines.extend(
            f"  {case.id:<32} {case.status:<12} {case.domain} — {case.name}"
            for case in cases
        )
        text = "\n".join(lines)
    try:
        print(text)
        sys.stdout.flush()
    except BrokenPipeError:
        try:
            devnull = os.open(os.devnull, os.O_WRONLY)
            os.dup2(devnull, sys.stdout.fileno())
        except (OSError, ValueError):
            pass
        return 1
    except (OSError, UnicodeError) as exc:
        print(
            f"error: cannot write output: {_safe_text(str(exc))}",
            file=sys.stderr,
        )
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
