"""Audit gate for CFDX (constitution technique, Rules of Gold 1 and 2).

Modes
-----
1. --validate-fiches
   Structural validation of every docs/audits/*.md fiche methode:
   numbered sections 1..7 as line-anchored headings, in order, exactly
   once, outside fenced code blocks; an anchored Statut header line; at
   least one DOI/ISBN reference. Numerical-method fiches must
   additionally carry the exact math-section titles (2: formulation
   continue, 3: discretisation Volume Fini, 4: traitement des
   frontieres, 5: pieges connus) as heading prefixes (a free suffix
   after the title is accepted, as in the current fiches). Non-method
   fiches (oracles/benchmark catalogue, reference-code policy) are
   exempt from the math-title check but keep the numbered structure,
   Statut header and DOI/ISBN requirements. Only README.md and
   _FICHE_METHODE_TEMPLATE.md are exempt by name, plus the consolidated
   reports in NON_FICHE_REPORTS; at least one fiche methode must remain
   after those exemptions, and fiches must be regular, non-symlink,
   lowercase-.md files directly under docs/audits/.
2. --changed-files <file-list> [--pr-body <file>]
   Rule of Gold 1: any change under the numerical core must be
   accompanied by a reference to an approved fiche methode in
   docs/audits/ (either a changed fiche in the same PR, or an explicit
   docs/audits/... path mentioned in the PR body). The referenced
   fiche must exist as a regular file in the checked-out tree and be a
   method fiche: a nonexistent, deleted, report, README, template or
   non-method path does not satisfy the rule.

At least one mode is required; --pr-body requires --changed-files.
Exit code 1 on any violation (CI gate). Pure stdlib, Python >= 3.9.
"""

from __future__ import annotations

import argparse
import posixpath
import re
import stat
import sys
from pathlib import Path

# Some fiche headers use a typographic non-breaking space (U+00A0) before
# the colon (evidence header and ISBN lines). Normalise it to a plain
# space before every structural check so both spellings are accepted.
NBSP = chr(0xA0)

# Structural invariant shared by every fiche: sections numbered 1..7.
REQUIRED_NUMBERED_SECTIONS = tuple(f"## {i}." for i in range(1, 8))

# Exact math-contract titles required on numerical-method fiches only.
MATH_SECTION_TITLES = (
    "## 2. Formulation continue",
    "## 3. Discrétisation Volume Fini",
    "## 4. Traitement des frontières",
    "## 5. Pièges connus",
)
# Section 7 title accepts both apostrophe variants (ASCII and typographic).
SECTION7_VARIANTS = (
    "## 7. Statut d'implémentation",
    "## 7. Statut d’implémentation",
)
# Fiches that are not numerical-method contracts (oracles catalogue,
# reference-code policy): exempt from math-title checks, not from structure.
NON_METHOD_FICHES = {
    "07-benchmarks-references.md",
    "08-codes-de-reference.md",
}
# The only non-fiche Markdown files allowed directly under docs/audits/.
# Any other README-like or underscore-prefixed name is validated as a
# fiche, so a draft cannot hide from the gate behind a naming trick.
EXEMPT_NON_FICHES = {
    "README.md",
    "_FICHE_METHODE_TEMPLATE.md",
}

# Consolidated audit dossiers and active tracking registers are reports, not
# numerical-method fiches. They retain historical sections and checklists and
# therefore do not follow the strict 1..7 method-fiche template.
NON_FICHE_REPORTS = {
    "audit_v2.md",
    "turbulence.md",
    # 2026-10-25 consolidated correction/integration dossiers (master 026cb499):
    # review reports without the method-fiche template, same category as
    # audit_v2.md. Excluded from structural fiche validation only.
    "CFDX_CODE_CORRECTIONS_COMPLET_2026-10-25.md",
    "CFDX_CODE_ET_VALIDATION_6_VERROUS_2026-10-25.md",
    "CFDX_etat_integration_et_reste_a_faire_2026-10-25.md",
    # V9 is a campaign/evidence dossier, not a single numerical-method fiche:
    # its sections 1-9 document the multi-Schur qualification contract.
    "50-bfs-multi-schur-qualification-v9.md",
    # V10 extends the same BFS campaign with solver-stage diagnostics and
    # fail-closed physical qualification evidence; it is not a new method.
    "51-bfs-six-schur-production-diagnostics-v10.md",
    # V11/V13/V14 are successive BFS campaign evidence dossiers (A/B runs,
    # certificates and solver-state diagnostics), not standalone method fiches.
    "52-bfs-v11-pression-pcd-sst.md",
    "53-bfs-v13-noyaux-fp-bilateraux-etat-global-sst-paroi.md",
    "54-bfs-v14-deflation-pcd-merite-physique-et-verrou-sst.md",
    # Historical BFS/PCD/SST campaign and integration dossiers (V19-V39).
    # These are evidence reports, not method specifications; actual method
    # fiches remain subject to the full seven-section/DOI contract above.
    "42-pcd-fp-bfs-coupled-matrix-2026-11-08.md",
    "43-amg-pcd-fp-et-bfs-openfoam-v4-2026-11-08.md",
    "49-pcd-fp-bfs-v4-boundaries-2026-11-08.md",
    "55-bfs-sst-equilibrated-refinement-v19.md",
    "55-bfs-v15-pcd-rang-plein-et-certificat-paroi.md",
    "56-bfs-sst-owner-synchronization-v21.md",
    "57-bfs-sst-jfnk-v22.md",
    "58-bfs-sst-block-preconditioning-v23.md",
    "59-bfs-sst-spatial-block-v24.md",
    "60-bfs-sst-physical-log-globalization-v25.md",
    "61-bfs-sst-smooth-globalization-v26.md",
    "61-sst-coupled-ptc-and-openfoam-oracle-v30.md",
    "62-bfs-sst-cauchy-subspace-v27.md",
    "63-bfs-sst-adaptive-trust-v28.md",
    "64-bfs-sst-branch-jacobian-v34.md",
    "CFDX_BFS_V17_SST_WALL_AND_VALIDATION.md",
    "CFDX_BFS_V18_OMEGA_OWNER_AND_CONVERGENCE.md",
    "CFDX_V35_MERGE_AUDIT.md",
    "CFDX_V38_PCD_EXACT_SCHUR.md",
    "CFDX_V39_PCD_ORIENTATION_AND_BFS.md",
}

# Reference detection (DOI prefix or ISBN). Every character class avoids
# backslash escapes ([.] for the dot, [0-9] for digits, etc.) so the
# pattern cannot be damaged again by transport layers that strip raw
# escape characters; matching behaviour is identical to the escaped form.
# A DOI suffix must contain at least one alphanumeric character (a
# punctuation-only suffix such as "10.1016/." is not a reference), and
# an ISBN must carry exactly 10 or 13 digits (checked in _has_reference;
# checksums are not verified, some fiches carry ISBN typos).
DOI_PATTERN = re.compile(
    r"(?<![0-9A-Za-z])10[.][0-9]{4,9}/"
    r"(?=[0-9A-Za-z._()/-]*[0-9A-Za-z])[0-9A-Za-z._()/-]+"
)
ISBN_PATTERN = re.compile(r"ISBN[s: ]*[-0-9][0-9 -]{8,16}", re.IGNORECASE)
REF_PATTERN = DOI_PATTERN
NUMERIC_PREFIXES = (
    "src/cfdx/core/numerics/",
    "src/cfdx/core/linalg/",
    "src/cfdx/physics/",
)
NUMERIC_EXTENSIONS = (
    ".h",
    ".hpp",
    ".hxx",
    ".cpp",
    ".cc",
    ".cxx",
    ".c",
    ".cu",
    ".cuh",
    ".inl",
    ".tpp",
)
# Bounded reads: the largest current fiche is under 1 MiB, a GitHub PR
# body is capped at 65536 characters, and a changed-files list is a
# plain path list. Anything larger is not a legitimate producer output.
MAX_FICHE_BYTES = 16 * 1024 * 1024
MAX_CHANGED_BYTES = 16 * 1024 * 1024
MAX_BODY_BYTES = 4 * 1024 * 1024

_NUMBERED_HEADING = re.compile(r"## ([1-7])[.]")
_STATUT_HEADER = re.compile(r"(- )?([*][*])?Statut ?:")
_BODY_FICHE_REF = re.compile(r"docs/audits/([A-Za-z0-9_.–-]+[.]md)(?![A-Za-z0-9_.-])")


def _require_root(root: object) -> Path:
    if not isinstance(root, (str, Path)):
        raise TypeError("root must be a str or Path")
    return Path(root)


def _read_bounded(path: Path, limit: int) -> str:
    """Read a regular, non-symlink UTF-8 file with a hard size bound.

    Raises ValueError with a gate-readable message on any problem, so a
    FIFO, symlink, directory or oversized input fails closed instead
    of hanging or crashing the gate.
    """
    try:
        info = path.lstat()
    except OSError as exc:
        raise ValueError(f"cannot read {path}: {exc.strerror or exc}") from exc
    if stat.S_ISLNK(info.st_mode) or not stat.S_ISREG(info.st_mode):
        raise ValueError(f"{path} is not a regular file")
    if info.st_size > limit:
        raise ValueError(f"{path} exceeds the {limit}-byte limit")
    try:
        raw = path.read_bytes()
    except OSError as exc:
        raise ValueError(f"cannot read {path}: {exc.strerror or exc}") from exc
    if len(raw) > limit:
        raise ValueError(f"{path} exceeds the {limit}-byte limit")
    try:
        return raw.decode("utf-8-sig")
    except UnicodeDecodeError as exc:
        raise ValueError(f"{path} is not valid UTF-8") from exc


def _content_lines(text: str) -> list[str]:
    """Lines outside fenced code blocks (``` or ~~~ fences)."""
    lines: list[str] = []
    in_fence = False
    for line in text.splitlines():
        if line.startswith(("```", "~~~")):
            in_fence = not in_fence
            continue
        if not in_fence:
            lines.append(line)
    return lines


def _has_reference(text: str) -> bool:
    if DOI_PATTERN.search(text):
        return True
    for match in ISBN_PATTERN.finditer(text):
        # Count only the identifier part after the ISBN label.
        identifier = re.sub(r"^ISBN[s: ]*", "", match.group(0), flags=re.IGNORECASE)
        digits = [c for c in identifier if c.isdigit() or c in "Xx"]
        if len(digits) in (10, 13):
            return True
    return False


def validate_fiches(root: Path) -> list[str]:
    root = _require_root(root)
    errors: list[str] = []
    audit_dir = root / "docs" / "audits"
    for component in (root / "docs", audit_dir):
        if component.is_symlink():
            return [f"{component} is a symlink, not a directory in the repository"]
    if not audit_dir.is_dir():
        return ["docs/audits contains no fiche methode"]
    validated = 0
    for entry in sorted(audit_dir.iterdir(), key=lambda p: p.name):
        if entry.is_dir() and not entry.is_symlink():
            for nested in sorted(entry.rglob("*")):
                if nested.name.lower().endswith(".md"):
                    errors.append(
                        f"{nested.relative_to(root)}: fiche methode files must "
                        "live directly under docs/audits/"
                    )
            continue
        if not entry.name.lower().endswith(".md"):
            continue
        if not entry.name.endswith(".md"):
            errors.append(f"{entry.name}: fiche files must use a lowercase .md name")
            continue
        if entry.name in EXEMPT_NON_FICHES or entry.name in NON_FICHE_REPORTS:
            continue
        validated += 1
        try:
            text = _read_bounded(entry, MAX_FICHE_BYTES).replace(NBSP, " ")
        except ValueError as exc:
            errors.append(f"{entry.name}: {exc}")
            continue
        lines = _content_lines(text)
        numbered = [
            int(match.group(1))
            for line in lines
            if (match := _NUMBERED_HEADING.match(line))
        ]
        for section in REQUIRED_NUMBERED_SECTIONS:
            if int(section[3]) not in numbered:
                errors.append(f"{entry.name}: missing numbered section '{section}'")
        if numbered != list(range(1, 8)) and all(n in numbered for n in range(1, 8)):
            errors.append(
                f"{entry.name}: numbered sections 1..7 must appear exactly "
                f"once, in order (found {numbered})"
            )
        if entry.name not in NON_METHOD_FICHES:
            for title in MATH_SECTION_TITLES:
                if not any(line.startswith(title) for line in lines):
                    errors.append(f"{entry.name}: missing math section '{title}'")
        if not any(
            line.startswith(variant) for line in lines for variant in SECTION7_VARIANTS
        ):
            errors.append(f"{entry.name}: missing section 7 'Statut d'implémentation'")
        if not _has_reference(text):
            errors.append(
                f"{entry.name}: no DOI or ISBN reference found (Rule of Gold 1)"
            )
        if not any(_STATUT_HEADER.match(line) for line in lines):
            errors.append(f"{entry.name}: missing evidence header 'Statut'")
    if validated == 0:
        errors.append("docs/audits contains no fiche methode")
    return errors


def _is_approved_fiche(root: Path, name: str) -> bool:
    """True when docs/audits/<name> is an existing method fiche."""
    if (
        not name.endswith(".md")
        or "/" in name
        or name in EXEMPT_NON_FICHES
        or name in NON_METHOD_FICHES
        or name in NON_FICHE_REPORTS
    ):
        return False
    fiche = root / "docs" / "audits" / name
    try:
        info = fiche.lstat()
    except OSError:
        return False
    return stat.S_ISREG(info.st_mode) and not stat.S_ISLNK(info.st_mode)


def _normalise_changed_path(path: str) -> str:
    """Normalise one git-diff path: unquote, then collapse ./ and ../."""
    path = path.strip()
    if len(path) >= 2 and path.startswith('"') and path.endswith('"'):
        # git quotes paths containing special characters (core.quotepath)
        # with C-style octal escapes, e.g. "src/.../caf\303\251.h".
        raw = path[1:-1].encode("utf-8", "surrogateescape")
        decoded = re.sub(
            rb"\\([0-7]{3})",
            lambda m: bytes([int(m.group(1), 8)]),
            raw,
        )
        decoded = decoded.replace(b'\\"', b'"').replace(b"\\\\", b"\\")
        path = decoded.decode("utf-8", "surrogateescape")
    return posixpath.normpath(path)


def check_audit_gate(root: Path, changed: list[str], body: str) -> list[str]:
    root = _require_root(root)
    if isinstance(changed, (str, bytes)) or not isinstance(changed, (list, tuple)):
        raise TypeError("changed must be a list of paths")
    if not all(isinstance(c, str) for c in changed):
        raise TypeError("changed must be a list of paths")
    if not isinstance(body, str):
        raise TypeError("body must be a string")
    errors: list[str] = []
    normalised = [_normalise_changed_path(c) for c in changed if c.strip()]
    numeric = [
        c
        for c in normalised
        if c.startswith(NUMERIC_PREFIXES) and c.lower().endswith(NUMERIC_EXTENSIONS)
    ]
    if not numeric:
        return errors
    changed_fiches = [
        c[len("docs/audits/") :]
        for c in normalised
        if c.startswith("docs/audits/")
        and _is_approved_fiche(root, c[len("docs/audits/") :])
    ]
    body_fiches = [
        name for name in _BODY_FICHE_REF.findall(body) if _is_approved_fiche(root, name)
    ]
    if not changed_fiches and not body_fiches:
        errors.append(
            "Rule of Gold 1 violation: this PR modifies the numerical core ("
            + ", ".join(numeric[:3])
            + (" ..." if len(numeric) > 3 else "")
            + ") but references no fiche methode in docs/audits/. "
            "Add or update a fiche, or link an approved one in the PR description."
        )
    return errors


class _OnceAction(argparse.Action):
    """argparse action that rejects a repeated option instead of
    silently keeping the last value."""

    def __call__(self, parser, namespace, values, option_string=None):
        if getattr(namespace, self.dest + "_seen", False):
            parser.error(f"option {option_string} given more than once")
        setattr(namespace, self.dest + "_seen", True)
        if self.nargs == 0:
            setattr(namespace, self.dest, True)
        else:
            setattr(namespace, self.dest, values)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="CFDX audit gate", allow_abbrev=False)
    parser.add_argument(
        "--root", default=".", action=_OnceAction, help="repository root"
    )
    parser.add_argument("--validate-fiches", action=_OnceAction, nargs=0, default=False)
    parser.add_argument(
        "--changed-files",
        action=_OnceAction,
        help="file containing one changed path per line",
    )
    parser.add_argument(
        "--pr-body", action=_OnceAction, help="file containing the PR description"
    )
    args = parser.parse_args(argv)

    if not args.validate_fiches and not args.changed_files:
        parser.error("no mode selected: pass --validate-fiches and/or --changed-files")
    if args.pr_body and not args.changed_files:
        parser.error("--pr-body requires --changed-files")

    root = Path(args.root)
    errors: list[str] = []

    if args.validate_fiches:
        errors.extend(validate_fiches(root))

    if args.changed_files:
        try:
            raw_changed = _read_bounded(Path(args.changed_files), MAX_CHANGED_BYTES)
            body = (
                _read_bounded(Path(args.pr_body), MAX_BODY_BYTES)
                if args.pr_body
                else ""
            )
        except ValueError as exc:
            errors.append(str(exc))
        else:
            changed = [
                line.strip() for line in raw_changed.splitlines() if line.strip()
            ]
            errors.extend(check_audit_gate(root, changed, body))

    if errors:
        print("AUDIT GATE FAILED")
        for e in errors:
            print("  - " + e)
        return 1
    print("AUDIT GATE PASSED")
    return 0


if __name__ == "__main__":
    sys.exit(main())
