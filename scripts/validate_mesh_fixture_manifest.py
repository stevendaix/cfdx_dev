"""Validate the N10 external mesh-fixture manifest without fetching external data.

The manifest is a provenance claim: every public fixture is pinned to an
immutable upstream commit and path, a fixture becomes mandatory CI only
after its exact bytes, SHA-256 and redistribution status are independently
verified, and ANSYS VMFL material is proprietary and must never be
redistributed. A validator that accepts an empty manifest, a version
mentioned in a comment, a mandatory fixture on a source whose license is
still pending, or the proprietary source under a renamed id would let the
manifest assert provenance it does not document. The input is therefore
read as a bounded snapshot of the deliberately flat schema-v1 subset and
every failure is reported without echoing unvalidated values.
"""

from __future__ import annotations

import os
import re
import stat
import sys
import unicodedata
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
MANIFEST = ROOT / "tests/fixtures/mesh_sources.yaml"
DISPLAY = "tests/fixtures/mesh_sources.yaml"
MAX_MANIFEST_BYTES = 1024 * 1024
MAX_ENTRIES = 1000
MAX_VALUE_CHARACTERS = 512
SOURCE_KEYS = {"id", "project", "repository", "ref", "license_status", "redistribution"}
FIXTURE_KEYS = {
    "id",
    "source",
    "path",
    "sha256",
    "category",
    "intended_test",
    "mandatory_ci",
    "reference_only",
    "acquisition",
    "status",
}
LICENSE_STATUSES = {"verified", "verify", "proprietary"}
REDISTRIBUTIONS = {"verified", "allowed", "pending", "prohibited"}
ACQUISITIONS = {"pinned_raw", "pinned_repository_subtree", "authorized_artifact"}
STATUSES = {"verified_reference", "authorized_external_only"}
PROPRIETARY_SOURCE = "ansys-vmfl"
_BAD_CATEGORIES = frozenset({"Cc", "Cf", "Cs", "Zl", "Zp"})
_ID_RE = re.compile(r"^[a-z0-9][a-z0-9-]*$")
_TOKEN_RE = re.compile(r"^[A-Za-z][A-Za-z0-9_]*$")
_PROJECT_RE = re.compile(r"^[A-Za-z0-9][A-Za-z0-9 .-]*$")
_SHA256_RE = re.compile(r"^[0-9a-f]{64}$")
_HEX40_RE = re.compile(r"^[0-9a-f]{40}$")
_REPOSITORY_RE = re.compile(
    r"^https://(?:github\.com|gitlab(?:\.[a-z0-9-]+)+)"
    r"/[A-Za-z0-9_.-]+/[A-Za-z0-9_.-]+$"
)
_PATH_SEGMENT_RE = re.compile(r"^[A-Za-z0-9][A-Za-z0-9._-]*$")


class ManifestError(ValueError):
    """The manifest cannot be read as the bounded schema-v1 subset."""


def _read_manifest() -> str:
    try:
        descriptor = os.open(MANIFEST, os.O_RDONLY | os.O_NONBLOCK)
    except OSError:
        raise ManifestError(f"missing {DISPLAY}") from None
    try:
        info = os.fstat(descriptor)
        if not stat.S_ISREG(info.st_mode):
            raise ManifestError(f"{DISPLAY} is not a regular file")
        if info.st_size > MAX_MANIFEST_BYTES:
            raise ManifestError(f"{DISPLAY} exceeds the size limit")
        chunks = []
        remaining = MAX_MANIFEST_BYTES + 1
        while remaining > 0:
            chunk = os.read(descriptor, min(65536, remaining))
            if not chunk:
                break
            chunks.append(chunk)
            remaining -= len(chunk)
        after = os.fstat(descriptor)
        if (info.st_size, info.st_mtime_ns, info.st_ino) != (
            after.st_size,
            after.st_mtime_ns,
            after.st_ino,
        ):
            raise ManifestError(f"{DISPLAY} changed while being read")
    except OSError:
        raise ManifestError(f"cannot read {DISPLAY}") from None
    finally:
        os.close(descriptor)
    payload = b"".join(chunks)
    if len(payload) > MAX_MANIFEST_BYTES:
        raise ManifestError(f"{DISPLAY} exceeds the size limit")
    try:
        return payload.decode("utf-8")
    except UnicodeDecodeError:
        raise ManifestError(f"{DISPLAY} is not valid UTF-8") from None


def _clean_value(value: str, lineno: int) -> str:
    if (
        not value
        or len(value) > MAX_VALUE_CHARACTERS
        or value != value.strip()
        or "  " in value
        or " #" in value
        or value[0] in "[]{},&*!|>'\"%@`#"
        or any(unicodedata.category(char) in _BAD_CATEGORIES for char in value)
    ):
        raise ManifestError(f"{DISPLAY}:{lineno}: invalid value")
    return value


def parse_manifest(text: str) -> tuple[list[dict[str, str]], list[dict[str, str]]]:
    """Parse the deliberately flat, schema-v1 manifest conservatively."""
    if not text.endswith("\n") or "\r" in text or "\t" in text:
        raise ManifestError(f"{DISPLAY}: expected LF line endings, no tabs")
    sources: list[dict[str, str]] = []
    fixtures: list[dict[str, str]] = []
    stage = 0  # 0 version, 1 schema, 2 sources header, 3 sources, 4 fixtures
    current: dict[str, str] | None = None
    current_keys: set[str] = set()

    def finish_current() -> None:
        nonlocal current
        if current is None:
            return
        expected = SOURCE_KEYS if stage == 3 else FIXTURE_KEYS
        if set(current) != expected:
            raise ManifestError(f"{DISPLAY}: entry keys must be exactly the schema")
        (sources if stage == 3 else fixtures).append(current)
        current = None

    for lineno, raw in enumerate(text.splitlines(), 1):
        if not raw.strip() or raw.startswith("#"):
            continue
        if stage == 0:
            if raw != "version: 1":
                raise ManifestError(f"{DISPLAY}:{lineno}: expected 'version: 1'")
            stage = 1
            continue
        if stage == 1:
            if raw != "schema: 1":
                raise ManifestError(f"{DISPLAY}:{lineno}: expected 'schema: 1'")
            stage = 2
            continue
        if stage == 2:
            if raw != "sources:":
                raise ManifestError(f"{DISPLAY}:{lineno}: expected 'sources:'")
            stage = 3
            continue
        if raw == "fixtures:" and stage == 3:
            finish_current()
            stage = 4
            continue
        if raw.startswith("  - id: "):
            finish_current()
            entries = sources if stage == 3 else fixtures
            if len(entries) >= MAX_ENTRIES:
                raise ManifestError(f"{DISPLAY}: too many entries")
            current = {"id": _clean_value(raw[len("  - id: ") :], lineno)}
            current_keys = {"id"}
            continue
        if current is None or not raw.startswith("    ") or raw.startswith("     "):
            raise ManifestError(f"{DISPLAY}:{lineno}: unexpected content")
        key, separator, value = raw[4:].partition(": ")
        if not separator or not key or key in current_keys:
            raise ManifestError(f"{DISPLAY}:{lineno}: expected unique 'key: value'")
        current[key] = _clean_value(value, lineno)
        current_keys.add(key)

    if stage != 4:
        raise ManifestError(f"{DISPLAY}: incomplete manifest structure")
    finish_current()
    if not sources or not fixtures:
        raise ManifestError(f"{DISPLAY}: sources and fixtures must be non-empty")
    return sources, fixtures


def _validate(sources: list[dict[str, str]], fixtures: list[dict[str, str]]) -> None:
    source_by_id: dict[str, dict[str, str]] = {}
    for source in sources:
        sid = source["id"]
        if not _ID_RE.fullmatch(sid):
            raise ManifestError(f"{DISPLAY}: invalid source id")
        if sid in source_by_id:
            raise ManifestError(f"{DISPLAY}: duplicate source id {sid}")
        source_by_id[sid] = source
        if not _PROJECT_RE.fullmatch(source["project"]):
            raise ManifestError(f"source {sid}: invalid project")
        if source["license_status"] not in LICENSE_STATUSES:
            raise ManifestError(f"source {sid}: unknown license_status")
        if source["redistribution"] not in REDISTRIBUTIONS:
            raise ManifestError(f"source {sid}: unknown redistribution")
        if sid == PROPRIETARY_SOURCE:
            if (
                not source["project"].lower().startswith("ansys")
                or source["repository"] != "null"
                or source["ref"] != "authorized_artifact_only"
                or source["license_status"] != "proprietary"
                or source["redistribution"] != "prohibited"
            ):
                raise ManifestError(
                    "ANSYS VMFL must remain proprietary, prohibited and "
                    "authorized-artifact only"
                )
        else:
            if (
                "ansys" in sid
                or "vmfl" in sid
                or "ansys" in source["project"].lower()
                or source["license_status"] == "proprietary"
                or source["redistribution"] == "prohibited"
            ):
                raise ManifestError(f"source {sid}: proprietary source renamed")
            if not _REPOSITORY_RE.fullmatch(source["repository"]):
                raise ManifestError(f"source {sid}: unsupported repository URL")
            if not _HEX40_RE.fullmatch(source["ref"]):
                raise ManifestError(
                    f"source {sid}: ref must be an immutable 40-hex commit"
                )
    if PROPRIETARY_SOURCE not in source_by_id:
        raise ManifestError(f"{DISPLAY}: proprietary ANSYS source is missing")

    fixture_ids: set[str] = set()
    source_paths: set[tuple[str, str]] = set()
    for fixture in fixtures:
        fid = fixture["id"]
        if not _ID_RE.fullmatch(fid):
            raise ManifestError(f"{DISPLAY}: invalid fixture id")
        if fid in fixture_ids:
            raise ManifestError(f"{DISPLAY}: duplicate fixture id {fid}")
        fixture_ids.add(fid)
        source = source_by_id.get(fixture["source"])
        if source is None:
            raise ManifestError(f"fixture {fid}: unknown source")
        if (fixture["source"], fixture["path"]) in source_paths:
            raise ManifestError(f"fixture {fid}: duplicate source path")
        source_paths.add((fixture["source"], fixture["path"]))
        segments = fixture["path"].split("/")
        if any(not _PATH_SEGMENT_RE.fullmatch(segment) for segment in segments):
            raise ManifestError(f"fixture {fid}: path must be a clean relative path")
        if not _TOKEN_RE.fullmatch(fixture["category"]):
            raise ManifestError(f"fixture {fid}: invalid category")
        if not _TOKEN_RE.fullmatch(fixture["intended_test"]):
            raise ManifestError(f"fixture {fid}: invalid intended_test")
        for flag in ("mandatory_ci", "reference_only"):
            if fixture[flag] not in {"true", "false"}:
                raise ManifestError(f"fixture {fid}: {flag} must be true or false")
        if fixture["acquisition"] not in ACQUISITIONS:
            raise ManifestError(f"fixture {fid}: unknown acquisition")
        if fixture["status"] not in STATUSES:
            raise ManifestError(f"fixture {fid}: unknown status")
        mandatory = fixture["mandatory_ci"] == "true"
        reference_only = fixture["reference_only"] == "true"
        if mandatory and reference_only:
            raise ManifestError(
                f"fixture {fid}: mandatory_ci=true conflicts with reference_only=true"
            )
        if fixture["source"] == PROPRIETARY_SOURCE:
            if (
                fixture["status"] != "authorized_external_only"
                or fixture["acquisition"] != "authorized_artifact"
                or fixture["sha256"] != "null"
                or mandatory
                or not reference_only
            ):
                raise ManifestError(
                    f"fixture {fid}: proprietary ANSYS material must remain "
                    "reference_only authorized external material"
                )
            continue
        if fixture["status"] != "verified_reference":
            raise ManifestError(f"fixture {fid}: public fixture must be verified")
        if fixture["acquisition"] == "authorized_artifact":
            raise ManifestError(f"fixture {fid}: public fixture must be pinned")
        if not _SHA256_RE.fullmatch(fixture["sha256"]):
            raise ManifestError(
                f"fixture {fid}: verified fixture requires a sha256 digest"
            )
        if source["license_status"] != "verified" or source["redistribution"] not in {
            "verified",
            "allowed",
        }:
            raise ManifestError(
                f"fixture {fid}: verified fixture requires verified license "
                "and redistribution"
            )


def main(argv: list[str] | None = None) -> int:
    if argv:
        print("usage: validate_mesh_fixture_manifest.py", file=sys.stderr)
        return 2
    try:
        sources, fixtures = parse_manifest(_read_manifest())
        _validate(sources, fixtures)
    except ManifestError as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 1
    print(f"OK: {DISPLAY} validated ({len(sources)} sources, {len(fixtures)} fixtures)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
