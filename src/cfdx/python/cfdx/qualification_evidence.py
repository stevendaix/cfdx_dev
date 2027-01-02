"""Strict CI qualification evidence manifest; registry PASS is never promoted.

Each case has an independent proof record with the exact HEAD, tests and
SHA-256 of source artifacts. Missing or unmatched records remain UNVERIFIED.
"""

from __future__ import annotations

import hashlib
import json
import math
import os
import re
import stat
import unicodedata
from pathlib import Path

from .qualification_center import read_qualification_registry

_SHA = re.compile(r"[0-9a-f]{40}\Z")
_SHA256 = re.compile(r"[0-9a-f]{64}\Z")
_MAX_PROOF_BYTES = 256 * 1024
_MAX_ARTIFACT_BYTES = 512 * 1024 * 1024
_MAX_ARTIFACTS = 1024
_MAX_CHECKS = 1024
_MAX_CHECK_NAME_CHARACTERS = 4096
_MAX_ARTIFACT_NAME_BYTES = 255
# Control/format/surrogate/line-separator characters can forge terminal or
# UI lines and make a visually blank name; they never belong in an
# evidence identifier.
_UNCLEAN_CATEGORIES = frozenset({"Cc", "Cf", "Cs", "Zl", "Zp"})


def _unique_object(pairs):
    """Reject ambiguous duplicate JSON keys rather than trusting the last one."""
    result = {}
    for key, value in pairs:
        if key in result:
            raise ValueError(f"duplicate proof JSON key: {key!r}")
        result[key] = value
    return result


def _reject_constant(value):
    raise ValueError(f"non-finite JSON constant: {value}")


def _finite_nonnegative(value) -> bool:
    if isinstance(value, bool) or not isinstance(value, (float, int)):
        return False
    try:
        converted = float(value)
    except OverflowError:
        return False
    return math.isfinite(converted) and converted >= 0


def _clean_text(value, *, max_characters: int) -> bool:
    return (
        isinstance(value, str)
        and 0 < len(value) <= max_characters
        and value == value.strip()
        and not any(
            unicodedata.category(character) in _UNCLEAN_CATEGORIES
            for character in value
        )
    )


def _artifact_name_ok(value) -> bool:
    if not _clean_text(value, max_characters=_MAX_ARTIFACT_NAME_BYTES):
        return False
    try:
        encoded = value.encode("utf-8")
    except UnicodeEncodeError:
        return False
    return (
        len(encoded) <= _MAX_ARTIFACT_NAME_BYTES
        and value not in {".", ".."}
        and Path(value).name == value
    )


def _signature(info: os.stat_result) -> tuple[int, int, int, int]:
    return int(info.st_dev), int(info.st_ino), int(info.st_size), int(info.st_mtime_ns)


def _open_regular(path: Path, max_bytes: int):
    """Open one regular file without following links or blocking on a FIFO.

    Returns (file object, signature). A symlink, FIFO, directory, device
    or oversized file is rejected from the opened descriptor itself, so
    swapping the path between a check and the open cannot redirect the
    read outside the evidence root or block it.
    """
    flags = os.O_RDONLY | getattr(os, "O_NONBLOCK", 0) | getattr(os, "O_NOFOLLOW", 0)
    descriptor = os.open(path, flags)
    try:
        info = os.fstat(descriptor)
        if not stat.S_ISREG(info.st_mode) or info.st_size > max_bytes:
            raise ValueError("not a bounded regular file")
        return os.fdopen(descriptor, "rb"), _signature(info)
    except BaseException:
        os.close(descriptor)
        raise


def _read_proof(path: Path) -> bytes:
    """Read one bounded proof snapshot; the returned bytes are what is
    validated and hashed, never a second read of a possibly changed file."""
    stream, before = _open_regular(path, _MAX_PROOF_BYTES)
    with stream:
        payload = stream.read(_MAX_PROOF_BYTES + 1)
        after = _signature(os.fstat(stream.fileno()))
    if len(payload) != before[2] or after != before:
        raise ValueError("proof changed during reading")
    return payload


def _hash(path, expected_signature=None):
    """SHA-256 of one bounded regular artifact, unchanged while read."""
    stream, before = _open_regular(path, _MAX_ARTIFACT_BYTES)
    if expected_signature is not None and before != expected_signature:
        stream.close()
        raise ValueError("evidence artifact changed before hashing")
    digest = hashlib.sha256()
    total = 0
    with stream:
        for part in iter(lambda: stream.read(1024 * 1024), b""):
            total += len(part)
            if total > _MAX_ARTIFACT_BYTES:
                raise ValueError("oversized evidence artifact")
            digest.update(part)
        after = _signature(os.fstat(stream.fileno()))
    if total != before[2] or after != before:
        raise ValueError("evidence artifact changed during hashing")
    return digest.hexdigest()


def qualification_evidence_manifest(registry_path, evidence_root, commit_sha: str):
    """Only a verified per-case PASS certificate can change case proof state.

    A proof is a JSON file named by registry case id, with exact commit_sha,
    case_id, status PASS, and a nonempty list of test/evidence artifact names.
    Missing, stale, malformed and inconclusive proofs are never PASS.
    """
    if type(commit_sha) is not str or not _SHA.fullmatch(commit_sha):
        raise ValueError("required exact 40-character lowercase commit SHA")
    # Snapshot the root path exactly once: a hostile PathLike must not be
    # able to validate as one path and then resolve as another (or crash).
    if type(evidence_root) is str:
        root_text = evidence_root
    elif isinstance(evidence_root, os.PathLike):
        try:
            root_text = os.fspath(evidence_root)
        except Exception:  # noqa: BLE001 - a hostile __fspath__ is invalid input
            raise TypeError("evidence_root must be a string path") from None
        if type(root_text) is not str:
            raise TypeError("evidence_root must be a string path")
    else:
        raise TypeError("evidence_root must be a string path")
    if not root_text:
        # Path("") is Path("."): an empty root must never silently scan
        # the current directory for proofs.
        raise TypeError("evidence_root must be a nonempty string path")
    registry = read_qualification_registry(registry_path)
    try:
        root = Path(root_text).resolve()
    except (OSError, RuntimeError, ValueError):
        # Unusable root (symlink loop, embedded NUL, ...): like a missing
        # root, no proof can be evidenced from it.
        root = None
    proofs = []
    # One artifact shared by many cases is hashed once per manifest; the
    # signature (device, inode, size, mtime) is rechecked on the opened
    # descriptor, so a changed file is never served from the cache.
    artifact_hashes: dict[tuple[int, int, int, int], str] = {}
    for case in registry.cases:
        status, reason, evidence_hash = "UNVERIFIED", "no current-commit proof", None
        payload = None
        if root is not None:
            try:
                payload = _read_proof(root / f"{case.id}.json")
            except (OSError, ValueError):
                payload = None
        if payload is not None:
            try:
                doc = json.loads(
                    payload.decode("utf-8"),
                    object_pairs_hook=_unique_object,
                    parse_constant=_reject_constant,
                )
                if not isinstance(doc, dict):
                    raise ValueError("proof is not a JSON object")  # noqa: TRY004
                if (
                    doc.get("case_id") == case.id
                    and doc.get("commit_sha") == commit_sha
                    and doc.get("status") == "PASS"
                    and doc.get("qualifier") == "physical"
                    and isinstance(doc.get("artifacts"), list)
                    and doc["artifacts"]
                ):
                    names = doc["artifacts"]
                    if (
                        len(names) > _MAX_ARTIFACTS
                        or any(not _artifact_name_ok(v) for v in names)
                        or len(set(names)) != len(names)
                    ):
                        raise ValueError("unsafe or duplicate evidence path")
                    hashes = doc.get("artifact_sha256")
                    checks = doc.get("checks")
                    if (
                        not isinstance(hashes, dict)
                        or set(hashes) != set(names)
                        or any(
                            not isinstance(v, str) or not _SHA256.fullmatch(v)
                            for v in hashes.values()
                        )
                    ):
                        raise ValueError("missing artifact hashes")
                    if (
                        not isinstance(checks, list)
                        or not checks
                        or len(checks) > _MAX_CHECKS
                    ):
                        raise ValueError("missing physical oracle checks")
                    seen_checks = set()
                    for check in checks:
                        if (
                            not isinstance(check, dict)
                            or not _clean_text(
                                check.get("name"),
                                max_characters=_MAX_CHECK_NAME_CHARACTERS,
                            )
                            or check["name"] in seen_checks
                        ):
                            raise ValueError("malformed physical check")
                        seen_checks.add(check["name"])
                        measured, limit = check.get("error"), check.get("limit")
                        if not (
                            _finite_nonnegative(measured) and _finite_nonnegative(limit)
                        ):
                            raise ValueError(
                                "physical check requires finite nonnegative error and limit"
                            )
                        if measured > limit or check.get("passed") is not True:
                            raise ValueError("physical oracle failed")
                    for name in names:
                        artifact = root / name
                        info = os.lstat(artifact)
                        if (
                            not stat.S_ISREG(info.st_mode)
                            or info.st_size > _MAX_ARTIFACT_BYTES
                        ):
                            raise ValueError("missing or oversized evidence artifact")
                        signature = _signature(info)
                        digest = artifact_hashes.get(signature)
                        if digest is None:
                            digest = _hash(artifact, signature)
                            artifact_hashes[signature] = digest
                        if digest != hashes[name]:
                            raise ValueError("physical evidence checksum mismatch")
                    status, reason, evidence_hash = (
                        "PASS_EVIDENCED",
                        "current HEAD + checked physical artifacts",
                        hashlib.sha256(payload).hexdigest(),
                    )
                else:
                    reason = "proof incomplete, not physical, or on a different HEAD"
            except (
                OSError,
                ValueError,
                TypeError,
                AttributeError,
                OverflowError,
                RecursionError,
            ):
                reason = "malformed or incomplete proof"
        proofs.append(
            {
                "case_id": case.id,
                "declared_status": case.status,
                "proof_status": status,
                "reason": reason,
                "evidence_sha256": evidence_hash,
            }
        )
    return {
        "format": "CFDX-CI-QUALIFICATION-EVIDENCE",
        "schema_version": 1,
        "commit_sha": commit_sha,
        "cases": proofs,
        "physically_evidenced": sum(
            p["proof_status"] == "PASS_EVIDENCED" for p in proofs
        ),
        "total": len(proofs),
    }
