"""Fail-closed V40 audit for six identical original coupled operators.

Checks FNV64 fingerprints *alongside*, not instead of, identical physical HDF5
inputs. A missing capture or any mismatch is NOT an algebraically comparable
six-Schur campaign. FNV64 is not a cryptographic SHA256 guarantee.

Producer contract (``apps/production_solver/main.cpp``): the fingerprint is
emitted at most once per run, at the first coupled assembly, as one exact
line with lowercase 16-digit hex digests and canonical decimal dimensions of
the square 4N coupled operator. Any line mentioning the marker that is not
that exact record, and any campaign-JSON capture that is not exactly the
record ``parse_fingerprint`` returns, fails closed instead of being
reinterpreted or credited as a fingerprinted operator.
"""

from __future__ import annotations

import re

MARKER = "COUPLED_MATRIX_FINGERPRINT_V40"
PATTERN = re.compile(
    r"^COUPLED_MATRIX_FINGERPRINT_V40 A=([0-9a-f]{16}) "
    r"b=([0-9a-f]{16}) x0=([0-9a-f]{16}) "
    r"rows=(0|[1-9][0-9]{0,18}) nnz=(0|[1-9][0-9]{0,18}) "
    r"fnv64_not_sha256=1 physical_converged=0$"
)
_HASH = re.compile(r"[0-9a-f]{16}")
FIELDS = ("A", "b", "x0")
_CAPTURE_KEYS = frozenset((*FIELDS, "rows", "nnz", "hash_algorithm"))
_HASH_ALGORITHM = "FNV64_NOT_CRYPTOGRAPHIC"


def _valid_dimensions(rows: object, nnz: object) -> bool:
    return (
        type(rows) is int
        and type(nnz) is int
        # Coupled system is 4N (3 velocity blocks + pressure), square CSR.
        and rows >= 4
        and rows % 4 == 0
        and 1 <= nnz <= rows * rows
    )


def parse_fingerprint(log: str) -> dict | None:
    if not isinstance(log, str):
        raise TypeError("V40 fingerprint log must be text")
    if "\x00" in log:
        raise ValueError("V40 fingerprint log contains NUL bytes")
    entries = []
    for line in log.split("\n"):
        if MARKER not in line:
            continue
        match = PATTERN.fullmatch(line)
        if match is None:
            raise ValueError("malformed V40 frozen operator fingerprint")
        entries.append(match.groups())
    if not entries:
        return None
    if len(entries) != 1:
        raise ValueError("V40 expected one, not multiple, frozen operator fingerprints")
    a, b, x0, rows, nnz = entries[0]
    rows, nnz = int(rows), int(nnz)
    if not _valid_dimensions(rows, nnz):
        raise ValueError("V40 invalid captured coupled operator dimensions")
    return {
        "A": a,
        "b": b,
        "x0": x0,
        "rows": rows,
        "nnz": nnz,
        "hash_algorithm": _HASH_ALGORITHM,
    }


def _valid_capture(capture: object) -> bool:
    return (
        isinstance(capture, dict)
        and set(capture) == _CAPTURE_KEYS
        and all(
            isinstance(capture[k], str) and _HASH.fullmatch(capture[k]) for k in FIELDS
        )
        and _valid_dimensions(capture["rows"], capture["nnz"])
        and capture["hash_algorithm"] == _HASH_ALGORITHM
    )


def valid_fingerprint_capture(capture: object) -> bool:
    """True only for a capture exactly as ``parse_fingerprint`` returns it."""
    return _valid_capture(capture)


def compare_six_fingerprints(results: list[dict], schur_names: tuple) -> dict:
    names_valid = (
        isinstance(schur_names, (list, tuple))
        and len(schur_names) == 6
        and all(isinstance(name, str) and name for name in schur_names)
        and len(set(schur_names)) == 6
    )
    entries_valid = isinstance(results, (list, tuple)) and all(
        isinstance(r, dict) and isinstance(r.get("schur"), str) for r in results
    )
    exact_six = bool(
        names_valid
        and entries_valid
        and len(results) == 6
        and {r["schur"] for r in results} == set(schur_names)
    )
    captures = (
        [r.get("operator_fingerprint_v40") for r in results] if entries_valid else []
    )
    complete = exact_six and all(_valid_capture(x) for x in captures)
    agreement = complete and all(capture == captures[0] for capture in captures)
    return {
        "all_six_present": exact_six,
        "all_six_original_operators_fingerprinted": bool(complete),
        "all_six_same_A_b_x0_fingerprint": bool(agreement),
        "identity_is_cryptographic_proof": False,
        "nonlinear_convergence_implied": False,
    }
