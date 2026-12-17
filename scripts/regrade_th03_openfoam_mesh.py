"""Generate an opt-in, 20,540-cell TH03 mesh experiment.

Run this on the OpenFOAM v2606 backwardFacingStep2D blockMeshDict to
produce a separate dictionary. Keep the upstream case unmodified as the
control. Copy the output into a separate case, then run blockMesh and
checkMesh on it. Use the same generated mesh for both solvers.

This is not a physical certificate. In the local v2606 experiment, the
default checkMesh passed but the extended determinant check failed.
"""

from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path

NATIVE_SHA256 = "d6c70f673c373a8c47ea375dda90d0e8abd73acaafd1a9c29766976d47dc401e"
CANDIDATE_SHA256 = "f5045d9f255f10ec08d22ad42079f1f3d28adce0e8e1cd655380b3b528dd1964"
VARIANT = "th03-v2606-regraded-20540-v1"

# The redistributed streamwise counts preserve 90 upstream columns and
# 130 downstream columns. Paired blocks retain conforming interfaces.
# Only the outlet-side wall-normal distribution changes: it uses the
# existing upper profile from the adjacent edge of the same block.
_EDITS = (
    (b"(2 65 1)", b"(11 65 1)", 1),
    (b"(88 65 1)", b"(79 65 1)", 1),
    (b"(97 48 1)", b"(85 48 1)", 1),
    (b"(97 65 1)", b"(85 65 1)", 1),
    (b"(33 48 1)", b"(45 48 1)", 1),
    (b"(33 65 1)", b"(45 65 1)", 1),
    (b"simpleGrading (0.3 $ySpacing 1)", b"simpleGrading (1 $ySpacing 1)", 1),
    (b"((106 63 0.1)(4 25 0.3))", b"((106 63 1)(4 25 0.3))", 1),
    (b"edgeGrading (80 80 80 80", b"edgeGrading (1.25 1.25 1.25 1.25", 2),
    (
        b"ySpacing2 ((0.75 0.3 1)(0.25 0.7 0.004));",
        b"ySpacing2 ((0.1 0.2 2)(0.75 0.35 5)(0.25 0.45 0.005));",
        1,
    ),
)


# Less wall-normal stretching trades near-wall resolution for mesh quality.
# Require an independent y+ check before interpreting wall observables.
BALANCED_SHA256 = "9fe13decd739a068c7cdf0c5c587d9866b3b9d74086fe9eefe26b2fa7e32c750"
BALANCED_VARIANT = "th03-v2606-balanced-20540-v2"
_BALANCED_EDITS = (
    (
        b"ySpacing ((0.3 0.47 250)(0.2 0.06 1)(0.3 0.47 0.004));",
        b"ySpacing ((0.3 0.47 3)(0.2 0.06 1)(0.3 0.47 0.3333333333333333));",
        1,
    ),
    (
        b"ySpacing2 ((0.1 0.2 2)(0.75 0.35 5)(0.25 0.45 0.005));",
        b"ySpacing2 ((0.1 0.2 1.4)(0.75 0.35 5)(0.25 0.45 0.75));",
        1,
    ),
    (b"yWall ((0.5 0.5 100)(0.5 0.5 0.03));", b"yWall ((0.5 0.5 4)(0.5 0.5 0.25));", 1),
    (b"yLower1 ((0.4 0.7 50)(0.6 0.3 1));", b"yLower1 ((0.4 0.7 1.5)(0.6 0.3 1));", 1),
    (b"yLower2 ((1 1 50));", b"yLower2 ((1 1 2));", 1),
    (
        b"yUpper1 ((0.1 0.2 2)(0.75 0.35 5)(0.25 0.45 0.005));",
        b"yUpper1 ((0.1 0.2 1.4)(0.75 0.35 5)(0.25 0.45 0.75));",
        1,
    ),
)


def regrade(source: bytes, *, balanced: bool = False) -> bytes:
    """Reject other inputs rather than guessing at their grading."""
    source_hash = hashlib.sha256(source).hexdigest()
    if source_hash != NATIVE_SHA256:
        raise ValueError(f"unrecognized v2606 TH03 blockMeshDict: sha256={source_hash}")
    result = source
    for old, new, expected in _EDITS:
        if result.count(old) != expected:
            raise ValueError(f"unexpected grading anchor {old!r}")
        result = result.replace(old, new)
    if hashlib.sha256(result).hexdigest() != CANDIDATE_SHA256:
        raise ValueError("unexpected regraded dictionary fingerprint")
    if balanced:
        for old, new, expected in _BALANCED_EDITS:
            if result.count(old) != expected:
                raise ValueError(f"unexpected balanced grading anchor {old!r}")
            result = result.replace(old, new)
        if hashlib.sha256(result).hexdigest() != BALANCED_SHA256:
            raise ValueError("unexpected balanced dictionary fingerprint")
    return result


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path, help="untouched upstream blockMeshDict")
    parser.add_argument(
        "destination", type=Path, help="new dictionary (must not exist)"
    )
    parser.add_argument(
        "--balanced",
        action="store_true",
        help="opt into v2 grading; recheck mesh and y+",
    )
    args = parser.parse_args()
    try:
        candidate = regrade(args.source.read_bytes(), balanced=args.balanced)
        with args.destination.open("xb") as out:
            out.write(candidate)
    except (OSError, ValueError) as exc:
        parser.exit(1, f"{exc}\n")
    print(
        json.dumps(
            {
                "variant": BALANCED_VARIANT if args.balanced else VARIANT,
                "source_sha256": NATIVE_SHA256,
                "candidate_sha256": BALANCED_SHA256
                if args.balanced
                else CANDIDATE_SHA256,
                "physical_qualification": False,
            },
            sort_keys=True,
        )
    )


if __name__ == "__main__":
    main()
