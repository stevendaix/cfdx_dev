"""Generate opt-in TH03 mesh experiments.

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


# Refine the wall-normal first layer and the streamwise resolution together.
# The inlet/outlet edge grading also avoids determinant failures at corner cells.
WALL_REFINED_SHA256 = "b9e0881f3c15c45ec5375571fff07d1ce2cc5f9ba1e95f627ade96ac950b83e5"
WALL_REFINED_VARIANT = "th03-v2606-wall-refined-397044-v3"
WALL_REFINED_CELLS = 397044
_WALL_REFINED_Y = b"((0.025 0.13 15)(0.95 0.74 1)(0.025 0.13 0.06666666666666667));"
_WALL_REFINED_LOWER = b"((0.15 0.375 12)(0.7 0.25 1)(0.15 0.375 0.08333333333333333));"
_WALL_REFINED_STEP_X = b" ".join([b"((0.02 0.15 10)(0.98 0.85 1))"] * 4)
_WALL_REFINED_OUTLET_X = b" ".join([b"((0.97 0.92 1)(0.03 0.08 0.25))"] * 4)
_WALL_REFINED_EDITS = (
    (
        b"ySpacing ((0.3 0.47 3)(0.2 0.06 1)(0.3 0.47 0.3333333333333333));",
        b"ySpacing " + _WALL_REFINED_Y,
        1,
    ),
    (
        b"ySpacing2 ((0.1 0.2 1.4)(0.75 0.35 5)(0.25 0.45 0.75));",
        b"ySpacing2 " + _WALL_REFINED_Y,
        1,
    ),
    (
        b"yUpper1 ((0.1 0.2 1.4)(0.75 0.35 5)(0.25 0.45 0.75));",
        b"yUpper1 " + _WALL_REFINED_Y,
        1,
    ),
    (b"yWall ((0.5 0.5 4)(0.5 0.5 0.25));", b"yWall " + _WALL_REFINED_LOWER, 1),
    (b"yLower1 ((0.4 0.7 1.5)(0.6 0.3 1));", b"yLower1 " + _WALL_REFINED_LOWER, 1),
    (
        b"yLower2 ((1 1 2));",
        b"yLower2 ((0.05 0.375 12)(0.9 0.25 1)(0.05 0.375 0.08333333333333333));",
        1,
    ),
    (
        b"(11 65 1)\n    simpleGrading (1 $ySpacing 1)",
        b"(254 154 1)\n    simpleGrading (((0.03 0.08 4)(0.97 0.92 1)) $ySpacing 1)",
        1,
    ),
    (
        b"(79 65 1)\n    simpleGrading (((106 63 1)(4 25 0.3)) $ySpacing 1)",
        b"(1397 154 1)\n    simpleGrading (((0.99 0.98 1)(0.01 0.02 0.1)) $ySpacing 1)",
        1,
    ),
    (b"(85 48 1)", b"(122 64 1)", 1),
    (b"(45 48 1)", b"(533 64 1)", 1),
    (b"(85 65 1)", b"(122 154 1)", 1),
    (b"(45 65 1)", b"(533 154 1)", 1),
    (
        b"edgeGrading (1 1 1 1   $yWall",
        b"edgeGrading (" + _WALL_REFINED_STEP_X + b"   $yWall",
        1,
    ),
    (
        b"edgeGrading (1 1 1 1   $ySpacing",
        b"edgeGrading (" + _WALL_REFINED_STEP_X + b"   $ySpacing",
        1,
    ),
    (b"edgeGrading (1.25 1.25 1.25 1.25", b"edgeGrading (" + _WALL_REFINED_OUTLET_X, 2),
)


def regrade(
    source: bytes, *, balanced: bool = False, wall_refined: bool = False
) -> bytes:
    """Reject other inputs rather than guessing at their grading."""
    if balanced and wall_refined:
        raise ValueError("choose a single mesh variant")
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
    if balanced or wall_refined:
        for old, new, expected in _BALANCED_EDITS:
            if result.count(old) != expected:
                raise ValueError(f"unexpected balanced grading anchor {old!r}")
            result = result.replace(old, new)
        if hashlib.sha256(result).hexdigest() != BALANCED_SHA256:
            raise ValueError("unexpected balanced dictionary fingerprint")
    if wall_refined:
        for old, new, expected in _WALL_REFINED_EDITS:
            if result.count(old) != expected:
                raise ValueError(f"unexpected wall-refined grading anchor {old!r}")
            result = result.replace(old, new)
        if hashlib.sha256(result).hexdigest() != WALL_REFINED_SHA256:
            raise ValueError("unexpected wall-refined dictionary fingerprint")
    return result


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path, help="untouched upstream blockMeshDict")
    parser.add_argument(
        "destination", type=Path, help="new dictionary (must not exist)"
    )
    variants = parser.add_mutually_exclusive_group()
    variants.add_argument(
        "--balanced",
        action="store_true",
        help="opt into v2 grading; recheck mesh and y+",
    )
    variants.add_argument(
        "--wall-refined",
        action="store_true",
        help="opt into v3 (397044 cells); geometry and y+ checks still required",
    )
    args = parser.parse_args()
    try:
        candidate = regrade(
            args.source.read_bytes(),
            balanced=args.balanced,
            wall_refined=args.wall_refined,
        )
        with args.destination.open("xb") as out:
            out.write(candidate)
    except (OSError, ValueError) as exc:
        parser.exit(1, f"{exc}\n")
    print(
        json.dumps(
            {
                "variant": WALL_REFINED_VARIANT
                if args.wall_refined
                else BALANCED_VARIANT
                if args.balanced
                else VARIANT,
                "source_sha256": NATIVE_SHA256,
                "candidate_sha256": hashlib.sha256(candidate).hexdigest(),
                "expected_cells": WALL_REFINED_CELLS if args.wall_refined else 20540,
                "physical_qualification": False,
            },
            sort_keys=True,
        )
    )


if __name__ == "__main__":
    main()
