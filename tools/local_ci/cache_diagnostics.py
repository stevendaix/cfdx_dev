"""Review historical ccache diagnostics; never substitutes for CI checks."""

from __future__ import annotations

import argparse
import json
import math
import re
from fractions import Fraction
from pathlib import Path
from statistics import median

ANSI = re.compile(r"\x1b\[[0-9;]*m")
NUMBER = r"[0-9]+(?:\.[0-9]+)?"
STAMP = re.compile(r"^\d{4}-\d\d-\d\dT\d\d:\d\d:\d\d\.\d+Z ")


def rounded_interval(token):
    """The displayed decimal denotes an interval, not exact binary capacity."""
    x = Fraction(token)
    digits = len(token.partition(".")[2])
    half = Fraction(1, 2 * 10**digits)
    return max(0, x - half), x + half


def parse(record):
    """Reject missing, malformed or contradictory stats instead of guessing."""
    if not isinstance(record["summary"], str):
        raise TypeError("invalid log summary")
    if not isinstance(record["name"], str) or not record["name"].strip():
        raise ValueError("invalid job group")
    lines = [
        STAMP.sub("", ANSI.sub("", x)).strip() for x in record["summary"].splitlines()
    ]

    def unique(pattern, optional=False):
        values = {m.groups() for x in lines if (m := re.fullmatch(pattern, x))}
        if optional and not values:
            return None
        if len(values) != 1:
            raise ValueError(f"missing or contradictory statistic: {pattern}")
        return values.pop()

    def counter(label):
        count, total, pct = unique(rf"{label}:\s*(\d+) / (\d+) \(\s*({NUMBER})%\)")
        count, total = int(count), int(total)
        low, high = rounded_interval(pct)
        if not (
            0 < total
            and 0 <= count <= total
            and low <= Fraction(100 * count, total) <= high
        ):
            raise ValueError("inconsistent ccache percentage")
        return count, total

    total, calls = counter("Cacheable calls")
    hits, hit_total = counter("Hits")
    misses, miss_total = counter("Misses")
    if not (0 < total <= calls and hit_total == miss_total == total == hits + misses):
        raise ValueError("inconsistent ccache counters")
    usage_text, limit_text, occupancy_text = unique(
        rf"Cache size \(GB\):\s*({NUMBER}) / ({NUMBER}) \(\s*({NUMBER})%\)"
    )
    usage, limit, occupancy = map(float, (usage_text, limit_text, occupancy_text))
    if not all(map(math.isfinite, (usage, limit, occupancy))) or limit <= 0:
        raise ValueError("invalid cache capacity")
    ul, uh = rounded_interval(usage_text)
    ll, lh = rounded_interval(limit_text)
    pl, ph = rounded_interval(occupancy_text)
    # ccache rounds both GB values independently, often much more coarsely
    # than the occupancy percentage. Check overlap, not point equality.
    if 100 * ul > ph * lh or 100 * uh < pl * ll:
        raise ValueError("inconsistent cache occupancy")

    cleanups = unique(r"Cleanups:\s*(\d+)", optional=True)
    restored = unique(r"Cache restored from key: (ccache-\S+)", optional=True)
    cold = unique(r"Cache not found for input keys: (ccache-.+)", optional=True)
    if bool(restored) == bool(cold) or limit <= 0 or occupancy < 0:
        raise ValueError("ambiguous restoration or cache capacity")
    seconds = record["buildSeconds"]
    if type(seconds) is not int or seconds <= 0:
        raise ValueError("invalid build time")
    if any(type(record[k]) is not int or record[k] <= 0 for k in ("run", "job")):
        raise ValueError("invalid run/job identity")
    if not re.fullmatch("[0-9a-f]{40}", record["head"]):
        raise ValueError("invalid commit")
    return {
        "run": record["run"],
        "job": record["job"],
        "head": record["head"],
        "name": record["name"],
        "build_seconds": seconds,
        "cacheable": total,
        "hits": hits,
        "misses": misses,
        "hit_percent": round(100 * hits / total, 2),
        "cached_gb_rounded": usage,
        "limit_gb": limit,
        "occupancy_percent": occupancy,
        "cleanups": int(cleanups[0]) if cleanups else None,
        "restored_key": restored[0] if restored else None,
        "saturation_observed": occupancy >= 95
        and cleanups is not None
        and int(cleanups[0]) > 0,
    }


def summarize(records):
    rows = [parse(x) for x in records]
    if len({(x["run"], x["job"]) for x in rows}) != len(rows):
        raise ValueError("duplicate job")
    result = {}
    for name in sorted({x["name"] for x in rows}):
        group = [x for x in rows if x["name"] == name]
        result[name] = {
            "runs": len(group),
            "median_build_seconds": median(x["build_seconds"] for x in group),
            "total_cacheable": sum(x["cacheable"] for x in group),
            "total_misses": sum(x["misses"] for x in group),
            "saturated_runs": sum(x["saturation_observed"] for x in group),
            "total_cleanups_reported": sum(x["cleanups"] or 0 for x in group),
        }
    return {"jobs": rows, "groups": result, "qualification_or_speedup_claim": False}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("records", nargs="+", type=Path)
    args = parser.parse_args()
    try:
        result = summarize(
            [json.loads(p.read_text(encoding="utf-8")) for p in args.records]
        )
    except (OSError, KeyError, TypeError, ValueError) as error:
        parser.exit(1, f"invalid evidence: {error}\n")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
