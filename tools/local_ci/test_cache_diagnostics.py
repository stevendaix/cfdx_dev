"""Cache evidence parser contracts (no CI invocation)."""

import copy
import unittest

from cache_diagnostics import parse, summarize

BASE = {
    "run": 1,
    "job": 2,
    "head": "a" * 40,
    "name": "Debug",
    "buildSeconds": 4000,
    "summary": """2026-12-30T01:02:03.1234Z Cache restored from key: ccache-Linux-Debug-1
Cacheable calls:   467 / 467 (100.0%)
Hits:            134 / 467 (28.69%)
Misses:          333 / 467 (71.31%)
Local storage:
Cache size (GB): 1.0 / 1.0 (102.6%)
Cleanups:        325
Hits:            134 / 467 (28.69%)
Misses:          333 / 467 (71.31%)""",
}


class CacheParserTests(unittest.TestCase):
    def test_saturated(self):
        p = parse(BASE)
        self.assertEqual(p["hit_percent"], 28.69)
        self.assertEqual(p["cleanups"], 325)
        self.assertTrue(p["saturation_observed"])
        self.assertEqual(p["restored_key"], "ccache-Linux-Debug-1")

    def test_reject_contradictory_evidence(self):
        for old, new in [
            ("333 / 467", "332 / 467"),
            ("134 / 467 (28.69%)\nMisses", "135 / 467 (28.69%)\nMisses"),
            ("Cacheable calls:", "Missing calls:"),
            ("Cache size (GB):", "Missing size:"),
            ("Cache restored from key:", "Unknown key:"),
            ("1.0 / 1.0 (102.6%)", "1.0 / 0.0 (102.6%)"),
        ]:
            with self.subTest(old=old):
                r = copy.deepcopy(BASE)
                r["summary"] = r["summary"].replace(old, new, 1)
                with self.assertRaises(ValueError):
                    parse(r)

    def test_reject_inconsistent_percentages_and_nonfinite_capacity(self):
        for old, new in [
            ("467 / 467 (100.0%)", "467 / 467 (1.0%)"),
            ("28.69%", "98.69%"),
            ("71.31%", "1.31%"),
            ("1.0 / 1.0 (102.6%)", "0.1 / 1.0 (102.6%)"),
            ("1.0 / 1.0 (102.6%)", "1.0 / 1.0 (1.0%)"),
            ("102.6%", "9" * 400 + "%"),
        ]:
            with self.subTest(old=old):
                r = copy.deepcopy(BASE)
                r["summary"] = r["summary"].replace(old, new)
                with self.assertRaises(ValueError):
                    parse(r)

    def test_reject_invalid_run_identity_and_group(self):
        for key, value in [
            ("run", 0),
            ("job", -1),
            ("name", ""),
            ("name", 4),
            ("summary", None),
        ]:
            with self.subTest(key=key):
                r = copy.deepcopy(BASE)
                r[key] = value
                with self.assertRaises((ValueError, TypeError)):
                    parse(r)

    def test_cold_not_saturated(self):
        r = copy.deepcopy(BASE)
        r["summary"] = (
            r["summary"]
            .replace(
                "Cache restored from key: ccache-Linux-Debug-1",
                "Cache not found for input keys: ccache-Linux-Debug-1",
            )
            .replace("1.0 / 1.0 (102.6%)", "0.1 / 1.0 (8.51%)")
            .replace("Cleanups:        325\n", "")
        )
        self.assertFalse(parse(r)["saturation_observed"])
        self.assertIsNone(parse(r)["cleanups"])

    def test_duplicate_job_and_no_speedup_claim(self):
        self.assertFalse(summarize([BASE])["qualification_or_speedup_claim"])
        with self.assertRaises(ValueError):
            summarize([BASE, BASE])


if __name__ == "__main__":
    unittest.main()
