"""Offline tests of the cumulative metadata history."""

import sqlite3
import unittest
from contextlib import closing

from history import history, ingest, lookup


def fixture():
    return {
        "schema": 1,
        "query": "finite volume",
        "status": "unverified_candidates",
        "sources": [
            {"name": "openalex", "status": "ok", "count": 1},
            {"name": "semantic_scholar", "status": "error", "http_status": 429},
        ],
        "records": [
            {
                "source": "openalex",
                "id": "W1",
                "doi": "https://doi.org/10.1234/Example",
                "title": "Pressure interpolation",
                "evidence_kind": "bibliographic_metadata",
                "abstract": "DO NOT STORE",
                "row": {"text": "DO NOT STORE"},
            }
        ],
    }


class HistoryTests(unittest.TestCase):
    def test_metadata_and_provenance(self):
        with closing(sqlite3.connect(":memory:")) as db:
            report = fixture()
            self.assertEqual(ingest(db, report)["candidates"], 1)
            rows = lookup(db, "10.1234/example")
            self.assertEqual(len(rows), 1)
            self.assertEqual(rows[0]["metadata"]["source"], "openalex")
            self.assertEqual(rows[0]["status"], "unverified_candidate")
            self.assertNotIn("DO NOT STORE", str(rows))
            self.assertEqual(history(db)[0]["sources"][1]["http_status"], 429)

    def test_multiple_runs_and_failures_are_preserved(self):
        with closing(sqlite3.connect(":memory:")) as db:
            report = fixture()
            ingest(db, report)
            ingest(db, report)
            report["sources"] = [{"name": "openalex", "status": "error"}]
            report["records"] = []
            ingest(db, report)
            self.assertEqual(len(history(db)), 3)
            self.assertEqual(history(db)[0]["sources"][0]["status"], "error")
            self.assertEqual(len(lookup(db, "pressure")), 2)
            self.assertEqual(len(lookup(db, "pressure", 1)), 1)

    def test_bad_report_does_not_append_partial_run(self):
        with closing(sqlite3.connect(":memory:")) as db:
            report = fixture()
            ingest(db, report)
            report["records"].append({"source": "semantic_scholar", "id": "bad"})
            with self.assertRaises(ValueError):
                ingest(db, report)
            self.assertEqual(len(history(db)), 1)
            self.assertEqual(len(lookup(db)), 1)

    def test_wrong_metadata_type_does_not_append_partial_run(self):
        for key in ("records", "sources"):
            with self.subTest(key=key), closing(sqlite3.connect(":memory:")) as db:
                ingest(db, fixture())
                report = fixture()
                report[key].append("not a JSON object")
                with self.assertRaisesRegex(TypeError, "metadata must be an object"):
                    ingest(db, report)
                self.assertEqual(len(history(db)), 1)
                self.assertEqual(len(lookup(db)), 1)

    def test_unicode_case_insensitive_search_preserves_metadata(self):
        with closing(sqlite3.connect(":memory:")) as db:
            report = fixture()
            report["query"] = "ÉCOULEMENT en canal"
            report["records"][0]["title"] = "Café et Straße, alpha Σ"
            ingest(db, report)
            for term in (
                "écoulement",
                "E\u0301COULEMENT",
                "CAFE\u0301",
                "STRASSE",
                "ς",
            ):
                with self.subTest(term=term):
                    rows = lookup(db, term)
                    self.assertEqual(len(rows), 1)
                    self.assertEqual(rows[0]["query"], report["query"])
                    self.assertEqual(
                        rows[0]["metadata"]["title"], report["records"][0]["title"]
                    )
            self.assertEqual(lookup(db, "ecoulement"), [])

    def test_literal_fold_in_utf8_and_utf16_database(self):
        for encoding in ("UTF-8", "UTF-16le", "UTF-16be"):
            with (
                self.subTest(encoding=encoding),
                closing(sqlite3.connect(":memory:")) as db,
            ):
                db.execute(f"PRAGMA encoding = '{encoding}'")
                report = fixture()
                report["query"] = "ASCII\x00and Unicode"
                report["records"][0]["title"] = "ÉTuDe %_"
                ingest(db, report)
                self.assertEqual(len(lookup(db, "ascii")), 1)
                self.assertEqual(len(lookup(db, "éTude %_")), 1)
                self.assertEqual(len(lookup(db, "i\x00and")), 1)
                self.assertEqual(lookup(db, "etude %_"), [])

    def test_literal_search_and_schema(self):
        with closing(sqlite3.connect(":memory:")) as db:
            ingest(db, fixture())
            self.assertEqual(lookup(db, "%"), [])
            self.assertEqual(lookup(db, "' OR 1=1 --"), [])
            db.execute("PRAGMA user_version=9")
            with self.assertRaises(ValueError):
                ingest(db, fixture())


if __name__ == "__main__":
    unittest.main()
