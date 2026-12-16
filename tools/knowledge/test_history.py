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
