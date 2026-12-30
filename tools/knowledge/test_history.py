"""Offline tests of the cumulative metadata history."""

import json
import sqlite3
import subprocess
import sys
import tempfile
import unittest
from contextlib import closing
from pathlib import Path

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
    def test_optional_identity_types_are_not_coerced(self):
        for field in ("doi", "url"):
            for value in (True, False, 0, 123, -1):
                with (
                    self.subTest(field=field, value=value),
                    closing(sqlite3.connect(":memory:")) as db,
                ):
                    ingest(db, fixture())
                    report = fixture()
                    report["records"][0][field] = value
                    with self.assertRaises(ValueError):
                        ingest(db, report)
                    self.assertEqual(len(history(db)), 1)
                    self.assertEqual(len(lookup(db)), 1)
        for value in (None, "https://example.test/record"):
            with closing(sqlite3.connect(":memory:")) as db:
                report = fixture()
                report["records"][0]["url"] = value
                self.assertEqual(ingest(db, report)["candidates"], 1)
                self.assertEqual(lookup(db)[0]["metadata"]["url"], value)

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

    def test_provider_counts_match_retained_candidates(self):
        for count in (None, True, 0, 2, -1, "1"):
            with (
                self.subTest(count=count),
                closing(sqlite3.connect(":memory:")) as db,
            ):
                ingest(db, fixture())
                report = fixture()
                report["sources"][0]["count"] = count
                with self.assertRaises(ValueError):
                    ingest(db, report)
                self.assertEqual(len(history(db)), 1)
                self.assertEqual(len(lookup(db)), 1)

    def test_per_provider_counts_not_just_total(self):
        with closing(sqlite3.connect(":memory:")) as db:
            report = fixture()
            report["sources"] = [
                {"name": "openalex", "status": "ok", "count": 0},
                {"name": "semantic_scholar", "status": "ok", "count": 1},
            ]
            with self.assertRaises(ValueError):
                ingest(db, report)

    def test_failed_provider_cannot_claim_positive_count(self):
        with closing(sqlite3.connect(":memory:")) as db:
            report = fixture()
            report["sources"][1]["count"] = 1
            with self.assertRaises(ValueError):
                ingest(db, report)

    def test_zero_candidate_success_and_failed_search_preserved(self):
        with closing(sqlite3.connect(":memory:")) as db:
            report = fixture()
            report["sources"][0]["count"] = 0
            report["records"] = []
            self.assertEqual(ingest(db, report)["candidates"], 0)
            self.assertEqual(len(history(db)), 1)
            self.assertEqual(history(db)[0]["sources"][0]["count"], 0)
            self.assertEqual(lookup(db), [])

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

    def test_rejects_noncanonical_schema_versions_without_append(self):
        for schema in (True, 1.0, "1"):
            with (
                self.subTest(schema=schema),
                closing(sqlite3.connect(":memory:")) as db,
            ):
                ingest(db, fixture())
                report = fixture()
                report["schema"] = schema
                with self.assertRaises(ValueError):
                    ingest(db, report)
                self.assertEqual(len(history(db)), 1)

    def test_provenance_fields_cannot_be_truncated_or_blank(self):
        long_name = "a" * 2000
        witnesses = (
            ("source", long_name + "x"),
            ("id", "W" * 2001),
            ("doi", "10.1234/" + "d" * 2000),
            ("evidence_kind", "e" * 2001),
            ("url", "https://example.test/" + "x" * 2000),
            ("config", "c" * 2001),
            ("split", "s" * 2001),
            ("id", " "),
            ("evidence_kind", ""),
            ("evidence_kind", " "),
        )
        for field, value in witnesses:
            with self.subTest(field=field), closing(sqlite3.connect(":memory:")) as db:
                ingest(db, fixture())
                report = fixture()
                if field == "source":
                    report["sources"][0]["name"] = long_name
                report["records"][0][field] = value
                with self.assertRaises(ValueError):
                    ingest(db, report)
                self.assertEqual(len(history(db)), 1)
                self.assertEqual(len(lookup(db)), 1)

    def test_provider_name_cannot_be_truncated_or_blank(self):
        for name in ("s" * 2001, " "):
            with (
                self.subTest(name_length=len(name)),
                closing(sqlite3.connect(":memory:")) as db,
            ):
                ingest(db, fixture())
                report = fixture()
                report["sources"][0]["name"] = name
                report["records"][0]["source"] = name
                with self.assertRaises(ValueError):
                    ingest(db, report)
                self.assertEqual(len(history(db)), 1)

    def test_provenance_at_exact_length_limit_is_preserved(self):
        with closing(sqlite3.connect(":memory:")) as db:
            report = fixture()
            report["records"][0]["id"] = "W" * 2000
            report["records"][0]["title"] = "T" * 2001
            ingest(db, report)
            row = lookup(db)[0]["metadata"]
            self.assertEqual(row["id"], "W" * 2000)
            self.assertEqual(row["title"], "T" * 2000)

    def test_dataset_coverage_matches_candidate_locator(self):
        def dataset_report():
            report = fixture()
            report["sources"] = [
                {
                    "name": "dataset/example",
                    "status": "ok",
                    "count": 1,
                    "config": "abstracts",
                    "split": "train",
                    "scope": "first_listed_split_first_page",
                }
            ]
            report["records"] = [
                {
                    "source": "dataset/example",
                    "id": "0",
                    "config": "abstracts",
                    "split": "train",
                    "evidence_kind": "dataset_row_unverified",
                }
            ]
            return report

        with closing(sqlite3.connect(":memory:")) as db:
            report = dataset_report()
            self.assertEqual(ingest(db, report)["candidates"], 1)
            self.assertEqual(lookup(db)[0]["metadata"]["split"], "train")
            for field, value in (
                ("config", "fulltext"),
                ("split", "validation"),
                ("config", None),
                ("split", ""),
                ("config", True),
                ("split", 3),
            ):
                with self.subTest(candidate_field=field, value=value):
                    report = dataset_report()
                    report["records"][0][field] = value
                    with self.assertRaises(ValueError):
                        ingest(db, report)
                    self.assertEqual(len(history(db)), 1)
                    self.assertEqual(len(lookup(db)), 1)
            for field, value in (
                ("config", None),
                ("split", " "),
                ("config", 5),
                ("split", "test"),
            ):
                with self.subTest(provider_field=field, value=value):
                    report = dataset_report()
                    report["sources"][0][field] = value
                    with self.assertRaises(ValueError):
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


class StrictReportCLITests(unittest.TestCase):
    def test_malformed_reports_do_not_touch_history_file(self):
        body = json.dumps(fixture())
        cases = [
            body.replace('"schema": 1', '"schema": 2, "schema": 1'),
            body.replace(
                '"status": "unverified_candidates"',
                '"status": "verified", "status": "unverified_candidates"',
            ),
            body.replace(
                '"source": "openalex"', '"source": "other", "source": "openalex"'
            ),
            body.replace('"id": "W1"', '"id": "W2", "id": "W1"'),
            body.replace('"count": 1', '"count": 0, "count": 1'),
            body.replace(
                '"text": "DO NOT STORE"', '"text": "other", "text": "DO NOT STORE"'
            ),
            *(
                body.replace('"abstract": "DO NOT STORE"', '"abstract": ' + value)
                for value in ("NaN", "Infinity", "-Infinity", "1e309", "-1e309")
            ),
        ]
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp)
            db = path / "history.db"
            report = path / "report.json"
            cmd = [
                sys.executable,
                str(Path(__file__).with_name("history.py")),
                "--db",
                str(db),
                "ingest",
                str(report),
                "--public-metadata",
            ]
            report.write_text(body, encoding="utf-8")
            self.assertEqual(
                subprocess.run(cmd, capture_output=True, check=False).returncode, 0
            )
            valid = body.replace(
                "Pressure interpolation", "Équation de pression"
            ).replace('"abstract": "DO NOT STORE"', '"abstract": 1.25')
            report.write_text(valid, encoding="utf-8")
            self.assertEqual(
                subprocess.run(cmd, capture_output=True, check=False).returncode, 0
            )
            baseline = db.read_bytes()
            for i, malformed in enumerate(cases):
                with self.subTest(case=i):
                    report.write_text(malformed, encoding="utf-8")
                    result = subprocess.run(cmd, capture_output=True, check=False)
                    self.assertNotEqual(result.returncode, 0)
                    self.assertEqual(db.read_bytes(), baseline)
            db.unlink()
            result = subprocess.run(cmd, capture_output=True, check=False)
            self.assertNotEqual(result.returncode, 0)
            self.assertFalse(db.exists())


class AtomicSchemaTests(unittest.TestCase):
    def test_incompatible_or_unrelated_database_never_modified(self):
        cases = (
            (0, "CREATE TABLE unrelated(secret TEXT)"),
            (0, "CREATE TABLE research_run(id INTEGER PRIMARY KEY)"),
            (0, "CREATE TABLE candidate(doi TEXT)"),
            (1, "CREATE TABLE unrelated(secret TEXT)"),
            (1, "CREATE TABLE candidate(doi TEXT)"),
            (1, "CREATE VIEW research_run AS SELECT 1 AS id"),
        )
        for version, ddl in cases:
            with (
                self.subTest(version=version, ddl=ddl),
                tempfile.TemporaryDirectory() as td,
            ):
                path = Path(td) / "history.sqlite"
                with closing(sqlite3.connect(path)) as db:
                    db.execute(ddl)
                    db.execute(f"PRAGMA user_version={version}")
                    db.commit()
                before = path.read_bytes()
                with (
                    closing(sqlite3.connect(path)) as db,
                    self.assertRaises((ValueError, sqlite3.DatabaseError)),
                ):
                    ingest(db, fixture())
                self.assertEqual(path.read_bytes(), before)

    def test_rogue_trigger_and_version_one_missing_index_rejected(self):
        for ddl in (
            "CREATE TRIGGER obscure AFTER INSERT ON candidate BEGIN DELETE FROM candidate; END",
            "DROP INDEX candidate_doi",
            "CREATE TABLE unrelated(secret TEXT)",
        ):
            with self.subTest(ddl=ddl), tempfile.TemporaryDirectory() as td:
                path = Path(td) / "history.sqlite"
                with closing(sqlite3.connect(path)) as db:
                    ingest(db, fixture())
                    db.execute(ddl)
                    db.commit()
                before = path.read_bytes()
                with (
                    closing(sqlite3.connect(path)) as db,
                    self.assertRaises(ValueError),
                ):
                    ingest(db, fixture())
                self.assertEqual(path.read_bytes(), before)

    def test_failing_first_insert_rolls_back_schema_and_version(self):
        with closing(sqlite3.connect(":memory:")) as db:
            report = fixture()
            report["query"] = "\ud800"
            with self.assertRaises(UnicodeEncodeError):
                ingest(db, report)
            self.assertEqual(db.execute("PRAGMA user_version").fetchone()[0], 0)
            self.assertEqual(
                db.execute("SELECT name FROM sqlite_master").fetchall(), []
            )
            self.assertEqual(ingest(db, fixture())["candidates"], 1)

    def test_existing_transaction_not_committed(self):
        with closing(sqlite3.connect(":memory:")) as db:
            db.execute("CREATE TABLE unrelated(secret TEXT)")
            db.execute("INSERT INTO unrelated VALUES('uncommitted')")
            with self.assertRaises(ValueError):
                ingest(db, fixture())
            self.assertTrue(db.in_transaction)
            db.rollback()
            self.assertEqual(db.execute("SELECT * FROM unrelated").fetchall(), [])

    def test_canonical_database_reopens_and_appends(self):
        with tempfile.TemporaryDirectory() as td:
            path = Path(td) / "history.sqlite"
            for i in range(1, 4):
                with closing(sqlite3.connect(path)) as db:
                    self.assertEqual(ingest(db, fixture())["run_id"], i)
                    self.assertEqual(len(history(db)), i)
                    self.assertEqual(len(lookup(db)), i)

    def test_temporary_shadow_and_read_only_malformed_schema(self):
        with closing(sqlite3.connect(":memory:")) as db:
            ingest(db, fixture())
            db.execute("CREATE TEMP TABLE candidate(doi TEXT)")
            with self.assertRaises(ValueError):
                ingest(db, fixture())
            self.assertEqual(
                db.execute("SELECT count(*) FROM main.candidate").fetchone()[0], 1
            )
        with tempfile.TemporaryDirectory() as td:
            path = Path(td) / "history.sqlite"
            with closing(sqlite3.connect(path)) as db:
                ingest(db, fixture())
                db.execute("DROP INDEX candidate_doi")
                db.commit()
            before = path.read_bytes()
            for args in (("history",), ("find", "pressure")):
                result = subprocess.run(
                    [
                        sys.executable,
                        str(Path(__file__).with_name("history.py")),
                        "--db",
                        str(path),
                        *args,
                    ],
                    capture_output=True,
                    check=False,
                )
                self.assertNotEqual(result.returncode, 0)
                self.assertEqual(path.read_bytes(), before)


if __name__ == "__main__":
    unittest.main()
