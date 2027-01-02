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

    def test_archive_rows_match_producer_identity_contract(self):
        # Build a report using the exact current offline producer, not a
        # hand-translated dataset contract.
        from search import BASE, HF_DATASETS, search

        def fetch(url, params, headers=None):
            if url == BASE["openalex"]:
                return {"results": []}
            if url == BASE["semantic_scholar"]:
                return {"data": []}
            if url.endswith("/splits"):
                return {"splits": [{"config": "default", "split": "train"}]}
            return {
                "rows": [
                    {"row_idx": 0, "row": {"text": "never store"}},
                    {"row_idx": 7, "row": {"text": "never store"}},
                ],
                "partial": True,
                "num_rows_total": 10,
            }

        def make_report():
            return search("finite volume", 2, [HF_DATASETS[0]], fetch)

        for value in (
            "0",
            "00",
            "07",
            "-1",
            "+7",
            " 7",
            "7 ",
            "7.0",
            "７",
            "0e1",
            "row-seven",
        ):
            with self.subTest(value=value), closing(sqlite3.connect(":memory:")) as db:
                self.assertEqual(ingest(db, make_report())["candidates"], 2)
                report = make_report()
                report["records"][1]["id"] = value
                with self.assertRaises(ValueError):
                    ingest(db, report)
                self.assertEqual(len(history(db)), 1)
                self.assertEqual(len(lookup(db)), 2)

        # Archive locator evidence is not interchangeable with bibliographic
        # metadata, preprint abstracts, or any other claimed evidence kind.
        for kind in (
            "bibliographic_metadata",
            "abstract_and_metadata",
            "preprint_abstract",
            "verified_solution",
            "dataset_row_unverified ",
        ):
            with self.subTest(kind=kind), closing(sqlite3.connect(":memory:")) as db:
                self.assertEqual(ingest(db, make_report())["candidates"], 2)
                report = make_report()
                report["records"][1]["evidence_kind"] = kind
                with self.assertRaises(ValueError):
                    ingest(db, report)
                self.assertEqual(len(history(db)), 1)
                self.assertEqual(len(lookup(db)), 2)

        with closing(sqlite3.connect(":memory:")) as db:
            report = make_report()
            self.assertEqual(ingest(db, report)["candidates"], 2)
            # Same row index in later retrieval runs is a valid observation.
            self.assertEqual(ingest(db, make_report())["candidates"], 2)
            report = make_report()
            another = dict(report["sources"][-1], name="dataset/another")
            report["sources"].append(another)
            report["records"].extend(
                dict(row, source="dataset/another") for row in list(report["records"])
            )
            self.assertEqual(ingest(db, report)["candidates"], 4)
            self.assertNotIn("never store", str(lookup(db)))

    def test_registered_source_cannot_change_evidence_class(self):
        # The exact current producer supplies registered source identifiers.
        # Removing the complete locator must not turn its row into a paper.
        from copy import deepcopy

        from search import BASE, HF_DATASETS, arxiv, search

        def make_report(dataset, row_ids):
            def fetch(url, params, headers=None):
                if url == BASE["openalex"]:
                    return {"results": [{"id": "W1"}]}
                if url == BASE["semantic_scholar"]:
                    return {"data": [{"paperId": "S1"}]}
                if url.endswith("/splits"):
                    return {"splits": [{"config": "default", "split": "train"}]}
                return {
                    "rows": [{"row_idx": i, "row": {}} for i in row_ids],
                    "partial": False,
                    "num_rows_total": len(row_ids),
                }

            return search("finite volume", 2, [dataset], fetch)

        def strip_coverage(source):
            for field in ("config", "split", "partial", "reported_matches", "scope"):
                source.pop(field)

        for dataset in HF_DATASETS:
            for row_ids in ([], [0, 7]):
                with (
                    self.subTest(dataset=dataset, row_ids=row_ids),
                    closing(sqlite3.connect(":memory:")) as db,
                ):
                    report = make_report(dataset, row_ids)
                    ingest(db, report)
                    before = history(db), lookup(db)
                    changed = deepcopy(report)
                    strip_coverage(changed["sources"][-1])
                    for record in changed["records"][2:]:
                        record.pop("config")
                        record.pop("split")
                        record["evidence_kind"] = "bibliographic_metadata"
                    with self.assertRaisesRegex(ValueError, "lacks provider coverage"):
                        ingest(db, changed)
                    self.assertEqual((history(db), lookup(db)), before)

        report = make_report(HF_DATASETS[0], [0])
        # Include an actual offline Atom conversion from the third provider.
        preprint = arxiv(
            "finite volume",
            1,
            lambda *_: (
                b'<feed xmlns="http://www.w3.org/2005/Atom"><entry>'
                b"<id>https://arxiv.org/abs/1234.5678</id>"
                b"<title>Finite volume</title></entry></feed>"
            ),
        )
        report["sources"].append({"name": "arxiv", "status": "ok", "count": 1})
        report["records"].extend(preprint)
        for index in (0, 1, 3):
            with self.subTest(index=index), closing(sqlite3.connect(":memory:")) as db:
                ingest(db, report)
                before = history(db), lookup(db)
                changed = deepcopy(report)
                changed["records"][index]["evidence_kind"] = "verified_solution"
                with self.assertRaisesRegex(
                    ValueError, "differs from registered provider"
                ):
                    ingest(db, changed)
                self.assertEqual((history(db), lookup(db)), before)
                changed = deepcopy(report)
                changed["sources"][index].update(config="default", split="train")
                changed["records"][index].update(
                    id="0",
                    config="default",
                    split="train",
                    evidence_kind="dataset_row_unverified",
                )
                with self.assertRaisesRegex(
                    ValueError, "cannot report dataset coverage"
                ):
                    ingest(db, changed)
                self.assertEqual((history(db), lookup(db)), before)

    def test_archive_coverage_is_typed_and_bounded(self):
        def report():
            return {
                "schema": 1,
                "status": "unverified_candidates",
                "query": "finite volume",
                "sources": [
                    {
                        "name": "dataset/example",
                        "status": "ok",
                        "count": 2,
                        "config": "default",
                        "split": "train",
                        "scope": "first_listed_split_first_page",
                        "partial": False,
                        "reported_matches": 10,
                    },
                    {"name": "failed", "status": "error"},
                    {"name": "empty", "status": "ok", "count": 0},
                ],
                "records": [
                    {
                        "source": "dataset/example",
                        "id": str(i),
                        "config": "default",
                        "split": "train",
                        "evidence_kind": "dataset_row_unverified",
                    }
                    for i in [0, 7]
                ],
            }

        invalid = [
            (0, "partial", 1),
            (0, "partial", "false"),
            (0, "reported_matches", True),
            (0, "reported_matches", -1),
            (0, "reported_matches", 1),
            (0, "reported_matches", "10"),
            (0, "scope", "all_splits"),
            (0, "scope", 1),
            (1, "partial", False),
            (1, "reported_matches", 0),
            (1, "scope", "first_listed_split_first_page"),
            (1, "config", "default"),
            (1, "split", "train"),
            (2, "partial", False),
            (2, "reported_matches", 0),
        ]
        for index, key, value in invalid:
            with (
                self.subTest(key=key, value=value, provider=index),
                closing(sqlite3.connect(":memory:")) as db,
            ):
                ingest(db, report())
                malformed = report()
                malformed["sources"][index][key] = value
                with self.assertRaises(ValueError):
                    ingest(db, malformed)
                self.assertEqual(len(history(db)), 1)
                self.assertEqual(len(lookup(db)), 2)
        with closing(sqlite3.connect(":memory:")) as db:
            for partial, reported in [(None, None), (False, 10), (True, 2)]:
                valid = report()
                valid["sources"][0]["partial"] = partial
                valid["sources"][0]["reported_matches"] = reported
                ingest(db, valid)
                saved = history(db)[0]["sources"][0]
                self.assertIs(saved["partial"], partial)
                self.assertEqual(saved["reported_matches"], reported)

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
