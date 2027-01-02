"""Local scientific metadata history; no network, raw corpus, or solver writes."""

import argparse
import json
import math
import sqlite3
import unicodedata
from collections import Counter
from contextlib import closing
from datetime import datetime, timezone
from pathlib import Path

if __package__:
    from .search import HF_DATASETS
else:
    from search import HF_DATASETS

# Known producers have fixed evidence classes. Keep generic schema-1 archive
# providers extensible, but never let stripped coverage reclassify a registered
# dataset as a paper, or a bibliographic source as a dataset.
PROVIDER_EVIDENCE_KINDS = {
    "openalex": "bibliographic_metadata",
    "semantic_scholar": "abstract_and_metadata",
    "arxiv": "preprint_abstract",
    **dict.fromkeys(HF_DATASETS, "dataset_row_unverified"),
}

MAX_INPUT = 32 * 1024 * 1024
MAX_FIELD_LENGTH = 2000
# These values identify the source, record or dataset location. Never shorten
# them into a different identifier; reject the whole report before writing.
IDENTITY_FIELDS = frozenset(
    {"name", "source", "id", "doi", "url", "config", "split", "evidence_kind"}
)
FIELDS = (
    "source",
    "id",
    "doi",
    "title",
    "year",
    "url",
    "config",
    "split",
    "evidence_kind",
)
SOURCE_FIELDS = (
    "name",
    "status",
    "count",
    "http_status",
    "error_type",
    "config",
    "split",
    "partial",
    "reported_matches",
    "scope",
)
DDL = """
CREATE TABLE IF NOT EXISTS research_run (
    id INTEGER PRIMARY KEY,
    observed_at TEXT NOT NULL,
    query TEXT NOT NULL,
    sources_json TEXT NOT NULL
);
CREATE TABLE IF NOT EXISTS candidate (
    run_id INTEGER NOT NULL REFERENCES research_run(id),
    ordinal INTEGER NOT NULL,
    doi TEXT,
    title TEXT,
    metadata_json TEXT NOT NULL,
    PRIMARY KEY (run_id, ordinal)
);
CREATE INDEX IF NOT EXISTS candidate_doi ON candidate(doi);
"""


def scalar_metadata(item, fields):
    if not isinstance(item, dict):
        raise TypeError("metadata must be an object")
    result = {}
    for key in fields:
        value = item.get(key)
        if key in IDENTITY_FIELDS and value is not None and not isinstance(value, str):
            raise ValueError(f"invalid metadata identity type: {key}")
        if value is None or isinstance(value, (bool, int)):
            result[key] = value
        elif isinstance(value, str):
            if key in IDENTITY_FIELDS and len(value) > MAX_FIELD_LENGTH:
                raise ValueError(f"metadata identity too long: {key}")
            result[key] = value[:MAX_FIELD_LENGTH]
        else:
            raise ValueError(f"invalid metadata field: {key}")
    return result


def normalized_doi(value):
    if not isinstance(value, str):
        return None
    value = value.strip().lower()
    for prefix in ("https://doi.org/", "http://doi.org/", "doi:"):
        value = value.removeprefix(prefix)
    return value if value.startswith("10.") and "/" in value else None


def split_locator(item):
    locator = (item["config"], item["split"])
    if not all(isinstance(value, str) and value.strip() for value in locator):
        raise ValueError("dataset requires nonblank config and split")
    return locator


def schema_objects(db):
    return db.execute(
        "SELECT type,name,tbl_name,sql FROM main.sqlite_schema ORDER BY type,name"
    ).fetchall()


def verify_schema(db):
    """Accept only the dedicated, canonical schema; never repair unknown files."""
    with closing(sqlite3.connect(":memory:")) as reference:
        reference.executescript(DDL)
        expected = schema_objects(reference)
    if schema_objects(db) != expected:
        raise ValueError("incompatible knowledge database objects")
    if db.execute("SELECT 1 FROM temp.sqlite_schema LIMIT 1").fetchone():
        raise ValueError("temporary schema shadows knowledge database")


def initialize(db):
    # Called under the same explicit transaction as the first insert.
    version = db.execute("PRAGMA main.user_version").fetchone()[0]
    if version == 0:
        if schema_objects(db):
            raise ValueError("refusing to initialize a nonempty database")
        # executescript would implicitly commit the caller's transaction.
        for statement in DDL.split(";"):
            if statement.strip():
                db.execute(statement)
        db.execute("PRAGMA main.user_version = 1")
    elif version != 1:
        raise ValueError("unsupported knowledge database schema")
    verify_schema(db)


def ingest(db, report):
    """Append one retrieval attempt, including failures; do not store corpus text."""
    if (
        not isinstance(report, dict)
        or type(report.get("schema")) is not int
        or report["schema"] != 1
    ):
        raise ValueError("unsupported retrieval report")
    if report.get("status") != "unverified_candidates":
        raise ValueError("expected unverified scientific candidates")
    query = report.get("query")
    if not isinstance(query, str) or not query.strip() or len(query) > 300:
        raise ValueError("invalid query")
    sources = report.get("sources")
    records = report.get("records")
    if not isinstance(sources, list) or not 1 <= len(sources) <= 100:
        raise ValueError("invalid sources")
    if not isinstance(records, list) or len(records) > 1000:
        raise ValueError("invalid records")
    statuses = [scalar_metadata(item, SOURCE_FIELDS) for item in sources]
    names = set()
    dataset_locators = {}
    for item in statuses:
        name = item["name"]
        if not isinstance(name, str) or not name.strip() or name in names:
            raise ValueError("invalid or duplicate source")
        if item["status"] not in ("ok", "error"):
            raise ValueError("invalid provider status")
        count = item["count"]
        if item["status"] == "ok":
            if type(count) is not int or count < 0:
                raise ValueError("successful provider requires a nonnegative count")
        elif count is not None and (type(count) is not int or count != 0):
            raise ValueError("failed provider cannot report candidates")
        coverage = ("config", "split", "partial", "reported_matches", "scope")
        has_coverage = any(item[key] is not None for key in coverage)
        expected_kind = PROVIDER_EVIDENCE_KINDS.get(name)
        if item["status"] == "ok":
            if expected_kind == "dataset_row_unverified" and not has_coverage:
                raise ValueError("registered dataset lacks provider coverage")
            if expected_kind not in (None, "dataset_row_unverified") and has_coverage:
                raise ValueError(
                    "bibliographic provider cannot report dataset coverage"
                )
        if has_coverage:
            if item["status"] != "ok":
                raise ValueError("failed provider cannot report dataset coverage")
            dataset_locators[name] = split_locator(item)
            if item["scope"] not in (None, "first_listed_split_first_page"):
                raise ValueError("invalid dataset coverage scope")
            if item["partial"] is not None and type(item["partial"]) is not bool:
                raise ValueError("invalid dataset partial indicator")
            reported = item["reported_matches"]
            if reported is not None and (type(reported) is not int or reported < count):
                raise ValueError("invalid dataset reported match count")
        names.add(name)
    successful = {item["name"] for item in statuses if item["status"] == "ok"}
    candidates = [scalar_metadata(item, FIELDS) for item in records]
    dataset_rows = set()
    for item in candidates:
        if item["source"] not in successful or not isinstance(item["id"], str):
            raise ValueError("candidate lacks successful source provenance")
        if (
            not item["id"].strip()
            or not isinstance(item["evidence_kind"], str)
            or not item["evidence_kind"].strip()
        ):
            raise ValueError("candidate lacks identifier or evidence kind")
        expected_kind = PROVIDER_EVIDENCE_KINDS.get(item["source"])
        if expected_kind is not None and item["evidence_kind"] != expected_kind:
            raise ValueError("candidate evidence kind differs from registered provider")
        if (
            item["evidence_kind"] == "dataset_row_unverified"
            or item["source"] in dataset_locators
            or item["config"] is not None
            or item["split"] is not None
        ):
            if item["evidence_kind"] != "dataset_row_unverified":
                raise ValueError("dataset row has incompatible evidence kind")
            locator = split_locator(item)
            if locator != dataset_locators.get(item["source"]):
                raise ValueError(
                    "candidate dataset locator differs from provider coverage"
                )
            row_id = item["id"]
            # The producer's identifier is str(nonnegative integer).
            # Reject aliases (leading zero, Unicode numeral, signs) rather
            # than silently merging or duplicating a dataset row.
            if (
                not row_id.isascii()
                or not row_id.isdecimal()
                or (len(row_id) > 1 and row_id.startswith("0"))
            ):
                raise ValueError("invalid dataset row identifier")
            identity = (item["source"], *locator, row_id)
            if identity in dataset_rows:
                raise ValueError("duplicate dataset row identifier in run")
            dataset_rows.add(identity)
        if item["title"] is not None and not isinstance(item["title"], str):
            raise ValueError("invalid title")
    # Search reports count the retrieved records per successful provider,
    # including zero-result searches. A matching grand total is insufficient.
    counts = Counter(item["source"] for item in candidates)
    for item in statuses:
        if item["status"] == "ok" and counts[item["name"]] != item["count"]:
            raise ValueError("provider count does not match candidate records")
    if db.in_transaction:
        raise ValueError("history ingest requires its own transaction")
    db.execute("PRAGMA foreign_keys = ON")
    if db.execute("PRAGMA foreign_keys").fetchone()[0] != 1:
        raise ValueError("foreign key enforcement unavailable")
    with db:
        db.execute("BEGIN IMMEDIATE")
        initialize(db)
        cursor = db.execute(
            "INSERT INTO research_run(observed_at,query,sources_json) VALUES(?,?,?)",
            (
                datetime.now(timezone.utc).isoformat(),
                query,
                json.dumps(statuses, ensure_ascii=False),
            ),
        )
        run_id = cursor.lastrowid
        db.executemany(
            "INSERT INTO candidate VALUES(?,?,?,?,?)",
            [
                (
                    run_id,
                    ordinal,
                    normalized_doi(item["doi"]),
                    item["title"],
                    json.dumps(item, ensure_ascii=False),
                )
                for ordinal, item in enumerate(candidates)
            ],
        )
    return {"run_id": run_id, "candidates": len(candidates)}


def search_fold(text):
    """Fold Unicode case and canonical equivalents; do not strip accents."""
    if text is None:
        return None
    if text.isascii():
        return text.lower()
    return unicodedata.normalize("NFC", unicodedata.normalize("NFC", text).casefold())


def lookup(db, term="", limit=20):
    """Literal substring lookup, newest first; not a relevance or quality score."""
    if not isinstance(term, str) or len(term) > 300 or not 1 <= limit <= 100:
        raise ValueError("invalid lookup")
    db.create_function("knowledge_fold", 1, search_fold, deterministic=True)
    needle = search_fold(term)
    # In UTF-8, equal character and byte counts mean ASCII. In UTF-16
    # nonempty input takes the Unicode path. The folded needle is the same.
    rows = db.execute(
        """
        SELECT r.id,r.observed_at,r.query,c.doi,c.metadata_json
        FROM candidate c JOIN research_run r ON r.id=c.run_id
        WHERE instr(CASE WHEN length(CAST(r.query AS BLOB))=length(r.query)
                       THEN lower(r.query) ELSE knowledge_fold(r.query) END,?)>0
           OR instr(CASE WHEN length(CAST(c.title AS BLOB))=length(c.title)
                       THEN lower(c.title) ELSE knowledge_fold(c.title) END,?)>0
           OR instr(CASE WHEN length(CAST(c.doi AS BLOB))=length(c.doi)
                       THEN lower(c.doi) ELSE knowledge_fold(c.doi) END,?)>0
        ORDER BY r.id DESC,c.ordinal ASC LIMIT ?
        """,
        (needle, needle, needle, limit),
    )
    return [
        {
            "run_id": run_id,
            "observed_at": observed_at,
            "query": query,
            "normalized_doi": doi,
            "status": "unverified_candidate",
            "metadata": json.loads(metadata),
        }
        for run_id, observed_at, query, doi, metadata in rows
    ]


def history(db, limit=20):
    if not 1 <= limit <= 100:
        raise ValueError("invalid limit")
    rows = db.execute(
        """
        SELECT id,observed_at,query,sources_json FROM research_run
        ORDER BY id DESC LIMIT ?
        """,
        (limit,),
    )
    return [
        {
            "run_id": run_id,
            "observed_at": observed_at,
            "query": query,
            "sources": json.loads(sources),
        }
        for run_id, observed_at, query, sources in rows
    ]


def decode_report(body):
    """Reject ambiguous JSON before touching even an existing history file."""

    def unique_object(pairs):
        result = {}
        for key, value in pairs:
            if key in result:
                raise ValueError("duplicate key in retrieval report")
            result[key] = value
        return result

    def finite_float(value):
        result = float(value)
        if not math.isfinite(result):
            raise ValueError("nonfinite number in retrieval report")
        return result

    def reject_constant(_value):
        raise ValueError("nonfinite number in retrieval report")

    try:
        return json.loads(
            body,
            object_pairs_hook=unique_object,
            parse_float=finite_float,
            parse_constant=reject_constant,
        )
    except RecursionError as exc:
        raise ValueError("retrieval report nesting too deep") from exc


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--db", required=True, type=Path)
    sub = parser.add_subparsers(dest="command", required=True)
    add = sub.add_parser("ingest")
    add.add_argument("report", type=Path)
    add.add_argument("--public-metadata", action="store_true", required=True)
    find = sub.add_parser("find")
    find.add_argument("term")
    find.add_argument("--limit", type=int, default=20)
    recent = sub.add_parser("history")
    recent.add_argument("--limit", type=int, default=20)
    args = parser.parse_args()
    if args.command == "ingest":
        with args.report.open("rb") as file:
            body = file.read(MAX_INPUT + 1)
        if len(body) > MAX_INPUT:
            parser.error("report exceeds input size limit")
        report = decode_report(body)
        with closing(sqlite3.connect(args.db)) as db:
            result = ingest(db, report)
    else:
        uri = args.db.resolve().as_uri() + "?mode=ro"
        with closing(sqlite3.connect(uri, uri=True)) as db:
            if db.execute("PRAGMA user_version").fetchone()[0] != 1:
                parser.error("unsupported knowledge database schema")
            verify_schema(db)
            if args.command == "find":
                result = lookup(db, args.term, args.limit)
            else:
                result = history(db, args.limit)
    print(json.dumps(result, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
