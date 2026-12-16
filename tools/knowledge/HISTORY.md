# Cumulative scientific search history (issue #1272)

Independent companion to the federated retrieval CLI. Python 3.10+, standard
library only. The history ingests the schema-1 search JSON report and stores
a bounded allowlist of public bibliographic metadata, provider status,
coverage, and local observation time. No raw HF rows, abstracts, or full text
are retained. Metadata rights and provider conditions still apply.

    python tools/knowledge/history.py --db /private/path/knowledge.sqlite ingest /private/path/results.json --public-metadata
    python tools/knowledge/history.py --db /private/path/knowledge.sqlite find "pressure"
    python tools/knowledge/history.py --db /private/path/knowledge.sqlite history

Use an operator-selected private local database and public generic queries.
Do not commit the SQLite database or raw provider output. The confirmation
flag is not a confidentiality filter. Each ingestion appends a run, including
failed searches; repeat runs are intentionally preserved as observations.
The DOI is normalized and indexed, but results are not merged or promoted to
scientific evidence. A Hugging Face row number is a locator in the observed
split, not a stable paper identifier. Searches are literal Unicode case-insensitive
substring matches (equivalent Unicode spellings match; accents are retained) over query, title and DOI, newest first; not BM25 or vector
retrieval. Full-text rights, retrieval ranking, cache eviction, shared storage,
and durable reviewed solution dossiers remain separate work.
