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
Schema version must be the integer 1; identifiers and source locators over
2,000 characters are rejected rather than truncated, and blank provenance
identifiers are rejected before any append. Optional identity fields may be
null, but identity values cannot be numeric or Boolean. Descriptive title text remains
bounded to 2,000 characters.
Successful-provider counts must match retained candidate records independently
for each provider; failed providers cannot claim a positive candidate count.
A zero-result successful search is still a valid observation. For dataset
searches, the declared configuration and split must be nonblank strings, and
each candidate must preserve the exact pair declared for its own provider;
a contradictory or missing locator rejects the report before any append.
A candidate with a dataset locator must retain the producer's
`dataset_row_unverified` evidence kind; a bibliographic or other evidence
label cannot replace it. Registered archive providers must retain coverage
even with zero returned rows; removing all coverage fields does not turn an
archive row into bibliographic evidence. The three registered bibliographic
providers retain their producer-specific evidence kinds and cannot claim
dataset coverage. Unregistered schema-1 sources remain subject to the
existing locator and evidence consistency checks.
Coverage flags must be typed (Boolean or null), reported matches must be a
nonnegative integer at least as large as the retained page count or null, and
failed providers may not claim successful coverage. Missing remains unknown;
a non-partial provider result can still be a bounded first page.
The DOI is normalized and indexed, but results are not merged or promoted to
scientific evidence. A Hugging Face row number is a locator in the observed
split, not a stable paper identifier. Dataset row indices must be canonical
nonnegative decimal strings and unique within each provider/config/split per
run; later retrieval observations of the same row remain valid. Searches are literal Unicode case-insensitive
substring matches (equivalent Unicode spellings match; accents are retained) over query, title and DOI, newest first; not BM25 or vector
retrieval. Full-text rights, retrieval ranking, cache eviction, shared storage,
and durable reviewed solution dossiers remain separate work.

The CLI rejects duplicate JSON keys, non-finite numbers and excessive nesting
before opening the history database. The dedicated SQLite file is initialized
only when its version is zero and its schema empty; version 1 must match the
canonical history schema. Unknown objects, triggers or missing indexes are
rejected, not repaired. Schema creation and the appended run are one atomic
transaction; a failed write cannot leave a partial schema or run. Read-only
commands also reject incompatible schemas. Do not select an unrelated SQLite
file, or customize the history schema in place.
