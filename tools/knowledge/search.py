"""Bounded public scientific search. No solver code is sent to providers."""

import argparse
import http.client
import json
import math
import os
import sys
import urllib.error
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
from pathlib import Path

BASE = {
    "openalex": "https://api.openalex.org/works",
    "semantic_scholar": "https://api.semanticscholar.org/graph/v1/paper/search",
    "hf": "https://datasets-server.huggingface.co",
    "arxiv": "https://export.arxiv.org/api/query",
}
HF_DATASETS = (
    "OpenSciLM/OpenScholar-DataStore-V2",
    "laion/Scientific-Summaries",
    "jedibear/s2orc_full",
    "jedibear/s2orc_arxiv",
    "allenai/peS2o",
    "scientifi-papers/scientific-papers",
    "ConMoo/ChatCFD_dataset",
)
MAX_BYTES = 8 * 1024 * 1024
MAX_JSON_NESTING = 128


class NoRedirect(urllib.request.HTTPRedirectHandler):
    def redirect_request(self, req, fp, code, msg, headers, newurl):
        return None


def get_bytes(url, params, headers=None):
    """Fixed provider URLs only; do not follow redirects with credentials."""
    req = urllib.request.Request(
        url + "?" + urllib.parse.urlencode(params),
        headers={"User-Agent": "CFDX-Knowledge/0.1", **(headers or {})},
    )
    opener = urllib.request.build_opener(NoRedirect())
    try:
        with opener.open(req, timeout=20) as response:
            body = response.read(MAX_BYTES + 1)
            # HTTPResponse.read(amt) can return a short, even parseable,
            # response without raising IncompleteRead for Content-Length
            # framing. A remaining declared length proves truncation unless
            # we deliberately reached the bounded read limit.
            remaining = getattr(response, "length", None)
            if len(body) <= MAX_BYTES and type(remaining) is int and remaining > 0:
                raise OSError("provider returned an incomplete HTTP response")
    except http.client.HTTPException as error:
        raise OSError(
            "provider returned an incomplete or invalid HTTP response"
        ) from error
    if len(body) > MAX_BYTES:
        raise ValueError("provider response exceeds size limit")
    return body


def reject_json_constant(_value):
    raise ValueError("provider JSON contains a non-finite number")


def finite_json_float(value):
    number = float(value)
    if not math.isfinite(number):
        raise ValueError("provider JSON contains a non-finite number")
    return number


def unique_json_object(pairs):
    result = {}
    for key, value in pairs:
        if key in result:
            raise ValueError("provider JSON contains a duplicate object key")
        result[key] = value
    return result


def check_json_nesting(value, depth=0):
    if isinstance(value, str):
        # JSON escaped lone surrogates decode as Python strings but cannot be
        # represented in UTF-8 evidence output. Reject them before reporting
        # provider coverage, while preserving valid combined surrogate pairs.
        try:
            value.encode("utf-8", errors="strict")
        except UnicodeEncodeError as error:
            raise ValueError("provider JSON contains invalid Unicode") from error
    elif isinstance(value, (dict, list)):
        if depth >= MAX_JSON_NESTING:
            raise ValueError("provider JSON exceeds nesting limit")
        if isinstance(value, dict):
            for key in value:
                check_json_nesting(key, depth + 1)
            children = value.values()
        else:
            children = value
        for child in children:
            check_json_nesting(child, depth + 1)


def get_json(url, params, headers=None):
    """Reject non-JSON values and ambiguous keys before evidence extraction."""
    try:
        result = json.loads(
            get_bytes(url, params, headers),
            parse_constant=reject_json_constant,
            parse_float=finite_json_float,
            object_pairs_hook=unique_json_object,
        )
        check_json_nesting(result)
        return result
    except RecursionError as error:
        raise ValueError("provider JSON nesting exceeds parser capacity") from error


def json_object(value, *, optional=False):
    """Treat a provider shape change as a source error, not a local failure."""
    if value is None and optional:
        return {}
    if not isinstance(value, dict):
        raise TypeError("expected provider JSON object")
    return value


def provider_rows(value, limit=None):
    """Require a list of objects and honor the requested result-page bound."""
    if not isinstance(value, list):
        raise TypeError("expected provider JSON array")
    if limit is not None and len(value) > limit:
        raise ValueError("provider page exceeds requested limit")
    return [json_object(row) for row in value]


def provider_identifier(value):
    """Retain source identifiers exactly; reject missing or lossy locators."""
    if not isinstance(value, str) or not value.strip() or len(value) > 2000:
        raise ValueError("invalid provider identifier")
    return value


def dataset_row_identifier(value):
    if type(value) is not int or value < 0:
        raise ValueError("invalid dataset row index")
    return provider_identifier(str(value))


def openalex(query, limit, fetch=get_json):
    key = os.environ.get("OPENALEX_API_KEY")
    headers = {"Authorization": "Bearer " + key} if key else {}
    data = fetch(
        BASE["openalex"],
        {
            "search": query,
            "per_page": limit,
            "select": "id,doi,title,publication_year,open_access,best_oa_location",
        },
        headers,
    )
    return [
        {
            "source": "openalex",
            "id": provider_identifier(w["id"]),
            "doi": w.get("doi"),
            "title": w.get("title"),
            "year": w.get("publication_year"),
            "url": json_object(w.get("best_oa_location"), optional=True).get(
                "landing_page_url"
            )
            or w["id"],
            "evidence_kind": "bibliographic_metadata",
        }
        for w in provider_rows(data["results"], limit)
    ]


def semantic_scholar(query, limit, fetch=get_json):
    key = os.environ.get("SEMANTIC_SCHOLAR_API_KEY")
    headers = {"x-api-key": key} if key else {}
    data = fetch(
        BASE["semantic_scholar"],
        {
            "query": query,
            "limit": limit,
            "fields": "title,year,url,externalIds,openAccessPdf,abstract",
        },
        headers,
    )
    return [
        {
            "source": "semantic_scholar",
            "id": provider_identifier(w["paperId"]),
            "doi": json_object(w.get("externalIds"), optional=True).get("DOI"),
            "title": w.get("title"),
            "year": w.get("year"),
            "url": w.get("url"),
            "open_pdf": json_object(w.get("openAccessPdf"), optional=True).get("url"),
            "abstract": w.get("abstract"),
            "evidence_kind": "abstract_and_metadata",
        }
        for w in provider_rows(data["data"], limit)
    ]


def arxiv(query, limit, fetch=get_bytes):
    # Quote a generic query as a phrase; never submit arbitrary API syntax.
    terms = query.replace('"', " ").strip()
    body = fetch(
        BASE["arxiv"],
        {"search_query": f'all:"{terms}"', "start": 0, "max_results": limit},
    )
    text = body.decode("utf-8-sig")
    if "<!DOCTYPE" in text.upper() or "<!ENTITY" in text.upper():
        raise ValueError("unexpected XML declaration")
    root = ET.fromstring(text)
    atom = "{http://www.w3.org/2005/Atom}"
    arxiv_ns = "{http://arxiv.org/schemas/atom}"
    if root.tag != atom + "feed":
        raise ValueError("expected Atom feed")
    records = []
    entries = root.findall(atom + "entry")
    if len(entries) > limit:
        raise ValueError("provider page exceeds requested limit")
    for entry in entries:
        identifier = entry.findtext(atom + "id")
        title = entry.findtext(atom + "title", "")
        if not identifier or not identifier.startswith(
            ("https://arxiv.org/abs/", "http://arxiv.org/abs/")
        ):
            raise ValueError("unexpected arXiv identifier")
        records.append(
            {
                "source": "arxiv",
                "id": identifier,
                "doi": entry.findtext(arxiv_ns + "doi"),
                "title": " ".join(title.split()),
                "year": entry.findtext(atom + "published", "")[:4],
                "url": identifier,
                "abstract": entry.findtext(atom + "summary"),
                "evidence_kind": "preprint_abstract",
            }
        )
    return records


def doi_groups(records):
    """Group matching DOI records without discarding source provenance."""
    groups = {}
    for index, record in enumerate(records):
        doi = record.get("doi")
        if not isinstance(doi, str):
            continue
        key = doi.strip().lower()
        for prefix in ("https://doi.org/", "http://doi.org/", "doi:"):
            key = key.removeprefix(prefix)
        if key.startswith("10.") and "/" in key:
            groups.setdefault(key, []).append(index)
    return groups


def hf_search(query, limit, dataset, fetch=get_json):
    if dataset not in HF_DATASETS:
        raise ValueError("dataset not registered")
    splits = fetch(BASE["hf"] + "/splits", {"dataset": dataset})
    choices = provider_rows(splits["splits"])
    if not choices:
        raise ValueError("no searchable split reported")
    # Explicit bounded probe, not a claim of exhaustive coverage.
    split = choices[0]
    params = {
        "dataset": dataset,
        "config": provider_identifier(split["config"]),
        "split": provider_identifier(split["split"]),
        "query": query,
        "offset": 0,
        "length": limit,
    }
    data = fetch(BASE["hf"] + "/search", params)
    records = [
        {
            "source": dataset,
            "id": dataset_row_identifier(row["row_idx"]),
            "url": "https://huggingface.co/datasets/" + dataset,
            "config": provider_identifier(split["config"]),
            "split": provider_identifier(split["split"]),
            "evidence_kind": "dataset_row_unverified",
            "row": json_object(row["row"]),
        }
        for row in provider_rows(data["rows"], limit)
    ]
    # Missing metadata remains unknown. Reject contradictory or lossy coverage
    # rather than returning duplicated evidence or a misleading success.
    partial = data.get("partial")
    reported_matches = data.get("num_rows_total")
    if partial is not None and type(partial) is not bool:
        raise ValueError("invalid archive partial indicator")
    if reported_matches is not None and (
        type(reported_matches) is not int or reported_matches < len(records)
    ):
        raise ValueError("invalid archive reported match count")
    if len({record["id"] for record in records}) != len(records):
        raise ValueError("duplicate archive row index")
    return records, {
        "config": provider_identifier(split["config"]),
        "split": provider_identifier(split["split"]),
        "partial": partial,
        "reported_matches": reported_matches,
        "scope": "first_listed_split_first_page",
    }


def search(query, limit=5, datasets=(), fetch=get_json, *, include_arxiv=False):
    if not query.strip() or len(query) > 300 or not 1 <= limit <= 10:
        raise ValueError(
            "use a public scientific query of 1–300 characters and limit 1–10"
        )
    jobs = [
        ("openalex", lambda: openalex(query, limit, fetch)),
        ("semantic_scholar", lambda: semantic_scholar(query, limit, fetch)),
    ]
    if include_arxiv:
        jobs.append(("arxiv", lambda: arxiv(query, limit)))
    for dataset in dict.fromkeys(datasets):
        if dataset not in HF_DATASETS:
            raise ValueError("dataset not registered")
        jobs.append((dataset, lambda d=dataset: hf_search(query, limit, d, fetch)))
    result = {
        "schema": 1,
        "query": query,
        "status": "unverified_candidates",
        "sources": [],
        "records": [],
    }
    for name, run in jobs:
        try:
            records = run()
            coverage = {}
            if isinstance(records, tuple):
                records, coverage = records
            result["sources"].append(
                {"name": name, "status": "ok", "count": len(records), **coverage}
            )
            result["records"].extend(records)
        except urllib.error.HTTPError as error:
            result["sources"].append(
                {"name": name, "status": "error", "http_status": error.code}
            )
        except (OSError, ValueError, KeyError, TypeError, ET.ParseError) as error:
            # Do not log request URLs, keys, or provider response bodies.
            result["sources"].append(
                {"name": name, "status": "error", "error_type": type(error).__name__}
            )
    result["doi_groups"] = doi_groups(result["records"])
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("query", help="generic public scientific keywords only")
    parser.add_argument(
        "--public-query",
        action="store_true",
        required=True,
        help="confirm query contains no confidential information",
    )
    parser.add_argument("--limit", type=int, default=5)
    parser.add_argument("--hf", action="append", choices=HF_DATASETS, default=[])
    parser.add_argument("--arxiv", action="store_true")
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    result = search(args.query, args.limit, args.hf, include_arxiv=args.arxiv)
    output = json.dumps(result, ensure_ascii=False, indent=2)
    if args.output:
        with args.output.open("x", encoding="utf-8") as file:
            file.write(output + "\n")
    else:
        print(output)
    return 0 if any(s["status"] == "ok" for s in result["sources"]) else 2


if __name__ == "__main__":
    sys.exit(main())
