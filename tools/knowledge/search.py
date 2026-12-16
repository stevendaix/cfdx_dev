"""Bounded public scientific search. No solver code is sent to providers."""

import argparse
import json
import os
import sys
import urllib.error
import urllib.parse
import urllib.request
from pathlib import Path

BASE = {
    "openalex": "https://api.openalex.org/works",
    "semantic_scholar": "https://api.semanticscholar.org/graph/v1/paper/search",
    "hf": "https://datasets-server.huggingface.co",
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


class NoRedirect(urllib.request.HTTPRedirectHandler):
    def redirect_request(self, req, fp, code, msg, headers, newurl):
        return None


def get_json(url, params, headers=None):
    """Fixed provider URLs only; do not follow redirects with credentials."""
    req = urllib.request.Request(
        url + "?" + urllib.parse.urlencode(params),
        headers={"User-Agent": "CFDX-Knowledge/0.1", **(headers or {})},
    )
    opener = urllib.request.build_opener(NoRedirect())
    with opener.open(req, timeout=20) as response:
        body = response.read(MAX_BYTES + 1)
    if len(body) > MAX_BYTES:
        raise ValueError("provider response exceeds size limit")
    return json.loads(body)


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
            "id": w["id"],
            "doi": w.get("doi"),
            "title": w.get("title"),
            "year": w.get("publication_year"),
            "url": (w.get("best_oa_location") or {}).get("landing_page_url") or w["id"],
            "evidence_kind": "bibliographic_metadata",
        }
        for w in data["results"]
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
            "id": w["paperId"],
            "doi": (w.get("externalIds") or {}).get("DOI"),
            "title": w.get("title"),
            "year": w.get("year"),
            "url": w.get("url"),
            "open_pdf": (w.get("openAccessPdf") or {}).get("url"),
            "abstract": w.get("abstract"),
            "evidence_kind": "abstract_and_metadata",
        }
        for w in data["data"]
    ]


def hf_search(query, limit, dataset, fetch=get_json):
    if dataset not in HF_DATASETS:
        raise ValueError("dataset not registered")
    splits = fetch(BASE["hf"] + "/splits", {"dataset": dataset})
    choices = splits["splits"]
    if not choices:
        raise ValueError("no searchable split reported")
    # Explicit bounded probe, not a claim of exhaustive coverage.
    split = choices[0]
    params = {
        "dataset": dataset,
        "config": split["config"],
        "split": split["split"],
        "query": query,
        "offset": 0,
        "length": limit,
    }
    data = fetch(BASE["hf"] + "/search", params)
    return [
        {
            "source": dataset,
            "id": str(row["row_idx"]),
            "url": "https://huggingface.co/datasets/" + dataset,
            "config": split["config"],
            "split": split["split"],
            "evidence_kind": "dataset_row_unverified",
            "row": row["row"],
        }
        for row in data["rows"]
    ]


def search(query, limit=5, datasets=(), fetch=get_json):
    if not query.strip() or len(query) > 300 or not 1 <= limit <= 10:
        raise ValueError(
            "use a public scientific query of 1–300 characters and limit 1–10"
        )
    jobs = [
        ("openalex", lambda: openalex(query, limit, fetch)),
        ("semantic_scholar", lambda: semantic_scholar(query, limit, fetch)),
    ]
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
            result["sources"].append(
                {"name": name, "status": "ok", "count": len(records)}
            )
            result["records"].extend(records)
        except urllib.error.HTTPError as error:
            result["sources"].append(
                {"name": name, "status": "error", "http_status": error.code}
            )
        except (OSError, ValueError, KeyError, TypeError) as error:
            # Do not log request URLs, keys, or provider response bodies.
            result["sources"].append(
                {"name": name, "status": "error", "error_type": type(error).__name__}
            )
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
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    result = search(args.query, args.limit, args.hf)
    output = json.dumps(result, ensure_ascii=False, indent=2)
    if args.output:
        with args.output.open("x", encoding="utf-8") as file:
            file.write(output + "\n")
    else:
        print(output)
    return 0 if any(s["status"] == "ok" for s in result["sources"]) else 2


if __name__ == "__main__":
    sys.exit(main())
