"""Offline contract tests for the public scientific search."""

import http.client
import unittest
import urllib.error
from unittest.mock import patch

from search import BASE, HF_DATASETS, arxiv, doi_groups, get_bytes, search


class KnowledgeTests(unittest.TestCase):
    def test_partial_failure_and_hf_provenance(self):
        calls = []

        def fetch(url, params, headers=None):
            calls.append((url, params))
            if url == BASE["openalex"]:
                return {"results": [{"id": "https://openalex.org/W1", "title": "CFD"}]}
            if url == BASE["semantic_scholar"]:
                raise urllib.error.HTTPError(url, 429, "quota", {}, None)
            if url.endswith("/splits"):
                return {"splits": [{"config": "default", "split": "train"}]}
            if url.endswith("/search"):
                return {
                    "rows": [{"row_idx": 7, "row": {"text": "test"}}],
                    "partial": True,
                    "num_rows_total": 100,
                }
            self.fail("unexpected URL")

        result = search("finite volume pressure coupling", 2, [HF_DATASETS[0]], fetch)
        self.assertEqual(
            [s["status"] for s in result["sources"]], ["ok", "error", "ok"]
        )
        self.assertEqual(result["sources"][1]["http_status"], 429)
        self.assertEqual(result["records"][1]["id"], "7")
        self.assertEqual(
            result["records"][1]["evidence_kind"], "dataset_row_unverified"
        )
        self.assertEqual(result["status"], "unverified_candidates")
        self.assertEqual(calls[-1][1]["length"], 2)
        self.assertTrue(result["sources"][2]["partial"])
        self.assertEqual(result["sources"][2]["reported_matches"], 100)

    def test_provider_schema_drift_preserves_other_sources(self):
        for bad_provider in ("openalex", "semantic_scholar", HF_DATASETS[0]):
            with self.subTest(provider=bad_provider):

                def fetch(url, params, headers=None, *, bad_provider=bad_provider):
                    if url == BASE["openalex"]:
                        row = {"id": "https://openalex.org/W1"}
                        if bad_provider == "openalex":
                            row["best_oa_location"] = ["unexpected value"]
                        return {"results": [row]}
                    if url == BASE["semantic_scholar"]:
                        row = {"paperId": "p1"}
                        if bad_provider == "semantic_scholar":
                            row["externalIds"] = "unexpected value"
                        return {"data": [row]}
                    if url.endswith("/splits"):
                        return {"splits": [{"config": "default", "split": "train"}]}
                    return {
                        "rows": [
                            {
                                "row_idx": 7,
                                "row": []
                                if bad_provider == HF_DATASETS[0]
                                else {"text": "valid"},
                            }
                        ],
                    }

                result = search("finite volume", 2, [HF_DATASETS[0]], fetch)
                failures = [s for s in result["sources"] if s["status"] == "error"]
                self.assertEqual(
                    failures,
                    [
                        {
                            "name": bad_provider,
                            "status": "error",
                            "error_type": "TypeError",
                        }
                    ],
                )
                self.assertEqual(len(result["records"]), 2)

    def test_provider_page_contract_is_enforced(self):
        for provider in ("openalex", "semantic_scholar", HF_DATASETS[0]):
            for bad_shape in ({}, "", [None], None, "[]", [1], "overflow"):
                with self.subTest(provider=provider, shape=bad_shape):

                    def rows(name, valid, *, provider=provider, bad_shape=bad_shape):
                        if provider != name:
                            return [valid]
                        if bad_shape == "overflow":
                            return [valid, valid]
                        return bad_shape

                    def fetch(url, params, headers=None):
                        if url == BASE["openalex"]:
                            return {"results": rows("openalex", {"id": "W1"})}
                        if url == BASE["semantic_scholar"]:
                            return {"data": rows("semantic_scholar", {"paperId": "p1"})}
                        if url.endswith("/splits"):
                            return {"splits": [{"config": "default", "split": "train"}]}
                        return {"rows": rows(HF_DATASETS[0], {"row_idx": 7, "row": {}})}

                    result = search("finite volume", 1, [HF_DATASETS[0]], fetch)
                    failures = [
                        v["name"] for v in result["sources"] if v["status"] == "error"
                    ]
                    self.assertEqual(failures, [provider])
                    self.assertEqual(len(result["records"]), 2)

    def test_invalid_provider_identifiers_do_not_poison_other_sources(self):
        for provider in ("openalex", "semantic_scholar", HF_DATASETS[0]):
            bad_values = (None, True, 1, [], "", " ", "x" * 2001)
            if provider == HF_DATASETS[0]:
                bad_values = (None, True, -1, 1.5, "7", [], "")
            for bad in bad_values:
                with self.subTest(provider=provider, bad_type=type(bad).__name__):

                    def fetch(url, params, headers=None, *, bad=bad, provider=provider):
                        if url == BASE["openalex"]:
                            return {
                                "results": [
                                    {"id": bad if provider == "openalex" else "W1"}
                                ]
                            }
                        if url == BASE["semantic_scholar"]:
                            return {
                                "data": [
                                    {
                                        "paperId": bad
                                        if provider == "semantic_scholar"
                                        else "p1"
                                    }
                                ]
                            }
                        if url.endswith("/splits"):
                            return {"splits": [{"config": "default", "split": "train"}]}
                        return {
                            "rows": [
                                {
                                    "row_idx": bad if provider == HF_DATASETS[0] else 7,
                                    "row": {},
                                }
                            ]
                        }

                    result = search("finite volume", 1, [HF_DATASETS[0]], fetch)
                    self.assertEqual(
                        [
                            x["name"]
                            for x in result["sources"]
                            if x["status"] == "error"
                        ],
                        [provider],
                    )
                    self.assertEqual(len(result["records"]), 2)

    def test_arxiv_rejects_overlong_page(self):
        body = (
            b'<feed xmlns="http://www.w3.org/2005/Atom">'
            + (b"<entry><id>https://arxiv.org/abs/2501.12345</id></entry>" * 2)
            + b"</feed>"
        )
        with self.assertRaises(ValueError):
            arxiv("finite volume", 1, lambda *args: body)

    def test_truncated_response_is_a_provider_failure(self):
        def fetch(url, params, headers=None):
            if url == BASE["openalex"]:
                return get_bytes(url, params, headers)
            return {"data": [{"paperId": "p1"}]}

        with patch("search.urllib.request.build_opener") as opener:
            response = opener.return_value.open.return_value.__enter__.return_value
            response.read.side_effect = http.client.IncompleteRead(b"partial", 8)
            result = search("finite volume", fetch=fetch)
        self.assertEqual(
            [source["status"] for source in result["sources"]], ["error", "ok"]
        )
        self.assertEqual([row["id"] for row in result["records"]], ["p1"])

    def test_invalid_queries_and_sources_do_not_contact_network(self):
        def fetch(*args):
            self.fail("unexpected network access")

        for query, limit, datasets in [
            ("", 5, []),
            ("x" * 301, 5, []),
            ("CFD", 11, []),
            ("CFD", 5, ["unknown/dataset"]),
        ]:
            with (
                self.subTest(query=query, limit=limit, datasets=datasets),
                self.assertRaises(ValueError),
            ):
                search(query, limit, datasets, fetch)

    def test_bibliographic_metadata_is_not_a_qualified_solution(self):
        def fetch(url, params, headers=None):
            if url == BASE["openalex"]:
                return {"results": []}
            return {
                "data": [
                    {
                        "paperId": "p1",
                        "title": "A numerical method",
                        "externalIds": {"DOI": "10.0000/example"},
                    }
                ]
            }

        result = search("finite volume", fetch=fetch)
        self.assertEqual(result["records"][0]["doi"], "10.0000/example")
        self.assertEqual(result["records"][0]["evidence_kind"], "abstract_and_metadata")
        self.assertEqual(result["status"], "unverified_candidates")

    def test_arxiv_atom_and_provenance(self):
        def fetch(url, params):
            self.assertEqual(url, BASE["arxiv"])
            self.assertEqual(params["max_results"], 2)
            return b"""<feed xmlns="http://www.w3.org/2005/Atom"
                xmlns:a="http://arxiv.org/schemas/atom">
                <entry><id>https://arxiv.org/abs/2501.12345</id>
                <title>Finite volume method</title>
                <published>2025-01-01</published><summary>Test</summary>
                <a:doi>10.1234/example</a:doi></entry></feed>"""

        records = arxiv("finite volume", 2, fetch)
        self.assertEqual(records[0]["evidence_kind"], "preprint_abstract")
        self.assertEqual(records[0]["doi"], "10.1234/example")

    def test_arxiv_rejects_doctype(self):
        with self.assertRaises(ValueError):
            arxiv("CFD", 1, lambda *args: b"<!DOCTYPE feed><feed/>")

    def test_doi_group_retains_provenance(self):
        records = [
            {"source": "a", "doi": "https://doi.org/10.1234/Example"},
            {"source": "b", "doi": "10.1234/example"},
            {"source": "c", "doi": None},
        ]
        self.assertEqual(doi_groups(records), {"10.1234/example": [0, 1]})
        self.assertEqual(len(records), 3)

    def test_all_sources_fail(self):
        def fetch(*args):
            raise OSError("network unavailable")

        result = search("finite volume", fetch=fetch)
        self.assertEqual(result["records"], [])
        self.assertTrue(all(s["status"] == "error" for s in result["sources"]))


if __name__ == "__main__":
    unittest.main()
