"""Offline contract tests for the public scientific search."""
import unittest
import urllib.error

from search import BASE, HF_DATASETS, search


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
                return {"rows": [{"row_idx": 7, "row": {"text": "test"}}]}
            self.fail("unexpected URL")

        result = search("finite volume pressure coupling", 2, [HF_DATASETS[0]], fetch)
        self.assertEqual([s["status"] for s in result["sources"]], ["ok", "error", "ok"])
        self.assertEqual(result["sources"][1]["http_status"], 429)
        self.assertEqual(result["records"][1]["id"], "7")
        self.assertEqual(result["records"][1]["evidence_kind"], "dataset_row_unverified")
        self.assertEqual(result["status"], "unverified_candidates")
        self.assertEqual(calls[-1][1]["length"], 2)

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

    def test_all_sources_fail(self):
        def fetch(*args):
            raise OSError("network unavailable")

        result = search("finite volume", fetch=fetch)
        self.assertEqual(result["records"], [])
        self.assertTrue(all(s["status"] == "error" for s in result["sources"]))


if __name__ == "__main__":
    unittest.main()
