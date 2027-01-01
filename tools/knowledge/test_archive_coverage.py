"""Coverage provenance must be internally consistent before reporting OK."""

import unittest

from search import BASE, HF_DATASETS, hf_search, search

DATASET = HF_DATASETS[0]
ROW = {"row_idx": 7, "row": {"text": "candidate"}}
PAGE = {"rows": [ROW], "partial": True, "num_rows_total": 9}
BAD = [
    {**PAGE, "partial": "false"},
    {**PAGE, "partial": 0},
    {**PAGE, "num_rows_total": -1},
    {**PAGE, "num_rows_total": 0},
    {**PAGE, "num_rows_total": True},
    {**PAGE, "num_rows_total": 9.0},
    {**PAGE, "num_rows_total": "9"},
    {**PAGE, "rows": [ROW, ROW]},
]


def transport(page):
    def fetch(url, params, headers=None):
        if url == BASE["hf"] + "/splits":
            return {"splits": [{"config": "default", "split": "train"}]}
        if url == BASE["hf"] + "/search":
            return page
        if url == BASE["openalex"]:
            return {"results": [{"id": "https://openalex.org/W1"}]}
        if url == BASE["semantic_scholar"]:
            return {"data": []}
        raise AssertionError(url)

    return fetch


class CoverageContract(unittest.TestCase):
    def test_bad_coverage_rejected_preserving_other_provider(self):
        for page in BAD:
            with self.subTest(page=page):
                result = search("finite volume", 2, [DATASET], transport(page))
                self.assertEqual(result["sources"][-1]["status"], "error")
                self.assertEqual([r["source"] for r in result["records"]], ["openalex"])

    def test_valid_and_unknown_metadata(self):
        for page in (
            PAGE,
            {"rows": [ROW]},
            {"rows": [], "partial": False, "num_rows_total": 0},
        ):
            with self.subTest(page=page):
                records, coverage = hf_search(
                    "finite volume", 2, DATASET, transport(page)
                )
                self.assertEqual(len(records), len(page["rows"]))
                self.assertEqual(coverage["partial"], page.get("partial"))
                self.assertEqual(
                    coverage["reported_matches"], page.get("num_rows_total")
                )
