"""Offline provider JSON decoding regression: fail closed on ambiguous data."""

import json
import sys
import unittest
from unittest.mock import patch

from search import BASE, HF_DATASETS, get_json, search


class StrictProviderJsonTests(unittest.TestCase):
    def test_bad_archive_body_is_isolated_and_never_reported_as_coverage(self):
        data = b'{"rows":[{"row_idx":7,"row":{"text":true, "n":VALUE}}],"partial":false,"num_rows_total":1}'
        invalid = [
            data.replace(b"VALUE", token)
            for token in (b"NaN", b"Infinity", b"-Infinity", b"1e309", b"-1e309")
        ]
        invalid.extend(
            (
                b'{"rows":[{"row_idx":9,"row_idx":7,"row":{"text":"valid"}}],"partial":false}',
                b'{"rows":[{"row_idx":7,"row":{"text":"valid"}}],"partial":true,"partial":false}',
                data.replace(
                    b"VALUE",
                    b"[" * (sys.getrecursionlimit() + 100)
                    + b"0"
                    + b"]" * (sys.getrecursionlimit() + 100),
                ),
            )
        )
        for body in invalid:
            with self.subTest(body=body[:90]):

                def raw(url, params, headers=None, *, body=body):
                    if url == BASE["openalex"]:
                        return b'{"results":[{"id":"W1"}]}'
                    if url == BASE["semantic_scholar"]:
                        return b'{"data":[{"paperId":"p1"}]}'
                    if url.endswith("/splits"):
                        return b'{"splits":[{"config":"main","split":"train"}]}'
                    return body

                with patch("search.get_bytes", side_effect=raw):
                    result = search("finite volume", 2, [HF_DATASETS[0]], get_json)
                self.assertEqual(
                    [s["status"] for s in result["sources"]], ["ok", "ok", "error"]
                )
                self.assertEqual(len(result["records"]), 2)
                self.assertNotIn("reported_matches", result["sources"][2])
                json.dumps(result, allow_nan=False)

    def test_surrogate_escapes_are_rejected_in_keys_values_and_nested_content(self):
        for body in (
            rb'{"text":"\ud800"}',
            rb'{"text":"\udfff"}',
            rb'{"\ud800":"valid"}',
            rb'{"text":[{"deep":"\udfff"}]}',
            rb'{"text":"\udfff\ud800"}',
            rb'{"text":"\ud800 valid"}',
        ):
            with (
                self.subTest(body=body),
                patch("search.get_bytes", return_value=body),
                self.assertRaisesRegex(ValueError, "invalid Unicode"),
            ):
                get_json(BASE["openalex"], {})
        with patch(
            "search.get_bytes", return_value=rb'{"\ud83d\ude80":"\u00e9nergie"}'
        ):
            result = get_json(BASE["openalex"], {})
        self.assertEqual(result, {"🚀": "énergie"})
        json.dumps(result, ensure_ascii=False, allow_nan=False).encode("utf-8")

    def test_nesting_boundary_including_top_level_container(self):
        for depth in (1, 127, 128, 129, 256):
            with (
                self.subTest(depth=depth),
                patch(
                    "search.get_bytes", return_value=b"[" * depth + b"0" + b"]" * depth
                ),
            ):
                if depth <= 128:
                    value = get_json(BASE["openalex"], {})
                    for _ in range(depth):
                        value = value[0]
                    self.assertEqual(value, 0)
                else:
                    with self.assertRaises(ValueError):
                        get_json(BASE["openalex"], {})

    def test_strict_decoder_preserves_valid_nested_and_numeric_content(self):
        document = {
            "bool": False,
            "number": -4.25,
            "very_small": 1e-300,
            "integer": 9999999999999999999,
            "sub": {"title": "énergie"},
            "array": [None, 42],
        }
        with patch(
            "search.get_bytes",
            return_value=json.dumps(document, ensure_ascii=False).encode(),
        ):
            self.assertEqual(get_json(BASE["openalex"], {}), document)


if __name__ == "__main__":
    unittest.main()
