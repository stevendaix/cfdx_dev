"""Exercise the Knowledge MCP permission and evidence contracts."""

import asyncio
import json
from unittest.mock import patch

from knowledge_server import HF_DATASETS, create_server
from mcp import Client
from search import BASE, search
from test_archive_coverage import BAD, PAGE
from test_search import framed_response


async def exercise():
    calls = []

    def fixture(query, limit, *, include_arxiv):
        calls.append((query, limit, include_arxiv))
        return {
            "status": "unverified_candidates",
            "sources": [{"name": "fixture", "status": "ok"}],
            "records": [{"abstract": "x" * 5000}],
        }

    def archive(query, limit, dataset):
        calls.append((query, limit, dataset))
        return [
            {
                "source": dataset,
                "id": "42",
                "row": {"text": "x" * 8000, "array": [1, 2]},
            }
        ], {"partial": True}

    async with Client(create_server(False, fixture, archive)) as client:
        result = await client.call_tool(
            "knowledge.search", {"query": "finite volume", "public_query": True}
        )
        assert result.structured_content["ok"] is False
        assert not calls

    async with Client(create_server(True, fixture, archive)) as client:
        listed = await client.list_tools()
        assert {tool.name for tool in listed.tools} == {
            "knowledge.sources",
            "knowledge.search",
            "knowledge.search_archive",
        }
        denied = await client.call_tool("knowledge.search", {"query": "finite volume"})
        assert denied.structured_content["ok"] is False
        assert not calls
        accepted = await client.call_tool(
            "knowledge.search", {"query": "finite volume", "public_query": True}
        )
        result = accepted.structured_content
        assert result["ok"] is True
        assert result["status"] == "unverified_candidates"
        assert len(result["records"][0]["abstract"]) == 4000
        assert calls == [("finite volume", 3, True)]

        denied = await client.call_tool(
            "knowledge.search_archive",
            {
                "query": "finite volume",
                "dataset": "unknown/dataset",
                "public_query": True,
            },
        )
        assert denied.structured_content["ok"] is False
        assert len(calls) == 1
        accepted = await client.call_tool(
            "knowledge.search_archive",
            {
                "query": "finite volume",
                "dataset": HF_DATASETS[0],
                "public_query": True,
            },
        )
        result = accepted.structured_content
        assert result["ok"] is True
        assert result["coverage"]["partial"] is True
        assert len(result["records"][0]["excerpts"]["text"]) == 2000
        assert "array" not in result["records"][0]["excerpts"]
        assert "row" not in result["records"][0]
        assert calls[-1] == ("finite volume", 2, HF_DATASETS[0])


async def exercise_provider_contract():
    """Use the real retrieval pipeline through the MCP entry point, offline."""

    def fetch(url, params, headers=None):
        if url == BASE["openalex"]:
            return {"results": {}}  # Not an empty result page.
        if url == BASE["semantic_scholar"]:
            return {"data": [{"paperId": "valid", "abstract": "witness"}]}
        raise AssertionError("unexpected provider")

    def scientific_search(query, limit, *, include_arxiv):
        # ArXiv transport is independently tested; never touch the network.
        with patch("search.arxiv", return_value=[]):
            return search(query, limit, fetch=fetch, include_arxiv=include_arxiv)

    async with Client(create_server(True, scientific_search)) as client:
        response = await client.call_tool(
            "knowledge.search", {"query": "finite volume", "public_query": True}
        )
        result = response.structured_content
        assert result["ok"] is True
        assert [source["status"] for source in result["sources"]] == [
            "error",
            "ok",
            "ok",
        ]
        assert [record["id"] for record in result["records"]] == ["valid"]


async def exercise_archive_transport_contract():
    """Real archive adapter + MCP entry point, synthetic HTTPResponse transport."""
    split = json.dumps({"splits": [{"config": "default", "split": "train"}]}).encode()
    page = json.dumps({"rows": [{"row_idx": 7, "row": {"text": "candidate"}}]}).encode()
    args = {"query": "finite volume", "dataset": HF_DATASETS[0], "public_query": True}
    async with Client(create_server(True)) as client:
        for stage in (0, 1):
            for chunked in (False, True):
                responses = []
                for index, body in enumerate((split, page)):
                    if index != stage:
                        responses.append(framed_response(body))
                    elif chunked:
                        responses.append(
                            framed_response(body, chunked=True, complete=False)
                        )
                    else:
                        responses.append(
                            framed_response(body, content_length=len(body) + 1)
                        )
                with patch("search.urllib.request.build_opener") as opener:
                    opener.return_value.open.side_effect = responses
                    result = await client.call_tool("knowledge.search_archive", args)
                assert result.structured_content == {
                    "ok": False,
                    "error_type": "OSError",
                    "source": HF_DATASETS[0],
                }, (stage, chunked, result.structured_content)
                assert opener.return_value.open.call_count == stage + 1
        with patch("search.urllib.request.build_opener") as opener:
            opener.return_value.open.side_effect = [
                framed_response(split),
                framed_response(page, chunked=True),
            ]
            result = await client.call_tool("knowledge.search_archive", args)
        record = result.structured_content["records"][0]
        assert result.structured_content["ok"] is True
        assert record["id"] == "7" and record["config"] == "default"
        assert record["split"] == "train" and record["excerpts"] == {
            "text": "candidate"
        }


async def exercise_archive_coverage():
    args = {
        "query": "finite volume",
        "dataset": HF_DATASETS[0],
        "public_query": True,
        "limit": 2,
    }
    splits = json.dumps({"splits": [{"config": "default", "split": "train"}]}).encode()
    async with Client(create_server(True)) as client:
        for i, page in enumerate([*BAD, PAGE]):
            with patch("search.urllib.request.build_opener") as opener:
                opener.return_value.open.side_effect = [
                    framed_response(splits),
                    framed_response(json.dumps(page).encode()),
                ]
                result = await client.call_tool("knowledge.search_archive", args)
            assert result.structured_content["ok"] is (i == len(BAD)), (
                i,
                result.structured_content,
            )
            assert opener.return_value.open.call_count == 2
        print(f"{len(BAD)} malformed pages rejected; valid page accepted via MCP 2.3.0")


async def exercise_strict_provider_json():
    """Malformed complete HTTP bodies never become archive candidates."""
    args = {"query": "finite volume", "dataset": HF_DATASETS[0], "public_query": True}
    split = b'{"splits":[{"config":"default","split":"train"}]}'
    good = (
        b'{"rows":[{"row_idx":7,"row":{"text":"candidate","n":1.25}}],"partial":false}'
    )
    malformed = [
        good.replace(b"1.25", term)
        for term in (b"NaN", b"Infinity", b"-Infinity", b"1e309", b"-1e309")
    ]
    malformed.extend(
        (
            good.replace(b'"row_idx":7', b'"row_idx":9,"row_idx":7'),
            good.replace(b'"partial":false', b'"partial":true,"partial":false'),
            good.replace(b"1.25", b"[" * 129 + b"0" + b"]" * 129),
        )
    )
    async with Client(create_server(True)) as client:
        for body in [*malformed, good]:
            with patch("search.urllib.request.build_opener") as opener:
                opener.return_value.open.side_effect = [
                    framed_response(split),
                    framed_response(body),
                ]
                result = await client.call_tool("knowledge.search_archive", args)
            if body is good:
                assert result.structured_content["ok"] is True
                assert result.structured_content["records"][0]["id"] == "7"
            else:
                assert result.structured_content == {
                    "ok": False,
                    "error_type": "ValueError",
                    "source": HF_DATASETS[0],
                }
            assert opener.return_value.open.call_count == 2
        print(
            f"{len(malformed)} ambiguous/non-finite/deep complete JSON bodies rejected via MCP"
        )


if __name__ == "__main__":
    asyncio.run(exercise())
    asyncio.run(exercise_provider_contract())
    asyncio.run(exercise_archive_transport_contract())
    asyncio.run(exercise_archive_coverage())
    asyncio.run(exercise_strict_provider_json())
