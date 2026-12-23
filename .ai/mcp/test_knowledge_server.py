"""Exercise the Knowledge MCP permission and evidence contracts."""

import asyncio
from unittest.mock import patch

from knowledge_server import HF_DATASETS, create_server
from mcp import Client
from search import BASE, search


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


if __name__ == "__main__":
    asyncio.run(exercise())
    asyncio.run(exercise_provider_contract())
