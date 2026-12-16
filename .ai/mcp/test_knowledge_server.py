"""Exercise the Knowledge MCP permission and evidence contracts."""

import asyncio

from knowledge_server import create_server
from mcp import Client


async def exercise():
    calls = []

    def fixture(query, limit, *, include_arxiv):
        calls.append((query, limit, include_arxiv))
        return {
            "status": "unverified_candidates",
            "sources": [{"name": "fixture", "status": "ok"}],
            "records": [{"abstract": "x" * 5000}],
        }

    async with Client(create_server(False, fixture)) as client:
        result = await client.call_tool(
            "knowledge.search", {"query": "finite volume", "public_query": True}
        )
        assert result.structured_content["ok"] is False
        assert not calls

    async with Client(create_server(True, fixture)) as client:
        listed = await client.list_tools()
        assert {tool.name for tool in listed.tools} == {
            "knowledge.sources",
            "knowledge.search",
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


if __name__ == "__main__":
    asyncio.run(exercise())
