# test_server.py
# Description: Starts the MCP server as a subprocess over stdio (as a real client would), on a database
#              built fresh for the test session, lists its tools and calls each one. A tool's result must
#              equal the query function it wraps (queries.py, checked against the TSVs in
#              test_queries.py); a bad argument must come back as a tool error naming the valid values.
#
# Usage (from the agent folder): .venv/bin/pytest

import asyncio
import os
import sys

import pytest
from mcp import Client
from mcp.client.stdio import StdioServerParameters

import build_db
import queries

AGENT = build_db.AGENT

# tool name -> (arguments of the call, the same call to queries.py)
CALLS = {
    "genome_info": ({"name": "aspergillus"}, lambda db: queries.genome_info("aspergillus", db=db)),
    "members_per_genome": ({"group_by": "phylum", "subfamily": "mal"},
                           lambda db: queries.members_per_genome("phylum", subfamily="mal", db=db)),
    "orthogroup_summary": ({"orthogroup": "OG0000100"}, lambda db: queries.orthogroup_summary("OG0000100", db=db)),
    "characterized_by_substrate": ({"substrate": "D-glucose", "match": "label"},
                                   lambda db: queries.characterized_by_substrate("D-glucose", "label", db=db)),
    "protein_info": ({"protein_id": "Aspni_NRRL3_1-235"}, lambda db: queries.protein_info("Aspni_NRRL3_1-235", db=db)),
    "structure_evaluation": ({"analysis": "pocket_distances"},
                             lambda db: queries.structure_evaluation("pocket_distances", db=db)),
}
BAD_CALL = ("characterized_by_substrate", {"substrate": "glucose"})


async def talk_to_server(db) -> dict:
    """One server session: the tool list, the result of each call in CALLS and of BAD_CALL."""
    params = StdioServerParameters(command=sys.executable, args=[str(AGENT / "server.py")],
                                   env={**os.environ, "RESULTS_DB": str(db)})
    async with Client(params) as client:
        tools = (await client.list_tools()).tools
        results = {name: await client.call_tool(name, arguments) for name, (arguments, _) in CALLS.items()}
        bad = await client.call_tool(*BAD_CALL)
    return {"tools": tools, "results": results, "bad": bad}


@pytest.fixture(scope="module")
def db(tmp_path_factory):
    path = tmp_path_factory.mktemp("db") / "results.db"
    build_db.build(path)
    return path


@pytest.fixture(scope="module")
def session(db):
    return asyncio.run(talk_to_server(db))


def test_tools_are_listed_and_described(session):
    tools = {tool.name: tool for tool in session["tools"]}
    assert set(tools) == set(CALLS)
    for tool in tools.values():
        assert tool.description and tool.annotations.read_only_hint
        for name, argument in tool.input_schema["properties"].items():
            assert argument.get("description"), f"{tool.name}.{name} has no description"


@pytest.mark.parametrize("name", CALLS)
def test_tool_matches_query(session, db, name):
    result = session["results"][name]
    assert not result.is_error
    expected = CALLS[name][1](db)
    assert expected, "the test call should return rows"
    assert result.structured_content == {"count": len(expected), "rows": expected}


def test_bad_argument_is_a_tool_error(session):
    bad = session["bad"]
    assert bad.is_error
    assert "valid" in bad.content[0].text and "d-glucose" in bad.content[0].text
