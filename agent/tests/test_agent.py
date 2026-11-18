# test_agent.py
# Description: Checks the agent loop without a model: a scripted fake model asks for tools in a fixed
#              order, and the test checks that the calls reach the real MCP server (started on a fresh
#              database), that errors and long results reach the model as intended, that the trace
#              records every call, and that the loop stops at MAX_ROUNDS.
#
# Usage (from the agent folder): .venv/bin/pytest

import asyncio
import json

import ollama
import pytest

import agent
import build_db
import queries


def tool_call(name: str, arguments: dict) -> ollama.Message:
    function = ollama.Message.ToolCall.Function(name=name, arguments=arguments)
    return ollama.Message(role="assistant", content="", tool_calls=[ollama.Message.ToolCall(function=function)])


class FakeModel:
    """Replies with the scripted messages in turn and keeps what it was sent."""

    def __init__(self, replies):
        self.replies, self.seen = list(replies), []

    def __call__(self, model, messages, tools):
        self.seen.append({"messages": list(messages), "tools": tools})
        return self.replies.pop(0) if self.replies else tool_call("genome_info", {"name": "Spipu1"})


@pytest.fixture(scope="module")
def db(tmp_path_factory):
    path = tmp_path_factory.mktemp("db") / "results.db"
    build_db.build(path)
    return path


@pytest.fixture
def server_db(db, monkeypatch):
    monkeypatch.setenv("RESULTS_DB", str(db))   # the server started by the agent inherits it
    return db


def test_loop_calls_tools_and_records_them(server_db):
    fake = FakeModel([tool_call("members_per_genome", {"group_by": "phylum", "subfamily": "mal"}),
                      tool_call("characterized_by_substrate", {"substrate": "glucose"}),
                      ollama.Message(role="assistant", content="Basidiomycota have 99.")])
    record = asyncio.run(agent.ask("How many mal members do Basidiomycota have?", chat=fake))

    assert record["answer"] == "Basidiomycota have 99." and record["ended"] == "answer"
    assert record["rounds"] == 3
    assert [c["tool"] for c in record["tool_calls"]] == ["members_per_genome", "characterized_by_substrate"]
    first, second = record["tool_calls"]
    assert first["arguments"] == {"group_by": "phylum", "subfamily": "mal"} and first["error"] is None
    assert first["rows"] == len(queries.members_per_genome("phylum", subfamily="mal", db=server_db))
    assert second["rows"] is None and "d-glucose" in second["error"]

    # what the model was sent: all six tools, then the tool results as tool messages
    assert len(fake.seen[0]["tools"]) == 6
    last = fake.seen[2]["messages"]
    tool_messages = [m for m in last if isinstance(m, dict) and m["role"] == "tool"]
    assert json.loads(tool_messages[0]["content"]) == queries.members_per_genome("phylum", subfamily="mal",
                                                                                 db=server_db)
    assert tool_messages[1]["content"].startswith("ERROR: ")


def test_long_results_are_cut(server_db):
    fake = FakeModel([tool_call("members_per_genome", {}), ollama.Message(role="assistant", content="done")])
    record = asyncio.run(agent.ask("Members per genome?", chat=fake))
    assert record["tool_calls"][0]["rows"] == 150          # the trace counts all rows
    text = fake.seen[1]["messages"][-1]["content"]
    assert text.endswith(f"(showing the first {agent.MAX_ROWS} of 150 rows)")


def test_loop_stops_at_max_rounds(server_db):
    fake = FakeModel([])                                    # asks for a tool every time
    record = asyncio.run(agent.ask("Loop forever", chat=fake))
    assert record["ended"] == "max_rounds" and record["answer"] is None
    assert len(record["tool_calls"]) == agent.MAX_ROUNDS


def test_no_tools_baseline():
    fake = FakeModel([ollama.Message(role="assistant", content="I do not know.")])
    record = asyncio.run(agent.ask("How many genomes?", use_tools=False, chat=fake))
    assert record["answer"] == "I do not know." and record["tool_calls"] == []
    assert fake.seen[0]["tools"] is None
