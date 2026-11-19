#!/usr/bin/env python3
# agent.py
# Description: A minimal tool-calling agent: a local model (Ollama) answers a question about the project's
#              results by calling the tools of the MCP server (server.py), which is its only way to the
#              data. The loop: send the conversation and the tool list to the model; if it asks for tools,
#              call each through MCP and add the results to the conversation; repeat until it answers or
#              MAX_ROUNDS is reached. Every answer comes with the tool calls it made (tool, arguments,
#              rows returned or error), so it can be checked. With --no-tools, the same model answers
#              without tools (the baseline of the evaluation).
# Author: Victor M. Gonzalez Ramos
# Date: 2026-11-18
# Version: 1.1 (tool results are {count, rows})
#
# Usage (Ollama running, with the model pulled: ollama pull qwen3:8b):
#   python agent/agent.py "How many mal transporters do Basidiomycota have?" [--no-tools] [--model qwen3:8b] [--json]

import argparse
import asyncio
import json
import os
import sys
import time
from pathlib import Path
from typing import Any, Callable

import ollama
from mcp import Client
from mcp.client.stdio import StdioServerParameters

AGENT = Path(__file__).resolve().parent
MODEL = "qwen3:8b"
MAX_ROUNDS = 8                     # model calls per question, at most
MAX_ROWS = 50                      # rows of a tool result shown to the model; the rest are counted
OPTIONS = {"temperature": 0, "seed": 1, "num_ctx": 16384}   # (near) reproducible; room for the tool results

ABOUT = ("You answer questions about the results of a fungal phylogenomics project: 150 cohort genomes and the "
         "sugar transporter gene family (members, orthogroups, characterized reference proteins and their "
         "substrates, subfamilies, and a structure-based concept test). Answer in one to three sentences. ")
SYSTEM = {True: ABOUT + "Use the tools and answer only from their results; never guess a number. Give numbers "
                        "exactly as the tools return them. If the tools cannot answer the question, say so.",
          False: ABOUT + "You have no access to the data. Answer from what you know; if you do not know, say so."}

Chat = Callable[[str, list, list | None], ollama.Message]


def ollama_chat(model: str, messages: list, tools: list | None) -> ollama.Message:
    """One model call (the only place that talks to Ollama, so another backend could replace it)."""
    response = ollama.chat(model=model, messages=messages, tools=tools, think=False, options=OPTIONS)
    return response.message


def as_ollama_tool(tool) -> dict[str, Any]:
    """An MCP tool in the function format of Ollama (the JSON input schema is passed on as it is)."""
    return {"type": "function",
            "function": {"name": tool.name, "description": tool.description, "parameters": tool.input_schema}}


def result_text(result) -> tuple[str, int | None]:
    """A tool result as the text the model reads, and the number of rows (None for an error)."""
    if result.is_error:
        return "ERROR: " + result.content[0].text, None
    rows = result.structured_content["rows"]
    text = json.dumps({"count": result.structured_content["count"], "rows": rows[:MAX_ROWS]}, ensure_ascii=False)
    if len(rows) > MAX_ROWS:
        text += f"\n(showing the first {MAX_ROWS} of {len(rows)} rows)"
    return text, len(rows)


async def ask(question: str, use_tools: bool = True, model: str = MODEL, chat: Chat = ollama_chat) -> dict:
    """Answers one question; returns the answer, the tool calls and how the run ended."""
    start = time.time()
    messages: list = [{"role": "system", "content": SYSTEM[use_tools]}, {"role": "user", "content": question}]
    calls: list[dict] = []
    if not use_tools:
        reply = chat(model, messages, None)
        return {"question": question, "model": model, "tools": False, "answer": reply.content, "tool_calls": [],
                "rounds": 1, "ended": "answer", "seconds": round(time.time() - start, 1)}

    server = StdioServerParameters(command=sys.executable, args=[str(AGENT / "server.py")], env=dict(os.environ))
    async with Client(server) as client:
        tools = [as_ollama_tool(tool) for tool in (await client.list_tools()).tools]
        for rounds in range(1, MAX_ROUNDS + 1):
            reply = chat(model, messages, tools)
            messages.append(reply)
            if not reply.tool_calls:
                ended, answer = "answer", reply.content
                break
            for call in reply.tool_calls:
                name, arguments = call.function.name, dict(call.function.arguments)
                text, rows = result_text(await client.call_tool(name, arguments))
                calls.append({"tool": name, "arguments": arguments, "rows": rows,
                              "error": text if rows is None else None})
                messages.append({"role": "tool", "tool_name": name, "content": text})
        else:
            ended, answer = "max_rounds", None
    return {"question": question, "model": model, "tools": True, "answer": answer, "tool_calls": calls,
            "rounds": rounds, "ended": ended, "seconds": round(time.time() - start, 1)}


def main() -> None:
    parser = argparse.ArgumentParser(description="Ask the results agent a question.")
    parser.add_argument("question")
    parser.add_argument("--no-tools", action="store_true", help="answer without tools (baseline)")
    parser.add_argument("--model", default=MODEL)
    parser.add_argument("--json", action="store_true", help="print the whole record as JSON")
    args = parser.parse_args()
    record = asyncio.run(ask(args.question, use_tools=not args.no_tools, model=args.model))
    if args.json:
        print(json.dumps(record, indent=2, ensure_ascii=False))
        return
    print(record["answer"] if record["answer"] is not None else f"(no answer: {record['ended']})")
    print(f"\n{len(record['tool_calls'])} tool calls, {record['rounds']} rounds, {record['seconds']} s")
    for call in record["tool_calls"]:
        outcome = "error" if call["error"] else f"{call['rows']} rows"
        print(f"  {call['tool']}({json.dumps(call['arguments'])}) -> {outcome}")


if __name__ == "__main__":
    main()
