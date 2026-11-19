# Results agent

A small LLM agent that answers questions about this project's results by calling tested query tools,
evaluated against answers computed directly from the result tables. It is a proof of concept on top of
the pipeline and changes none of its steps or outputs.

**Result:** a local 8-billion-parameter model (`qwen3:8b`, on a laptop CPU) using these tools answered
12 of 14 questions correctly after one round of tool fixes (9 before). It also answered 3 of 4 questions
written after the fixes. Without tools, the same model answered 2 of 14. The sample is small; see
[Evaluation](#evaluation) and [Limitations](#limitations).

```
result TSVs ──build_db.py──▶ SQLite ──queries.py──▶ 6 query functions ──server.py──▶ MCP tools ──▶ agent.py (local LLM)
```

- **Data layer.** `build_db.py` loads the result tables tracked in git (genomes and their QC, the sugar
  transporter family's members, orthogroups, reference proteins and substrates, anchors, subfamilies,
  and the structure concept test) into SQLite with the schema in `schema.sql`, in about a second.
  `queries.py` holds six read-only query functions.
- **Tools.** `server.py` exposes the six functions as tools of an MCP server (official Python SDK 2.3.0,
  stdio).
- **Agent.** `agent.py` runs a local model (`qwen3:8b` through Ollama, on CPU) in a tool-calling
  loop. The model reaches the data only through the MCP tools, and every answer lists the tool calls
  behind it.
- **Evaluation.** `evaluation/` scores the agent with and without tools on questions whose true
  answers are computed with pandas.

## Running it

Run these from the project folder (tested with Python 3.13). Ollama is needed only for the agent and
the evaluation.

```
python3 -m venv agent/.venv && agent/.venv/bin/pip install -r agent/requirements.txt
agent/.venv/bin/python agent/build_db.py                     # agent/results.db
(cd agent && .venv/bin/pytest)                               # 60 tests; no model needed

ollama pull qwen3:8b                                         # once, about 5 GB
agent/.venv/bin/python agent/agent.py "How many mal subfamily members do Basidiomycota have?"
agent/.venv/bin/python agent/agent.py "..." --no-tools        # the same model without tools
(cd agent && .venv/bin/python -m evaluation.run_eval --round v2)   # about 40 min on a laptop CPU
```

The same tools work in any MCP client. For example, in Claude Code:

```
claude mcp add phylogeny-results -- "$PWD/agent/.venv/bin/python" "$PWD/agent/server.py"
```

| Tool | Answers |
|---|---|
| `genome_info` | a genome's taxonomy, role, assembly statistics and BUSCO completeness, by portal or species name |
| `members_per_genome` | family members (or one subfamily's) per genome or per phylum, subphylum, class or order |
| `orthogroup_summary` | one orthogroup's size, phyla, anchored and orphan references, and members per subfamily |
| `characterized_by_substrate` | characterized reference proteins for a substrate, with their cohort gene and subfamilies |
| `protein_info` | one protein's genome, orthogroup, subfamilies and the references anchored to it |
| `structure_evaluation` | the structure concept test, as a summary or per substrate |

## Design choices

**Database and queries**
- **Rebuilt from tracked files only.** The database is built only from TSVs tracked in git, so a fresh
  clone can rebuild it. It is not committed.
- **Keys checked on load.** Foreign keys are declared and checked during the load, wherever every
  value has a parent. Where one doesn't, `schema.sql` says why: for orphan references, `cohort_protein`
  is only the nearest hit, and one of those hits is not a family member.
- **Tested against independent pandas.** Each query is tested against pandas computed from the TSVs,
  never from the database. Where possible, the tests check against tables the database does not load,
  such as `members_per_genome.tsv`.

**Tools**
- **Thin wrappers.** The tools only describe the arguments, hide the database path and pass on
  errors; all logic stays in the tested query functions.
- **Errors the model can read.** An argument that names nothing returns an error listing the valid
  values, or naming the tool to use instead. In SDK 2.x only a `ToolError` reaches the model with its
  message, so the wrappers convert `ValueError`.
- **Counts included.** Every result is `{count, rows}`, so the model never has to count rows itself.

**Agent**
- **A manual loop.** The loop is written out rather than taken from a framework, so every step can be
  explained and logged. The model call sits in one function (`ollama_chat`), which makes the backend
  swappable.
- **A local model.** This keeps the project free to run, and keeps the data on the machine, which
  matters for clinical or other sensitive data.
- **Settings.** Temperature 0 with a fixed seed. Thinking is off for speed on a CPU. Results longer
  than 50 rows are cut for the model, with a note giving the full count.

## Evaluation

**Questions.** There are 18 questions:
- 8 simple (one tool call);
- 5 multi-step (two calls, or picking an item from a list);
- 1 unanswerable (expression data, which the project doesn't have);
- 4 added in round 2 (see below).

Each question's true answer is computed with pandas from the TSVs. A test checks that each one can be
reached with the tools it names. Another test checks that no tool description mentions a genome or an
answer the questions involve.

**Scoring.** Every question asks for a final `ANSWER:` line, which is scored automatically:
- whole numbers must match exactly;
- decimals may be rounded but need at least one decimal place;
- names must match as whole words;
- several candidate numbers offered for one value count as wrong;
- for the unanswerable question, declining is correct.

**Failure types.** A wrong answer gets a type from its tool-call trace: `wrong_tool`,
`wrong_argument`, `misread_result` (the right data was returned, but the answer is wrong), or
`no_answer`; without tools, `hallucinated` or `declined`. Every failure, and every success that looked
suspicious, was checked by hand against its trace. The one change made by hand is recorded with its reason in `results/v1/overrides.tsv`.

**Runs.** One run per question and condition. With temperature 0 and a fixed seed, all 14 no-tools
answers of round 1 repeated word for word in round 2.

**Two rounds.** Round 1 used the first version of the tools. Its failures led to three changes:
- counts in every result;
- errors instead of empty results for unknown portals, proteins and orthogroups, and for empty genome
  searches;
- description examples that no question uses (`Spipu1` instead of genomes the questions ask about).

Round 2 re-ran the same 14 questions, plus 4 new ones written after the changes, to check whether the
gains carry over to questions the fixes were not made for.

| qwen3:8b | Round 1 | Round 2 |
|---|---|---|
| With tools, original 14 questions | 9 | **12** |
| With tools, 4 new questions | — | **3** |
| Without tools, all questions | 2 of 14 | 2 of 18 |

![Round 2 outcomes per question group](evaluation/results/v2/accuracy.png)

**What the failures showed**
- **Without tools,** the model declined 9 of the 18 questions and invented an answer for 7. Its two
  correct answers are the unanswerable question and "Ascomycota", which general knowledge can guess.
- **Round 1 with tools** failed on 5 questions, each traced to its cause:
  - it miscounted a 28-row list as 25;
  - twice it used a name where an ID was needed (a phylum in the genome search, a made-up portal),
    and read the empty result as "cannot answer" or as 0;
  - once it took an example ID from a tool description, which happened to be the right protein;
  - once it read the wrong p-value.
- **Round 2 fixed three of these.** The count field fixed the miscount. The new error messages fixed
  the two name-for-ID mistakes: in one run the model guessed a portal twice, and was corrected each time.
- **Round 2 still failed on three:**
  - it reached for the remaining example ID (`Aspnid-CltA`) instead of searching by substrate;
  - it read the same wrong p-value;
  - on a new question, it dropped a filter after recovering from an error.
- **Speed.** A question took a median of about 90 seconds with tools and 20 seconds without, on a
  laptop CPU.

Per-question results are in `evaluation/results/<round>/results.tsv`, and the full traces in
`runs.jsonl`.

## Limitations

- **Small sample.** There are 18 questions, one model and one run each. Single questions move the
  scores, and the group of 4 new questions is too small for more than a rough check.
- **Round 2 is optimistic.** It re-uses the questions whose failures guided the fixes.
- **Small model.** `qwen3:8b` on a CPU still misreads results it has in front of it, and grabs example
  IDs from tool descriptions when unsure. A larger model would likely score higher, but was not tested.
  A planned comparison with `qwen3:4b` was dropped: the current release always reasons, even with
  thinking off, which made it about ten times slower on a CPU and not comparable.
- **Simple scoring.** Scoring relies on the `ANSWER:` line and on matching numbers and names, so a
  right answer in an unexpected form could be scored wrong.
- **Coverage.** Only the sugar transporter family and the cohort tables are loaded. The agent cannot
  read trees, alignments or figures.
