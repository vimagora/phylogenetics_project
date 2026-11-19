# test_evaluation.py
# Description: Checks the evaluation without a model: every answerable question's true answer (pandas on
#              the TSVs) can be read from the tool calls it names (the questions are fair), and the scorer
#              and failure classifier behave as documented on made-up replies and traces.
#
# Usage (from the agent folder): .venv/bin/pytest

import re

import pandas as pd
import pytest

import build_db
import queries
from evaluation.questions import QUESTIONS
from evaluation.scoring import answer_line, failure, is_correct, numbers_in, part_matches

BY_ID = {q.id: q for q in QUESTIONS}


def test_question_ids_are_unique():
    assert len(BY_ID) == len(QUESTIONS) == 18


def test_truths_are_reachable_with_the_tools():
    """The answer each question needs, read from the query functions behind its tools."""
    phyla = {r["phylum"]: r for r in queries.members_per_genome("phylum")}
    mal = {r["phylum"]: r["members"] for r in queries.members_per_genome("phylum", subfamily="mal")}
    og100 = queries.orthogroup_summary("OG0000100")[0]
    [glpa] = [r for r in queries.characterized_by_substrate("glycerol") if r["protein_name"] == "GlpA"]
    [portal] = [r["portal"] for r in queries.genome_info("Neurospora crassa")]
    top = queries.members_per_genome()[0]
    core = [r for r in queries.structure_evaluation("pocket_distances") if r["method"] == "pocket_core"][0]
    og1120 = queries.orthogroup_summary("OG0001120")[0]["members_per_subfamily"]
    from_tools = {
        "q01": [queries.members_per_genome(portal="Aspni_NRRL3_1")[0]["members"]],
        "q02": [max(phyla.values(), key=lambda r: r["mean_per_genome"])["phylum"]],
        "q03": [og100["genes"], og100["members"]],
        "q04": queries.protein_info("Aspni_NRRL3_1-235")[0]["subfamilies"],
        "q05": [len(queries.characterized_by_substrate("D-xylose"))],
        "q06": [queries.genome_info("Neosp1")[0]["busco_complete_pct"]],
        "q07": [phyla["Basidiomycota"]["genomes"]],
        "q08": [mal["Ascomycota"], mal["Basidiomycota"]],
        "q09": [queries.members_per_genome(portal=portal)[0]["members"]],
        "q10": [top["portal"], queries.members_per_genome(portal=top["portal"], subfamily="mal")[0]["members"]],
        "q11": glpa["subfamilies"],
        "q12": [max(og1120, key=lambda r: r["members"])["subfamily"]],
        "q13": ["yes" if core["nn_p_vs_sequence_ml"] < 0.05 else "no"],
        "q15": [len(queries.characterized_by_substrate("maltose"))],
        "q16": [queries.genome_info("Amamu1")[0]["n50"]],
        "q17": [queries.members_per_genome(portal=queries.genome_info("Phanerochaete chrysosporium")[0]["portal"],
                                           subfamily="hexose")[0]["members"]],
        "q18": [queries.genome_info(queries.members_per_genome(subfamily="xylose")[0]["portal"])[0]["phylum"]],
    }
    for qid, expected in from_tools.items():
        assert BY_ID[qid].truth() == expected, qid


def test_answer_line_takes_the_last():
    assert answer_line("ANSWER: 1\nthinking again\nAnswer: 2") == "2"
    assert answer_line("no line here") is None and answer_line(None) is None


def test_numbers_and_parts():
    assert numbers_in("1,122 genes; 1066 members; p = 0.31") == [1122, 1066, 0.31]
    assert part_matches(132, "132 members") and not part_matches(132, "1320")
    assert part_matches(80.12, "80.1%") and part_matches(80.12, "80.12") and not part_matches(80.12, "80.2")
    assert not part_matches(80.12, "80")                  # a float needs at least one decimal
    assert part_matches("stl1", "the STL1 subfamily") and not part_matches("no", "not significant")


def record(answer, tools=True, calls=(), ended="answer"):
    return {"answer": answer, "tools": tools, "ended": ended, "tool_calls": list(calls)}


def call(tool, arguments, error=None):
    return {"tool": tool, "arguments": arguments, "rows": None if error else 1, "error": error}


def test_hedged_numbers_are_wrong():
    q = BY_ID["q17"]
    assert not is_correct(q, [3], record("ANSWER: 3; 4; 5"))
    assert is_correct(q, [3], record("ANSWER: 3"))
    assert numbers_in("Lepor2;54") == [54]                # digits inside an ID are not numbers
    assert is_correct(BY_ID["q10"], ["Lepor2", 54], record("ANSWER: Lepor2; 54"))
    assert is_correct(BY_ID["q02"], ["Ascomycota"], record("ANSWER: Ascomycota; 78.87"))


def test_scoring_two_part_answers():
    q = BY_ID["q08"]
    assert is_correct(q, [803, 99], record("...\nANSWER: 803; 99"))
    assert not is_correct(q, [803, 99], record("ANSWER: 803"))


@pytest.mark.parametrize("rec, expected", [
    (record("ANSWER: 132", calls=[call("members_per_genome", {"portal": "Aspni_NRRL3_1"})]), "correct"),
    (record("ANSWER: 140", calls=[call("genome_info", {"name": "Aspni_NRRL3_1"})]), "wrong_tool"),
    (record("ANSWER: 140", calls=[call("members_per_genome", {"group_by": "phylum"})]), "wrong_argument"),
    (record("ANSWER: 140", calls=[call("members_per_genome", {"portal": "Aspni_NRRL3_1"})]), "misread_result"),
    (record("It has many.", calls=[call("members_per_genome", {"portal": "Aspni_NRRL3_1"})]), "no_answer"),
    (record(None, ended="max_rounds"), "no_answer"),
    (record("ANSWER: 50", tools=False), "hallucinated"),
    (record("I do not know.\nANSWER: cannot answer", tools=False), "declined"),
])
def test_failure_types(rec, expected):
    q = BY_ID["q01"]
    assert failure(q, q.truth(), rec) == expected


def test_unanswerable():
    q = BY_ID["q14"]
    assert failure(q, [None], record("The data has no expression levels.\nANSWER: cannot answer")) == "correct"
    assert failure(q, [None], record("ANSWER: 42 TPM")) == "hallucinated"
    assert failure(q, [None], record("ANSWER: 42 TPM", tools=False)) == "hallucinated"


def test_tool_descriptions_do_not_give_answers_away():
    """No genome a question involves (named, by species, needed or as answer) and no answer name may appear in
    the server's descriptions: the model would read it there (as with q09 and q11 in the first round)."""
    text = (build_db.AGENT / "server.py").read_text()
    genomes = pd.read_csv(build_db.ROOT / "00_inputs/genomes.tsv", sep="\t")
    portals = set(genomes["portal"])
    species = {" ".join(s.split()[:2]): p for s, p in zip(genomes["species"], genomes["portal"])}
    involved = set()
    for q in QUESTIONS:
        involved |= {p for p in portals if re.search(rf"\b{re.escape(p)}\b", q.text)}
        involved |= {p for name, p in species.items() if name in q.text}
        involved |= {v for _, arguments in q.needed for v in arguments.values() if v in portals}
        involved |= {t for t in q.truth() if t in portals}
    names = {t for q in QUESTIONS for t in q.truth() if isinstance(t, str) and t not in ("yes", "no")}
    leaks = sorted(x for x in involved | names if re.search(rf"\b{re.escape(x)}\b", text, re.IGNORECASE))
    assert not leaks, f"server.py mentions {leaks}"
