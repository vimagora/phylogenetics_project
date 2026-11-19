#!/usr/bin/env python3
# run_eval.py
# Description: Runs the evaluation questions (questions.py) through the agent in each condition and scores
#              them (scoring.py). Every run is appended to runs.jsonl as soon as it ends, so an interrupted
#              evaluation resumes where it stopped; the report (results.tsv and the figure) is written from
#              runs.jsonl, so it can be rewritten without running the model again. Hand corrections of a
#              failure label go in overrides.tsv (condition, question, failure, note) and are applied, with
#              their note, in results.tsv. Each round of the evaluation (v1: the first tools; v2: the tools
#              after fixing what v1 found) has its own folder.
#
# Usage (from the agent folder, Ollama running with the models pulled):
#   .venv/bin/python -m evaluation.run_eval --round v2 [--conditions 8b_tools,8b_no_tools] [--questions q01,q09]
#   .venv/bin/python -m evaluation.run_eval --round v2 --report-only
# Output, in agent/evaluation/results/<round>/: runs.jsonl, results.tsv, accuracy.png

import argparse
import asyncio
import json
from pathlib import Path

import matplotlib
import pandas as pd

import agent
from evaluation.questions import QUESTIONS
from evaluation.scoring import FORMAT, answer_line, failure

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402  (after choosing the non-interactive backend)

RESULTS = Path(__file__).resolve().parent / "results"
# (A qwen3:4b condition was dropped: the current qwen3:4b always reasons, even with thinking off, which made it
#  about ten times slower on a CPU and not comparable with qwen3:8b.)
CONDITIONS = {"8b_tools": ("qwen3:8b", True), "8b_no_tools": ("qwen3:8b", False)}
LABELS = {"8b_tools": "qwen3:8b with tools", "8b_no_tools": "qwen3:8b without tools"}
# figure panels: the kinds of the original questions, and the questions added in the second round
GROUPS = {"simple": "Simple", "multi-step": "Multi-step", "unanswerable": "Unanswerable", "new": "New in round 2"}
# outcomes in a fixed order, each with a fixed colour (categorical palette, validated for adjacent pairs)
OUTCOMES = {"correct": "#2a78d6", "wrong_tool": "#eb6834", "wrong_argument": "#1baf7a",
            "misread_result": "#eda100", "hallucinated": "#e87ba4", "declined": "#008300", "no_answer": "#6250d6"}
SURFACE, INK, MUTED = "#fcfcfb", "#0b0b0b", "#52514e"


def done_runs(out: Path) -> set[tuple[str, str]]:
    path = out / "runs.jsonl"
    if not path.exists():
        return set()
    return {(r["condition"], r["question_id"]) for r in map(json.loads, path.open())}


def run(out: Path, conditions: list[str], question_ids: list[str] | None) -> None:
    out.mkdir(parents=True, exist_ok=True)
    done = done_runs(out)
    for condition in conditions:
        model, use_tools = CONDITIONS[condition]
        for q in QUESTIONS:
            if (question_ids and q.id not in question_ids) or (condition, q.id) in done:
                continue
            record = asyncio.run(agent.ask(q.text + FORMAT, use_tools=use_tools, model=model))
            record.update(condition=condition, question_id=q.id)
            with (out / "runs.jsonl").open("a") as f:
                f.write(json.dumps(record, ensure_ascii=False) + "\n")
            print(f"{condition} {q.id}: {answer_line(record['answer'])!r} ({record['seconds']} s)", flush=True)


def report(out: Path) -> pd.DataFrame:
    questions = {q.id: q for q in QUESTIONS}
    truths = {q.id: q.truth() for q in QUESTIONS}
    rows = []
    for record in map(json.loads, (out / "runs.jsonl").open()):
        q = questions[record["question_id"]]
        rows.append({"condition": record["condition"], "question_id": q.id, "kind": q.kind,
                     "set": "new" if q.new else "original",
                     "truth": "; ".join("cannot answer" if t is None else str(t) for t in truths[q.id]),
                     "answer": answer_line(record["answer"]), "failure": failure(q, truths[q.id], record),
                     "note": "", "tool_calls": len(record["tool_calls"]),
                     "tools_called": ", ".join(c["tool"] for c in record["tool_calls"]),
                     "seconds": record["seconds"]})
    results = pd.DataFrame(rows)
    overrides = out / "overrides.tsv"
    if overrides.exists():
        for o in pd.read_csv(overrides, sep="\t").itertuples():
            at = (results["condition"] == o.condition) & (results["question_id"] == o.question_id)
            results.loc[at, ["failure", "note"]] = [o.failure, f"label changed by hand: {o.note}"]
    results["correct"] = results["failure"].eq("correct")
    results = results.sort_values(["condition", "question_id"])
    results.to_csv(out / "results.tsv", sep="\t", index=False)
    figure(results, out / "accuracy.png")
    summary = results.groupby(["condition", "set", "kind"])["correct"].agg(["sum", "count"])
    print(summary.to_string())
    return results


def figure(results: pd.DataFrame, path: Path) -> None:
    """One panel per group of questions (width by number of questions), one stacked bar per condition."""
    results = results.assign(group=results["kind"].where(results["set"] == "original", "new"))
    conditions = [c for c in CONDITIONS if c in set(results["condition"])]
    kinds = [k for k in GROUPS if k in set(results["group"])]
    sizes = [results.loc[results["group"] == k, "question_id"].nunique() for k in kinds]
    fig, axes = plt.subplots(1, len(kinds), figsize=(9, 1.0 + 0.55 * len(conditions)), sharey=True,
                             gridspec_kw={"width_ratios": [max(s, 3) for s in sizes]}, facecolor=SURFACE)
    axes = [axes] if len(kinds) == 1 else axes
    for ax, kind, size in zip(axes, kinds, sizes):
        ax.set_facecolor(SURFACE)
        for y, condition in enumerate(conditions):
            counts = results[(results["group"] == kind) & (results["condition"] == condition)]["failure"]
            left = 0
            for outcome, colour in OUTCOMES.items():
                n = int((counts == outcome).sum())
                if n:
                    ax.barh(y, n, left=left, height=0.6, color=colour, edgecolor=SURFACE, linewidth=2)
                    ax.text(left + n / 2, y, str(n), ha="center", va="center", fontsize=8, color="white",
                            fontweight="bold")
                    left += n
        ax.set_xlim(0, size)
        ax.set_xticks(range(0, size + 1, 2 if size > 4 else 1))
        ax.set_title(f"{GROUPS[kind]}\n{size} question{'s' if size > 1 else ''}", fontsize=9, color=INK, loc="left")
        ax.tick_params(colors=MUTED, labelsize=8, length=0)
        for side in ("top", "right", "left"):
            ax.spines[side].set_visible(False)
        ax.spines["bottom"].set_color("#d8d7d2")
    axes[0].set_yticks(range(len(conditions)), [LABELS[c] for c in conditions], fontsize=8, color=INK)
    axes[0].invert_yaxis()
    present = [o for o in OUTCOMES if o in set(results["failure"])]
    handles = [plt.Rectangle((0, 0), 1, 1, color=OUTCOMES[o]) for o in present]
    fig.legend(handles, [o.replace("_", " ") for o in present], loc="upper center", ncol=len(present),
               frameon=False, fontsize=8, bbox_to_anchor=(0.5, 1.02), labelcolor=MUTED)
    fig.supxlabel("questions", fontsize=8, color=MUTED)
    fig.tight_layout(rect=(0, 0, 1, 0.9))
    fig.savefig(path, dpi=200, facecolor=SURFACE)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Run and score the agent evaluation.")
    parser.add_argument("--round", required=True, help="results folder of this round, e.g. v1 or v2")
    parser.add_argument("--conditions", default=",".join(CONDITIONS))
    parser.add_argument("--questions", help="comma-separated question IDs (default: all)")
    parser.add_argument("--report-only", action="store_true", help="rewrite the report from runs.jsonl")
    args = parser.parse_args()
    out = RESULTS / args.round
    if not args.report_only:
        run(out, args.conditions.split(","), args.questions.split(",") if args.questions else None)
    report(out)
