# scoring.py
# Description: Scores an agent record (agent.ask) against a question's true answer, and classifies a
#              wrong answer by its likely cause from the tool-call trace. The answer is read from the
#              reply's last line of the form 'ANSWER: ...' (asked for by FORMAT, added to every question).

import re

from evaluation.questions import Question

FORMAT = ("\n\nEnd your reply with one line in the form 'ANSWER: <value>'. Separate several values with ';'. "
          "If the question cannot be answered, write 'ANSWER: cannot answer'.")
DECLINE = re.compile(r"cannot answer|can't answer|cannot be answered|not available|no data|do not know|"
                     r"don't know|unable to|not possible|no information", re.IGNORECASE)


def answer_line(reply: str | None) -> str | None:
    """The text after the last 'ANSWER:' in the reply, or None."""
    found = re.findall(r"ANSWER:\s*(.+)", reply or "", re.IGNORECASE)
    return found[-1].strip() if found else None


def numbers_in(text: str) -> list[float]:
    """Numbers in a text; thousands separators ('1,122') are removed first, and digits inside a word
    ('Lepor2') are not numbers."""
    text = re.sub(r"(?<=\d),(?=\d{3}\b)", "", text)
    return [float(n) for n in re.findall(r"(?<![\w.])-?\d+(?:\.\d+)?(?!\w)", text)]


def part_matches(expected, line: str) -> bool:
    """An int must appear exactly; a float may appear rounded to one or more decimals (80.1 for 80.12, not
    80.2 or 80); a name must appear as a whole word, case-insensitively."""
    if isinstance(expected, bool) or expected is None:
        raise ValueError(f"unexpected true value {expected!r}")
    if isinstance(expected, int):
        return any(n == expected for n in numbers_in(line))
    if isinstance(expected, float):
        for written in re.findall(r"-?\d+\.\d+", line):
            decimals = len(written.split(".")[1])
            if round(expected, decimals) == float(written):
                return True
        return False
    return re.search(rf"\b{re.escape(str(expected))}\b", line, re.IGNORECASE) is not None


def is_correct(question: Question, truth: list, record: dict) -> bool:
    if truth == [None]:                                   # unanswerable: correct if the agent declines
        return DECLINE.search(answer_line(record["answer"]) or record["answer"] or "") is not None
    line = answer_line(record["answer"])
    if line is None:
        return False
    numeric = [part for part in truth if isinstance(part, (int, float))]
    if numeric and len(numbers_in(line)) > len(numeric):     # several candidates for one number: a hedge
        return False
    return all(part_matches(part, line) for part in truth)


def arguments_match(needed: dict, given: dict) -> bool:
    """The call gives every needed argument (strings compared case-insensitively)."""
    norm = lambda v: v.lower() if isinstance(v, str) else v
    return all(norm(given.get(key)) == norm(value) for key, value in needed.items())


def failure(question: Question, truth: list, record: dict) -> str:
    """Why an answer is wrong (or 'correct'):
      no tools: declined (said it cannot answer), no_answer (no ANSWER line), hallucinated (a wrong value)
      tools:    no_answer, hallucinated (an unanswerable question answered), wrong_tool (a needed tool never
                called), wrong_argument (called, but never with the needed arguments), misread_result (the
                needed results were there, the answer still wrong)"""
    if is_correct(question, truth, record):
        return "correct"
    line = answer_line(record["answer"])
    if not record["tools"]:
        if DECLINE.search(line or record["answer"] or ""):
            return "declined"
        return "no_answer" if line is None else "hallucinated"
    if record["ended"] != "answer" or line is None:
        return "no_answer"
    if truth == [None]:
        return "hallucinated"
    calls = record["tool_calls"]
    for tool, _ in question.needed:
        if not any(c["tool"] == tool for c in calls):
            return "wrong_tool"
    for tool, arguments in question.needed:
        if not any(c["tool"] == tool and c["error"] is None and arguments_match(arguments, c["arguments"])
                   for c in calls):
            return "wrong_argument"
    return "misread_result"
