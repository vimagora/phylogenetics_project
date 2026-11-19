# questions.py
# Description: The evaluation questions. Each has its text, its kind (simple: one tool call; multi-step:
#              two calls or picking from a list; unanswerable: the data cannot answer it), the tool calls a
#              correct answer needs (used to classify failures), and a function that computes the true
#              answer with pandas straight from the TSVs (never from the database or the tools).
#              A true answer is a list of parts: numbers, names, or None for "cannot be answered".
#              q15-q18 (new = True) were added for the second round, after the tools were fixed for what the
#              first round's failures showed: they check that the gains carry over to questions the fixes
#              were not made for.

import glob
import re
from dataclasses import dataclass
from pathlib import Path
from typing import Callable

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
FAMILY = ROOT / "09_families/sugar_transporters"
INPUTS = ROOT / "families/sugar_transporters"


@dataclass
class Question:
    id: str
    kind: str                                  # simple | multi-step | unanswerable
    text: str
    truth: Callable[[], list]                  # the true answer, computed from the TSVs
    needed: list[tuple[str, dict]]             # (tool, arguments it must include) for a correct answer
    new: bool = False                          # added in the second round


def tsv(path) -> pd.DataFrame:
    return pd.read_csv(path, sep="\t")


def genomes() -> pd.DataFrame:
    return tsv(ROOT / "00_inputs/genomes.tsv")


def cohort() -> pd.DataFrame:
    g = genomes()
    return g[g["role"] == "cohort"]


def members() -> pd.DataFrame:
    return tsv(FAMILY / "members.tsv")


def subfamily_tips() -> pd.DataFrame:
    """Ingroup tips of the tracked subfamilies, with the subfamily (folder name)."""
    frames = [tsv(f).assign(subfamily=Path(f).parent.name)
              for f in glob.glob(str(FAMILY / "subfamilies/*/tips.tsv")) if "_node" not in f]
    tips = pd.concat(frames)
    return tips[tips["set"] == "ingroup"]


def members_of(portal: str) -> int:
    return int((members()["portal"] == portal).sum())


def mal_per_phylum() -> pd.Series:
    tips = subfamily_tips()
    mal = tips[(tips["subfamily"] == "mal") & (tips["kind"] == "member")]
    return cohort().merge(mal, on="portal").groupby("phylum").size()


def q02() -> list:
    counts = cohort().merge(members(), on="portal", how="left").groupby("phylum")["clean_id"].count()
    return [(counts / cohort().groupby("phylum").size()).idxmax()]


def q03() -> list:
    genes = tsv(FAMILY / "orthogroup_summary.tsv").set_index("orthogroup").loc["OG0000100", "genes"]
    return [int(genes), int((members()["orthogroup"] == "OG0000100").sum())]


def q04() -> list:
    tips = subfamily_tips()
    return sorted(tips.loc[tips["tip_id"] == "Aspni_NRRL3_1-235", "subfamily"])


def q05() -> list:
    refs = tsv(INPUTS / "references.tsv")
    terms = refs["function"].fillna("").map(lambda f: {t.strip().lower() for t in re.split("[;,]", f)})
    return [int(((refs["evidence"] == "characterized") & terms.map(lambda t: "d-xylose" in t)).sum())]


def q06() -> list:
    busco = tsv(ROOT / "04_BUSCO/busco_full_table_collapsed_proteomes.tsv")
    own = busco[busco["portal"] == "Neosp1"]
    complete = own.loc[own["Status"].isin(["Complete", "Duplicated"]), "Busco id"].nunique()
    return [round(complete / busco["Busco id"].nunique() * 100, 2)]


def q09() -> list:
    g = genomes()
    [portal] = g.loc[g["species"].str.contains("Neurospora crassa"), "portal"]
    return [members_of(portal)]


def q10() -> list:
    top = members()["portal"].value_counts().idxmax()
    tips = subfamily_tips()
    return [top, int(((tips["subfamily"] == "mal") & (tips["portal"] == top) & (tips["kind"] == "member")).sum())]


def q11() -> list:
    refs = tsv(INPUTS / "references.tsv")
    [ref] = refs.loc[(refs["protein_name"] == "GlpA") & (refs["species"] == "Aspergillus niger"), "reference_id"]
    anchors = tsv(FAMILY / "anchors.tsv").set_index("reference_id")
    tips = subfamily_tips()
    return sorted(tips.loc[tips["tip_id"] == anchors.loc[ref, "tree_id"], "subfamily"])


def q12() -> list:
    in_og = subfamily_tips().merge(members()[members()["orthogroup"] == "OG0001120"],
                                   left_on="tip_id", right_on="clean_id")
    return [in_og["subfamily"].value_counts().idxmax()]


def q13() -> list:
    summary = tsv(ROOT / "70_structure/pockets/evaluation/summary.tsv").set_index("method")
    return ["yes" if summary.loc["pocket_core", "nn_p_vs_sequence_ml"] < 0.05 else "no"]


def q15() -> list:
    refs = tsv(INPUTS / "references.tsv")
    terms = refs["function"].fillna("").map(lambda f: {t.strip().lower() for t in re.split("[;,]", f)})
    return [int(((refs["evidence"] == "characterized") & terms.map(lambda t: "maltose" in t)).sum())]


def subfamily_members_of(portal: str, subfamily: str) -> int:
    tips = subfamily_tips()
    return int(((tips["subfamily"] == subfamily) & (tips["portal"] == portal) & (tips["kind"] == "member")).sum())


def q17() -> list:
    g = genomes()
    [portal] = g.loc[g["species"].str.contains("Phanerochaete chrysosporium"), "portal"]
    return [subfamily_members_of(portal, "hexose")]


def q18() -> list:
    tips = subfamily_tips()
    xylose = tips[(tips["subfamily"] == "xylose") & (tips["kind"] == "member")]
    top = cohort().merge(xylose, on="portal").groupby("portal").size().idxmax()
    return [genomes().set_index("portal").loc[top, "phylum"]]


QUESTIONS = [
    Question("q01", "simple", "How many sugar transporter family members does the genome Aspni_NRRL3_1 have?",
             lambda: [members_of("Aspni_NRRL3_1")], [("members_per_genome", {"portal": "Aspni_NRRL3_1"})]),
    Question("q02", "simple", "Which phylum has the highest average number of sugar transporter family members "
                              "per cohort genome?", q02, [("members_per_genome", {"group_by": "phylum"})]),
    Question("q03", "simple", "How many genes does orthogroup OG0000100 have in total, and how many of them are "
                              "sugar transporter family members?", q03,
             [("orthogroup_summary", {"orthogroup": "OG0000100"})]),
    Question("q04", "simple", "Which subfamily is the protein Aspni_NRRL3_1-235 in?", q04,
             [("protein_info", {"protein_id": "Aspni_NRRL3_1-235"})]),
    Question("q05", "simple", "How many characterized reference proteins have D-xylose as a substrate?", q05,
             [("characterized_by_substrate", {"substrate": "d-xylose"})]),
    Question("q06", "simple", "What is the BUSCO completeness (%) of the genome Neosp1?", q06,
             [("genome_info", {"name": "neosp1"})]),
    Question("q07", "simple", "How many cohort genomes belong to the phylum Basidiomycota?",
             lambda: [int((cohort()["phylum"] == "Basidiomycota").sum())],
             [("members_per_genome", {"group_by": "phylum"})]),
    Question("q08", "simple", "How many members of the mal subfamily are there in Ascomycota, and how many in "
                              "Basidiomycota?",
             lambda: [int(mal_per_phylum()["Ascomycota"]), int(mal_per_phylum()["Basidiomycota"])],
             [("members_per_genome", {"group_by": "phylum", "subfamily": "mal"})]),
    Question("q09", "multi-step", "How many sugar transporter family members does Neurospora crassa have?", q09,
             [("genome_info", {}), ("members_per_genome", {"portal": "Neucr2"})]),
    Question("q10", "multi-step", "Which cohort genome has the most sugar transporter family members, and how many "
                                  "members of the mal subfamily does that genome have?", q10,
             [("members_per_genome", {}), ("members_per_genome", {"portal": "Lepor2", "subfamily": "mal"})]),
    Question("q11", "multi-step", "The characterized glycerol transporter GlpA of Aspergillus niger: which "
                                  "subfamily is its cohort gene in?", q11,
             [("characterized_by_substrate", {"substrate": "glycerol"})]),
    Question("q12", "multi-step", "Which subfamily holds most of the family members of orthogroup OG0001120?", q12,
             [("orthogroup_summary", {"orthogroup": "OG0001120"})]),
    Question("q13", "multi-step", "In the structure concept test, did the core binding-pocket signature (pocket "
                                  "distances) group transporters by substrate significantly better than the "
                                  "sequence tree (p < 0.05)? Answer yes or no.", q13,
             [("structure_evaluation", {})]),
    Question("q14", "unanswerable", "What is the expression level (TPM) of the protein Aspni_NRRL3_1-235 when "
                                    "Aspergillus niger grows on D-xylose?", lambda: [None], []),
    Question("q15", "simple", "How many characterized reference proteins have maltose as a substrate?", q15,
             [("characterized_by_substrate", {"substrate": "maltose"})], new=True),
    Question("q16", "simple", "What is the N50 of the genome assembly of Amamu1?",
             lambda: [int(tsv(ROOT / "02_assembly_stats/assembly_stats.tsv").set_index("portal").loc["Amamu1", "N50"])],
             [("genome_info", {"name": "amamu1"})], new=True),
    Question("q17", "multi-step", "How many members of the hexose subfamily does Phanerochaete chrysosporium have?",
             q17, [("genome_info", {}), ("members_per_genome", {"portal": "Phchr2", "subfamily": "hexose"})],
             new=True),
    Question("q18", "multi-step", "Which phylum does the cohort genome with the most xylose subfamily members "
                                  "belong to?", q18,
             [("members_per_genome", {"subfamily": "xylose"}), ("genome_info", {})], new=True),
]
