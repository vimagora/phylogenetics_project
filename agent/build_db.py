#!/usr/bin/env python3
# build_db.py
# Description: Builds the SQLite results database (schema.sql) from the result tables tracked in git,
#              so it can be rebuilt from a fresh clone with one command. Tables are loaded parents
#              first with foreign-key checks on, so a value without a parent stops the build.
# Author: Victor M. Gonzalez Ramos
# Date: 2026-11-18
# Version: 1.0
#
# Usage (from any folder): python agent/build_db.py [--db agent/results.db]
# Output: the database file (replaced if it exists).

import argparse
import re
import sqlite3
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parent.parent      # the project folder
AGENT = ROOT / "agent"
FAMILIES = ["sugar_transporters"]                  # families with results
BUSCO_MARKERS = 1122                               # fungi_odb12


def read(path: str) -> pd.DataFrame:
    """A TSV of the project, empty cells as NaN (stored as NULL)."""
    return pd.read_csv(ROOT / path, sep="\t")


def insert(con: sqlite3.Connection, table: str, df: pd.DataFrame) -> None:
    """Appends rows to a table that schema.sql already created (columns matched by name)."""
    df.to_sql(table, con, if_exists="append", index=False)


def split_terms(function: str) -> list[str]:
    """Substrate terms of a reference's function, e.g. 'D-xylose;hexose' -> ['d-xylose', 'hexose']."""
    if pd.isna(function):
        return []
    return sorted({t.strip().lower() for t in re.split("[;,]", function) if t.strip()})


def load_genomes(con: sqlite3.Connection) -> None:
    genomes = read("00_inputs/genomes.tsv")
    insert(con, "genome", genomes[["portal", "ncbi_taxid", "species", "phylum", "subphylum", "class",
                                    "order", "role"]])

    stats = read("02_assembly_stats/assembly_stats.tsv").rename(
        columns={"sum_len": "assembly_bp", "num_seqs": "contigs", "N50": "n50", "GC(%)": "gc_pct"})
    proteins = read("03_isoforms/summary.tsv").rename(columns={"proteins_out": "proteins"})

    # BUSCO: one row per marker, or per copy of a duplicated marker, so markers are counted once
    busco = read("04_BUSCO/busco_full_table_collapsed_proteomes.tsv")
    counts = (busco.drop_duplicates(["portal", "Busco id"])
              .pivot_table(index="portal", columns="Status", values="Busco id", aggfunc="count", fill_value=0)
              .rename(columns={"Complete": "busco_single", "Duplicated": "busco_duplicated",
                               "Fragmented": "busco_fragmented", "Missing": "busco_missing"})
              .reset_index())
    counts["busco_complete_pct"] = ((counts["busco_single"] + counts["busco_duplicated"])
                                    / BUSCO_MARKERS * 100).round(2)

    # The tables also cover candidate genomes that were not chosen: keep the 166 in genome
    qc = (genomes[["portal"]]
          .merge(stats[["portal", "assembly_bp", "contigs", "n50", "gc_pct"]], on="portal", how="left")
          .merge(proteins[["portal", "proteins"]], on="portal", how="left")
          .merge(counts, on="portal", how="left"))
    insert(con, "genome_qc", qc[["portal", "assembly_bp", "contigs", "n50", "gc_pct", "proteins", "busco_single",
                                 "busco_duplicated", "busco_fragmented", "busco_missing", "busco_complete_pct"]])


def load_family(con: sqlite3.Connection, family: str) -> None:
    results = f"09_families/{family}"
    inputs = f"families/{family}"
    members = read(f"{results}/members.tsv")
    insert(con, "family", pd.DataFrame({"family": [family], "hmm": [",".join(sorted(members["hmm"].unique()))]}))

    orthogroups = read(f"{results}/orthogroup_summary.tsv").assign(family=family)
    insert(con, "orthogroup", orthogroups[["family", "orthogroup", "genes", "species", "members", "below_coverage",
                                           "share_members", "anchors", "phyla"]])
    insert(con, "member", members.assign(family=family)[["clean_id", "family", "portal", "orthogroup",
                                                         "hmm_coverage"]])

    references = read(f"{inputs}/references.tsv").rename(columns={"references": "citation"})
    references["used"] = references["use"].astype(str).str.upper().eq("TRUE").astype(int)
    insert(con, "reference", references.assign(family=family)[["reference_id", "family", "evidence", "species",
                                                               "protein_name", "role", "function", "citation",
                                                               "used"]])
    terms = [(r.reference_id, t) for r in references.itertuples() for t in split_terms(r.function)]
    insert(con, "reference_substrate", pd.DataFrame(terms, columns=["reference_id", "term"]))

    labels = read(f"{inputs}/function_columns.tsv")
    pairs = {(t.strip().lower(), r.label) for r in labels.itertuples() for t in r.terms.split(",")}
    insert(con, "substrate_label", pd.DataFrame(sorted(pairs), columns=["term", "label"]).assign(family=family))

    anchors = read(f"{results}/anchors.tsv")
    insert(con, "anchor", anchors[["reference_id", "status", "cohort_protein", "identity", "query_coverage",
                                   "subject_coverage", "orthogroup", "tree_id"]])

    # Subfamilies: one row per ingroup definition in subfamilies.tsv
    table = read(f"{inputs}/subfamilies.tsv")
    ingroup = table[table["set"] == "ingroup"].astype({"definition": str})
    subfamilies = (ingroup.groupby("subfamily", sort=False)
                   .agg(definition=("definition", "; ".join), notes=("notes", "first")).reset_index())
    insert(con, "subfamily", subfamilies.assign(family=family))
    for name in subfamilies["subfamily"]:
        tips = read(f"{results}/subfamilies/{name}/tips.tsv")
        tips = tips[tips["set"] == "ingroup"].assign(subfamily=name)
        insert(con, "subfamily_member", tips[["subfamily", "tip_id", "kind", "portal"]])


def load_structure(con: sqlite3.Connection) -> None:
    """The structure concept test (sugar transporters only)."""
    trees = pd.concat([
        read("70_structure/evaluation/summary.tsv").assign(analysis="structure_trees"),
        read("70_structure/pockets/evaluation/trees/summary.tsv").assign(analysis="pocket_trees")])
    trees = trees.rename(columns={"tree": "method", "transporters_scored": "transporters",
                                  "nn_share_shuffled": "nn_chance", "nn_p_value": "nn_p"})
    distances = read("70_structure/pockets/evaluation/summary.tsv").assign(analysis="pocket_distances")
    distances = distances.rename(columns={"nn_p_shuffled": "nn_p", "cross_p_shuffled": "cross_p"})
    columns = ["analysis", "method", "transporters", "nn_share", "nn_chance", "nn_p"]
    insert(con, "structure_eval", trees[columns + ["mean_purity"]])
    insert(con, "structure_eval", distances[columns + ["cross_share", "cross_chance", "cross_p",
                                                       "nn_p_vs_sequence_ml", "cross_p_vs_sequence_ml",
                                                       "nn_p_vs_random_columns", "cross_p_vs_random_columns"]])

    substrates = pd.concat([
        read("70_structure/evaluation/per_substrate.tsv").assign(analysis="structure_trees"),
        read("70_structure/pockets/evaluation/trees/per_substrate.tsv").assign(analysis="pocket_trees")])
    insert(con, "structure_substrate", substrates.rename(columns={"tree": "method"})[
        ["analysis", "method", "substrate", "transporters", "clade_transporters", "purity"]])


def build(db: Path) -> None:
    db.unlink(missing_ok=True)
    con = sqlite3.connect(db)
    con.execute("PRAGMA foreign_keys = ON")
    con.executescript((AGENT / "schema.sql").read_text())
    load_genomes(con)
    for family in FAMILIES:
        load_family(con, family)
    load_structure(con)
    con.commit()
    con.close()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Build the SQLite results database from the tracked TSVs.")
    parser.add_argument("--db", type=Path, default=AGENT / "results.db")
    args = parser.parse_args()
    build(args.db)
    con = sqlite3.connect(args.db)
    for (table,) in con.execute("SELECT name FROM sqlite_master WHERE type = 'table' ORDER BY name"):
        print(f"{table}\t{con.execute(f'SELECT COUNT(*) FROM {table}').fetchone()[0]}")
