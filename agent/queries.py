#!/usr/bin/env python3
# queries.py
# Description: Read-only query functions over the results database (build_db.py). They are the only
#              way the agent reaches the data: each returns a list of plain dicts (JSON-ready), and
#              raises ValueError with the valid choices when an argument names nothing in the database,
#              so the caller can correct itself. The family is the sugar transporters, the only one in
#              the database so far.
# Author: Victor M. Gonzalez Ramos
# Date: 2026-11-18
# Version: 1.1 (unknown portals, proteins and orthogroups, and empty genome searches, raise ValueError)

import sqlite3
from contextlib import closing
from pathlib import Path
from typing import Any, Literal

DB = Path(__file__).resolve().parent / "results.db"
Rows = list[dict[str, Any]]
GROUPS = ("portal", "phylum", "subphylum", "class", "order")
ANALYSES = ("structure_trees", "pocket_trees", "pocket_distances")


def connect(db: Path = DB) -> sqlite3.Connection:
    """Opens the database read-only; rows come back as sqlite3.Row (usable as dicts)."""
    if not Path(db).exists():
        raise FileNotFoundError(f"{db} not found; build it with: python agent/build_db.py")
    con = sqlite3.connect(f"file:{db}?mode=ro", uri=True)
    con.row_factory = sqlite3.Row
    return con


def fetch(sql: str, params: tuple = (), db: Path = DB) -> Rows:
    with closing(connect(db)) as con:     # closes the connection afterwards
        return [dict(row) for row in con.execute(sql, params)]


def valid(column: str, table: str, db: Path = DB) -> list[str]:
    """The distinct values of a column, for error messages."""
    return [r["v"] for r in fetch(f"SELECT DISTINCT {column} AS v FROM {table} ORDER BY v", db=db)]


def subfamilies_of(tip_id: str, db: Path = DB) -> list[str]:
    rows = fetch("SELECT subfamily FROM subfamily_member WHERE tip_id = ? ORDER BY subfamily", (tip_id,), db)
    return [r["subfamily"] for r in rows]


def members_per_genome(group_by: Literal["portal", "phylum", "subphylum", "class", "order"] = "portal",
                       portal: str | None = None, subfamily: str | None = None, db: Path = DB) -> Rows:
    """Family members (or members of one subfamily) in the 150 cohort genomes, counted per genome or per
    taxonomic group. Genomes without members count as zero. Sorted by members, most first."""
    if group_by not in GROUPS:
        raise ValueError(f"group_by must be one of {GROUPS}")
    if subfamily is None:
        source, params = "SELECT clean_id AS id, portal FROM member", []
    elif subfamily in valid("subfamily", "subfamily", db):
        source = "SELECT tip_id AS id, portal FROM subfamily_member WHERE subfamily = ? AND kind = 'member'"
        params = [subfamily]
    else:
        raise ValueError(f"unknown subfamily {subfamily!r}; valid: {valid('subfamily', 'subfamily', db)}")
    where = "g.role = 'cohort'"
    if portal is not None:
        if not fetch("SELECT 1 FROM genome WHERE portal = ? AND role = 'cohort'", (portal,), db):
            raise ValueError(f"no cohort genome has the portal {portal!r}; portals are IDs, not species names: "
                             "look the portal up with genome_info")
        where += " AND g.portal = ?"
        params.append(portal)
    # group_by is checked against GROUPS above, so it is safe to put in the SQL text
    sql = f"""SELECT g."{group_by}" AS "{group_by}", COUNT(DISTINCT g.portal) AS genomes, COUNT(x.id) AS members,
                     ROUND(COUNT(x.id) * 1.0 / COUNT(DISTINCT g.portal), 2) AS mean_per_genome
              FROM genome g LEFT JOIN ({source}) x ON x.portal = g.portal
              WHERE {where}
              GROUP BY g."{group_by}"
              ORDER BY members DESC, g."{group_by}" """
    return fetch(sql, tuple(params), db)


def orthogroup_summary(orthogroup: str, db: Path = DB) -> Rows:
    """One orthogroup: size, members, phyla, the references anchored in it (their own gene is in the
    orthogroup), the orphan references whose nearest cohort protein is in it, and its members per
    subfamily."""
    rows = fetch("SELECT * FROM orthogroup WHERE orthogroup = ?", (orthogroup,), db)
    if not rows:
        raise ValueError(f"orthogroup {orthogroup!r} has no family members (IDs look like OG0000008)")
    references = """SELECT r.reference_id, r.evidence, r.species, r.protein_name, r.function, a.status
                    FROM anchor a JOIN reference r USING (reference_id)
                    WHERE a.orthogroup = ? AND a.status {} LIKE 'orphan%' ORDER BY r.reference_id"""
    for row in rows:
        row["anchored_references"] = fetch(references.format("NOT"), (orthogroup,), db)
        row["orphan_references"] = fetch(references.format(""), (orthogroup,), db)
        row["members_per_subfamily"] = fetch(
            """SELECT s.subfamily, COUNT(*) AS members
               FROM subfamily_member s JOIN member m ON m.clean_id = s.tip_id
               WHERE m.orthogroup = ? GROUP BY s.subfamily ORDER BY members DESC""", (orthogroup,), db)
    return rows


def characterized_by_substrate(substrate: str, match: Literal["term", "label"] = "term",
                               db: Path = DB) -> Rows:
    """Characterized reference proteins with a substrate, their cohort gene (if anchored) and subfamilies.
    match='term' matches the substrate as written in the source (case-insensitive, e.g. 'd-glucose' does
    not include proteins annotated only as 'hexose'); match='label' uses the figure labels, where e.g.
    'D-glucose' includes 'hexose'."""
    if match == "term":
        terms = [substrate.strip().lower()]
        if terms[0] not in valid("term", "reference_substrate", db):
            raise ValueError(f"unknown term {substrate!r}; valid: {valid('term', 'reference_substrate', db)}")
    elif match == "label":
        terms = [r["term"] for r in fetch("SELECT term FROM substrate_label WHERE lower(label) = lower(?)",
                                          (substrate.strip(),), db)]
        if not terms:
            raise ValueError(f"unknown label {substrate!r}; valid: {valid('label', 'substrate_label', db)}")
    else:
        raise ValueError("match must be 'term' or 'label'")
    marks = ",".join("?" * len(terms))
    rows = fetch(f"""SELECT r.reference_id, r.species, r.protein_name, r.role, r.function, a.status,
                            CASE WHEN a.status LIKE 'orphan%' THEN NULL ELSE a.cohort_protein END AS cohort_protein,
                            a.orthogroup, a.tree_id
                     FROM reference r LEFT JOIN anchor a USING (reference_id)
                     WHERE r.evidence = 'characterized'
                       AND r.reference_id IN (SELECT reference_id FROM reference_substrate WHERE term IN ({marks}))
                     ORDER BY r.reference_id""", tuple(terms), db)
    for row in rows:
        tree_id = row.pop("tree_id")
        row["subfamilies"] = subfamilies_of(tree_id, db) if tree_id else []
        row["matched_terms"] = terms
    return rows


def protein_info(protein_id: str, db: Path = DB) -> Rows:
    """One protein by its tree ID: a family member (<portal>-<proteinId>, e.g. Aspni_NRRL3_1-235) or an
    orphan reference without a cohort gene (e.g. Aspnid-CltA). Gives its genome, orthogroup,
    subfamilies and the references anchored to it."""
    rows = fetch("""SELECT m.clean_id AS protein_id, 'member' AS kind, m.portal, g.species, g.phylum,
                           m.orthogroup, m.hmm_coverage
                    FROM member m JOIN genome g USING (portal) WHERE m.clean_id = ?""", (protein_id,), db)
    if rows:
        rows[0]["references"] = fetch(
            """SELECT a.reference_id, r.evidence, r.protein_name, r.function, a.status, a.identity
               FROM anchor a JOIN reference r USING (reference_id)
               WHERE a.cohort_protein = ? AND a.status NOT LIKE 'orphan%'""", (protein_id,), db)
    else:
        rows = fetch("""SELECT a.tree_id AS protein_id, 'orphan reference' AS kind, r.species, a.orthogroup,
                               a.reference_id, r.evidence, r.protein_name, r.function, a.status,
                               a.cohort_protein AS nearest_cohort_protein
                        FROM anchor a JOIN reference r USING (reference_id)
                        WHERE a.tree_id = ? AND a.status LIKE 'orphan%'""", (protein_id,), db)
    for row in rows:
        row["subfamilies"] = subfamilies_of(protein_id, db)
    if not rows:
        raise ValueError(f"no protein {protein_id!r} in the family; IDs are '<portal>-<proteinId>' for members or "
                         "a reference's tree ID for orphans")
    return rows


def structure_evaluation(analysis: str | None = None, method: str | None = None,
                         per_substrate: bool = False, db: Path = DB) -> Rows:
    """Results of the structure concept test (sugar transporters): whether structure or binding-pocket
    similarity groups characterized transporters by substrate better than the sequence tree
    (method sequence_ml). With per_substrate, the clade purity of each substrate instead."""
    if analysis is not None and analysis not in ANALYSES:
        raise ValueError(f"analysis must be one of {ANALYSES}")
    table = "structure_substrate" if per_substrate else "structure_eval"
    if method is not None and method not in valid("method", table, db):
        raise ValueError(f"unknown method {method!r}; valid: {valid('method', table, db)}")
    sql = f"SELECT * FROM {table} WHERE (? IS NULL OR analysis = ?) AND (? IS NULL OR method = ?)"
    return fetch(sql + " ORDER BY analysis, method", (analysis, analysis, method, method), db)


def genome_info(name: str, db: Path = DB) -> Rows:
    """Genomes by portal (exact, e.g. Aspni_NRRL3_1) or by part of the species name (case-insensitive,
    e.g. 'aspergillus niger'): taxonomy, role (cohort or shadow), assembly and BUSCO statistics."""
    sql = """SELECT * FROM genome g JOIN genome_qc q USING (portal)
             WHERE g.portal = ? OR g.species LIKE '%' || ? || '%' ORDER BY g.portal"""
    rows = fetch(sql, (name, name.strip()), db)
    if not rows:
        raise ValueError(f"no genome matches {name!r}; search by portal or by genus or species name. For counts "
                         "per phylum or another taxonomic group, use members_per_genome")
    return rows
