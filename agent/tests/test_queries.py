# test_queries.py
# Description: Checks every query function against answers computed with pandas straight from the TSVs
#              (never from the database), on a database built fresh for the test session.
#
# Usage (from the agent folder): .venv/bin/pytest

import glob
import re

import pandas as pd
import pytest

import build_db
import queries

ROOT = build_db.ROOT
FAMILY = ROOT / "09_families/sugar_transporters"
INPUTS = ROOT / "families/sugar_transporters"


def tsv(path) -> pd.DataFrame:
    return pd.read_csv(path, sep="\t")


@pytest.fixture(scope="session")
def db(tmp_path_factory):
    path = tmp_path_factory.mktemp("db") / "results.db"
    build_db.build(path)
    return path


@pytest.fixture(scope="session")
def genomes():
    return tsv(ROOT / "00_inputs/genomes.tsv")


@pytest.fixture(scope="session")
def members():
    return tsv(FAMILY / "members.tsv")


@pytest.fixture(scope="session")
def tips():
    """Ingroup tips of the tracked subfamilies (the subfamily is the folder name)."""
    frames = [tsv(f).assign(subfamily=f.split("/")[-2])
              for f in glob.glob(str(FAMILY / "subfamilies/*/tips.tsv")) if "_node" not in f]
    all_tips = pd.concat(frames)
    return all_tips[all_tips["set"] == "ingroup"]


@pytest.fixture(scope="session")
def anchors():
    return tsv(FAMILY / "anchors.tsv")


# members_per_genome

def test_members_per_portal_matches_family_table(db):
    # members_per_genome.tsv is written by the pipeline (step F2) and is not loaded into the database
    expected = tsv(FAMILY / "members_per_genome.tsv").set_index("portal")["members"]
    got = {r["portal"]: r["members"] for r in queries.members_per_genome(db=db)}
    assert got == expected.to_dict()


@pytest.mark.parametrize("group", ["phylum", "subphylum", "order"])
def test_members_per_group(db, genomes, members, group):
    cohort = genomes[genomes["role"] == "cohort"]
    counts = cohort.merge(members, on="portal", how="left").groupby(group, dropna=False)["clean_id"].count()
    got = {r[group]: (r["members"], r["genomes"]) for r in queries.members_per_genome(group, db=db)}
    sizes = cohort.groupby(group, dropna=False).size()
    expected = {(None if pd.isna(k) else k): (counts[k], sizes[k]) for k in counts.index}
    assert got == expected


@pytest.mark.parametrize("subfamily", ["mal", "hexose", "weak"])
def test_subfamily_members_per_phylum(db, genomes, tips, subfamily):
    cohort = genomes[genomes["role"] == "cohort"]
    chosen = tips[(tips["subfamily"] == subfamily) & (tips["kind"] == "member")]
    expected = cohort.merge(chosen, on="portal", how="left").groupby("phylum")["tip_id"].count().to_dict()
    got = {r["phylum"]: r["members"] for r in queries.members_per_genome("phylum", subfamily=subfamily, db=db)}
    assert got == expected


def test_members_one_portal(db, members):
    rows = queries.members_per_genome(portal="Aspni_NRRL3_1", db=db)
    assert rows == [{"portal": "Aspni_NRRL3_1", "genomes": 1,
                     "members": int((members["portal"] == "Aspni_NRRL3_1").sum()),
                     "mean_per_genome": float((members["portal"] == "Aspni_NRRL3_1").sum())}]


def test_members_unknown_portal(db, genomes):
    with pytest.raises(ValueError, match="genome_info"):
        queries.members_per_genome(portal="Neurospora_crassa", db=db)
    shadow = genomes.loc[genomes["role"] == "shadow", "portal"].iloc[0]
    with pytest.raises(ValueError, match="no cohort genome"):
        queries.members_per_genome(portal=shadow, db=db)


def test_members_bad_arguments(db):
    with pytest.raises(ValueError):
        queries.members_per_genome("kingdom", db=db)
    with pytest.raises(ValueError, match="valid"):
        queries.members_per_genome(subfamily="maltose", db=db)


# orthogroup_summary

@pytest.mark.parametrize("orthogroup", ["OG0000008", "OG0000100", "OG0001120"])
def test_orthogroup_summary(db, members, tips, anchors, orthogroup):
    table = tsv(FAMILY / "orthogroup_summary.tsv").set_index("orthogroup")
    expected = table.loc[orthogroup]
    [row] = queries.orthogroup_summary(orthogroup, db=db)
    for column in ["genes", "species", "members", "below_coverage", "share_members", "anchors", "phyla"]:
        assert row[column] == expected[column], column
    # anchored_references is a list column of the TSV that the database does not store
    assert {r["reference_id"] for r in row["anchored_references"]} == set(expected["anchored_references"].split(","))
    assert len(row["anchored_references"]) == expected["anchors"]
    orphans = anchors[(anchors["orthogroup"] == orthogroup) & anchors["status"].str.startswith("orphan")]
    assert {r["reference_id"] for r in row["orphan_references"]} == set(orphans["reference_id"])
    in_og = tips.merge(members[members["orthogroup"] == orthogroup], left_on="tip_id", right_on="clean_id")
    assert {r["subfamily"]: r["members"] for r in row["members_per_subfamily"]} == \
        in_og["subfamily"].value_counts().to_dict()


def test_orthogroup_unknown(db):
    with pytest.raises(ValueError, match="no family members"):
        queries.orthogroup_summary("OG9999999", db=db)


# characterized_by_substrate

def substrate_terms(function) -> set[str]:
    return set() if pd.isna(function) else {t.strip().lower() for t in re.split("[;,]", function) if t.strip()}


@pytest.mark.parametrize("substrate", ["D-xylose", "hexose", "cellobiose", "maltose"])
def test_characterized_by_term(db, anchors, tips, substrate):
    references = tsv(INPUTS / "references.tsv")
    chosen = references[(references["evidence"] == "characterized")
                        & references["function"].map(lambda f: substrate.lower() in substrate_terms(f))]
    rows = queries.characterized_by_substrate(substrate, db=db)
    assert sorted(r["reference_id"] for r in rows) == sorted(chosen["reference_id"])
    tree_ids = anchors.set_index("reference_id")["tree_id"]
    for r in rows:
        expected = sorted(tips.loc[tips["tip_id"] == tree_ids.get(r["reference_id"]), "subfamily"])
        assert r["subfamilies"] == expected


@pytest.mark.parametrize("label", ["D-glucose", "uronic acids"])
def test_characterized_by_label(db, label):
    columns = tsv(INPUTS / "function_columns.tsv").set_index("label")
    terms = {t.strip().lower() for t in columns.loc[label, "terms"].split(",")}
    references = tsv(INPUTS / "references.tsv")
    chosen = references[(references["evidence"] == "characterized")
                        & references["function"].map(lambda f: bool(substrate_terms(f) & terms))]
    rows = queries.characterized_by_substrate(label, match="label", db=db)
    assert sorted(r["reference_id"] for r in rows) == sorted(chosen["reference_id"])


def test_characterized_unknown(db):
    with pytest.raises(ValueError, match="valid"):
        queries.characterized_by_substrate("glucose", db=db)
    with pytest.raises(ValueError, match="valid"):
        queries.characterized_by_substrate("glucose", match="label", db=db)


# protein_info

def test_protein_info_members(db, members, tips, anchors):
    sample = members.sample(50, random_state=1)
    # make sure some anchored members are among them
    anchored = anchors[~anchors["status"].str.startswith("orphan")]
    sample = pd.concat([sample, members[members["clean_id"].isin(anchored["cohort_protein"].head(10))]])
    for m in sample.itertuples():
        [row] = queries.protein_info(m.clean_id, db=db)
        assert (row["portal"], row["orthogroup"]) == (m.portal, m.orthogroup)
        assert row["subfamilies"] == sorted(tips.loc[tips["tip_id"] == m.clean_id, "subfamily"])
        assert sorted(r["reference_id"] for r in row["references"]) == \
            sorted(anchored.loc[anchored["cohort_protein"] == m.clean_id, "reference_id"])


def test_protein_info_orphans(db, anchors, tips):
    orphans = anchors[anchors["status"].str.startswith("orphan")]
    for a in orphans.itertuples():
        [row] = queries.protein_info(a.tree_id, db=db)
        assert (row["reference_id"], row["kind"]) == (a.reference_id, "orphan reference")
        assert row["subfamilies"] == sorted(tips.loc[tips["tip_id"] == a.tree_id, "subfamily"])


def test_protein_info_unknown(db):
    with pytest.raises(ValueError, match="no protein"):
        queries.protein_info("Nothing-1", db=db)


# structure_evaluation

SUMMARIES = {"structure_trees": ("70_structure/evaluation/summary.tsv", "tree", "nn_share_shuffled"),
             "pocket_trees": ("70_structure/pockets/evaluation/trees/summary.tsv", "tree", "nn_share_shuffled"),
             "pocket_distances": ("70_structure/pockets/evaluation/summary.tsv", "method", "nn_chance")}


@pytest.mark.parametrize("analysis", SUMMARIES)
def test_structure_evaluation(db, analysis):
    path, method_column, chance_column = SUMMARIES[analysis]
    expected = tsv(ROOT / path).set_index(method_column)
    rows = queries.structure_evaluation(analysis, db=db)
    assert sorted(r["method"] for r in rows) == sorted(expected.index)
    for r in rows:
        assert r["nn_share"] == expected.loc[r["method"], "nn_share"]
        assert r["nn_chance"] == expected.loc[r["method"], chance_column]
    if analysis == "pocket_distances":
        core = next(r for r in rows if r["method"] == "pocket_core")
        assert core["nn_p_vs_sequence_ml"] == expected.loc["pocket_core", "nn_p_vs_sequence_ml"]


def test_structure_per_substrate(db):
    expected = tsv(ROOT / "70_structure/evaluation/per_substrate.tsv")
    expected = expected[expected["tree"] == "structure_lddt"].set_index("substrate")["purity"].to_dict()
    rows = queries.structure_evaluation("structure_trees", "structure_lddt", per_substrate=True, db=db)
    assert {r["substrate"]: r["purity"] for r in rows} == expected


def test_structure_bad_arguments(db):
    with pytest.raises(ValueError):
        queries.structure_evaluation("alphafold", db=db)
    with pytest.raises(ValueError, match="valid"):
        queries.structure_evaluation(method="esm", db=db)


# genome_info

def test_genome_info_by_species(db, genomes):
    expected = genomes[genomes["species"].str.contains("aspergillus", case=False)]["portal"]
    assert sorted(r["portal"] for r in queries.genome_info("aspergillus", db=db)) == sorted(expected)


def test_genome_info_no_match(db):
    with pytest.raises(ValueError, match="members_per_genome"):
        queries.genome_info("basidiomycota", db=db)


def test_genome_info_qc(db):
    stats = tsv(ROOT / "02_assembly_stats/assembly_stats.tsv").set_index("portal")
    busco = tsv(ROOT / "04_BUSCO/busco_full_table_collapsed_proteomes.tsv")
    markers = busco["Busco id"].nunique()
    for portal in ["Aspni_NRRL3_1", "Neosp1", "Spipu1"]:
        [row] = queries.genome_info(portal, db=db)
        own = busco[busco["portal"] == portal]
        complete = own.loc[own["Status"].isin(["Complete", "Duplicated"]), "Busco id"].nunique()
        assert row["busco_complete_pct"] == round(complete / markers * 100, 2)
        assert (row["assembly_bp"], row["n50"]) == (stats.loc[portal, "sum_len"], stats.loc[portal, "N50"])
