-- schema.sql
-- Description: SQLite schema of the results database built by build_db.py from the tracked result tables.
--              Each table names its source in a comment. Foreign keys are declared where every value
--              exists in the parent table; build_db.py turns on foreign-key checks while loading.

-- 00_inputs/genomes.tsv: the 150 cohort genomes and 16 shadow genomes
CREATE TABLE genome (
    portal      TEXT PRIMARY KEY,
    ncbi_taxid  INTEGER,
    species     TEXT NOT NULL,
    phylum      TEXT,
    subphylum   TEXT,
    class       TEXT,
    "order"     TEXT,
    role        TEXT NOT NULL            -- cohort | shadow
);

-- 02_assembly_stats/assembly_stats.tsv, 03_isoforms/summary.tsv and
-- 04_BUSCO/busco_full_table_collapsed_proteomes.tsv (counted per genome; 1,122 fungi_odb12 markers)
CREATE TABLE genome_qc (
    portal              TEXT PRIMARY KEY REFERENCES genome(portal),
    assembly_bp         INTEGER,         -- sum_len
    contigs             INTEGER,         -- num_seqs
    n50                 INTEGER,
    gc_pct              REAL,
    proteins            INTEGER,         -- proteome size after collapsing isoforms (proteins_out)
    busco_single        INTEGER,
    busco_duplicated    INTEGER,
    busco_fragmented    INTEGER,
    busco_missing       INTEGER,
    busco_complete_pct  REAL             -- (single + duplicated) / markers * 100
);

-- One row per gene family with results (the HMM comes from members.tsv)
CREATE TABLE family (
    family  TEXT PRIMARY KEY,
    hmm     TEXT
);

-- 09_families/<family>/orthogroup_summary.tsv (the list columns are left out: they follow from anchor)
CREATE TABLE orthogroup (
    family          TEXT NOT NULL REFERENCES family(family),
    orthogroup      TEXT NOT NULL,
    genes           INTEGER,             -- all genes of the orthogroup, members or not
    species         INTEGER,             -- genomes with at least one gene
    members         INTEGER,             -- genes that are family members
    below_coverage  INTEGER,             -- genes with an HMM hit below the coverage cut-off
    share_members   REAL,
    anchors         INTEGER,
    phyla           TEXT,                -- comma-separated
    PRIMARY KEY (family, orthogroup)
);

-- 09_families/<family>/members.tsv
CREATE TABLE member (
    clean_id      TEXT PRIMARY KEY,      -- <portal>-<proteinId>
    family        TEXT NOT NULL REFERENCES family(family),
    portal        TEXT NOT NULL REFERENCES genome(portal),
    orthogroup    TEXT,
    hmm_coverage  REAL,
    FOREIGN KEY (family, orthogroup) REFERENCES orthogroup(family, orthogroup)
);

-- families/<family>/references.tsv (the sequence column is left out)
CREATE TABLE reference (
    reference_id  TEXT PRIMARY KEY,
    family        TEXT NOT NULL REFERENCES family(family),
    evidence      TEXT NOT NULL,         -- characterized | predicted
    species       TEXT,
    protein_name  TEXT,
    role          TEXT,                  -- transporter | sensor
    function      TEXT,                  -- substrates as written in the source
    citation      TEXT,
    used          INTEGER NOT NULL       -- 1 if used in the family (use = TRUE)
);

-- reference.function split on ';' and ',' (lower case, trimmed)
CREATE TABLE reference_substrate (
    reference_id  TEXT NOT NULL REFERENCES reference(reference_id),
    term          TEXT NOT NULL,
    PRIMARY KEY (reference_id, term)
);

-- families/<family>/function_columns.tsv: the figure labels of each term; one term can have several
-- labels (e.g. hexose -> D-glucose, D-fructose, D-mannose, D-galactose)
CREATE TABLE substrate_label (
    family  TEXT NOT NULL REFERENCES family(family),
    term    TEXT NOT NULL,
    label   TEXT NOT NULL,
    PRIMARY KEY (family, term, label)
);

-- 09_families/<family>/anchors.tsv. For anchors, cohort_protein is the reference's own gene in the
-- cohort; for orphans (status orphan_*), it is only the nearest cohort protein, and tree_id is a
-- pseudo tip (e.g. Aspnid-CltA). cohort_protein has no foreign key: one orphan's nearest hit is not
-- a family member.
CREATE TABLE anchor (
    reference_id      TEXT PRIMARY KEY REFERENCES reference(reference_id),
    status            TEXT NOT NULL,
    cohort_protein    TEXT,
    identity          REAL,
    query_coverage    REAL,
    subject_coverage  REAL,
    orthogroup        TEXT,
    tree_id           TEXT               -- the tip in the family and subfamily trees
);

-- families/<family>/subfamilies.tsv (ingroup rows; a subfamily defined by two rows has both
-- definitions joined with '; ')
CREATE TABLE subfamily (
    subfamily   TEXT PRIMARY KEY,
    family      TEXT NOT NULL REFERENCES family(family),
    definition  TEXT,                    -- node number in the family FastTree, tips or orthogroups
    notes       TEXT
);

-- 09_families/<family>/subfamilies/<subfamily>/tips.tsv, ingroup only (outgroups are a sample, not
-- members). A protein can be in two subfamilies (three are in both cdt and weak).
CREATE TABLE subfamily_member (
    subfamily  TEXT NOT NULL REFERENCES subfamily(subfamily),
    tip_id     TEXT NOT NULL,            -- member.clean_id, or anchor.tree_id for an orphan reference
    kind       TEXT NOT NULL,            -- member | orphan
    portal     TEXT,                     -- for orphans, a pseudo portal (e.g. Cangly), not in genome
    PRIMARY KEY (subfamily, tip_id)
);

-- 70_structure (sugar transporters only), three analyses:
--   structure_trees   evaluation/summary.tsv: Foldseek and sequence trees
--   pocket_trees      pockets/evaluation/trees/summary.tsv: pocket-signature trees
--   pocket_distances  pockets/evaluation/summary.tsv: pocket-signature distances
-- nn_* = nearest neighbour shares a substrate; nn_chance = mean share with shuffled labels.
-- cross_* (nearest among transporters < 40% identical) and the p-values against the sequence tree and
-- random columns exist only for pocket_distances; mean_purity only for the trees.
CREATE TABLE structure_eval (
    analysis                   TEXT NOT NULL,
    method                     TEXT NOT NULL,
    transporters               INTEGER,
    nn_share                   REAL,
    nn_chance                  REAL,
    nn_p                       REAL,
    mean_purity                REAL,
    cross_share                REAL,
    cross_chance               REAL,
    cross_p                    REAL,
    nn_p_vs_sequence_ml        REAL,
    cross_p_vs_sequence_ml     REAL,
    nn_p_vs_random_columns     REAL,
    cross_p_vs_random_columns  REAL,
    PRIMARY KEY (analysis, method)
);

-- evaluation/per_substrate.tsv and pockets/evaluation/trees/per_substrate.tsv: purity of the smallest
-- clade holding all transporters of a substrate
CREATE TABLE structure_substrate (
    analysis           TEXT NOT NULL,
    method             TEXT NOT NULL,
    substrate          TEXT NOT NULL,
    transporters       INTEGER,
    clade_transporters INTEGER,
    purity             REAL,
    PRIMARY KEY (analysis, method, substrate)
);
