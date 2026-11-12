#!/usr/bin/env python3
# make_species_figure.py
# Description: Draws the species tree (step 16) as a circular figure (SVG), in the style of the family figures
#              (circular_figure.py). From the centre outward: the tree, rooted on --outgroup, with a circle at
#              each node coloured by support; a phylum ring and a subphylum ring (the colours of the family
#              figures); with --family, a ring of that family's members per genome; with --qc, rings of BUSCO
#              completeness of the collapsed proteome (complete single-copy plus duplicated), assembly size, N50
#              and number of sequences; ticks for up to four portals (--mark, or the family's MARK_PORTALS);
#              and every genome's species name and portal. N50, size and number of sequences are coloured on a
#              log scale, as they span orders of magnitude. The concatenated tree is drawn with its branch
#              lengths; the ASTRAL tree without, as its lengths are in coalescent units and it has none for
#              the tips.
# Author: Victor M. Gonzalez Ramos
# Date: 2026-11-12
# Version: 1.0
#
# Usage (from the project folder; standard library only):
#   python3 scripts/make_species_figure.py [--tree concatenated|astral] [--qc] [--family FAMILY] [--mark PORTAL,...]
#                                          [--outgroup PORTAL] [--out FILE]
#   --tree      The species tree to draw (default: concatenated).
#   --qc        Add the rings of genome quality.
#   --family    Add a ring of this family's members per genome (members_per_genome.tsv of step F2).
#   --mark      Up to four portals whose names get a tick, in that order's colours (default: the family's
#               MARK_PORTALS with --family, else none).
#   --outgroup  Portal to root on (default: Catan2, as in steps 16 and 17).
#   --out       Where to write the figure (default: 06_species_tree/figures/species_tree_<tree>[_qc][_<family>].svg).
#
# Reads: the tree (06_species_tree/concatenated/iqtree/supermatrix.treefile or astral/species_tree_astral.nwk),
# 00_inputs/genomes.tsv; with --qc, 04_BUSCO/busco_full_table_collapsed_proteomes.tsv and
# 02_assembly_stats/assembly_stats.tsv; with --family, <OUT_DIR>/members_per_genome.tsv.

import argparse
import math
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from circular_figure import (MARK_COLOURS, RING_GAP, SUPPORT_COLOURS, TICK_TRACK, CircularFigure,  # noqa: E402
                             binned, colour_bar, fit_names, support_legend, swatch, taxonomy_legend, write_svg)
from family_config import (NO_SUBPHYLUM, UNKNOWN_TAXON, fail, read_config, read_tsv, taxon_colours,  # noqa: E402
                           taxonomy)
from newick_tree import read_tree  # noqa: E402

TREES = {"concatenated": ("06_species_tree/concatenated/iqtree/supermatrix.treefile", "Concatenated IQ-TREE"),
         "astral": ("06_species_tree/astral/species_tree_astral.nwk", "ASTRAL-IV")}
SUPPORT_CLASSES = {"concatenated": (("UFBoot < 70", "UFBoot 70–95", "UFBoot ≥ 95"), 70, 95,
                                    lambda label: float(label.split("/")[-1])),
                   "astral": (("local PP < 0.7", "0.7–0.95", "≥ 0.95"), 0.7, 0.95, float)}
BUSCO_TABLE = "04_BUSCO/busco_full_table_collapsed_proteomes.tsv"
ASSEMBLY_STATS = "02_assembly_stats/assembly_stats.tsv"
RING_WIDTH = 11.2               # as in the family figures
LEADER = 4.0                    # every genome is named, each name at its own tip
NODE_RADIUS = 1.6
NO_DATA = "#ececec"
QC_RINGS = [  # (title, short name, column, ramp, log scale)
    ("BUSCO complete (%)", "BUSCO completeness", "busco", ("#f7fcf5", "#74c476", "#00441b"), False),
    ("Assembly size (Mb)", "assembly size", "sum_len", ("#fcfbfd", "#9e9ac8", "#3f007d"), True),
    ("Assembly N50 (kb)", "N50", "N50", ("#f7fbff", "#6baed6", "#08306b"), True),
    ("Number of sequences", "number of sequences", "num_seqs", ("#fff5eb", "#fd8d3c", "#7f2704"), True),
]
MEMBERS_RAMP = ("#ffffcc", "#fd8d3c", "#800026")


def fmt(value, column):
    """A ring's value as shown on its colour bar."""
    if column == "sum_len":
        return f"{value / 1e6:,.0f}"
    if column == "N50":
        return f"{value / 1e3:,.0f}"
    return f"{value:,.0f}" if column != "busco" else f"{value:.1f}"


parser = argparse.ArgumentParser(description="Circular figure of the species tree")
parser.add_argument("--tree", choices=TREES, default="concatenated")
parser.add_argument("--qc", action="store_true")
parser.add_argument("--family")
parser.add_argument("--mark")
parser.add_argument("--outgroup", default="Catan2")
parser.add_argument("--out")
args = parser.parse_args()
tree_path, tree_method = TREES[args.tree]
suffix = ("_qc" if args.qc else "") + (f"_{args.family}" if args.family else "")
out_path = args.out or os.path.join("06_species_tree", "figures", f"species_tree_{args.tree}{suffix}.svg")
if not os.path.isfile(tree_path):
    fail(f"'{tree_path}' not found")
cohort = taxonomy()
config = read_config(args.family) if args.family else {}

# 1. The tree, rooted on the outgroup
tree = read_tree(tree_path)
if set(tree.tips) != set(cohort):
    fail(f"the tips of {tree_path} differ from the cohort genomes in genomes.tsv")
if args.outgroup not in tree.tips:
    fail(f"outgroup '{args.outgroup}' is not in the tree")
tree.root_on_clade([args.outgroup])
tip_order = [n.name for n in tree.preorder() if n.name]
n_tips = len(tip_order)

# 2. The rings' values per genome
lineage = {p: (row["phylum"] or "unknown", row["subphylum"]) for p, row in cohort.items()}
phylum_colours, subphylum_colours = taxon_colours()
phylum_of = {p: lineage[p][0] for p in tip_order}
subphylum_of = {p: lineage[p][1] for p in tip_order}
rings = []  # (title, short name, value per portal, ramp, log scale, low, high, column)
if args.family:
    members = {r["portal"]: float(r["members"]) for r in read_tsv(os.path.join(config["OUT_DIR"], "members_per_genome.tsv"))}
    rings.append((f"{config['NAME'].capitalize()} members", f"{config['NAME']} members", members, MEMBERS_RAMP, False,
                  0.0, max(members.values()), "members"))
if args.qc:
    found, complete = {}, {}
    for row in read_tsv(BUSCO_TABLE):
        found.setdefault(row["portal"], set()).add(row["Busco id"])
        if row["Status"] in ("Complete", "Duplicated"):
            complete.setdefault(row["portal"], set()).add(row["Busco id"])
    values = {"busco": {p: 100 * len(complete.get(p, ())) / len(ids) for p, ids in found.items()}}
    for row in read_tsv(ASSEMBLY_STATS):
        for column in ("sum_len", "N50", "num_seqs"):
            values.setdefault(column, {})[row["portal"]] = float(row[column])
    for title, short, column, ramp, log in QC_RINGS:
        per_portal = {p: v for p, v in values[column].items() if p in cohort and (v > 0 or not log)}
        missing = [p for p in tip_order if p not in per_portal]
        if missing:
            print(f"  note: no {title.lower()} for {len(missing)} genomes: {', '.join(missing[:5])}")
        rings.append((title, short, per_portal, ramp, log, min(per_portal.values()), max(per_portal.values()), column))

# 3. Names, and the geometry they leave for the tree and the rings
mark_portals = args.mark.split(",") if args.mark else config.get("MARK_PORTALS", "").split()
if len(mark_portals) > len(MARK_COLOURS):
    fail(f"at most {len(MARK_COLOURS)} portals can be marked, as their tick colours must stay distinct")
for portal in mark_portals:
    if portal not in cohort:
        fail(f"'{portal}' is not a cohort portal in genomes.tsv")
marked = dict(zip(mark_portals, MARK_COLOURS))
names = [(p, f"{cohort[p]['species']} ({p})", "#000000", p in marked) for p in tip_order]
font, label_radius, width = fit_names([(text, bold) for _, text, _, bold in names], grow=True)
fig = CircularFigure(tip_order, width)
n_rings = 2 + len(rings)
band = n_rings * RING_WIDTH + (n_rings - 1) * RING_GAP
tick_width = TICK_TRACK if marked else 0.0
ring_start = label_radius - LEADER - tick_width - band
limit = ring_start - 0.5

# 4. The tree: branch lengths for the concatenated tree, levels for ASTRAL (tips on the circle)
if args.tree == "concatenated":
    depth = tree.depths()
    scale = limit / max(depth[id(tree.tips[t])] for t in tip_order)
    radius_of = {id(n): depth[id(n)] * scale for n in tree.preorder()}
else:
    height = {}
    for node in reversed(tree.preorder()):
        height[id(node)] = 1 + max((height[id(c)] for c in node.children), default=-1)
    radius_of = {id(n): limit * (1 - height[id(n)] / height[id(tree.root)]) for n in tree.preorder()}
tree_parts, angle_of = fig.tree(tree, lambda node: radius_of[id(node)], 0.5)
support_labels, support_low, support_high, read_support = SUPPORT_CLASSES[args.tree]
circles = []
for node in tree.preorder():
    if not node.children or node is tree.root:
        continue
    try:
        value = read_support(node.label)
    except ValueError:
        continue
    colour = SUPPORT_COLOURS[0 if value < support_low else 1 if value < support_high else 2]
    x, y = fig.polar(radius_of[id(node)], angle_of[id(node)])
    circles.append(f'<circle cx="{x:.2f}" cy="{y:.2f}" r="{NODE_RADIUS}" fill="{colour}" stroke="#404040" '
                   f'stroke-width="0.15"/>')

# 5. The rings, ticks and names
svg = []
radius = ring_start
svg.extend(fig.ring(radius, RING_WIDTH, lambda p: phylum_colours.get(phylum_of[p], UNKNOWN_TAXON)))
radius += RING_WIDTH + RING_GAP
svg.extend(fig.ring(radius, RING_WIDTH, lambda p: subphylum_colours.get(
    subphylum_of[p], NO_SUBPHYLUM if phylum_of[p] in phylum_colours else UNKNOWN_TAXON)))
for title, short, per_portal, ramp, log, low, high, column in rings:
    def position(value, low=low, high=high, log=log):
        if high == low:
            return 1.0
        return (math.log(value) - math.log(low)) / (math.log(high) - math.log(low)) if log else (value - low) / (high - low)
    radius += RING_WIDTH + RING_GAP
    svg.extend(fig.ring(radius, RING_WIDTH, lambda p, v=per_portal, ramp=ramp, position=position:
                        binned(position(v[p]), ramp) if p in v else NO_DATA))
ring_end = radius + RING_WIDTH
for portal, colour in marked.items():
    svg.extend(fig.ticks([portal], colour, ring_end + 1, ring_end + tick_width - 1))
svg.extend(fig.names(names, font, label_radius, ring_end + tick_width + 1, LEADER))

# 6. Legend and caption, one section below the other
legend = []
row = taxonomy_legend(legend, 30, width + 6, "genomes", phylum_of, subphylum_of, phylum_colours, subphylum_colours,
                      NO_SUBPHYLUM, UNKNOWN_TAXON) + 14
if rings:
    legend.append(f'<text x="30" y="{row:.1f}" font-size="9" font-weight="bold">'
                  'Rings after the taxonomy, from the centre outward</text>')
    row += 14
    for i, (title, short, per_portal, ramp, log, low, high, column) in enumerate(rings):
        colour_bar(legend, 30 + 170 * (i % 3), row, ramp, title + (", log scale" if log else ""),
                   fmt(low, column), fmt(high, column))
        if i % 3 == 2 or i == len(rings) - 1:
            row += 30
    swatch(legend, 30, row + 4, NO_DATA, "no value")
    row += 18
for portal, colour in marked.items():
    legend.append(f'<path d="M34 {row - 7:.1f}L34 {row + 2:.1f}" stroke="{colour}" stroke-width="1.5"/>')
    species = " ".join(cohort[portal]["species"].split()[:2])
    legend.append(f'<text x="42" y="{row:.1f}" font-size="8">{species} ({portal}), name in bold</text>')
    row += 12
row += 8
support_legend(legend, 30, row, support_labels)
bottom = row + 10
ring_names = ["phylum", "subphylum"] + [short for _, short, *_ in rings]
lengths = "branch lengths in substitutions per site" if args.tree == "concatenated" else "no branch lengths (cladogram)"
write_svg(out_path, width, tree_parts + circles + svg + legend,
          [f"{tree_method} species tree of the {n_tips} cohort genomes, rooted on {args.outgroup} (red dot); {lengths}.",
           "Rings from the centre outward: " + ", ".join(ring_names) + ". Circles at the nodes show support."],
          bottom)
print(f"{out_path}: {n_tips} genomes, names at {font:.1f} pt, {len(rings)} rings besides taxonomy, "
      f"{len(circles)} nodes with support")
