#!/usr/bin/env python3
# make_family_figure.py
# Description: Draws a gene family's tree as a circular figure (SVG), for slides and for review. From
#              the centre outward: the tree; one ring coloured by orthogroup (those with at least 1% of
#              the tips, in the colours of the iTOL files); per family HMM, a ring of the full-sequence
#              bit score and a ring of the HMM's coverage; a ring of the phylum of each tip's genome (in the
#              colours of the iTOL phylum file); ticks for the proteins of up to four portals,
#              one colour each (--mark, or MARK_PORTALS in family.conf); and the names of characterized and
#              genetically supported references (bold) and of outgroups (red). Names are moved apart along the
#              circle as little as possible, with leader lines to their tips. Nothing is inferred for
#              other tips.
#              The tree is rooted on the outgroups with root = TRUE in outgroups.tsv, or at its midpoint
#              if there are none or they do not form a clade; the caption says which.
#              For choosing subfamilies (step F10), it also writes a node figure and a node table. The
#              node figure has the same rings and names, but its tree shows only the clades of at least
#              --min-node-tips tips, numbered by size, evenly spaced to show how they nest (not branch
#              length), each in a circle coloured by support. Support is a flag, not a filter. The table
#              describes each numbered clade; subfamilies.tsv can name them by number (kind = node).
#              With --subfamily it draws that subfamily's tree instead (step F14), rooted on its outgroups,
#              with no node figure. Every tip is named by its ID (with the protein name of references;
#              outgroups red), the circle growing until the names fit at full size, a subphylum ring
#              (shades of the phylum's colour) follows the phylum ring, and a dot at each node shows its
#              UFBoot (FastTree: local) support, with no dot below 50 (0.5).
#              With --subfamilies it also writes a copy of the figure showing where the subfamilies
#              landed: each ingroup is a semitransparent slice behind the tree, starting at its common
#              ancestor and stopping at the rings (so their colours stay true), continued by an arc outside
#              them and named on its largest piece. A group that is not a clade in this tree shows as
#              several pieces, and overlaps as darker areas.
#              The drawing code is shared with make_species_figure.py (circular_figure.py).
# Author: Victor M. Gonzalez Ramos
# Date: 2026-11-12
# Version: 1.3
#
# Usage (from the project folder; standard library only):
#   python3 scripts/make_family_figure.py <family> [--subfamily NAME | --subfamilies [A,B,...]] [--tree fasttree|ml]
#                                         [--mark PORTAL,...] [--out FILE] [--min-node-tips N]
#   --subfamily      The subfamily to draw, a folder in <OUT_DIR>/subfamilies (default: the whole family).
#   --subfamilies    Also write <figure>_subfamilies.svg, with slices for the listed subfamilies (default: all
#                    in subfamilies.tsv, which need their tips.tsv from build_subfamilies.py).
#   --tree           The tree to draw (default: fasttree).
#   --mark           Up to four portals whose proteins get a tick, in that order's colours (default: MARK_PORTALS
#                    in family.conf, space-separated).
#   --out            Where to write the figure (default: <OUT_DIR>/figures/<family>[_<subfamily>]_<tree>.svg); the node
#                    figure goes next to it, as <name>_nodes.svg.
#   --min-node-tips  Smallest clade to number (default: 100, the smallest planned subfamily).
#
# Reads, inside <OUT_DIR> (family.conf): tree/tips.tsv, tree/fasttree.nwk or tree/ml.treefile (with
# --subfamily, the same files in subfamilies/<subfamily>), and
# search/<hmm>_cohort.domtbl and search/<hmm>_references.domtbl for each HMM; and from
# families/<family>/: references.tsv, outgroups.tsv (optional).
#
# Output: the figure, the node figure, and <OUT_DIR>/figures/<family>_<tree>_nodes.tsv: node, tips, support,
# main_orthogroups, main_share, named (names in the clade), marked (proteins of the marked portals), tip_a and tip_b
# (two tips whose most recent common ancestor is the clade), tree_md5 and root (what the numbers belong to).

import argparse
import hashlib
import math
import os
import re
import sys
from xml.sax.saxutils import escape

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from circular_figure import (MARK_COLOURS, RING_GAP, ROOT_COLOUR, SUPPORT_COLOURS, TICK_TRACK,  # noqa: E402
                             TIP_QUANTILE, CircularFigure, binned, colour_bar, fit_names, support_legend, swatch,
                             taxonomy_legend, write_svg)
from family_config import (NO_SUBPHYLUM, UNKNOWN_TAXON, fail, lineage_of, orthogroup_colours,  # noqa: E402
                           read_config, read_domtbl, read_tsv, taxon_colours, taxonomy, write_tsv)
from newick_tree import read_tree  # noqa: E402

TREES = {"fasttree": ("fasttree.nwk", "FastTree"), "ml": ("ml.treefile", "IQ-TREE")}
LABEL_EVIDENCE = ("characterized", "genetic")
BAND = 36.0                     # total width of the rings
LEADER = 26.0                   # room between the last ring and the names
SUBFAMILY_LEADER = 4.0          # the same when every tip is named, each name at its own tip
OTHER_ORTHOGROUP = "#d9d9d9"
NO_SCORE = "#ececec"
SCORE_RAMP = ("#ffffcc", "#fd8d3c", "#800026")
COVERAGE_RAMP = ("#f7fcf0", "#7bccc4", "#084081")
SCORE_QUANTILE = 0.99           # top of each score ring, so that outliers do not wash it out
# one per subfamily, in the order of subfamilies.tsv; checked for colour-blind separation between neighbours
# in this order (not between all pairs, which twelve hues cannot pass), and each slice carries its name
SLICE_COLOURS = ("#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4", "#008300", "#6250d6", "#e34948",
                 "#00a3cc", "#a0522d", "#8f8f00", "#c45cc4")
SLICE_EXTRA_COLOUR = "#8c8c8c"   # subfamilies beyond the colours
SLICE_OPACITY = 0.2
SLICE_ARC = 2.0
SLICE_FONT_SIZE = 8.0
NODE_RADIUS = 3.4
NODE_FONT_SIZE = 2.9
SUPPORT_CLASSES = {"fasttree": (("< 0.7", "0.7–0.9", "≥ 0.9"), 0.7, 0.9, lambda label: float(label)),
                   "ml": (("UFBoot < 70", "UFBoot 70–95", "UFBoot ≥ 95"), 70, 95,
                          lambda label: float(label.split("/")[-1]))}
# the support dots of a subfamily figure: no dot below the first cut, then the three colours
DOT_CLASSES = {"fasttree": (("0.5–0.7", "0.7–0.9", "≥ 0.9"), (0.5, 0.7, 0.9), "no dot below 0.5"),
               "ml": (("UFBoot 50–70", "70–95", "≥ 95"), (50, 70, 95), "no dot below 50")}


def species_prefix(species):
    words = re.sub(r"\(.*?\)", "", species).split()
    return (words[0][0] + words[1][0]).capitalize() if len(words) > 1 else words[0][:2]


parser = argparse.ArgumentParser(description="Circular figure of a gene family's tree")
parser.add_argument("family")
parser.add_argument("--subfamily")
parser.add_argument("--subfamilies", nargs="?", const="all")
parser.add_argument("--tree", choices=TREES, default="fasttree")
parser.add_argument("--mark")
parser.add_argument("--out")
parser.add_argument("--min-node-tips", type=int, default=100)
args = parser.parse_args()
if args.subfamily and args.subfamilies:
    fail("--subfamilies adds slices to the whole-family figure, so it cannot go with --subfamily")
config = read_config(args.family)
planned, chosen = [], []
if args.subfamilies:
    planned = list(dict.fromkeys(r["subfamily"] for r in read_tsv(os.path.join(config["FAMILY_DIR"], "subfamilies.tsv"))))
    chosen = planned if args.subfamilies == "all" else args.subfamilies.split(",")
    for name in chosen:
        if name not in planned:
            fail(f"subfamily '{name}' is not in subfamilies.tsv")
        if not os.path.isfile(os.path.join(config["OUT_DIR"], "subfamilies", name, "tips.tsv")):
            fail(f"no tip list for subfamily '{name}'; run scripts/build_subfamilies.py {args.family}")
out_dir = config["OUT_DIR"]
tree_file, tree_method = TREES[args.tree]
tree_dir = os.path.join(out_dir, "subfamilies", args.subfamily) if args.subfamily else os.path.join(out_dir, "tree")
out_stem = f"{args.family}_{args.subfamily}" if args.subfamily else args.family
out_path = args.out or os.path.join(out_dir, "figures", f"{out_stem}_{args.tree}.svg")
tree_path = os.path.join(tree_dir, tree_file)
title = f"{config['NAME']}, subfamily {args.subfamily}" if args.subfamily else config["NAME"]
if not os.path.isfile(tree_path):
    fail(f"'{tree_path}' not found")

tips_table = {t["tip_id"]: t for t in read_tsv(os.path.join(tree_dir, "tips.tsv"))}
references = {r["reference_id"]: r for r in read_tsv(os.path.join(config["FAMILY_DIR"], "references.tsv"))}
outgroups = read_tsv(os.path.join(config["FAMILY_DIR"], "outgroups.tsv"), required=False)
outgroup_by_id = {o["outgroup_id"]: o for o in outgroups}
tree = read_tree(tree_path)
if set(tree.tips) != set(tips_table):
    fail(f"the tips of {tree_path} differ from {tree_dir}/tips.tsv; rebuild the tree or the table")

# 1. Root
if args.subfamily:
    root_tips = [t for t, info in tips_table.items() if info["set"] != "ingroup"]
else:
    root_tips = [o["outgroup_id"] for o in outgroups if o["root"] == "TRUE"]
if root_tips and all(t in tree.tips for t in root_tips) and tree.root_on_clade(root_tips):
    names = [re.sub(r"^[^-]*-", "", t) for t in root_tips]
    root_text = "rooted on its outgroups" if args.subfamily else f"rooted on {' + '.join(names)}"
    root_key = ",".join(root_tips)
else:
    if root_tips:
        print(f"  note: the {len(root_tips)} root outgroups do not form a clade; using the midpoint root")
    tree = read_tree(tree_path)
    tree.midpoint_root()
    root_text = "midpoint root"
    root_key = "midpoint"

# 2. Scores and coverage per tip, for each HMM
tip_refs = {t: [r for r in info["references"].split(",") if r] for t, info in tips_table.items()}
tracks = []
for hmm in config["HMMS"]:
    hits = {}
    for target in ("cohort", "references"):
        path = os.path.join(out_dir, "search", f"{hmm.lower()}_{target}.domtbl")
        if not os.path.isfile(path):
            fail(f"'{path}' not found; run scripts/search_family.sbatch {args.family}")
        hits[target] = read_domtbl(path)
    per_tip = {}
    for tip in tips_table:
        hit = hits["cohort"].get(tip)
        if not hit:  # orphans carry a reference's own sequence
            found = [hits["references"][r] for r in tip_refs[tip] if r in hits["references"]]
            hit = max(found, key=lambda h: h["score"]) if found else None
        if hit:
            per_tip[tip] = hit
    if not per_tip:
        fail(f"no tip of the tree has a hit to {hmm}")
    scores = sorted(h["score"] for h in per_tip.values())
    top_score = scores[min(int(SCORE_QUANTILE * len(scores)), len(scores) - 1)]
    tracks.append(dict(hmm=hmm, hits=per_tip, top_score=top_score))

# 3. Geometry: tips evenly around the circle, the rings just outside nearly all of them
tip_order = [n.name for n in tree.preorder() if n.name]
n_tips = len(tip_order)
tip_index = {t: i for i, t in enumerate(tip_order)}
depth = tree.depths()
tip_depths = sorted(depth[id(tree.tips[t])] for t in tip_order)
reach = tip_depths[min(int(TIP_QUANTILE * n_tips), n_tips - 1)] * 1.02

# 4. Names, and how far in the rings must stop to leave them room
mark_portals = args.mark.split(",") if args.mark else config.get("MARK_PORTALS", "").split()
if len(mark_portals) > len(MARK_COLOURS):
    fail(f"at most {len(MARK_COLOURS)} portals can be marked, as their tick colours must stay distinct")
cohort = taxonomy()
for portal in mark_portals:
    if portal not in cohort:
        fail(f"'{portal}' is not a cohort portal in genomes.tsv")
marked = dict(zip(mark_portals, MARK_COLOURS))
labels = []  # (tip, text, outgroup, reference)
for tip, info in tips_table.items():
    in_outgroup = info.get("role") == "outgroup"
    if info["kind"] == "outgroup" and args.subfamily:
        labels.append((tip, tip, True, False))
        continue
    if info["kind"] == "outgroup":
        organism = outgroup_by_id[tip]["organism"] if tip in outgroup_by_id else tip.split("-")[0]
        labels.append((tip, f"{species_prefix(organism)} {tip.split('-', 1)[1]}", True, False))
        continue
    refs = [references[r] for r in tip_refs[tip] if r in references and references[r]["evidence"] in LABEL_EVIDENCE]
    if refs:
        names = []
        for ref in refs:
            name = re.sub(r"\s*\(.*?\)", "", ref["protein_name"]).strip()
            if name.lower() not in [x.lower() for x in names]:
                names.append(name)
        prefix = tip if args.subfamily else species_prefix(refs[0]["species"])
        labels.append((tip, f"{prefix} {'/'.join(names)}", in_outgroup, True))
    elif args.subfamily:
        labels.append((tip, tip, in_outgroup, False))
labels.sort(key=lambda x: tip_index[x[0]])
# a subfamily names every tip, so its circle grows until the names fit at the full font size
font, label_radius, width = fit_names([(text, bold) for _, text, _, bold in labels], grow=bool(args.subfamily))
fig = CircularFigure(tip_order, width)

n_rings = 1 + 2 * len(tracks) + (2 if args.subfamily else 1)
band = BAND * n_rings / (1 + 2 * len(tracks))  # the taxonomy rings widen the band
ring_width = (band - RING_GAP * (n_rings - 1)) / n_rings
tick_width = TICK_TRACK if marked else 0.0
leader = SUBFAMILY_LEADER if args.subfamily else LEADER
ring_start = label_radius - leader - tick_width - band
scale = ring_start / reach
long_branches = sum(d > reach for d in tip_depths)

svg = []

# 5. The tree, as one path; branches beyond the rings are cut at them
limit = ring_start - 0.5
branch_width = min(0.5, max(0.12, 300 / n_tips))  # thin lines for a whole family, heavier for a subfamily
tree_parts, angle_of = fig.tree(tree, lambda node: min(depth[id(node)] * scale, limit), branch_width)
root_dot = tree_parts[1]
support_labels, support_low, support_high, read_support = SUPPORT_CLASSES[args.tree]
if args.subfamily:
    # dots sized from the space each tip gets at the rings, so that large trees are not covered by them
    dot_labels, dot_cuts, dot_note = DOT_CLASSES[args.tree]
    dot_radius = min(1.6, max(0.6, 0.35 * 2 * math.pi * ring_start / n_tips))
    tree_parts = tree_parts + fig.support_dots(tree, lambda node: min(depth[id(node)] * scale, limit), angle_of,
                                               read_support, dot_cuts, dot_radius)

# The node figure's tree: only the numbered clades, by size; a clade's radius comes from how many numbered
# clades nest inside it, so that small clades sit outward, where there is room
first_tip, last_tip = {}, {}
for node in reversed(tree.preorder()):
    if node.name:
        first_tip[id(node)] = last_tip[id(node)] = tip_index[node.name]
    else:
        first_tip[id(node)] = min(first_tip[id(c)] for c in node.children)
        last_tip[id(node)] = max(last_tip[id(c)] for c in node.children)
numbered = [n for n in tree.preorder() if n.children and n is not tree.root
            and last_tip[id(n)] - first_tip[id(n)] + 1 >= args.min_node_tips]
numbered.sort(key=lambda n: (first_tip[id(n)] - last_tip[id(n)], first_tip[id(n)]))
number_of = {id(n): i for i, n in enumerate(numbered, 1)}
levels = {}
for node in reversed(tree.preorder()):
    below = max((levels[id(c)] for c in node.children), default=0)
    levels[id(node)] = below + 1 if id(node) in number_of else below
top_level = max((levels[id(n)] for n in numbered), default=1)
step = (ring_start - 30) / top_level


def node_radius(node):
    return ring_start - 12 - (levels[id(node)] - 1) * step


def node_angle(node):
    return fig.angle((first_tip[id(node)] + last_tip[id(node)]) / 2)


def numbered_ancestor(node):
    node = node.parent
    while node is not tree.root and id(node) not in number_of:
        node = node.parent
    return node




def support_colour(node):
    try:
        value = read_support(node.label)
    except ValueError:
        return "#ffffff"
    return SUPPORT_COLOURS[0 if value < support_low else 1 if value < support_high else 2]


children_of = {}
for node in numbered:
    children_of.setdefault(id(numbered_ancestor(node)), []).append(node)
wedges, lines, circles = [], [], []
for node in numbered:
    r, angle = node_radius(node), node_angle(node)
    above = numbered_ancestor(node)
    lines.append(f"M{fig.xy(0 if above is tree.root else node_radius(above), angle)}L{fig.xy(r, angle)}")
    kids = children_of.get(id(node))
    if kids:
        ends = sorted([angle] + [node_angle(k) for k in kids])
        if ends[-1] > ends[0]:
            large = 1 if ends[-1] - ends[0] > math.pi else 0
            lines.append(f"M{fig.xy(r, ends[0])}A{r:.2f} {r:.2f} 0 {large} 1 {fig.xy(r, ends[-1])}")
    else:  # a clade with no numbered clade inside: a wedge out to the rings shows which tips it holds
        wedges.append(fig.sector(r, ring_start - 0.5, first_tip[id(node)], last_tip[id(node)]))
    x, y = fig.polar(r, angle)
    circles.append(f'<circle cx="{x:.2f}" cy="{y:.2f}" r="{NODE_RADIUS}" fill="{support_colour(node)}" '
                   f'stroke="#404040" stroke-width="0.2"/>')
    circles.append(f'<text x="{x:.2f}" y="{y:.2f}" font-size="{NODE_FONT_SIZE}" text-anchor="middle" '
                   f'dominant-baseline="central">{number_of[id(node)]}</text>')
node_parts = [f'<path fill="#ebebeb" d="{"".join(wedges)}"/>',
              f'<path fill="none" stroke="#404040" stroke-width="0.3" d="{"".join(lines)}"/>'] + circles + [root_dot]

# 6. The rings
og_colours = orthogroup_colours(list(tips_table.values()))


def orthogroup_colour(tip):
    og = tips_table[tip]["orthogroup"]
    return og_colours.get(og, OTHER_ORTHOGROUP) if og else ""


radius = ring_start
svg.extend(fig.ring(radius, ring_width, orthogroup_colour))
for track in tracks:
    hits, top_score = track["hits"], track["top_score"]
    radius += ring_width + RING_GAP
    svg.extend(fig.ring(radius, ring_width,
                        lambda t: binned(hits[t]["score"] / top_score, SCORE_RAMP) if t in hits else NO_SCORE))
    radius += ring_width + RING_GAP
    svg.extend(fig.ring(radius, ring_width, lambda t: binned(hits[t]["coverage"], COVERAGE_RAMP) if t in hits else NO_SCORE))
lineage = lineage_of(config["FAMILY_DIR"])
phylum_colours, subphylum_colours = taxon_colours(config["FAMILY_DIR"])
phylum_of = {t: lineage(info, "phylum") for t, info in tips_table.items()}
subphylum_of = {t: lineage(info, "subphylum") for t, info in tips_table.items()}
radius += ring_width + RING_GAP
svg.extend(fig.ring(radius, ring_width, lambda t: phylum_colours.get(phylum_of[t], UNKNOWN_TAXON)))
if args.subfamily:
    radius += ring_width + RING_GAP
    svg.extend(fig.ring(radius, ring_width, lambda t: subphylum_colours.get(
        subphylum_of[t], NO_SUBPHYLUM if phylum_of[t] in phylum_colours else UNKNOWN_TAXON)))
ring_end = radius + ring_width

marked_tips = [t for t in tip_order if tips_table[t]["portal"] in marked]
for portal, colour in marked.items():
    svg.extend(fig.ticks([t for t in marked_tips if tips_table[t]["portal"] == portal], colour,
                         ring_end + 1, ring_end + tick_width - 1))

# 7. Names, outgroups in red
leader_start = ring_end + tick_width + 1
svg.extend(fig.names([(tip, text, ROOT_COLOUR if is_outgroup else "#000000", bold) for tip, text, is_outgroup, bold in labels],
                     font, label_radius, leader_start, leader))

# 8. Legend and caption
y = width + 12
legend = []
counts = {}
for info in tips_table.values():
    counts[info["orthogroup"]] = counts.get(info["orthogroup"], 0) + 1


legend.append(f'<text x="30" y="{y:.1f}" font-size="9" font-weight="bold">Orthogroups (tips)</text>')
entries = [(colour, f"{og} ({counts[og]})") for og, colour in og_colours.items()]
others = sum(n for og, n in counts.items() if og and og not in og_colours)
if others:
    entries.append((OTHER_ORTHOGROUP, f"other orthogroups ({others})"))
per_column = 8
for i, (colour, text) in enumerate(entries):
    swatch(legend, 30 + 125 * (i // per_column), y + 13 + 12 * (i % per_column), colour, text)
legend_bottom = y + 13 + 12 * min(per_column, len(entries))

x_right = 30 + 125 * ((max(len(entries), 1) - 1) // per_column + 1) + 15
row = y
legend.append(f'<text x="{x_right}" y="{row:.1f}" font-size="9" font-weight="bold">HMM rings, from the centre outward</text>')
row += 14
threshold = config["MIN_HMM_COVERAGE"]
for track in tracks:
    colour_bar(legend, x_right, row, SCORE_RAMP, f"{track['hmm']} full-sequence bit score", "0", f"≥ {track['top_score']:.0f}")
    colour_bar(legend, x_right + 170, row, COVERAGE_RAMP, f"{track['hmm']} coverage of the HMM", "0%", "100%",
               mark=(threshold, f"{threshold:.0%}"))
    row += 30
swatch(legend, x_right, row + 4, NO_SCORE, "no hit to this HMM (outgroups are not searched)")
row += 14
for portal, colour in marked.items():
    species = " ".join(cohort[portal]["species"].split()[:2])
    count = sum(tips_table[t]["portal"] == portal for t in marked_tips)
    legend.append(f'<path d="M{x_right + 4} {row - 7:.1f}L{x_right + 4} {row + 2:.1f}" stroke="{colour}" stroke-width="1.5"/>')
    legend.append(f'<text x="{x_right + 12}" y="{row:.1f}" font-size="8">{escape(species)} ({portal}) proteins ({count})</text>')
    row += 12
if marked:
    row += 2
row = taxonomy_legend(legend, x_right, row, "tips", phylum_of, subphylum_of if args.subfamily else None,
                      phylum_colours, subphylum_colours, NO_SUBPHYLUM, UNKNOWN_TAXON)
if args.subfamily:
    row += 10
    support_legend(legend, x_right, row, dot_labels, dot_note)
    row += 8
legend_bottom = max(legend_bottom, row)


def write_figure(path, parts, extra_legend, caption, bottom):
    write_svg(path, width, parts + svg + legend + extra_legend, caption, bottom)


write_figure(out_path, tree_parts, [],
             [f"{tree_method} tree of {title}, {n_tips:,} tips, {root_text} (red dot)."
              + (" Names: every tip's ID; references in bold, with their protein name; outgroups in red." if args.subfamily else
                 " Names: characterized or genetically supported references (bold) and outgroups (red)."),
              "Rings from the centre outward: orthogroup, HMM score and coverage, phylum"
              + (f", subphylum. Dots at the nodes show {'UFBoot' if args.tree == 'ml' else 'local'} support; "
                 f"{dot_note}." if args.subfamily else "."),
              f"Each protein's score and coverage add up the pieces of a split domain. "
              + (f"{long_branches} long terminal branches are cut at the rings." if long_branches else "")],
             legend_bottom)

# 9. The node figure and the node table
if not args.subfamily:
    node_legend = []
    support_legend(node_legend, x_right, row, support_labels)
    stem, extension = os.path.splitext(out_path)
    nodes_figure = f"{stem}_nodes{extension}"
    write_figure(nodes_figure, node_parts, node_legend,
                 [f"{tree_method} tree of {config['NAME']}, {root_text}: the {len(numbered)} clades of at least "
                  f"{args.min_node_tips} tips, numbered by size. Positions show how clades nest, not branch length.",
                  "Grey wedges show the tips of clades with no numbered clade inside. "
                  "Support is a flag, not a filter: low support means looking harder at that clade's own tree."],
                 max(legend_bottom, row + 10))

    with open(tree_path, "rb") as f:
        tree_md5 = hashlib.md5(f.read()).hexdigest()
    name_of = {label[0]: label[1] for label in labels}
    table = []
    for node in numbered:
        inside = tree.tips_under(node)
        groups = {}
        for tip in inside:
            og = tips_table[tip]["orthogroup"] or "(none)"
            groups[og] = groups.get(og, 0) + 1
        main = sorted(groups, key=lambda og: (-groups[og], og))[:3]
        table.append([number_of[id(node)], len(inside), node.label, ", ".join(f"{og} {groups[og]}" for og in main),
                      round(groups[main[0]] / len(inside), 3), ", ".join(name_of[t] for t in inside if t in name_of),
                      sum(tips_table[t]["portal"] in marked for t in inside), inside[0], inside[-1], tree_md5, root_key])
    nodes_table = os.path.join(out_dir, "figures", f"{args.family}_{args.tree}_nodes.tsv")
    write_tsv(nodes_table, ["node", "tips", "support", "main_orthogroups", "main_share", "named", "marked", "tip_a", "tip_b",
                            "tree_md5", "root"], table)
    print(f"{nodes_figure} and {nodes_table}: {len(numbered)} clades of at least {args.min_node_tips} tips")
# 10. The figure with the subfamilies as slices
if args.subfamilies:
    slice_parts, slice_labels = [], []
    covered = {}
    for name in chosen:
        # the colour follows the subfamily's row, so it stays the same whichever subfamilies are drawn
        slot = planned.index(name)
        colour = SLICE_COLOURS[slot] if slot < len(SLICE_COLOURS) else SLICE_EXTRA_COLOUR
        ingroup = [t["tip_id"] for t in read_tsv(os.path.join(out_dir, "subfamilies", name, "tips.tsv")) if t["set"] == "ingroup"]
        positions = sorted(tip_index[t] for t in ingroup if t in tip_index)
        if len(positions) < len(ingroup):
            print(f"  WARNING: {name}: {len(ingroup) - len(positions)} ingroup tips are not in this tree")
        if not positions:
            continue
        for position in positions:
            covered[position] = covered.get(position, 0) + 1
        pieces = [[positions[0], positions[0]]]
        for position in positions[1:]:
            if position == pieces[-1][1] + 1:
                pieces[-1][1] = position
            else:
                pieces.append([position, position])
        wedges, arcs = [], []
        for first, last in pieces:
            start = min(depth[id(tree.mrca(tip_order[first:last + 1]))] * scale, limit - 2)
            wedges.append(fig.sector(start, limit, first, last))
            arcs.append(fig.sector(leader_start - 0.5, leader_start - 0.5 + SLICE_ARC, first, last))
        slice_parts.append(f'<path fill="{colour}" fill-opacity="{SLICE_OPACITY}" d="{"".join(wedges)}"/>')
        slice_parts.append(f'<path fill="{colour}" d="{"".join(arcs)}"/>')
        first, last = max(pieces, key=lambda piece: piece[1] - piece[0])
        angle = fig.angle((first + last) / 2)
        x, y = fig.polar(limit - 3, angle)
        degrees = math.degrees(angle)
        flip = 90 < degrees < 270
        rotation = degrees + 180 if flip else degrees
        box = len(name) * 0.56 * SLICE_FONT_SIZE
        transform = f'transform="rotate({rotation:.2f} {x:.2f} {y:.2f})"'
        slice_labels.append(f'<rect x="{x if flip else x - box:.2f}" y="{y - SLICE_FONT_SIZE * 0.65:.2f}" width="{box:.2f}" '
                            f'height="{SLICE_FONT_SIZE * 1.3:.2f}" fill="#ffffff" fill-opacity="0.8" {transform}/>')
        slice_labels.append(f'<text x="{x:.2f}" y="{y:.2f}" font-size="{SLICE_FONT_SIZE}" text-anchor="{"start" if flip else "end"}" '
                            f'dominant-baseline="central" {transform}>{escape(name)}</text>')
        sizes = sorted((last - first + 1 for first, last in pieces), reverse=True)
        print(f"  {name}: {len(positions)} tips in {len(pieces)} piece(s)" + (f": {', '.join(map(str, sizes))}" if len(sizes) > 1 else ""))
    shared = sum(count > 1 for count in covered.values())
    outside = n_tips - len(covered)
    print(f"  {shared} tips are in more than one subfamily; {outside} tips are in none of those drawn")
    stem, extension = os.path.splitext(out_path)
    slices_figure = f"{stem}_subfamilies{extension}"
    write_figure(slices_figure, slice_parts + tree_parts + slice_labels, [],
                 [f"{tree_method} tree of {title}, {n_tips:,} tips, {root_text} (red dot). Shaded slices: subfamily "
                  f"ingroups, from their common ancestor; {outside:,} tips are in none of them.",
                  "Names: characterized or genetically supported references (bold) and outgroups (red). "
                  "A subfamily in several pieces is not a clade in this tree; darker areas are in two subfamilies."],
                 legend_bottom)
    print(f"{slices_figure}: {len(chosen)} subfamilies")
print(f"{out_path}: {n_tips} tips, {len(labels)} names at {font:.1f} pt, {root_text}, "
      f"{len(marked_tips)} marked proteins, {long_branches} long branches cut")
