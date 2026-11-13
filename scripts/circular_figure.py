#!/usr/bin/env python3
# circular_figure.py
# Description: Shared drawing code of the circular tree figures (not run on its own; imported by
#              make_family_figure.py and make_species_figure.py). Tips sit evenly around a circle; the tree
#              is drawn inside, then rings of one colour per tip, then ticks, then names, which are moved
#              apart along the circle as little as possible, with leader lines to their tips. Output is SVG
#              with editable text, written with the standard library only.
# Author: Victor M. Gonzalez Ramos
# Date: 2026-11-12
# Version: 1.0

import math
import os
from xml.sax.saxutils import escape

WIDTH = 900.0
OUTER_RADIUS = 435.0            # the circle, names included
RING_GAP = 1.2
TICK_TRACK = 6.0
FONT_SIZE = 3.4
MIN_FONT_SIZE = 2.4             # below this, the names are too many to read on a slide: a warning is printed
LINE_HEIGHT = 1.3               # space per name along the circle, in font sizes
CHAR_WIDTH = 0.5                # width of a character, in font sizes
BOLD_WIDTH = 1.12               # bold names are this much wider
TIP_QUANTILE = 0.999            # the rings sit just outside this share of the tips
HEAT_BINS = 32
ROOT_COLOUR = "#b2182b"
MARK_COLOURS = ("#2a78d6", "#eb6834", "#6250d6", "#008300")  # one per marked portal, in the order given
SUPPORT_COLOURS = ("#f46d43", "#fee08b", "#66bd63")  # low, middle, high


def hex_rgb(colour):
    return tuple(int(colour[i:i + 2], 16) for i in (1, 3, 5))


def ramp_colour(ramp, x):
    """Colour at x (0-1) along a ramp of three colours."""
    x = min(max(x, 0.0), 1.0)
    low, high, t = (ramp[0], ramp[1], x * 2) if x < 0.5 else (ramp[1], ramp[2], x * 2 - 1)
    a, b = hex_rgb(low), hex_rgb(high)
    return "#" + "".join(f"{round(p + (q - p) * t):02x}" for p, q in zip(a, b))


def binned(x, ramp):
    """Colour at x (0-1) along a ramp, in HEAT_BINS steps, so that a ring has few distinct colours."""
    return ramp_colour(ramp, round(x * (HEAT_BINS - 1)) / (HEAT_BINS - 1))


def spread(positions, gap, low, high):
    """Positions as close as possible to the given sorted ones, at least gap apart, inside low-high:
    least squares under an order constraint (pool-adjacent-violators), then clamped."""
    blocks = []  # [sum of shifted positions, count]
    for i, p in enumerate(positions):
        blocks.append([p - i * gap, 1])
        while len(blocks) > 1 and blocks[-2][0] / blocks[-2][1] > blocks[-1][0] / blocks[-1][1]:
            total, count = blocks.pop()
            blocks[-1][0] += total
            blocks[-1][1] += count
    shifted = [total / count for total, count in blocks for _ in range(count)]
    n = len(positions)
    return [min(max(s + i * gap, low + i * gap), high - (n - 1 - i) * gap) for i, s in enumerate(shifted)]


def fit_names(names, grow):
    """Font size, radius of the names and width of the figure for names given as (text, bold). With grow,
    the circle grows until the names fit at the full font size; otherwise the font shrinks to fit."""
    font, width = FONT_SIZE, WIDTH
    longest = max((len(text) * (BOLD_WIDTH if bold else 1) for text, bold in names), default=0)
    label_radius = OUTER_RADIUS - longest * CHAR_WIDTH * font
    if grow:
        needed = len(names) * LINE_HEIGHT * font / (2 * math.pi * 0.97)
        if needed > label_radius:
            label_radius = needed
            width = 2 * (label_radius + longest * CHAR_WIDTH * font) + (WIDTH - 2 * OUTER_RADIUS)
    elif names:
        fitting = 2 * math.pi * label_radius * 0.97 / (len(names) * LINE_HEIGHT)
        font = min(font, fitting)
        label_radius = OUTER_RADIUS - longest * CHAR_WIDTH * font
        if font < MIN_FONT_SIZE:
            print(f"  WARNING: {len(names)} names only fit at {font:.1f} pt; they will be hard to read")
    return font, label_radius, width


class CircularFigure:
    """Tips evenly around a circle centred at (width / 2, width / 2), in the order given."""

    def __init__(self, tip_order, width):
        self.tip_order = tip_order
        self.n_tips = len(tip_order)
        self.index = {t: i for i, t in enumerate(tip_order)}
        self.width = width

    def angle(self, position):
        return 2 * math.pi * (position + 0.5) / self.n_tips

    def polar(self, radius, angle):
        return self.width / 2 + radius * math.cos(angle), self.width / 2 + radius * math.sin(angle)

    def xy(self, radius, angle):
        x, y = self.polar(radius, angle)
        return f"{x:.2f} {y:.2f}"

    def sector(self, r1, r2, start, end):
        """Closed path of a ring segment from one tip position to another."""
        if end - start + 1 == self.n_tips:  # SVG cannot draw a full circle as one arc
            middle = self.n_tips // 2
            return self.sector(r1, r2, start, middle - 1) + self.sector(r1, r2, middle, end)
        a, b = self.angle(start - 0.5), self.angle(end + 0.5)
        large = 1 if b - a > math.pi else 0
        return (f"M{self.xy(r2, a)}A{r2:.2f} {r2:.2f} 0 {large} 1 {self.xy(r2, b)}L{self.xy(r1, b)}"
                f"A{r1:.2f} {r1:.2f} 0 {large} 0 {self.xy(r1, a)}Z")

    def ring(self, radius, ring_width, colour_of):
        """One ring: runs of tips of one colour are merged, and each colour is one path."""
        paths = {}
        start = 0
        for i in range(1, self.n_tips + 1):
            if i == self.n_tips or colour_of(self.tip_order[i]) != colour_of(self.tip_order[start]):
                colour = colour_of(self.tip_order[start])
                if colour:
                    paths.setdefault(colour, []).append(self.sector(radius, radius + ring_width, start, i - 1))
                start = i
        return [f'<path fill="{colour}" stroke="{colour}" stroke-width="0.05" d="{"".join(parts)}"/>'
                for colour, parts in sorted(paths.items())]

    def tree(self, tree, radius_of, stroke_width):
        """The tree as one path, each node at radius_of(node), and a dot at the root."""
        angle_of = {}
        for node in reversed(tree.preorder()):
            if node.name:
                angle_of[id(node)] = self.angle(self.index[node.name])
            else:
                angles = [angle_of[id(c)] for c in node.children]
                angle_of[id(node)] = (angles[0] + angles[-1]) / 2
        branches = []
        for node in tree.preorder():
            r = radius_of(node)
            if node.parent:
                branches.append(f"M{self.xy(radius_of(node.parent), angle_of[id(node)])}L{self.xy(r, angle_of[id(node)])}")
            if node.children and r > 0:
                a, b = angle_of[id(node.children[0])], angle_of[id(node.children[-1])]
                large = 1 if b - a > math.pi else 0
                branches.append(f"M{self.xy(r, a)}A{r:.2f} {r:.2f} 0 {large} 1 {self.xy(r, b)}")
        root_dot = f'<circle cx="{self.width / 2}" cy="{self.width / 2}" r="3" fill="{ROOT_COLOUR}"/>'
        return [f'<path fill="none" stroke="#404040" stroke-width="{stroke_width:.2f}" d="{"".join(branches)}"/>',
                root_dot], angle_of

    def support_dots(self, tree, radius_of, angle_of, read_support, cuts, radius):
        """Dots at the internal nodes (not the root), coloured by support: no dot below cuts[0], then the
        three SUPPORT_COLOURS, split at cuts[1] and cuts[2]. Nodes whose label is not a number get none."""
        dots = []
        for node in tree.preorder():
            if not node.children or node is tree.root:
                continue
            try:
                value = read_support(node.label)
            except ValueError:
                continue
            if value < cuts[0]:
                continue
            colour = SUPPORT_COLOURS[0 if value < cuts[1] else 1 if value < cuts[2] else 2]
            x, y = self.polar(radius_of(node), angle_of[id(node)])
            dots.append(f'<circle cx="{x:.2f}" cy="{y:.2f}" r="{radius:.2f}" fill="{colour}" stroke="#404040" '
                        f'stroke-width="0.15"/>')
        return dots

    def ticks(self, tips, colour, r1, r2):
        """Radial ticks from r1 to r2 at the given tips, as one path (empty if there are none)."""
        d = "".join(f"M{self.xy(r1, self.angle(self.index[t]))}L{self.xy(r2, self.angle(self.index[t]))}" for t in tips)
        return [f'<path fill="none" stroke="{colour}" stroke-width="0.5" d="{d}"/>'] if d else []

    def names(self, names, font, label_radius, leader_start, leader):
        """Leader lines and texts for names given as (tip, text, colour, bold), sorted by tip position; each
        name is moved apart from its neighbours as little as possible, and its leader's radius grows along
        its way, so it never crosses the rings."""
        gap = font * LINE_HEIGHT / label_radius * self.n_tips / (2 * math.pi)  # the space a name needs, in tips
        placed = spread([self.index[n[0]] for n in names], gap, 0, self.n_tips - 1) if names else []
        leader_mid = leader_start + leader * 0.25
        leader_end = label_radius - 1.5
        leaders, texts = [], []
        for (tip, text, colour, bold), position in zip(names, placed):
            a, b = self.angle(self.index[tip]), self.angle(position)
            steps = max(1, int(abs(b - a) / math.radians(1.5)))
            points = [self.xy(leader_start, a), self.xy(leader_mid, a)]
            points += [self.xy(leader_mid + (leader_end - leader_mid) * (i / steps), a + (b - a) * (i / steps))
                       for i in range(1, steps + 1)]
            leaders.append("M" + "L".join(points))
            x, y = self.polar(label_radius, b)
            degrees = math.degrees(b)
            flip = 90 < degrees < 270
            rotation = degrees + 180 if flip else degrees
            anchor = "end" if flip else "start"
            weight = ' font-weight="bold"' if bold else ""
            texts.append(f'<text x="{x:.2f}" y="{y:.2f}" font-size="{font:.2f}"{weight} fill="{colour}" text-anchor="{anchor}" '
                         f'dominant-baseline="central" transform="rotate({rotation:.2f} {x:.2f} {y:.2f})">{escape(text)}</text>')
        if leaders:
            return [f'<path fill="none" stroke="#808080" stroke-width="0.15" d="{"".join(leaders)}"/>'] + texts
        return texts


def swatch(legend, x, y, colour, text):
    legend.append(f'<rect x="{x:.1f}" y="{y - 7:.1f}" width="9" height="9" fill="{colour}"/>')
    legend.append(f'<text x="{x + 12:.1f}" y="{y:.1f}" font-size="8">{escape(text)}</text>')


def colour_bar(legend, x, y, ramp, title, low, high, mark=None):
    legend.append(f'<text x="{x:.1f}" y="{y:.1f}" font-size="8">{escape(title)}</text>')
    bar_width = 150.0
    for i in range(HEAT_BINS):
        colour = ramp_colour(ramp, i / (HEAT_BINS - 1))
        legend.append(f'<rect x="{x + bar_width * i / HEAT_BINS:.2f}" y="{y + 3:.1f}" width="{bar_width / HEAT_BINS + 0.2:.2f}" '
                      f'height="7" fill="{colour}"/>')
    legend.append(f'<text x="{x:.1f}" y="{y + 18:.1f}" font-size="7">{escape(low)}</text>')
    legend.append(f'<text x="{x + bar_width:.1f}" y="{y + 18:.1f}" font-size="7" text-anchor="end">{escape(high)}</text>')
    if mark is not None:
        mark_x = x + bar_width * mark[0]
        legend.append(f'<path d="M{mark_x:.1f} {y + 2.5:.1f}L{mark_x:.1f} {y + 11.5:.1f}" stroke="#000000" stroke-width="0.8"/>')
        legend.append(f'<text x="{mark_x:.1f}" y="{y + 18:.1f}" font-size="7" text-anchor="middle">{escape(mark[1])}</text>')


def taxonomy_legend(legend, x, row, unit, phylum_of, subphylum_of, phylum_colours, subphylum_colours, no_subphylum,
                    unknown):
    """Phyla in the order of their colours, each followed (if subphylum_of is given) by its subphyla, with
    counts of the unit (e.g. tips); a phylum and its subphyla stay in one column. Returns the next free row."""
    row += 6
    title = "Phylum and subphylum rings" if subphylum_of else "Phylum ring"
    legend.append(f'<text x="{x}" y="{row:.1f}" font-size="9" font-weight="bold">{title} ({unit})</text>')
    row += 14
    groups = []
    for phylum, colour in phylum_colours.items():
        inside = [t for t in phylum_of if phylum_of[t] == phylum]
        if not inside:
            continue
        entries = [(0, colour, f"{phylum} ({len(inside)})")]
        groups.append(entries)
        subs = {}
        for t in inside if subphylum_of else []:
            subs[subphylum_of[t]] = subs.get(subphylum_of[t], 0) + 1
        for sub in sorted(subs, key=lambda s: (s not in subphylum_colours, -subs[s], s)):
            if sub in subphylum_colours and sub != phylum:
                entries.append((12, subphylum_colours[sub], f"{sub} ({subs[sub]})"))
            elif sub != phylum:
                entries.append((12, no_subphylum, f"no subphylum ({subs[sub]})"))
    missing = sum(phylum_of[t] not in phylum_colours for t in phylum_of)
    if missing:
        groups.append([(0, unknown, f"unknown ({missing})")])
    per_column = 9
    column, line, deepest = 0, 0, 0
    for entries in groups:
        if line and line + len(entries) > per_column:
            column, line = column + 1, 0
        for indent, colour, text in entries:
            swatch(legend, x + 160 * column + indent, row + 12 * line, colour, text)
            line += 1
        deepest = max(deepest, line)
    return row + 12 * deepest


def support_legend(legend, x, y, labels, note=None):
    """The three support classes of the node circles, in one row, and an optional note after them."""
    legend.append(f'<text x="{x}" y="{y + 2:.1f}" font-size="8">Node support:</text>')
    for i, (colour, text) in enumerate(zip(SUPPORT_COLOURS, labels)):
        cx = x + 68 + 75 * i
        legend.append(f'<circle cx="{cx}" cy="{y - 1:.1f}" r="4" fill="{colour}" stroke="#404040" stroke-width="0.2"/>')
        legend.append(f'<text x="{cx + 7}" y="{y + 2:.1f}" font-size="8">{escape(text)}</text>')
    if note:
        legend.append(f'<text x="{x + 68 + 75 * len(labels)}" y="{y + 2:.1f}" font-size="8">{escape(note)}</text>')


def write_svg(path, width, elements, caption, bottom):
    """Writes the figure: the elements, then the caption lines centred below bottom."""
    lines = [f'<text x="{width / 2}" y="{bottom + 8 + 10 * i:.1f}" font-size="7.5" text-anchor="middle">{escape(line)}</text>'
             for i, line in enumerate(caption)]
    height = bottom + 8 + 10 * len(caption) + 6
    os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
    with open(path, "w", encoding="utf-8") as f:
        f.write(f'<?xml version="1.0" encoding="UTF-8"?>\n<svg xmlns="http://www.w3.org/2000/svg" width="{width:.1f}pt" '
                f'height="{height:.0f}pt" viewBox="0 0 {width:.1f} {height:.0f}" font-family="Arial, Helvetica, sans-serif">\n')
        f.write(f'<rect width="{width:.1f}" height="{height:.0f}" fill="#ffffff"/>\n')
        f.write("\n".join(elements + lines) + "\n</svg>\n")
