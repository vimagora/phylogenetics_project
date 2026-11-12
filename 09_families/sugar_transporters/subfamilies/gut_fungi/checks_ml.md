# Checks of the gut_fungi tree (ml)

155 ingroup tips; outgroups: galacturonate_quinate 8, pentose_group 8.
Alignment: 498 columns after trimming.

## Monophyly and root

- Ingroup monophyletic, seen from galacturonate_quinate: PASS (support 100/100)
- Ingroup monophyletic, seen from pentose_group: PASS (support 100/100)
- Same ingroup root from all lineages: PASS
- Lineage galacturonate_quinate monophyletic: PASS (support 99.9/100)
- Lineage pentose_group monophyletic: FAIL
- Outgroup root: ACCEPTED, all 16 outgroup tips fall outside the ingroup (not a clade itself, reported only: pentose_group)

## Other roots

- Midpoint root: outside the ingroup, as the outgroup root
- MAD root: outside the ingroup, as the outgroup root (deviation 0.3354; ambiguity index 0.998, where 1 means unresolved)

## Support

- 42 of 141 ingroup nodes (30%) have support SH-aLRT ≥ 80 and UFBoot ≥ 95
- Rooted tree: 09_families/sugar_transporters/subfamilies/gut_fungi/ml_rooted.nwk

## Against the whole-family trees (ingroup tips only)

- fasttree: 89 of 152 splits shared (59%)
- ml: 104 of 152 splits shared (68%)
