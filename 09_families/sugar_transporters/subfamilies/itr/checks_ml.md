# Checks of the itr tree (ml)

207 ingroup tips; outgroups: mst1_group 8, ecoli 2.
Alignment: 532 columns after trimming.

## Monophyly and root

- Ingroup monophyletic, seen from mst1_group: PASS (support 94.1/97)
- Ingroup monophyletic, seen from ecoli: PASS (support 94.1/97)
- Same ingroup root from all lineages: PASS
- Lineage mst1_group monophyletic: PASS (support 100/100)
- Lineage ecoli monophyletic: PASS (support 100/100)
- Outgroup root: ACCEPTED, all 10 outgroup tips fall outside the ingroup

## Other roots

- Midpoint root: outside the ingroup, as the outgroup root
- MAD root: outside the ingroup, as the outgroup root (deviation 0.1843; ambiguity index 0.981, where 1 means unresolved)

## Support

- 98 of 206 ingroup nodes (48%) have support SH-aLRT ≥ 80 and UFBoot ≥ 95
- Rooted tree: 09_families/sugar_transporters/subfamilies/itr/ml_rooted.nwk

## Against the whole-family trees (ingroup tips only)

- fasttree: 142 of 204 splits shared (70%)
- ml: 157 of 204 splits shared (77%)
