# Sampling partial-split constraints and measuring support (S7)

Each size has one matched reference and random set, reused at all three effective population sizes. Each set uses 35 distinct taxa. The sizes of G1 to G5 are 2+2, 2+3, 3+4, 4+4 and 5+6. Taxa may recur between the two sets. A constraint specifies two disjoint sets A and B. A single edge must place all of A on one side and all of B on the other. Unlisted taxa are unrestricted.

| Taxa | Reference | Seed | Random | Seed |
|---:|---|---:|---|---:|
| 200 | [Reference](s0200_true.tsv) | 2026122200 | [Random](s0200_random.tsv) | 2026122201 |
| 1,000 | [Reference](s1000_true.tsv) | 2026123000 | [Random](s1000_random.tsv) | 2026123001 |

[Sampling code](make_groups.py) uses the true species tree and leaf labels. After suppressing its degree-two display root, the reference procedure samples a feasible internal edge for each size a+b. Both sides must contain at least max(a,b) taxa and enough unused taxa for at least one orientation. After choosing an admissible orientation, take the nearest unused leaves on each side by edge distance, breaking ties randomly. The random design shuffles the complete list once, then assigns leaves without replacement. Sampling precedes gene-tree scoring. The JSON records give the corresponding draws, oriented cuts, distances or shuffled indices.

A gene tree supports a constraint if for some edge the intersection of one side with the listed taxa is exactly A or B. All 1,000 genes per condition contain the full leaf set. The five-group mean gives equal weight to all groups. The simultaneous count tallies genes satisfying all five. All reference constraints hold on the corresponding truth. None of the complete random constraints holds there.

| Taxa | Ne | Reference mean | Random mean | All five reference | All five random |
|---:|---:|---:|---:|---:|---:|
| 200 | 100000 | 56.22% | 12.12% | 46 | 0 |
| 200 | 300000 | 27.90% | 13.38% | 1 | 0 |
| 200 | 1000000 | 15.88% | 12.82% | 0 | 0 |
| 1000 | 100000 | 45.18% | 4.88% | 8 | 0 |
| 1000 | 300000 | 23.76% | 8.22% | 0 | 0 |
| 1000 | 1000000 | 15.46% | 9.80% | 0 | 0 |

[Group counts](support.tsv), [condition summaries](support_summary.tsv) and [gene-level flags](per_gene.tsv) use the same tree order as the [input files](../data/). The [independent support checks](../../simulation/constraints_support/) include each induced quartet, path-distance tests and raw file hashes. The avian comparison uses the [two avian constraints](../../birds48_22_58_v1/random.tsv).
