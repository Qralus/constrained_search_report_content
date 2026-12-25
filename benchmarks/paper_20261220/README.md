# Paper data and analyses

| Section | Material |
|---|---|
| 3.1 | [All six datasets](data/README.md), [per-gene RF](data/gene_rf.tsv), [quartet results](quartets/quartets.tsv), [Figure 1](input.png) |
| 3.2 | [Constraint sets and seeds](groups/README.md), [group-level checks](../simulation/constraints_support/groups.tsv) |
| 3.3 | [Candidate split totals](../simulation/insertion_only.tsv) and [all starting trees](../simulation/runs/) |
| 3.4 | [Paired SPR](../simulation/sim_spr_pairs.tsv) and [rounds](../simulation/sim_spr_rounds.tsv) |
| 3.5 | [Four full runs](../simulation/serial5000/summary.tsv) and [search traces](../simulation/serial5000/s0200_ne1000000/) |
| 3.6 | [Avian data](../../gene_trees/sh_48_2000_v1/), [two constraints](../birds48_22_58_v1/random.tsv), [inferred trees](../birds48_22_58_v1/results.tsv), [minimum replacements](../birds48_minimum_splits_exact_v1/results.tsv), [Figure 2](fig_birds_two/birds48_pair.svg) |

[Figure 1 source](fig_input.py) uses NumPy and Matplotlib. [Figure 2 source](fig_birds_two/draw.py) uses the node coordinates, labels and splits of the two inferred trees. See its [instructions](fig_birds_two/README.md). The figures here have English labels. See the [package index](../../README.md) for the program entry points and report references.
