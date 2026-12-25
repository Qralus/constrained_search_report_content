# Avian tree inference for Section 3.6

The [48-taxon dataset](../../gene_trees/sh_48_2000_v1/genetree.nw) contains 2,000 complete binary gene trees. Each run used unweighted ASTRAL scoring (mode 4), eight threads, and a minimum subsample size of 5,000. The four runs were timed serially from process launch through exit. Checks and plots ran outside the timers.

## Main comparison

[Figure 2](../paper_20261220/fig_birds_two/birds48_pair.svg) displays experiment A on the left and D on the right. The upper-case run codes below are archive identifiers. The two lower-case panel labels in the published figure are a and b.

| Run | Method | Constraints | F | Q (%) | Seconds | Splits shared with A | New splits | Batches | NNI-SPR rounds |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|
| [A](runs/original/unrooted.nwk) | ASTER2 | None | 245,636,360 | 63.1196 | 37.12 | 45 | 0 | 2 | 2 |
| [B](runs/free/unrooted.nwk) | ASTER-PS | None | 245,636,360 | 63.1196 | 32.44 | 45 | 0 | 2 | 2 |
| [C](runs/ref/unrooted.nwk) | ASTER-PS | Reference | 245,636,360 | 63.1196 | 32.34 | 45 | 0 | 2 | 2 |
| [D](runs/random/unrooted.nwk) | ASTER-PS | Random | 224,708,515 | 57.7419 | 34.09 | 24 | 21 | 2 | 2 |

F sums the number of matching quartets over all gene trees. Q divides F by 2,000 times the number of four-taxon subsets of 48, giving a denominator of 389,160,000. The [minimum-replacement analysis](../birds48_minimum_splits_exact_v1/README.md) compares D with the best legal tree that preserves all compatible splits of A.

## Sampling and witness edges

With seed 20261225, the first draw sampled 17 distinct labels from the sorted list of 48 taxa. The first four formed group G1 and the remaining 13 formed G2. Draw order determined the two sides of each random constraint. For the reference condition, the archived inferred tree [BT000001](BT000001.nw) supplied a split on the same taxa with matching side sizes. The first draw met both requirements. [selection.json](selection.json) records the draw, groups, input hash of the archived tree, and the matching reference splits. The two constraints in each condition involve disjoint taxa.

| Condition | Group | Side A (stars) | Side B (circles) | Witness edges in that run |
|---|---|---|---|---|
| [Reference](ref.tsv) | G1, red | BUCRH, HALLE | CHAPE, CUCCA | E43, E44, E45 |
| Reference | G2, blue | ACACH, CORBR, FALPE, LEPDI, TAEGU | GAVST, MELGA, PELCR, PHALE, PODCR, PTEGU, TAUER, TINMA | E42, E44, E45 |
| [Random](random.tsv) | G1, red | BUCRH, HALLE | CHAPE, CUCCA | E38, E41, E43, E44, E45 |
| Random | G2, blue | FALPE, GAVST, PODCR, TAEGU, TINMA | ACACH, CORBR, LEPDI, MELGA, PELCR, PHALE, PTEGU, TAUER | E33 |

A witness edge separates the two sides completely. Edge identifiers are local to a run. Every output has 48 tips and 45 nontrivial splits. The Robinson-Foulds distance counts both removed and added splits.

## Files and reproducibility

- [results.tsv](results.tsv), [tree_results.csv](tree_results.csv) and [verified.json](verified.json) give the results. [four_trees.nwk](four_trees.nwk) contains one tree per line in A-D order.
- [runs](runs/) keeps the original Newick trees, timings, logs, and run receipts. In this package, saved command paths resolve from each run folder. They point to the local inputs and the executable locations used after rebuilding. Each completed receipt retains the original executable hash and original log hash in `exe_sha256` and `archived_log_sha256`. Its `log_sha256` checks the log with portable paths. Scores, timings, and output tree bytes are unchanged.
- [aster_ps_stages.tsv](aster_ps_stages.tsv) combines the search traces for B-D. [splits.tsv](splits.tsv) and [witnesses.tsv](witnesses.tsv) describe the bipartitions and witness edges. [labels.tsv](labels.tsv) and [layout.tsv](layout.tsv) retain the exact coordinates for the [English figure generator](../paper_20261220/fig_birds_two/draw.py).
- [quartet_io.py](quartet_io.py), [topology.py](topology.py) and [cross_score.py](cross_score.py) contain the project parser, split extraction, and independent quartet counter, trimmed to remove unrelated experiment dependencies.

Use Python 3.11+ with NumPy. From the package root, check the original draw and then independently verify the archived scores and split sets. These commands require no native build. Run without the Python optimization flag because the checks use assertions.

```text
python -B benchmarks/birds48_22_58_v1/run.py
python -B benchmarks/birds48_22_58_v1/verify.py
```

For a fresh Windows rerun, first build both static programs as documented in the package. The expected outputs are `ASTER_PS/bin/astral.exe` and `benchmarks/simulation/baseline_static/astral.exe`, each accompanied by its JSON build receipt. The launcher checks the hashes and PE import records before starting any jobs. Use a new output directory to retain the archived measurements. The verification script above always checks the supplied records.

```text
python -B benchmarks/birds48_22_58_v1/run.py --check
python -B benchmarks/birds48_22_58_v1/run.py --rerun bird_rerun
```
