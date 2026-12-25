# Exact minimum-replacement baseline for Section 3.6

This directory contains the 2+2 and 5+8 random-constraint experiment, designated case 58. [Input tree A](58/original.nwk) is the unconstrained ASTER2 result. The [observed ASTER-PS tree D](58/ASTER-PS.nwk) satisfies [both partial splits](58/random.tsv). The baseline fixes every nonconflicting split in A, then maximizes unweighted quartet support over all legal binary reconnections.

| Tree | Original splits replaced | F | Q (%) |
|---|---:|---:|---:|
| ASTER2 | 0 | 245,636,360 | 63.1196 |
| [Feasible example](58/example_min_splits.nwk) | 17 | 172,888,937 | 44.4262 |
| [Exact optimum at minimum replacement](58/exact_best.nwk) | 17 | 215,899,959 | 55.4785 |
| ASTER-PS | 21 | 224,708,515 | 57.7419 |

The two legal trees with 17 replacements preserve all 28 compatible splits. Relative to their optimum, ASTER-PS changes four additional splits and gains 8,808,556 quartet matches, or 2.2635 percentage points. F counts matches among 194,580 taxon quartets on each of 2,000 gene trees. Q divides F by 389,160,000.

## Calculation

1. Identify each original split that divides both sides of at least one constraint. Every legal tree must discard all 17 such splits. They form a single connected region. Contracting this region leaves 20 [fixed blocks](58/blocks.tsv), including singleton taxa. A feasible reconnection proves that 17 replacements suffice.
2. A quartet with two or more taxa in one block has a fixed topology. These quartets contribute 82,537,296 matches. For each quartet drawn from four distinct blocks, sum the support for the three possible block pairings.
3. Choose an anchor block. For every valid subset U of the remaining blocks, enumerate its unordered bipartitions X and Y. Let Z be the complement of U in the full set of blocks. Exclude conflicting splits and unreachable subproblems. With singleton values equal to zero, compute D(U) = max[D(X) + D(Y) + W(X,Y,Z)]. W counts quartet support for the 2+1+1 configurations across the three incident directions. Each variable quartet contributes at two internal vertices, so the final score is the fixed contribution plus half the top DP value.
4. This exact search spans 65,636,668,467,995,625 valid unrooted refinements and has one optimum. Repeating the computation with a second anchor gives the same count, score and topology. The optimality claim applies to trees retaining all compatible original splits.
5. The verification script checks witness edges, preserved splits, tree hashes and differences from both A and D. It compares distance-based quartet enumeration against an independent internal-vertex intersection algorithm.

## Records and checks

[results.tsv](results.tsv) gives all four scores, distances, and hashes. [score_comparison.csv](score_comparison.csv) provides English column labels. The SHA-256 values in the results table cover stripped Newick strings. [dp.json](58/dp.json), [alternative_anchor.json](58/alternative_anchor.json), [recursion.tsv](58/recursion.tsv) and [optimal_path.tsv](58/optimal_path.tsv) store both solutions, per-layer counts and the optimal traceback. Bit zero corresponds to block ID zero. The rows of [votes.npy](votes.npy) follow the lexicographic order of the four-taxon combinations. Columns count support for AB|CD, AC|BD and AD|BC.

Use Python 3.11+ with NumPy from the package root. These commands recompute and compare against the archived results in place without changing them. Run with assertions enabled. [The source experiment](../birds48_22_58_v1/README.md) contains all the local scoring and parsing dependencies.

```text
python -B benchmarks/birds48_minimum_splits_exact_v1/data.py
python -B benchmarks/birds48_minimum_splits_exact_v1/exact.py
python -B benchmarks/birds48_minimum_splits_exact_v1/exact.py --check-anchor
python -B benchmarks/birds48_minimum_splits_exact_v1/validate.py
```
