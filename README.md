# ASTER-PS | Reproducibility package

Use this directory as the working directory. The accompanying report links to files in this folder. Keep the name content when placing it next to the portable Word file.

## Quick access

| Item | Files |
|---|---|
| ASTER-PS | [Build and run](ASTER_PS/README.md), [search](ASTER_PS/src/optimization_algorithm.hpp), [constraints](ASTER_PS/constrained_search/README.md), [divide and conquer](ASTER_PS/divide/README.md), [SPR-DP](ASTER_PS/src/spr_dp/selection.hpp) |
| Upstream ASTER2 | [Build information](aster2/README.md), [source](aster2/src/driver.cpp) |
| SimPhy, 200 taxa, Ne = 1,000,000 | [True species tree](benchmarks/paper_20261220/data/s0200_ne1000000/species_tree.nw), [1,000 gene trees](benchmarks/paper_20261220/data/s0200_ne1000000/genetree.nw), [raw output](benchmarks/paper_20261220/data/s0200_ne1000000.tar.gz) |
| Matched constraints, 200 taxa | [Reference](benchmarks/paper_20261220/groups/s0200_true.tsv), [random](benchmarks/paper_20261220/groups/s0200_random.tsv) |
| Birds, 48 taxa | [2,000 gene trees](gene_trees/sh_48_2000_v1/genetree.nw), [taxon codes](gene_trees/sh_48_2000_v1/taxa.txt), [2+2 and 5+8 random groups](benchmarks/birds48_22_58_v1/random.tsv), [reference groups](benchmarks/birds48_22_58_v1/ref.tsv) |
| Minimum replacements | [Exact DP](benchmarks/birds48_minimum_splits_exact_v1/exact.py), [optimal tree](benchmarks/birds48_minimum_splits_exact_v1/58/exact_best.nwk), [ASTER-PS tree](benchmarks/birds48_minimum_splits_exact_v1/58/ASTER-PS.nwk), [results](benchmarks/birds48_minimum_splits_exact_v1/results.tsv) |
| Report references | [S1 to S14](REPORT_SOURCES.tsv), [tables and figures](benchmarks/paper_20261220/README.md) |

## Contents and provenance

Both source trees retain the ASTRAL backends, including unweighted ASTRAL (mode 4), weighting by support, branch length and the hybrid rule. They also include CASTER-site, SISTER and the CASTER distance utility. Use the license in each source tree. The [current source audit](ASTER_PS/provenance/package_verification.json) compares the two English copies. The [archived audit](ASTER_PS/provenance/upstream_verification.json) records the research versions. The program directory is ASTER_PS and the product name is ASTER-PS. The trace option --v3-log is retained for compatibility with the original commands.

All six [SimPhy conditions](benchmarks/paper_20261220/data/README.md) contain the original compressed archives, true species trees and gene trees. Their [constraint files](benchmarks/paper_20261220/groups/README.md) are shared by population size within each taxon count. [Simulation records](benchmarks/simulation/README.md) include initial trees, candidate splits, scores, optimization traces and final trees. The [avian experiment](benchmarks/birds48_22_58_v1/README.md) and [exact reconnection baseline](benchmarks/birds48_minimum_splits_exact_v1/README.md) are separate from the simulations. The exact baseline preserves all 28 nonconflicting internal splits and optimizes over the legal binary refinements of 20 fixed subtrees.

The [historical distance pilot](audits/aster2_distance_20261215/README.md) and [five-method comparison](audits/aster2_astral_compare_20261216/results.md) support the discussion. Their additional simulated inputs are stored in gene_trees. The large pilot used the [fixed 100-gene subset](audits/aster2_split_join_20261214/test02/large/subset.nw) drawn from [2,000 archived genes](gene_trees/g0200k_0500s_02p0k_1/genetree.nw). The 48-taxon [high-ILS simulation](gene_trees/simphy_48_2000_ils_ne500000_v1/genetree.nw) is distinct from the empirical birds.

## Verify a fresh copy

Use Python 3.10 or later with assertions enabled. The first command only needs the standard library. It checks package hashes, relative references, Newick leaf sets, raw archives, constraints, key tables and the two native source trees. Run it before recompiling or regenerating figures. The second command checks Tables 3 to 5 using the archived candidates and DP weights.

~~~sh
python -B verify_package.py
python -B benchmarks/simulation/sim_results.py
~~~

See the [simulation instructions](benchmarks/simulation/SCRIPT_NOTES.md) for the other tables, optional builds and reruns. The [avian instructions](benchmarks/birds48_minimum_splits_exact_v1/README.md) cover the exact score calculation. Python dependencies for optional analysis and plots are in [requirements.txt](requirements.txt). The package contains source and experimental evidence. Install a compiler to run the native searches. The external simulation environment is required only to generate new SimPhy datasets. Preserve the archived outputs and use separate output directories for new runs.
