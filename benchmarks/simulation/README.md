# Simulation evidence for Tables 1 through 5

This is the full-input series. For the main analysis the default lower bound of 5,000 is greater than the number of input genes. Each ordinary candidate used all 1,000 gene trees. All final scores here use unweighted ASTRAL (mode 4). Seed 5489 controls ordinary construction and 20261219 controls the additional divide-and-conquer candidate.

| Section | Primary record | Underlying data |
|---|---|---|
| 3.1 | [Table 1](inputs/table1_verified.tsv) | [Raw archives and trees](../paper_20261220/data/README.md), [quartet counts](../paper_20261220/quartets/) |
| 3.2 | [Table 2](constraints_support/summary.tsv) | [Per group](constraints_support/groups.tsv), [per gene](constraints_support/per_gene.tsv), [all quartets](constraints_support/quartets.tsv), [draws](../paper_20261220/groups/README.md) |
| 3.3 | [Table 3](insertion_only.tsv) | [18 candidate sets](runs/), [new true macro splits](new_true_macro.tsv) |
| 3.4 | [Table 4](sim_spr_pairs.tsv) | [Pooled DP trees](frozen/), [per round](sim_spr_rounds.tsv), [trees and traces](sim_spr/runs/5000/s0200_ne1000000/) |
| 3.5 | [Table 5](serial5000/summary.tsv) | [Final trees and logs](serial5000/s0200_ne1000000/), [independent checks](serial5000/independent_check.tsv), [scores](score_s0200_ne1000000.tsv) |

For Table 3 use the columns ending in _5000. Columns ending in _1 record the earlier subsampling comparison and are included to keep the archived table intact. The three arms are free (no constraints), true (reference constraints) and random (size-matched random constraints). In runs each arm contains T0.tsv through T7.tsv and D.tsv. The first topology in each record is the insertion result, followed by the post-NNI topology. Pool files retain both stages. The first batch comparison in Table 3 uses the insertion stage only.

For Table 4, single chooses the best legal move. Combo selects a set of compatible moves using dynamic programming. Both start at the same 8+1 solution in each arm. The last no-gain scan counts as a round. For Table 5, the original arm is upstream ASTER2. The three remaining arms use ASTER-PS. The serial summary keeps the four simulation records. Independent rescoring also used a separate [full-run archive](full/s0200_ne1000000/). Old five-constraint bird runs are excluded from this table. Figure 2 uses [a separate avian experiment](../birds48_22_58_v1/README.md).

Commands in the historical JSON files and logs have been made relative to the package root. Execution times and hashes of historical executables refer to the original runs. No prebuilt program is needed for the Python checks. See [validation and build instructions](SCRIPT_NOTES.md).
