# Five candidate generation methods for unweighted ASTRAL

The historical comparison in S14 used eight starting trees per method. Before and after whole-tree NNI, each candidate was scored and added to a method-specific split pool. These results stop after the first restricted DP. They exclude subsequent NNI, SPR44, additional batches and annotations. The 500-taxon comparison used the same 100 of 2,000 gene trees for generation and scoring. The size limit for divide-and-conquer blocks was 12 for 48 taxa and 32 for 500 taxa.

Generation time comes from the original single-threaded experiments. It includes the relevant preparation step, such as matrix construction, NJ partitioning or backbone search. The same driver replayed each set of eight trees. Scoring time combines the scores before and after NNI. The DP phase covers pooling both sets, solving the DP and rescoring the solution. The estimated total adds historical generation time to the replayed phases. It excludes input parsing, shared initialization and file I/O.

Initial and post-NNI scores and RF distances to the truth are medians over eight candidates. Q divides F by the gene count times n choose 4. Recovery is one minus RF divided by 2(n - 3). No true species tree is assumed for the birds. Diversity counts distinct unrooted topologies. Mean pairwise RF includes all 28 pairs, even duplicates. Pooled splits are the union of nontrivial unrooted splits from the 16 trees before and after NNI.


## Birds, 48 taxa and 2,000 gene trees

## High ILS, 48 taxa, 2,000 gene trees and Ne = 500,000

### Phase times in seconds

| Method | Generation | Scoring | NNI | DP phase | Estimated total | Speedup |
|---|---:|---:|---:|---:|---:|---:|
| Sequential insertion | 42.1945 | 2.1331 | 6.2401 | 0.1265 | 50.694 | 1.00× |
| Divide and conquer | 11.9249 | 2.3291 | 5.8955 | 0.1290 | 20.278 | 2.50× |
| r2 | 0.0475 | 2.2521 | 8.5172 | 0.1275 | 10.944 | 4.63× |
| r8 | 0.0475 | 2.2265 | 7.2751 | 0.1250 | 9.674 | 5.24× |
| Limb | 0.0476 | 2.1701 | 8.4286 | 0.1282 | 10.774 | 4.71× |

### Unweighted ASTRAL scores and quartet concordance

| Method | Initial F | Initial Q | F after NNI | Q after NNI | DP F | DP Q |
|---|---:|---:|---:|---:|---:|---:|
| Sequential insertion | 245,486,787 | 63.08120% | 245,636,360 | 63.11963% | 245,636,360 | 63.11963% |
| Divide and conquer | 245,586,988 | 63.10695% | 245,636,360 | 63.11963% | 245,636,360 | 63.11963% |
| r2 | 243,193,895 | 62.49201% | 245,636,360 | 63.11963% | 245,636,360 | 63.11963% |
| r8 | 245,206,459 | 63.00916% | 245,636,360 | 63.11963% | 245,636,360 | 63.11963% |
| Limb | 244,749,761 | 62.89181% | 245,636,360 | 63.11963% | 245,636,360 | 63.11963% |

### Diversity of unrooted trees

| Method | Distinct initial trees | Initial mean RF | Distinct after NNI | Mean RF after NNI | Pooled splits | DP RF vs. original |
|---|---:|---:|---:|---:|---:|---:|
| Sequential insertion | 7 | 6.86 | 1 | 0.00 | 59 | 0 |
| Divide and conquer | 4 | 1.71 | 1 | 0.00 | 48 | 0 |
| r2 | 8 | 35.50 | 3 | 1.86 | 106 | 0 |
| r8 | 8 | 11.57 | 3 | 2.43 | 65 | 0 |
| Limb | 8 | 20.07 | 1 | 0.00 | 81 | 0 |

All five methods produced the same unrooted DP topology.

## Simulation, 500 taxa, 100 sampled gene trees and Ne = 200,000

### Phase times in seconds

| Method | Generation | Scoring | NNI | DP phase | Estimated total | Speedup |
|---|---:|---:|---:|---:|---:|---:|
| Sequential insertion | 32.9749 | 1.7155 | 5.0207 | 0.1077 | 39.819 | 1.00× |
| Divide and conquer | 9.6672 | 1.9252 | 5.0507 | 0.1166 | 16.760 | 2.38× |
| r2 | 0.0484 | 1.8123 | 6.9426 | 0.1103 | 8.914 | 4.47× |
| r8 | 0.0484 | 1.6835 | 5.5773 | 0.1087 | 7.418 | 5.37× |
| Limb | 0.0485 | 1.7117 | 6.2303 | 0.1096 | 8.100 | 4.92× |

### Unweighted ASTRAL scores and quartet concordance

| Method | Initial F | Initial Q | F after NNI | Q after NNI | DP F | DP Q |
|---|---:|---:|---:|---:|---:|---:|
| Sequential insertion | 191,332,629 | 49.16554% | 191,337,614 | 49.16682% | 191,337,614 | 49.16682% |
| Divide and conquer | 191,337,332 | 49.16675% | 191,337,614 | 49.16682% | 191,337,614 | 49.16682% |
| r2 | 189,775,822 | 48.76550% | 191,337,614 | 49.16682% | 191,337,614 | 49.16682% |
| r8 | 191,194,359 | 49.13001% | 191,337,614 | 49.16682% | 191,337,614 | 49.16682% |
| Limb | 191,090,784.5 | 49.10340% | 191,337,614 | 49.16682% | 191,337,614 | 49.16682% |

### Recovery of true splits

| Method | Initial RF | Recovery | After NNI, RF | Recovery | DP RF | Recovery |
|---|---:|---:|---:|---:|---:|---:|
| Sequential insertion | 4 | 95.56% | 2 | 97.78% | 2 | 97.78% |
| Divide and conquer | 4 | 95.56% | 2 | 97.78% | 2 | 97.78% |
| r2 | 26 | 71.11% | 2 | 97.78% | 2 | 97.78% |
| r8 | 11 | 87.78% | 2 | 97.78% | 2 | 97.78% |
| Limb | 17 | 81.11% | 2 | 97.78% | 2 | 97.78% |

### Diversity of unrooted trees

| Method | Distinct initial trees | Initial mean RF | Distinct after NNI | Mean RF after NNI | Pooled splits | DP RF vs. original |
|---|---:|---:|---:|---:|---:|---:|
| Sequential insertion | 5 | 2.36 | 1 | 0.00 | 48 | 0 |
| Divide and conquer | 4 | 1.50 | 1 | 0.00 | 48 | 0 |
| r2 | 8 | 32.43 | 2 | 0.50 | 98 | 0 |
| r8 | 8 | 11.21 | 2 | 1.07 | 64 | 0 |
| Limb | 8 | 21.57 | 1 | 0.00 | 78 | 0 |

All five methods produced the same unrooted DP topology.

### Phase times in seconds

| Method | Generation | Scoring | NNI | DP phase | Estimated total | Speedup |
|---|---:|---:|---:|---:|---:|---:|
| TwoStep | 224.5259 | 2.2479 | 5.8779 | 0.1603 | 232.812 | 1.00× |
| Divide and conquer | 21.8228 | 2.4455 | 4.6429 | 0.1561 | 29.067 | 8.01× |
| r2 | 0.2341 | 2.2669 | 8.7835 | 0.1598 | 11.444 | 20.34× |
| r8 | 0.2397 | 2.2721 | 8.3320 | 0.1520 | 10.996 | 21.17× |
| Limb | 0.2451 | 2.3190 | 9.8184 | 0.1693 | 12.552 | 18.55× |

### Unweighted ASTRAL scores and quartet concordance

| Method | Initial F | Initial Q | F after NNI | Q after NNI | DP F | DP Q |
|---|---:|---:|---:|---:|---:|---:|
| TwoStep | 172,655,824,409 | 67.10211% | 172,716,238,187 | 67.12559% | 172,716,242,911 | 67.12559% |
| Divide and conquer | 172,707,857,228.5 | 67.12234% | 172,716,239,610.5 | 67.12559% | 172,716,242,911 | 67.12559% |
| r2 | 162,392,762,162.5 | 63.11341% | 172,712,579,612.5 | 67.12417% | 172,716,242,911 | 67.12559% |
| r8 | 166,722,857,392.5 | 64.79628% | 172,716,142,233.5 | 67.12555% | 172,716,242,911 | 67.12559% |
| Limb | 170,853,367,835 | 66.40159% | 172,716,238,641 | 67.12559% | 172,716,242,911 | 67.12559% |

### Recovery of true splits

| Method | Initial RF | Recovery | After NNI, RF | Recovery | DP RF | Recovery |
|---|---:|---:|---:|---:|---:|---:|
| TwoStep | 185 | 81.39% | 110 | 88.93% | 106 | 89.34% |
| Divide and conquer | 132 | 86.72% | 108 | 89.13% | 108 | 89.13% |
| r2 | 480 | 51.71% | 113 | 88.63% | 108 | 89.13% |
| r8 | 393 | 60.46% | 118 | 88.13% | 106 | 89.34% |
| Limb | 551 | 44.57% | 114 | 88.53% | 108 | 89.13% |

### Diversity of unrooted trees

| Method | Distinct initial trees | Initial mean RF | Distinct after NNI | Mean RF after NNI | Pooled splits | DP RF vs. original |
|---|---:|---:|---:|---:|---:|---:|
| TwoStep | 8 | 190.07 | 8 | 15.71 | 870 | 0 |
| Divide and conquer | 8 | 67.71 | 8 | 12.71 | 618 | 2 |
| r2 | 8 | 500.00 | 8 | 11.07 | 1538 | 2 |
| r8 | 8 | 340.14 | 8 | 18.00 | 1186 | 0 |
| Limb | 8 | 594.57 | 7 | 7.50 | 1838 | 2 |

All five methods obtained the same DP quartet score on the 500-taxon subset. TwoStep and r8 returned one topology. Divide and conquer, r2 and Limb returned another. The trees differ at one internal split and recover 444 and 443 of 497 true splits, respectively.

## Validation and inputs

All 120 initial scores, 120 post-NNI scores and topologies, and 15 DP scores and topologies matched their archived values. The original and divide-and-conquer candidates came from the [paired experiment](../aster2_split_join_20261214/test02/). The [distance pilot](../aster2_distance_20261215/README.md) supplied the other methods. Input hashes agreed within each condition. The methods used different random streams and were timed on different dates.

[All 15 conditions](summary.tsv) | [All 120 candidates](trees.tsv) | [Replay source](replay.cpp) | [Raw replay records](run/)
