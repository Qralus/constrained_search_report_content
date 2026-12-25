# Distance-based candidate trees (S13)

This pilot is separate from the main ASTER-PS results. It compares starting-tree generators on matching inputs. The complete input paths and checksums are in each run's input.json, relative to the package root.

## Generators

For each input the affinity P(i,j) sums support for ij|kl over other unordered pairs k,l and all input elements. Set D(i,j) to the largest affinity minus P(i,j), with zeros on the diagonal. This distance need not be additive.

* Randomized neighbor joining (rK) samples min(K,m) distinct rows for m active clusters. It chooses the first off-diagonal minimum of (m-2)D(i,j)-S(i)-S(j), where S is the current row sum. After joining a and b it uses [D(a,i)+D(b,i)-D(a,b)]/2 and updates row sums incrementally. With fixed K this requires O(Kn^2) time and O(n^2) memory. Sampling can miss the best pair.
* Limb insertion uses random leaf order. For a new leaf x, select the edge A|B minimizing [mean D(x,A)+mean D(x,B)-mean D(A,B)]/2. Cache cross-edge sums and use a postorder traversal for the new distances. Each insertion costs O(m), giving O(n^2) total time and O(n) workspace beyond the matrix.
* The first batch uses eight candidates per method with seeds 20261215 through 20261222. The mixed pool takes the first four trees from r8 and the first four from Limb. The driver scores and applies NNI to each of the 24 candidates, then adds both versions to the corresponding restricted DP pool. This pilot stops before SPR and further batches.

## Source, records and checks

[Affinity](affinity.hpp), [site data](sites.hpp), [distance methods](limb.hpp), [pilot](pilot.cpp) and [wide replay](replay.cpp) use the original ASTER2 headers. From the package root, on Linux with GCC and C++20, the pilot can be built with

~~~sh
g++ -std=c++20 -O2 -pthread -I aster2/src audits/aster2_distance_20261215/pilot.cpp -o distance_pilot
./distance_pilot 4 gene_trees/sh_48_2000_v1/genetree.nw 20261215 > pilot-birds.tsv
~~~

The [first run](run/stats.json) covers unweighted ASTRAL on complete single-copy data and the 16-bit CASTER example. Generation includes one matrix build. Timing through NNI includes two scores and NNI, excluding parsing, initialization, DP and downstream search. Historical baselines use sequential placement below 200 taxa and TwoStep at 500 taxa. The large input is a fixed sample of 100 genes. RF counts the symmetric difference of unrooted nontrivial splits. Mean pairwise RF covers 28 pairs and median RF compares candidates to the simulated truth.

The [20 CASTER batches](repeat/summary.json) increase the starting seed by 100 each time. Using the original DP score 1853660.6549255 and tolerance 0.001, the win/tie/loss counts are 17/3/0 for r2, 9/2/9 for r8, 18/1/1 for Limb and 15/3/2 for the mixed pool. Each batch had eight distinct starting trees per method. This measures seed sensitivity for one input.

The [larger samples](wide/stats.json) compare r32, r64 and r8 on the large input. The mixed group uses four r64 and four r8 candidates. The r8 trees and scores were checked against the first batch.
