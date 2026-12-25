# ASTER-PS

ASTER-PS extends [ASTER2](../aster2/README.md) with one extra divide-and-join candidate per batch, optional hard partial-split constraints and a dynamic program that selects compatible subtree moves. Both versions use the same scoring backends and restricted split DP.

## Build and run

Start in the package root, the directory containing `ASTER_PS` and `aster2`. No compiler or executables are bundled. On Windows, supply the `bin` directory of a complete WinLibs GCC installation such as GCC 15. This example builds all backends and runs the random-constraint bird analysis in Section 3.6. Use fresh output filenames for each run.

```powershell
$compiler = 'C:\winlibs\mingw64\bin'  # Adjust to your installation.
python -B ASTER_PS/build.py --compiler-bin $compiler astral caster sister caster-dist
if ($LASTEXITCODE -ne 0) { throw 'Build failed' }
.\ASTER_PS\bin\astral.exe -i gene_trees\sh_48_2000_v1\genetree.nw --mode 4 -u none -l none --no-log --verbose 2 --subsample-min 5000 -t 8 -o bird_tree.nw --v3-log bird_steps.tsv --constraints benchmarks\birds48_22_58_v1\random.tsv
```

The Windows builder checks the compiler runtime, links statically, inspects PE imports and tests startup with the compiler removed from `PATH`. A JSON record alongside each executable stores its hashes and source information. On Linux, use `make -C ASTER_PS` with a C++20 compiler. These builds target the host CPU. Rebuild when changing architectures.

Each [constraint record](../benchmarks/birds48_22_58_v1/random.tsv) is a tab-separated row with the fields `id`, `A` and `B`. Use comma-separated taxon names within each side. For an unconstrained run, omit `--constraints`.

| Option | Behavior |
| --- | --- |
| `--mode 4` | Unweighted ASTRAL. Modes 1 (the program default), 2 and 3 use hybrid, support and branch-length weights, respectively. CASTER-site and SISTER have separate executables. `caster-dist` computes distances. |
| `-r 8 -s 8` | Generate eight ordinary candidates in the first and every subsequent batch. Each batch adds one divide-and-join candidate by default. |
| `--subsample-min 5000` | Default minimum number of input elements per partition. Each ordinary candidate in the paper uses all 1,000 simulated or all 2,000 bird gene trees. A value of 1 permits separate input slices. Whole-tree scoring, candidate NNI and the extra candidate always use the full input. |
| `--v3-log PATH` | Write scores, trees, candidate counts and elapsed times to a TSV file. |
| `--no-divide` | Disable the extra candidate. |
| `--spr-single` | Keep only the best legal move from the same whole-tree SPR scan. |
| `--max-batches N` | Limit the number of batches. The default of 0 leaves stopping to the score criterion. |
| `--constraint-backtrack-limit N` | Limit placement backtracking per construction. The default of 0 is unlimited. Inconsistent constraints can require extensive search. |

## Search procedure

1. The [search driver](src/optimization_algorithm.hpp) retains ordinary insertion. Inputs with fewer than 200 taxa use sequential insertion by default. Larger inputs use TwoStep. Its local backbone search retains NNI and one masked SPR44 pass.
2. The [divide-and-join plugin](divide/README.md) uses a separate random stream. It starts with balanced splits and favors less frequently used balanced splits in later batches. Overlapping constraint groups move together. The initial partition threshold is 32 taxa. Each block uses sequential insertion, and a bidirectional search finds the joining edges.
3. The [constraint plugin](constrained_search/README.md) moves constrained taxa forward, filters placements and saves checkpoints. NNI updates only the affected counts. Ordinary and extra candidates enter the pool via `addLegalTree` after insertion and again after NNI. Completed guide trees pass through the same gate. If all admitted trees are legal on the same full leaf set, their splits suffice for legal DP reconstruction. DP states and traceback need no extra constraint checks.
4. [SPR-DP](src/spr_dp/plugin.hpp) and its [constraint mask](constrained_search/spr_mask.hpp) follow the same traversal. For each directed cut, propagate conflict counts along the remaining tree. The DP maximizes total gain among positive legal moves with vertex-disjoint paths. After reconnection, the driver verifies the constraints and rescoring must confirm a strict improvement.
5. Each batch permits up to six rounds of NNI and whole-tree SPR after restricted DP, stopping early on a round with no improvement. The candidate pool persists across batches. A batch that fails to beat the best score ends the search. The program checks every constraint again before output. Errors and unsuccessful construction return a nonzero exit status.

## Trace and verification

Rows tagged `ordinary` and `divide` cover generation, whole-tree scoring and admission. `candidate_nni` covers NNI, rescoring and readmission. Later rows are `pool_dp`, `nni`, `spr` and `final`. The last row records the returned tree, which may come from an earlier batch. Stage durations are in seconds. SPR counts `total` and `legal` refer to directed moves, excluding two equivalent placements at the starting location. Distinct moves can yield the same topology. `best_local` and `planned_local` use the backend's local four-way score units. Subtract `before` from `score` to obtain the actual whole-tree gain. For unweighted ASTRAL the scales coincide. Other backends can have a scaling factor.

Run the following checks from the package root on Windows after building all four executables. The test output directory must be new.

```powershell
python -B ASTER_PS/constrained_search/verify_upstream.py --output ASTER_PS/provenance/recheck.json --patch ASTER_PS/provenance/recheck.patch
python -B ASTER_PS/build.py --compiler-bin $compiler --extra tests/move_test.cpp --run-extra
python -B ASTER_PS/tests/compat.py backend_check
```

The [experimental source record](provenance/upstream_verification.json) preserves the original checksums for reference S12, with software names and path metadata updated for this package. The [package source record](provenance/package_verification.json) covers the English copies and updated wiring patch. In both source trees, comments in two SPR headers and the Visual Studio filter names were translated. In ASTER-PS, the trace namespace and help banner were renamed. See the [integration guide](constrained_search/README.md) for the exact files. The small-tree tests check local moves, joint selection and backend compatibility. For performance results, use the experiment records listed in the [paper index](../benchmarks/paper_20261220/README.md).
