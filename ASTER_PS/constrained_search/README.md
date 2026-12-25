# Integrating partial-split constraints

A constraint `(A, B)` requires one edge of the species tree to separate every taxon in A from every taxon in B. Taxa outside A and B may fall on either side. The two sets must be disjoint and each must contain at least two taxa. Different constraints can share taxa.

Both supplied patches start from [the packaged ASTER2 sources](../../aster2/src/). Apply exactly one to a fresh copy. If you already have the complete `ASTER_PS` directory, follow its [build instructions](../README.md) directly.

| Profile | External modules | Patch | Search behavior |
| --- | --- | --- | --- |
| Constraints only | This directory | [constraints_only.patch](../provenance/constraints_only.patch) | Filter illegal operations while retaining the original candidate count, restricted DP and whole-tree SPR44. |
| Full ASTER-PS | This directory and [divide](../divide/README.md) | [upstream_wiring.patch](../provenance/upstream_wiring.patch) | Generate eight ordinary trees and one extra candidate by default. Apply the same constraints and run combined SPR after restricted DP. |

Both profiles preserve the ASTRAL weighting modes, CASTER and SISTER scoring sources. The upstream placement and restricted DP headers are byte-identical. Selecting both `--no-divide` and `--spr-single` in ASTER-PS still scans both directions of each unrooted cut. The constraints-only profile uses the original SPR44 traversal.

## Apply a patch to a fresh ASTER2 copy

Run in the package root on Windows with Git, Python 3.10 or later and a working WinLibs toolchain. Set `$full` to `$false` for constraints only. Use a new directory for each profile. Adjust the compiler location first.

```powershell
$full = $true
$compiler = 'C:\winlibs\mingw64\bin'
$ErrorActionPreference = 'Stop'
$project = (Get-Location).Path
$up = Join-Path $project 'aster2'
$psSource = Join-Path $project 'ASTER_PS'
$name = if ($full) { 'aster2_work_full' } else { 'aster2_work_constraints' }
$work = Join-Path $project $name
if (Test-Path -LiteralPath $work) { throw "Use a new directory for $work" }
New-Item -ItemType Directory -Path $work | Out-Null
Copy-Item -LiteralPath "$up\src" -Destination "$work\src" -Recurse
Copy-Item -LiteralPath "$up\LICENSE" -Destination $work
Copy-Item -LiteralPath "$psSource\constrained_search" -Destination "$work\constrained_search" -Recurse
Copy-Item -LiteralPath "$psSource\build.py","$psSource\build.ps1","$psSource\makefile" -Destination $work
if ($full) {
    Copy-Item -LiteralPath "$psSource\divide" -Destination "$work\divide" -Recurse
    $patch = "$psSource\provenance\upstream_wiring.patch"
    $profileArgs = @()
} else {
    $patch = "$psSource\provenance\constraints_only.patch"
    $profileArgs = @('--constraints-only')
}
git -c core.autocrlf=false -C $work apply --check --whitespace=nowarn $patch
if ($LASTEXITCODE -ne 0) { throw 'Check the upstream revision and line endings.' }
git -c core.autocrlf=false -C $work apply --whitespace=nowarn $patch
if ($LASTEXITCODE -ne 0) { throw 'Patch failed' }
python -B "$work\constrained_search\verify_upstream.py" --upstream $up @profileArgs
if ($LASTEXITCODE -ne 0) { throw 'Source verification failed' }
python -B "$work\build.py" --compiler-bin $compiler astral caster sister
if ($LASTEXITCODE -ne 0) { throw 'Build failed' }
```

The Windows builder checks the compiler and runtime files, links the targets statically and tests startup without the compiler on `PATH`. Other platforms can use the supplied makefile. Preserve the source line endings when applying the patches. For different upstream versions, use the hook descriptions below. If the upstream code already defines `Procedure<Attributes>::TAXON_ORDER` outside the class, remove the duplicate definition from `adapter.hpp` in the working copy.

## The four constraint hooks

| Upstream file | Integration points |
| --- | --- |
| `src/driver.cpp` | Include `adapter.hpp` and `cli.hpp`. Call `addArguments()` before parsing arguments and `configure(nTaxa)` after the scoring backend registers taxa. Instantiate `Procedure` with `constrained_search::Attributes<Color>`. Call `validateOutput(tree)` after search and again after annotation. Report exceptions at the top level. |
| `src/optimization_algorithm.hpp` | Include `placement_plugin.hpp`. When enabled, delegate sequential placement to `checkpointPlacement`. Use `guardedTwoStep` for temporary trees and fallback. Check empty targets and partial joins. Call `addLegalTree(cdp, tree)` at every admission point. |
| `src/nni_algorithm.hpp` | Include `constraints.hpp` and keep an `NNIContext`. Call `prepare(tree)` on entry. Test each candidate that could improve the current gain with `allow`. Surround a committed swap with `before` and `after`. |
| `src/spr44.hpp` | Include `search_hooks.hpp` and keep an `SPRContext`. Call `prepare(tree)` and `beginPrune(treeSlice)` for each prune. Filter candidates through `selectBestLegal` while retaining the original position and tie-breaking rules. |

These excerpts show the driver calls at the points identified above.

```cpp
#include "optimization_algorithm.hpp"
#include "../constrained_search/adapter.hpp"
#include "../constrained_search/cli.hpp"

constrained_search::addArguments();
constrained_search::configure(nTaxa);
using Alg = optimization_algorithm::Procedure<constrained_search::Attributes<Color>>;
constrained_search::validateOutput(tree);
```

### Placement, NNI and restricted DP

[adapter.hpp](adapter.hpp) moves constrained taxa to the front of the backend's taxon order while preserving the relative order within both groups. `Placement<Base>` asks the original scorer for the best position. It then uses the cached `PLACE_ABOVE`, `PLACE_LEFT`, `PLACE_RIGHT` and `NEW_NODE` scores to select legal positions. It retains a legal original winner, and stably sorts the remaining legal positions by score for backtracking.

`checkpointPlacement` keeps a topology at each depth. If no extension is legal, it returns to the latest checkpoint with untried alternatives. The first three taxa use the original construction. The default `--constraint-backtrack-limit 0` allows unlimited backtracking. If a specified limit is reached, feasibility remains undetermined. TwoStep first tries the backbone, block construction and successive joins. If a temporary tree cannot be completed legally, it restarts checkpoint placement from an empty tree in the same order.

For each constraint, the cache stores how many taxa from each side occur in each subtree. A split is illegal if it divides both sides of a constraint. NNI changes one internal split. Checking a candidate and updating the cache after acceptance each cost O(m) for m constraints. One of the four candidates looks like this.

```cpp
if (oa > ab + maxDelta + EPSILON && constraintContext.allow(lc->leftChild())) {
    maxDelta = oa - ab;
    newOutgroup = lc->leftChild();
}
if (newOutgroup) {
    constraintContext.before(newOutgroup);
    newOutgroup->nni();
    constraintContext.after(newOutgroup);
}
```

When constraints are active, each ordinary or extra tree passes the same check after insertion and after candidate NNI. Completed external guides also pass through this check. It verifies the full leaf set and a separating edge for every constraint. Restricted DP combines splits from admitted trees. Each edge of its reconstructed tree comes from that pool, so DP and traceback require no further filtering. Subsequent searches build their own count caches. A final independent check identifies a witness edge for every constraint. Invalid guide trees are not automatically repaired.

## Full ASTER-PS integration

The full patch changes the same four upstream files and adds `src/v3_trace.hpp` and four headers in `src/spr_dp`. The main entry points are `Procedure::subsampleProcedure2` and `heuristSearch`.

- [Divide and join](../divide/README.md) contributes one additional candidate per batch via `ada_divide::build<Procedure>`. Group connected components of overlapping constraints into individual blocks. Apply the same placement plugin and check partial trees after joining.
- [SPR-DP](../src/spr_dp/plugin.hpp) calls `spr_place()`. Each directed cut uses `DirectedSprMask` from [spr_mask.hpp](spr_mask.hpp). Starting at the original position, propagate conflict counts along the remaining tree. Subtract the old split's conflicts and add the new split's conflicts when crossing a node. Never select an illegal edge, but keep traversing beyond it. For n taxa and m constraints the mask costs O(nm) per cut and O(n²m) per round, excluding backend scoring.
- The DP maximizes total gain over legal, positive-gain moves with vertex-disjoint paths. After reconnecting the tree, check legality and require a strict improvement in the whole-tree score. The TwoStep backbone still uses filtered SPR44. Support annotation follows the upstream implementation.
- Each batch permits at most six NNI and SPR-DP rounds after restricted DP. Stop a batch on a round without strict improvement. Keep the best tree if a new batch fails to improve the historical maximum. By default there is no fixed batch limit.

## Input and runtime options

The UTF-8 TSV file contains `id<TAB>A<TAB>B` or `A<TAB>B` rows. Separate taxa within each side with commas. Use the names recognized by the backend after any `-a` mapping. Blank lines and comment lines are accepted. Unknown taxa, duplicates within a group, overlapping sides of a single group and duplicate IDs are errors.

```text
id	A	B
g1	sp1,sp2	sp3,sp4
```

The [bird constraints](../../benchmarks/birds48_22_58_v1/random.tsv) and [build and run example](../README.md) show a complete ASTRAL invocation. For CASTER and SISTER, supply the appropriate input format and use the same `--constraints` argument. Omitting that option or supplying only the header disables hard constraints. The integrated build still generates the extra tree and uses SPR-DP. `caster-dist` computes distances without a species-tree search.

| Integrated option | Behavior |
| --- | --- |
| `-r 8 -s 8` | Generate eight ordinary candidates in each batch, plus the extra candidate by default. |
| `--subsample-min 5000` | Use all gene trees for each candidate on the paper's inputs. Setting this to 1 permits disjoint slices for the ordinary trees if at least eight input elements are available. Whole-tree scores, candidate NNI and the extra tree still use all data. |
| `--no-divide` | Omit the additional candidate. |
| `--spr-single` | Keep only the best legal positive-gain move from the same bidirectional scan. |
| `--max-batches 1` | Run only the first batch, including post-DP optimization. |
| `--v3-log trace.tsv` | Record timings, scores, candidate counts and trees. Compare local and whole-tree gains in the appropriate backend units. |

## Source checks

The [historical receipt](../provenance/upstream_verification.json) records checksums and sizes for the versions used in the experiments. Its display label and paths follow the package layout. The [package receipt](../provenance/package_verification.json) records the current files. Both copies have English comments in `src/spr44.hpp` and `src/quadripartition_support_spr44.hpp` and English filter labels in `src/aster2.vcxproj.filters`. ASTER-PS uses an updated display name in `src/driver.cpp` and the `aster_ps` trace namespace there and in `src/v3_trace.hpp` and `src/optimization_algorithm.hpp`. Its combined patch includes these updates.

Run the following command from the `ASTER_PS` directory. Use fresh output paths to preserve the saved records. For a constraints-only working copy, add `--constraints-only`.

```powershell
python -B constrained_search\verify_upstream.py --upstream ..\aster2 --output provenance\recheck.json --patch provenance\recheck.patch
```

For the integrated build, 23 of the original 27 files must be byte-identical. Four existing files may contain the integration hooks and five new headers must be present. The constraints-only build permits no added files in `src`. Verification fails if an upstream file is missing, an unauthorized file changes, or a required plugin header is missing. Review the allowed changes in the patch to assess algorithmic correctness.
