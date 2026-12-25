# Simulation code for ASTER-PS

Run commands from the package root with Python 3.10 or later. Keep Python assertions enabled. All pure Python checks below are read-only. The Newick, split and restricted-DP functions used by the original experiment are packaged together in `benchmarks/paper_20261220/audit/tree_ops.py`.

## Check the archived results without compiling

```powershell
python -B benchmarks/paper_20261220/data/verify_data.py
python -B benchmarks/paper_20261220/groups/make_groups.py
python -B benchmarks/simulation/input_check.py
python -B benchmarks/simulation/constraints_support/support.py
python -B benchmarks/simulation/constraints_support/verify_distances.py
python -B benchmarks/simulation/sim_results.py
```

- **Table 1.** Check six SimPhy archives, input hashes, paired species trees, every gene-tree distance, mean nRF, sample standard deviation, inclusive percentiles and quartet-score normalization. To recompute all six truth scores from the gene trees, use the native `--scores` option below.
- **Table 2.** Regenerate both sets of five constraints per taxon count from the stored seeds. Check the sampled taxa, witness splits and every gene tree. An independent four-point test compares the quartet counts.
- **Table 3.** Use the raw tree from each of T0 through T7 and D. Count unrooted splits once per condition before candidate NNI. Compare the resulting 18 rows to the full-input columns of `insertion_only.tsv`. A macro split has at least 20% of taxa on each side.
- **Table 4.** Starting from the same 8+1 restricted-DP tree, compare one best move and a compatible set of moves. Recompute the restricted optimum from tripartition weights and check both trajectories, including the final no-gain round.
- **Table 5.** Check the four serial runs of the 200-taxon, Ne 1,000,000 data against the archived scores, output trees, reference and random constraints. The optional command `python -B benchmarks/simulation/cross_score.py` uses NumPy to recount quartets from the species tree, the final topologies and all 1,000 gene trees.

## Compile and replay on Windows

Point `$bin` to a complete local WinLibs GCC 15 bin directory. The build helpers use static linkage, verify runtime dependencies and check compiler flags for both algorithms. No compiler or executable is required for the read-only checks.

```powershell
$bin = $env:WINLIBS_BIN
python -B ASTER_PS/build.py astral --compiler-bin $bin --extra ../benchmarks/simulation/first8.cpp --extra ../benchmarks/simulation/replay.cpp
python -B benchmarks/simulation/original.py --compiler-bin $bin
python -B benchmarks/simulation/sim_spr/build_probe.py --compiler-bin $bin
python -B benchmarks/simulation/input_check.py --scores
python -B benchmarks/simulation/stages.py --dataset s0200_ne1000000 --arm free --index 0
python -B benchmarks/simulation/pool.py --dataset s0200_ne1000000
```

The first probe can rebuild a single ordinary candidate with its original traversal order, or score two supplied Newick trees. The pool probe reuses the frozen tree order and tripartition weights before solving the restricted DP for 8 and 9 candidates. The combination and single-move runs below start at the nine-candidate DP result.

```powershell
foreach ($arm in @('free','true','random')) {
    python -B benchmarks/simulation/sim_spr/run.py --dataset s0200_ne1000000 --arm $arm --mode both --threads 4 --limit 6 --label rerun
    if ($LASTEXITCODE -ne 0) { throw "SPR replay failed" }
}
python -B benchmarks/simulation/serial.py --keys s0200_ne1000000 --threads 8 --tag rerun5000
```

Use new labels and tags for fresh runs. Serial runs process the original ASTER2 first, then ASTER-PS without constraints, with reference groups, and with random groups. Their native times exclude verification. New compilation and execution times depend on the host.

## Simulation provenance

The six archives and their normalized trees are already included. To repeat a simulation in the original environment, provide external SimPhy 1.0.2 Linux i386 and v86 assets as specified in `benchmarks/paper_20261220/data/generate.py`, plus Node.js. The simulator command, seed and checksums appear in each dataset manifest. The optional generator takes `--cache` and `--dest` paths and accepts one or more dataset names after `--only`. Use a new destination. The conversion step in `data/import_simphy.py` checks one copy per species and retains the unmodified branch lengths.

The package retains the research code for scoring, candidate generation, DP replay, constraint checks and SPR comparison. Its wrappers use package-relative paths, separate archived results from fresh runs, and replace the original desktop-specific scheduling and HTML rendering with read-only checks.
