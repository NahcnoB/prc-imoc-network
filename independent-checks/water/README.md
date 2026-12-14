# TNET3 water network: PRC and compensated iMOC

This synthetic water test uses a separate implementation and timing campaign from the earlier comparison with explicit MOC. Compare absolute runtimes within the same campaign.

## Reproduction

1. Run `python3 replay.py` in this directory with Python 3.9 or later. This verifies the archived data and regenerates the tabulated results in a temporary directory. No network or external libraries are used.
2. To run new numerical simulations, use a clean working copy with C++17, make, Eigen 3.4 and EPANET 2.2. Run the following in this directory, changing the include path and library extension for your platform.

~~~sh
    python3 -m zipfile -e records.zip .
    sh scripts/bootstrap_epanet.sh
    export V50_EPANET_LIBRARY="$PWD/.deps/epanet-2.2/lib/libepanet2.dylib"
    export EIGEN_DIR=/opt/homebrew/include/eigen3
    sh solver/build.sh
    python3 solver/control_water.py
    WATER_OUT=fresh_results python3 run.py
    WATER_OUT=fresh_results python3 crosscheck.py
~~~

On Linux, substitute libepanet2.so. The bootstrap script obtains the upstream reference EPANET toolkit at v2.2, commit 4d8d82ddc260fce216af9321fc3d9a4646ac6827. A pre-existing EPANET library can be used instead. The frozen histories are sufficient to score new simulations. To regenerate both aligned MOC resolutions and compare with the original histories, run WATER_OUT=reference_check python3 run.py reference with the same solver and dependencies. Never run with default output in the evidence folder as the recorded runs already exist. The frozen repeat trajectories use exact deduplication. Every timing repeat's native head file was checked byte for byte against the matching preliminary trajectory. The 560 individual hashes are in results/repeat_hashes.csv. Each run retains its own timing.csv. Solver details and a separate characteristic-residual check appear in solver/README.md and solver/control_water.log.

## Numerical protocol

- TNET3 input and provenance are in inputs/. EPANET 2.2 with steady_t0 performed the hydraulic initialization without a time advance, using the original hydraulic tolerances. All runs used the same wave speeds, 2,507 reaches, pressure-dependent demands, pumps, valves and fixed tank heads. The retained initial drift was not subtracted. Across 14 unforced 20 s control runs, the maximum all-grid drift was 0.2652 mm (limit 1 mm).
- During each 20 s transient, normalized V179 conductance decreased from 1 to 0.5 over either 5 or 0.5 s starting at t = 1 s. The profile is 1 – 0.5(10x³ – 15x⁴ + 6x⁵), x clamped to [0,1] over the ramp. There is no cavity model in this single-phase comparison.
- Both methods use maximum CFL 1, 2, 4, 8, 16, 32 and 64. Nominal time step equals maximum CFL times 0.011461894363375785 s. A shorter final step lands at 20 s. The event and grid remain fixed. Local CFL values vary with the pipe.
- The five probes are J30, J16, J20, J45 and J90. The reference is explicit grid-aligned MOC with 19,720 reaches and 0.0019103157272292977 s nominal step. The coarser 9,860-reach reference produced the same pass/fail classification for all 28 candidates. Reference files from the original study are checked against the archived SHA-256 digests.
- At each probe the RMS head difference and absolute differences of the maximum and minimum heads must each be ≤ max(0.01 m, r × maximum absolute excursion of the local reference head), r = 2% for 5 s and 5% for 0.5 s. RMS uses both linearly reconstructed records on the original fixed 0.001432736795421973 s grid including 20 s. Extrema use each run's own computational times. The optional largest pointwise difference in results/probes.csv is a diagnostic, not an additional acceptance test.
- Tests ran on Apple M2 Ultra, 192 GiB, macOS 26.6.2, Apple clang 21.0.0, SDK 26.5, C++17 -O2 -DNDEBUG -DEIGEN_DONT_PARALLELIZE, one thread. Timing includes constructor, integration, native five-probe storage and a common all-grid pressure scan. EPANET import, initial state export, disk output and scoring are excluded. An initial screening run and one further warmup per configuration precede 20 paired blocks for each method, step and event. Event-step pairs are shuffled per block, reversing method order in alternating blocks. All runs are sequential. The selected setting minimizes the median inclusive time within the tested acceptable set. Speedup is the median of paired compensated iMOC / PRC time ratios with inclusive, linearly interpolated quartiles.
- Both methods use exact pipewise elimination and the same symbolic sparse LU reuse. PRC reuses its pressure factors when coefficients are unchanged and recovers flow using an analytic signed quadratic root. Compensated iMOC recomputes the tridiagonal flow Jacobian because friction varies with flow. The timing advantage depends on implementation. In an earlier preliminary build with uncached pressure factors and a costlier quadratic inversion the ratio was approximately 0.85. This engineering pilot is distinct from the common optimized benchmark. The final PRC implementation reproduces all historical accept/reject decisions. Normalized worst-error fractions differ from their earlier values by at most 3.45e−10.

## Results

Both methods selected the same time step within each event. They failed the next tested maximum CFL, respectively 32 and 4. The fixed-grid, fixed-time comparison and the minimum cost meeting the stated head criteria therefore coincide for this grid and the tested steps. Do not count the duplicated rows in comparison.csv as additional experiments.

| Valve ramp | Max CFL | Nominal step (s) | PRC (ms) | Compensated iMOC (ms) | Median paired ratio [IQR] |
|---|---:|---:|---:|---:|---:|
| 5 s | 16 | 0.18339 | 22.17 | 25.52 | 1.151 [1.149, 1.155] |
| 0.5 s | 2 | 0.022924 | 166.96 | 193.62 | 1.159 [1.155, 1.164] |

PRC took less time in each of the 20 matched blocks for each event. Five-probe pooled RMS head differences (PRC / compensated iMOC) were 5.952 / 5.948 mm and 17.276 / 17.329 mm. J16 gave the highest ratio to the tolerance. The limiting metric was RMS for 5 s (6.746 / 6.648 mm against 17.169 mm) and the minimum-head error for 0.5 s (37.784 / 38.015 mm against 60.612 mm). These are comparisons with a refined numerical solution. The matched thresholds do not impose identical realized errors.

See `expected/` for the primary results. The complete replay inputs are in `records.zip`. The pilot directory includes the prior PRC source and its separate ten-block comparison. Do not pool those times with the twenty-block comparison. Four repeats on a MacBook replicated the selected Studio head records exactly at the stored precision. MacBook timings are excluded. The numerical control tests and the paired time comparison use distinct run sets.

## Attribution

Author-written code is covered by ../LICENSE (MIT). Author-generated data and notes use ../LICENSE-CC-BY-4.0.txt. TNET3 provenance and the upstream Unlicense are retained under inputs/. EPANET and Eigen are separate dependencies. No local binaries are bundled.

