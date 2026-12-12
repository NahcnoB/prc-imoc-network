# Environment and provenance

The original 9 December 2026 measurements used an Apple M1 Pro with 32 GiB of memory, as reported in the study. The compiler record gives Apple clang 21.0.0 (clang-2100.3.34.2), arm64-apple-darwin25.6.0. The CPU is also recorded in a separate same-day environment snapshot. The primary timing logs captured power and load at the beginning and end, without a per-block hardware inventory.

| Timing snapshot | Power | 1 min load | 5 min load | 15 min load |
| --- | --- | ---: | ---: | ---: |
| Before | AC | 187.32 | 156.69 | 93.10 |
| After | AC | 9.16 | 17.56 | 50.21 |

Background load varied. These system load averages do not give per-block CPU utilization. Only the original network campaign supplies Table S6. A separate historical timing repeat is excluded from Table S6 and reported only for the original P selections. Its 1, 5 and 15 minute load averages were 11.34, 7.82 and 26.42 before, and 12.60, 8.38 and 25.97 after. AC power was recorded at both snapshots. The repeat had a lower initial load. Neither campaign establishes uniform conditions throughout. The measurements describe this implementation, hardware, load and candidate set. Small differences may change in another environment.

One solver process ran at a time. Eigen parallelization was disabled. OMP_NUM_THREADS, OPENBLAS_NUM_THREADS, MKL_NUM_THREADS, VECLIB_MAXIMUM_THREADS and NUMEXPR_NUM_THREADS each equalled 1. The C++17 network build used

```text
-O3 -DNDEBUG -std=c++17 -DEIGEN_DONT_PARALLELIZE
-DNET_PAT=1 -DNET_NEWT=1 -DNET_WORK=1 -DNET_DENSE=1 -DNET_PROFILE=0
```

The recorded steady-clock interval covers integration, residual checks, native nodal recording and the common pipewise observer. Parsing, initialization, subsequent time alignment and file export are outside it. Timing-run output identity means that SHA-256 hashes for the native history, linear and quadratic samples, final field and pipe summaries agreed with the corresponding screening run. The timing driver discarded the temporary exports after comparison.

All eight C++ source/header files match the frozen network plan. The target compiles runner.cpp, gas.cpp and gas_io.cpp. The standalone gas_main.cpp is included for provenance and is outside this target. PRC uses pipe condensation and a dense junction solve. Compensated iMOC uses the coupled sparse solve. The 5 km runs have 11 and 107 global unknowns, respectively. The historical `yow` label identifies the compensated implementation in the source.

The supplied shell script isolates the original network build target and takes the header location from the environment. The adapted Python driver uses relative package inputs and a separate output tree, and omits system and process logging. The original driver and plan hashes are retained for identification. Rebuilding with the reported compiler and locally verified Eigen 3.4.0 headers produced the same executable SHA-256 as the recorded binary, `3f3b699cd728cfaa0f21bd14a6b339aad7b1a054a146fec609b50e6aefb5ba35`. The original plan did not separately pin Eigen, Python or NumPy versions. Executables are excluded from distribution. Different toolchains can yield other hashes.
