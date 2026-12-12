# Section 6.3 and Table S6 | 5 km gas network

Frozen addendum S6-20261212 for *A network formulation of the pressure-referenced implicit method of characteristics for water, natural gas and hydrogen transients*. This package supplies the optimized implementations and records used for Table S6. It stands alone. The earlier v1.1.0 archive describes different implementations and searches for Table S5.

## Regenerate the table

From this directory, use Python 3.8 or later with its standard library.

```sh
python3 reproduce.py
python3 reproduce.py --csv > regenerated.csv
```

The first command prints all eight rows with the precision of the paper. The second writes full numerical values, including pressure errors and counts. Each command checks SHA-256 digests, full campaign coverage, both CSV extracts, pressure and mass diagnostics, and agreement with the frozen `summary.csv`. The script recomputes the results from the recorded screening and timing data before checking the summary. It does not run simulations or measure time. For a separate integrity check, use `shasum -a 256 -c SHA256SUMS` or `sha256sum -c SHA256SUMS`.

In each pair the first entry is PRC and the second is compensated iMOC. A time ratio above one favours PRC. The median ratio and its quartiles use the 20 within-block ratios, with linear interpolation at sorted index (n−1)p, starting at zero. Each method's time column is its own median in ms per 24-hour simulation. Counts use strict inequality.

## Records and selection

* `screen.csv` gives all 68 candidates in the table search, including five failed endpoint residual checks. `timing.csv` gives 63 warm-up records (block −1) and 1,260 measured records (blocks 0–19). The order column retains positions in the full campaign, which accounts for gaps. `summary.csv` contains the eight selected comparisons.
* `records/screen.json` contains the full 114-case screen with relative commands and failure messages. `records/timing_records.json` contains the original 2,289 observations, including initialization and integration seconds. The full randomized blocks also included Implicit FDM (the backward-Euler box scheme) and a supplementary 1.25 km grid. Only k=2 (5 km) and methods `prc` and `yow` enter Table S6. The latter is compensated iMOC and uses the identifier `comp` in the CSV extracts. The full block size was 109 successful cases. The random seed was 2026120920.
* `records/pressures_ng.csv.gz` and `records/pressures_h2.csv.gz` give the 363,132 paired samples of linear and quadratic time alignment at nodes 2–5 for the 63 completed Table S6 candidates. `reference/` contains the numerical reference series. `reference_parameters.json` supplies wave speeds and the pre-existing reference sensitivity allowances. `records/pipes.csv` gives 315 individual pipe summaries.
* `records/provenance.json` preserves the original protocol, original file hashes and the mapping of byte-identical source, input and reference files. `SHA256SUMS` covers this distribution except the checksum list itself.

The network has eight nodes, five pipes and three compressors. The 5 km grid uses 4, 14, 2, 12 and 16 reaches. The `--dt` argument overrides the default in each input file with CFL × grid spacing / gas wave speed. The last step ends at 86,400 s. The candidate CFL values are 0.5, 0.75, 1, 1.25, 1.5, 2, 3, 4, 6, 8, 10, 12, 16, 24, 32, 48 and 64.

CFL1 fixes both nominal steps within each gas at CFL 1. Each other row selects each method's fastest measured median among successful candidates meeting the indicated criteria. The same blocks support selection and comparison. The result is conditional on this finite search.

1. **P** uses 1,441 sample times at 60 s intervals for nodes 2–5. For each norm, add the raw error against the reference, the stored reference allowance, and the norm of the linear versus quadratic interpolation difference. Divide by the pooled RMS excursion of reference pressures from their respective initial values. Require at most 0.5% RMS and 2% maximum. The kPa errors in the summary are raw.
2. **PM_G** adds a 0.1% limit to the maximum over native time levels of the absolute sum of signed cumulative pipe residuals, divided by total initial mass.
3. **PM_P** also limits every pipe's maximum absolute cumulative residual to 0.1% of its own initial mass.

The common diagnostic accumulates each pipe's mass change minus the time-trapezoidal integral of inlet minus outlet mass flow. Mass uses spatial trapezoidal quadrature. Summing before taking the absolute value allows cancellation across pipes. These residuals measure balance. Independent inventory prediction accuracy requires separate evidence. The original plan screened for pressure and recorded the residuals as diagnostics. Both mass conditions were applied subsequently to the same measurements.

## Timing sensitivity for the original P selections

A separate same-day timing repeat used the original P selections with no new search. Run `python3 reproduce.py --sensitivity` to display the results, optionally adding `--csv`. The repeat's raw timing extract in `records/sensitivity_P.csv` retains the source identifiers and the randomized positions within the wider 18-case blocks. For each of the four selected configurations it contains one warm-up and 20 measured times in seconds. `records/sensitivity_P.json` records the historical file hashes, random seed, environment snapshots and quartiles. The executable hash and all five numerical output hashes agreed with the primary screen for each included run.

| Gas | Fixed CFL pair | Table S6 P ratio [IQR] | Separate P repeat ratio [IQR] |
| --- | --- | --- | --- |
| NG | 3 / 12 | 2.441 [2.405, 2.487] | 2.470 [2.387, 2.496] |
| H2 | 3 / 48 | 0.618 [0.602, 0.634] | 0.610 [0.594, 0.621] |

The repeated ratios use compensated iMOC time divided by PRC time in each block. The initial system load was lower in this repeat. This check concerns only the two fixed P pairs and supplies no repeat estimate for PM_G or PM_P. Its observations are excluded from the Table S6 selection and aggregates.

## Build and optional fresh campaign

See [ENVIRONMENT.md](ENVIRONMENT.md) for the original compiler, optimization flags, hardware and timing conditions. The following optional steps require C++17, Eigen headers, Python with NumPy and a writable copy. The driver creates local files under `new_runs/` and uses temporary space for solver outputs. Work from a fresh copy. On macOS with Homebrew Eigen, for example, run

```sh
export EIGEN3_INCLUDE_DIR="$(brew --prefix eigen)/include/eigen3"
sh build.sh
python3 network_campaign.py plan
python3 network_campaign.py screen
python3 network_campaign.py timing
python3 reproduce.py --new-runs
```

Alternatively, point `EIGEN3_INCLUDE_DIR` to the directory containing `Eigen/Core` and set `CXX` if needed. The driver sets the thread limits and runs the full sequence serially. Every timing run must match its own screen's five output hashes before admission. A fresh build or execution environment can change numerical outcomes, timings, and selections. Fresh results are kept separate from the historical comparison. New local logs can contain local paths.

The package was checked by rebuilding the executable and regenerating the table from historical records. No new simulations or timing runs were performed in preparing this addendum. The reference histories and sensitivity constants are inputs. Their original refinement study is outside the scope of this addendum. The archive preserves maxima and hashes, omitting full internal solution fields and native pipe histories. The global residual percentage can be verified from its recorded peak in kg and initial mass. Reconstructing its entire time history requires a simulation with additional output.

See [LICENSE_SCOPE.md](LICENSE_SCOPE.md) for component licenses and upstream attribution.
