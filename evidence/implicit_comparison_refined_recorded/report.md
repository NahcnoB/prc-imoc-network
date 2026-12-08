# Refined implicit comparison: post-hoc candidate-resolution sensitivity

Original campaign and all solver sources are preserved. Eight symmetric bracket searches were predeclared, with a relative width target of 1%, at most 12 bisections and selection by largest verified pass. Screening cost was never used for selection. There were 56 screened configurations and no observed pass/fail ordering reversal. Fourteen distinct refined/original selections were fixed before 20 randomized complete blocks, totaling 280 measurements plus 14 warm-ups. All pressure histories and pipe diagnostics match screening byte for byte.

| Fluid | Criterion | PRC / FDM selected dt (s) | FDM/PRC paired median [IQR] | Terminal worst-pipe inventory error %, PRC / FDM |
|---|---|---:|---:|---:|
| NG | global | 30.9375 / 119.375 | 0.821142 [0.797224, 0.826443] | 0.01632 / 0.09294 |
| NG | pipewise | 18.25 / 36.875 | 1.298835 [1.287578, 1.331198] | 0.02157 / 0.04554 |
| H2 | global | 9.75 / 61.5 | 0.464744 [0.458020, 0.473052] | 0.01791 / 0.01695 |
| H2 | pipewise | 6 / 25.5 | 0.649595 [0.638591, 0.657417] | 0.01466 / 0.01443 |

The original selections retimed in the same session give 1.07589/2.27214 (NG G/P) and 0.83740/0.99710 (H2 G/P), close to the original campaign. The refined search alters rankings. The original PRC spatial equations and both hydraulic solvers are unchanged; the smaller condensed PRC solve does not by itself determine the overall cost when the allowed step differs.

Native BE maximum cumulative per-pipe residual over all new Implicit FDM screenings: **2.83613e-09 kg**. It must not be confused with the common trapezoidal-flux residual used as an acceptance criterion.

Terminal EOS inventory is computed separately against the archived 1-km resampled fine-reference field at 24 h. It is not a full-time reference. Native initial quadrature mismatch is retained; reference refinement and export quadrature are recorded in `terminal_inventory_summary.json` and `report_metrics.json`. Neither terminal errors nor their apparent rankings were used to choose candidates.

## Files for integration

- `main_table5c_rows.tex`: replacement four rows only.
- `main_insert.tex`: proposed main-text comparison paragraph.
- `sm_insert.tex`: two proposed supplementary subsections and two tables, preserving the initial campaign.
- `response_insert.tex`: additional response to R4.5.
- `figures/r1-implicit-comparison-cost-refined.pdf` / `.png`: paired ratios with original selections retimed in the same session.
- `terminal_inventory_pipes.csv`: per-pipe terminal and initial errors, reference and export indicators.
- `terminal_inventory_selection.csv`: whole-network and worst-pipe terminal measures.

## Reproduction

Python 3 with NumPy and Matplotlib; the numerical comparison uses C++17/Eigen. From `experiments/implicit_comparison_refined`, stages are `campaign.py prepare`, `screen`, `prepare-timing`, `timing`, `analyze`, followed by `inventory_terminal.py` and `report.py`. The preserved dated evidence directory refuses completed-plan/run overwrites. A fresh reproduction should use a new evidence root. `build.sh` rebuilds the unmodified driver; the recorded campaign used the exact existing compiled binary to preserve compiler identity. Sources, inputs, references, script and executable hashes are in the plan and execution manifest. Timing must run after competing numerical work stops.

## Interpretation

The corrected comparison supports condition-dependent efficiency: PRC is faster for NG under the stricter pipewise consistency criterion, while Implicit FDM is faster in the other three refined selections. The result concerns the specified mesh, models, error criteria and implementations. It does not establish a universal optimum or general superiority of either method. The common criterion includes temporal quadrature error for Implicit FDM even when its native backward-Euler balance is satisfied.
