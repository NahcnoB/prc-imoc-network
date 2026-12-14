# Implicit FDM and compensated iMOC in the 5 km network

This calculation uses the [PRC-iMOC contributors’ archived comparison](https://github.com/NahcnoB/prc-imoc-network/tree/bb8c625f1e09227b7360ad718e551a73d5fa91e5/comparison-S6/Table_S6) for *A network formulation of the pressure-referenced implicit method of characteristics for water, natural gas and hydrogen transients*. It adds the Implicit FDM comparison and recalculates both comparisons under a second pressure criterion. All observations come from one recorded campaign. The script performs no simulations or timing runs.

## Reproduce

Download the [fixed snapshot](https://github.com/NahcnoB/prc-imoc-network/archive/bb8c625f1e09227b7360ad718e551a73d5fa91e5.zip) and extract it alongside this script. Use Python 3.8 or newer with its standard library.

```sh
python3 compare_implicit.py prc-imoc-network-bb8c625f1e09227b7360ad718e551a73d5fa91e5/comparison-S6/Table_S6 > regenerated.csv
```

Compare with `implicit_comparison.csv` using numeric precision of 12 significant digits. The script checks file digests, binary and protocol identifiers, successful candidates, block membership, output identity flags, pressure normalization and allowances. It verifies all eight original compensated iMOC selections against `summary.csv` after calculating the results. The Implicit FDM pressure norms and peak mass diagnostics come from `records/screen.json`. The original Table S6 extracts of individual pressure samples cover only PRC and compensated iMOC. The accompanying ng and h2 directories include Implicit FDM as well.

## Interpret the CSV

Each row compares PRC with the named method. The 32 rows cover two methods, two pressure rules, two gases and four conditions. The `comp_` columns give values for the comparator. The `ng` and `h2` codes identify natural gas and hydrogen.

* **CFL1** sets each nominal Courant number to one, independently of the error rule. The two entries for each pair are therefore identical.
* **P** requires RMS and maximum pressure errors of at most 0.5% and 2% of the pooled RMS reference excursion from the initial pressures at nodes 2–5. The 1,441 sample times are 60 s apart. The raw rule uses the measured differences from the reference under linear alignment. The guarded rule adds the corresponding reference sensitivity and the difference between linear and quadratic time alignment in each norm. Both rules use the same raw kPa values.
* **PM_G** adds a 0.1% bound on the peak absolute cumulative global mass residual relative to initial mass. **PM_P** also applies that bound to each pipe individually. Both filters were applied retrospectively. The common diagnostic integrates net flow by the trapezoidal rule. Implicit FDM uses the backward-Euler box scheme, whose own mass balance uses end-of-step flows.
* For each gas and solver, the search uses the same 17 CFL values on the 5 km grid. Five of 102 runs failed the residual check. Each selection uses the eligible candidate with the lowest median integration time. Equal thresholds allow different attained errors. The finer grid and separate timing repeat are excluded.
* Times in milliseconds include integration, nodal pressure recording and the mass diagnostic over 24 simulated hours. They exclude setup, output alignment and file writing. The warm-up is discarded. Within each of 20 randomized blocks, divide comparator time by PRC time. The median and quartiles of these ratios use linear interpolation at zero-based rank 19p for quantile p. Values above one favour PRC. The same blocks determine the selections and ratios.

## Reuse

Copyright 2026 PRC-iMOC contributors. The script is under the [MIT license](../LICENSE). This document and the derived CSV are under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The [original terms and attribution](https://github.com/NahcnoB/prc-imoc-network/blob/bb8c625f1e09227b7360ad718e551a73d5fa91e5/comparison-S6/Table_S6/LICENSE_SCOPE.md) apply to the source materials.

## Pressure-tolerance curves in Supplementary Fig. S1

Run `python3 pressure_curve.py prc-imoc-network-bb8c625f1e09227b7360ad718e551a73d5fa91e5/comparison-S6/Table_S6 regenerated` in the same directory as the first script. It generates the following files using the standard library.

* `curve_steps.csv` gives the exact breakpoints in percent. The selected run is valid from the indicated threshold up to but excluding the next threshold for the same fluid, rule and method. The final segment includes 0.50%. Thresholds are calculated at full precision before plotting. A blank interval before the first point indicates an empty eligible set.
* `curve_points.csv` samples the same functions at 0.005 percentage-point increments, including the 0.30% and 0.50% comparisons. Empty fields indicate unavailable selections. The optional paired ratio compares the selected run with PRC at the same threshold, within timing blocks. Use this column in the points file to compare methods because a change in PRC alone need not generate a breakpoint in the other curves.
* `figure_S1.tex` defines `\CostCurveFigure` for a LaTeX document using TikZ. The vector figure uses absolute median integration times on a logarithmic axis. No wall-clock times were interpolated.
* The printed alignment check uses the selected natural-gas PRC and compensated iMOC runs at 0.50% RMS with allowances. Both are compared at the same 1,441 times and four nodes against the same reference. Each maximum is taken independently over all 5,764 differences. Evaluating those two runs using quadratic output alignment leaves their CFL values unchanged. This differs from selecting candidates again using raw errors.

For each solver, both mass limits stay at 0.10%. A candidate enters at max(RMS error, maximum error / 4) using either the raw or the adjusted percentage errors. Among the candidates eligible at any given limit, the minimum refers to the lowest median time over 20 blocks on the common finite grid. The additional tolerance sweep is a retrospective sensitivity analysis, not an independent timing experiment. The new script and generated tables and figure follow the respective code and data terms above.
