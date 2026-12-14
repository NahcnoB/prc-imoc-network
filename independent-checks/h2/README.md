# Hydrogen reference sensitivity | Section 4.2 and Supplementary Section S5

Numerical verification for *A network formulation of the pressure-referenced implicit method of characteristics for water, natural gas and hydrogen transients*. This archive re-evaluates pressure differences and selects among recorded runs. It does not launch a simulation or collect new timings. Only numerical results for the public eight-node hydrogen test are included.

From this directory run

    python3 reproduce.py

Python 3.8+ and the standard library suffice. No network connection or companion archive is needed. The script verifies input hashes, recalculates the original pressure criteria for all 48 completed 5 km candidates, and repeats the analysis with two alternative pressure histories.

## Expected results

- For 250 m PRC at 1.25 s, the RMS pressure discrepancy is 220.42 Pa against the original fine GasTranSim history and 12.57 Pa against its pointwise extrapolation. An independent staggered-grid RK4 calculation gives 12.00 Pa.
- For compensated iMOC at 5 km and CFL 12, the maximum pressure difference including allowances falls from 1.253% to 1.191% with the extrapolation. This crosses the 1.20% limit. At 0.30% RMS and 1.20% maximum, the selected iMOC CFL increases from 4 to 12 and its median integration time falls from 169.2 to 60.8 ms. PRC remains at 62.7 ms. At 0.50% and 2.00%, all three methods retain the original selections.
- These are numerical sensitivity checks. The extrapolated series and RK4 share the same physical assumptions. Neither supplies a measured pressure or an exact solution.

## Data and calculation

`pressures_pa.csv.gz` contains nodes 2–5 every 60 s from 0 through 86,400 s. For the GasTranSim series G125, G0625 and G03125 (coarse c, medium m and fine f), the time steps are 0.125, 0.0625 and 0.03125 s with corresponding spatial refinement. Compute q = log2[RMS(c−m)/RMS(m−f)] = 1.00403625, then use f + (f−m)/(2^q−1) at each time and node, retaining the unrounded q. PRC250 and RK4 contain the fine PRC and the independent 78.125 m RK4 solutions. The additional RK4 solver and its refinement checks are in [rk4](../rk4/METHODS_EN.md).

Columns beginning h2_ contain linearly aligned pressures from the 5 km campaign. The suffix _dQ identifies the signed pressure difference between linear and quadratic output alignment. For each norm, add its alignment difference norm and the stored reference allowance to the raw pressure difference norm. Divide by the pooled RMS excursion of f from its initial values at each node. The denominator and all allowances stay fixed to isolate the change in reference pressures.

`records.json` retains nominal CFL, step size, both mass diagnostics, archived pressure criteria, failure messages and 20 matched integration times per completed candidate. The PM_P test applies the two pressure limits and 0.1% limits on both global and pipewise cumulative mass residuals. The fastest passing median integration time wins separately for PRC, compensated iMOC (yow) and Implicit FDM (box). Time ratios use medians of within-block ratios. Of 51 candidates, three PRC runs failed the original endpoint residual check. They remain excluded. `source_sha256.json` records hashes of the source files before filtering, including the quadratic series (_Q).

## Provenance

The [Table S6 records](https://github.com/NahcnoB/prc-imoc-network/tree/bb8c625f1e09227b7360ad718e551a73d5fa91e5/comparison-S6/Table_S6) supply the screening data, timings, allowances and finest reference. The other columns come from the authors' gas-network refinement, screening and independent RK4 calculations on the same hydrogen test. Results here are author-generated derivatives of the [GasTranSim example](https://github.com/kaarthiksundar/GasTranSim.jl/tree/24101886a208932ec22a0630b64684e4a2aa51a9/examples/data/8-node). The source study is [Applied Mathematical Modelling, 115717](https://doi.org/10.1016/j.apm.2024.115717).

See [licenses and attribution](../README.md#licenses-and-attribution) for the source and reuse terms.
