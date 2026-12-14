# Water comparisons and independent gas checks

Supplement to *A network formulation of the pressure-referenced implicit method of characteristics for water, natural gas and hydrogen transients*.

The files reproduce the water comparison in Table 5(c), the pressure reference checks in Section 4.2, the compressor analysis in Section 6.3, and the implicit method comparisons in Supplementary Section S5, Tables S6–S7 and Figure S1. The three tests use public networks and simulated trajectories. They contain no operating records from the field study.

## Reproduce the results

Run the following in this directory with Python 3.9 or newer and its standard library. The companion [Table S6 snapshot](https://github.com/NahcnoB/prc-imoc-network/tree/bb8c625f1e09227b7360ad718e551a73d5fa91e5/comparison-S6/Table_S6) should be at `../comparison-S6/Table_S6`. Alternatively, pass its path as the first argument. No connection to external services is needed after downloading the data.

~~~sh
python3 verify.py
~~~

The script checks file hashes and uses temporary directories for calculations. It reads 1,940 timing records for the 97 completed gas cases and 560 timing records for the 28 water conditions. It regenerates the water comparisons, the two gas reference checks, the compressor errors, 32 gas comparison rows, the pressure tolerance curves and the TikZ figure. The executable scripts use Python assertions, so run without optimization flags. Timings refer to the recorded runs. Repeating the simulations on another computer will produce different runtimes.

| Directory | Contents |
|---|---|
| [water](water/README.md) | Water solver, TNET3 input, reference histories, two valve ramps and paired timing records. Both methods eliminate pipe-interior variables. |
| [comparison](comparison/README.md) | Gas timing and tolerance selection, including the backward-Euler box scheme (Implicit FDM). |
| [ng](ng/README.md) | Natural-gas pressure series, event windows, inventories and sensitivity calculations. |
| [h2](h2/README.md) | Hydrogen pressure series, reference extrapolation and sensitivity calculations. |
| [rk4](rk4/METHODS_EN.md) | Independent finite-volume solver and six spatial resolutions for each gas. |
| [event](event/README.md) | Dense natural-gas reference samples and separation of time interpolation and numerical differences. |

## Rerun the numerical references

Use a C++17 compiler for the optional gas simulations. The following example runs both gases on the coarsest grid and writes results outside the archive. Repeat with 1250, 625, 312.5, 156.25 and 78.125 m in place of 2500 for finer solutions. Pass 0.5 instead of 1 at 156.25 m for the time-step test in both gases and at 78.125 m for the additional natural-gas test. On macOS, use an up-to-date compiler with the SDK headers available.

~~~sh
S6=../comparison-S6/Table_S6
mkdir -p ../new-gas-checks
c++ -std=c++17 -O3 rk4/independent.cpp -o ../new-gas-checks/independent
for gas in ng h2
do
  ../new-gas-checks/independent "$S6/inputs/$gas/k2" 2500 1 > "../new-gas-checks/$gas-2500.csv"
done
~~~

For the optional TNET3 calculations, see [water](water/README.md). The [original Table S6 instructions](https://github.com/NahcnoB/prc-imoc-network/blob/bb8c625f1e09227b7360ad718e551a73d5fa91e5/comparison-S6/Table_S6/README.md) describe the gas simulations and timing protocol. The archived pressure series also include Implicit FDM.

## Interpretation

The independent RK4 calculation and GasTranSim extrapolation use the same physical assumptions and boundary histories. Their RMS differences are 1.13 Pa in natural gas and 1.12 Pa in hydrogen. Changing the reference alone leaves the baseline selections unchanged. With tighter hydrogen pressure limits the selected time step changes. The original reference and interpolation allowances are added to the pressure errors for selection only. These fixed allowances isolate sensitivity to a change of reference.

The gas PRC implementation solves a reduced network system. Compensated iMOC and Implicit FDM solve their coupled systems. The time comparisons therefore include the linear solvers used. In the gas files, `yow` or `comp` denotes compensated iMOC, and `box` denotes Implicit FDM. The common trapezoidal mass diagnostic includes a quadrature difference for backward Euler.

## Licenses and attribution

* Copyright 2026 PRC-iMOC contributors. Original code is available under the [MIT license](LICENSE). Credit the PRC-iMOC contributors and this study when reusing author-generated numerical data and documentation, licensed under [CC BY 4.0](LICENSE-CC-BY-4.0.txt), and indicate any changes.
* The gas cases derive from the [GasTranSim.jl eight-node example](https://github.com/kaarthiksundar/GasTranSim.jl/tree/24101886a208932ec22a0630b64684e4a2aa51a9/examples/data/8-node), with common initial conditions, grid resampling and a pure hydrogen variant. See the [upstream MIT notice](GasTranSim-MIT-LICENSE.txt) and [Brodskyi, Gyrya and Zlotnik](https://doi.org/10.1016/j.apm.2024.115717).
* The water network is [PTSNet TNET3](https://github.com/gandresr/ptsnet/blob/0b5c562518372f45aa3248c58544da0cd23d3368/publication/networks/TNET3.inp), under the [upstream Unlicense](water/inputs/UPSTREAM_LICENSE.txt). See the [pinned provenance](water/inputs/manifest.json) and [Riaño-Briceño, Hodges and Sela](https://doi.org/10.1016/j.envsoft.2022.105554). The valve histories and numerical study here are the authors' own.
* The two comparison methods follow the conventional implicit formulation in [Koo (2022), Eq. (12)](https://doi.org/10.1016/j.jngse.2022.104665) and the backward-Euler box scheme in [Domschke, Kolb and Lang (2022)](https://doi.org/10.1007/s00186-021-00765-7). The implementations are independent. External dependencies, including Eigen and EPANET, remain subject to their own licenses.
