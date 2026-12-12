# Computational cost of network PRC and compensated iMOC

Section 6.3 and Supplementary Tables S5–S6 of *A network formulation of the pressure-referenced implicit method of characteristics for water, natural gas and hydrogen transients*.

The [Table S6 package](Table_S6/README.md) contains the optimized implementations, gas network inputs, reference pressures and recorded measurements. The [comparison](comparison/README.md) separates the cost per step from the number of steps needed for each 24-hour simulation. The [original archive](https://doi.org/10.5281/zenodo.24965993) documents Table S5. This directory adds the later records and leaves that version unchanged.

## Reproduce the published calculations from existing records

Run these commands from this directory with Python 3.8 or newer. Only the standard library is needed.

~~~sh
(cd Table_S6 && python3 reproduce.py)
(cd Table_S6 && python3 reproduce.py --sensitivity)
python3 comparison/step_cost.py
~~~

* [Full-precision results](Table_S6/summary.csv) give compensated iMOC time divided by PRC time, paired within blocks. Ratios above one favour PRC. Each method can reach a different pressure error under common limits.
* [Screening](Table_S6/screen.csv) and [timing](Table_S6/timing.csv) cover both gases, 17 nominal Courant numbers and two methods. Five of 68 candidates stopped at the residual check. Selection and reported ratios use the same 20 measured blocks for completed candidates. The separate timing repeat covers only the two pressure-only pairs.
* [Build and environment notes](Table_S6/ENVIRONMENT.md) and the [run instructions](Table_S6/README.md) describe how to collect new measurements. Their absolute times will depend on the machine and build.

## Reuse

The PRC-iMOC contributors release their code under [MIT](Table_S6/LICENSE) and their numerical data and documentation under [CC BY 4.0](Table_S6/LICENSE-CC-BY-4.0.txt), including the comparison scripts and records. See [third-party terms and attribution](Table_S6/LICENSE_SCOPE.md). The directory contains only public benchmark material and derived numerical results.
