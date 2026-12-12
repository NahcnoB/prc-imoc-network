# Component licenses

* Author-developed C++, Python and shell code is distributed under the MIT license in `LICENSE`, copyright 2026 PRC-iMOC contributors.
* Author-generated numerical results, reference series, tables, manifests and documentation are distributed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). See `LICENSE-CC-BY-4.0.txt`. Credit the PRC-iMOC contributors, the associated study and this Table S6 addendum, retain license and source information, and indicate changes.
* The network inputs under `inputs/` derive from [GasTranSim.jl, examples/data/8-node, commit 24101886](https://github.com/kaarthiksundar/GasTranSim.jl/tree/24101886a208932ec22a0630b64684e4a2aa51a9/examples/data/8-node). The upstream MIT notice is preserved verbatim in `third_party/GasTranSim-MIT-LICENSE.txt`. The conversion uses shared initial conditions, profiles linear in squared pressure, grid resampling and a separate pure-hydrogen variant. See the [benchmark study](https://doi.org/10.1016/j.apm.2024.115717).
* Eigen, Python, NumPy and compilers are external dependencies. Their respective licenses remain applicable.
