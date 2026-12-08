# PRC-iMOC network reproduction package — v1.1.0

Version 1.1.0 combines the published v1.0.0 package with the refined Implicit FDM and Yow iMOC comparisons and a complete public technical reference. The assigned version DOI is **10.5281/zenodo.24965993**; its record becomes resolvable upon publication. See RELEASE_STATUS.json for release provenance. The unchanged previous release is [v1.0.0](https://doi.org/10.5281/zenodo.24941359).

Start with [docs/TECHNICAL_DETAILS.md](docs/TECHNICAL_DETAILS.md), [docs/RESULTS_MAP.md](docs/RESULTS_MAP.md), [docs/REPRODUCTION_SCOPE.md](docs/REPRODUCTION_SCOPE.md), and [WORKFLOWS.md](WORKFLOWS.md). Exact public inputs and full detailed numerical tables remain available here; the journal supplement is a concise overview. SCADA/field-network data and digitized observations are excluded as described in the scope file.

For a fresh build run `python3 scripts/build.py -j 3`, then build the two added comparison runners with `sh experiments/implicit_comparison_refined/build.sh` and `sh experiments/yow_comparison_20261208/build.sh`. The existing smoke scripts remain applicable. This audit is recorded separately from the historical full numerical campaigns.

## Preserved base-package guide

# PRC-iMOC pipe-network research software

Reproducibility package for **A network formulation of the pressure-referenced implicit method of characteristics for water, natural gas and hydrogen transients**. It contains author-developed numerical implementations, public/synthetic inputs, constitutive tables, reference solvers, analysis and timing workflows. It preserves distinct source versions used for the original water/public-gas studies and the nonlinear PC-PRC studies; they are not silently merged.

Version **1.0.0**. Archive DOI: **[10.5281/zenodo.24941359](https://doi.org/10.5281/zenodo.24941359)**. Source repository: https://github.com/NahcnoB/prc-imoc-network.

## Quick start

Requirements: a C++17 compiler, Eigen >=3.3, Python >=3.10. The core build and smoke driver need only Python's standard library; analysis/reference solvers additionally use NumPy, SciPy and Matplotlib. Install dependencies with your package manager; on Ubuntu: `sudo apt-get install g++ libeigen3-dev python3-pip`. On macOS use a C++ toolchain and an Eigen installation. Set `CXX` or `EIGEN3_INCLUDE_DIR` if necessary.

```sh
python3 -m pip install -r requirements.txt
python3 scripts/verify_package.py
python3 scripts/build.py -j 3
python3 scripts/smoke.py
python3 scripts/workflow_smoke.py
```

The smoke driver refuses an existing `verification/smoke` directory. Use a fresh checkout/copy for an independent replay. Outputs stay inside the copy. An optional EPANET-toolkit check returns skip code 77 if the separately installed library is unavailable; this is not counted as a pass. The other water and turbine tests create synthetic inputs internally and do not require EPANET.

Local clean-scratch evidence is in `verification/local_build_record.json` and `verification/local_smoke_summary.json`: 34 executables built, 55 functional checks passed and one external-EPANET check skipped. No full campaign or timing rerun is claimed by these smoke results. Standalone workflow checks additionally rebuild the source-free reproduction, verify composition source guards and build/run registered-grid friction controls. `verification/local_workflow_summary.json` records this dependency audit; it does not replace full refinement campaigns. Ubuntu CI is supplied in `.github/workflows/reproduction.yml`; its presence alone does not establish a successful Linux run.

## Implementations and source identity

| Directory | Scope |
|---|---|
| `core/include`, `core/src`, `core/tests` | Original water PRC/MOC, network condensation, steady initialization, EPANET/V50 I/O, pumps/valves, turbine/rotor and auxiliary methods; tests also cover capabilities not claimed as validated by this paper. |
| `experiments/pc_network/solver` | Frozen nonlinear real-gas PRC/PC-PRC implementation and species baseline used in R1 controls. |
| `experiments/pc_realgas_network_nodal_20261015` | Source-free real-gas star/loop refinement and independent reference implementation. |
| `experiments/public_gas_mass_audit/source` | Frozen public fixed-composition PRC/MOC implementation; separate from the PC kernel. |
| `experiments/implicit_comparison` | Author implementation of published backward-Euler box equations; not the source authors' software. |
| `experiments/composition_diffusion` | Shared hydraulic kernel plus conservative transport diagnostic variants; generator shows exactly what changes. |
| `experiments/periodic_wave_cost` | Original four-method nonlinear-wave solver, spectral references, 95-candidate error screen and complete seven-block cost records. |
| `experiments/friction_*` | Reversing, smooth-source, travelling and positive-flow controls, with diagnostic changes and source hashes. |
| `evidence/theory/check_algebra.py` | Independent finite-dimensional algebra/energy/storage checks; does not replace a proof. |

`ALLOWLIST_SOURCE_MANIFEST.json` identifies source origin and byte-identical versus packaging-only changes. `MANIFEST.json` lists every distributed file hash. The portable build compiles numerical sources unchanged. It uses common `-O2 -DNDEBUG -std=c++17 -DEIGEN_DONT_PARALLELIZE` flags; historical timing results used their separately recorded configurations. Fresh costs must be compared within the same new run.

## Reproduction coverage

See [WORKFLOWS.md](WORKFLOWS.md) for exact commands, expected outputs, reference definitions and timing seeds. `RESULTS_MAP.csv` maps evidence families to runnable workflows. Summary records are included, but expensive raw trajectories are regenerated rather than bundled.

Included are the full numerical algorithms and the public/synthetic inputs needed for water tests, NG/H2 star/loop controls, pipewise mass audits, composition controls and public-network implicit comparison. The public gas reference minute samples are bundled. Fixed-temperature nonlinear EOS tables are bundled with composition, temperature, interpolation and source metadata. `scripts/generate_eos.py` can generate fresh tables using separately installed CoolProp; version changes may alter output, so archived bytes remain the comparison authority.

The following are intentionally not distributed:

- SCADA observations, field-network geometry/operating inputs or field-derived trajectories. This is a release-scope decision, not a claim that a legal confidentiality restriction has been established. Contact the corresponding author, Bonchan Koo, for the applicable access arrangement.
- Reviewer reports, editorial correspondence, submitted-paper PDFs, personal files, credentials or Git history.
- The Çatalan source-paper PDF and digitized plotted curves. Author extraction scripts, source DOI, SHA-pinned page/drawing choices and scalar geometry are supplied under `experiments/catalan_external`; see its README. This part requires a lawful source-document copy and is not independently runnable from the package alone.

This package therefore does not claim full independent reproduction of field measurements or observational pressure comparisons without their external sources. It enables the numerical methods and numerical evidence to be inspected and rerun without those private inputs.

## Interpretation

Convergence tests report separate nodal pressure/flow norms, references and refinement paths; they do not imply a global nonlinear theorem. Pipewise physical mass, modified algebraic balances and transported-species inventory are distinct diagnostics. Smoke tolerances test arithmetic/implementation consistency, not experimental uncertainty. A passing functional check does not demonstrate a convergence order or a speedup. Numerical models use the stated physical assumptions; refinement cannot establish omitted-physics accuracy.

## License and citation

Author code is MIT-licensed (`LICENSE`). Author-generated numerical data and documentation are CC BY 4.0 (`LICENSE-CC-BY-4.0.txt`). External materials retain their original terms and attribution; see [LICENSE_SCOPE.md](LICENSE_SCOPE.md) and [THIRD_PARTY.md](THIRD_PARTY.md). No external code library is vendored. Paper author metadata is in `CITATION.cff`; software-contribution copyright is not inferred from paper-author order.
