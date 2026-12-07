# PRC network synthetic reproduction candidate

Reproduction staging candidate, prepared 2026-12-07. **Not a public release. Licensing and third-party rights review are pending.** No release tag or DOI has been issued. Author contact name: Bonchan Koo.

## Scope

This package exercises the frozen research PC-PRC solver with two synthetic network topologies. It contains eight unchanged solver source/header files, the existing star/loop harness with metadata-only adaptations, and its read-only mass-balance observer. Solver hashes are checked against the frozen baseline during export. The observer does not change solver state, coefficients or property stages.

The input is generated locally: `rho(p) = p / c^2`, `c = 400 m/s`, tabulated from 1 to 10 MPa. Density varies linearly with pressure; wave speed and susceptibility are constant. No external EOS data or material-property package is used. The inherited `--fluid ng` flag selects a harness branch and stored compatibility metadata; these runs are **synthetic**, not a calibrated natural-gas or hydrogen model. The temperature and molar mass inherited from the harness do not supply the synthetic table's constitutive law.

The star has 4 nodes/3 pipes; the loop has 6 nodes/6 pipes. All pipes start at 5 MPa and zero mass flow, Darcy friction and gravity are zero, and B0 receives a smooth 1 MPa `sin^6` pressure pulse over nondimensional time 0 to 2. Other pressure boundaries stay at 5 MPa. The run ends at tau=4 with 40 steps at nominal CFL=1 and `m=1`; full-state snapshots are saved at tau=0,2,4. Pipe geometry is specified in the harness and emitted in each case's `pipes.csv`.

## Requirements and commands

- Python 3.9 or newer, standard library only.
- A C++17 compiler, e.g. Apple Clang, Clang or GCC.
- Eigen3 headers, installed separately. Eigen is not redistributed in this package. The build script finds common system install locations; otherwise set `EIGEN3_INCLUDE_DIR` to the directory containing `Eigen/Core`. Set `CXX` to a compiler executable if needed.

From the package directory:

```sh
python3 scripts/verify_package.py
sh scripts/build.sh
python3 scripts/smoke.py
```

The smoke script writes `build/smoke/summary.json` and raw CSV/JSON results. It refuses to reuse an existing output folder; for a new run use `python3 scripts/smoke.py --out build/smoke_second`. Output paths must be relative and remain inside the package. A build failure or failed check returns a nonzero exit status.

The macOS build workaround, when necessary, changes only the build process's C++ include search path for the current SDK. It does not modify the selected toolchain or system configuration. The same script includes conventional Linux Eigen discovery, but Linux execution is untested unless a separate verification record states otherwise.

## What the check establishes

Four runs cover PC and original PRC on the star and loop. Checks cover finite output, expected node/pipe/grid/step counts, a nonzero pulse response, prescribed pressure boundaries, junction balance, mass-audit identities, two PC stages per step, and agreement between PC/PRC in this constant-property limit. Tolerances are recorded in `summary.json`; they are floating-point smoke thresholds, not measurement uncertainty estimates. This is not an independent PDE reference solution.

This small package does not reproduce the full paper, nonlinear EOS convergence, frictional source effects, field comparisons, hydrogen transport, hardware scaling or speedup figures. Run timings include file output and observer work and must not be used as solver-performance results. Actual local verification is summarized in `verification/smoke_verification.json` when the exporter was run with `--verify`; raw outputs can be regenerated with the commands above.

## Provenance and publication status

`MANIFEST.json` identifies every allowed file, original and exported hashes for the harness adaptation, unchanged frozen solver hashes, and the export recipe hash. Local build outputs and executable files are not shipped. The synthetic input is created afresh by the smoke script, not copied from a historical run. `scripts/verify_package.py` checks the source candidate before building.

This package excludes field measurements, reviewer material, manuscript files, internal working documents and repository history. The exported sources and exact verification outputs were checked for selected personal-path and credential patterns when verification was performed; this scan is not a substitute for rights or license review. See `LICENSE_STATUS.md` before any public release. No license is inferred from the availability of these files.
