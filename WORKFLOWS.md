# Reproduction workflows and evidence levels

Run commands from the package root in a fresh copy. Build once using `python3 scripts/build.py`. Outputs and generated diagnostic files belong to that copy; retain the distributed hashes separately. Python references require `requirements.txt`. Full campaigns can be much more expensive than smoke tests; no completion time is promised before execution on the reader's hardware.

## 1. Analytical and water verification

```sh
python3 evidence/theory/check_algebra.py
./build/prc_tests
./build/moc_network_tests
./build/prc_network_devices_tests
./build/prc_turbine_tests
./build/hydro_tests
```

These deterministic cases cover characteristic relations, network assembly, wave propagation, orientation/topology and device/rotor equations. Tolerances and constructed conditions are literal in each test. The check count is not the number of independent physical experiments. The complete smoke suite also runs the remaining compiled unit tests.

For the retained TNET3 scenario, install EPANET 2.2 separately and set `EPANET_LIBRARY` to its shared library. The following reproduces the selected slow PRC trajectory; `results/tnet3_slow` must be new:

```sh
./build/water_integrators examples/tnet3/TNET3.inp results/tnet3_slow "$EPANET_LIBRARY" examples/tnet3/grid1.csv prc 0.18339030981401255 20 0.73356123925605021 5 1 0 steady_t0
```

The positional arguments are input, new output, toolkit library, grid, method, time step, duration, common sampling interval, gate-motion duration, repeats, warmups, initialization mode. Use `moc`, `compact_cn`, `compact_gl2` for corresponding schemes and compatible time-step/grid combinations. The event changes valve conductance from 1 to 0.5 at t=1 s. `results_archived/water_tnet3` preserves the original per-probe admission criteria and results; no current smoke time is substituted into those tables. The input is 129 nodes/168 pipes; EPANET supplies a steady t=0 H/Q state. `examples/synthetic_turbine` supplies the synthetic coupled unit's input; use `./build/v50_hydro --case examples/synthetic_turbine --output results/synthetic_turbine --epanet-library "$EPANET_LIBRARY"`.

## 2. Source-free and Darcy real-gas network refinement

```sh
python3 experiments/pc_realgas_network_nodal_20261015/reproduce.py --out /tmp/prc-sourcefree-new --level all
SOURCEFREE_BUNDLE=/tmp/prc-sourcefree-new python3 experiments/pc_network/reproduce.py --out /tmp/prc-darcy-new --level all
```

Each script copies unchanged sources and inputs into a new destination and rebuilds there. Source-free and frictional studies use separate runner defaults. The standalone friction recipe's source-free comparison needs `SOURCEFREE_BUNDLE=/tmp/prc-sourcefree-new` when generating cross-study artifacts. Independent explicit references live in each bundle's `reference` directory. The archived tables are evidence targets, not fabricated outputs returned by the runners. See `experiment.json`, `campaign_*.json` and each runner for grids, CFL, finite pressure pulse, snapshot times and tolerances. Pressure and mass-flow norms are computed separately at shared nodes. A source-free numerical rate is not a general frictional convergence proof.

Short nonlinear controls, already exercised in the package smoke:

```sh
./experiments/pc_network/harness/network_runner --fluid h2 --topology loop --mode pc --friction 0.01 --m 1 --cfl 1 --end-tau 4 --output-tau 2,4 --out results/h2_loop_smoke
```

The runner's `mass_audit_check.json` independently checks algebraic decomposition, not exact physical conservation.

## 3. Friction order controls

```sh
sh experiments/friction_diagnostics/build_all.sh
python3 experiments/friction_diagnostics/reproduce.py --out results/friction_diagnostics
sh experiments/friction_positive_control/build.sh
python3 experiments/friction_positive_control/run_control.py --phase pilot
python3 experiments/friction_positive_control/run_control.py --phase main --mean 1000
python3 experiments/friction_regularization/prepare.py
sh experiments/friction_regularization/build.sh
python3 experiments/friction_regularization/run.py
python3 experiments/friction_travelling/prepare.py
sh experiments/friction_travelling/build.sh
python3 experiments/friction_travelling/run.py
```

`run_control.py` and `run.py` expose phase/job selection; their predeclared grids, mean flows, smoothing epsilon, sample times and sources are preserved. `analyze.py` and plotting scripts process regenerated outputs. Smoothing epsilon changes the source law; it is explicitly a diagnostic variant. The positive-flow control retains original Darcy friction. Source generation writes only diagnostic copies; production solver files remain unchanged.

## 4. Public NG/H2 physical-mass audit and external implicit comparison

```sh
python3 experiments/public_gas_mass_audit/run.py --include-neighbors
python3 experiments/public_gas_mass_audit/run_local.py
python3 experiments/public_gas_mass_audit/summarize.py
python3 experiments/implicit_comparison/screen.py
```

The build created both original and instrumented PRC/MOC drivers plus the box comparator. These commands rerun the registered candidate sets for 24 hours on the 8-node/5-pipe/3-compressor network. The reference files are minute samples; the observer retains native-step inventories and endpoint fluxes. Pressure criteria are RMS <=0.5% and maximum <=2% of reference pressure excursion, with the recorded sensitivity additions. Global and each-pipe inventory criteria are both 0.1% of the corresponding initial inventory. Native BE mass conservation and the common trapezoidal diagnostic are deliberately separate.

Fresh timings use the portable driver below instead of replaying archived compiler/binary hashes:

```sh
python3 scripts/timing_public.py --out results/timing-new --blocks 20 --seed 2026120704
```

Run on a quiet machine after all other numerical jobs stop. One warmup per selected configuration precedes randomized complete blocks; none is discarded. Output CSV contains all repeats and separate setup/integration timers. The selector uses the retained screened admissible dt values (or freshly regenerated screening summary), not an unrestricted optimum. It checks identical repeated node histories within the new session. Historical platform process dumps and binaries are excluded. Original timing scripts/records are preserved for protocol inspection, but their archived hash-locks are not a portable replay interface.

## 5. Composition diffusion and hydraulic propagation

```sh
python3 experiments/composition_diffusion/run_study.py
python3 experiments/composition_diffusion/run_rapid.py
python3 experiments/composition_diffusion/analyze.py
python3 experiments/composition_diffusion/make_publication_artifacts.py
```

These reproduce conservative transport variants on the six-pipe loop with identical PRC hydraulics and EOS. Smooth, sharp, two-second-ramp, orientation and constant-composition controls are separate. The first-order transport kernel and MUSCL/SSPRK2 diagnostics are included with their generator; changing transport is not presented as modifying PRC spatial characteristics. Species inventory, post-hydraulic physical inventory and diffusion errors have separate columns. The smoke runs all three transport variants at level 0 over 320 s; it does not claim their full convergence curves.

## 6. EOS and externally sourced observational cases

```sh
python3 -m pip install CoolProp
python3 scripts/generate_eos.py --out results/eos-regenerated
```

The generator uses imposed gas-phase HEOS at 283.15 K, fixed published NG composition or pure H2, 0.5–10 MPa, 1901 knots. Original metadata records the exact generating version/revision. Regeneration under other versions is a sensitivity/reproducibility check, not assumed byte equivalence. No EOS extrapolation or table retuning is introduced.

Çatalan extraction and hydraulic reproduction instructions are in `experiments/catalan_external/README.md`; the article/curves must be supplied separately. Case 1 measured data and field topology are outside this archive. These exclusions prevent claiming that all observational tables can be regenerated from this package alone.

## 7. Four-method nonlinear-wave cost

See `experiments/periodic_wave_cost/README.md` for the preserved 95-candidate screen, paired spectral references and randomized seven-block equal-error timing. Its exact frozen gas comparison solver is distinct from the R1 network diagnostic solver. Full build compiles both; smoke exercises all four modes.
