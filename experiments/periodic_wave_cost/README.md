# Nonlinear periodic-wave matched-error cost

This package preserves the four-method periodic HEOS pressure-wave study, including all 95 candidate metrics, 50 admitted timing histories, fixed nonlinear EOS and two independently resolved spectral reference histories. The two compressed reference arrays are author-generated numerical results; they contain no field measurements. The four gas translation units are the exact frozen original comparison version, kept separate from later R1 diagnostic sources.

From the package root, `python3 scripts/build.py` also builds `experiments/periodic_wave_cost/wave_runner`. In a fresh copy:

```sh
python3 experiments/periodic_wave_cost/prepare.py
python3 experiments/periodic_wave_cost/reference_history.py 4096 0.2
python3 experiments/periodic_wave_cost/reference_history.py 2048 0.4
python3 experiments/periodic_wave_cost/accuracy.py
python3 experiments/periodic_wave_cost/timing.py --run
```

Reference generation can be skipped only when deliberately using the distributed reference arrays. The accuracy runner regenerates every candidate trajectory because those trajectories are not distributed. Timing requires those trajectories for alignment postprocessing; run accuracy first. `--postprocess-only` processes the retained timings after trajectories exist, without rerunning timings.

The native and linearly aligned common-time pressure gates are RMS 1 kPa, maximum 5 kPa; maximum physical inventory change is 0.1%. Full-grid native pressure maxima are also recorded. Seven randomized complete blocks use seed 20261014. Each admitted candidate is warmed and calibrated to a batch of at least 0.2 s. The runner reports integration plus probe-memory and physical-inventory diagnostics; setup, EOS construction, alignment and disk output are excluded. Selection is within the declared grid/time-step scan, not a global optimum. Historic 4.06× is an archived result; remeasure within the same hardware run rather than expect byte-identical timings.

A short functional run checks each method builds and advances. It does not repeat the 95-case accuracy screen or historical timing experiment.
