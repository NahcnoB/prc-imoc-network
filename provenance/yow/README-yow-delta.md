# Additional Yow iMOC comparison

This local overlay supplements the preserved v1.0.0 reproduction archive at https://doi.org/10.5281/zenodo.24941359 (https://github.com/NahcnoB/prc-imoc-network). It has not been published. Extract it over a fresh v1.0.0 copy; no base hydraulic source is replaced. It is independent of the separate refined Implicit FDM overlay.

## Reproduction

Dependencies: C++17, Eigen3 and Python3. The hydraulic runner and search/analysis use no Python package beyond the standard library. Eigen is discovered in usual Linux/macOS locations; set EIGEN3_INCLUDE_DIR and CXX if needed.

```sh
sh experiments/yow_comparison_20261208/build.sh
export PRC_YOW_EVIDENCE_ROOT="$PWD/evidence/my_yow_reproduction"
python3 experiments/yow_comparison_20261208/campaign.py prepare
python3 experiments/yow_comparison_20261208/campaign.py screen
python3 experiments/yow_comparison_20261208/campaign.py prepare-timing
# Stop competing numerical/rendering workloads before timing.
python3 experiments/yow_comparison_20261208/campaign.py timing
python3 experiments/yow_comparison_20261208/campaign.py analyze
```

Use a fresh output directory. Preparation freezes rebuilt code, executable and input hashes. The hydraulic driver and Yow implementation are byte-identical to the numerical experiment. The portable wrapper changes preparation, filesystem paths and platform detection only. SOURCE_TRANSFORMATIONS.json records those changes. Wall times need not match on other hardware.

The historical 59 screened configurations, four-node pressure samples, per-pipe mass diagnostics, all 120 timing rows, 20 paired blocks, exact selection protocol and tighter-tolerance sensitivity are in evidence/yow_comparison_recorded. Repeated identical timing histories are omitted. The six selected configurations and all timing orders are retained. The original input/reference arrays and source are supplied by v1.0.0.

To repeat the implementation checks without screening/timing:

```sh
experiments/yow_comparison_20261208/runner --case experiments/public_gas_mass_audit/inputs/ng --output evidence/yow_verify_ng_new --verify
experiments/yow_comparison_20261208/runner --case experiments/public_gas_mass_audit/inputs/h2 --output evidence/yow_verify_h2_new --verify
```

For a selected-solution tolerance check, run the same --case, --method and --dt from timing_plan.json with --duration 86400 and --tolerance-scale 0.01 into a new directory. This does not replace the timing measurements.

## Interpretation

This is a new network implementation of the conventional inertial-multiplier characteristics in Koo (2022), Eq. (12), for fixed-composition ideal-isothermal gas. It is not the original 2022 real-gas executable. Both methods use the same acceptance criteria, not identical attained errors. The common trapezoidal inventory-flux diagnostic is not an independent inventory solution error. Both NG and hydrogen, global and added per-pipe gates, and every selected timing block are included. The full sparse Yow solve and condensed PRC solve are implementation choices; this is not a best-possible cost theorem.

The recorded paired Yow/PRC median time ratios are 0.500, 0.296, 0.126 and 0.0799 for NG-global, NG-pipewise, H2-global and H2-pipewise. Ratios below one favor Yow. Separate FDM and Yow campaigns do not provide a paired Yow/FDM timing comparison.

## Rights and validation

Author code follows the base MIT license; author-generated data/documentation follows CC BY 4.0. Third-party rights and benchmark citations remain those in the base THIRD_PARTY_NOTICES.md. This overlay contains no SCADA, private network geometry, original papers, manuscript/reviewer correspondence, process inventory or binary. PORTABILITY_AUDIT.json reports the checks actually performed; it must not be read as a full cross-platform timing rerun.
