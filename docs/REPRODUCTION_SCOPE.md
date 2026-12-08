# Public reproduction scope

This version integrates the published v1.0.0 package and the two independently validated comparison updates. The original source kernels remain distinct and unchanged. All author-developed code is MIT; author-generated data and documentation are CC BY 4.0. Third-party rights are unchanged; see ../LICENSE_SCOPE.md and ../THIRD_PARTY.md.

## Included

Complete ideal-network derivations and the restricted PC-PRC stage analysis; public/synthetic inputs, frozen EOS tables, solver sources, analysis scripts, selected reference histories, convergence and timing records, full refined Implicit FDM and Yow screening records, and public numerical figures. Full trajectories may require regeneration. The technical reference preserves long-form mathematical and numerical details that are not repeated in the concise journal supplement.

## External observations

Case 1 SCADA measurements, field-network geometry/operating histories and field-derived trajectories are not distributed. The public package therefore does not independently reproduce the field validation; the corresponding author can provide supporting records upon reasonable request. The Çatalan source article and digitized observation curves are not redistributed. The external-source extraction workflow is supplied under experiments/catalan_external and requires a separately obtained source article. Summary findings remain in the companion manuscript and journal supplement.

## Evidence status

Historical timings describe their recorded machine/session; do not compare two separate campaigns as paired runs. A fresh build and short functional tests establish portability and implementation checks, not reproduction of all expensive campaigns or historical runtime distributions. RESULTS_MAP.csv and docs/FULL_SUPPLEMENT_MAP.csv distinguish archived outputs from executable recipes. Source-only and external-data cases are identified explicitly.

The mass metrics are EOS inventory–endpoint-flux balance diagnostics. They are not numerical inventory errors against an exact transient solution. The refined comparison separately reports terminal inventory differences against its archived numerical reference.
