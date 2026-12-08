# Finding the evidence

- [RESULTS_MAP.csv](../RESULTS_MAP.csv) maps evidence families to executable workflows and qualifications.
- [FULL_SUPPLEMENT_MAP.csv](FULL_SUPPLEMENT_MAP.csv) maps every section, table and figure of the original detailed technical record to this archive, or explicitly identifies an external-data exclusion.
- [TECHNICAL_DETAILS.md](TECHNICAL_DETAILS.md) is the readable table of contents for the complete public technical reference.
- [WORKFLOWS.md](../WORKFLOWS.md) contains reproduction commands; the additional comparisons are documented below.

## Refined Implicit FDM

Source: experiments/implicit_comparison_refined. Recorded evidence: evidence/implicit_comparison_refined_recorded. Searches use identical relative bracket resolution for both methods. The historical initial scan is preserved; the refined results are the updated comparison. Recompute with build.sh and campaign.py prepare, screen, prepare-timing, timing, analyze, followed by inventory_terminal.py and report.py. Set PRC_REFINED_EVIDENCE_ROOT to a fresh directory.

## Yow iMOC

Source: experiments/yow_comparison_20261208. Recorded evidence: evidence/yow_comparison_recorded. Recompute with build.sh and campaign.py prepare, screen, prepare-timing, timing, analyze. Set PRC_YOW_EVIDENCE_ROOT to a fresh directory. The Yow and Implicit FDM timings were separate paired campaigns and are not paired with each other.
