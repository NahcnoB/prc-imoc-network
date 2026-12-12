# Step counts and timing in Tables S5 and S6

With `comparison/` and `Table_S6/` in the same directory, run the following command from that directory using Python 3.8 or later. Only the standard library is needed.

```sh
python3 comparison/step_cost.py
```

The script reads existing measurements. It checks the selected steps and times against the summaries, then pairs the two methods within each of 20 measured blocks. No solver or timing run is required. Use `--s6 PATH` if the Table S6 directory is elsewhere.

| PM_P comparison | Steps, PRC / iMOC | PRC/iMOC step count | iMOC/PRC time per step | iMOC/PRC run time [IQR] |
| --- | ---: | ---: | ---: | ---: |
| S5 natural gas | 4,747 / 560 | 8.48 | 2.51 | 0.296 [0.293, 0.301] |
| S6 natural gas | 5,138 / 536 | 9.59 | 10.10 | 1.054 [1.031, 1.086] |
| S6 hydrogen | 15,085 / 393 | 38.38 | 10.53 | 0.274 [0.269, 0.280] |

Here iMOC denotes compensated iMOC. Each block gives a mean cost per step by dividing the integration time by the recorded step count, including any shorter final step. Dividing the iMOC/PRC cost per step by the PRC/iMOC step count gives the full-run ratio. The step counts are constant across blocks, so this identity also holds for the median paired ratios before rounding. Quartiles use linear interpolation at sorted index (n−1)p. The two individual median run times need not have the same ratio as the median of paired ratios.

## Records and limits

The three CSV files in `S5/` are unchanged extracts from `evidence/yow_comparison_recorded/` in the earlier archive. The identifier `yow` denotes compensated iMOC. The script checks the reverse ratio in `selected_comparison.csv` separately and computes the reported direction directly from `timing_raw.csv`.

PM_P requires pressure errors including allowances of at most 0.5% RMS and 2% maximum, plus global and individual pipe mass residuals of at most 0.1% of the corresponding initial inventory. S5 retained the largest verified passing step in a locally refined search. In `screen_summary.csv`, natural-gas iMOC passed at 154.53125 s and failed at 155.625 s with a maximum error of 2.028%. S6 passed at 161.433 s. Errors can vary nonmonotonically, so the S5 bracket only describes the steps sampled there.

S6 applied the mass filters to recorded pressure trials and selected the lowest eligible median over 17 nominal CFL values per gas and method. Selection and comparison use the same blocks. The separate pressure-only timing repeat does not cover these PM_P pairs. Both implementations and candidate searches changed between the tables. The decomposition describes these measurements and cannot isolate the effect of any single optimization.
