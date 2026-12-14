# Controlled gas timings for Table 5(b)

[Session B](timing_raw.csv) records 30 complete blocks of six runs on the public eight-node network. The configurations match [session A](../../experiments/public_gas_timing_control/timing_raw.csv). Session B used a local temporary directory for output. The timer covered integration and stopped before file writing. See [Technical Reference S5](../../docs/TECHNICAL_REFERENCE.tex) for the protocol.

Run `python3 verify.py` here with Python 3.9 or newer. The script checks the data and reproduces the integration times and speedups in Table 5(b) from the recorded runs. It uses only the standard library.

For each gas, `moc` denotes explicit MOC. The `prc` runs use the global mass criterion with steps of 30 s for natural gas and 9.75 s for hydrogen. The `prc_local_dt18` and `prc_local_dt6` runs also enforce the pipewise mass criterion, reducing the steps to 18 and 6 s. All six configurations meet the pressure limits.

Times are medians of `integration_s`. Divide each MOC time by the PRC time for the same gas and block, then take the median and inclusive quartiles of the 30 ratios. Round only the final statistics. For example, the natural-gas pipewise median is 1.124997, displayed as 1.12 in Table 5(b) and 1.125 in the Technical Reference.

Copyright 2026 PRC-iMOC contributors. The [MIT license](../LICENSE) applies to the script and [CC BY 4.0](../LICENSE-CC-BY-4.0.txt) to the data and documentation. See the [network attribution](../README.md#licenses-and-attribution).
