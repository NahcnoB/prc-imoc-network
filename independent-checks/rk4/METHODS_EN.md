# Independent gas reference checks

This check uses the fixed 24 h ideal-isothermal, fixed-composition public network and inputs in [comparison-S6/Table_S6](https://github.com/NahcnoB/prc-imoc-network/tree/bb8c625f1e09227b7360ad718e551a73d5fa91e5/comparison-S6/Table_S6). The five pipes have constant diameters and Darcy factors. Pressure squared is initially linear along each pipe. The H₂ case is a numerical verification problem. It contains no field measurements.

The independent C++17 implementation uses nodal pressure and midpoint mass flow, integrated simultaneously by classical four-stage Runge–Kutta. No characteristic equation or PRC pressure solve is used. At interior pressure points the rate is c² times the net mass influx divided by the local dual volume AΔx. Between pressures pL and pR the momentum equation is

    dM/dt = A(pL−pR)/Δx − f c² M|M|/[DA(pL+pR)].

Each junction collects adjacent half-intervals. For an unknown suction pressure and a prescribed compressor ratio r(t), we integrate (Vup+rVdown)pup with derivative c² times the combined net influx, eliminating internal compressor flow. Each V sums the half-reach volumes AΔx/2 of pipes incident on that side. The pressure at the outlet is r(t)pup. The first compressor has prescribed suction pressure. Boundary histories are evaluated by linear interpolation at every stage. The time step is 60/ceil(60c/Δx) s, aligning all forcing breakpoints and all 60 s observations. The six grids halve Δx from 2500 to 78.125 m. Results compare 1441 samples at each of nodes 2–5.

For hydrogen, successive-grid RMS differences decreased from 22.14 to 0.087 Pa. The final maximum difference was 0.324 Pa. At 156.25 m a separate run with nominal CFL 0.5 changed the RMS by 0.00040 Pa and the maximum by 0.0179 Pa relative to nominal CFL 1. These refinement differences are not rigorous bounds on model or numerical error.

For hydrogen, the 5 km runs retain their observed wall-clock integration times, inventory tests, fixed normalizer and pressure allowances, changing only the pressure reference. Using the new reference leaves all three baseline 0.5% RMS / 2% maximum time ratios unchanged. Under both 0.1% mass limits at 0.30% RMS / 1.20% maximum, compensated iMOC qualifies at CFL 12 instead of 4, changing its median paired time ratio to PRC from 2.699 to 0.967. Thus the tighter threshold is reference-sensitive. The original reference allowance in this comparison is held fixed to isolate the effect of replacing the reference pressure history.

For natural gas the same solver with the original molecular mass gives a final successive-grid RMS change of 0.111 Pa. See [the reproduction guide](../README.md) for the numerical inputs, commands and interpretation. The per-grid tables in this directory store the pressures from each run side by side. Column names give the spatial step in metres. The suffix _dt2 denotes nominal CFL 0.5. Other columns use nominal CFL 1.
