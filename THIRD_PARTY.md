# External source provenance

## Public gas network

GasTranSim.jl, Shriram Srinivasan and Kaarthik Sundar; pinned commit `24101886a208932ec22a0630b64684e4a2aa51a9`, `examples/data/8-node`:
https://github.com/kaarthiksundar/GasTranSim.jl/tree/24101886a208932ec22a0630b64684e4a2aa51a9/examples/data/8-node . MIT license verified at that commit and retained verbatim. Input conversion records identify the original network/boundary files, continuous shared initial conditions and deliberate pure-H2 substitution. Source study: Brodskyi, Gyrya and Zlotnik, Applied Mathematical Modelling 137 (2025), 115717, https://doi.org/10.1016/j.apm.2024.115717 . These are numerical comparison inputs, not measured data.

## Public water network

PTSNet, pinned commit `0b5c562518372f45aa3248c58544da0cd23d3368`, `publication/networks/TNET3.inp`, https://github.com/gandresr/ptsnet . The archived upstream Unlicense notice and exact input SHA-256 are included. Source study: Riaño-Briceño, Hodges and Sela (2022), Environmental Modelling & Software 158, 105554, https://doi.org/10.1016/j.envsoft.2022.105554 . Retained derived cases alter the transient event, use steady t=0 initialization and preserve the supplied geometry and per-pipe wave speeds; they are not the upstream simulation scenario verbatim.

## Constitutive tables

CoolProp HEOS, originally version 8.0.0, git `ae81610e7d23efc57f9d051c8e70a4d66e87537f`, imposed gas phase at 283.15 K. The 1901 pressure knots span 0.5–10 MPa. Composition and molar masses are in each PC harness `eos_metadata.json`. The solver interpolates density with monotone PCHIP and differentiates that interpolant. CoolProp is not bundled; https://coolprop.org and Bell et al. (2014), https://doi.org/10.1021/ie4033999 . Pure-H2 thermodynamic formulation: Leachman et al. (2009), https://doi.org/10.1063/1.3160306 . Table values are generated constitutive inputs, not SCADA.

## Independent implicit comparator

New author implementation of the backward-Euler box scheme in Domschke, Kolb and Lang (2022), Mathematical Methods of Operations Research 95, 475–501, https://doi.org/10.1007/s00186-021-00765-7 . The package does not copy or claim reproduction of their entire simulation software. The code implements the specified semilinear fixed-composition equation subset.

## Hydropower observation source

Selek, Kırkgöz and Selek (2004), Canadian Journal of Civil Engineering 31, 78–85, https://doi.org/10.1139/l03-071 . Scalar geometry and author extraction code are included; the article PDF, images and digitized traces are excluded pending a separately established redistribution basis. See `experiments/catalan_external/README.md` for extraction prerequisites.
