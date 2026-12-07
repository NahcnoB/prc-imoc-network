# Çatalan externally supplied observation workflow

Source: Selek, Kırkgöz and Selek (2004), *Comparison of computed waterhammer pressures with test results for the Çatalan power plant in Turkey*, Canadian Journal of Civil Engineering 31, 78–85, DOI https://doi.org/10.1139/l03-071 . The original PDF, figures and recovered plotted traces are not distributed in this release. No redistribution permission is inferred from institutional reading access.

The author-written scripts recover native vector line centres and retain axis calibration, curve identity and page indices. Exact source PDF SHA-256 used for the map is `da702cf3096b85d00d24287b4b15138c8b1b3d99770351ff5d8ccc271400bd50`. Map Fig.5 is on printed p.82 (PDF index4); events Figs6/7 are on p.83 (index5) and Fig.8 on p.84 (index6). A different PDF encoding can change drawing indices and must be checked visually rather than forced through the extractor.

Install optional `PyMuPDF`, `Pillow` and the numerical plotting dependencies. Supply a lawfully obtained matching document using an explicit path:

```sh
python3 experiments/catalan_external/map_digitization/extract_map.py --pdf /path/to/source.pdf
python3 experiments/catalan_external/event_digitization/extract_events.py --pdf /path/to/source.pdf
python3 experiments/catalan_external/event_digitization/extract_reference_curves.py
python3 experiments/catalan_external/run_prc.py --help
```

The first two commands populate map and event folders and their provenance. The third reads that provenance. Inspect extraction overlays locally. `run_prc.py` accepts explicit geometry, map and measured gate/frequency paths; measured pressure is not an input to its hydraulic solution. Scalar published geometry/operating conditions are included in `pipe_inputs.csv` and `case_inputs.json`. Full prescribed-motion runs use dt=0.005 s, maximum dx=5 m and event durations25/21.82/22s. This is hydraulic pressure reproduction with prescribed measured motion, not a prediction of freely coupled turbine/governor dynamics. Source-figure reading uncertainty is distinct from sensor accuracy.

These optional external-source scripts were path-adapted only and syntax-checked; their full observational workflow was not rerun during package smoke verification. No output curve from the external paper is included by those commands until a reader explicitly supplies the document.
