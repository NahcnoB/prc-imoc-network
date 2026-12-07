# Component license scope

The authors approved MIT for author-developed code and CC BY 4.0 for author-generated numerical data and documentation on 7 December 2026.

- Author `.cpp`, `.hpp`, `.py`, `.sh`, build/CI definitions: **MIT**, copyright 2026 PRC-iMOC contributors. `LICENSE` applies to these components.
- Author-generated synthetic inputs, computed numerical reference/summary results, derived constitutive tables, manifests and documentation: **CC BY 4.0**. Attribute this package and the associated study; preserve the component provenance.
- Public GasTranSim input data/derivatives in `experiments/public_gas_mass_audit/inputs`: upstream **MIT** notice retained in `third_party/GasTranSim-MIT-LICENSE.txt`. Source geometry/boundary data are not relicensed as exclusively author-generated data.
- PTSNet TNET3 input in `examples/tnet3/TNET3.inp`: upstream **Unlicense** declaration retained beside the input. Author-generated grids and numerical accuracy/cost records are CC BY 4.0.
- Eigen, EPANET, CoolProp, NumPy, SciPy, Matplotlib, PyMuPDF and Pillow are installed separately. Their software and licenses are not replaced by this package's licenses.
- Published article text, figures, PDF files and third-party plotted traces are not included. Author-written extraction scripts do not grant rights to redistribute the source figures or resulting traces.

Paper authorship in `CITATION.cff` identifies the associated scientific work; it does not assert that each paper author wrote every software component. Source-origin records identify preserved implementations. The official CC BY 4.0 legalcode is https://creativecommons.org/licenses/by/4.0/legalcode ; the full included text was obtained from the SPDX license-list data mirror after the official plain-text endpoint returned HTTP 403.
