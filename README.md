# Size Strain Model (SSM)

**Isotropic & Anisotropic X-Ray Powder Diffraction (XRD) Line-Broadening Analysis Tool**

Developed at the X-Ray Laboratory (LRX), Department of Physics, Federal University of Ceará (UFC), Brazil.

- **Live Web Application (no installation required):** https://ssm-lrx-ufc.static.hf.space/index.html#home
- **Standalone Windows Executable (`SizeStrainModel.exe`, ~9 MB):** [Download Latest Release](https://github.com/ssm-lrx/SizeStrainModel/releases/latest/download/SizeStrainModel.exe)
- **License:** MIT

---

## Overview

**Size Strain Model (SSM)** is an open-source web and desktop calculator designed to bridge Rietveld/whole-powder-pattern reflection lists (e.g., from **GSAS-II**) and quantitative crystallite-size / microstrain analysis. All calculations in the web version execute 100% locally in the user's browser, ensuring strict data privacy and instant responsiveness.

### Key Capabilities
- **Instrumental Profile Calibration:** Continuous Thompson–Cox–Hastings (TCH) pseudo-Voigt and Caglioti Gaussian fits to standard reference materials (e.g., NIST SRM 660 $\mathrm{LaB_6}$).
- **Profile-Matched Deconvolution:** Linear (Lorentzian), quadratic (Gaussian), parabolic (Voigt/pseudo-Voigt), or auto-selected instrumental subtraction.
- **Isotropic Models:**
  - Williamson–Hall Plot — Uniform Deformation Model (**WHP-UDM**)
  - Size–Strain Plot (**SSP-UDM**)
  - Halder–Wagner Plot (**HWP-UDM**)
- **Anisotropic Models (All 7 Crystal Systems / 9 Symmetry Classes):**
  - Williamson–Hall Uniform Deformation Stress Model (**WHP-UDSM**)
  - Williamson–Hall Uniform Deformation Energy Density Model (**WHP-UDEDM**)
  - Size–Strain Plot Uniform Deformation Stress Model (**SSP-UDSM**)
  - Exact Voigt elastic compliance ($s_{ij}$) or stiffness ($c_{ij}$) input with automatic matrix inversion ($S = C^{-1}$), Born mechanical stability verification, and exact reciprocal-lattice direction cosines.
- **Exportable Results:** Interactive Plotly graphs, full statistical uncertainties ($D \pm \sigma_D$, $\varepsilon \pm \sigma_\varepsilon$, $\sigma \pm \sigma_\sigma$, $u \pm \sigma_u$, $R^2$), and CSV/TXT reports.

---

## Repository Structure

| Path | Description |
|---|---|
| `WebStatic/` | Zero-server static client-side web application (`index.html`, `app.js`, `ssm_engine.js`) and lightweight PyInstaller desktop launcher (`launcher.py`, `ssm_static.spec`). |
| `Programa/` | Reference Python 3 scientific engine (`ssm_core.py`), session-isolated Flask web backend (`main.py`), HTML templates, and 19 automated `pytest` verification tests (`Programa/tests/`). |
| `LICENSE` | MIT License. |

---

## Running Locally from Source (Python)

```bash
cd Programa
pip install -r requirements.txt
python main.py
```

Run the automated verification test suite:

```bash
pytest Programa/tests -q
```

---

## Recommended Benchmark Datasets

For openly available tutorial datasets compatible with the GSAS-II → SSM workflow, see the official GSAS-II tutorials repository (https://advancedphotonsource.github.io/GSAS-II-tutorials/), in particular:
1. **$\mathrm{LaB_6}$ (NIST SRM 660)** — *Create Instrument Parameter File (`CWInstDemo`)* for instrumental calibration.
2. **Fluoroapatite (`FAP`, $\mathrm{Ca_5F(PO_4)_3}$, hexagonal $P6_3/m$)** — *Fitting laboratory X-ray powder data for fluoroapatite*.

---

## Citation

If you use **Size Strain Model (SSM)** in published work, please cite the accompanying *Powder Diffraction* manuscript and the Zenodo software archive DOI.
