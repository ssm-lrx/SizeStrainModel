# Size Strain Model (SSM)

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24717635.svg)](https://doi.org/10.5281/zenodo.24717635)

**Isotropic & Anisotropic X-Ray Powder Diffraction (XRD) Line-Broadening Analysis Tool**

Developed at the X-Ray Laboratory (LRX), Department of Physics, Federal University of Ceará (UFC), Brazil.

- **Live Web Application (no installation required):** https://ssm-lrx-ufc.static.hf.space/index.html#home
- **Standalone Windows Executable (`SizeStrainModel.exe`, ~9 MB):** [Download Latest Release](https://github.com/ssm-lrx/SizeStrainModel/releases/latest/download/SizeStrainModel.exe)
- **Permanent Zenodo Archive (DOI):** https://doi.org/10.5281/zenodo.24717635
- **Video Tutorials (3-Part $\mathrm{CeO_2}$ Walkthrough — tutorial files bundled in `WebStatic/data/CeO2_Tutorial_Files.zip`):**
  - [Video 1 (5:45) — Annealed $\mathrm{CeO_2}$ Instrumental Standard (`lebailsh.xy`) in GSAS-II & SSM SRM Calibration](https://youtu.be/PkUvnB7u5i4)
  - [Video 2 (8:48) — Broadened $\mathrm{CeO_2}$ Sample (`lebailbr.xy`) in GSAS-II & Isotropic Models (WHP, SSP, HWP)](https://youtu.be/GuKaJg4ZC1Q)
  - [Video 3 (1:47) — Anisotropic Models for Cubic $\mathrm{CeO_2}$ (WHP-UDSM, WHP-UDEDM & SSP-UDSM)](https://youtu.be/vK2JU230lEM)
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
| `Programa/` | Reference Python 3 scientific engine (`ssm_core.py`), session-isolated Flask web backend (`main.py`), HTML templates, and 20 automated `pytest` verification tests (`Programa/tests/`). |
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

Always calibrate instrumental broadening using a standard reference material (SRM) measured on the **same diffractometer configuration** as the experimental sample. For openly available, peer-reviewed validation benchmarks compatible with the GSAS-II → SSM workflow:

1. **IUCr CPD Size–Strain Round-Robin $\mathrm{CeO_2}$** (*Balzar et al., J. Appl. Cryst. 37, 911–924, 2004*):
   - **Laboratory $\mathrm{Cu}\,K\alpha$ matched pair (`size_strain` archive at http://rexpd.org/):**
     - `lebailsh.xy` (*sharp*): **instrumental standard** (strain-free annealed $\mathrm{CeO_2}$, 20°–150°) — refine with `CeO2.cif` and export CSV for SSM Step 1 (SRM).
     - `lebailbr.xy` (*broadened*): **broadened specimen** (nanocrystalline $\mathrm{CeO_2}$ measured on the same diffractometer) — refine with `CeO2.cif` and export CSV for SSM Steps 2–3 (use the 9 isolated reflections below 90°).
     - `CeO2.cif`: cubic fluorite ($Fm\bar{3}m$) structure used to refine **both** `lebailsh.xy` and `lebailbr.xy`.
     - `ZnO.cif` & `size_strain.rxp`: ancillary REX archive files (**not used** for the $\mathrm{CeO_2}$ scans — `ZnO.cif` is an unrelated hexagonal phase and `size_strain.rxp` is a REX-only project file).
   - **Synchrotron ESRF BM16 matched pair ($\lambda = 0.0399826\ \mathrm{nm}$):** `massonsh.xye` + `massonbr.xye` + `ceo2.cif` (https://topas.webspace.durham.ac.uk/ceo2-size-strain/).
   - Cubic elastic stiffness constants (*Nakajima et al., Phys. Rev. B 50, 13297, 1994*): $c_{11} = 403$, $c_{12} = 105$, $c_{44} = 60\ \mathrm{GPa}$.
2. **NIST SRM 1979 ($\mathrm{ZnO}$, hexagonal wurtzite $P6_3mc$)** (*Cline et al., J. Res. NIST 125, 125020, 2020*): certified ~15 nm and ~60 nm crystallite-size standards (https://doi.org/10.18434/M32269) for non-cubic hexagonal Voigt validation ($c_{11}=209.7$, $c_{12}=121.1$, $c_{13}=105.1$, $c_{33}=210.9$, $c_{44}=42.47\ \mathrm{GPa}$).

---

## Citation

If you use **Size Strain Model (SSM)** in published work, please cite the accompanying *Journal of Applied Crystallography* manuscript and the Zenodo software archive DOI: **https://doi.org/10.5281/zenodo.24717635**.
