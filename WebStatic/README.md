---
title: Size Strain Model (SSM)
emoji: 🔬
colorFrom: blue
colorTo: indigo
sdk: static
fullWidth: true
header: mini
pinned: false
short_description: XRD crystallite size and microstrain analysis calculator
---

# Size Strain Model (SSM)

Client-side web application for X-ray diffraction (XRD) microstructural analysis using isotropic and anisotropic models:

- **Isotropic (UDM):** `WHP-UDM`, `SSP-UDM`, `HWP-UDM`
- **Anisotropic:** `WHP-UDSM`, `WHP-UDEDM`, `SSP-UDSM` (supporting compliance $s_{ij}$ or stiffness $c_{ij}$ with automatic Born stability check and $S = C^{-1}$ inversion across all 7 crystal systems)
- **Instrumental Calibration:** Thompson–Cox–Hastings pseudo-Voigt / Caglioti fitting with profile-matched deconvolution (`linear`, `quadratic`, `parabolic`, or `none`)
- **Privacy & Speed:** 100% client-side computation in the browser — uploaded diffraction data never leaves your computer.
