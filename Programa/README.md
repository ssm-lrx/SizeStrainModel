---
title: Size Strain Model (SSM)
emoji: 🔬
colorFrom: blue
colorTo: indigo
sdk: docker
app_port: 7860
pinned: false
short_description: Isotropic & anisotropic XRD crystallite size and strain tool
---

# Size Strain Model (SSM)

Web and local desktop application for X-ray Diffraction (XRD) microstructural analysis using isotropic and anisotropic models:

- **Isotropic (UDM):** `WHP-UDM`, `SSP-UDM`, `HWP-UDM`
- **Anisotropic:** `WHP-UDSM`, `WHP-UDEDM`, `SSP-UDSM` (supporting compliance $s_{ij}$ or stiffness $c_{ij}$ with automatic inversion $S = C^{-1}$ across all 7 crystal systems)

## Quick Start (Local)

```bash
cd Programa
python -m venv .venv
# Windows:
.venv\Scripts\activate
# Linux / macOS:
source .venv/bin/activate

pip install -r requirements.txt
python main.py --open-browser
```

Open `http://127.0.0.1:5000/` in your browser.

## Running Tests

```bash
cd Programa
pytest -v
```

## Deploying to Hugging Face Spaces (Docker — Free)

1. Create a free account at [huggingface.co](https://huggingface.co) and click **New Space**.
2. Set **Space SDK** to **Docker** (blank template), visibility **Public**, and hardware **CPU basic (free)**.
3. Upload the following files/folders from `Programa/` (via the web UI or `git push`):
   - `README.md`
   - `Dockerfile`
   - `.dockerignore`
   - `requirements.txt`
   - `main.py`
   - `ssm_core.py`
   - `Instrumental_data.csv`
   - `Experimental_data.csv`
   - `templates/`
   - `static/`
4. *(Optional)* Under **Settings → Variables and secrets**, add a secret named `SSM_SECRET_KEY` with a random string.
5. Wait ~1–2 minutes for the Docker build to finish. Your app will be live at both your Space page and the direct full-screen URL `https://<username>-<spacename>.hf.space`.

## Building the Standalone Windows Executable (`.exe`)

```bash
cd Programa
pip install pyinstaller
pyinstaller --clean main.spec
```

The standalone executable is created at `Programa/dist/SizeStrainModel.exe` and opens the browser automatically on launch.
