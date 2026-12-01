"""
Scientific core module for the Size-Strain Model (SSM) application.

Implements:
- Instrumental broadening fitting (Thompson-Cox-Hastings pseudo-Voigt / Caglioti)
- Instrumental broadening deconvolution (linear, quadratic, parabolic, or none)
- Isotropic models: WHP-UDM, SSP-UDM, HWP-UDM
- Anisotropic models: WHP-UDSM, WHP-UDEDM, SSP-UDSM
- Directional Young's modulus E_hkl from Voigt compliance S or stiffness C = S^-1
  across all 7 crystal systems using exact reciprocal-lattice direction cosines.
- CSV/TXT parsing and structured report export (in-memory, no global state).
"""

from __future__ import annotations

import csv
import io
import math
from typing import Any

import numpy as np
from scipy import stats
from scipy.optimize import curve_fit


class SSMValidationError(ValueError):
    """Raised when user inputs or uploaded data fail scientific validation."""


# Standard X-ray K-alpha1 wavelengths in nanometers (nm)
WAVELENGTHS_NM: dict[str, tuple[float, str]] = {
    "Cu": (0.154056, "Cu Kα1 (0.154056 nm)"),
    "Mo": (0.070930, "Mo Kα1 (0.070930 nm)"),
    "Co": (0.178897, "Co Kα1 (0.178897 nm)"),
    "Cr": (0.228970, "Cr Kα1 (0.228970 nm)"),
    "Fe": (0.193604, "Fe Kα1 (0.193604 nm)"),
    "Ag": (0.055941, "Ag Kα1 (0.055941 nm)"),
}

CRYSTAL_SYSTEMS: dict[str, str] = {
    "cubic": "Cubic (all classes)",
    "hexagonal": "Hexagonal (all classes)",
    "tetragonal_high": "Tetragonal (4/mmm, 4mm, 422, -42m)",
    "tetragonal_low": "Tetragonal (4, -4, 4/m)",
    "trigonal_high": "Trigonal (3m, 32, -3m)",
    "trigonal_low": "Trigonal (3, -3)",
    "orthorhombic": "Orthorhombic (all classes)",
    "monoclinic": "Monoclinic (unique axis b)",
    "triclinic": "Triclinic / General 6×6",
}


def resolve_wavelength(code: str | None, custom_nm: float | str | None = None) -> tuple[float, str]:
    """Return (wavelength_nm, human_label) from radiation code or custom value."""
    if code == "Custom":
        try:
            wl = float(custom_nm)  # type: ignore[arg-type]
        except (TypeError, ValueError) as exc:
            raise SSMValidationError("Please enter a valid positive custom wavelength (in nm).") from exc
        if not math.isfinite(wl) or wl <= 0:
            raise SSMValidationError("Custom wavelength must be a positive number (in nm).")
        return wl, f"Custom ({wl:.6f} nm)"

    if not code or code not in WAVELENGTHS_NM:
        raise SSMValidationError(
            f"Unsupported radiation source '{code}'. Valid options: {', '.join(WAVELENGTHS_NM)} or Custom."
        )
    return WAVELENGTHS_NM[code]


def _normalize_header(name: str) -> str:
    cleaned = name.strip().strip('"').strip("'").lower()
    return cleaned.replace(" ", "").replace("_", "").replace("-", "")


def _detect_delimiter(sample_text: str) -> str:
    first_lines = [ln for ln in sample_text.splitlines() if ln.strip()][:10]
    joined = "\n".join(first_lines)
    if not joined:
        return ","
    try:
        dialect = csv.Sniffer().sniff(joined, delimiters=",;\t ")
        return dialect.delimiter
    except csv.Error:
        for delim in (",", ";", "\t"):
            if delim in first_lines[0]:
                return delim
        return ","


def parse_diffraction_csv(raw_bytes: bytes | str, require_hkl: bool = False) -> dict[str, np.ndarray]:
    """Parse an uploaded CSV/TXT reflection list (GSAS-II or generic format)."""
    if isinstance(raw_bytes, bytes):
        try:
            text = raw_bytes.decode("utf-8-sig")
        except UnicodeDecodeError:
            text = raw_bytes.decode("latin-1")
    else:
        text = raw_bytes.lstrip("\ufeff")

    lines = [ln for ln in text.splitlines() if ln.strip()]
    if len(lines) < 2:
        raise SSMValidationError("The uploaded file is empty or does not contain enough rows.")

    delimiter = _detect_delimiter("\n".join(lines[:10]))
    reader = csv.DictReader(io.StringIO("\n".join(lines)), delimiter=delimiter)
    if not reader.fieldnames:
        raise SSMValidationError("Could not detect column headers in the uploaded file.")

    header_map: dict[str, str] = {}
    for col in reader.fieldnames:
        if col is not None:
            header_map[_normalize_header(col)] = col

    def find_col(aliases: tuple[str, ...], display_name: str) -> str:
        for alias in aliases:
            if alias in header_map:
                return header_map[alias]
        raise SSMValidationError(
            f"Missing required column '{display_name}'. Found columns: {', '.join(c.strip() for c in reader.fieldnames if c)}"
        )

    col_2th = find_col(("2theta", "twotheta", "2θ", "tth", "pos2theta"), "2-theta")
    col_fwhm = find_col(("fwhm", "beta", "width"), "FWHM")

    col_h = col_k = col_l = None
    if require_hkl:
        col_h = find_col(("h",), "h")
        col_k = find_col(("k",), "k")
        col_l = find_col(("l",), "l")

    two_theta: list[float] = []
    fwhm: list[float] = []
    h_vals: list[float] = []
    k_vals: list[float] = []
    l_vals: list[float] = []

    for row_idx, row in enumerate(reader, start=2):
        raw_2th = (row.get(col_2th) or "").strip()
        raw_fw = (row.get(col_fwhm) or "").strip()
        if not raw_2th and not raw_fw:
            continue
        try:
            val_2th = float(raw_2th.replace(",", "."))
            val_fw = float(raw_fw.replace(",", "."))
        except ValueError as exc:
            raise SSMValidationError(
                f"Invalid numeric value at row {row_idx} (2-theta='{raw_2th}', FWHM='{raw_fw}')."
            ) from exc

        if not (0.0 < val_2th < 180.0):
            raise SSMValidationError(f"Row {row_idx}: 2-theta ({val_2th}°) must be strictly between 0° and 180°.")
        if not (math.isfinite(val_fw) and val_fw > 0.0):
            raise SSMValidationError(f"Row {row_idx}: FWHM ({val_fw}°) must be strictly positive.")

        if require_hkl and col_h and col_k and col_l:
            try:
                vh = float((row.get(col_h) or "").strip().replace(",", "."))
                vk = float((row.get(col_k) or "").strip().replace(",", "."))
                vl = float((row.get(col_l) or "").strip().replace(",", "."))
            except ValueError as exc:
                raise SSMValidationError(f"Invalid Miller indices (h, k, l) at row {row_idx}.") from exc
            if vh == 0 and vk == 0 and vl == 0:
                raise SSMValidationError(f"Row {row_idx}: Miller indices (h, k, l) cannot all be zero.")
            h_vals.append(vh)
            k_vals.append(vk)
            l_vals.append(vl)

        two_theta.append(val_2th)
        fwhm.append(val_fw)

    if len(two_theta) < 2:
        raise SSMValidationError("At least 2 valid diffraction peaks are required for fitting.")

    result: dict[str, np.ndarray] = {
        "two_theta": np.asarray(two_theta, dtype=float),
        "fwhm": np.asarray(fwhm, dtype=float),
    }
    if require_hkl:
        result["h"] = np.asarray(h_vals, dtype=float)
        result["k"] = np.asarray(k_vals, dtype=float)
        result["l"] = np.asarray(l_vals, dtype=float)
    return result


# ---------------------------------------------------------------------------
# Instrumental broadening model (Caglioti + Thompson-Cox-Hastings pseudo-Voigt)
# ---------------------------------------------------------------------------

def _caglioti_fwhm(theta_rad: np.ndarray, U: float, V: float, W: float) -> np.ndarray:
    t = np.tan(theta_rad)
    quad = np.maximum(U * t**2 + V * t + W, 1e-12)
    return np.sqrt(quad)


def _tch_fwhm(theta_rad: np.ndarray, U: float, V: float, W: float, X: float, Y: float) -> np.ndarray:
    t = np.tan(theta_rad)
    g = np.sqrt(np.maximum(U * t**2 + V * t + W, 1e-12))
    l = np.maximum(X * t + Y / np.cos(theta_rad), 0.0)
    total5 = (
        g**5
        + 2.69269 * (g**4) * l
        + 2.42843 * (g**3) * (l**2)
        + 4.47163 * (g**2) * (l**3)
        + 0.07842 * g * (l**4)
        + l**5
    )
    return np.power(np.maximum(total5, 1e-30), 0.2)


def evaluate_instrumental_fwhm(two_theta_deg: np.ndarray, inst_params: dict[str, Any]) -> np.ndarray:
    """Evaluate the fitted instrumental FWHM (in degrees) at arbitrary 2-theta (degrees)."""
    theta_rad = np.deg2rad(np.asarray(two_theta_deg, dtype=float) / 2.0)
    kind = inst_params.get("fit_type", "tch")
    p = inst_params["params"]
    if kind == "caglioti":
        return _caglioti_fwhm(theta_rad, p["U"], p["V"], p["W"])
    return _tch_fwhm(theta_rad, p["U"], p["V"], p["W"], p["X"], p["Y"])


def fit_instrumental_file(
    two_theta_deg: np.ndarray,
    fwhm_deg: np.ndarray,
    wavelength_label: str = "",
    filename: str = "",
) -> dict[str, Any]:
    """Fit instrumental FWHM(2theta) using TCH pseudo-Voigt with Caglioti fallback."""
    two_theta_deg = np.asarray(two_theta_deg, dtype=float)
    fwhm_deg = np.asarray(fwhm_deg, dtype=float)
    if len(two_theta_deg) < 3:
        raise SSMValidationError("Instrumental file requires at least 3 peaks for calibration fitting.")

    order = np.argsort(two_theta_deg)
    tth = two_theta_deg[order]
    fw = fwhm_deg[order]
    theta_rad = np.deg2rad(tth / 2.0)

    w0 = float(np.min(fw) ** 2)
    candidates: list[tuple[float, str, dict[str, float], np.ndarray]] = []

    # Candidate 1: 3-parameter Caglioti
    try:
        popt_c, _ = curve_fit(
            _caglioti_fwhm,
            theta_rad,
            fw,
            p0=[0.01, -0.01, max(w0, 1e-5)],
            bounds=([-10.0, -10.0, 0.0], [100.0, 100.0, 100.0]),
            maxfev=20000,
        )
        pred_c = _caglioti_fwhm(theta_rad, *popt_c)
        rmse_c = float(np.sqrt(np.mean((fw - pred_c) ** 2)))
        candidates.append((
            rmse_c,
            "caglioti",
            {"U": float(popt_c[0]), "V": float(popt_c[1]), "W": float(popt_c[2]), "X": 0.0, "Y": 0.0},
            pred_c,
        ))
    except Exception:
        pass

    # Candidate 2: 5-parameter Thompson-Cox-Hastings pseudo-Voigt
    if len(tth) >= 6:
        try:
            popt_t, _ = curve_fit(
                _tch_fwhm,
                theta_rad,
                fw,
                p0=[0.005, -0.005, max(w0 * 0.5, 1e-5), 0.01, max(float(np.min(fw)) * 0.3, 1e-4)],
                bounds=([-10.0, -10.0, 0.0, 0.0, 0.0], [100.0, 100.0, 100.0, 50.0, 50.0]),
                maxfev=30000,
            )
            pred_t = _tch_fwhm(theta_rad, *popt_t)
            rmse_t = float(np.sqrt(np.mean((fw - pred_t) ** 2)))
            candidates.append((
                rmse_t,
                "tch",
                {
                    "U": float(popt_t[0]),
                    "V": float(popt_t[1]),
                    "W": float(popt_t[2]),
                    "X": float(popt_t[3]),
                    "Y": float(popt_t[4]),
                },
                pred_t,
            ))
        except Exception:
            pass

    if not candidates:
        raise SSMValidationError(
            "Could not converge an instrumental calibration curve on the provided data. "
            "Check that 2-theta (in degrees) and FWHM (in degrees) values are valid."
        )

    candidates.sort(key=lambda item: item[0])
    rmse, fit_type, params, fitted_y = candidates[0]

    ss_res = float(np.sum((fw - fitted_y) ** 2))
    ss_tot = float(np.sum((fw - np.mean(fw)) ** 2))
    r_squared = 1.0 - (ss_res / ss_tot) if ss_tot > 0 else 1.0

    # Smooth curve for visualization
    tth_curve = np.linspace(float(tth[0]), float(tth[-1]), 200)
    inst_state = {
        "fit_type": fit_type,
        "params": params,
        "r_squared": r_squared,
        "rmse": rmse,
        "wavelength_label": wavelength_label,
        "filename": filename,
        "two_theta_min": float(tth[0]),
        "two_theta_max": float(tth[-1]),
        "n_peaks": int(len(tth)),
    }
    fw_curve = evaluate_instrumental_fwhm(tth_curve, inst_state)

    fit_name = "Thompson-Cox-Hastings (Pseudo-Voigt)" if fit_type == "tch" else "Caglioti (Gaussian)"
    figure = {
        "data": [
            {
                "x": tth.tolist(),
                "y": fw.tolist(),
                "mode": "markers",
                "name": "Standard (SRM) Experimental",
                "marker": {"size": 8, "color": "#0d6efd"},
            },
            {
                "x": tth_curve.tolist(),
                "y": fw_curve.tolist(),
                "mode": "lines",
                "name": f"Fit ({fit_name})",
                "line": {"color": "#dc3545", "width": 2.5},
            },
        ],
        "layout": {
            "title": {
                "text": f"Instrumental Calibration Fit — R² = {r_squared:.5f} | RMSE = {rmse:.5f}°",
                "x": 0.5,
                "xanchor": "center",
            },
            "xaxis": {"title": "2θ (°)"},
            "yaxis": {"title": "FWHM (°)"},
            "hovermode": "closest",
            "template": "plotly_white",
            "legend": {"x": 0.02, "y": 0.98},
        },
    }

    return {
        "inst_state": inst_state,
        "two_theta": tth.tolist(),
        "fwhm_obs": fw.tolist(),
        "fwhm_fit": fitted_y.tolist(),
        "figure": figure,
    }


def deconvolve_fwhm(
    two_theta_deg: np.ndarray,
    fwhm_obs_deg: np.ndarray,
    inst_state: dict[str, Any] | None,
    deconv_mode: str,
    model_profile: str,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, str, list[str]]:
    """
    Subtract instrumental broadening from observed FWHM.

    Returns (fwhm_corr_deg, fwhm_inst_deg, valid_mask, method_used, warnings).
    """
    warnings: list[str] = []
    tth = np.asarray(two_theta_deg, dtype=float)
    obs = np.asarray(fwhm_obs_deg, dtype=float)

    if inst_state is None or deconv_mode == "none":
        if inst_state is None and deconv_mode != "none":
            warnings.append(
                "No instrumental file is loaded — calculations were performed using raw observed FWHM without instrumental subtraction."
            )
        return obs.copy(), np.zeros_like(obs), np.ones(len(obs), dtype=bool), "none", warnings

    if deconv_mode == "auto":
        if model_profile == "lorentzian":
            method = "linear"
        elif model_profile == "gaussian":
            method = "quadratic"
        else:
            method = "parabolic"
    elif deconv_mode in ("linear", "quadratic", "parabolic"):
        method = deconv_mode
    else:
        raise SSMValidationError(f"Unknown deconvolution mode '{deconv_mode}'.")

    inst = evaluate_instrumental_fwhm(tth, inst_state)

    if tth.min() < inst_state["two_theta_min"] - 5.0 or tth.max() > inst_state["two_theta_max"] + 5.0:
        warnings.append(
            f"Some sample peaks fall outside the calibrated instrumental 2θ range "
            f"[{inst_state['two_theta_min']:.1f}°, {inst_state['two_theta_max']:.1f}°]; "
            f"instrumental width was extrapolated for those peaks."
        )

    valid = obs > inst
    corr = np.full_like(obs, np.nan)
    if np.any(valid):
        if method == "linear":
            corr[valid] = obs[valid] - inst[valid]
        elif method == "quadratic":
            corr[valid] = np.sqrt(obs[valid] ** 2 - inst[valid] ** 2)
        elif method == "parabolic":
            corr[valid] = obs[valid] - (inst[valid] ** 2) / obs[valid]

    n_excluded = int(np.sum(~valid))
    if n_excluded > 0:
        bad_angles = ", ".join(f"{a:.2f}°" for a in tth[~valid][:6])
        suffix = "..." if n_excluded > 6 else ""
        warnings.append(
            f"{n_excluded} peak(s) had FWHM_obs ≤ FWHM_inst and were excluded from the fit (2θ = {bad_angles}{suffix})."
        )

    if int(np.sum(valid)) < 2:
        raise SSMValidationError(
            "Fewer than 2 peaks remain after instrumental broadening subtraction "
            "(sample peaks are narrower than or equal to the instrumental standard)."
        )

    return corr, inst, valid, method, warnings


# ---------------------------------------------------------------------------
# Elastic compliance/stiffness matrix & directional Young's modulus E_hkl
# ---------------------------------------------------------------------------

def build_full_voigt_matrix(
    crystal_system: str,
    values: dict[str, float],
    input_type: str = "S",
) -> np.ndarray:
    """
    Build a symmetric 6x6 Voigt elastic matrix (S or C) from independent constants
    or from a full 6x6 entry dict keyed by '11'..'66' (1-indexed Voigt).
    """
    if input_type not in ("S", "C"):
        raise SSMValidationError("Elastic constant type must be 'S' (compliance) or 'C' (stiffness).")

    M = np.zeros((6, 6), dtype=float)

    def g(key: str) -> float:
        return float(values.get(key, 0.0))

    def set_sym(i: int, j: int, val: float) -> None:
        M[i - 1, j - 1] = val
        M[j - 1, i - 1] = val

    if crystal_system == "cubic":
        v11, v12, v44 = g("11"), g("12"), g("44")
        for i in (1, 2, 3):
            set_sym(i, i, v11)
        for i, j in ((1, 2), (1, 3), (2, 3)):
            set_sym(i, j, v12)
        for i in (4, 5, 6):
            set_sym(i, i, v44)

    elif crystal_system == "hexagonal":
        v11, v12, v13, v33, v44 = g("11"), g("12"), g("13"), g("33"), g("44")
        v66 = 2.0 * (v11 - v12) if input_type == "S" else 0.5 * (v11 - v12)
        set_sym(1, 1, v11)
        set_sym(2, 2, v11)
        set_sym(3, 3, v33)
        set_sym(1, 2, v12)
        set_sym(1, 3, v13)
        set_sym(2, 3, v13)
        set_sym(4, 4, v44)
        set_sym(5, 5, v44)
        set_sym(6, 6, v66)

    elif crystal_system in ("tetragonal_high", "tetragonal_low"):
        v11, v12, v13, v33, v44, v66 = g("11"), g("12"), g("13"), g("33"), g("44"), g("66")
        set_sym(1, 1, v11)
        set_sym(2, 2, v11)
        set_sym(3, 3, v33)
        set_sym(1, 2, v12)
        set_sym(1, 3, v13)
        set_sym(2, 3, v13)
        set_sym(4, 4, v44)
        set_sym(5, 5, v44)
        set_sym(6, 6, v66)
        if crystal_system == "tetragonal_low":
            v16 = g("16")
            set_sym(1, 6, v16)
            set_sym(2, 6, -v16)

    elif crystal_system in ("trigonal_high", "trigonal_low"):
        v11, v12, v13, v33, v44, v14 = g("11"), g("12"), g("13"), g("33"), g("44"), g("14")
        v66 = 2.0 * (v11 - v12) if input_type == "S" else 0.5 * (v11 - v12)
        v56 = 2.0 * v14 if input_type == "S" else v14
        set_sym(1, 1, v11)
        set_sym(2, 2, v11)
        set_sym(3, 3, v33)
        set_sym(1, 2, v12)
        set_sym(1, 3, v13)
        set_sym(2, 3, v13)
        set_sym(4, 4, v44)
        set_sym(5, 5, v44)
        set_sym(6, 6, v66)
        set_sym(1, 4, v14)
        set_sym(2, 4, -v14)
        set_sym(5, 6, v56)
        if crystal_system == "trigonal_low":
            v15 = g("15")
            v46 = -2.0 * v15 if input_type == "S" else -v15
            set_sym(1, 5, v15)
            set_sym(2, 5, -v15)
            set_sym(4, 6, v46)

    elif crystal_system == "orthorhombic":
        for key in ("11", "12", "13", "22", "23", "33", "44", "55", "66"):
            set_sym(int(key[0]), int(key[1]), g(key))

    elif crystal_system == "monoclinic":
        for key in ("11", "12", "13", "15", "22", "23", "25", "33", "35", "44", "46", "55", "66"):
            set_sym(int(key[0]), int(key[1]), g(key))

    elif crystal_system == "triclinic":
        for i in range(1, 7):
            for j in range(i, 7):
                key_ij = f"{i}{j}"
                key_ji = f"{j}{i}"
                val = g(key_ij)
                if val == 0.0 and key_ji in values:
                    val = g(key_ji)
                set_sym(i, j, val)
    else:
        raise SSMValidationError(f"Unknown crystal system '{crystal_system}'.")

    return M


def prepare_compliance_gpa_inv(
    crystal_system: str,
    values: dict[str, float],
    input_type: str = "S",
    unit: str = "TPa-1",
) -> tuple[np.ndarray, list[str]]:
    """
    Build the 6x6 elastic compliance matrix S in GPa^-1.

    Supported units:
    - For S: 'TPa-1' (default, 10^-12 Pa^-1) or 'GPa-1' (10^-9 Pa^-1)
    - For C: 'GPa' (default) or 'TPa'
    """
    warnings: list[str] = []
    M = build_full_voigt_matrix(crystal_system, values, input_type=input_type)

    if np.allclose(M, 0.0):
        raise SSMValidationError("Elastic constants matrix is all zeros. Please enter the material's elastic constants.")

    if input_type == "C":
        if unit == "GPa":
            C_gpa = M
        elif unit == "TPa":
            C_gpa = M * 1000.0
        else:
            raise SSMValidationError(f"Unsupported stiffness unit '{unit}'. Use 'GPa' or 'TPa'.")

        eigs = np.linalg.eigvalsh(C_gpa)
        if np.any(eigs <= 0):
            raise SSMValidationError(
                "The stiffness matrix C is not positive-definite (fails Born elastic stability criteria) "
                "and cannot be reliably inverted to S = C⁻¹. Please verify the entered c_ij constants."
            )
        try:
            S_gpa_inv = np.linalg.inv(C_gpa)
        except np.linalg.LinAlgError as exc:
            raise SSMValidationError("The stiffness matrix C is singular and cannot be inverted.") from exc
    else:
        if unit == "TPa-1":
            S_gpa_inv = M / 1000.0
        elif unit == "GPa-1":
            S_gpa_inv = M
        else:
            raise SSMValidationError(f"Unsupported compliance unit '{unit}'. Use 'TPa-1' or 'GPa-1'.")

        eigs = np.linalg.eigvalsh(S_gpa_inv)
        if np.any(eigs <= 0):
            warnings.append(
                "Note: the entered compliance matrix S has non-positive eigenvalues (check Born stability if unintended)."
            )

    return S_gpa_inv, warnings


def direction_cosines(
    h: np.ndarray,
    k: np.ndarray,
    l: np.ndarray,
    lattice: dict[str, float] | None = None,
) -> np.ndarray:
    """
    Compute unit Cartesian direction cosines (alpha1, alpha2, alpha3) of the plane normal
    [hkl]* for any crystal lattice (a, b, c, alpha, beta, gamma).
    """
    lat = lattice or {}
    a = float(lat.get("a", 1.0))
    b = float(lat.get("b", 1.0))
    c = float(lat.get("c", 1.0))
    alpha = math.radians(float(lat.get("alpha", 90.0)))
    beta = math.radians(float(lat.get("beta", 90.0)))
    gamma = math.radians(float(lat.get("gamma", 90.0)))

    if a <= 0 or b <= 0 or c <= 0:
        raise SSMValidationError("Lattice parameters a, b, c must be strictly positive.")
    if not (0 < alpha < math.pi and 0 < beta < math.pi and 0 < gamma < math.pi):
        raise SSMValidationError("Lattice angles α, β, γ must be strictly between 0° and 180°.")

    ca, cb, cg = math.cos(alpha), math.cos(beta), math.cos(gamma)
    sg = math.sin(gamma)
    vol_sq = 1.0 - ca**2 - cb**2 - cg**2 + 2.0 * ca * cb * cg
    if vol_sq <= 1e-12:
        raise SSMValidationError("Invalid lattice angles: unit cell volume is zero or imaginary.")

    # Real-space lattice vectors as columns of A (standard Cartesian convention: a || x, b in xy-plane)
    A = np.array(
        [
            [a, b * cg, c * cb],
            [0.0, b * sg, c * (ca - cb * cg) / sg],
            [0.0, 0.0, c * math.sqrt(vol_sq) / sg],
        ],
        dtype=float,
    )
    # Reciprocal-space basis vectors (without 2pi) are columns of B = (A^-1)^T
    B = np.linalg.inv(A).T

    hkl = np.vstack([np.asarray(h, dtype=float), np.asarray(k, dtype=float), np.asarray(l, dtype=float)])
    g_cart = (B @ hkl).T  # shape (N, 3)
    norms = np.linalg.norm(g_cart, axis=1, keepdims=True)
    if np.any(norms <= 0):
        raise SSMValidationError("Encountered zero-length reciprocal lattice vector (0, 0, 0).")
    return g_cart / norms


def compute_youngs_modulus_gpa(
    h: np.ndarray,
    k: np.ndarray,
    l: np.ndarray,
    S_gpa_inv: np.ndarray,
    lattice: dict[str, float] | None = None,
) -> np.ndarray:
    """
    Compute directional Young's modulus E_hkl (in GPa) via exact Voigt tensor contraction:
        1 / E(n) = v(n)^T S v(n),
    where v(n) = [a1^2, a2^2, a3^2, a2*a3, a3*a1, a1*a2]^T.
    """
    alphas = direction_cosines(h, k, l, lattice=lattice)
    a1, a2, a3 = alphas[:, 0], alphas[:, 1], alphas[:, 2]
    V = np.column_stack([a1**2, a2**2, a3**2, a2 * a3, a3 * a1, a1 * a2])  # (N, 6)
    inv_E = np.einsum("ni,ij,nj->n", V, S_gpa_inv, V)
    if np.any(inv_E <= 0):
        raise SSMValidationError(
            "Computed 1/E_hkl ≤ 0 for one or more reflections. "
            "Please verify the signs, units, and symmetry of the elastic constants."
        )
    return 1.0 / inv_E


# ---------------------------------------------------------------------------
# Linear regression helper
# ---------------------------------------------------------------------------

def _linear_fit(x: np.ndarray, y: np.ndarray) -> dict[str, Any]:
    mask = np.isfinite(x) & np.isfinite(y)
    if int(np.sum(mask)) < 2:
        raise SSMValidationError("At least 2 finite data points are required for linear regression.")
    xf = x[mask]
    yf = y[mask]
    if np.allclose(xf, xf[0]):
        raise SSMValidationError("All x-axis values are identical; linear regression cannot be performed.")

    reg = stats.linregress(xf, yf)
    slope = float(reg.slope)
    intercept = float(reg.intercept)
    r_squared = float(reg.rvalue ** 2)
    slope_err = float(reg.stderr) if reg.stderr is not None and math.isfinite(reg.stderr) else 0.0
    intercept_err = (
        float(reg.intercept_stderr)
        if getattr(reg, "intercept_stderr", None) is not None and math.isfinite(reg.intercept_stderr)
        else 0.0
    )
    y_fit = slope * x + intercept
    return {
        "slope": slope,
        "intercept": intercept,
        "r_squared": r_squared,
        "slope_stderr": slope_err,
        "intercept_stderr": intercept_err,
        "y_fit": y_fit,
    }


def _make_model_figure(
    x: np.ndarray,
    y: np.ndarray,
    y_fit: np.ndarray,
    model_label: str,
    title_text: str,
    x_title: str,
    y_title: str,
    hover_labels: list[str],
) -> dict[str, Any]:
    order = np.argsort(x)
    xs = x[order]
    ys = y[order]
    yfs = y_fit[order]
    hl = [hover_labels[i] for i in order]

    return {
        "data": [
            {
                "x": xs.tolist(),
                "y": ys.tolist(),
                "mode": "markers",
                "name": f"{model_label} (Experimental)",
                "text": hl,
                "hovertemplate": "%{text}<br>x = %{x:.5g}<br>y = %{y:.5g}<extra></extra>",
                "marker": {"size": 9, "color": "#0d6efd"},
            },
            {
                "x": xs.tolist(),
                "y": yfs.tolist(),
                "mode": "lines",
                "name": "Linear Fit",
                "line": {"color": "#dc3545", "width": 2.5},
            },
        ],
        "layout": {
            "title": {
                "text": title_text,
                "x": 0.5,
                "xanchor": "center",
                "font": {"size": 16},
            },
            "xaxis": {"title": x_title},
            "yaxis": {"title": y_title},
            "hovermode": "closest",
            "template": "plotly_white",
            "legend": {"x": 0.02, "y": 0.98},
        },
    }


# ---------------------------------------------------------------------------
# Isotropic models: WHP-UDM, SSP-UDM, HWP-UDM
# ---------------------------------------------------------------------------

def fit_isotropic_model(
    model: str,
    two_theta_deg: np.ndarray,
    fwhm_obs_deg: np.ndarray,
    wavelength_nm: float,
    shape_factor: float,
    inst_state: dict[str, Any] | None = None,
    deconv_mode: str = "auto",
    wavelength_label: str = "",
) -> dict[str, Any]:
    """Run one of the isotropic microstructural models: WHP, SSP, or HWP."""
    if not (math.isfinite(shape_factor) and shape_factor > 0):
        raise SSMValidationError("Shape factor (K) must be a positive number (typically 0.9).")
    if not (math.isfinite(wavelength_nm) and wavelength_nm > 0):
        raise SSMValidationError("Wavelength (λ) must be positive.")

    model_key = model.strip().upper()
    profile_map = {"WHP": "lorentzian", "SSP": "gaussian", "HWP": "voigt"}
    if model_key not in profile_map:
        raise SSMValidationError(f"Unknown isotropic model '{model}'. Expected WHP, SSP, or HWP.")

    fwhm_corr_all, fwhm_inst_all, valid_mask, deconv_used, warnings = deconvolve_fwhm(
        two_theta_deg, fwhm_obs_deg, inst_state, deconv_mode, profile_map[model_key]
    )

    tth = np.asarray(two_theta_deg, dtype=float)[valid_mask]
    fw_obs = np.asarray(fwhm_obs_deg, dtype=float)[valid_mask]
    fw_inst = fwhm_inst_all[valid_mask]
    fw_corr = fwhm_corr_all[valid_mask]

    theta = np.deg2rad(tth / 2.0)
    beta = np.deg2rad(fw_corr)
    d_nm = wavelength_nm / (2.0 * np.sin(theta))
    d_star = 1.0 / d_nm
    beta_star = beta * np.cos(theta) / wavelength_nm

    size_err: float | None = None
    strain_err: float | None = None

    if model_key == "WHP":
        model_label = "WHP-UDM"
        x = 4.0 * np.sin(theta) / wavelength_nm
        y = beta_star
        reg = _linear_fit(x, y)
        slope, intercept = reg["slope"], reg["intercept"]
        if intercept <= 0:
            warnings.append(
                f"Linear intercept is non-positive ({intercept:.4e} nm⁻¹); crystallite size ⟨D⟩ is physically undefined."
            )
            size_nm = None
        else:
            size_nm = shape_factor / intercept
            size_err = (shape_factor / (intercept**2)) * reg["intercept_stderr"]
        strain = slope
        strain_err = reg["slope_stderr"]
        if strain < 0:
            warnings.append(
                "Negative slope (compressive/artifactual microstrain) detected in WHP-UDM fit."
            )
        strain_name = "Microstrain ⟨ε⟩"
        x_title = "4 sin(θ) / λ  (nm⁻¹)"
        y_title = "β cos(θ) / λ  (nm⁻¹)"

    elif model_key == "SSP":
        model_label = "SSP-UDM"
        x = d_nm**2
        y = (d_nm * beta_star) ** 2
        reg = _linear_fit(x, y)
        slope, intercept = reg["slope"], reg["intercept"]
        if slope <= 0:
            warnings.append(
                f"Linear slope is non-positive ({slope:.4e} nm⁻²); crystallite size ⟨D⟩ is physically undefined."
            )
            size_nm = None
        else:
            size_nm = shape_factor / math.sqrt(slope)
            size_err = 0.5 * size_nm * (reg["slope_stderr"] / slope)
        if intercept < 0:
            warnings.append(
                f"Linear intercept is negative ({intercept:.4e}); RMS microstrain ⟨ε⟩_rms cannot be extracted as a real number."
            )
            strain = None
        else:
            strain = math.sqrt(intercept / (2.0 * math.pi))
            strain_err = (reg["intercept_stderr"] / (4.0 * math.pi * strain)) if strain > 0 else 0.0
        strain_name = "RMS Microstrain ⟨ε⟩_rms"
        x_title = "d²  (nm²)"
        y_title = "(d · β cos(θ) / λ)²"

    else:  # HWP
        model_label = "HWP-UDM"
        x = beta_star / (d_star**2)
        y = (beta_star / d_star) ** 2
        reg = _linear_fit(x, y)
        slope, intercept = reg["slope"], reg["intercept"]
        if slope <= 0:
            warnings.append(
                f"Linear slope is non-positive ({slope:.4e} nm⁻¹); crystallite size ⟨D⟩ is physically undefined."
            )
            size_nm = None
        else:
            size_nm = shape_factor / slope
            size_err = (shape_factor / (slope**2)) * reg["slope_stderr"]
        if intercept < 0:
            warnings.append(
                f"Linear intercept is negative ({intercept:.4e}); microstrain ⟨ε⟩ cannot be extracted as a real number."
            )
            strain = None
        else:
            strain = 0.5 * math.sqrt(intercept)
            strain_err = (reg["intercept_stderr"] / (8.0 * strain)) if strain > 0 else 0.0
        strain_name = "Microstrain ⟨ε⟩"
        x_title = "β* / d*²  (nm)"
        y_title = "(β* / d*)²"

    d_str = f"{size_nm:.2f} nm" if size_nm is not None else "N/A"
    e_str = f"{strain:.2e}" if strain is not None else "N/A"
    title_text = f"{model_label} — ⟨D⟩ = {d_str}   |   ε = {e_str}   |   R² = {reg['r_squared']:.4f}"

    hover_labels = [f"2θ = {a:.3f}°, d = {dn:.4f} nm" for a, dn in zip(tth, d_nm)]
    figure = _make_model_figure(x, y, reg["y_fit"], model_label, title_text, x_title, y_title, hover_labels)

    rows = []
    for i in range(len(tth)):
        rows.append(
            {
                "two_theta": float(tth[i]),
                "d_nm": float(d_nm[i]),
                "fwhm_obs": float(fw_obs[i]),
                "fwhm_inst": float(fw_inst[i]),
                "fwhm_corr": float(fw_corr[i]),
                "x": float(x[i]),
                "y": float(y[i]),
                "y_fit": float(reg["y_fit"][i]),
            }
        )

    return {
        "kind": "isotropic",
        "model": model_label,
        "wavelength_nm": wavelength_nm,
        "wavelength_label": wavelength_label or f"{wavelength_nm:.6f} nm",
        "shape_factor": shape_factor,
        "deconv_method": deconv_used,
        "size_nm": size_nm,
        "size_stderr_nm": size_err,
        "strain": strain,
        "strain_stderr": strain_err,
        "strain_name": strain_name,
        "r_squared": reg["r_squared"],
        "slope": reg["slope"],
        "intercept": reg["intercept"],
        "slope_stderr": reg["slope_stderr"],
        "intercept_stderr": reg["intercept_stderr"],
        "n_peaks_used": int(len(tth)),
        "warnings": warnings,
        "rows": rows,
        "figure": figure,
    }


# ---------------------------------------------------------------------------
# Anisotropic models: WHP-UDSM, WHP-UDEDM, SSP-UDSM
# ---------------------------------------------------------------------------

def fit_anisotropic_model(
    model: str,
    two_theta_deg: np.ndarray,
    fwhm_obs_deg: np.ndarray,
    h: np.ndarray,
    k: np.ndarray,
    l: np.ndarray,
    wavelength_nm: float,
    shape_factor: float,
    S_gpa_inv: np.ndarray,
    lattice: dict[str, float] | None = None,
    crystal_system: str = "cubic",
    inst_state: dict[str, Any] | None = None,
    deconv_mode: str = "auto",
    wavelength_label: str = "",
    extra_warnings: list[str] | None = None,
) -> dict[str, Any]:
    """Run one of the anisotropic models: WHP-UDSM, WHP-UDEDM, or SSP-UDSM."""
    if not (math.isfinite(shape_factor) and shape_factor > 0):
        raise SSMValidationError("Shape factor (K) must be a positive number (typically 0.9).")
    if not (math.isfinite(wavelength_nm) and wavelength_nm > 0):
        raise SSMValidationError("Wavelength (λ) must be positive.")

    alias_map = {
        "UDSM": "WHP-UDSM",
        "WHP-UDSM": "WHP-UDSM",
        "UDEDM": "WHP-UDEDM",
        "WHP-UDEDM": "WHP-UDEDM",
        "UDSM - SSP": "SSP-UDSM",
        "SSP-UDSM": "SSP-UDSM",
    }
    model_key = alias_map.get(model.strip().upper())
    if not model_key:
        raise SSMValidationError(f"Unknown anisotropic model '{model}'. Expected WHP-UDSM, WHP-UDEDM, or SSP-UDSM.")

    profile = "gaussian" if model_key == "SSP-UDSM" else "lorentzian"
    fwhm_corr_all, fwhm_inst_all, valid_mask, deconv_used, warnings = deconvolve_fwhm(
        two_theta_deg, fwhm_obs_deg, inst_state, deconv_mode, profile
    )
    if extra_warnings:
        warnings = list(extra_warnings) + warnings

    tth = np.asarray(two_theta_deg, dtype=float)[valid_mask]
    fw_obs = np.asarray(fwhm_obs_deg, dtype=float)[valid_mask]
    fw_inst = fwhm_inst_all[valid_mask]
    fw_corr = fwhm_corr_all[valid_mask]
    hv = np.asarray(h, dtype=float)[valid_mask]
    kv = np.asarray(k, dtype=float)[valid_mask]
    lv = np.asarray(l, dtype=float)[valid_mask]

    E_gpa = compute_youngs_modulus_gpa(hv, kv, lv, S_gpa_inv, lattice=lattice)

    theta = np.deg2rad(tth / 2.0)
    beta = np.deg2rad(fw_corr)
    d_nm = wavelength_nm / (2.0 * np.sin(theta))
    beta_star = beta * np.cos(theta) / wavelength_nm

    size_err: float | None = None
    extra_metric_name = ""
    extra_metric_val: float | None = None
    extra_metric_unit = ""

    if model_key == "WHP-UDSM":
        # beta* = K/<D> + sigma * (4 sin(theta) / (lambda * E_hkl))
        x = 4.0 * np.sin(theta) / (wavelength_nm * E_gpa)
        y = beta_star
        reg = _linear_fit(x, y)
        slope, intercept = reg["slope"], reg["intercept"]
        if intercept <= 0:
            warnings.append(
                f"Linear intercept is non-positive ({intercept:.4e} nm⁻¹); crystallite size ⟨D⟩ is physically undefined."
            )
            size_nm = None
        else:
            size_nm = shape_factor / intercept
            size_err = (shape_factor / (intercept**2)) * reg["intercept_stderr"]

        sigma_gpa = slope  # same units as E_gpa (GPa)
        sigma_mpa = sigma_gpa * 1000.0
        eps_hkl = sigma_gpa / E_gpa
        strain = float(np.mean(eps_hkl))
        strain_err = float(np.mean(reg["slope_stderr"] / E_gpa))
        if sigma_gpa < 0:
            warnings.append("Negative slope (compressive/artifactual lattice stress σ) detected in WHP-UDSM fit.")
        extra_metric_name = "Uniform Stress (σ)"
        extra_metric_val = sigma_mpa
        extra_metric_unit = "MPa"
        strain_name = "Mean Microstrain ⟨ε⟩"
        x_title = "4 sin(θ) / (λ · E_hkl)  (nm⁻¹·GPa⁻¹)"
        y_title = "β cos(θ) / λ  (nm⁻¹)"

    elif model_key == "WHP-UDEDM":
        # beta* = K/<D> + sqrt(u) * (4 sqrt(2) sin(theta) / (lambda * sqrt(E_hkl)))
        x = 4.0 * math.sqrt(2.0) * np.sin(theta) / (wavelength_nm * np.sqrt(E_gpa))
        y = beta_star
        reg = _linear_fit(x, y)
        slope, intercept = reg["slope"], reg["intercept"]
        if intercept <= 0:
            warnings.append(
                f"Linear intercept is non-positive ({intercept:.4e} nm⁻¹); crystallite size ⟨D⟩ is physically undefined."
            )
            size_nm = None
        else:
            size_nm = shape_factor / intercept
            size_err = (shape_factor / (intercept**2)) * reg["intercept_stderr"]

        if slope < 0:
            warnings.append(
                "Negative slope detected in WHP-UDEDM fit; √u < 0 is non-physical, so strain energy density u cannot be extracted."
            )
            u_kj_m3 = None
            eps_hkl = np.full_like(E_gpa, np.nan)
            strain = None
            strain_err = None
        else:
            u_gpa = slope**2  # GPa = GJ/m^3 = 10^6 kJ/m^3
            u_kj_m3 = u_gpa * 1e6
            eps_hkl = np.sqrt(2.0 * u_gpa / E_gpa)
            strain = float(np.mean(eps_hkl))
            strain_err = float(np.mean(reg["slope_stderr"] * np.sqrt(2.0 / E_gpa)))
        extra_metric_name = "Energy Density (u)"
        extra_metric_val = u_kj_m3
        extra_metric_unit = "kJ/m³"
        strain_name = "Mean Microstrain ⟨ε⟩"
        x_title = "4√2 sin(θ) / (λ · √E_hkl)  (nm⁻¹·GPa⁻¹/²)"
        y_title = "β cos(θ) / λ  (nm⁻¹)"

    else:  # SSP-UDSM
        # (E_hkl * d * beta*)^2 = (K/<D>)^2 * (E_hkl * d)^2 + 2*pi * sigma_rms^2
        x = (E_gpa * d_nm) ** 2
        y = (E_gpa * d_nm * beta_star) ** 2
        reg = _linear_fit(x, y)
        slope, intercept = reg["slope"], reg["intercept"]
        if slope <= 0:
            warnings.append(
                f"Linear slope is non-positive ({slope:.4e} nm⁻²); crystallite size ⟨D⟩ is physically undefined."
            )
            size_nm = None
        else:
            size_nm = shape_factor / math.sqrt(slope)
            size_err = 0.5 * size_nm * (reg["slope_stderr"] / slope)

        if intercept < 0:
            warnings.append(
                f"Linear intercept is negative ({intercept:.4e} GPa²); RMS stress σ_rms and microstrain cannot be extracted."
            )
            sigma_rms_mpa = None
            eps_hkl = np.full_like(E_gpa, np.nan)
            strain = None
            strain_err = None
        else:
            sigma_rms_gpa = math.sqrt(intercept / (2.0 * math.pi))
            sigma_rms_mpa = sigma_rms_gpa * 1000.0
            eps_hkl = sigma_rms_gpa / E_gpa
            strain = float(np.mean(eps_hkl))
            sigma_err_gpa = (reg["intercept_stderr"] / (4.0 * math.pi * sigma_rms_gpa)) if sigma_rms_gpa > 0 else 0.0
            strain_err = float(np.mean(sigma_err_gpa / E_gpa))
        extra_metric_name = "RMS Uniform Stress (σ_rms)"
        extra_metric_val = sigma_rms_mpa
        extra_metric_unit = "MPa"
        strain_name = "Mean RMS Microstrain ⟨ε⟩_rms"
        x_title = "(E_hkl · d)²  (GPa²·nm²)"
        y_title = "(E_hkl · d · β cos(θ) / λ)²  (GPa²)"

    d_str = f"{size_nm:.2f} nm" if size_nm is not None else "N/A"
    e_str = f"{strain:.2e}" if strain is not None else "N/A"
    title_text = f"{model_key} — ⟨D⟩ = {d_str}   |   ⟨ε⟩ = {e_str}   |   R² = {reg['r_squared']:.4f}"

    hover_labels = [
        f"({int(round(hi))} {int(round(ki))} {int(round(li))}) | 2θ = {a:.3f}° | E_hkl = {eg:.1f} GPa"
        for hi, ki, li, a, eg in zip(hv, kv, lv, tth, E_gpa)
    ]
    figure = _make_model_figure(x, y, reg["y_fit"], model_key, title_text, x_title, y_title, hover_labels)

    rows = []
    for i in range(len(tth)):
        rows.append(
            {
                "h": int(round(hv[i])) if abs(hv[i] - round(hv[i])) < 1e-6 else float(hv[i]),
                "k": int(round(kv[i])) if abs(kv[i] - round(kv[i])) < 1e-6 else float(kv[i]),
                "l": int(round(lv[i])) if abs(lv[i] - round(lv[i])) < 1e-6 else float(lv[i]),
                "two_theta": float(tth[i]),
                "d_nm": float(d_nm[i]),
                "fwhm_obs": float(fw_obs[i]),
                "fwhm_inst": float(fw_inst[i]),
                "fwhm_corr": float(fw_corr[i]),
                "E_hkl_GPa": float(E_gpa[i]),
                "epsilon_hkl": None if not math.isfinite(eps_hkl[i]) else float(eps_hkl[i]),
                "x": float(x[i]),
                "y": float(y[i]),
                "y_fit": float(reg["y_fit"][i]),
            }
        )

    return {
        "kind": "anisotropic",
        "model": model_key,
        "crystal_system": CRYSTAL_SYSTEMS.get(crystal_system, crystal_system),
        "wavelength_nm": wavelength_nm,
        "wavelength_label": wavelength_label or f"{wavelength_nm:.6f} nm",
        "shape_factor": shape_factor,
        "deconv_method": deconv_used,
        "size_nm": size_nm,
        "size_stderr_nm": size_err,
        "strain": strain,
        "strain_stderr": strain_err,
        "strain_name": strain_name,
        "extra_metric_name": extra_metric_name,
        "extra_metric_val": extra_metric_val,
        "extra_metric_unit": extra_metric_unit,
        "r_squared": reg["r_squared"],
        "slope": reg["slope"],
        "intercept": reg["intercept"],
        "slope_stderr": reg["slope_stderr"],
        "intercept_stderr": reg["intercept_stderr"],
        "n_peaks_used": int(len(tth)),
        "warnings": warnings,
        "rows": rows,
        "figure": figure,
    }


# ---------------------------------------------------------------------------
# Structured export formatters (in-memory, fixed format)
# ---------------------------------------------------------------------------

def export_instrumental_text(inst_result: dict[str, Any], fmt: str = "csv") -> str:
    """Format instrumental fit results as CSV or tab-separated TXT."""
    sep = "," if fmt == "csv" else "\t"
    st = inst_result["inst_state"]
    p = st["params"]

    buf = io.StringIO()
    buf.write(f"# Size Strain Model (SSM) — Instrumental Calibration Report\n")
    buf.write(f"# Fit Model: {st['fit_type'].upper()} | R^2 = {st['r_squared']:.6f} | RMSE = {st['rmse']:.6f} deg\n")
    buf.write(
        f"# Parameters: U={p['U']:.6e}, V={p['V']:.6e}, W={p['W']:.6e}, X={p['X']:.6e}, Y={p['Y']:.6e}\n"
    )
    buf.write(sep.join(["2-theta_deg", "theta_rad", "FWHM_obs_deg", "FWHM_fit_deg", "residual_deg"]) + "\n")

    for tth, obs, fit in zip(inst_result["two_theta"], inst_result["fwhm_obs"], inst_result["fwhm_fit"]):
        theta_rad = math.radians(tth / 2.0)
        res = obs - fit
        buf.write(sep.join([f"{tth:.6f}", f"{theta_rad:.6f}", f"{obs:.6f}", f"{fit:.6f}", f"{res:.6e}"]) + "\n")
    return buf.getvalue()


def export_model_text(result: dict[str, Any], fmt: str = "csv") -> str:
    """Format isotropic or anisotropic fit results as CSV or tab-separated TXT."""
    sep = "," if fmt == "csv" else "\t"
    buf = io.StringIO()

    buf.write(f"# Size Strain Model (SSM) — {result['model']} Analysis Report\n")
    buf.write(
        f"# Wavelength: {result['wavelength_label']} | Shape Factor K: {result['shape_factor']} "
        f"| Deconvolution: {result['deconv_method']}\n"
    )
    d_str = f"{result['size_nm']:.4f} +/- {result['size_stderr_nm']:.4f} nm" if result["size_nm"] is not None else "N/A"
    e_str = (
        f"{result['strain']:.6e} +/- {result['strain_stderr']:.6e}"
        if result["strain"] is not None and result["strain_stderr"] is not None
        else "N/A"
    )
    buf.write(f"# Average Crystallite Size <D>: {d_str}\n")
    buf.write(f"# {result['strain_name']}: {e_str}\n")
    if result.get("extra_metric_name"):
        ev = result.get("extra_metric_val")
        ev_str = f"{ev:.4f} {result['extra_metric_unit']}" if ev is not None else "N/A"
        buf.write(f"# {result['extra_metric_name']}: {ev_str}\n")
    buf.write(
        f"# Linear Fit: slope={result['slope']:.6e} (+/- {result['slope_stderr']:.6e}), "
        f"intercept={result['intercept']:.6e} (+/- {result['intercept_stderr']:.6e}), "
        f"R^2={result['r_squared']:.6f}\n"
    )

    if result["kind"] == "anisotropic":
        headers = [
            "h",
            "k",
            "l",
            "2-theta_deg",
            "d_nm",
            "FWHM_obs_deg",
            "FWHM_inst_deg",
            "FWHM_corr_deg",
            "E_hkl_GPa",
            "epsilon_hkl",
            "x_plot",
            "y_plot",
            "y_fit",
        ]
        buf.write(sep.join(headers) + "\n")
        for r in result["rows"]:
            eps_val = f"{r['epsilon_hkl']:.6e}" if r["epsilon_hkl"] is not None else "NaN"
            buf.write(
                sep.join(
                    [
                        str(r["h"]),
                        str(r["k"]),
                        str(r["l"]),
                        f"{r['two_theta']:.6f}",
                        f"{r['d_nm']:.6f}",
                        f"{r['fwhm_obs']:.6f}",
                        f"{r['fwhm_inst']:.6f}",
                        f"{r['fwhm_corr']:.6f}",
                        f"{r['E_hkl_GPa']:.4f}",
                        eps_val,
                        f"{r['x']:.6e}",
                        f"{r['y']:.6e}",
                        f"{r['y_fit']:.6e}",
                    ]
                )
                + "\n"
            )
    else:
        headers = [
            "2-theta_deg",
            "d_nm",
            "FWHM_obs_deg",
            "FWHM_inst_deg",
            "FWHM_corr_deg",
            "x_plot",
            "y_plot",
            "y_fit",
        ]
        buf.write(sep.join(headers) + "\n")
        for r in result["rows"]:
            buf.write(
                sep.join(
                    [
                        f"{r['two_theta']:.6f}",
                        f"{r['d_nm']:.6f}",
                        f"{r['fwhm_obs']:.6f}",
                        f"{r['fwhm_inst']:.6f}",
                        f"{r['fwhm_corr']:.6f}",
                        f"{r['x']:.6e}",
                        f"{r['y']:.6e}",
                        f"{r['y_fit']:.6e}",
                    ]
                )
                + "\n"
            )

    return buf.getvalue()
