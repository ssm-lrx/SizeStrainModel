"""Unit tests for ssm_core.py verifying physics, math, crystal elasticity, and real data."""

from __future__ import annotations

import math
from pathlib import Path
import sys

import numpy as np
import pytest

PROGRAMA_DIR = Path(__file__).resolve().parent.parent
if str(PROGRAMA_DIR) not in sys.path:
    sys.path.insert(0, str(PROGRAMA_DIR))

import ssm_core as core


# ---------------------------------------------------------------------------
# 1. Wavelength & CSV parsing
# ---------------------------------------------------------------------------

def test_wavelength_resolution():
    wl_cu, _ = core.resolve_wavelength("Cu")
    assert math.isclose(wl_cu, 0.154056, rel_tol=1e-9)

    wl_cr, _ = core.resolve_wavelength("Cr")
    assert math.isclose(wl_cr, 0.228970, rel_tol=1e-9)

    wl_ag, _ = core.resolve_wavelength("Ag")
    assert math.isclose(wl_ag, 0.055941, rel_tol=1e-9)

    wl_custom, _ = core.resolve_wavelength("Custom", "0.100000")
    assert math.isclose(wl_custom, 0.1, rel_tol=1e-9)

    with pytest.raises(core.SSMValidationError):
        core.resolve_wavelength("Custom", "-0.1")


def test_parse_real_csv_files():
    inst_bytes = (PROGRAMA_DIR / "Instrumental_data.csv").read_bytes()
    inst_data = core.parse_diffraction_csv(inst_bytes, require_hkl=False)
    assert len(inst_data["two_theta"]) == 26
    assert len(inst_data["fwhm"]) == 26

    exp_bytes = (PROGRAMA_DIR / "Experimental_data.csv").read_bytes()
    exp_data = core.parse_diffraction_csv(exp_bytes, require_hkl=True)
    assert len(exp_data["two_theta"]) == 7
    assert "h" in exp_data and "k" in exp_data and "l" in exp_data


def test_parse_semicolon_and_validation_errors():
    semicolon_csv = "2-theta;FWHM;h;k;l\n20.0;0.30;1;0;0\n40.0;0.45;2;0;0\n"
    parsed = core.parse_diffraction_csv(semicolon_csv, require_hkl=True)
    assert np.allclose(parsed["two_theta"], [20.0, 40.0])

    with pytest.raises(core.SSMValidationError):
        core.parse_diffraction_csv("colA,colB\n1,2\n3,4\n")

    with pytest.raises(core.SSMValidationError):
        core.parse_diffraction_csv("2-theta,FWHM,h,k,l\n20,0.2,0,0,0\n40,0.3,1,0,0\n", require_hkl=True)


# ---------------------------------------------------------------------------
# 2. Instrumental fit & deconvolution
# ---------------------------------------------------------------------------

def test_instrumental_fit_on_srm660():
    inst_data = core.parse_diffraction_csv((PROGRAMA_DIR / "Instrumental_data.csv").read_bytes())
    res = core.fit_instrumental_file(inst_data["two_theta"], inst_data["fwhm"], wavelength_label="Cu Kα1")
    st = res["inst_state"]
    assert st["r_squared"] > 0.999
    assert st["rmse"] < 0.002

    # Evaluate at arbitrary angles (not just SRM angles)
    eval_fwhm = core.evaluate_instrumental_fwhm(np.array([25.0, 60.0, 100.0]), st)
    assert np.all(eval_fwhm > 0.08) and np.all(eval_fwhm < 0.15)


# ---------------------------------------------------------------------------
# 3. Exact synthetic recovery for all 3 isotropic models
# ---------------------------------------------------------------------------

def test_whp_udm_exact_recovery():
    wl = 0.154056
    K = 0.9
    D_true = 25.0
    eps_true = 2.5e-3
    tth = np.array([20.0, 32.0, 45.0, 58.0, 72.0, 88.0])
    theta = np.deg2rad(tth / 2.0)
    beta_rad = (K * wl) / (D_true * np.cos(theta)) + 4.0 * eps_true * np.tan(theta)
    fwhm_deg = np.rad2deg(beta_rad)

    res = core.fit_isotropic_model("WHP", tth, fwhm_deg, wl, K, inst_state=None, deconv_mode="none")
    assert math.isclose(res["size_nm"], D_true, rel_tol=1e-7)
    assert math.isclose(res["strain"], eps_true, rel_tol=1e-7)
    assert math.isclose(res["r_squared"], 1.0, rel_tol=1e-9)


def test_ssp_udm_exact_recovery():
    wl = 0.154056
    K = 0.9
    D_true = 18.0
    eps_rms_true = 1.8e-3
    eps_stokes = eps_rms_true * math.sqrt(math.pi / 2.0)
    tth = np.array([22.0, 35.0, 48.0, 62.0, 78.0])
    theta = np.deg2rad(tth / 2.0)
    beta_D = (K * wl) / (D_true * np.cos(theta))
    beta_e = 4.0 * eps_stokes * np.tan(theta)
    beta_rad = np.sqrt(beta_D**2 + beta_e**2)
    fwhm_deg = np.rad2deg(beta_rad)

    res = core.fit_isotropic_model("SSP", tth, fwhm_deg, wl, K, inst_state=None, deconv_mode="none")
    assert math.isclose(res["size_nm"], D_true, rel_tol=1e-7)
    assert math.isclose(res["strain"], eps_rms_true, rel_tol=1e-7)
    assert math.isclose(res["r_squared"], 1.0, rel_tol=1e-9)


def test_hwp_udm_exact_recovery():
    wl = 0.154056
    K = 0.9
    D_true = 30.0
    eps_true = 1.5e-3
    tth = np.array([20.0, 35.0, 50.0, 68.0, 85.0])
    theta = np.deg2rad(tth / 2.0)
    beta_D = (K * wl) / (D_true * np.cos(theta))
    beta_e = 4.0 * eps_true * np.tan(theta)
    # Solve beta^2 - beta_D * beta - beta_e^2 = 0 (positive root)
    beta_rad = 0.5 * (beta_D + np.sqrt(beta_D**2 + 4.0 * beta_e**2))
    fwhm_deg = np.rad2deg(beta_rad)

    res = core.fit_isotropic_model("HWP", tth, fwhm_deg, wl, K, inst_state=None, deconv_mode="none")
    assert math.isclose(res["size_nm"], D_true, rel_tol=1e-7)
    assert math.isclose(res["strain"], eps_true, rel_tol=1e-7)
    assert math.isclose(res["r_squared"], 1.0, rel_tol=1e-9)


# ---------------------------------------------------------------------------
# 4. Elasticity: S vs C = S^-1, Nye analytical formulas, direction cosines
# ---------------------------------------------------------------------------

def test_cubic_youngs_modulus_and_c_inversion():
    # CoFe2O4 compliance from the paper (TPa^-1)
    vals_s = {"11": 6.8, "12": -2.2, "44": 12.2}
    S_gpa_inv, _ = core.prepare_compliance_gpa_inv("cubic", vals_s, input_type="S", unit="TPa-1")

    h = np.array([1, 1, 1, 2], dtype=float)
    k = np.array([0, 1, 1, 1], dtype=float)
    l = np.array([0, 0, 1, 0], dtype=float)
    E = core.compute_youngs_modulus_gpa(h, k, l, S_gpa_inv)

    # Analytical cubic formula: 1/E = s11 - 2*(s11 - s12 - s44/2) * (h2k2+k2l2+l2h2)/(h2+k2+l2)^2
    s11, s12, s44 = 6.8e-3, -2.2e-3, 12.2e-3
    inv_E_expected = s11 - 2.0 * (s11 - s12 - 0.5 * s44) * (
        (h**2 * k**2 + k**2 * l**2 + l**2 * h**2) / (h**2 + k**2 + l**2) ** 2
    )
    assert np.allclose(E, 1.0 / inv_E_expected, rtol=1e-12)

    # Now invert S to C (GPa) and feed C back through prepare_compliance_gpa_inv
    C_gpa = np.linalg.inv(S_gpa_inv)
    vals_c = {"11": float(C_gpa[0, 0]), "12": float(C_gpa[0, 1]), "44": float(C_gpa[3, 3])}
    S_roundtrip, _ = core.prepare_compliance_gpa_inv("cubic", vals_c, input_type="C", unit="GPa")
    assert np.allclose(S_roundtrip, S_gpa_inv, rtol=1e-10)


def test_hexagonal_and_trigonal_c_to_s_symmetry():
    # Typical alpha-quartz / trigonal-high stiffness in GPa
    vals_c = {"11": 86.7, "12": 7.0, "13": 11.9, "33": 107.2, "44": 57.9, "14": -17.9}
    S_from_c, _ = core.prepare_compliance_gpa_inv("trigonal_high", vals_c, input_type="C", unit="GPa")

    # Verify Voigt compliance relations: s66 = 2*(s11 - s12), s56 = 2*s14
    assert math.isclose(S_from_c[5, 5], 2.0 * (S_from_c[0, 0] - S_from_c[0, 1]), rel_tol=1e-10)
    assert math.isclose(S_from_c[4, 5], 2.0 * S_from_c[0, 3], rel_tol=1e-10)

    # Hexagonal analytical E_hkl check (ZnO-like)
    vals_hex = {"11": 7.86, "12": -3.43, "13": -2.21, "33": 6.94, "44": 23.57}
    S_hex, _ = core.prepare_compliance_gpa_inv("hexagonal", vals_hex, input_type="S", unit="TPa-1")
    lat = {"a": 3.25, "b": 3.25, "c": 5.20, "alpha": 90.0, "beta": 90.0, "gamma": 120.0}
    h = np.array([1, 0, 1, 1], dtype=float)
    k = np.array([0, 0, 0, 1], dtype=float)
    l = np.array([0, 2, 1, 0], dtype=float)
    E_hex = core.compute_youngs_modulus_gpa(h, k, l, S_hex, lattice=lat)

    # Exact hexagonal formula in terms of alpha3 = (l/c) / sqrt(4/3*(h2+hk+k2)/a2 + l2/c2)
    a, c = 3.25, 5.20
    a3 = (l / c) / np.sqrt((4.0 / (3.0 * a**2)) * (h**2 + h * k + k**2) + (l / c) ** 2)
    inv_E_hex = (
        (1.0 - a3**2) ** 2 * 7.86e-3
        + (a3**4) * 6.94e-3
        + (a3**2) * (1.0 - a3**2) * (2.0 * (-2.21e-3) + 23.57e-3)
    )
    assert np.allclose(E_hex, 1.0 / inv_E_hex, rtol=1e-12)


# ---------------------------------------------------------------------------
# 5. Exact synthetic recovery for all 3 anisotropic models (WHP-UDSM, WHP-UDEDM, SSP-UDSM)
# ---------------------------------------------------------------------------

def test_whp_udsm_exact_recovery():
    wl = 0.154056
    K = 0.9
    D_true = 15.0
    sigma_true_gpa = 0.35  # 350 MPa
    vals_s = {"11": 6.8, "12": -2.2, "44": 12.2}
    S_gpa_inv, _ = core.prepare_compliance_gpa_inv("cubic", vals_s, input_type="S", unit="TPa-1")

    h = np.array([1, 2, 3, 2, 4, 4], dtype=float)
    k = np.array([1, 2, 1, 2, 0, 4], dtype=float)
    l = np.array([1, 0, 1, 2, 0, 0], dtype=float)
    tth = np.array([18.3, 30.1, 35.5, 37.1, 43.1, 62.6])
    E_gpa = core.compute_youngs_modulus_gpa(h, k, l, S_gpa_inv)
    eps_hkl = sigma_true_gpa / E_gpa

    theta = np.deg2rad(tth / 2.0)
    beta_rad = (K * wl) / (D_true * np.cos(theta)) + 4.0 * eps_hkl * np.tan(theta)
    fwhm_deg = np.rad2deg(beta_rad)

    res = core.fit_anisotropic_model(
        "WHP-UDSM", tth, fwhm_deg, h, k, l, wl, K, S_gpa_inv, crystal_system="cubic", deconv_mode="none"
    )
    assert math.isclose(res["size_nm"], D_true, rel_tol=1e-7)
    assert math.isclose(res["extra_metric_val"], sigma_true_gpa * 1000.0, rel_tol=1e-7)
    assert math.isclose(res["strain"], float(np.mean(eps_hkl)), rel_tol=1e-7)
    assert math.isclose(res["r_squared"], 1.0, rel_tol=1e-9)


def test_whp_udedm_exact_recovery():
    wl = 0.154056
    K = 0.9
    D_true = 12.0
    u_true_gpa = 2.0e-4  # 200 kJ/m^3
    vals_s = {"11": 6.8, "12": -2.2, "44": 12.2}
    S_gpa_inv, _ = core.prepare_compliance_gpa_inv("cubic", vals_s, input_type="S", unit="TPa-1")

    h = np.array([1, 2, 3, 2, 4, 4], dtype=float)
    k = np.array([1, 2, 1, 2, 0, 4], dtype=float)
    l = np.array([1, 0, 1, 2, 0, 0], dtype=float)
    tth = np.array([18.3, 30.1, 35.5, 37.1, 43.1, 62.6])
    E_gpa = core.compute_youngs_modulus_gpa(h, k, l, S_gpa_inv)
    eps_hkl = np.sqrt(2.0 * u_true_gpa / E_gpa)

    theta = np.deg2rad(tth / 2.0)
    beta_rad = (K * wl) / (D_true * np.cos(theta)) + 4.0 * eps_hkl * np.tan(theta)
    fwhm_deg = np.rad2deg(beta_rad)

    res = core.fit_anisotropic_model(
        "WHP-UDEDM", tth, fwhm_deg, h, k, l, wl, K, S_gpa_inv, crystal_system="cubic", deconv_mode="none"
    )
    assert math.isclose(res["size_nm"], D_true, rel_tol=1e-7)
    assert math.isclose(res["extra_metric_val"], u_true_gpa * 1e6, rel_tol=1e-7)
    assert math.isclose(res["strain"], float(np.mean(eps_hkl)), rel_tol=1e-7)
    assert math.isclose(res["r_squared"], 1.0, rel_tol=1e-9)


def test_ssp_udsm_exact_and_isotropic_consistency():
    wl = 0.154056
    K = 0.9
    D_true = 20.0
    sigma_rms_true_gpa = 0.25  # 250 MPa
    vals_s = {"11": 6.8, "12": -2.2, "44": 12.2}
    S_gpa_inv, _ = core.prepare_compliance_gpa_inv("cubic", vals_s, input_type="S", unit="TPa-1")

    h = np.array([1, 2, 3, 2, 4, 4], dtype=float)
    k = np.array([1, 2, 1, 2, 0, 4], dtype=float)
    l = np.array([1, 0, 1, 2, 0, 0], dtype=float)
    tth = np.array([18.3, 30.1, 35.5, 37.1, 43.1, 62.6])
    E_gpa = core.compute_youngs_modulus_gpa(h, k, l, S_gpa_inv)
    eps_rms_hkl = sigma_rms_true_gpa / E_gpa
    eps_stokes_hkl = eps_rms_hkl * math.sqrt(math.pi / 2.0)

    theta = np.deg2rad(tth / 2.0)
    beta_D = (K * wl) / (D_true * np.cos(theta))
    beta_e = 4.0 * eps_stokes_hkl * np.tan(theta)
    fwhm_deg = np.rad2deg(np.sqrt(beta_D**2 + beta_e**2))

    res = core.fit_anisotropic_model(
        "SSP-UDSM", tth, fwhm_deg, h, k, l, wl, K, S_gpa_inv, crystal_system="cubic", deconv_mode="none"
    )
    assert math.isclose(res["size_nm"], D_true, rel_tol=1e-7)
    assert math.isclose(res["extra_metric_val"], sigma_rms_true_gpa * 1000.0, rel_tol=1e-7)
    assert math.isclose(res["strain"], float(np.mean(eps_rms_hkl)), rel_tol=1e-7)
    assert math.isclose(res["r_squared"], 1.0, rel_tol=1e-9)

    # Check exact consistency with SSP-UDM when crystal is elastically isotropic: s44 = 2*(s11 - s12)
    vals_iso = {"11": 5.0, "12": -1.5, "44": 13.0}
    S_iso, _ = core.prepare_compliance_gpa_inv("cubic", vals_iso, input_type="S", unit="TPa-1")
    res_iso = core.fit_isotropic_model("SSP", tth, fwhm_deg, wl, K, deconv_mode="none")
    res_ani_iso = core.fit_anisotropic_model("SSP-UDSM", tth, fwhm_deg, h, k, l, wl, K, S_iso, deconv_mode="none")
    assert math.isclose(res_iso["size_nm"], res_ani_iso["size_nm"], rel_tol=1e-10)
    assert math.isclose(res_iso["strain"], res_ani_iso["strain"], rel_tol=1e-10)


# ---------------------------------------------------------------------------
# 6. Full end-to-end check on bundled sample CSVs + export formatting
# ---------------------------------------------------------------------------

def test_real_sample_files_all_models_and_exports():
    inst_data = core.parse_diffraction_csv((PROGRAMA_DIR / "Instrumental_data.csv").read_bytes())
    inst_res = core.fit_instrumental_file(inst_data["two_theta"], inst_data["fwhm"])
    inst_txt = core.export_instrumental_text(inst_res, fmt="csv")
    assert "2-theta_deg,theta_rad,FWHM_obs_deg,FWHM_fit_deg" in inst_txt

    exp_data = core.parse_diffraction_csv((PROGRAMA_DIR / "Experimental_data.csv").read_bytes(), require_hkl=True)
    wl, wl_label = core.resolve_wavelength("Cu")

    for model in ("WHP", "SSP", "HWP"):
        res = core.fit_isotropic_model(
            model,
            exp_data["two_theta"],
            exp_data["fwhm"],
            wl,
            0.9,
            inst_state=inst_res["inst_state"],
            wavelength_label=wl_label,
        )
        assert res["n_peaks_used"] == 7
        assert res["size_nm"] is not None and res["size_nm"] > 0
        csv_out = core.export_model_text(res, fmt="csv")
        assert "FWHM_corr_deg" in csv_out and res["model"] in csv_out

    S_gpa_inv, _ = core.prepare_compliance_gpa_inv("cubic", {"11": 6.8, "12": -2.2, "44": 12.2})
    for model in ("WHP-UDSM", "WHP-UDEDM", "SSP-UDSM"):
        res = core.fit_anisotropic_model(
            model,
            exp_data["two_theta"],
            exp_data["fwhm"],
            exp_data["h"],
            exp_data["k"],
            exp_data["l"],
            wl,
            0.9,
            S_gpa_inv,
            crystal_system="cubic",
            inst_state=inst_res["inst_state"],
            wavelength_label=wl_label,
        )
        assert res["n_peaks_used"] == 7
        assert res["size_nm"] is not None and res["size_nm"] > 0
        txt_out = core.export_model_text(res, fmt="txt")
        assert "E_hkl_GPa" in txt_out and res["model"] in txt_out
