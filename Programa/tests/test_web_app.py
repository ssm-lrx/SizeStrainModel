"""End-to-end Flask web application tests (routes, sessions, uploads, exports)."""

from __future__ import annotations

import io
from pathlib import Path
import sys

import pytest

PROGRAMA_DIR = Path(__file__).resolve().parent.parent
if str(PROGRAMA_DIR) not in sys.path:
    sys.path.insert(0, str(PROGRAMA_DIR))

flask = pytest.importorskip("flask")
import main as ssm_app  # noqa: E402


@pytest.fixture()
def client():
    ssm_app.app.config["TESTING"] = True
    with ssm_app.app.test_client() as c:
        yield c


def test_pages_render_200(client):
    for route in ("/", "/input_file", "/iso_model", "/aniso_model", "/help", "/hellp", "/health"):
        resp = client.get(route)
        assert resp.status_code == 200, f"Route {route} failed with {resp.status_code}"

    assert client.get("/health").get_json()["status"] == "ok"


def test_sample_downloads(client):
    r1 = client.get("/download/instrumental_data")
    assert r1.status_code == 200
    assert b"2-theta" in r1.data

    r2 = client.get("/download/experimental_data")
    assert r2.status_code == 200
    assert b"FWHM" in r2.data


def test_full_instrumental_isotropic_anisotropic_and_export_flow(client):
    inst_bytes = (PROGRAMA_DIR / "Instrumental_data.csv").read_bytes()
    exp_bytes = (PROGRAMA_DIR / "Experimental_data.csv").read_bytes()

    # 1. Upload & fit instrumental file
    resp_inst = client.post(
        "/import/instrumental-file",
        data={"wavelength": "Cu", "file": (io.BytesIO(inst_bytes), "Instrumental_data.csv")},
        content_type="multipart/form-data",
    )
    assert resp_inst.status_code == 200
    assert b"Instrumental Calibration Fit" in resp_inst.data
    assert b"SRM Loaded" in resp_inst.data

    # Export instrumental calibration
    resp_exp_inst = client.post("/Fit_inst", data={"format": "csv"})
    assert resp_exp_inst.status_code == 200
    assert b"2-theta_deg,theta_rad,FWHM_obs_deg,FWHM_fit_deg" in resp_exp_inst.data

    # 2. Run all 3 isotropic models
    for model in ("WHP", "SSP", "HWP"):
        resp = client.post(
            "/plot",
            data={
                "wavelength": "Cu",
                "formfactor": "0.9",
                "selecao_modelo": model,
                "deconv_mode": "auto",
                "file": (io.BytesIO(exp_bytes), "Experimental_data.csv"),
            },
            content_type="multipart/form-data",
        )
        assert resp.status_code == 200
        assert f"{model}-UDM".encode() in resp.data

    # Export isotropic report
    resp_export_iso = client.post("/export_experimental_data", data={"format": "csv"})
    assert resp_export_iso.status_code == 200
    assert b"HWP-UDM Analysis Report" in resp_export_iso.data
    assert b"FWHM_corr_deg" in resp_export_iso.data

    # 3. Run all 3 anisotropic models (with S and with C = S^-1)
    for model in ("WHP-UDSM", "WHP-UDEDM", "SSP-UDSM"):
        resp = client.post(
            "/plot_ani",
            data={
                "wavelength": "Cu",
                "formfactor": "0.9",
                "selecao_modelo": model,
                "deconv_mode": "auto",
                "crystal_system": "cubic",
                "elastic_type": "S",
                "elastic_unit": "TPa-1",
                "el_11": "6.8",
                "el_12": "-2.2",
                "el_44": "12.2",
                "file": (io.BytesIO(exp_bytes), "Experimental_data.csv"),
            },
            content_type="multipart/form-data",
        )
        assert resp.status_code == 200
        assert model.encode() in resp.data

    # Export anisotropic report
    resp_export_ani = client.post("/export_experimental_data", data={"format": "txt"})
    assert resp_export_ani.status_code == 200
    assert b"SSP-UDSM Analysis Report" in resp_export_ani.data
    assert b"E_hkl_GPa" in resp_export_ani.data

    # 4. Run anisotropic model with stiffness C (GPa) auto-inverted to S = C^-1
    resp_c = client.post(
        "/plot_ani",
        data={
            "wavelength": "Cu",
            "formfactor": "0.9",
            "selecao_modelo": "WHP-UDSM",
            "crystal_system": "cubic",
            "elastic_type": "C",
            "elastic_unit": "GPa",
            "el_11": "257.1",
            "el_12": "150.0",
            "el_44": "82.0",
            "file": (io.BytesIO(exp_bytes), "Experimental_data.csv"),
        },
        content_type="multipart/form-data",
    )
    assert resp_c.status_code == 200
    assert b"WHP-UDSM Analysis Results" in resp_c.data


def test_session_isolation_between_two_users():
    ssm_app.app.config["TESTING"] = True
    inst_bytes = (PROGRAMA_DIR / "Instrumental_data.csv").read_bytes()

    with ssm_app.app.test_client() as user_a, ssm_app.app.test_client() as user_b:
        # User A uploads instrumental file
        r_a = user_a.post(
            "/import/instrumental-file",
            data={"wavelength": "Cu", "file": (io.BytesIO(inst_bytes), "srm_a.csv")},
            content_type="multipart/form-data",
        )
        assert r_a.status_code == 200
        assert b"SRM Loaded" in r_a.data

        # User B must NOT see User A's SRM calibration!
        r_b = user_b.get("/iso_model")
        assert r_b.status_code == 200
        assert b"No SRM Loaded" in r_b.data
        assert b"srm_a.csv" not in r_b.data


def test_friendly_validation_errors_no_500(client):
    # Missing file
    r1 = client.post("/plot", data={"wavelength": "Cu", "formfactor": "0.9", "selecao_modelo": "WHP"}, follow_redirects=True)
    assert r1.status_code == 200
    assert b"Please upload" in r1.data

    # Bad CSV columns
    r2 = client.post(
        "/plot",
        data={
            "wavelength": "Cu",
            "formfactor": "0.9",
            "selecao_modelo": "WHP",
            "file": (io.BytesIO(b"foo,bar\n1,2\n3,4\n"), "bad.csv"),
        },
        content_type="multipart/form-data",
        follow_redirects=True,
    )
    assert r2.status_code == 200
    assert b"Missing required column" in r2.data


def test_reset_session_clears_all_data(client):
    inst_bytes = (PROGRAMA_DIR / "Instrumental_data.csv").read_bytes()
    exp_bytes = (PROGRAMA_DIR / "Experimental_data.csv").read_bytes()

    # Load instrumental calibration + run anisotropic analysis (which also persists elastic constants)
    r_inst = client.post(
        "/import/instrumental-file",
        data={"wavelength": "Cu", "file": (io.BytesIO(inst_bytes), "srm.csv")},
        content_type="multipart/form-data",
    )
    assert r_inst.status_code == 200 and b"SRM Loaded" in r_inst.data

    r_ani = client.post(
        "/plot_ani",
        data={
            "wavelength": "Cu",
            "formfactor": "0.9",
            "selecao_modelo": "WHP-UDSM",
            "crystal_system": "cubic",
            "elastic_type": "S",
            "elastic_unit": "TPa-1",
            "el_11": "6.8",
            "el_12": "-2.2",
            "el_44": "12.2",
            "file": (io.BytesIO(exp_bytes), "Experimental_data.csv"),
        },
        content_type="multipart/form-data",
    )
    assert r_ani.status_code == 200

    # Reset everything in one click
    r_reset = client.post("/reset_session", follow_redirects=True)
    assert r_reset.status_code == 200
    assert b"All loaded data" in r_reset.data
    assert b"No SRM Loaded" in r_reset.data

    # Elastic constants must be reset and previous export must be gone
    r_aniso_page = client.get("/aniso_model")
    assert b'"11": 6.8' not in r_aniso_page.data

    r_export = client.post("/export_experimental_data", data={"format": "csv"}, follow_redirects=True)
    assert b"No model analysis result is available" in r_export.data
