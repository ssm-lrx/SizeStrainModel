"""
Flask web and desktop application for the Size-Strain Model (SSM).

Supports both production WSGI web deployment (gunicorn / waitress) and
standalone local/PyInstaller execution with isolated per-user sessions.
"""

from __future__ import annotations

import io
import json
import os
import secrets
import sys
import tempfile
import threading
import time
import webbrowser
from pathlib import Path
from typing import Any

from flask import (
    Flask,
    flash,
    jsonify,
    redirect,
    render_template,
    request,
    send_file,
    session,
    url_for,
)
from werkzeug.middleware.proxy_fix import ProxyFix

import ssm_core as core


def get_base_dir() -> Path:
    """Resolve resource base directory for both normal Python and PyInstaller bundles."""
    if getattr(sys, "frozen", False) and hasattr(sys, "_MEIPASS"):
        return Path(sys._MEIPASS)  # type: ignore[attr-defined]
    return Path(__file__).resolve().parent


BASE_DIR = get_base_dir()

SESSION_STORE_DIR = Path(tempfile.gettempdir()) / "ssm_web_sessions"
SESSION_STORE_DIR.mkdir(parents=True, exist_ok=True)


def _resolve_secret_key() -> str:
    env_key = os.environ.get("SSM_SECRET_KEY") or os.environ.get("SECRET_KEY")
    if env_key:
        return env_key
    key_file = SESSION_STORE_DIR / ".secret_key"
    try:
        if key_file.exists():
            stored = key_file.read_text(encoding="utf-8").strip()
            if len(stored) >= 32:
                return stored
        generated = secrets.token_hex(32)
        key_file.write_text(generated, encoding="utf-8")
        return generated
    except OSError:
        return secrets.token_hex(32)


app = Flask(
    __name__,
    template_folder=str(BASE_DIR / "templates"),
    static_folder=str(BASE_DIR / "static"),
)
app.wsgi_app = ProxyFix(app.wsgi_app, x_for=1, x_proto=1, x_host=1)  # type: ignore[method-assign]
app.secret_key = _resolve_secret_key()
app.config["MAX_CONTENT_LENGTH"] = 16 * 1024 * 1024  # 16 MB max upload

# Allow session cookies inside Hugging Face Spaces HTTPS iframe
if os.environ.get("SPACE_ID") or os.environ.get("SSM_IFRAME_COOKIES", "").lower() in ("1", "true", "yes"):
    app.config["SESSION_COOKIE_SAMESITE"] = "None"
    app.config["SESSION_COOKIE_SECURE"] = True


# ---------------------------------------------------------------------------
# Thread-safe, multi-worker-safe temporary session store (no global data leaks)
# ---------------------------------------------------------------------------

SESSION_TTL_SECONDS = 2 * 3600  # 2 hours
_CLEANUP_LOCK = threading.Lock()
_LAST_CLEANUP = 0.0


def _cleanup_expired_sessions() -> None:
    global _LAST_CLEANUP
    now = time.time()
    if now - _LAST_CLEANUP < 600:
        return
    with _CLEANUP_LOCK:
        if now - _LAST_CLEANUP < 600:
            return
        _LAST_CLEANUP = now
        try:
            for item in SESSION_STORE_DIR.glob("*.json"):
                try:
                    if now - item.stat().st_mtime > SESSION_TTL_SECONDS:
                        item.unlink(missing_ok=True)
                except OSError:
                    pass
        except OSError:
            pass


def _get_session_id() -> str:
    sid = session.get("sid")
    if not sid or not isinstance(sid, str) or not sid.isalnum():
        sid = secrets.token_hex(16)
        session["sid"] = sid
    return sid


def _session_file(sid: str) -> Path:
    return SESSION_STORE_DIR / f"{sid}.json"


def load_user_state() -> dict[str, Any]:
    _cleanup_expired_sessions()
    path = _session_file(_get_session_id())
    if not path.exists():
        return {}
    try:
        return json.loads(path.read_text(encoding="utf-8"))
    except Exception:
        return {}


def save_user_state(updates: dict[str, Any]) -> dict[str, Any]:
    state = load_user_state()
    state.update(updates)
    path = _session_file(_get_session_id())
    tmp_path = path.with_suffix(".tmp")
    tmp_path.write_text(json.dumps(state), encoding="utf-8")
    tmp_path.replace(path)
    return state


@app.context_processor
def inject_common_context() -> dict[str, Any]:
    """Expose instrumental status and standard metadata to all templates."""
    state = load_user_state()
    return {
        "inst_state": state.get("inst_state"),
        "wavelengths": core.WAVELENGTHS_NM,
        "crystal_systems": core.CRYSTAL_SYSTEMS,
    }


# ---------------------------------------------------------------------------
# Navigation & Help routes
# ---------------------------------------------------------------------------

@app.route("/")
def home():
    return render_template("home.html")


@app.route("/input_file")
def input_file():
    return render_template("input_file.html")


@app.route("/iso_model")
def iso_model():
    return render_template("iso_model.html")


@app.route("/aniso_model")
def aniso_model():
    state = load_user_state()
    saved_elastic = state.get("elastic_config") or {
        "crystal_system": "cubic",
        "input_type": "S",
        "unit": "TPa-1",
        "values": {},
        "lattice": {"a": 1.0, "b": 1.0, "c": 1.0, "alpha": 90.0, "beta": 90.0, "gamma": 90.0},
    }
    return render_template("aniso_model.html", saved_elastic=saved_elastic)


@app.route("/help")
@app.route("/hellp")
def help_page():
    return render_template("hellp.html")


@app.route("/health")
def health():
    return jsonify({"status": "ok", "app": "Size Strain Model"})


@app.route("/input_form", methods=["GET", "POST"])
def input_form_legacy():
    """Backward-compatible endpoint redirecting to the integrated anisotropic form."""
    return redirect(url_for("aniso_model"))


# ---------------------------------------------------------------------------
# Sample Data Downloads
# ---------------------------------------------------------------------------

@app.route("/download/instrumental_data")
def download_instrumental_data():
    path = BASE_DIR / "Instrumental_data.csv"
    if not path.exists():
        flash("Sample instrumental file not found on server.", "danger")
        return redirect(url_for("help_page"))
    return send_file(path, as_attachment=True, download_name="Instrumental_data.csv")


@app.route("/download/experimental_data")
def download_experimental_data():
    path = BASE_DIR / "Experimental_data.csv"
    if not path.exists():
        flash("Sample experimental file not found on server.", "danger")
        return redirect(url_for("help_page"))
    return send_file(path, as_attachment=True, download_name="Experimental_data.csv")


# ---------------------------------------------------------------------------
# Instrumental Calibration
# ---------------------------------------------------------------------------

@app.route("/import/instrumental-file", methods=["POST"])
def import_instrumental_file():
    uploaded_file = request.files.get("file")
    if not uploaded_file or not uploaded_file.filename:
        flash("Please choose a CSV/TXT instrumental file before fitting.", "warning")
        return redirect(url_for("input_file"))

    wl_code = request.form.get("wavelength", "Cu")
    custom_wl = request.form.get("custom_wavelength")

    try:
        _, wl_label = core.resolve_wavelength(wl_code, custom_wl)
        parsed = core.parse_diffraction_csv(uploaded_file.read(), require_hkl=False)
        result = core.fit_instrumental_file(
            parsed["two_theta"],
            parsed["fwhm"],
            wavelength_label=wl_label,
            filename=uploaded_file.filename,
        )
    except core.SSMValidationError as exc:
        flash(str(exc), "danger")
        return redirect(url_for("input_file"))
    except Exception as exc:
        flash(f"Unexpected error processing instrumental file: {exc}", "danger")
        return redirect(url_for("input_file"))

    save_user_state({"inst_state": result["inst_state"], "inst_result": result})
    return render_template(
        "Fit_inst.html",
        graphJSON=json.dumps(result["figure"]),
        inst_result=result,
    )


@app.route("/clear_instrumental", methods=["POST"])
def clear_instrumental():
    save_user_state({"inst_state": None, "inst_result": None})
    flash("Instrumental calibration cleared from your current session.", "info")
    return redirect(request.referrer or url_for("input_file"))


@app.route("/reset_session", methods=["POST"])
def reset_session():
    """Clear all loaded data (SRM calibration, elastic constants, and results) for the current session."""
    sid = session.get("sid")
    if sid and isinstance(sid, str) and sid.isalnum():
        try:
            _session_file(sid).unlink(missing_ok=True)
        except OSError:
            pass
    session["sid"] = secrets.token_hex(16)
    flash("All loaded data (instrumental calibration, elastic constants, and previous results) have been cleared.", "info")

    # Redirect back to safe GET pages; if user clicked from a POST result view, go to Input File
    ref = request.referrer or ""
    safe_targets = ("/input_file", "/iso_model", "/aniso_model", "/help", "/hellp")
    for target in safe_targets:
        if ref.endswith(target):
            return redirect(target)
    return redirect(url_for("input_file"))


@app.route("/Fit_inst", methods=["POST"])
@app.route("/export/instrumental", methods=["POST"])
def export_instrumental_file():
    state = load_user_state()
    inst_result = state.get("inst_result")
    if not inst_result:
        flash("No instrumental fit is available in this session. Please upload and fit an instrumental file first.", "warning")
        return redirect(url_for("input_file"))

    fmt = request.form.get("format", "csv").lower()
    if fmt not in ("csv", "txt"):
        fmt = "csv"

    text_content = core.export_instrumental_text(inst_result, fmt=fmt)
    mem = io.BytesIO(text_content.encode("utf-8"))
    mimetype = "text/csv; charset=utf-8" if fmt == "csv" else "text/plain; charset=utf-8"
    return send_file(
        mem,
        mimetype=mimetype,
        as_attachment=True,
        download_name=f"SSM_instrumental_fit.{fmt}",
    )


# ---------------------------------------------------------------------------
# Isotropic Model Analysis
# ---------------------------------------------------------------------------

def _parse_float(raw: str | None, field_name: str, default: float | None = None) -> float:
    if raw is None or raw.strip() == "":
        if default is not None:
            return default
        raise core.SSMValidationError(f"Field '{field_name}' is required.")
    try:
        return float(raw.strip().replace(",", "."))
    except ValueError as exc:
        raise core.SSMValidationError(f"Field '{field_name}' must be a valid number (got '{raw}').") from exc


@app.route("/plot", methods=["POST"])
def plot_isotropic():
    uploaded_file = request.files.get("file")
    if not uploaded_file or not uploaded_file.filename:
        flash("Please upload a CSV/TXT experimental diffraction file.", "warning")
        return redirect(url_for("iso_model"))

    wl_code = request.form.get("wavelength", "Cu")
    custom_wl = request.form.get("custom_wavelength")
    model = request.form.get("selecao_modelo", "WHP")
    deconv_mode = request.form.get("deconv_mode", "auto")

    try:
        wl_nm, wl_label = core.resolve_wavelength(wl_code, custom_wl)
        shape_factor = _parse_float(request.form.get("formfactor"), "Shape Factor (K)", default=0.9)
        parsed = core.parse_diffraction_csv(uploaded_file.read(), require_hkl=False)
        state = load_user_state()
        result = core.fit_isotropic_model(
            model=model,
            two_theta_deg=parsed["two_theta"],
            fwhm_obs_deg=parsed["fwhm"],
            wavelength_nm=wl_nm,
            shape_factor=shape_factor,
            inst_state=state.get("inst_state"),
            deconv_mode=deconv_mode,
            wavelength_label=wl_label,
        )
    except core.SSMValidationError as exc:
        flash(str(exc), "danger")
        return redirect(url_for("iso_model"))
    except Exception as exc:
        flash(f"Unexpected error while fitting isotropic model: {exc}", "danger")
        return redirect(url_for("iso_model"))

    save_user_state({"last_model_result": result})
    return render_template(
        "plot.html",
        graphJSON=json.dumps(result["figure"]),
        result=result,
    )


# ---------------------------------------------------------------------------
# Anisotropic Model Analysis
# ---------------------------------------------------------------------------

def _extract_elastic_and_lattice_from_form(form: Any) -> tuple[str, str, str, dict[str, float], dict[str, float]]:
    crystal_system = form.get("crystal_system", "cubic").strip()
    input_type = form.get("elastic_type", "S").strip().upper()
    default_unit = "TPa-1" if input_type == "S" else "GPa"
    unit = form.get("elastic_unit", default_unit).strip()

    values: dict[str, float] = {}
    for i in range(1, 7):
        for j in range(i, 7):
            key = f"{i}{j}"
            raw = form.get(f"el_{key}")
            if raw is not None and raw.strip() != "":
                values[key] = _parse_float(raw, f"{input_type.lower()}_{key}")

    lattice = {
        "a": _parse_float(form.get("lat_a"), "Lattice parameter a", default=1.0),
        "b": _parse_float(form.get("lat_b"), "Lattice parameter b", default=1.0),
        "c": _parse_float(form.get("lat_c"), "Lattice parameter c", default=1.0),
        "alpha": _parse_float(form.get("lat_alpha"), "Lattice angle α", default=90.0),
        "beta": _parse_float(form.get("lat_beta"), "Lattice angle β", default=90.0),
        "gamma": _parse_float(form.get("lat_gamma"), "Lattice angle γ", default=90.0),
    }

    # Enforce symmetry defaults for lattice parameters based on crystal system
    if crystal_system == "cubic":
        lattice["b"] = lattice["a"]
        lattice["c"] = lattice["a"]
        lattice["alpha"] = lattice["beta"] = lattice["gamma"] = 90.0
    elif crystal_system in ("tetragonal_high", "tetragonal_low"):
        lattice["b"] = lattice["a"]
        lattice["alpha"] = lattice["beta"] = lattice["gamma"] = 90.0
    elif crystal_system in ("hexagonal", "trigonal_high", "trigonal_low"):
        lattice["b"] = lattice["a"]
        lattice["alpha"] = lattice["beta"] = 90.0
        lattice["gamma"] = 120.0
    elif crystal_system == "orthorhombic":
        lattice["alpha"] = lattice["beta"] = lattice["gamma"] = 90.0
    elif crystal_system == "monoclinic":
        lattice["alpha"] = lattice["gamma"] = 90.0

    return crystal_system, input_type, unit, values, lattice


@app.route("/plot_ani", methods=["POST"])
def plot_anisotropic():
    uploaded_file = request.files.get("file")
    if not uploaded_file or not uploaded_file.filename:
        flash("Please upload a CSV/TXT experimental diffraction file with h, k, l columns.", "warning")
        return redirect(url_for("aniso_model"))

    wl_code = request.form.get("wavelength", "Cu")
    custom_wl = request.form.get("custom_wavelength")
    model = request.form.get("selecao_modelo", "WHP-UDSM")
    deconv_mode = request.form.get("deconv_mode", "auto")

    try:
        wl_nm, wl_label = core.resolve_wavelength(wl_code, custom_wl)
        shape_factor = _parse_float(request.form.get("formfactor"), "Shape Factor (K)", default=0.9)
        crystal_system, input_type, unit, values, lattice = _extract_elastic_and_lattice_from_form(request.form)

        # Persist elastic configuration in session even if CSV validation fails later
        save_user_state(
            {
                "elastic_config": {
                    "crystal_system": crystal_system,
                    "input_type": input_type,
                    "unit": unit,
                    "values": values,
                    "lattice": lattice,
                }
            }
        )

        S_gpa_inv, elastic_warnings = core.prepare_compliance_gpa_inv(
            crystal_system=crystal_system,
            values=values,
            input_type=input_type,
            unit=unit,
        )
        parsed = core.parse_diffraction_csv(uploaded_file.read(), require_hkl=True)
        state = load_user_state()
        result = core.fit_anisotropic_model(
            model=model,
            two_theta_deg=parsed["two_theta"],
            fwhm_obs_deg=parsed["fwhm"],
            h=parsed["h"],
            k=parsed["k"],
            l=parsed["l"],
            wavelength_nm=wl_nm,
            shape_factor=shape_factor,
            S_gpa_inv=S_gpa_inv,
            lattice=lattice,
            crystal_system=crystal_system,
            inst_state=state.get("inst_state"),
            deconv_mode=deconv_mode,
            wavelength_label=wl_label,
            extra_warnings=elastic_warnings,
        )
    except core.SSMValidationError as exc:
        flash(str(exc), "danger")
        return redirect(url_for("aniso_model"))
    except Exception as exc:
        flash(f"Unexpected error while fitting anisotropic model: {exc}", "danger")
        return redirect(url_for("aniso_model"))

    save_user_state({"last_model_result": result})
    return render_template(
        "plot.html",
        graphJSON=json.dumps(result["figure"]),
        result=result,
    )


@app.route("/export_experimental_data", methods=["POST"])
@app.route("/export/model", methods=["POST"])
def export_experimental_file():
    state = load_user_state()
    result = state.get("last_model_result")
    if not result:
        flash("No model analysis result is available to export in this session.", "warning")
        return redirect(url_for("home"))

    fmt = request.form.get("format", "csv").lower()
    if fmt not in ("csv", "txt"):
        fmt = "csv"

    text_content = core.export_model_text(result, fmt=fmt)
    mem = io.BytesIO(text_content.encode("utf-8"))
    safe_model = result["model"].replace(" ", "_")
    mimetype = "text/csv; charset=utf-8" if fmt == "csv" else "text/plain; charset=utf-8"
    return send_file(
        mem,
        mimetype=mimetype,
        as_attachment=True,
        download_name=f"SSM_{safe_model}_results.{fmt}",
    )


# ---------------------------------------------------------------------------
# Entry point: supports both web server and local desktop / PyInstaller mode
# ---------------------------------------------------------------------------

def run_server() -> None:
    if "--check" in sys.argv:
        required = [
            BASE_DIR / "templates" / "home.html",
            BASE_DIR / "static" / "styles.css",
            BASE_DIR / "Instrumental_data.csv",
            BASE_DIR / "Experimental_data.csv",
        ]
        missing = [str(p) for p in required if not p.exists()]
        if missing:
            raise RuntimeError(f"Missing bundled resources: {missing}")
        with app.test_client() as client:
            resp = client.get("/health")
            assert resp.status_code == 200 and resp.get_json()["status"] == "ok"
            resp_home = client.get("/")
            assert resp_home.status_code == 200
        print("SSM executable self-check passed.")
        return

    host = os.environ.get("HOST", "127.0.0.1")
    port = int(os.environ.get("PORT", "5000"))
    debug = os.environ.get("FLASK_DEBUG", "").lower() in ("1", "true", "yes")
    is_frozen = getattr(sys, "frozen", False)
    open_browser = (is_frozen or ("--open-browser" in sys.argv)) and ("--no-browser" not in sys.argv)

    if open_browser:
        url = f"http://127.0.0.1:{port}/"
        threading.Timer(1.2, lambda: webbrowser.open(url)).start()

    try:
        from waitress import serve

        print(f"Size Strain Model (SSM) running at http://{host}:{port}/")
        print("Keep this window open while using SSM in your browser. Press Ctrl+C to exit.")
        serve(app, host=host, port=port)
    except ImportError:
        app.run(host=host, port=port, debug=debug)


if __name__ == "__main__":
    run_server()
