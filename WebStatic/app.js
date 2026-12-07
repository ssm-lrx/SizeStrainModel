/**
 * Client-side UI controller for the Static Size Strain Model (SSM) web app.
 */

(function () {
  "use strict";

  const E = window.SSMEngine;

  // YouTube video tutorial URLs (unlisted):
  const VIDEO_TUTORIALS = {
    gsas: {
      title: "Video 1 — Annealed CeO2 Instrumental Standard (GSAS-II & SSM SRM Fit)",
      url: "https://youtu.be/PkUvnB7u5i4",
    },
    iso: {
      title: "Video 2 — Broadened CeO2 Sample in GSAS-II & Isotropic Models (SSM)",
      url: "https://youtu.be/GuKaJg4ZC1Q",
    },
    aniso: {
      title: "Video 3 — Anisotropic Models for Cubic CeO2 (WHP-UDSM, WHP-UDEDM & SSP-UDSM)",
      url: "https://youtu.be/vK2JU230lEM",
    },
  };

  const EXAMPLE_FILES = {
    inst: { path: "./data/Instrumental_data.csv", label: "Instrumental_data.csv (LaB6 SRM 660)" },
    exp: { path: "./data/Experimental_data.csv", label: "Experimental_data.csv (CoFe2O4)" },
  };

  const state = {
    instResult: null,
    lastIsoResult: null,
    lastAnisoResult: null,
    sampleCsvText: { iso: null, aniso: null },
    sampleFileName: { iso: "", aniso: "" },
    lastParsed: { iso: null, aniso: null },
    excludedIndices: { iso: new Set(), aniso: new Set() },
    elasticValues: {},
  };

  const SYSTEM_CONSTANTS = {
    cubic: {
      keys: ["11", "12", "44"],
      hint: "Cubic symmetry requires 3 independent constants. Symmetry relations (s22=s33=s11, s55=s66=s44, etc.) are applied automatically.",
      lattice: [],
    },
    hexagonal: {
      keys: ["11", "12", "13", "33", "44"],
      hint: "Hexagonal symmetry requires 5 independent constants. s66 = 2(s11−s12) or c66 = (c11−c12)/2 is filled automatically (γ = 120°).",
      lattice: ["a", "c"],
    },
    tetragonal_high: {
      keys: ["11", "12", "13", "33", "44", "66"],
      hint: "Tetragonal high-symmetry classes (4/mmm, 4mm, 422, -42m) require 6 independent constants.",
      lattice: ["a", "c"],
    },
    tetragonal_low: {
      keys: ["11", "12", "13", "33", "44", "66", "16"],
      hint: "Tetragonal low-symmetry classes (4, -4, 4/m) require 7 independent constants (with 26 = −16).",
      lattice: ["a", "c"],
    },
    trigonal_high: {
      keys: ["11", "12", "13", "33", "44", "14"],
      hint: "Trigonal classes (3m, 32, -3m) require 6 independent constants (Voigt coupling factors for 56 and 66 are handled automatically).",
      lattice: ["a", "c"],
    },
    trigonal_low: {
      keys: ["11", "12", "13", "33", "44", "14", "15"],
      hint: "Trigonal classes (3, -3) require 7 independent constants.",
      lattice: ["a", "c"],
    },
    orthorhombic: {
      keys: ["11", "12", "13", "22", "23", "33", "44", "55", "66"],
      hint: "Orthorhombic symmetry requires 9 independent constants.",
      lattice: ["a", "b", "c"],
    },
    monoclinic: {
      keys: ["11", "12", "13", "15", "22", "23", "25", "33", "35", "44", "46", "55", "66"],
      hint: "Monoclinic symmetry (unique axis b) requires 13 independent constants.",
      lattice: ["a", "b", "c", "beta"],
    },
    triclinic: {
      keys: null,
      hint: "Triclinic / General symmetric 6×6 matrix (21 independent upper-triangular constants; lower triangle mirrors automatically).",
      lattice: ["a", "b", "c", "alpha", "beta", "gamma"],
    },
  };

  function showAlert(message, type = "danger") {
    const container = document.getElementById("global-alert-container");
    container.innerHTML = `
      <div class="alert alert-${type} alert-dismissible fade show shadow-sm" role="alert">
        ${escapeHtml(message)}
        <button type="button" class="btn-close" data-bs-dismiss="alert" aria-label="Close"></button>
      </div>`;
    window.scrollTo({ top: 0, behavior: "smooth" });
  }

  function clearAlert() {
    document.getElementById("global-alert-container").innerHTML = "";
  }

  function escapeHtml(str) {
    return String(str)
      .replace(/&/g, "&amp;")
      .replace(/</g, "&lt;")
      .replace(/>/g, "&gt;")
      .replace(/"/g, "&quot;");
  }

  function showTab(tabId) {
    clearAlert();
    document.querySelectorAll(".ssm-tab").forEach((el) => el.classList.add("d-none"));
    const active = document.getElementById(`tab-${tabId}`);
    if (active) active.classList.remove("d-none");

    document.querySelectorAll("#ssmNav .nav-link").forEach((link) => {
      if (link.dataset.tab === tabId) link.classList.add("active", "fw-semibold");
      else link.classList.remove("active", "fw-semibold");
    });

    if (window.location.hash !== `#${tabId}`) {
      history.replaceState(null, "", `#${tabId}`);
    }
    if (window.MathJax && window.MathJax.typesetPromise) {
      window.MathJax.typesetPromise([active]).catch(() => {});
    }
    // Resize visible Plotly plots if any
    setTimeout(() => {
      ["inst-plotly", "iso-plotly", "aniso-plotly"].forEach((id) => {
        const el = document.getElementById(id);
        if (el && el.offsetParent !== null && window.Plotly) {
          window.Plotly.Plots.resize(el);
        }
      });
    }, 60);
  }

  function updateSRMBadges() {
    const badge = document.getElementById("nav-srm-badge");
    const st = state.instResult ? state.instResult.inst_state : null;

    if (st) {
      badge.className = "badge text-bg-success px-3 py-2";
      badge.innerHTML = `<i class="fas fa-check-circle me-1"></i>SRM Loaded`;
    } else {
      badge.className = "badge text-bg-secondary px-3 py-2";
      badge.innerHTML = `<i class="fas fa-circle-info me-1"></i>No SRM Loaded`;
    }

    const bannerHtml = st
      ? `<div class="alert alert-success py-2 small d-flex justify-content-between align-items-center flex-wrap gap-2 mb-0">
           <span><i class="fas fa-check-circle me-1"></i>Instrumental calibration loaded from <strong>${escapeHtml(st.filename || "SRM")}</strong>.</span>
           <a href="#input" onclick="showTab('input'); return false;" class="alert-link">Change</a>
         </div>`
      : `<div class="alert alert-warning py-2 small mb-0">
           <i class="fas fa-triangle-exclamation me-1"></i>No instrumental standard (SRM) loaded. You can still fit using raw FWHM, or
           <a href="#input" onclick="showTab('input'); return false;" class="alert-link">upload an instrumental file first</a>.
         </div>`;

    document.getElementById("iso-srm-banner").innerHTML = bannerHtml;
    document.getElementById("aniso-srm-banner").innerHTML = bannerHtml;
  }

  function toggleCustomWl(prefix) {
    const sel = document.getElementById(`${prefix}-wave`).value;
    const wrap = document.getElementById(`${prefix}-custom-wl-wrap`);
    const inp = document.getElementById(`${prefix}-custom-wl`);
    if (sel === "Custom") {
      wrap.classList.remove("d-none");
      inp.required = true;
    } else {
      wrap.classList.add("d-none");
      inp.required = false;
    }
  }

  function readFileAsText(file) {
    return new Promise((resolve, reject) => {
      const reader = new FileReader();
      reader.onload = () => resolve(String(reader.result || ""));
      reader.onerror = () => reject(new Error("Could not read the selected file."));
      reader.readAsText(file);
    });
  }

  function downloadTextFile(content, filename, mimeType) {
    const blob = new Blob([content], { type: mimeType });
    const url = URL.createObjectURL(blob);
    const a = document.createElement("a");
    a.href = url;
    a.download = filename;
    document.body.appendChild(a);
    a.click();
    document.body.removeChild(a);
    URL.revokeObjectURL(url);
  }

  async function fetchBundledCSV(path) {
    const resp = await fetch(path, { cache: "no-cache" });
    if (!resp.ok) {
      throw new Error(`Could not load bundled example file (${path}).`);
    }
    return await resp.text();
  }

  function goToVideoTutorials() {
    showTab("help");
    setTimeout(() => {
      const el = document.getElementById("help-video-tutorials");
      if (el) el.scrollIntoView({ behavior: "smooth", block: "start" });
    }, 60);
  }

  function openVideoTutorial(key, ev) {
    if (ev) ev.preventDefault();
    const item = VIDEO_TUTORIALS[key];
    if (item && item.url && item.url.trim()) {
      window.open(item.url.trim(), "_blank", "noopener,noreferrer");
      return;
    }
    const label = item ? item.title : "Video tutorial";
    showTab("help");
    showAlert(
      `${label} is being finalized and will be linked here shortly. Meanwhile, you can follow the Worked Examples below or download the bundled LaB6 / CoFe2O4 CSV files.`,
      "info"
    );
    setTimeout(() => {
      const el = document.getElementById("help-video-tutorials");
      if (el) el.scrollIntoView({ behavior: "smooth", block: "start" });
    }, 80);
  }

  function updateFileStatus(prefix, filename) {
    const el = document.getElementById(`${prefix}-file-status`);
    if (!el) return;
    if (filename) {
      el.innerHTML = `<span class="text-success fw-semibold"><i class="fas fa-check-circle me-1"></i>Loaded: ${escapeHtml(filename)}</span> <span class="text-muted">(you can switch models without re-uploading)</span>`;
    } else if (prefix === "inst") {
      el.innerHTML = `Required columns: <code>2-theta</code> and <code>FWHM</code> (degrees). Comma, semicolon, tab, or space delimiters are auto-detected.`;
    } else if (prefix === "iso") {
      el.innerHTML = `Required columns: <code>2-theta</code> and <code>FWHM</code> (degrees).`;
    } else {
      el.innerHTML = `Required columns: <code>2-theta</code>, <code>FWHM</code>, <code>h</code>, <code>k</code>, <code>l</code>.`;
    }
  }

  async function loadExampleInstrumental() {
    clearAlert();
    try {
      const text = await fetchBundledCSV(EXAMPLE_FILES.inst.path);
      document.getElementById("inst-wave").value = "Cu";
      toggleCustomWl("inst");
      document.getElementById("inst-file").value = "";
      updateFileStatus("inst", EXAMPLE_FILES.inst.label);
      runInstrumentalFromText(text, EXAMPLE_FILES.inst.label);
    } catch (err) {
      showAlert(err.message || String(err), "danger");
    }
  }

  async function loadExampleIsotropic() {
    clearAlert();
    try {
      const text = await fetchBundledCSV(EXAMPLE_FILES.exp.path);
      state.sampleCsvText.iso = text;
      state.sampleFileName.iso = EXAMPLE_FILES.exp.label;
      state.excludedIndices.iso = new Set();
      document.getElementById("iso-wave").value = "Cu";
      toggleCustomWl("iso");
      document.getElementById("iso-k").value = "0.9";
      document.getElementById("iso-file").value = "";
      updateFileStatus("iso", EXAMPLE_FILES.exp.label);
      executeIsotropicFit();
    } catch (err) {
      showAlert(err.message || String(err), "danger");
    }
  }

  async function loadExampleAnisotropic() {
    clearAlert();
    try {
      const text = await fetchBundledCSV(EXAMPLE_FILES.exp.path);
      state.sampleCsvText.aniso = text;
      state.sampleFileName.aniso = EXAMPLE_FILES.exp.label;
      state.excludedIndices.aniso = new Set();
      document.getElementById("aniso-wave").value = "Cu";
      toggleCustomWl("aniso");
      document.getElementById("aniso-k").value = "0.9";
      document.getElementById("aniso-file").value = "";
      loadCoFe2O4Preset();
      updateFileStatus("aniso", EXAMPLE_FILES.exp.label);
      executeAnisotropicFit();
    } catch (err) {
      showAlert(err.message || String(err), "danger");
    }
  }

  async function runQuickDemo() {
    clearAlert();
    try {
      const [instText, expText] = await Promise.all([
        fetchBundledCSV(EXAMPLE_FILES.inst.path),
        fetchBundledCSV(EXAMPLE_FILES.exp.path),
      ]);

      document.getElementById("inst-wave").value = "Cu";
      toggleCustomWl("inst");
      updateFileStatus("inst", EXAMPLE_FILES.inst.label);
      runInstrumentalFromText(instText, EXAMPLE_FILES.inst.label);

      state.sampleCsvText.iso = expText;
      state.sampleFileName.iso = EXAMPLE_FILES.exp.label;
      state.excludedIndices.iso = new Set();
      document.getElementById("iso-wave").value = "Cu";
      toggleCustomWl("iso");
      document.getElementById("iso-k").value = "0.9";
      updateFileStatus("iso", EXAMPLE_FILES.exp.label);

      state.sampleCsvText.aniso = expText;
      state.sampleFileName.aniso = EXAMPLE_FILES.exp.label;
      state.excludedIndices.aniso = new Set();
      document.getElementById("aniso-wave").value = "Cu";
      toggleCustomWl("aniso");
      document.getElementById("aniso-k").value = "0.9";
      loadCoFe2O4Preset();
      updateFileStatus("aniso", EXAMPLE_FILES.exp.label);

      showTab("iso");
      executeIsotropicFit();
      showAlert(
        "Demo ready: LaB6 (SRM 660) calibration + CoFe2O4 benchmark fitted. Switch between WHP/SSP/HWP or open Anisotropic Models to test UDSM, UDEDM, and SSP-UDSM immediately.",
        "success"
      );
    } catch (err) {
      showAlert(err.message || String(err), "danger");
    }
  }

  // -------------------------------------------------------------------------
  // Instrumental Calibration
  // -------------------------------------------------------------------------

  async function handleInstrumentalSubmit(ev) {
    ev.preventDefault();
    clearAlert();
    const fileInput = document.getElementById("inst-file");
    const file = fileInput.files && fileInput.files[0];
    if (!file) {
      showAlert("Please choose a CSV/TXT instrumental file or click 'Load Example (LaB6 SRM 660)'.", "warning");
      return;
    }
    try {
      const text = await readFileAsText(file);
      updateFileStatus("inst", file.name);
      runInstrumentalFromText(text, file.name);
    } catch (err) {
      showAlert(err.message || String(err), "danger");
    }
  }

  function runInstrumentalFromText(csvText, filename) {
    try {
      const wl = E.resolveWavelength(
        document.getElementById("inst-wave").value,
        document.getElementById("inst-custom-wl").value
      );
      const parsed = E.parseDiffractionCSV(csvText, false);
      const res = E.fitInstrumentalFile(parsed.twoTheta, parsed.fwhm, wl.label, filename);
      state.instResult = res;
      updateSRMBadges();
      renderInstrumentalResult(res);
      if (parsed.warnings && parsed.warnings.length > 0) {
        showAlert(parsed.warnings.join(" "), "info");
      }
    } catch (err) {
      showAlert(err.message || String(err), "danger");
    }
  }

  function renderInstrumentalResult(res) {
    const st = res.inst_state;
    const p = st.params;
    const card = document.getElementById("inst-result-card");
    card.classList.remove("d-none");

    document.getElementById("inst-kpis").innerHTML = `
      <div class="col-6 col-md-3">
        <div class="ssm-kpi">
          <div class="ssm-kpi-label">Fit Quality (R²)</div>
          <div class="ssm-kpi-value">${st.r_squared.toFixed(6)}</div>
          <div class="ssm-kpi-sub">RMSE = ${st.rmse.toExponential(2)}°</div>
        </div>
      </div>
      <div class="col-6 col-md-3">
        <div class="ssm-kpi">
          <div class="ssm-kpi-label">Profile Function</div>
          <div class="ssm-kpi-value">${st.fit_type.toUpperCase()}</div>
          <div class="ssm-kpi-sub">${st.n_peaks} calibration peaks</div>
        </div>
      </div>
      <div class="col-6 col-md-3">
        <div class="ssm-kpi">
          <div class="ssm-kpi-label">Gaussian (U, V, W)</div>
          <div class="small fw-semibold">
            U = ${p.U.toExponential(3)}<br>
            V = ${p.V.toExponential(3)}<br>
            W = ${p.W.toExponential(3)}
          </div>
        </div>
      </div>
      <div class="col-6 col-md-3">
        <div class="ssm-kpi">
          <div class="ssm-kpi-label">Lorentzian (X, Y)</div>
          <div class="small fw-semibold">
            X = ${p.X.toExponential(3)}<br>
            Y = ${p.Y.toExponential(3)}<br>
            Range: ${st.two_theta_min.toFixed(1)}°–${st.two_theta_max.toFixed(1)}°
          </div>
        </div>
      </div>`;

    Plotly.newPlot("inst-plotly", res.figure.data, res.figure.layout, { responsive: true, displaylogo: false });
    card.scrollIntoView({ behavior: "smooth", block: "nearest" });
  }

  function clearInstrumentalOnly() {
    state.instResult = null;
    document.getElementById("inst-file").value = "";
    document.getElementById("inst-result-card").classList.add("d-none");
    updateFileStatus("inst", "");
    updateSRMBadges();
    showAlert("Instrumental calibration cleared.", "info");
  }

  function exportInstrumental() {
    if (!state.instResult) return;
    const fmt = document.getElementById("inst-export-fmt").value;
    const content = E.exportInstrumentalText(state.instResult, fmt);
    const mime = fmt === "csv" ? "text/csv;charset=utf-8" : "text/plain;charset=utf-8";
    downloadTextFile(content, `SSM_instrumental_fit.${fmt}`, mime);
  }

  // -------------------------------------------------------------------------
  // Isotropic Models
  // -------------------------------------------------------------------------

  async function handleIsotropicSubmit(ev) {
    ev.preventDefault();
    clearAlert();
    try {
      const fileInp = document.getElementById("iso-file");
      if (fileInp.files && fileInp.files[0]) {
        state.sampleCsvText.iso = await readFileAsText(fileInp.files[0]);
        state.sampleFileName.iso = fileInp.files[0].name;
        state.excludedIndices.iso = new Set();
        updateFileStatus("iso", fileInp.files[0].name);
      }
      if (!state.sampleCsvText.iso) {
        showAlert("Please upload a CSV/TXT experimental diffraction file or click 'Load Example (CoFe2O4)'.", "warning");
        return;
      }
      executeIsotropicFit();
    } catch (err) {
      showAlert(err.message || String(err), "danger");
    }
  }

  function executeIsotropicFit() {
    const wl = E.resolveWavelength(
      document.getElementById("iso-wave").value,
      document.getElementById("iso-custom-wl").value
    );
    const K = parseFloat(document.getElementById("iso-k").value);
    const model = document.getElementById("iso-model").value;
    const deconvMode = document.getElementById("iso-deconv").value;
    const parsed = E.parseDiffractionCSV(state.sampleCsvText.iso, false);
    state.lastParsed.iso = parsed;

    const excl = state.excludedIndices.iso;
    const activeIdx = [];
    const twoTheta = [];
    const fwhm = [];
    for (let i = 0; i < parsed.twoTheta.length; i++) {
      if (!excl.has(i)) {
        activeIdx.push(i);
        twoTheta.push(parsed.twoTheta[i]);
        fwhm.push(parsed.fwhm[i]);
      }
    }
    if (twoTheta.length < 2) {
      throw new Error("At least 2 reflections must remain selected to perform linear regression.");
    }

    const res = E.fitIsotropicModel({
      model,
      twoThetaDeg: twoTheta,
      fwhmObsDeg: fwhm,
      wavelengthNm: wl.wavelengthNm,
      shapeFactor: K,
      instState: state.instResult ? state.instResult.inst_state : null,
      deconvMode,
      wavelengthLabel: wl.label,
    });

    if (parsed.warnings && parsed.warnings.length > 0) {
      res.warnings = [...parsed.warnings, ...(res.warnings || [])];
    }
    res._activeOrigIndices = activeIdx;
    state.lastIsoResult = res;
    renderModelResult("iso", res);
  }

  // -------------------------------------------------------------------------
  // Anisotropic Models & Elastic UI
  // -------------------------------------------------------------------------

  function getCurrentElasticValues() {
    const out = Object.assign({}, state.elasticValues);
    document.querySelectorAll('#elastic-fields input[data-el-key]').forEach((inp) => {
      if (inp.value !== "") out[inp.dataset.elKey] = inp.value;
    });
    return out;
  }

  function populateUnits(selectedUnit) {
    const type = document.getElementById("elastic-type").value;
    const unitSel = document.getElementById("elastic-unit");
    const opts =
      type === "S"
        ? [["TPa-1", "TPa⁻¹ (10⁻¹² Pa⁻¹)"], ["GPa-1", "GPa⁻¹ (10⁻⁹ Pa⁻¹)"]]
        : [["GPa", "GPa (10⁹ Pa)"], ["TPa", "TPa (10¹² Pa)"]];
    unitSel.innerHTML = "";
    opts.forEach(([val, lbl]) => {
      const opt = document.createElement("option");
      opt.value = val;
      opt.textContent = lbl;
      if (val === selectedUnit) opt.selected = true;
      unitSel.appendChild(opt);
    });
  }

  function updateUnitsAndLabels() {
    const type = document.getElementById("elastic-type").value;
    populateUnits(type === "S" ? "TPa-1" : "GPa");
    renderElasticInputs();
  }

  function renderElasticInputs() {
    const sys = document.getElementById("crystal-system").value;
    const type = document.getElementById("elastic-type").value;
    const prefix = type === "S" ? "s" : "c";
    const spec = SYSTEM_CONSTANTS[sys];
    const vals = getCurrentElasticValues();

    document.getElementById("elastic-hint").textContent = spec.hint;
    const container = document.getElementById("elastic-fields");
    container.innerHTML = "";

    if (spec.keys) {
      const grid = document.createElement("div");
      grid.className = "elastic-grid";
      spec.keys.forEach((k) => {
        const v = vals[k] !== undefined ? vals[k] : "";
        const div = document.createElement("div");
        div.innerHTML = `
          <label class="form-label small fw-semibold mb-1" for="el_${k}">${prefix}<sub>${k}</sub></label>
          <input type="number" step="any" class="form-control form-control-sm" id="el_${k}" data-el-key="${k}" value="${v}" placeholder="0" required>`;
        grid.appendChild(div);
      });
      container.appendChild(grid);
    } else {
      const wrap = document.createElement("div");
      wrap.className = "table-responsive";
      let html = '<table class="table table-sm table-borderless matrix-table mb-0"><tbody>';
      for (let i = 1; i <= 6; i++) {
        html += "<tr>";
        for (let j = 1; j <= 6; j++) {
          if (j < i) {
            html += `<td><input type="text" class="form-control form-control-sm matrix-cell-disabled" value="=${prefix}${j}${i}" disabled></td>`;
          } else {
            const k = `${i}${j}`;
            const v = vals[k] !== undefined ? vals[k] : "0";
            html += `<td><input type="number" step="any" class="form-control form-control-sm" data-el-key="${k}" value="${v}" title="${prefix}_${k}"></td>`;
          }
        }
        html += "</tr>";
      }
      html += "</tbody></table>";
      wrap.innerHTML = html;
      container.appendChild(wrap);
    }

    const latPanel = document.getElementById("lattice-panel");
    const allLat = ["a", "b", "c", "alpha", "beta", "gamma"];
    if (spec.lattice.length === 0) {
      latPanel.classList.add("d-none");
    } else {
      latPanel.classList.remove("d-none");
      allLat.forEach((p) => {
        const w = document.getElementById(`lat-${p}-wrap`);
        if (spec.lattice.includes(p)) w.classList.remove("d-none");
        else w.classList.add("d-none");
      });
    }
  }

  function loadCoFe2O4Preset() {
    document.getElementById("crystal-system").value = "cubic";
    document.getElementById("elastic-type").value = "S";
    populateUnits("TPa-1");
    state.elasticValues = { "11": "6.8", "12": "-2.2", "44": "12.2" };
    renderElasticInputs();
  }

  async function handleAnisotropicSubmit(ev) {
    ev.preventDefault();
    clearAlert();
    try {
      const fileInp = document.getElementById("aniso-file");
      if (fileInp.files && fileInp.files[0]) {
        state.sampleCsvText.aniso = await readFileAsText(fileInp.files[0]);
        state.sampleFileName.aniso = fileInp.files[0].name;
        state.excludedIndices.aniso = new Set();
        updateFileStatus("aniso", fileInp.files[0].name);
      }
      if (!state.sampleCsvText.aniso) {
        showAlert("Please upload a CSV/TXT experimental diffraction file with h, k, l columns or click 'Load Full CoFe2O4 Example'.", "warning");
        return;
      }
      executeAnisotropicFit();
    } catch (err) {
      showAlert(err.message || String(err), "danger");
    }
  }

  function executeAnisotropicFit() {
    const wl = E.resolveWavelength(
      document.getElementById("aniso-wave").value,
      document.getElementById("aniso-custom-wl").value
    );
    const K = parseFloat(document.getElementById("aniso-k").value);
    const model = document.getElementById("aniso-model").value;
    const deconvMode = document.getElementById("aniso-deconv").value;
    const crystalSystem = document.getElementById("crystal-system").value;
    const inputType = document.getElementById("elastic-type").value;
    const unit = document.getElementById("elastic-unit").value;

    const values = {};
    document.querySelectorAll("#elastic-fields input[data-el-key]").forEach((inp) => {
      if (inp.value !== "") values[inp.dataset.elKey] = parseFloat(inp.value.replace(",", "."));
    });
    state.elasticValues = Object.assign({}, values);

    const lattice = {
      a: parseFloat(document.getElementById("lat-a").value) || 1.0,
      b: parseFloat(document.getElementById("lat-b").value) || 1.0,
      c: parseFloat(document.getElementById("lat-c").value) || 1.0,
      alpha: parseFloat(document.getElementById("lat-alpha").value) || 90.0,
      beta: parseFloat(document.getElementById("lat-beta").value) || 90.0,
      gamma: parseFloat(document.getElementById("lat-gamma").value) || 90.0,
    };
    if (crystalSystem === "cubic") {
      lattice.b = lattice.c = lattice.a;
      lattice.alpha = lattice.beta = lattice.gamma = 90.0;
    } else if (crystalSystem === "tetragonal_high" || crystalSystem === "tetragonal_low") {
      lattice.b = lattice.a;
      lattice.alpha = lattice.beta = lattice.gamma = 90.0;
    } else if (crystalSystem === "hexagonal" || crystalSystem === "trigonal_high" || crystalSystem === "trigonal_low") {
      lattice.b = lattice.a;
      lattice.alpha = lattice.beta = 90.0;
      lattice.gamma = 120.0;
    } else if (crystalSystem === "orthorhombic") {
      lattice.alpha = lattice.beta = lattice.gamma = 90.0;
    } else if (crystalSystem === "monoclinic") {
      lattice.alpha = lattice.gamma = 90.0;
    }

    const { S_gpa_inv, warnings: elWarnings } = E.prepareComplianceGpaInv(crystalSystem, values, inputType, unit);
    const parsed = E.parseDiffractionCSV(state.sampleCsvText.aniso, true);
    state.lastParsed.aniso = parsed;

    const excl = state.excludedIndices.aniso;
    const activeIdx = [];
    const twoTheta = [], fwhm = [], hv = [], kv = [], lv = [];
    for (let i = 0; i < parsed.twoTheta.length; i++) {
      if (!excl.has(i)) {
        activeIdx.push(i);
        twoTheta.push(parsed.twoTheta[i]);
        fwhm.push(parsed.fwhm[i]);
        hv.push(parsed.h[i]);
        kv.push(parsed.k[i]);
        lv.push(parsed.l[i]);
      }
    }
    if (twoTheta.length < 2) {
      throw new Error("At least 2 reflections must remain selected to perform linear regression.");
    }

    const res = E.fitAnisotropicModel({
      model,
      twoThetaDeg: twoTheta,
      fwhmObsDeg: fwhm,
      h: hv,
      k: kv,
      l: lv,
      wavelengthNm: wl.wavelengthNm,
      shapeFactor: K,
      S_gpa_inv,
      lattice,
      crystalSystem,
      instState: state.instResult ? state.instResult.inst_state : null,
      deconvMode,
      wavelengthLabel: wl.label,
      extraWarnings: [...(parsed.warnings || []), ...elWarnings],
    });

    res._activeOrigIndices = activeIdx;
    state.lastAnisoResult = res;
    renderModelResult("aniso", res);
  }

  function refitSelectedPeaks(prefix) {
    clearAlert();
    try {
      const checks = document.querySelectorAll(`#${prefix}-table-wrap input[data-peak-idx]`);
      const excl = new Set();
      checks.forEach((cb) => {
        if (!cb.checked) excl.add(parseInt(cb.dataset.peakIdx, 10));
      });
      state.excludedIndices[prefix] = excl;
      if (prefix === "iso") executeIsotropicFit();
      else executeAnisotropicFit();
      const wrap = document.getElementById(`${prefix}-table-wrap`);
      if (wrap) wrap.classList.add("show");
    } catch (err) {
      showAlert(err.message || String(err), "danger");
    }
  }

  function resetAllPeaks(prefix) {
    clearAlert();
    try {
      state.excludedIndices[prefix] = new Set();
      if (prefix === "iso") executeIsotropicFit();
      else executeAnisotropicFit();
      const wrap = document.getElementById(`${prefix}-table-wrap`);
      if (wrap) wrap.classList.add("show");
    } catch (err) {
      showAlert(err.message || String(err), "danger");
    }
  }

  // -------------------------------------------------------------------------
  // Shared Results Renderer & Exporter
  // -------------------------------------------------------------------------

  function renderModelResult(prefix, res) {
    const card = document.getElementById(`${prefix}-result-card`);
    card.classList.remove("d-none");

    const warnHtml =
      res.warnings && res.warnings.length > 0
        ? `<div class="alert alert-warning small">
             <div class="fw-semibold mb-1"><i class="fas fa-triangle-exclamation me-1"></i>Analysis Notices</div>
             <ul class="mb-0 ps-3">${res.warnings.map((w) => `<li>${escapeHtml(w)}</li>`).join("")}</ul>
           </div>`
        : "";

    const fmtD = res.size_nm !== null ? `${res.size_nm.toFixed(2)} nm` : "N/A";
    const fmtDErr =
      res.size_stderr_nm !== null
        ? `<div class="ssm-kpi-sub">± ${res.size_stderr_nm < 0.01 ? res.size_stderr_nm.toFixed(4) : res.size_stderr_nm.toFixed(2)} nm</div>`
        : "";
    const fmtEps = res.strain !== null ? res.strain.toExponential(3) : "N/A";
    const fmtEpsErr = res.strain_stderr !== null ? `<div class="ssm-kpi-sub">± ${res.strain_stderr.toExponential(2)}</div>` : "";
    const extraCard = res.extra_metric_name
      ? `<div class="col-6 col-md-3">
           <div class="ssm-kpi">
             <div class="ssm-kpi-label">${escapeHtml(res.extra_metric_name)}</div>
             <div class="ssm-kpi-value">${res.extra_metric_val !== null ? `${res.extra_metric_val.toFixed(2)} ${escapeHtml(res.extra_metric_unit)}` : "N/A"}</div>
             <div class="ssm-kpi-sub">From linear fit</div>
           </div>
         </div>`
      : "";

    const isAniso = res.kind === "anisotropic";
    const parsed = state.lastParsed[prefix];
    const excl = state.excludedIndices[prefix] || new Set();
    const activeOrig = res._activeOrigIndices || [];
    const matchedOrig = new Set();

    // Map each fitted row to its original index in parsed data
    const fittedRowsHtml = res.rows
      .map((r) => {
        let origIdx = -1;
        if (parsed) {
          for (const idx of activeOrig) {
            if (
              !matchedOrig.has(idx) &&
              Math.abs(parsed.twoTheta[idx] - r.two_theta) < 1e-6 &&
              Math.abs(parsed.fwhm[idx] - r.fwhm_obs) < 1e-6
            ) {
              origIdx = idx;
              matchedOrig.add(idx);
              break;
            }
          }
        }
        return `<tr>
          <td class="text-center">
            ${origIdx >= 0 ? `<input type="checkbox" class="form-check-input" data-peak-idx="${origIdx}" checked title="Include this reflection in regression">` : ""}
          </td>
          ${isAniso ? `<td class="fw-semibold">(${r.h} ${r.k} ${r.l})</td>` : ""}
          <td>${r.two_theta.toFixed(3)}</td>
          <td>${r.d_nm.toFixed(4)}</td>
          <td>${r.fwhm_obs.toFixed(4)}</td>
          <td>${r.fwhm_inst.toFixed(4)}</td>
          <td class="fw-semibold">${r.fwhm_corr.toFixed(4)}</td>
          ${isAniso ? `<td>${r.E_hkl_GPa.toFixed(2)}</td><td>${r.epsilon_hkl !== null ? r.epsilon_hkl.toExponential(3) : "N/A"}</td>` : ""}
          <td>${r.x.toExponential(4)}</td>
          <td>${r.y.toExponential(4)}</td>
          <td>${r.y_fit.toExponential(4)}</td>
        </tr>`;
      })
      .join("");

    let excludedRowsHtml = "";
    if (parsed && excl.size > 0) {
      const sortedExcl = Array.from(excl).sort((a, b) => a - b);
      excludedRowsHtml = sortedExcl
        .map((idx) => `<tr class="table-secondary text-muted">
          <td class="text-center">
            <input type="checkbox" class="form-check-input" data-peak-idx="${idx}" title="Re-include this reflection">
          </td>
          ${isAniso ? `<td>(${parsed.h[idx]} ${parsed.k[idx]} ${parsed.l[idx]})</td>` : ""}
          <td>${parsed.twoTheta[idx].toFixed(3)}</td>
          <td>—</td>
          <td>${parsed.fwhm[idx].toFixed(4)}</td>
          <td>—</td>
          <td><em>Excluded</em></td>
          ${isAniso ? `<td>—</td><td>—</td>` : ""}
          <td>—</td><td>—</td><td>—</td>
        </tr>`)
        .join("");
    }
    const tableRows = fittedRowsHtml + excludedRowsHtml;

    card.innerHTML = `
      <div class="d-flex justify-content-between align-items-center flex-wrap gap-2 mb-3">
        <div>
          <h3 class="ssm-section-title mb-1"><i class="fas fa-chart-area"></i>${escapeHtml(res.model)} Analysis Results</h3>
          <div class="small text-muted">
            Wavelength: <strong>${escapeHtml(res.wavelength_label)}</strong> |
            K = <strong>${res.shape_factor}</strong> |
            Deconvolution: <strong>${escapeHtml(res.deconv_method)}</strong>
            ${res.crystal_system ? ` | Symmetry: <strong>${escapeHtml(res.crystal_system)}</strong>` : ""}
          </div>
        </div>
      </div>

      ${warnHtml}

      <div class="row g-3 mb-4">
        <div class="col-6 col-md-3">
          <div class="ssm-kpi">
            <div class="ssm-kpi-label">Avg. Crystallite Size ⟨D⟩</div>
            <div class="ssm-kpi-value">${fmtD}</div>
            ${fmtDErr}
          </div>
        </div>
        <div class="col-6 col-md-3">
          <div class="ssm-kpi">
            <div class="ssm-kpi-label">${escapeHtml(res.strain_name)}</div>
            <div class="ssm-kpi-value">${fmtEps}</div>
            ${fmtEpsErr}
          </div>
        </div>
        ${extraCard}
        <div class="col-6 col-md-3">
          <div class="ssm-kpi">
            <div class="ssm-kpi-label">Coefficient of Determination (R²)</div>
            <div class="ssm-kpi-value">${res.r_squared.toFixed(5)}</div>
            <div class="ssm-kpi-sub">${res.n_peaks_used} reflections fitted</div>
          </div>
        </div>
      </div>

      <div id="${prefix}-plotly" class="ssm-plot-box mb-4"></div>

      <div class="d-flex justify-content-between align-items-center flex-wrap gap-3 mb-3">
        <button class="btn btn-outline-primary btn-sm" type="button" data-bs-toggle="collapse"
                data-bs-target="#${prefix}-table-wrap" aria-expanded="false">
          <i class="fas fa-table me-1"></i>Show / Hide Per-Reflection Table (${res.rows.length} peaks)
        </button>

        <div class="d-flex align-items-center gap-2">
          <label for="${prefix}-export-fmt" class="form-label mb-0 fw-semibold small">Export format:</label>
          <select id="${prefix}-export-fmt" class="form-select form-select-sm" style="width: 110px;">
            <option value="csv">CSV</option>
            <option value="txt">TXT</option>
          </select>
          <button type="button" class="btn btn-success btn-sm px-3" onclick="exportModel('${prefix}')">
            <i class="fas fa-download me-1"></i>Export Data
          </button>
        </div>
      </div>

      <div class="collapse" id="${prefix}-table-wrap">
        <div class="d-flex justify-content-between align-items-center flex-wrap gap-2 mb-2">
          <span class="small text-muted">Uncheck outlier/overlapping reflections and click <strong>Refit Selected Peaks</strong> to recalculate.</span>
          <div class="d-flex gap-2">
            <button type="button" class="btn btn-primary btn-sm" onclick="refitSelectedPeaks('${prefix}')">
              <i class="fas fa-rotate me-1"></i>Refit Selected Peaks
            </button>
            ${excl.size > 0 ? `<button type="button" class="btn btn-outline-secondary btn-sm" onclick="resetAllPeaks('${prefix}')">Reset All (${excl.size} excluded)</button>` : ""}
          </div>
        </div>
        <div class="table-responsive">
          <table class="table table-sm table-striped table-hover align-middle small">
            <thead class="table-light">
              <tr>
                <th class="text-center">Use</th>
                ${isAniso ? "<th>(h k l)</th>" : ""}
                <th>2θ (°)</th><th>d (nm)</th><th>FWHM<sub>obs</sub> (°)</th>
                <th>FWHM<sub>inst</sub> (°)</th><th>FWHM<sub>corr</sub> (°)</th>
                ${isAniso ? "<th>E<sub>hkl</sub> (GPa)</th><th>ε<sub>hkl</sub></th>" : ""}
                <th>x</th><th>y</th><th>y<sub>fit</sub></th>
              </tr>
            </thead>
            <tbody>${tableRows}</tbody>
          </table>
        </div>
      </div>`;

    Plotly.newPlot(`${prefix}-plotly`, res.figure.data, res.figure.layout, { responsive: true, displaylogo: false });
    card.scrollIntoView({ behavior: "smooth", block: "nearest" });
  }

  function exportModel(prefix) {
    const res = prefix === "iso" ? state.lastIsoResult : state.lastAnisoResult;
    if (!res) return;
    const fmt = document.getElementById(`${prefix}-export-fmt`).value;
    const content = E.exportModelText(res, fmt);
    const mime = fmt === "csv" ? "text/csv;charset=utf-8" : "text/plain;charset=utf-8";
    const safeModel = res.model.replace(/\s+/g, "_");
    downloadTextFile(content, `SSM_${safeModel}_results.${fmt}`, mime);
  }

  // -------------------------------------------------------------------------
  // Clear All Data (full reset without leaving the page)
  // -------------------------------------------------------------------------

  function clearAllData() {
    if (!window.confirm("Clear all loaded instrumental data, elastic constants, and previous results?")) {
      return;
    }
    state.instResult = null;
    state.lastIsoResult = null;
    state.lastAnisoResult = null;
    state.sampleCsvText = { iso: null, aniso: null };
    state.sampleFileName = { iso: "", aniso: "" };
    state.lastParsed = { iso: null, aniso: null };
    state.excludedIndices = { iso: new Set(), aniso: new Set() };
    state.elasticValues = {};

    ["inst-file", "iso-file", "aniso-file"].forEach((id) => {
      const el = document.getElementById(id);
      if (el) el.value = "";
    });
    updateFileStatus("inst", "");
    updateFileStatus("iso", "");
    updateFileStatus("aniso", "");

    ["inst-result-card", "iso-result-card", "aniso-result-card"].forEach((id) => {
      const el = document.getElementById(id);
      if (el) el.classList.add("d-none");
    });

    document.getElementById("crystal-system").value = "cubic";
    document.getElementById("elastic-type").value = "S";
    populateUnits("TPa-1");
    renderElasticInputs();
    updateSRMBadges();
    showAlert("All loaded data (instrumental calibration, elastic constants, and previous results) have been cleared.", "info");
  }

  // Expose handlers to inline HTML events
  window.showTab = showTab;
  window.toggleCustomWl = toggleCustomWl;
  window.goToVideoTutorials = goToVideoTutorials;
  window.openVideoTutorial = openVideoTutorial;
  window.loadExampleInstrumental = loadExampleInstrumental;
  window.loadExampleIsotropic = loadExampleIsotropic;
  window.loadExampleAnisotropic = loadExampleAnisotropic;
  window.runQuickDemo = runQuickDemo;
  window.handleInstrumentalSubmit = handleInstrumentalSubmit;
  window.clearInstrumentalOnly = clearInstrumentalOnly;
  window.exportInstrumental = exportInstrumental;
  window.handleIsotropicSubmit = handleIsotropicSubmit;
  window.updateUnitsAndLabels = updateUnitsAndLabels;
  window.renderElasticInputs = renderElasticInputs;
  window.loadCoFe2O4Preset = loadCoFe2O4Preset;
  window.handleAnisotropicSubmit = handleAnisotropicSubmit;
  window.refitSelectedPeaks = refitSelectedPeaks;
  window.resetAllPeaks = resetAllPeaks;
  window.exportModel = exportModel;
  window.clearAllData = clearAllData;

  function initVisitCounter() {
    const el = document.getElementById("ssm-visit-counter");
    if (!el) return;

    const renderPill = (count) => {
      const formatted = Number(count).toLocaleString("en-US");
      el.innerHTML = `<span class="badge rounded-pill text-bg-light border text-secondary fw-normal" title="Total web visits (anonymous, cookie-free counter)"><i class="fas fa-eye me-1 text-primary"></i>Visits: <strong>${escapeHtml(formatted)}</strong></span>`;
      el.classList.remove("d-none");
    };

    const renderFallbackBadge = () => {
      const img = document.createElement("img");
      img.src = "https://hits.sh/ssm-lrx-ufc.static.hf.space.svg?style=flat&label=Visits&color=1d4ed8&labelColor=475569";
      img.alt = "Site visits";
      img.style.height = "18px";
      img.style.verticalAlign = "text-bottom";
      img.onload = () => el.classList.remove("d-none");
      img.onerror = () => el.classList.add("d-none");
      el.innerHTML = "";
      el.appendChild(img);
    };

    const sessionKey = "ssm_visit_counted_v1";
    const alreadyCounted = sessionStorage.getItem(sessionKey);
    const endpoint = alreadyCounted
      ? "https://api.counterapi.dev/v1/ssm-lrx-ufc/visits/"
      : "https://api.counterapi.dev/v1/ssm-lrx-ufc/visits/up";

    fetch(endpoint, { method: "GET", mode: "cors", cache: "no-store" })
      .then((res) => {
        if (!res.ok) throw new Error(`HTTP ${res.status}`);
        return res.json();
      })
      .then((data) => {
        if (data && typeof data.count === "number") {
          sessionStorage.setItem(sessionKey, "1");
          renderPill(data.count);
        } else {
          renderFallbackBadge();
        }
      })
      .catch(() => {
        renderFallbackBadge();
      });
  }

  function applyEnvironmentUI() {
    document.querySelectorAll("a[data-video-key]").forEach((a) => {
      const item = VIDEO_TUTORIALS[a.dataset.videoKey];
      if (item && item.url && item.url.trim()) {
        a.href = item.url.trim();
        a.target = "_blank";
        a.rel = "noopener noreferrer";
      }
    });

    const host = (window.location.hostname || "").toLowerCase();
    const isDesktopApp =
      host === "127.0.0.1" ||
      host === "localhost" ||
      window.location.protocol === "file:" ||
      new URLSearchParams(window.location.search).get("desktop") === "1";

    if (!isDesktopApp) {
      initVisitCounter();
      return;
    }

    const dlBtn = document.getElementById("help-exe-download");
    if (dlBtn) dlBtn.classList.add("d-none");

    const titleEl = document.getElementById("help-resources-title");
    if (titleEl) titleEl.innerHTML = '<i class="fas fa-book-open"></i>Tutorial &amp; Sample Data';

    const descEl = document.getElementById("help-resources-desc");
    if (descEl) {
      descEl.innerHTML =
        "Watch the video tutorial, download the bundled benchmark CSV files, or access official GSAS-II tutorials:";
    }
  }

  document.addEventListener("shown.bs.collapse", (ev) => {
    if (window.MathJax && window.MathJax.typesetPromise && ev.target) {
      window.MathJax.typesetPromise([ev.target]).catch(() => {});
    }
  });

  document.addEventListener("DOMContentLoaded", () => {
    applyEnvironmentUI();
    populateUnits("TPa-1");
    renderElasticInputs();
    updateSRMBadges();
    const initial = (window.location.hash || "#home").replace("#", "");
    const validTabs = ["home", "input", "iso", "aniso", "help"];
    showTab(validTabs.includes(initial) ? initial : "home");
  });
})();
