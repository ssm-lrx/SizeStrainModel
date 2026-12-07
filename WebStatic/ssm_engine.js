/**
 * Pure JavaScript scientific core for the Size Strain Model (SSM) static web app.
 * Mirrors Programa/ssm_core.py 1-to-1:
 *  - Delimiter-auto-detecting CSV/TXT parser (GSAS-II & generic formats)
 *  - Thompson-Cox-Hastings pseudo-Voigt + Caglioti nonlinear least-squares calibration
 *  - Profile-matched instrumental deconvolution (linear, quadratic, parabolic, none)
 *  - General Voigt elasticity across all 7 crystal systems (s_ij or c_ij -> S = C^-1)
 *  - Exact Cholesky Born stability check & reciprocal-lattice direction cosines
 *  - All 6 models: WHP-UDM, SSP-UDM, HWP-UDM, WHP-UDSM, WHP-UDEDM, SSP-UDSM
 *  - Fixed-format CSV/TXT report generators
 */

(function (root, factory) {
  const api = factory();
  if (typeof module === "object" && module.exports) {
    module.exports = api;
  }
  if (root) {
    root.SSMEngine = api;
  }
})(typeof window !== "undefined" ? window : (typeof globalThis !== "undefined" ? globalThis : this), function () {
  "use strict";

  class SSMValidationError extends Error {
    constructor(message) {
      super(message);
      this.name = "SSMValidationError";
    }
  }

  const WAVELENGTHS_NM = {
    Cu: [0.154056, "Cu Kα1 (0.154056 nm)"],
    Mo: [0.070930, "Mo Kα1 (0.070930 nm)"],
    Co: [0.178897, "Co Kα1 (0.178897 nm)"],
    Cr: [0.228970, "Cr Kα1 (0.228970 nm)"],
    Fe: [0.193604, "Fe Kα1 (0.193604 nm)"],
    Ag: [0.055941, "Ag Kα1 (0.055941 nm)"],
  };

  const CRYSTAL_SYSTEMS = {
    cubic: "Cubic (all classes)",
    hexagonal: "Hexagonal (all classes)",
    tetragonal_high: "Tetragonal (4/mmm, 4mm, 422, -42m)",
    tetragonal_low: "Tetragonal (4, -4, 4/m)",
    trigonal_high: "Trigonal (3m, 32, -3m)",
    trigonal_low: "Trigonal (3, -3)",
    orthorhombic: "Orthorhombic (all classes)",
    monoclinic: "Monoclinic (unique axis b)",
    triclinic: "Triclinic / General 6×6",
  };

  function deg2rad(deg) {
    return (deg * Math.PI) / 180.0;
  }

  function resolveWavelength(code, customNm) {
    if (code === "Custom") {
      const wl = parseFloat(String(customNm ?? "").replace(",", "."));
      if (!Number.isFinite(wl) || wl <= 0) {
        throw new SSMValidationError("Please enter a valid positive custom wavelength (in nm).");
      }
      return { wavelengthNm: wl, label: `Custom (${wl.toFixed(6)} nm)` };
    }
    if (!code || !WAVELENGTHS_NM[code]) {
      throw new SSMValidationError(`Unsupported radiation source '${code}'.`);
    }
    return { wavelengthNm: WAVELENGTHS_NM[code][0], label: WAVELENGTHS_NM[code][1] };
  }

  // -------------------------------------------------------------------------
  // Robust Universal CSV / TXT parser (raw GSAS-II, HighScore, Origin, generic)
  // -------------------------------------------------------------------------

  const ALIASES_2THETA = [
    "2theta", "twotheta", "2θ", "2th", "tth",
    "pos2theta", "pos2th", "pos2θ", "position2theta", "position2th",
    "position", "pos", "posicao", "angle", "angulo",
    "2t", "theta2", "twoth", "braggangle", "bragg2theta",
    "2thetaobs", "2thetacalc", "2thetadeg",
  ];
  const ALIASES_FWHM = [
    "fwhm", "fwhmleft", "fwhmright", "fwhmobs", "fwhmdeg",
    "fwhm2th", "fwhm2theta", "fwhm2θ",
    "beta", "betaobs", "betahkl", "width", "breadth",
    "integralbreadth", "peakwidth", "fullwidth",
    "largura", "largurameiaaltura", "bobs", "w", "b",
  ];
  const ALIASES_H = ["h", "hindex", "millerh", "indh"];
  const ALIASES_K = ["k", "kindex", "millerk", "indk"];
  const ALIASES_L = ["l", "lindex", "millerl", "indl"];
  const ALIASES_HKL = ["hkl", "miller", "millerindices", "plane", "plano", "reflection", "reflexao", "indices", "index"];

  function stripAccents(str) {
    return String(str).normalize("NFD").replace(/[\u0300-\u036f]/g, "");
  }

  function normalizeHeaderVariants(name) {
    const raw = stripAccents(String(name || "").trim().replace(/^["']|["']$/g, "")).toLowerCase();
    const withoutUnits = raw.replace(/\([^)]*\)|\[[^\]]*\]/g, "");
    const clean = (s) => s.replace(/[\s_.\-/°º:()\[\]{}]+/g, "");
    const full = clean(raw);
    const base = clean(withoutUnits);
    return base && base !== full ? [full, base] : [full];
  }

  function splitCSVLine(line, delim) {
    if (delim === " ") {
      return line.trim().split(/\s+/);
    }
    const out = [];
    let cur = "";
    let inQuotes = false;
    for (let i = 0; i < line.length; i++) {
      const ch = line[i];
      if (ch === '"') {
        inQuotes = !inQuotes;
      } else if (ch === delim && !inQuotes) {
        out.push(cur.trim());
        cur = "";
      } else {
        cur += ch;
      }
    }
    out.push(cur.trim());
    return out;
  }

  function parseNumberToken(tok) {
    const s = String(tok ?? "").trim().replace(/^["']|["']$/g, "");
    if (!s) return NaN;
    if (!/^[+-]?(\d+([.,]\d*)?|[.,]\d+)([eE][+-]?\d+)?$/.test(s)) return NaN;
    return parseFloat(s.replace(",", "."));
  }

  function parseCombinedHkl(raw) {
    const s = String(raw ?? "").trim().replace(/^["']|["']$/g, "").replace(/^[(\[{]+|[)\]}]+$/g, "").trim();
    if (!s) return null;
    const spaced = s.split(/[\s,;]+/).filter(Boolean);
    if (spaced.length === 3) {
      const vals = spaced.map((t) => parseNumberToken(t));
      if (vals.every((v) => Number.isFinite(v))) return vals;
    }
    const compact = s.match(/-?\d/g);
    if (compact && compact.length === 3 && compact.join("") === s.replace(/\s+/g, "")) {
      return compact.map((t) => parseInt(t, 10));
    }
    return null;
  }

  function matchHeaderLine(line, requireHkl) {
    const delims = [",", ";", "\t", " "];
    let bestPartial = null;

    for (const delim of delims) {
      if (delim !== " " && !line.includes(delim)) continue;
      const cols = splitCSVLine(line, delim);
      if (cols.length < 2) continue;

      const idxMap = {};
      cols.forEach((c, idx) => {
        for (const v of normalizeHeaderVariants(c)) {
          if (v && idxMap[v] === undefined) idxMap[v] = idx;
        }
      });

      const findFirst = (aliases, exclude = new Set()) => {
        for (const a of aliases) {
          if (idxMap[a] !== undefined && !exclude.has(idxMap[a])) return idxMap[a];
        }
        return -1;
      };

      const idx2th = findFirst(ALIASES_2THETA);
      if (idx2th < 0) continue;
      const idxFwhm = findFirst(ALIASES_FWHM, new Set([idx2th]));
      if (idxFwhm < 0) continue;

      const used = new Set([idx2th, idxFwhm]);
      const idxH = findFirst(ALIASES_H, used);
      const idxK = findFirst(ALIASES_K, used);
      const idxL = findFirst(ALIASES_L, used);
      const idxHkl = findFirst(ALIASES_HKL, used);
      const hasSeparateHkl = idxH >= 0 && idxK >= 0 && idxL >= 0;
      const hasCombinedHkl = idxHkl >= 0;

      const candidate = {
        delim,
        rawHeaders: cols,
        idx2th,
        idxFwhm,
        idxH: hasSeparateHkl ? idxH : -1,
        idxK: hasSeparateHkl ? idxK : -1,
        idxL: hasSeparateHkl ? idxL : -1,
        idxHkl: !hasSeparateHkl && hasCombinedHkl ? idxHkl : -1,
        hasHkl: hasSeparateHkl || hasCombinedHkl,
      };

      if (!requireHkl || candidate.hasHkl) {
        return { matched: candidate, partial: null };
      }
      if (!bestPartial) bestPartial = candidate;
    }
    return { matched: null, partial: bestPartial };
  }

  function isUnitsOrSeparatorRow(cols, idx2th, idxFwhm) {
    const a = String(cols[idx2th] ?? "").trim().toLowerCase();
    const b = String(cols[idxFwhm] ?? "").trim().toLowerCase();
    if (!a && !b) return true;
    if (/^[-=_\s]+$/.test(a) || /^[-=_\s]+$/.test(b)) return true;
    const unitPat = /^(\(?\[?\s*(deg|degrees|°|º|2th|°2th\.?|rad|nm|a|å|angstrom|counts|a\.u\.|int)\s*\]?\)?)$/i;
    return unitPat.test(a) || unitPat.test(b);
  }

  function isSectionBoundaryLine(line) {
    const low = line.trim().replace(/^["']|["']$/g, "").toLowerCase();
    return (
      /^phase\s*[,;\t:]/.test(low) ||
      /^histogram\s*[,;\t:]/.test(low) ||
      /^project\s*[,;\t:]/.test(low)
    );
  }

  function detectPowderPatternProfile(lines) {
    let hasGsasInstparm = false;
    let hasGsasSamparm = false;
    let hasGsasHistogram = false;
    let genericProfileDetected = false;
    const limit = Math.min(lines.length, 120);
    const delims = [",", ";", "\t", " "];

    for (let i = 0; i < limit; i++) {
      const ln = lines[i];
      const low = ln.trim().replace(/^["']|["']$/g, "").toLowerCase();
      if (low.startsWith("instparm:")) hasGsasInstparm = true;
      else if (low.startsWith("samparm:")) hasGsasSamparm = true;
      else if (/^histogram\s*[,;\t:]/.test(low)) hasGsasHistogram = true;

      for (const delim of delims) {
        if (delim !== " " && !ln.includes(delim)) continue;
        const cols = splitCSVLine(ln, delim);
        if (cols.length < 2) continue;
        const norm = new Set(cols.map((c) => c.toLowerCase().replace(/[^a-z0-9]/g, "")));
        const hasAny = (keys) => keys.some((k) => norm.has(k));
        if (
          (norm.has("yobs") && hasAny(["ycalc", "ybkg", "ydiff", "weight", "x"])) ||
          (norm.has("iobs") && hasAny(["icalc", "ibkg", "idiff"]))
        ) {
          return "gsas_powder_profile";
        }
        if (
          hasAny(["intensity", "counts", "yobs", "iobs"]) &&
          hasAny(["x", "2theta", "twotheta", "2th", "angle", "q"])
        ) {
          genericProfileDetected = true;
        }
      }
    }

    if ((hasGsasInstparm && hasGsasSamparm) || (hasGsasHistogram && hasGsasInstparm)) {
      return "gsas_powder_profile";
    }
    if (genericProfileDetected) return "generic_intensity_profile";
    return null;
  }

  function detectHeaderlessLayout(lines, requireHkl) {
    const delims = [",", ";", "\t", " "];
    for (const delim of delims) {
      if (delim !== " " && !lines[0].includes(delim)) continue;
      const sampleRows = lines.slice(0, Math.min(lines.length, 5)).map((l) => splitCSVLine(l, delim));
      const ncols = sampleRows[0].length;
      if (ncols < (requireHkl ? 5 : 2)) continue;

      const numericRows = sampleRows.map((row) => row.map((tok) => parseNumberToken(tok)));
      if (!numericRows.every((r) => r.length >= (requireHkl ? 5 : 2) && r.slice(0, requireHkl ? 5 : 2).every((v) => Number.isFinite(v)))) {
        continue;
      }

      const isIntCol = (c) => numericRows.every((r) => Number.isFinite(r[c]) && Math.abs(r[c] - Math.round(r[c])) < 1e-6);
      const isAngleCol = (c) => numericRows.every((r) => Number.isFinite(r[c]) && r[c] > 0 && r[c] < 180);
      const isPosCol = (c) => numericRows.every((r) => Number.isFinite(r[c]) && r[c] > 0);
      const nonZeroTriple = (c0, c1, c2) => numericRows.every((r) => !(r[c0] === 0 && r[c1] === 0 && r[c2] === 0));

      if (ncols >= 5 && isIntCol(0) && isIntCol(1) && isIntCol(2) && nonZeroTriple(0, 1, 2) && isAngleCol(3) && isPosCol(4)) {
        return {
          delim,
          idx2th: 3,
          idxFwhm: 4,
          idxH: 0,
          idxK: 1,
          idxL: 2,
          idxHkl: -1,
          note: "Headerless file detected as (h, k, l, 2-theta, FWHM).",
        };
      }
      if (ncols >= 5 && isAngleCol(0) && isPosCol(1) && isIntCol(2) && isIntCol(3) && isIntCol(4) && nonZeroTriple(2, 3, 4)) {
        return {
          delim,
          idx2th: 0,
          idxFwhm: 1,
          idxH: 2,
          idxK: 3,
          idxL: 4,
          idxHkl: -1,
          note: "Headerless file detected as (2-theta, FWHM, h, k, l).",
        };
      }
      if (!requireHkl && isAngleCol(0) && isPosCol(1)) {
        return {
          delim,
          idx2th: 0,
          idxFwhm: 1,
          idxH: -1,
          idxK: -1,
          idxL: -1,
          idxHkl: -1,
          note: "Headerless file detected as (2-theta, FWHM).",
        };
      }
    }
    return null;
  }

  function parseDiffractionCSV(rawText, requireHkl = false) {
    const cleaned = String(rawText || "").replace(/^\uFEFF/, "");
    const rawLines = cleaned.split(/\r?\n/);
    const lines = [];
    const origLineNums = [];
    for (let i = 0; i < rawLines.length; i++) {
      const t = rawLines[i].trim();
      if (!t || t.startsWith("#") || t.startsWith("//")) continue;
      lines.push(t);
      origLineNums.push(i + 1);
    }

    if (lines.length < 2) {
      throw new SSMValidationError("The uploaded file is empty or does not contain enough rows.");
    }

    let headerRowIdx = -1;
    let layout = null;
    let partialHeader = null;
    let phaseName = "";
    const warnings = [];

    const scanLimit = Math.min(lines.length, 100);
    for (let i = 0; i < scanLimit; i++) {
      const mPhase = lines[i].match(/^["']?phase["']?\s*[,;\t:]\s*(.+)$/i);
      if (mPhase && headerRowIdx < 0) {
        phaseName = mPhase[1].trim().replace(/^["']|["']$/g, "");
      }
      const { matched, partial } = matchHeaderLine(lines[i], requireHkl);
      if (matched) {
        headerRowIdx = i;
        layout = matched;
        break;
      }
      if (partial && !partialHeader) {
        partialHeader = partial;
      }
    }

    let dataStartIdx = headerRowIdx + 1;

    if (!layout) {
      if (partialHeader && requireHkl) {
        throw new SSMValidationError(
          `Missing required Miller index columns ('h', 'k', 'l' or combined 'hkl'). Found columns: ${partialHeader.rawHeaders.join(", ")}`
        );
      }
      const profileKind = detectPowderPatternProfile(lines);
      if (profileKind === "gsas_powder_profile") {
        throw new SSMValidationError(
          "This file is a full powder diffraction pattern (e.g., columns: x, y_obs, y_calc, y_bkg), " +
            "not a peak/reflection list. In GSAS-II, please export via: " +
            "Export → Powder data as → reflection list CSV file " +
            "(which contains '2-theta', 'FWHM', and optional 'h', 'k', 'l')."
        );
      }
      if (profileKind === "generic_intensity_profile") {
        throw new SSMValidationError(
          "This file appears to be a raw XRD intensity profile (2-theta vs. intensity/counts), " +
            "not a fitted peak/reflection list. SSM requires a reflection list containing " +
            "'2-theta' and 'FWHM' columns (plus 'h', 'k', 'l' for anisotropic models)."
        );
      }
      const headerless = detectHeaderlessLayout(lines, requireHkl);
      if (headerless) {
        layout = headerless;
        dataStartIdx = 0;
        warnings.push(headerless.note);
      } else {
        const firstCols = splitCSVLine(lines[0], lines[0].includes(";") ? ";" : lines[0].includes("\t") ? "\t" : ",");
        throw new SSMValidationError(
          requireHkl
            ? `Missing required columns ('2-theta', 'FWHM', and 'h, k, l' or 'hkl'). First line columns: ${firstCols.join(", ")}`
            : `Missing required columns ('2-theta' and 'FWHM'). First line columns: ${firstCols.join(", ")}`
        );
      }
    }

    const twoTheta = [];
    const fwhm = [];
    const hArr = [];
    const kArr = [];
    const lArr = [];

    for (let r = dataStartIdx; r < lines.length; r++) {
      const line = lines[r];
      const lineNum = origLineNums[r];

      // Stop cleanly if a second GSAS-II phase/histogram block begins after peaks were already read
      if (twoTheta.length >= 2 && (isSectionBoundaryLine(line) || matchHeaderLine(line, false).matched)) {
        warnings.push(
          phaseName
            ? `Multiple phase/section blocks detected in file; loaded the first phase ('${phaseName}').`
            : "Multiple phase/section blocks detected in file; loaded the first phase block."
        );
        break;
      }

      const cols = splitCSVLine(line, layout.delim);
      const raw2th = (cols[layout.idx2th] ?? "").trim();
      const rawFw = (cols[layout.idxFwhm] ?? "").trim();
      if (!raw2th && !rawFw) continue;

      if (twoTheta.length === 0 && isUnitsOrSeparatorRow(cols, layout.idx2th, layout.idxFwhm)) {
        continue;
      }

      const v2th = parseNumberToken(raw2th);
      const vFw = parseNumberToken(rawFw);
      if (!Number.isFinite(v2th) || !Number.isFinite(vFw)) {
        throw new SSMValidationError(`Invalid numeric value at row ${lineNum} (2-theta='${raw2th}', FWHM='${rawFw}').`);
      }
      if (!(v2th > 0 && v2th < 180)) {
        throw new SSMValidationError(`Row ${lineNum}: 2-theta (${v2th}°) must be strictly between 0° and 180°.`);
      }
      if (!(vFw > 0)) {
        throw new SSMValidationError(`Row ${lineNum}: FWHM (${vFw}°) must be strictly positive.`);
      }

      if (requireHkl) {
        let vh, vk, vl;
        if (layout.idxHkl >= 0) {
          const parsedHkl = parseCombinedHkl(cols[layout.idxHkl]);
          if (!parsedHkl) {
            throw new SSMValidationError(`Invalid combined Miller indices (hkl='${cols[layout.idxHkl] ?? ""}') at row ${lineNum}.`);
          }
          [vh, vk, vl] = parsedHkl;
        } else {
          vh = parseNumberToken(cols[layout.idxH]);
          vk = parseNumberToken(cols[layout.idxK]);
          vl = parseNumberToken(cols[layout.idxL]);
        }
        if (!Number.isFinite(vh) || !Number.isFinite(vk) || !Number.isFinite(vl)) {
          throw new SSMValidationError(`Invalid Miller indices (h, k, l) at row ${lineNum}.`);
        }
        if (vh === 0 && vk === 0 && vl === 0) {
          throw new SSMValidationError(`Row ${lineNum}: Miller indices (h, k, l) cannot all be zero.`);
        }
        hArr.push(vh);
        kArr.push(vk);
        lArr.push(vl);
      }

      twoTheta.push(v2th);
      fwhm.push(vFw);
    }

    if (twoTheta.length < 2) {
      throw new SSMValidationError("At least 2 valid diffraction peaks are required for fitting.");
    }

    const out = { twoTheta, fwhm, warnings, phaseName };
    if (requireHkl) {
      out.h = hArr;
      out.k = kArr;
      out.l = lArr;
    }
    return out;
  }

  // -------------------------------------------------------------------------
  // Linear Algebra (exact Gauss-Jordan inversion & Cholesky Born check)
  // -------------------------------------------------------------------------

  function solveLinearSystem(A, b) {
    const n = b.length;
    const M = A.map((row, i) => row.slice().concat([b[i]]));

    for (let col = 0; col < n; col++) {
      let pivotRow = col;
      let maxAbs = Math.abs(M[col][col]);
      for (let r = col + 1; r < n; r++) {
        const v = Math.abs(M[r][col]);
        if (v > maxAbs) {
          maxAbs = v;
          pivotRow = r;
        }
      }
      if (maxAbs < 1e-18) return null;
      if (pivotRow !== col) {
        const tmp = M[col];
        M[col] = M[pivotRow];
        M[pivotRow] = tmp;
      }
      const piv = M[col][col];
      for (let j = col; j <= n; j++) M[col][j] /= piv;
      for (let r = 0; r < n; r++) {
        if (r === col) continue;
        const factor = M[r][col];
        if (factor !== 0) {
          for (let j = col; j <= n; j++) M[r][j] -= factor * M[col][j];
        }
      }
    }
    return M.map((row) => row[n]);
  }

  function invertMatrix(A) {
    const n = A.length;
    const M = A.map((row, i) => {
      const id = new Array(n).fill(0);
      id[i] = 1;
      return row.slice().concat(id);
    });

    for (let col = 0; col < n; col++) {
      let pivotRow = col;
      let maxAbs = Math.abs(M[col][col]);
      for (let r = col + 1; r < n; r++) {
        const v = Math.abs(M[r][col]);
        if (v > maxAbs) {
          maxAbs = v;
          pivotRow = r;
        }
      }
      if (maxAbs < 1e-18) return null;
      if (pivotRow !== col) {
        const tmp = M[col];
        M[col] = M[pivotRow];
        M[pivotRow] = tmp;
      }
      const piv = M[col][col];
      for (let j = 0; j < 2 * n; j++) M[col][j] /= piv;
      for (let r = 0; r < n; r++) {
        if (r === col) continue;
        const factor = M[r][col];
        if (factor !== 0) {
          for (let j = 0; j < 2 * n; j++) M[r][j] -= factor * M[col][j];
        }
      }
    }
    return M.map((row) => row.slice(n));
  }

  function isPositiveDefiniteSymmetric(M) {
    // Symmetric matrix M is positive-definite iff Cholesky decomposition succeeds
    const n = M.length;
    const L = Array.from({ length: n }, () => new Array(n).fill(0));
    for (let i = 0; i < n; i++) {
      for (let j = 0; j <= i; j++) {
        let sum = 0;
        for (let k = 0; k < j; k++) sum += L[i][k] * L[j][k];
        if (i === j) {
          const val = M[i][i] - sum;
          if (!(val > 1e-15)) return false;
          L[i][j] = Math.sqrt(val);
        } else {
          L[i][j] = (M[i][j] - sum) / L[j][j];
        }
      }
    }
    return true;
  }

  // -------------------------------------------------------------------------
  // Instrumental Broadening Calibration (Caglioti + TCH pseudo-Voigt)
  // -------------------------------------------------------------------------

  function cagliotiEval(thetaRad, p) {
    const t = Math.tan(thetaRad);
    const quad = Math.max(p[0] * t * t + p[1] * t + p[2], 1e-12);
    return Math.sqrt(quad);
  }

  function tchEval(thetaRad, p) {
    const t = Math.tan(thetaRad);
    const g = Math.sqrt(Math.max(p[0] * t * t + p[1] * t + p[2], 1e-12));
    const l = Math.max(p[3] * t + p[4] / Math.cos(thetaRad), 0.0);
    const total5 =
      g ** 5 +
      2.69269 * g ** 4 * l +
      2.42843 * g ** 3 * l ** 2 +
      4.47163 * g ** 2 * l ** 3 +
      0.07842 * g * l ** 4 +
      l ** 5;
    return Math.pow(Math.max(total5, 1e-30), 0.2);
  }

  function evaluateInstrumentalFWHM(twoThetaDeg, instState) {
    const p = instState.params;
    const isCaglioti = instState.fit_type === "caglioti";
    const vec = isCaglioti ? [p.U, p.V, p.W] : [p.U, p.V, p.W, p.X, p.Y];
    return twoThetaDeg.map((tth) => {
      const th = deg2rad(tth / 2.0);
      return isCaglioti ? cagliotiEval(th, vec) : tchEval(th, vec);
    });
  }

  function fitBoundedLM(modelFn, xArr, yArr, p0, lb, ub, maxIter = 400) {
    const m = xArr.length;
    const k = p0.length;
    let p = p0.map((v, j) => Math.min(ub[j], Math.max(lb[j], v)));

    function residuals(params) {
      const r = new Array(m);
      let ssr = 0;
      for (let i = 0; i < m; i++) {
        const diff = modelFn(xArr[i], params) - yArr[i];
        r[i] = diff;
        ssr += diff * diff;
      }
      return { r, ssr };
    }

    let { r, ssr } = residuals(p);
    let lambda = 1e-3;

    for (let iter = 0; iter < maxIter; iter++) {
      // Numerical Jacobian (central differences)
      const J = Array.from({ length: m }, () => new Array(k).fill(0));
      for (let j = 0; j < k; j++) {
        const eps = Math.max(1e-7, Math.abs(p[j]) * 1e-6);
        const pPlus = p.slice();
        const pMinus = p.slice();
        pPlus[j] = Math.min(ub[j], p[j] + eps);
        pMinus[j] = Math.max(lb[j], p[j] - eps);
        const denom = pPlus[j] - pMinus[j];
        if (denom <= 0) continue;
        for (let i = 0; i < m; i++) {
          J[i][j] = (modelFn(xArr[i], pPlus) - modelFn(xArr[i], pMinus)) / denom;
        }
      }

      // Compute J^T J and -J^T r
      const JTJ = Array.from({ length: k }, () => new Array(k).fill(0));
      const g = new Array(k).fill(0);
      for (let a = 0; a < k; a++) {
        for (let i = 0; i < m; i++) {
          g[a] -= J[i][a] * r[i];
        }
        for (let b = a; b < k; b++) {
          let sum = 0;
          for (let i = 0; i < m; i++) sum += J[i][a] * J[i][b];
          JTJ[a][b] = sum;
          JTJ[b][a] = sum;
        }
      }

      let accepted = false;
      for (let stepTry = 0; stepTry < 12; stepTry++) {
        const H = JTJ.map((row, a) =>
          row.map((val, b) => (a === b ? val + lambda * Math.max(val, 1e-6) : val))
        );
        const dp = solveLinearSystem(H, g);
        if (!dp) {
          lambda *= 10;
          continue;
        }
        const pCand = p.map((v, j) => Math.min(ub[j], Math.max(lb[j], v + dp[j])));
        const cand = residuals(pCand);
        if (cand.ssr < ssr) {
          const relImprovement = (ssr - cand.ssr) / Math.max(ssr, 1e-30);
          p = pCand;
          r = cand.r;
          ssr = cand.ssr;
          lambda = Math.max(lambda * 0.3, 1e-12);
          accepted = true;
          if (relImprovement < 1e-13) return { p, ssr };
          break;
        } else {
          lambda *= 5;
        }
      }
      if (!accepted) break;
    }

    return { p, ssr };
  }

  function fitInstrumentalFile(twoThetaDeg, fwhmDeg, wavelengthLabel = "", filename = "") {
    if (twoThetaDeg.length < 3) {
      throw new SSMValidationError("Instrumental file requires at least 3 peaks for calibration fitting.");
    }

    const order = twoThetaDeg.map((_, i) => i).sort((a, b) => twoThetaDeg[a] - twoThetaDeg[b]);
    const tth = order.map((i) => twoThetaDeg[i]);
    const fw = order.map((i) => fwhmDeg[i]);
    const thetaRad = tth.map((a) => deg2rad(a / 2.0));
    const minFw = Math.min(...fw);
    const w0 = Math.max(minFw * minFw, 1e-5);

    const candidates = [];

    // Candidate 1: 3-parameter Caglioti
    try {
      const fitC = fitBoundedLM(
        cagliotiEval,
        thetaRad,
        fw,
        [0.01, -0.01, w0],
        [0, -10, 0],
        [100, 100, 100]
      );
      const predC = thetaRad.map((th) => cagliotiEval(th, fitC.p));
      const rmseC = Math.sqrt(fitC.ssr / fw.length);
      candidates.push({
        rmse: rmseC,
        fitType: "caglioti",
        params: { U: fitC.p[0], V: fitC.p[1], W: fitC.p[2], X: 0.0, Y: 0.0 },
        pred: predC,
      });
    } catch (_) {}

    // Candidate 2: 5-parameter TCH pseudo-Voigt
    if (tth.length >= 6) {
      try {
        const fitT = fitBoundedLM(
          tchEval,
          thetaRad,
          fw,
          [0.005, -0.005, Math.max(w0 * 0.5, 1e-5), 0.01, Math.max(minFw * 0.3, 1e-4)],
          [0, -10, 0, 0, 0],
          [100, 100, 100, 50, 50],
          600
        );
        const predT = thetaRad.map((th) => tchEval(th, fitT.p));
        const rmseT = Math.sqrt(fitT.ssr / fw.length);
        candidates.push({
          rmse: rmseT,
          fitType: "tch",
          params: { U: fitT.p[0], V: fitT.p[1], W: fitT.p[2], X: fitT.p[3], Y: fitT.p[4] },
          pred: predT,
        });
      } catch (_) {}
    }

    if (candidates.length === 0) {
      throw new SSMValidationError("Could not converge an instrumental calibration curve on the provided data.");
    }

    candidates.sort((a, b) => a.rmse - b.rmse);
    const best = candidates[0];

    const meanFw = fw.reduce((a, b) => a + b, 0) / fw.length;
    const ssRes = fw.reduce((acc, y, i) => acc + (y - best.pred[i]) ** 2, 0);
    const ssTot = fw.reduce((acc, y) => acc + (y - meanFw) ** 2, 0);
    const rSquared = ssTot > 0 ? 1.0 - ssRes / ssTot : 1.0;

    const instState = {
      fit_type: best.fitType,
      params: best.params,
      r_squared: rSquared,
      rmse: best.rmse,
      wavelength_label: wavelengthLabel,
      filename,
      two_theta_min: tth[0],
      two_theta_max: tth[tth.length - 1],
      n_peaks: tth.length,
    };

    const nCurve = 200;
    const tthCurve = [];
    for (let i = 0; i < nCurve; i++) {
      tthCurve.push(tth[0] + ((tth[tth.length - 1] - tth[0]) * i) / (nCurve - 1));
    }
    const fwCurve = evaluateInstrumentalFWHM(tthCurve, instState);

    const fitName =
      best.fitType === "tch" ? "Thompson-Cox-Hastings (Pseudo-Voigt)" : "Caglioti (Gaussian)";
    const figure = {
      data: [
        {
          x: tth,
          y: fw,
          mode: "markers",
          name: "Standard (SRM) Experimental",
          marker: { size: 8, color: "#0d6efd" },
        },
        {
          x: tthCurve,
          y: fwCurve,
          mode: "lines",
          name: `Fit (${fitName})`,
          line: { color: "#dc3545", width: 2.5 },
        },
      ],
      layout: {
        title: {
          text: `Instrumental Calibration Fit — R² = ${rSquared.toFixed(5)} | RMSE = ${best.rmse.toExponential(2)}°`,
          x: 0.5,
          xanchor: "center",
        },
        xaxis: { title: "2θ (°)" },
        yaxis: { title: "FWHM (°)" },
        hovermode: "closest",
        template: "plotly_white",
        legend: { x: 0.02, y: 0.98 },
      },
    };

    return {
      inst_state: instState,
      two_theta: tth,
      fwhm_obs: fw,
      fwhm_fit: best.pred,
      figure,
    };
  }

  function deconvolveFWHM(twoThetaDeg, fwhmObsDeg, instState, deconvMode, modelProfile) {
    const warnings = [];
    if (!instState || deconvMode === "none") {
      if (!instState && deconvMode !== "none") {
        warnings.push(
          "No instrumental file is loaded — calculations were performed using raw observed FWHM without instrumental subtraction."
        );
      }
      return {
        fwhmCorr: fwhmObsDeg.slice(),
        fwhmInst: new Array(fwhmObsDeg.length).fill(0),
        validMask: new Array(fwhmObsDeg.length).fill(true),
        methodUsed: "none",
        warnings,
      };
    }

    let method;
    if (deconvMode === "auto") {
      if (modelProfile === "lorentzian") method = "linear";
      else if (modelProfile === "gaussian") method = "quadratic";
      else method = "parabolic";
    } else if (["linear", "quadratic", "parabolic"].includes(deconvMode)) {
      method = deconvMode;
    } else {
      throw new SSMValidationError(`Unknown deconvolution mode '${deconvMode}'.`);
    }

    const inst = evaluateInstrumentalFWHM(twoThetaDeg, instState);
    const minTth = Math.min(...twoThetaDeg);
    const maxTth = Math.max(...twoThetaDeg);
    if (minTth < instState.two_theta_min - 5.0 || maxTth > instState.two_theta_max + 5.0) {
      warnings.push(
        `Some sample peaks fall outside the calibrated instrumental 2θ range [${instState.two_theta_min.toFixed(1)}°, ${instState.two_theta_max.toFixed(1)}°]; instrumental width was extrapolated for those peaks.`
      );
    }

    const validMask = [];
    const fwhmCorr = [];
    const badAngles = [];
    for (let i = 0; i < fwhmObsDeg.length; i++) {
      const obs = fwhmObsDeg[i];
      const ins = inst[i];
      if (obs > ins) {
        validMask.push(true);
        if (method === "linear") fwhmCorr.push(obs - ins);
        else if (method === "quadratic") fwhmCorr.push(Math.sqrt(obs * obs - ins * ins));
        else fwhmCorr.push(obs - (ins * ins) / obs);
      } else {
        validMask.push(false);
        fwhmCorr.push(NaN);
        badAngles.push(twoThetaDeg[i]);
      }
    }

    if (badAngles.length > 0) {
      const sample = badAngles.slice(0, 6).map((a) => `${a.toFixed(2)}°`).join(", ");
      const suffix = badAngles.length > 6 ? "..." : "";
      warnings.push(
        `${badAngles.length} peak(s) had FWHM_obs ≤ FWHM_inst and were excluded from the fit (2θ = ${sample}${suffix}).`
      );
    }

    const nValid = validMask.filter(Boolean).length;
    if (nValid < 2) {
      throw new SSMValidationError(
        "Fewer than 2 peaks remain after instrumental broadening subtraction (sample peaks are narrower than or equal to the instrumental standard)."
      );
    }

    return { fwhmCorr, fwhmInst: inst, validMask, methodUsed: method, warnings };
  }

  // -------------------------------------------------------------------------
  // Voigt Elasticity & Directional Young's Modulus E_hkl
  // -------------------------------------------------------------------------

  function buildFullVoigtMatrix(crystalSystem, values, inputType = "S") {
    if (inputType !== "S" && inputType !== "C") {
      throw new SSMValidationError("Elastic constant type must be 'S' (compliance) or 'C' (stiffness).");
    }
    const M = Array.from({ length: 6 }, () => new Array(6).fill(0));
    const g = (k) => {
      const raw = values[k];
      if (raw === undefined || raw === null || raw === "") return 0;
      const v = parseFloat(String(raw).replace(",", "."));
      return Number.isFinite(v) ? v : 0;
    };
    const setSym = (i, j, val) => {
      M[i - 1][j - 1] = val;
      M[j - 1][i - 1] = val;
    };

    if (crystalSystem === "cubic") {
      const v11 = g("11"), v12 = g("12"), v44 = g("44");
      [1, 2, 3].forEach((i) => setSym(i, i, v11));
      [[1, 2], [1, 3], [2, 3]].forEach(([i, j]) => setSym(i, j, v12));
      [4, 5, 6].forEach((i) => setSym(i, i, v44));
    } else if (crystalSystem === "hexagonal") {
      const v11 = g("11"), v12 = g("12"), v13 = g("13"), v33 = g("33"), v44 = g("44");
      const v66 = inputType === "S" ? 2.0 * (v11 - v12) : 0.5 * (v11 - v12);
      setSym(1, 1, v11); setSym(2, 2, v11); setSym(3, 3, v33);
      setSym(1, 2, v12); setSym(1, 3, v13); setSym(2, 3, v13);
      setSym(4, 4, v44); setSym(5, 5, v44); setSym(6, 6, v66);
    } else if (crystalSystem === "tetragonal_high" || crystalSystem === "tetragonal_low") {
      const v11 = g("11"), v12 = g("12"), v13 = g("13"), v33 = g("33"), v44 = g("44"), v66 = g("66");
      setSym(1, 1, v11); setSym(2, 2, v11); setSym(3, 3, v33);
      setSym(1, 2, v12); setSym(1, 3, v13); setSym(2, 3, v13);
      setSym(4, 4, v44); setSym(5, 5, v44); setSym(6, 6, v66);
      if (crystalSystem === "tetragonal_low") {
        const v16 = g("16");
        setSym(1, 6, v16); setSym(2, 6, -v16);
      }
    } else if (crystalSystem === "trigonal_high" || crystalSystem === "trigonal_low") {
      const v11 = g("11"), v12 = g("12"), v13 = g("13"), v33 = g("33"), v44 = g("44"), v14 = g("14");
      const v66 = inputType === "S" ? 2.0 * (v11 - v12) : 0.5 * (v11 - v12);
      const v56 = inputType === "S" ? 2.0 * v14 : v14;
      setSym(1, 1, v11); setSym(2, 2, v11); setSym(3, 3, v33);
      setSym(1, 2, v12); setSym(1, 3, v13); setSym(2, 3, v13);
      setSym(4, 4, v44); setSym(5, 5, v44); setSym(6, 6, v66);
      setSym(1, 4, v14); setSym(2, 4, -v14); setSym(5, 6, v56);
      if (crystalSystem === "trigonal_low") {
        const v15 = g("15");
        const v46 = inputType === "S" ? -2.0 * v15 : -v15;
        setSym(1, 5, v15); setSym(2, 5, -v15); setSym(4, 6, v46);
      }
    } else if (crystalSystem === "orthorhombic") {
      ["11", "12", "13", "22", "23", "33", "44", "55", "66"].forEach((k) =>
        setSym(Number(k[0]), Number(k[1]), g(k))
      );
    } else if (crystalSystem === "monoclinic") {
      ["11", "12", "13", "15", "22", "23", "25", "33", "35", "44", "46", "55", "66"].forEach((k) =>
        setSym(Number(k[0]), Number(k[1]), g(k))
      );
    } else if (crystalSystem === "triclinic") {
      for (let i = 1; i <= 6; i++) {
        for (let j = i; j <= 6; j++) {
          const kij = `${i}${j}`;
          const kji = `${j}${i}`;
          let val = g(kij);
          if (val === 0 && values[kji] !== undefined) val = g(kji);
          setSym(i, j, val);
        }
      }
    } else {
      throw new SSMValidationError(`Unknown crystal system '${crystalSystem}'.`);
    }
    return M;
  }

  function prepareComplianceGpaInv(crystalSystem, values, inputType = "S", unit = "TPa-1") {
    const warnings = [];
    const M = buildFullVoigtMatrix(crystalSystem, values, inputType);
    let maxAbs = 0;
    for (let i = 0; i < 6; i++) {
      for (let j = 0; j < 6; j++) {
        maxAbs = Math.max(maxAbs, Math.abs(M[i][j]));
      }
    }
    if (maxAbs < 1e-18) {
      throw new SSMValidationError("Elastic constants matrix is all zeros. Please enter the material's elastic constants.");
    }

    let S_gpa_inv;
    if (inputType === "C") {
      let scale = 1.0;
      if (unit === "GPa") scale = 1.0;
      else if (unit === "TPa") scale = 1000.0;
      else throw new SSMValidationError(`Unsupported stiffness unit '${unit}'.`);

      const C_gpa = M.map((row) => row.map((v) => v * scale));
      if (!isPositiveDefiniteSymmetric(C_gpa)) {
        throw new SSMValidationError(
          "The stiffness matrix C is not positive-definite (fails Born elastic stability criteria) and cannot be reliably inverted to S = C⁻¹. Please verify the entered c_ij constants."
        );
      }
      S_gpa_inv = invertMatrix(C_gpa);
      if (!S_gpa_inv) {
        throw new SSMValidationError("The stiffness matrix C is singular and cannot be inverted.");
      }
    } else {
      let scale = 1.0;
      if (unit === "TPa-1") scale = 1.0 / 1000.0;
      else if (unit === "GPa-1") scale = 1.0;
      else throw new SSMValidationError(`Unsupported compliance unit '${unit}'.`);

      S_gpa_inv = M.map((row) => row.map((v) => v * scale));
      if (!isPositiveDefiniteSymmetric(S_gpa_inv)) {
        warnings.push(
          "Note: the entered compliance matrix S has non-positive eigenvalues (check Born stability if unintended)."
        );
      }
    }
    return { S_gpa_inv, warnings };
  }

  function directionCosines(hArr, kArr, lArr, lattice = null) {
    const lat = lattice || {};
    const a = Number(lat.a ?? 1.0);
    const b = Number(lat.b ?? 1.0);
    const c = Number(lat.c ?? 1.0);
    const alpha = deg2rad(Number(lat.alpha ?? 90.0));
    const beta = deg2rad(Number(lat.beta ?? 90.0));
    const gamma = deg2rad(Number(lat.gamma ?? 90.0));

    if (!(a > 0 && b > 0 && c > 0)) {
      throw new SSMValidationError("Lattice parameters a, b, c must be strictly positive.");
    }
    if (!(alpha > 0 && alpha < Math.PI && beta > 0 && beta < Math.PI && gamma > 0 && gamma < Math.PI)) {
      throw new SSMValidationError("Lattice angles α, β, γ must be strictly between 0° and 180°.");
    }

    const ca = Math.cos(alpha), cb = Math.cos(beta), cg = Math.cos(gamma);
    const sg = Math.sin(gamma);
    const volSq = 1.0 - ca * ca - cb * cb - cg * cg + 2.0 * ca * cb * cg;
    if (volSq <= 1e-12) {
      throw new SSMValidationError("Invalid lattice angles: unit cell volume is zero or imaginary.");
    }

    const A = [
      [a, b * cg, c * cb],
      [0.0, b * sg, (c * (ca - cb * cg)) / sg],
      [0.0, 0.0, (c * Math.sqrt(volSq)) / sg],
    ];
    const Ainv = invertMatrix(A);
    if (!Ainv) throw new SSMValidationError("Singular unit cell basis matrix.");
    // B = (A^-1)^T
    const B = [
      [Ainv[0][0], Ainv[1][0], Ainv[2][0]],
      [Ainv[0][1], Ainv[1][1], Ainv[2][1]],
      [Ainv[0][2], Ainv[1][2], Ainv[2][2]],
    ];

    const out = [];
    for (let i = 0; i < hArr.length; i++) {
      const h = hArr[i], k = kArr[i], l = lArr[i];
      const gx = B[0][0] * h + B[0][1] * k + B[0][2] * l;
      const gy = B[1][0] * h + B[1][1] * k + B[1][2] * l;
      const gz = B[2][0] * h + B[2][1] * k + B[2][2] * l;
      const norm = Math.sqrt(gx * gx + gy * gy + gz * gz);
      if (!(norm > 0)) throw new SSMValidationError("Encountered zero-length reciprocal lattice vector (0, 0, 0).");
      out.push([gx / norm, gy / norm, gz / norm]);
    }
    return out;
  }

  function computeYoungsModulusGPa(hArr, kArr, lArr, S_gpa_inv, lattice = null) {
    const alphas = directionCosines(hArr, kArr, lArr, lattice);
    return alphas.map(([a1, a2, a3]) => {
      const v = [a1 * a1, a2 * a2, a3 * a3, a2 * a3, a3 * a1, a1 * a2];
      let invE = 0;
      for (let i = 0; i < 6; i++) {
        for (let j = 0; j < 6; j++) {
          invE += v[i] * S_gpa_inv[i][j] * v[j];
        }
      }
      if (!(invE > 0)) {
        throw new SSMValidationError(
          "Computed 1/E_hkl ≤ 0 for one or more reflections. Please verify the signs, units, and symmetry of the elastic constants."
        );
      }
      return 1.0 / invE;
    });
  }

  // -------------------------------------------------------------------------
  // Ordinary Least Squares (exact match with scipy.stats.linregress)
  // -------------------------------------------------------------------------

  function linearFit(xArr, yArr) {
    const n = xArr.length;
    if (n < 2) throw new SSMValidationError("At least 2 finite data points are required for linear regression.");

    let sumX = 0, sumY = 0;
    for (let i = 0; i < n; i++) {
      if (!Number.isFinite(xArr[i]) || !Number.isFinite(yArr[i])) {
        throw new SSMValidationError("Non-finite values encountered in linear regression.");
      }
      sumX += xArr[i];
      sumY += yArr[i];
    }
    const meanX = sumX / n;
    const meanY = sumY / n;

    let sxx = 0, syy = 0, sxy = 0;
    for (let i = 0; i < n; i++) {
      const dx = xArr[i] - meanX;
      const dy = yArr[i] - meanY;
      sxx += dx * dx;
      syy += dy * dy;
      sxy += dx * dy;
    }
    if (sxx <= 1e-30) {
      throw new SSMValidationError("All x-axis values are identical; linear regression cannot be performed.");
    }

    const slope = sxy / sxx;
    const intercept = meanY - slope * meanX;
    const r = syy > 0 ? sxy / Math.sqrt(sxx * syy) : 1.0;
    const rSquared = Math.min(1.0, Math.max(0.0, r * r));

    const yFit = xArr.map((x) => slope * x + intercept);
    let slopeStderr = 0.0;
    let interceptStderr = 0.0;
    if (n > 2) {
      let ssRes = 0;
      for (let i = 0; i < n; i++) {
        const diff = yArr[i] - yFit[i];
        ssRes += diff * diff;
      }
      const s2 = ssRes / (n - 2);
      slopeStderr = Math.sqrt(Math.max(s2 / sxx, 0));
      interceptStderr = Math.sqrt(Math.max(s2 * (1.0 / n + (meanX * meanX) / sxx), 0));
    }

    return { slope, intercept, r_squared: rSquared, slope_stderr: slopeStderr, intercept_stderr: interceptStderr, y_fit: yFit };
  }

  function makeModelFigure(x, y, yFit, modelLabel, titleText, xTitle, yTitle, hoverLabels) {
    const idx = x.map((_, i) => i).sort((a, b) => x[a] - x[b]);
    const xs = idx.map((i) => x[i]);
    const ys = idx.map((i) => y[i]);
    const yfs = idx.map((i) => yFit[i]);
    const hl = idx.map((i) => hoverLabels[i]);

    return {
      data: [
        {
          x: xs,
          y: ys,
          mode: "markers",
          name: `${modelLabel} (Experimental)`,
          text: hl,
          hovertemplate: "%{text}<br>x = %{x:.5g}<br>y = %{y:.5g}<extra></extra>",
          marker: { size: 9, color: "#0d6efd" },
        },
        {
          x: xs,
          y: yfs,
          mode: "lines",
          name: "Linear Fit",
          line: { color: "#dc3545", width: 2.5 },
        },
      ],
      layout: {
        title: { text: titleText, x: 0.5, xanchor: "center", font: { size: 15 } },
        xaxis: { title: xTitle },
        yaxis: { title: yTitle },
        hovermode: "closest",
        template: "plotly_white",
        legend: { x: 0.02, y: 0.98 },
      },
    };
  }

  // -------------------------------------------------------------------------
  // Isotropic Models: WHP-UDM, SSP-UDM, HWP-UDM
  // -------------------------------------------------------------------------

  function fitIsotropicModel({
    model,
    twoThetaDeg,
    fwhmObsDeg,
    wavelengthNm,
    shapeFactor,
    instState = null,
    deconvMode = "auto",
    wavelengthLabel = "",
  }) {
    if (!Number.isFinite(shapeFactor) || shapeFactor <= 0) {
      throw new SSMValidationError("Shape factor (K) must be a positive number (typically 0.9).");
    }
    if (!Number.isFinite(wavelengthNm) || wavelengthNm <= 0) {
      throw new SSMValidationError("Wavelength (λ) must be positive.");
    }

    const key = String(model || "").trim().toUpperCase();
    const profileMap = { WHP: "lorentzian", SSP: "gaussian", HWP: "voigt" };
    if (!profileMap[key]) {
      throw new SSMValidationError(`Unknown isotropic model '${model}'.`);
    }

    const dec = deconvolveFWHM(twoThetaDeg, fwhmObsDeg, instState, deconvMode, profileMap[key]);
    const warnings = dec.warnings.slice();

    const tth = [], fwObs = [], fwInst = [], fwCorr = [];
    for (let i = 0; i < twoThetaDeg.length; i++) {
      if (dec.validMask[i]) {
        tth.push(twoThetaDeg[i]);
        fwObs.push(fwhmObsDeg[i]);
        fwInst.push(dec.fwhmInst[i]);
        fwCorr.push(dec.fwhmCorr[i]);
      }
    }

    const theta = tth.map((a) => deg2rad(a / 2.0));
    const beta = fwCorr.map((b) => deg2rad(b));
    const dNm = theta.map((th) => wavelengthNm / (2.0 * Math.sin(th)));
    const dStar = dNm.map((d) => 1.0 / d);
    const betaStar = theta.map((th, i) => (beta[i] * Math.cos(th)) / wavelengthNm);

    let x, y, modelLabel, strainName, xTitle, yTitle;
    let sizeNm = null, sizeErr = null, strain = null, strainErr = null, reg;

    if (key === "WHP") {
      modelLabel = "WHP-UDM";
      x = theta.map((th) => (4.0 * Math.sin(th)) / wavelengthNm);
      y = betaStar;
      reg = linearFit(x, y);
      if (reg.intercept <= 0) {
        warnings.push(`Linear intercept is non-positive (${reg.intercept.toExponential(3)} nm⁻¹); crystallite size ⟨D⟩ is physically undefined.`);
      } else {
        sizeNm = shapeFactor / reg.intercept;
        sizeErr = (shapeFactor / (reg.intercept * reg.intercept)) * reg.intercept_stderr;
      }
      strain = reg.slope;
      strainErr = reg.slope_stderr;
      if (strain < 0) warnings.push("Negative slope (compressive/artifactual microstrain) detected in WHP-UDM fit.");
      strainName = "Microstrain ⟨ε⟩";
      xTitle = "4 sin(θ) / λ  (nm⁻¹)";
      yTitle = "β cos(θ) / λ  (nm⁻¹)";
    } else if (key === "SSP") {
      modelLabel = "SSP-UDM";
      x = dNm.map((d) => d * d);
      y = dNm.map((d, i) => (d * betaStar[i]) ** 2);
      reg = linearFit(x, y);
      if (reg.slope <= 0) {
        warnings.push(`Linear slope is non-positive (${reg.slope.toExponential(3)} nm⁻²); crystallite size ⟨D⟩ is physically undefined.`);
      } else {
        sizeNm = shapeFactor / Math.sqrt(reg.slope);
        sizeErr = 0.5 * sizeNm * (reg.slope_stderr / reg.slope);
      }
      if (reg.intercept < 0) {
        warnings.push(`Linear intercept is negative (${reg.intercept.toExponential(3)}); RMS microstrain ⟨ε⟩_rms cannot be extracted as a real number.`);
      } else {
        strain = Math.sqrt(reg.intercept / (2.0 * Math.PI));
        strainErr = strain > 0 ? reg.intercept_stderr / (4.0 * Math.PI * strain) : 0.0;
      }
      strainName = "RMS Microstrain ⟨ε⟩_rms";
      xTitle = "d²  (nm²)";
      yTitle = "(d · β cos(θ) / λ)²";
    } else {
      modelLabel = "HWP-UDM";
      x = betaStar.map((bs, i) => bs / (dStar[i] * dStar[i]));
      y = betaStar.map((bs, i) => (bs / dStar[i]) ** 2);
      reg = linearFit(x, y);
      if (reg.slope <= 0) {
        warnings.push(`Linear slope is non-positive (${reg.slope.toExponential(3)} nm⁻¹); crystallite size ⟨D⟩ is physically undefined.`);
      } else {
        sizeNm = shapeFactor / reg.slope;
        sizeErr = (shapeFactor / (reg.slope * reg.slope)) * reg.slope_stderr;
      }
      if (reg.intercept < 0) {
        warnings.push(`Linear intercept is negative (${reg.intercept.toExponential(3)}); microstrain ⟨ε⟩ cannot be extracted as a real number.`);
      } else {
        strain = 0.5 * Math.sqrt(reg.intercept);
        strainErr = strain > 0 ? reg.intercept_stderr / (8.0 * strain) : 0.0;
      }
      strainName = "Microstrain ⟨ε⟩";
      xTitle = "β* / d*²  (nm)";
      yTitle = "(β* / d*)²";
    }

    const dStr = sizeNm !== null ? `${sizeNm.toFixed(2)} nm` : "N/A";
    const eStr = strain !== null ? strain.toExponential(2) : "N/A";
    const titleText = `${modelLabel} — ⟨D⟩ = ${dStr}   |   ε = ${eStr}   |   R² = ${reg.r_squared.toFixed(4)}`;
    const hoverLabels = tth.map((a, i) => `2θ = ${a.toFixed(3)}°, d = ${dNm[i].toFixed(4)} nm`);
    const figure = makeModelFigure(x, y, reg.y_fit, modelLabel, titleText, xTitle, yTitle, hoverLabels);

    const rows = tth.map((a, i) => ({
      two_theta: a,
      d_nm: dNm[i],
      fwhm_obs: fwObs[i],
      fwhm_inst: fwInst[i],
      fwhm_corr: fwCorr[i],
      x: x[i],
      y: y[i],
      y_fit: reg.y_fit[i],
    }));

    return {
      kind: "isotropic",
      model: modelLabel,
      wavelength_nm: wavelengthNm,
      wavelength_label: wavelengthLabel || `${wavelengthNm.toFixed(6)} nm`,
      shape_factor: shapeFactor,
      deconv_method: dec.methodUsed,
      size_nm: sizeNm,
      size_stderr_nm: sizeErr,
      strain,
      strain_stderr: strainErr,
      strain_name: strainName,
      r_squared: reg.r_squared,
      slope: reg.slope,
      intercept: reg.intercept,
      slope_stderr: reg.slope_stderr,
      intercept_stderr: reg.intercept_stderr,
      n_peaks_used: tth.length,
      warnings,
      rows,
      figure,
    };
  }

  // -------------------------------------------------------------------------
  // Anisotropic Models: WHP-UDSM, WHP-UDEDM, SSP-UDSM
  // -------------------------------------------------------------------------

  function fitAnisotropicModel({
    model,
    twoThetaDeg,
    fwhmObsDeg,
    h,
    k,
    l,
    wavelengthNm,
    shapeFactor,
    S_gpa_inv,
    lattice = null,
    crystalSystem = "cubic",
    instState = null,
    deconvMode = "auto",
    wavelengthLabel = "",
    extraWarnings = [],
  }) {
    if (!Number.isFinite(shapeFactor) || shapeFactor <= 0) {
      throw new SSMValidationError("Shape factor (K) must be a positive number (typically 0.9).");
    }
    if (!Number.isFinite(wavelengthNm) || wavelengthNm <= 0) {
      throw new SSMValidationError("Wavelength (λ) must be positive.");
    }

    const aliasMap = {
      UDSM: "WHP-UDSM",
      "WHP-UDSM": "WHP-UDSM",
      UDEDM: "WHP-UDEDM",
      "WHP-UDEDM": "WHP-UDEDM",
      "UDSM - SSP": "SSP-UDSM",
      "SSP-UDSM": "SSP-UDSM",
    };
    const key = aliasMap[String(model || "").trim().toUpperCase()];
    if (!key) throw new SSMValidationError(`Unknown anisotropic model '${model}'.`);

    const profile = key === "SSP-UDSM" ? "gaussian" : "lorentzian";
    const dec = deconvolveFWHM(twoThetaDeg, fwhmObsDeg, instState, deconvMode, profile);
    const warnings = [...extraWarnings, ...dec.warnings];

    const tth = [], fwObs = [], fwInst = [], fwCorr = [], hv = [], kv = [], lv = [];
    for (let i = 0; i < twoThetaDeg.length; i++) {
      if (dec.validMask[i]) {
        tth.push(twoThetaDeg[i]);
        fwObs.push(fwhmObsDeg[i]);
        fwInst.push(dec.fwhmInst[i]);
        fwCorr.push(dec.fwhmCorr[i]);
        hv.push(h[i]);
        kv.push(k[i]);
        lv.push(l[i]);
      }
    }

    const E_gpa = computeYoungsModulusGPa(hv, kv, lv, S_gpa_inv, lattice);
    const theta = tth.map((a) => deg2rad(a / 2.0));
    const beta = fwCorr.map((b) => deg2rad(b));
    const dNm = theta.map((th) => wavelengthNm / (2.0 * Math.sin(th)));
    const betaStar = theta.map((th, i) => (beta[i] * Math.cos(th)) / wavelengthNm);

    let x, y, reg, sizeNm = null, sizeErr = null, strain = null, strainErr = null;
    let epsHkl = new Array(tth.length).fill(null);
    let extraMetricName = "", extraMetricVal = null, extraMetricUnit = "", strainName = "", xTitle = "", yTitle = "";

    const mean = (arr) => arr.reduce((a, b) => a + b, 0) / arr.length;

    if (key === "WHP-UDSM") {
      x = theta.map((th, i) => (4.0 * Math.sin(th)) / (wavelengthNm * E_gpa[i]));
      y = betaStar;
      reg = linearFit(x, y);
      if (reg.intercept <= 0) {
        warnings.push(`Linear intercept is non-positive (${reg.intercept.toExponential(3)} nm⁻¹); crystallite size ⟨D⟩ is physically undefined.`);
      } else {
        sizeNm = shapeFactor / reg.intercept;
        sizeErr = (shapeFactor / (reg.intercept * reg.intercept)) * reg.intercept_stderr;
      }
      const sigmaGpa = reg.slope;
      extraMetricName = "Uniform Stress (σ)";
      extraMetricVal = sigmaGpa * 1000.0;
      extraMetricUnit = "MPa";
      epsHkl = E_gpa.map((e) => sigmaGpa / e);
      strain = mean(epsHkl);
      strainErr = mean(E_gpa.map((e) => reg.slope_stderr / e));
      if (sigmaGpa < 0) warnings.push("Negative slope (compressive/artifactual lattice stress σ) detected in WHP-UDSM fit.");
      strainName = "Mean Microstrain ⟨ε⟩";
      xTitle = "4 sin(θ) / (λ · E_hkl)  (nm⁻¹·GPa⁻¹)";
      yTitle = "β cos(θ) / λ  (nm⁻¹)";
    } else if (key === "WHP-UDEDM") {
      const f4s2 = 4.0 * Math.SQRT2;
      x = theta.map((th, i) => (f4s2 * Math.sin(th)) / (wavelengthNm * Math.sqrt(E_gpa[i])));
      y = betaStar;
      reg = linearFit(x, y);
      if (reg.intercept <= 0) {
        warnings.push(`Linear intercept is non-positive (${reg.intercept.toExponential(3)} nm⁻¹); crystallite size ⟨D⟩ is physically undefined.`);
      } else {
        sizeNm = shapeFactor / reg.intercept;
        sizeErr = (shapeFactor / (reg.intercept * reg.intercept)) * reg.intercept_stderr;
      }
      extraMetricName = "Energy Density (u)";
      extraMetricUnit = "kJ/m³";
      if (reg.slope < 0) {
        warnings.push("Negative slope detected in WHP-UDEDM fit; √u < 0 is non-physical, so strain energy density u cannot be extracted.");
      } else {
        const uGpa = reg.slope * reg.slope;
        extraMetricVal = uGpa * 1e6;
        epsHkl = E_gpa.map((e) => Math.sqrt((2.0 * uGpa) / e));
        strain = mean(epsHkl);
        strainErr = mean(E_gpa.map((e) => reg.slope_stderr * Math.sqrt(2.0 / e)));
      }
      strainName = "Mean Microstrain ⟨ε⟩";
      xTitle = "4√2 sin(θ) / (λ · √E_hkl)  (nm⁻¹·GPa⁻¹/²)";
      yTitle = "β cos(θ) / λ  (nm⁻¹)";
    } else {
      // SSP-UDSM
      x = E_gpa.map((e, i) => (e * dNm[i]) ** 2);
      y = E_gpa.map((e, i) => (e * dNm[i] * betaStar[i]) ** 2);
      reg = linearFit(x, y);
      if (reg.slope <= 0) {
        warnings.push(`Linear slope is non-positive (${reg.slope.toExponential(3)} nm⁻²); crystallite size ⟨D⟩ is physically undefined.`);
      } else {
        sizeNm = shapeFactor / Math.sqrt(reg.slope);
        sizeErr = 0.5 * sizeNm * (reg.slope_stderr / reg.slope);
      }
      extraMetricName = "RMS Uniform Stress (σ_rms)";
      extraMetricUnit = "MPa";
      if (reg.intercept < 0) {
        warnings.push(`Linear intercept is negative (${reg.intercept.toExponential(3)} GPa²); RMS stress σ_rms and microstrain cannot be extracted.`);
      } else {
        const sigmaRmsGpa = Math.sqrt(reg.intercept / (2.0 * Math.PI));
        extraMetricVal = sigmaRmsGpa * 1000.0;
        epsHkl = E_gpa.map((e) => sigmaRmsGpa / e);
        strain = mean(epsHkl);
        const sigmaErrGpa = sigmaRmsGpa > 0 ? reg.intercept_stderr / (4.0 * Math.PI * sigmaRmsGpa) : 0.0;
        strainErr = mean(E_gpa.map((e) => sigmaErrGpa / e));
      }
      strainName = "Mean RMS Microstrain ⟨ε⟩_rms";
      xTitle = "(E_hkl · d)²  (GPa²·nm²)";
      yTitle = "(E_hkl · d · β cos(θ) / λ)²  (GPa²)";
    }

    const dStr = sizeNm !== null ? `${sizeNm.toFixed(2)} nm` : "N/A";
    const eStr = strain !== null ? strain.toExponential(2) : "N/A";
    const titleText = `${key} — ⟨D⟩ = ${dStr}   |   ⟨ε⟩ = ${eStr}   |   R² = ${reg.r_squared.toFixed(4)}`;
    const fmtIdx = (v) => (Math.abs(v - Math.round(v)) < 1e-6 ? Math.round(v) : v);
    const hoverLabels = tth.map(
      (a, i) => `(${fmtIdx(hv[i])} ${fmtIdx(kv[i])} ${fmtIdx(lv[i])}) | 2θ = ${a.toFixed(3)}° | E_hkl = ${E_gpa[i].toFixed(1)} GPa`
    );
    const figure = makeModelFigure(x, y, reg.y_fit, key, titleText, xTitle, yTitle, hoverLabels);

    const rows = tth.map((a, i) => ({
      h: fmtIdx(hv[i]),
      k: fmtIdx(kv[i]),
      l: fmtIdx(lv[i]),
      two_theta: a,
      d_nm: dNm[i],
      fwhm_obs: fwObs[i],
      fwhm_inst: fwInst[i],
      fwhm_corr: fwCorr[i],
      E_hkl_GPa: E_gpa[i],
      epsilon_hkl: epsHkl[i],
      x: x[i],
      y: y[i],
      y_fit: reg.y_fit[i],
    }));

    return {
      kind: "anisotropic",
      model: key,
      crystal_system: CRYSTAL_SYSTEMS[crystalSystem] || crystalSystem,
      wavelength_nm: wavelengthNm,
      wavelength_label: wavelengthLabel || `${wavelengthNm.toFixed(6)} nm`,
      shape_factor: shapeFactor,
      deconv_method: dec.methodUsed,
      size_nm: sizeNm,
      size_stderr_nm: sizeErr,
      strain,
      strain_stderr: strainErr,
      strain_name: strainName,
      extra_metric_name: extraMetricName,
      extra_metric_val: extraMetricVal,
      extra_metric_unit: extraMetricUnit,
      r_squared: reg.r_squared,
      slope: reg.slope,
      intercept: reg.intercept,
      slope_stderr: reg.slope_stderr,
      intercept_stderr: reg.intercept_stderr,
      n_peaks_used: tth.length,
      warnings,
      rows,
      figure,
    };
  }

  // -------------------------------------------------------------------------
  // Structured CSV / TXT Exporters
  // -------------------------------------------------------------------------

  function exportInstrumentalText(instResult, fmt = "csv") {
    const sep = fmt === "csv" ? "," : "\t";
    const st = instResult.inst_state;
    const p = st.params;
    const lines = [
      `# Size Strain Model (SSM) — Instrumental Calibration Report`,
      `# Fit Model: ${st.fit_type.toUpperCase()} | R^2 = ${st.r_squared.toFixed(6)} | RMSE = ${st.rmse.toFixed(6)} deg`,
      `# Parameters: U=${p.U.toExponential(6)}, V=${p.V.toExponential(6)}, W=${p.W.toExponential(6)}, X=${p.X.toExponential(6)}, Y=${p.Y.toExponential(6)}`,
      ["2-theta_deg", "theta_rad", "FWHM_obs_deg", "FWHM_fit_deg", "residual_deg"].join(sep),
    ];
    for (let i = 0; i < instResult.two_theta.length; i++) {
      const tth = instResult.two_theta[i];
      const obs = instResult.fwhm_obs[i];
      const fit = instResult.fwhm_fit[i];
      lines.push(
        [tth.toFixed(6), deg2rad(tth / 2.0).toFixed(6), obs.toFixed(6), fit.toFixed(6), (obs - fit).toExponential(6)].join(sep)
      );
    }
    return lines.join("\n") + "\n";
  }

  function exportModelText(result, fmt = "csv") {
    const sep = fmt === "csv" ? "," : "\t";
    const dStr =
      result.size_nm !== null ? `${result.size_nm.toFixed(4)} +/- ${result.size_stderr_nm.toFixed(4)} nm` : "N/A";
    const eStr =
      result.strain !== null && result.strain_stderr !== null
        ? `${result.strain.toExponential(6)} +/- ${result.strain_stderr.toExponential(6)}`
        : "N/A";
    const lines = [
      `# Size Strain Model (SSM) — ${result.model} Analysis Report`,
      `# Wavelength: ${result.wavelength_label} | Shape Factor K: ${result.shape_factor} | Deconvolution: ${result.deconv_method}`,
      `# Average Crystallite Size <D>: ${dStr}`,
      `# ${result.strain_name}: ${eStr}`,
    ];
    if (result.extra_metric_name) {
      const ev = result.extra_metric_val !== null ? `${result.extra_metric_val.toFixed(4)} ${result.extra_metric_unit}` : "N/A";
      lines.push(`# ${result.extra_metric_name}: ${ev}`);
    }
    lines.push(
      `# Linear Fit: slope=${result.slope.toExponential(6)} (+/- ${result.slope_stderr.toExponential(6)}), intercept=${result.intercept.toExponential(6)} (+/- ${result.intercept_stderr.toExponential(6)}), R^2=${result.r_squared.toFixed(6)}`
    );

    if (result.kind === "anisotropic") {
      lines.push(
        ["h", "k", "l", "2-theta_deg", "d_nm", "FWHM_obs_deg", "FWHM_inst_deg", "FWHM_corr_deg", "E_hkl_GPa", "epsilon_hkl", "x_plot", "y_plot", "y_fit"].join(sep)
      );
      for (const r of result.rows) {
        const eps = r.epsilon_hkl !== null ? r.epsilon_hkl.toExponential(6) : "NaN";
        lines.push(
          [r.h, r.k, r.l, r.two_theta.toFixed(6), r.d_nm.toFixed(6), r.fwhm_obs.toFixed(6), r.fwhm_inst.toFixed(6), r.fwhm_corr.toFixed(6), r.E_hkl_GPa.toFixed(4), eps, r.x.toExponential(6), r.y.toExponential(6), r.y_fit.toExponential(6)].join(sep)
        );
      }
    } else {
      lines.push(
        ["2-theta_deg", "d_nm", "FWHM_obs_deg", "FWHM_inst_deg", "FWHM_corr_deg", "x_plot", "y_plot", "y_fit"].join(sep)
      );
      for (const r of result.rows) {
        lines.push(
          [r.two_theta.toFixed(6), r.d_nm.toFixed(6), r.fwhm_obs.toFixed(6), r.fwhm_inst.toFixed(6), r.fwhm_corr.toFixed(6), r.x.toExponential(6), r.y.toExponential(6), r.y_fit.toExponential(6)].join(sep)
        );
      }
    }
    return lines.join("\n") + "\n";
  }

  return {
    SSMValidationError,
    WAVELENGTHS_NM,
    CRYSTAL_SYSTEMS,
    resolveWavelength,
    parseDiffractionCSV,
    fitInstrumentalFile,
    evaluateInstrumentalFWHM,
    deconvolveFWHM,
    buildFullVoigtMatrix,
    prepareComplianceGpaInv,
    directionCosines,
    computeYoungsModulusGPa,
    linearFit,
    fitIsotropicModel,
    fitAnisotropicModel,
    exportInstrumentalText,
    exportModelText,
  };
});
