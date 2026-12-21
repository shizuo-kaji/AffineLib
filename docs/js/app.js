import * as al from "./affinelib.js";

// ---------------------------------------------------------------------------
// Bilingual i18n dictionary
// ---------------------------------------------------------------------------
const I18N = {
  en: {
    title: "AffineLib — Interactive 3D Affine Transformation Demo",
    subtitle: "Lie-theoretic parametrization of Aff⁺(3) (Kaji & Ochiai, SIAM J. Imaging Sciences, 2016)",
    tabCompare: "Blending Comparison",
    tabSimplex: "3-Pose Barycentric Blend",
    tabCalc: "4×4 Matrix Decomposition",
    tabRef: "Mathematical Reference",
    presetLabel: "Preset:",
    presetLargeRot: "Large Rotation (175°) + Anisotropic Shear",
    presetMultiTurn: "Multi-Turn Screw Motion (540° continuous logSEc)",
    presetShearTwist: "90° Twist + Non-Uniform Stretch",
    playBtn: "Play",
    pauseBtn: "Pause",
    resetCam: "Reset View",
    mSSE: "SSE (expSym + expSE)",
    mSRL: "SRL (expSym + expSO + t)",
    mSQL: "Polar + Quat (SQL)",
    mLIN: "Linear Matrix Blend",
    chartTitle: "Volume Ratio det(A(t)) Across t ∈ [0, 1]",
    chartHint: "Click or drag chart to scrub t",
    simplexTitle: "Interactive Barycentric Weight Triangle",
    simplexDesc: "Click or drag inside the triangle to blend three 3D affine poses M₁, M₂, M₃ with weights (w₁, w₂, w₃), w₁ + w₂ + w₃ = 1.",
    simplexCompareTitle: "3-Pose Result: SSE vs. Linear Blending",
    calcInputTitle: "Input 4×4 Affine Matrix M (Column-Vector Convention)",
    loadSample: "Load Sample Pose",
    loadIdentity: "Identity",
    computeBtn: "Decompose",
    dropHint: 'Drop a JSON file containing a 4×4 matrix (array or {"M": [[...]]}) to decompose client-side',
    calcOutputTitle: "Kaji–Ochiai Decomposition & 12D Vector Φ(M)",
    refSchemeTitle: "Parametrization Scheme",
    refMathTitle: "Euclidean Parametrization of Aff⁺(3)",
    refMathBody: "In the column-vector convention, an orientation-preserving affine matrix factors uniquely via polar decomposition into rotation and symmetric positive definite stretch/shear:",
    refDetNote: "Because log(det(expSym(log S))) = tr(log S) is linear in the parameter vector, volume distortion interpolates monotonically as det(A(t)) = det(A₀)¹⁻ᵗ det(A₁)ᵗ and never collapses to zero or inverts.",
    refCiteTitle: "Verified Citation & Conventions",
  },
  ja: {
    title: "AffineLib — 3次元アフィン変換の対話型デモ",
    subtitle: "Aff⁺(3) のリー理論的パラメータ化 (Kaji & Ochiai, SIAM J. Imaging Sciences, 2016)",
    tabCompare: "ブレンド手法の比較",
    tabSimplex: "3姿勢バリセントリック補間",
    tabCalc: "4×4 行列分解",
    tabRef: "数理リファレンス",
    presetLabel: "プリセット:",
    presetLargeRot: "大回転 (175°) + 異方性シアー",
    presetMultiTurn: "多回転スクリュー運動 (540° 連続対数 logSEc)",
    presetShearTwist: "90° ねじれ + 非一様伸縮",
    playBtn: "再生",
    pauseBtn: "一時停止",
    resetCam: "視点リセット",
    mSSE: "SSE (expSym + expSE)",
    mSRL: "SRL (expSym + expSO + t)",
    mSQL: "極分解 + 四元数 (SQL)",
    mLIN: "線形行列ブレンド",
    chartTitle: "体積比 det(A(t)) の推移 (t ∈ [0, 1])",
    chartHint: "グラフをクリック・ドラッグして t を変更",
    simplexTitle: "重心座標ウェイト三角形",
    simplexDesc: "三角形内をクリック・ドラッグして、3つの3次元アフィン姿勢 M₁, M₂, M₃ を重み (w₁, w₂, w₃) でブレンドします。",
    simplexCompareTitle: "3姿勢ブレンド比較: SSE vs. 線形",
    calcInputTitle: "入力 4×4 アフィン行列 M (列ベクトル規約)",
    loadSample: "サンプル姿勢を読込",
    loadIdentity: "単位行列",
    computeBtn: "分解を実行",
    dropHint: '4×4 行列の JSON ファイル (配列または {"M": [[...]]}) をドロップするとブラウザ内で分解します',
    calcOutputTitle: "Kaji–Ochiai 分解および 12次元ベクトル Φ(M)",
    refSchemeTitle: "パラメータ化スキーム",
    refMathTitle: "Aff⁺(3) のユークリッド空間パラメータ化",
    refMathBody: "列ベクトル規約のもとで、向きを保つアフィン行列は極分解により回転行列と正定値対称行列 (伸縮・シアー) に一意に分解されます。",
    refDetNote: "log(det(expSym(log S))) = tr(log S) がパラメータに関して線形なため、体積比は det(A(t)) = det(A₀)¹⁻ᵗ det(A₁)ᵗ と単調に変化し、線形ブレンドのような体積崩壊や反転が起きません。",
    refCiteTitle: "文献情報と規約",
  },
};

let lang = "en";

function applyLanguage() {
  document.documentElement.lang = lang;
  const dict = I18N[lang];
  for (const el of document.querySelectorAll("[data-i18n]")) {
    const key = el.getAttribute("data-i18n");
    if (dict[key]) el.textContent = dict[key];
  }
  const playBtn = document.getElementById("playBtn");
  if (playBtn) playBtn.textContent = playing ? dict.pauseBtn : dict.playBtn;
}

// ---------------------------------------------------------------------------
// 3D Geometry (Bar / Prism with front face marker & local frame axes)
// ---------------------------------------------------------------------------
const CUBE_VERTS = [
  [-0.95, -0.45, -0.45],
  [ 0.95, -0.45, -0.45],
  [ 0.95,  0.45, -0.45],
  [-0.95,  0.45, -0.45],
  [-0.95, -0.45,  0.45],
  [ 0.95, -0.45,  0.45],
  [ 0.95,  0.45,  0.45],
  [-0.95,  0.45,  0.45],
];

const CUBE_FACES = [
  [0, 1, 2, 3], // back
  [4, 5, 6, 7], // front
  [0, 1, 5, 4], // bottom
  [2, 3, 7, 6], // top
  [0, 3, 7, 4], // left
  [1, 2, 6, 5], // right (+x highlighted)
];

const CUBE_EDGES = [
  [0, 1], [1, 2], [2, 3], [3, 0],
  [4, 5], [5, 6], [6, 7], [7, 4],
  [0, 4], [1, 5], [2, 6], [3, 7],
];

// Camera state shared across viewports
let camYaw = 0.55;
let camPitch = 0.35;
let camDist = 6.2;

function projectPoint(p, w, h) {
  const cy = Math.cos(camYaw), sy = Math.sin(camYaw);
  const cp = Math.cos(camPitch), sp = Math.sin(camPitch);
  const x1 = cy * p[0] + sy * p[2];
  const z1 = -sy * p[0] + cy * p[2];
  const y2 = cp * p[1] - sp * z1;
  const z2 = sp * p[1] + cp * z1 + camDist;
  const scale = Math.min(w, h) * 0.95 / Math.max(z2, 0.5);
  return { x: w * 0.5 + x1 * scale, y: h * 0.5 - y2 * scale, z: z2 };
}

function setupHiDPI(canvas) {
  const rect = canvas.getBoundingClientRect();
  const dpr = Math.min(window.devicePixelRatio || 1, 2);
  const w = Math.max(100, Math.round(rect.width));
  const h = Math.max(100, Math.round(rect.height));
  if (canvas.width !== w * dpr || canvas.height !== h * dpr) {
    canvas.width = w * dpr;
    canvas.height = h * dpr;
  }
  const ctx = canvas.getContext("2d");
  ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
  return { ctx, w, h };
}

function drawScene(canvas, M, accentColor, ghostMatrices = []) {
  const { ctx, w, h } = setupHiDPI(canvas);
  ctx.clearRect(0, 0, w, h);

  // Subtle floor grid at y = -1.25
  ctx.strokeStyle = "#e8edf3";
  ctx.lineWidth = 1;
  for (let g = -2; g <= 2; g++) {
    const a = projectPoint([g, -1.25, -2], w, h);
    const b = projectPoint([g, -1.25, 2], w, h);
    ctx.beginPath(); ctx.moveTo(a.x, a.y); ctx.lineTo(b.x, b.y); ctx.stroke();
    const c = projectPoint([-2, -1.25, g], w, h);
    const d = projectPoint([2, -1.25, g], w, h);
    ctx.beginPath(); ctx.moveTo(c.x, c.y); ctx.lineTo(d.x, d.y); ctx.stroke();
  }

  // Ghost target poses (wireframe)
  ctx.setLineDash([3, 3]);
  ctx.strokeStyle = "#cbd5e1";
  ctx.lineWidth = 1;
  for (const G of ghostMatrices) {
    const gv = CUBE_VERTS.map((v) => projectPoint(al.transformPoint(G, v), w, h));
    for (const [i, j] of CUBE_EDGES) {
      ctx.beginPath(); ctx.moveTo(gv[i].x, gv[i].y); ctx.lineTo(gv[j].x, gv[j].y); ctx.stroke();
    }
  }
  ctx.setLineDash([]);

  // Transformed solid box (painter's algorithm)
  const worldV = CUBE_VERTS.map((v) => al.transformPoint(M, v));
  const projV = worldV.map((v) => projectPoint(v, w, h));
  const det = al.det3(al.linearPart(M));

  const faceOrder = CUBE_FACES.map((f, idx) => ({
    f,
    idx,
    depth: f.reduce((s, vi) => s + projV[vi].z, 0) / 4,
  })).sort((a, b) => b.depth - a.depth);

  for (const { f, idx } of faceOrder) {
    ctx.beginPath();
    ctx.moveTo(projV[f[0]].x, projV[f[0]].y);
    for (let k = 1; k < 4; k++) ctx.lineTo(projV[f[k]].x, projV[f[k]].y);
    ctx.closePath();
    if (det <= 0) {
      ctx.fillStyle = idx === 5 ? "rgba(190, 18, 60, 0.42)" : "rgba(190, 18, 60, 0.18)";
    } else if (idx === 5) {
      ctx.fillStyle = accentColor + "55";
    } else {
      ctx.fillStyle = accentColor + "20";
    }
    ctx.fill();
    ctx.strokeStyle = det <= 0 ? "#be123c" : accentColor;
    ctx.lineWidth = idx === 5 ? 1.8 : 1.1;
    ctx.stroke();
  }

  // Local frame axes at transformed origin
  const o = projectPoint(al.transformPoint(M, [0, 0, 0]), w, h);
  const axisDefs = [
    { end: [1.3, 0, 0], color: "#dc2626", label: "x" },
    { end: [0, 0.85, 0], color: "#16a34a", label: "y" },
    { end: [0, 0, 0.85], color: "#2563eb", label: "z" },
  ];
  ctx.lineWidth = 2;
  for (const ax of axisDefs) {
    const e = projectPoint(al.transformPoint(M, ax.end), w, h);
    ctx.strokeStyle = ax.color;
    ctx.beginPath(); ctx.moveTo(o.x, o.y); ctx.lineTo(e.x, e.y); ctx.stroke();
  }
}

function bindOrbit(canvas) {
  let dragging = false;
  let lx = 0, ly = 0;
  canvas.addEventListener("pointerdown", (e) => {
    dragging = true;
    lx = e.clientX; ly = e.clientY;
    canvas.setPointerCapture(e.pointerId);
  });
  canvas.addEventListener("pointermove", (e) => {
    if (!dragging) return;
    camYaw += (e.clientX - lx) * 0.008;
    camPitch = Math.max(-1.2, Math.min(1.2, camPitch + (e.clientY - ly) * 0.008));
    lx = e.clientX; ly = e.clientY;
    renderActive();
  });
  canvas.addEventListener("pointerup", () => { dragging = false; });
  canvas.addEventListener("wheel", (e) => {
    e.preventDefault();
    camDist = Math.max(3.2, Math.min(11.0, camDist + e.deltaY * 0.004));
    renderActive();
  }, { passive: false });
}

// ---------------------------------------------------------------------------
// Presets for Tab 1 (Comparison)
// ---------------------------------------------------------------------------
function makePose(axis, angleDeg, diag, trans) {
  const th = (angleDeg * Math.PI) / 180;
  const n = al.vecNorm(axis);
  const w = [(axis[0] / n) * th, (axis[1] / n) * th, (axis[2] / n) * th];
  const R = al.expSO(al.hatSO(w));
  const S = [
    [diag[0], 0.12 * (diag[0] - diag[2]), 0],
    [0.12 * (diag[0] - diag[2]), diag[1], 0],
    [0, 0, diag[2]],
  ];
  return al.pad(al.matMul(R, S), trans, 1.0, "col");
}

function buildMultiTurnKeyframes() {
  const xi1 = al.pad(al.hatSO([0, 3 * Math.PI, 0]), [2.4, 0.6, 0.0], 0.0, "col");
  const logS1 = [[0.25, 0, 0], [0, -0.2, 0], [0, 0, 0.1]];
  const K = [];
  for (let j = 0; j <= 4; j++) {
    const s = j / 4;
    K.push(
      al.matMul(
        al.expSE(al.matScale(xi1, s), "col"),
        al.pad(al.expSym(al.matScale(logS1, s)), [0, 0, 0], 1.0, "col")
      )
    );
  }
  let prevSE = al.zeros(4, 4);
  let prevR = al.zeros(3, 3);
  for (let j = 0; j <= 4; j++) {
    const { R } = al.parametriseGL(al.linearPart(K[j]), "col");
    const t = al.transPart(K[j], "col");
    prevSE = al.logSEc(al.pad(R, t, 1.0, "col"), prevSE, "col");
    prevR = al.logSOc(R, prevR);
  }
  const { logS: logSEnd } = al.parametriseGL(al.linearPart(K[4]), "col");
  return { M0: K[0], M1: K[4], unwrappedLogSE: prevSE, unwrappedLogR: prevR, logSEnd };
}

const MULTI_TURN_DATA = buildMultiTurnKeyframes();

const PRESETS = {
  large_rot_shear: {
    M0: al.pad(al.eye(3), [-1.15, 0.0, 0.0]),
    M1: makePose([0, 1, 0.15], 175, [1.55, 0.65, 1.15], [1.15, 0.15, 0.0]),
    multiTurn: false,
  },
  multi_turn_screw: {
    M0: MULTI_TURN_DATA.M0,
    M1: MULTI_TURN_DATA.M1,
    unwrappedLogSE: MULTI_TURN_DATA.unwrappedLogSE,
    unwrappedLogR: MULTI_TURN_DATA.unwrappedLogR,
    logSEnd: MULTI_TURN_DATA.logSEnd,
    multiTurn: true,
  },
  pure_shear_twist: {
    M0: al.pad(al.eye(3), [-0.9, 0.0, 0.0]),
    M1: makePose([0.3, 0.9, 0.2], 90, [1.9, 0.55, 1.25], [0.9, 0.3, 0.1]),
    multiTurn: false,
  },
};

function evalPreset(key, t, mode) {
  const p = PRESETS[key];
  if (!p.multiTurn) {
    return al.lerpAff(p.M0, p.M1, t, mode, "col", true);
  }
  if (mode === "sse") {
    const SE_t = al.expSE(al.matScale(p.unwrappedLogSE, t), "col");
    const S_t = al.pad(al.expSym(al.matScale(p.logSEnd, t)), [0, 0, 0], 1.0, "col");
    return al.matMul(SE_t, S_t);
  }
  if (mode === "srl") {
    const R_t = al.expSO(al.matScale(p.unwrappedLogR, t));
    const S_t = al.expSym(al.matScale(p.logSEnd, t));
    const t1 = al.transPart(p.M1, "col");
    return al.pad(al.matMul(R_t, S_t), [t1[0] * t, t1[1] * t, t1[2] * t], 1.0, "col");
  }
  // Principal-branch methods wrap past pi -> shows why continuous logSEc/logSOc unwrapping matters!
  return al.lerpAff(p.M0, p.M1, t, mode, "col", true);
}

function getPresetEndpoints(key) {
  const p = PRESETS[key];
  return [p.M0, p.M1];
}

// ---------------------------------------------------------------------------
// Volume det(A(t)) Chart
// ---------------------------------------------------------------------------
function drawDetChart(presetKey, tCur) {
  const canvas = document.getElementById("detChart");
  const { ctx, w, h } = setupHiDPI(canvas);
  ctx.clearRect(0, 0, w, h);

  const N = 80;
  const methods = [
    { id: "sse", color: "#1d4ed8" },
    { id: "srl", color: "#0f766e" },
    { id: "quat_linear", color: "#b45309" },
    { id: "linear", color: "#be123c" },
  ];
  const series = methods.map((m) => {
    const ys = [];
    for (let i = 0; i <= N; i++) {
      const tt = i / N;
      ys.push(al.det3(al.linearPart(evalPreset(presetKey, tt, m.id))));
    }
    return { ...m, ys };
  });

  let yMin = 0.0;
  let yMax = 1.0;
  for (const s of series) {
    for (const y of s.ys) {
      if (y < yMin) yMin = y;
      if (y > yMax) yMax = y;
    }
  }
  const padY = Math.max(0.1, (yMax - yMin) * 0.12);
  yMin -= padY;
  yMax += padY;

  const ml = 54, mr = 18, mt = 14, mb = 28;
  const pw = w - ml - mr;
  const ph = h - mt - mb;
  const xOf = (t) => ml + t * pw;
  const yOf = (y) => mt + (1 - (y - yMin) / (yMax - yMin)) * ph;

  // Grid & ticks
  ctx.strokeStyle = "#e2e8f0";
  ctx.fillStyle = "#64748b";
  ctx.font = "11px Inter, sans-serif";
  ctx.textAlign = "right";
  ctx.textBaseline = "middle";
  const ticks = 5;
  for (let i = 0; i <= ticks; i++) {
    const yv = yMin + (i / ticks) * (yMax - yMin);
    const py = yOf(yv);
    ctx.beginPath(); ctx.moveTo(ml, py); ctx.lineTo(ml + pw, py); ctx.stroke();
    ctx.fillText(yv.toFixed(2), ml - 7, py);
  }
  ctx.textAlign = "center";
  ctx.textBaseline = "top";
  for (let i = 0; i <= 4; i++) {
    const tv = i * 0.25;
    ctx.fillText(tv.toFixed(2), xOf(tv), mt + ph + 7);
  }

  // Zero reference line
  if (yMin < 0 && yMax > 0) {
    ctx.save();
    ctx.setLineDash([4, 4]);
    ctx.strokeStyle = "#94a3b8";
    const py0 = yOf(0);
    ctx.beginPath(); ctx.moveTo(ml, py0); ctx.lineTo(ml + pw, py0); ctx.stroke();
    ctx.restore();
  }

  // Curves
  for (const s of series) {
    ctx.strokeStyle = s.color;
    ctx.lineWidth = s.id === "sse" ? 2.4 : 1.7;
    ctx.beginPath();
    for (let i = 0; i <= N; i++) {
      const px = xOf(i / N);
      const py = yOf(s.ys[i]);
      if (i === 0) ctx.moveTo(px, py);
      else ctx.lineTo(px, py);
    }
    ctx.stroke();
  }

  // Vertical scrubber cursor
  const cx = xOf(tCur);
  ctx.strokeStyle = "#0f172a";
  ctx.lineWidth = 1.2;
  ctx.beginPath(); ctx.moveTo(cx, mt); ctx.lineTo(cx, mt + ph); ctx.stroke();
}

// ---------------------------------------------------------------------------
// Tab 2: 3-Pose Barycentric Simplex Pad
// ---------------------------------------------------------------------------
const SIMPLEX_POSES = [
  makePose([0, 0, 1], -65, [1.5, 0.7, 1.0], [-0.9, -0.5, 0]),
  makePose([0, 1, 0], 110, [0.75, 1.45, 0.9], [0.9, -0.4, 0.2]),
  makePose([1, 0.2, 0], 95, [1.1, 0.85, 1.45], [0.0, 0.85, -0.2]),
];
let simplexW = [1 / 3, 1 / 3, 1 / 3];

function simplexVerts(w, h) {
  return [
    { x: w * 0.14, y: h * 0.86, label: "M₁" },
    { x: w * 0.86, y: h * 0.86, label: "M₂" },
    { x: w * 0.50, y: h * 0.14, label: "M₃" },
  ];
}

function renderSimplex() {
  const padCanvas = document.getElementById("simplexCanvas");
  const { ctx, w, h } = setupHiDPI(padCanvas);
  ctx.clearRect(0, 0, w, h);
  const vs = simplexVerts(w, h);

  ctx.beginPath();
  ctx.moveTo(vs[0].x, vs[0].y);
  ctx.lineTo(vs[1].x, vs[1].y);
  ctx.lineTo(vs[2].x, vs[2].y);
  ctx.closePath();
  ctx.fillStyle = "#eff6ff";
  ctx.fill();
  ctx.strokeStyle = "#1d4ed8";
  ctx.lineWidth = 1.6;
  ctx.stroke();

  ctx.fillStyle = "#0f172a";
  ctx.font = "600 13px Inter, sans-serif";
  ctx.textAlign = "center";
  ctx.fillText("M₁", vs[0].x - 14, vs[0].y + 14);
  ctx.fillText("M₂", vs[1].x + 14, vs[1].y + 14);
  ctx.fillText("M₃", vs[2].x, vs[2].y - 10);

  const px = simplexW[0] * vs[0].x + simplexW[1] * vs[1].x + simplexW[2] * vs[2].x;
  const py = simplexW[0] * vs[0].y + simplexW[1] * vs[1].y + simplexW[2] * vs[2].y;
  ctx.beginPath();
  ctx.arc(px, py, 7, 0, 2 * Math.PI);
  ctx.fillStyle = "#1d4ed8";
  ctx.fill();
  ctx.strokeStyle = "#ffffff";
  ctx.lineWidth = 2;
  ctx.stroke();

  document.getElementById("simplexWeights").textContent =
    `w₁ = ${simplexW[0].toFixed(3)}, w₂ = ${simplexW[1].toFixed(3)}, w₃ = ${simplexW[2].toFixed(3)}`;

  const Msse = al.blendAff(SIMPLEX_POSES, simplexW, "sse", "col", true);
  const Mlin = al.blendAff(SIMPLEX_POSES, simplexW, "linear", "col", true);
  document.getElementById("simplexDetSSE").textContent = `det = ${al.det3(al.linearPart(Msse)).toFixed(3)}`;
  document.getElementById("simplexDetLIN").textContent = `det = ${al.det3(al.linearPart(Mlin)).toFixed(3)}`;
  drawScene(document.getElementById("simplexCanvasSSE"), Msse, "#1d4ed8", SIMPLEX_POSES);
  drawScene(document.getElementById("simplexCanvasLIN"), Mlin, "#be123c", SIMPLEX_POSES);
}

// ---------------------------------------------------------------------------
// Tab 3: Custom 4x4 Calculator & JSON Drag-and-Drop
// ---------------------------------------------------------------------------
function fmtMat(M) {
  return M.map((row) => "[ " + row.map((v) => v.toFixed(5).padStart(9, " ")).join(" ") + " ]").join("\n");
}

function setCalcInputs(M) {
  const inputs = document.querySelectorAll("#matrixInputs input");
  for (let r = 0; r < 4; r++) {
    for (let c = 0; c < 4; c++) {
      inputs[r * 4 + c].value = String(Number(M[r][c]));
    }
  }
}

function getCalcInputs() {
  const inputs = document.querySelectorAll("#matrixInputs input");
  const M = al.zeros(4, 4);
  for (let r = 0; r < 4; r++) {
    for (let c = 0; c < 4; c++) {
      const raw = inputs[r * 4 + c].value.trim();
      const val = raw === "" ? NaN : Number(raw);
      if (!Number.isFinite(val)) {
        throw new Error(`Invalid number at entry (${r + 1}, ${c + 1}).`);
      }
      M[r][c] = val;
    }
  }
  return M;
}

function clearCalculatorOutputs() {
  for (const id of ["outS", "outR", "outLogS", "outVec12"]) {
    document.getElementById(id).textContent = "";
  }
}

function runCalculator() {
  const errEl = document.getElementById("calcError");
  errEl.textContent = "";
  try {
    const M = getCalcInputs();
    if (
      Math.abs(M[3][0]) > 1e-6 ||
      Math.abs(M[3][1]) > 1e-6 ||
      Math.abs(M[3][2]) > 1e-6 ||
      Math.abs(M[3][3] - 1.0) > 1e-6
    ) {
      throw new Error("Bottom row of an affine matrix must be [0, 0, 0, 1].");
    }
    const A = al.linearPart(M);
    const { S, R } = al.polar(A, "param", "col");
    const { logS } = al.parametriseGL(A, "col");
    const v12 = al.parametriseAff(M, "sse", "col");
    document.getElementById("outS").textContent = fmtMat(S);
    document.getElementById("outR").textContent = fmtMat(R);
    document.getElementById("outLogS").textContent = fmtMat(logS);
    document.getElementById("outVec12").textContent =
      "logS6 : [" + v12.slice(0, 6).map((x) => x.toFixed(5)).join(", ") + "]\n" +
      "omega : [" + v12.slice(6, 9).map((x) => x.toFixed(5)).join(", ") + "]\n" +
      "v_se  : [" + v12.slice(9, 12).map((x) => x.toFixed(5)).join(", ") + "]";
  } catch (e) {
    clearCalculatorOutputs();
    errEl.textContent = String(e.message || e);
  }
}

// ---------------------------------------------------------------------------
// Main loop & UI wiring
// ---------------------------------------------------------------------------
let playing = true;
let tCur = 0.5;
let activeTab = "compare";
let lastTime = performance.now();

function renderCompare() {
  const key = document.getElementById("presetSelect").value;
  const ghosts = getPresetEndpoints(key);
  const M_sse = evalPreset(key, tCur, "sse");
  const M_srl = evalPreset(key, tCur, "srl");
  const M_sql = evalPreset(key, tCur, "quat_linear");
  const M_lin = evalPreset(key, tCur, "linear");

  drawScene(document.getElementById("canvasSSE"), M_sse, "#1d4ed8", ghosts);
  drawScene(document.getElementById("canvasSRL"), M_srl, "#0f766e", ghosts);
  drawScene(document.getElementById("canvasSQL"), M_sql, "#b45309", ghosts);
  drawScene(document.getElementById("canvasLIN"), M_lin, "#be123c", ghosts);

  document.getElementById("detSSE").textContent = `det = ${al.det3(al.linearPart(M_sse)).toFixed(3)}`;
  document.getElementById("detSRL").textContent = `det = ${al.det3(al.linearPart(M_srl)).toFixed(3)}`;
  document.getElementById("detSQL").textContent = `det = ${al.det3(al.linearPart(M_sql)).toFixed(3)}`;
  document.getElementById("detLIN").textContent = `det = ${al.det3(al.linearPart(M_lin)).toFixed(3)}`;

  drawDetChart(key, tCur);
}

function renderActive() {
  if (activeTab === "compare") renderCompare();
  else if (activeTab === "simplex") renderSimplex();
}

function tick(now) {
  const dt = Math.min(0.05, (now - lastTime) / 1000);
  lastTime = now;
  if (playing && activeTab === "compare") {
    tCur = (tCur + dt * 0.25) % 1.0;
    document.getElementById("tSlider").value = String(tCur);
    document.getElementById("tValue").textContent = tCur.toFixed(3);
    renderCompare();
  }
  requestAnimationFrame(tick);
}

function init() {
  // Tabs
  for (const btn of document.querySelectorAll(".tabs button")) {
    btn.addEventListener("click", () => {
      activeTab = btn.getAttribute("data-tab");
      for (const b of document.querySelectorAll(".tabs button")) b.classList.remove("active-tab");
      btn.classList.add("active-tab");
      for (const p of document.querySelectorAll(".panel")) p.classList.remove("active");
      document.getElementById(`tab-${activeTab}`).classList.add("active");
      renderActive();
    });
  }

  // Language toggle
  document.getElementById("langToggle").addEventListener("click", () => {
    lang = lang === "en" ? "ja" : "en";
    applyLanguage();
  });

  // Controls
  document.getElementById("presetSelect").addEventListener("change", () => renderCompare());
  document.getElementById("playBtn").addEventListener("click", () => {
    playing = !playing;
    applyLanguage();
  });
  document.getElementById("tSlider").addEventListener("input", (e) => {
    playing = false;
    tCur = parseFloat(e.target.value);
    document.getElementById("tValue").textContent = tCur.toFixed(3);
    applyLanguage();
    renderCompare();
  });
  document.getElementById("resetCamBtn").addEventListener("click", () => {
    camYaw = 0.55; camPitch = 0.35; camDist = 6.2;
    renderActive();
  });

  // Orbit on all 3D canvases
  for (const id of ["canvasSSE", "canvasSRL", "canvasSQL", "canvasLIN", "simplexCanvasSSE", "simplexCanvasLIN"]) {
    bindOrbit(document.getElementById(id));
  }

  // Chart scrubbing
  const detChart = document.getElementById("detChart");
  let scrub = false;
  const setFromChart = (e) => {
    const rect = detChart.getBoundingClientRect();
    const frac = (e.clientX - rect.left - 54) / (rect.width - 54 - 18);
    playing = false;
    tCur = Math.max(0, Math.min(1, frac));
    document.getElementById("tSlider").value = String(tCur);
    document.getElementById("tValue").textContent = tCur.toFixed(3);
    applyLanguage();
    renderCompare();
  };
  detChart.addEventListener("pointerdown", (e) => { scrub = true; setFromChart(e); });
  window.addEventListener("pointermove", (e) => { if (scrub) setFromChart(e); });
  window.addEventListener("pointerup", () => { scrub = false; });

  // Simplex pad interaction
  const sCanvas = document.getElementById("simplexCanvas");
  let sDrag = false;
  const setSimplex = (e) => {
    const rect = sCanvas.getBoundingClientRect();
    const x = e.clientX - rect.left;
    const y = e.clientY - rect.top;
    const [a, b, c] = simplexVerts(rect.width, rect.height);
    const den = (b.y - c.y) * (a.x - c.x) + (c.x - b.x) * (a.y - c.y);
    let w0 = ((b.y - c.y) * (x - c.x) + (c.x - b.x) * (y - c.y)) / den;
    let w1 = ((c.y - a.y) * (x - c.x) + (a.x - c.x) * (y - c.y)) / den;
    let w2 = 1 - w0 - w1;
    w0 = Math.max(0, w0); w1 = Math.max(0, w1); w2 = Math.max(0, w2);
    const sum = w0 + w1 + w2 || 1;
    simplexW = [w0 / sum, w1 / sum, w2 / sum];
    renderSimplex();
  };
  sCanvas.addEventListener("pointerdown", (e) => { sDrag = true; setSimplex(e); });
  window.addEventListener("pointermove", (e) => { if (sDrag) setSimplex(e); });
  window.addEventListener("pointerup", () => { sDrag = false; });

  // Matrix calculator inputs
  const grid = document.getElementById("matrixInputs");
  for (let i = 0; i < 16; i++) {
    const inp = document.createElement("input");
    inp.type = "number";
    inp.step = "any";
    grid.appendChild(inp);
  }
  const sampleM = makePose([0.4, -0.7, 0.5], 68, [1.5, 0.7, 1.2], [1.2, -0.8, 0.4]);
  setCalcInputs(sampleM);
  runCalculator();
  document.getElementById("calcSampleBtn").addEventListener("click", () => { setCalcInputs(sampleM); runCalculator(); });
  document.getElementById("calcIdBtn").addEventListener("click", () => { setCalcInputs(al.eye(4)); runCalculator(); });
  document.getElementById("calcComputeBtn").addEventListener("click", runCalculator);

  // Drag-and-drop JSON matrix loader
  const dz = document.getElementById("calcDropZone");
  dz.addEventListener("dragover", (e) => { e.preventDefault(); dz.classList.add("dragover"); });
  dz.addEventListener("dragleave", () => dz.classList.remove("dragover"));
  dz.addEventListener("drop", async (e) => {
    e.preventDefault();
    dz.classList.remove("dragover");
    const file = e.dataTransfer?.files?.[0];
    if (!file) return;
    try {
      const data = JSON.parse(await file.text());
      const M = Array.isArray(data) ? data : data.M;
      if (!Array.isArray(M) || M.length !== 4) throw new Error("Expected a 4x4 matrix JSON.");
      setCalcInputs(M);
      runCalculator();
    } catch (err) {
      document.getElementById("calcError").textContent = String(err.message || err);
    }
  });

  // Render KaTeX equations once loaded
  if (window.renderMathInElement) {
    window.renderMathInElement(document.body, {
      delimiters: [
        { left: "$$", right: "$$", display: true },
        { left: "$", right: "$", display: false },
      ],
    });
  } else {
    window.addEventListener("load", () => {
      if (window.renderMathInElement) {
        window.renderMathInElement(document.body, {
          delimiters: [
            { left: "$$", right: "$$", display: true },
            { left: "$", right: "$", display: false },
          ],
        });
      }
    });
  }

  window.addEventListener("resize", renderActive);
  applyLanguage();
  renderCompare();
  requestAnimationFrame(tick);
}

init();
