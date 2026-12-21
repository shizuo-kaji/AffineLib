/**
 * AffineLib v0.4.0 — Zero-dependency ES2022 library for 3D affine transformations.
 *
 * Implements Kaji & Ochiai, "A Concise Parametrization of Affine Transformation",
 * SIAM J. Imaging Sciences 9(3):1355-1373, 2016 (doi:10.1137/16M1056936).
 *
 * Column-vector left multiplication ('col') is the canonical path; 'row' delegates
 * by exact transpose so duality holds identically even at exact half-turns (theta = pi).
 *
 * Matrix representation: 2D row-major arrays (3x3 or 4x4).
 * Use `fromFlatColumnMajor` / `toFlatColumnMajor` for direct WebGL / Three.js interop.
 */

const SQRT2 = Math.SQRT2;
const INV_SQRT2 = Math.SQRT1_2;
const TWO_PI = 2 * Math.PI;
const SMALL_TH = 1e-3;

function checkConv(convention) {
  if (convention !== "col" && convention !== "row") {
    throw new Error(`convention must be 'col' or 'row', got '${convention}'`);
  }
  return convention;
}

/** Deterministic cross-language tie-break: round half-integers toward zero. */
function roundTiesZero(x) {
  const ax = Math.abs(x);
  const tieTol = 1e-12;
  if (ax <= 0.5 + tieTol) return 0;
  const k = Math.ceil(ax - 0.5 - tieTol);
  if (k <= 0) return 0;
  return x < 0 ? -k : k;
}

export function eye(n) {
  const M = Array.from({ length: n }, () => new Array(n).fill(0));
  for (let i = 0; i < n; i++) M[i][i] = 1;
  return M;
}

export function zeros(r, c) {
  return Array.from({ length: r }, () => new Array(c).fill(0));
}

export function cloneMat(M) {
  return M.map((row) => row.slice());
}

export function transpose(M) {
  const r = M.length;
  const c = M[0].length;
  const out = zeros(c, r);
  for (let i = 0; i < r; i++) {
    for (let j = 0; j < c; j++) out[j][i] = M[i][j];
  }
  return out;
}

export function matAdd(A, B) {
  return A.map((row, i) => row.map((v, j) => v + B[i][j]));
}

export function matSub(A, B) {
  return A.map((row, i) => row.map((v, j) => v - B[i][j]));
}

export function matScale(A, s) {
  return A.map((row) => row.map((v) => v * s));
}

export function matMul(A, B) {
  const r = A.length;
  const k = A[0].length;
  const c = B[0].length;
  const out = zeros(r, c);
  for (let i = 0; i < r; i++) {
    for (let p = 0; p < k; p++) {
      const aip = A[i][p];
      if (aip === 0) continue;
      for (let j = 0; j < c; j++) out[i][j] += aip * B[p][j];
    }
  }
  return out;
}

export function matVec(A, v) {
  return A.map((row) => {
    let s = 0;
    for (let j = 0; j < v.length; j++) s += row[j] * v[j];
    return s;
  });
}

export function matTVec(A, v) {
  const c = A[0].length;
  const out = new Array(c).fill(0);
  for (let i = 0; i < A.length; i++) {
    for (let j = 0; j < c; j++) out[j] += A[i][j] * v[i];
  }
  return out;
}

export function frobNorm(A) {
  let s = 0;
  for (let i = 0; i < A.length; i++) {
    for (let j = 0; j < A[0].length; j++) s += A[i][j] * A[i][j];
  }
  return Math.sqrt(s);
}

export function vecDot(a, b) {
  let s = 0;
  for (let i = 0; i < a.length; i++) s += a[i] * b[i];
  return s;
}

export function vecNorm(a) {
  return Math.sqrt(vecDot(a, a));
}

export function det3(A) {
  return (
    A[0][0] * (A[1][1] * A[2][2] - A[1][2] * A[2][1]) -
    A[0][1] * (A[1][0] * A[2][2] - A[1][2] * A[2][0]) +
    A[0][2] * (A[1][0] * A[2][1] - A[1][1] * A[2][0])
  );
}

/** Scale-safe 3x3 matrix inverse. */
export function inv3(A) {
  let maxAbs = 0;
  for (let i = 0; i < 3; i++) {
    for (let j = 0; j < 3; j++) {
      const av = Math.abs(A[i][j]);
      if (av > maxAbs) maxAbs = av;
    }
  }
  if (!(maxAbs > 0) || !Number.isFinite(maxAbs)) {
    throw new Error("Singular 3x3 matrix");
  }
  const As = matScale(A, 1 / maxAbs);
  const d = det3(As);
  if (Math.abs(d) < 1e-15) throw new Error("Singular 3x3 matrix");
  const invD = 1 / (d * maxAbs);
  return [
    [
      (As[1][1] * As[2][2] - As[1][2] * As[2][1]) * invD,
      (As[0][2] * As[2][1] - As[0][1] * As[2][2]) * invD,
      (As[0][1] * As[1][2] - As[0][2] * As[1][1]) * invD,
    ],
    [
      (As[1][2] * As[2][0] - As[1][0] * As[2][2]) * invD,
      (As[0][0] * As[2][2] - As[0][2] * As[2][0]) * invD,
      (As[0][2] * As[1][0] - As[0][0] * As[1][2]) * invD,
    ],
    [
      (As[1][0] * As[2][1] - As[1][1] * As[2][0]) * invD,
      (As[0][1] * As[2][0] - As[0][0] * As[2][1]) * invD,
      (As[0][0] * As[1][1] - As[0][1] * As[1][0]) * invD,
    ],
  ];
}

function symPart(M) {
  return matScale(matAdd(M, transpose(M)), 0.5);
}

function skewPart(M) {
  return matScale(matSub(M, transpose(M)), 0.5);
}

function scaleCheck3(A) {
  const rms = frobNorm(A) / Math.sqrt(3);
  if (!(rms > 0) || !Number.isFinite(rms)) {
    throw new Error("Matrix must be finite and nonsingular with positive determinant.");
  }
  return { As: matScale(A, 1 / rms), scale: rms };
}

/** Convert 16-element flat column-major array (WebGL / Three.js Matrix4.elements) to 4x4 row-major. */
export function fromFlatColumnMajor(flat) {
  const M = zeros(4, 4);
  for (let c = 0; c < 4; c++) {
    for (let r = 0; r < 4; r++) M[r][c] = flat[c * 4 + r];
  }
  return M;
}

/** Convert 4x4 row-major matrix to 16-element Float64Array in column-major order (WebGL / Three.js). */
export function toFlatColumnMajor(M) {
  const out = new Float64Array(16);
  for (let c = 0; c < 4; c++) {
    for (let r = 0; r < 4; r++) out[c * 4 + r] = M[r][c];
  }
  return out;
}

// ---------------------------------------------------------------------------
// Basic Affine Helpers
// ---------------------------------------------------------------------------

export function pad(m, t, br = 1.0, convention = "col") {
  checkConv(convention);
  const M = zeros(4, 4);
  for (let r = 0; r < 3; r++) {
    for (let c = 0; c < 3; c++) M[r][c] = m[r][c];
  }
  if (convention === "col") {
    M[0][3] = t[0]; M[1][3] = t[1]; M[2][3] = t[2];
  } else {
    M[3][0] = t[0]; M[3][1] = t[1]; M[3][2] = t[2];
  }
  M[3][3] = br;
  return M;
}

export function linearPart(M) {
  return [
    [M[0][0], M[0][1], M[0][2]],
    [M[1][0], M[1][1], M[1][2]],
    [M[2][0], M[2][1], M[2][2]],
  ];
}

export function transPart(M, convention = "col") {
  checkConv(convention);
  return convention === "col" ? [M[0][3], M[1][3], M[2][3]] : [M[3][0], M[3][1], M[3][2]];
}

export function transformPoint(M, p, convention = "col") {
  checkConv(convention);
  const A = linearPart(M);
  const t = transPart(M, convention);
  const r = convention === "col" ? matVec(A, p) : matTVec(A, p);
  return [r[0] + t[0], r[1] + t[1], r[2] + t[2]];
}

// ---------------------------------------------------------------------------
// Lie Algebra Packing
// ---------------------------------------------------------------------------

export function hatSO(w) {
  return [
    [0, -w[2], w[1]],
    [w[2], 0, -w[0]],
    [-w[1], w[0], 0],
  ];
}

export function veeSO(X) {
  return [-X[1][2], X[0][2], -X[0][1]];
}

export function veeSym(S) {
  const Ss = symPart(S);
  return [Ss[0][0], Ss[1][1], Ss[2][2], SQRT2 * Ss[0][1], SQRT2 * Ss[0][2], SQRT2 * Ss[1][2]];
}

export function hatSym(v) {
  if (!Array.isArray(v) || v.length !== 6) {
    throw new Error(`hatSym expects length 6, got ${v?.length}`);
  }
  return [
    [v[0], INV_SQRT2 * v[3], INV_SQRT2 * v[4]],
    [INV_SQRT2 * v[3], v[1], INV_SQRT2 * v[5]],
    [INV_SQRT2 * v[4], INV_SQRT2 * v[5], v[2]],
  ];
}

// ---------------------------------------------------------------------------
// Scale-Safe Cyclic Jacobi 3x3 Symmetric Eigensolver
// ---------------------------------------------------------------------------

/** Compute sorted eigenvalues (ascending) and eigenvectors (columns of V) for symmetric 3x3 M. */
export function jacobiEigenSym3(M, maxSweeps = 18) {
  const S = symPart(M);
  let maxAbs = 0;
  for (let i = 0; i < 3; i++) {
    for (let j = 0; j < 3; j++) {
      const av = Math.abs(S[i][j]);
      if (av > maxAbs) maxAbs = av;
    }
  }
  const V = eye(3);
  if (maxAbs === 0) return { eigenvalues: [0, 0, 0], eigenvectors: V };

  const A = matScale(S, 1 / maxAbs);
  const pairs = [[0, 1], [0, 2], [1, 2]];
  for (let sweep = 0; sweep < maxSweeps; sweep++) {
    const off = Math.abs(A[0][1]) + Math.abs(A[0][2]) + Math.abs(A[1][2]);
    const scale = Math.abs(A[0][0]) + Math.abs(A[1][1]) + Math.abs(A[2][2]);
    if (off <= 1e-15 * scale) break;
    for (const [p, q] of pairs) {
      const apq = A[p][q];
      if (Math.abs(apq) <= 1e-16 * (Math.abs(A[p][p]) + Math.abs(A[q][q]))) continue;
      const tau = (A[q][q] - A[p][p]) / (2.0 * apq);
      const t = tau >= 0 ? 1.0 / (tau + Math.sqrt(1.0 + tau * tau)) : -1.0 / (-tau + Math.sqrt(1.0 + tau * tau));
      const c = 1.0 / Math.sqrt(1.0 + t * t);
      const s = t * c;
      const app = A[p][p];
      const aqq = A[q][q];
      A[p][p] = app - t * apq;
      A[q][q] = aqq + t * apq;
      A[p][q] = 0;
      A[q][p] = 0;
      const r = 3 - p - q;
      const arp = A[r][p];
      const arq = A[r][q];
      A[r][p] = A[p][r] = c * arp - s * arq;
      A[r][q] = A[q][r] = s * arp + c * arq;
      for (let i = 0; i < 3; i++) {
        const vip = V[i][p];
        const viq = V[i][q];
        V[i][p] = c * vip - s * viq;
        V[i][q] = s * vip + c * viq;
      }
    }
  }
  const idx = [0, 1, 2].sort((a, b) => A[a][a] - A[b][b]);
  const eigenvalues = idx.map((k) => A[k][k] * maxAbs);
  const eigenvectors = zeros(3, 3);
  for (let c = 0; c < 3; c++) {
    for (let r = 0; r < 3; r++) eigenvectors[r][c] = V[r][idx[c]];
  }
  return { eigenvalues, eigenvectors };
}

function expm1OverX(z) {
  if (Math.abs(z) >= 1e-3) return Math.expm1(z) / z;
  return 1.0 + z * (0.5 + z * (1.0 / 6.0 + z * (1.0 / 24.0 + z / 120.0)));
}

function spectralDiagRecon(V, diagVals) {
  const scaled = zeros(3, 3);
  for (let r = 0; r < 3; r++) {
    for (let c = 0; c < 3; c++) scaled[r][c] = V[r][c] * diagVals[c];
  }
  return symPart(matMul(scaled, transpose(V)));
}

// ---------------------------------------------------------------------------
// SO(3)
// ---------------------------------------------------------------------------

export function expSO(X) {
  const th2 = X[0][1] * X[0][1] + X[0][2] * X[0][2] + X[1][2] * X[1][2];
  const th = Math.sqrt(th2);
  let c1, c2;
  if (th < SMALL_TH) {
    const th4 = th2 * th2;
    c1 = 1.0 - th2 / 6.0 + th4 / 120.0;
    c2 = 0.5 - th2 / 24.0 + th4 / 720.0;
  } else {
    c1 = Math.sin(th) / th;
    const r = Math.sin(0.5 * th) / th;
    c2 = 2.0 * r * r;
  }
  return matAdd(eye(3), matAdd(matScale(X, c1), matScale(matMul(X, X), c2)));
}

export function logSO(R) {
  const s = [
    0.5 * (R[2][1] - R[1][2]),
    0.5 * (R[0][2] - R[2][0]),
    0.5 * (R[1][0] - R[0][1]),
  ];
  const sinTh = vecNorm(s);
  const cosTh = 0.5 * (R[0][0] + R[1][1] + R[2][2] - 1.0);
  const theta = Math.atan2(sinTh, cosTh);
  if (theta < SMALL_TH) {
    const th2 = theta * theta;
    const scale = 0.5 * (1.0 + th2 / 6.0 + (7.0 * th2 * th2) / 360.0);
    return matScale(matSub(R, transpose(R)), scale);
  }
  if (Math.PI - theta < 1e-2) {
    const M = matSub(symPart(R), matScale(eye(3), cosTh));
    let best = 0;
    let bestNorm = -1;
    for (let j = 0; j < 3; j++) {
      const cn = Math.hypot(M[0][j], M[1][j], M[2][j]);
      if (cn > bestNorm) {
        bestNorm = cn;
        best = j;
      }
    }
    let n = bestNorm > 0 ? [M[0][best] / bestNorm, M[1][best] / bestNorm, M[2][best] / bestNorm] : [1, 0, 0];
    if (sinTh > 1e-12) {
      if (vecDot(n, s) < 0) n = [-n[0], -n[1], -n[2]];
    } else {
      for (let i = 0; i < 3; i++) {
        if (Math.abs(n[i]) > 1e-6) {
          if (n[i] < 0) n = [-n[0], -n[1], -n[2]];
          break;
        }
      }
    }
    return hatSO([theta * n[0], theta * n[1], theta * n[2]]);
  }
  return matScale(skewPart(R), theta / sinTh);
}

export function logSOc(R, P = null) {
  const X0 = logSO(R);
  if (P === null) return X0;
  const wP = veeSO(P);
  const rP = vecNorm(wP);
  if (rP === 0) return X0;
  const w0 = veeSO(X0);
  const th0 = vecNorm(w0);
  if (th0 < 1e-11) {
    const k = roundTiesZero(rP / TWO_PI);
    if (k === 0) return X0;
    const sc = (TWO_PI * k) / rP;
    return hatSO([sc * wP[0], sc * wP[1], sc * wP[2]]);
  }
  const n0 = [w0[0] / th0, w0[1] / th0, w0[2] / th0];
  const k = roundTiesZero((vecDot(n0, wP) - th0) / TWO_PI);
  const th = th0 + TWO_PI * k;
  return hatSO([th * n0[0], th * n0[1], th * n0[2]]);
}

// ---------------------------------------------------------------------------
// SE(3) (canonical 'col'; 'row' delegates via transpose)
// ---------------------------------------------------------------------------

function leftJacobian(X) {
  const th2 = X[0][1] * X[0][1] + X[0][2] * X[0][2] + X[1][2] * X[1][2];
  const th = Math.sqrt(th2);
  let c2, c3;
  if (th < SMALL_TH) {
    const th4 = th2 * th2;
    c2 = 0.5 - th2 / 24.0 + th4 / 720.0;
    c3 = 1.0 / 6.0 - th2 / 120.0 + th4 / 5040.0;
  } else {
    const r = Math.sin(0.5 * th) / th;
    c2 = 2.0 * r * r;
    c3 = (th - Math.sin(th)) / (th * th2);
  }
  return matAdd(eye(3), matAdd(matScale(X, c2), matScale(matMul(X, X), c3)));
}

function solveVinvCol(X, t) {
  const w = veeSO(X);
  const th = vecNorm(w);
  let eta;
  if (th < SMALL_TH) {
    const th2 = th * th;
    eta = 1.0 / 12.0 + th2 / 720.0 + (th2 * th2) / 30240.0;
  } else {
    const half = 0.5 * th;
    eta = (1.0 - half * (Math.cos(half) / Math.sin(half))) / (th * th);
  }
  const Vinv = matAdd(matSub(eye(3), matScale(X, 0.5)), matScale(matMul(X, X), eta));
  return matVec(Vinv, t);
}

function expSECol(xi) {
  const X = linearPart(xi);
  const v = [xi[0][3], xi[1][3], xi[2][3]];
  return pad(expSO(X), matVec(leftJacobian(X), v), 1.0, "col");
}

function logSEcCol(SE, P) {
  const tol = 1e-7;
  const R = linearPart(SE);
  const t = [SE[0][3], SE[1][3], SE[2][3]];
  const vp = [P[0][3], P[1][3], P[2][3]];
  const Xc = logSOc(R, linearPart(P));
  const wc = veeSO(Xc);
  const th = vecNorm(wc);
  const scaleT = 1.0 + vecNorm(t);

  if (th < SMALL_TH) {
    return pad(Xc, solveVinvCol(Xc, t), 0.0, "col");
  }
  const sHalf = Math.sin(0.5 * th);
  if (Math.abs(sHalf) < 1e-6) {
    const u = [wc[0] / th, wc[1] / th, wc[2] / th];
    const ut = vecDot(u, t);
    const tPerp = [t[0] - ut * u[0], t[1] - ut * u[1], t[2] - ut * u[2]];
    if (vecNorm(tPerp) <= tol * scaleT) {
      const uvp = vecDot(u, vp);
      const vc = [
        ut * u[0] + (vp[0] - uvp * u[0]),
        ut * u[1] + (vp[1] - uvp * u[1]),
        ut * u[2] + (vp[2] - uvp * u[2]),
      ];
      return pad(Xc, vc, 0.0, "col");
    }
    const X0 = logSO(R);
    return pad(X0, solveVinvCol(X0, t), 0.0, "col");
  }
  const xiC = pad(Xc, solveVinvCol(Xc, t), 0.0, "col");
  if (Math.abs(sHalf) < 1e-2 && frobNorm(matSub(expSECol(xiC), SE)) > tol * scaleT) {
    const X0 = logSO(R);
    return pad(X0, solveVinvCol(X0, t), 0.0, "col");
  }
  return xiC;
}

export function expSE(xi, convention = "col") {
  checkConv(convention);
  return convention === "col" ? expSECol(xi) : transpose(expSECol(transpose(xi)));
}

export function logSEc(SE, P = null, convention = "col") {
  checkConv(convention);
  const Pmat = P === null ? zeros(4, 4) : P;
  if (convention === "col") return logSEcCol(SE, Pmat);
  return transpose(logSEcCol(transpose(SE), transpose(Pmat)));
}

export function logSE(SE, convention = "col") {
  return logSEc(SE, null, convention);
}

// ---------------------------------------------------------------------------
// Sym(3) / Sym+(3)
// ---------------------------------------------------------------------------

export function expSym(M, eOpt = null) {
  const Ms = symPart(M);
  const eig = eOpt === null ? jacobiEigenSym3(Ms) : { eigenvalues: eOpt.slice().sort((a, b) => a - b), eigenvectors: null };
  const [e0, e1, e2] = eig.eigenvalues;
  if (e2 - e0 > 2.0) {
    const full = jacobiEigenSym3(Ms);
    return spectralDiagRecon(full.eigenvectors, full.eigenvalues.map(Math.exp));
  }
  const A = matSub(Ms, matScale(eye(3), e1));
  const x = e0 - e1;
  const y = e2 - e1;
  const hx = expm1OverX(x);
  const hy = expm1OverX(y);
  let b, c;
  if (y - x >= 1e-3) {
    c = (hx - hy) / (x - y);
    b = (y * hx - x * hy) / (y - x);
  } else {
    const xy = x * y;
    const xpy = x + y;
    const x2 = x * x;
    const y2 = y * y;
    c = 0.5 + xpy / 6.0 + (x2 + xy + y2) / 24.0 + (xpy * (x2 + y2)) / 120.0;
    b = 1.0 - xy / 6.0 - (xy * xpy) / 24.0 - (xy * (x2 + xy + y2)) / 120.0;
  }
  const poly = matAdd(eye(3), matAdd(matScale(A, b), matScale(matMul(A, A), c)));
  return symPart(matScale(poly, Math.exp(e1)));
}

export function logSym(M) {
  const Ms = symPart(M);
  const { eigenvalues: e, eigenvectors: V } = jacobiEigenSym3(Ms);
  if (!(e[0] > 0 && e[1] > 0 && e[2] > 0) || !Number.isFinite(e[0]) || !Number.isFinite(e[2])) {
    throw new Error("logSym requires a symmetric positive definite 3x3 matrix.");
  }
  const logE = e.map(Math.log);
  if (e[2] > 2.0 * e[0]) {
    return spectralDiagRecon(V, logE);
  }
  const [e0, e1, e2] = e;
  const B = matSub(matScale(Ms, 1.0 / e1), eye(3));
  const u = (e0 - e1) / e1;
  const v = (e2 - e1) / e1;
  const gFn = (z, dlog) =>
    Math.abs(z) >= 1e-3
      ? dlog / z
      : 1.0 + z * (-0.5 + z * (1.0 / 3.0 + z * (-0.25 + z * 0.2)));
  const gu = gFn(u, logE[0] - logE[1]);
  const gv = gFn(v, logE[2] - logE[1]);
  let beta, gamma;
  if (v - u >= 1e-3) {
    gamma = (gu - gv) / (u - v);
    beta = (v * gu - u * gv) / (v - u);
  } else {
    const uv = u * v;
    const upv = u + v;
    const u2 = u * u;
    const v2 = v * v;
    gamma = -0.5 + upv / 3.0 - (u2 + uv + v2) * 0.25 + upv * (u2 + v2) * 0.2;
    // Correct alternating signs: beta = 1 - uv/3 + uv*(u+v)/4 - uv*(u^2+uv+v^2)/5
    beta = 1.0 - uv / 3.0 + uv * upv * 0.25 - uv * (u2 + uv + v2) * 0.2;
  }
  const ans = matAdd(
    matScale(eye(3), logE[1]),
    matAdd(matScale(B, beta), matScale(matMul(B, B), gamma))
  );
  return symPart(ans);
}

// ---------------------------------------------------------------------------
// Polar Decomposition & GL+(3) / Aff+(3) Parametrization
// ---------------------------------------------------------------------------

function highamPolarColScaled(As, A, maxIter = 50) {
  let Curr = cloneMat(As);
  const norm1Inf = (M) => {
    let cMax = 0, rMax = 0;
    for (let i = 0; i < 3; i++) {
      let rs = 0, cs = 0;
      for (let j = 0; j < 3; j++) {
        rs += Math.abs(M[i][j]);
        cs += Math.abs(M[j][i]);
      }
      if (rs > rMax) rMax = rs;
      if (cs > cMax) cMax = cs;
    }
    return [cMax, rMax];
  };
  for (let iter = 0; iter < maxIter; iter++) {
    const Ad = transpose(inv3(Curr));
    const [nad1, nadi] = norm1Inf(Ad);
    const [na1, nai] = norm1Inf(Curr);
    const gamma = Math.sqrt(Math.sqrt((nad1 / na1) * (nadi / nai)));
    const Prev = Curr;
    Curr = matAdd(matScale(Curr, 0.5 * gamma), matScale(Ad, 0.5 / gamma));
    let diff = 0, ref = 0;
    for (let i = 0; i < 3; i++) {
      for (let j = 0; j < 3; j++) {
        diff += Math.abs(Curr[i][j] - Prev[i][j]);
        ref += Math.abs(Prev[i][j]);
      }
    }
    if (diff <= 1e-14 * ref) break;
  }
  const R = Curr;
  const S = symPart(matMul(transpose(R), A));
  return { S, R };
}

function parametriseGLCol(A) {
  const { As, scale } = scaleCheck3(A);
  if (!(det3(As) > 0)) throw new Error("parametriseGL requires positive determinant.");
  const gram = symPart(matMul(transpose(As), As));
  const { eigenvalues: ev } = jacobiEigenSym3(gram);
  if (!(ev[0] > 1e-6)) {
    const { S, R } = highamPolarColScaled(As, A);
    return { logS: logSym(S), R };
  }
  const logSs = matScale(logSym(gram), 0.5);
  const R = matMul(As, expSym(matScale(logSs, -1)));
  if (frobNorm(matSub(matMul(transpose(R), R), eye(3))) > 1e-4) {
    const { S, R: Rh } = highamPolarColScaled(As, A);
    return { logS: logSym(S), R: Rh };
  }
  const logS = matAdd(logSs, matScale(eye(3), Math.log(scale)));
  return { logS, R };
}

export function parametriseGL(A, convention = "col") {
  checkConv(convention);
  if (convention === "col") return parametriseGLCol(A);
  const { logS, R } = parametriseGLCol(transpose(A));
  return { logS, R: transpose(R) };
}

function polarCol(A, method, maxIter) {
  const { As, scale } = scaleCheck3(A);
  if (!(det3(As) > 0)) throw new Error("polar requires positive determinant.");
  if (method === "higham" || method === "svd") {
    return highamPolarColScaled(As, A, maxIter);
  }
  if (method === "param") {
    const gram = symPart(matMul(transpose(As), As));
    const { eigenvalues: ev } = jacobiEigenSym3(gram);
    if (!(ev[0] > 1e-6)) {
      return highamPolarColScaled(As, A, maxIter);
    }
    const logSs = matScale(logSym(gram), 0.5);
    const S = symPart(matScale(expSym(logSs), scale));
    const R = matMul(As, expSym(matScale(logSs, -1)));
    if (frobNorm(matSub(matMul(transpose(R), R), eye(3))) > 1e-4) {
      return highamPolarColScaled(As, A, maxIter);
    }
    return { S, R };
  }
  throw new Error(`Unknown polar method: '${method}'`);
}

export function polar(A, method = "param", convention = "col", maxIter = 50) {
  checkConv(convention);
  if (convention === "col") return polarCol(A, method, maxIter);
  const { S, R } = polarCol(transpose(A), method, maxIter);
  return { S, R: transpose(R) };
}

export function parametriseAff(M, mode = "sse", convention = "col", prevLogSE = null, prevLogR = null) {
  checkConv(convention);
  if (mode !== "sse" && mode !== "srl") {
    throw new Error(`parametriseAff supports 'sse' and 'srl', got '${mode}'`);
  }
  if (convention === "row") {
    const pse = prevLogSE === null ? null : transpose(prevLogSE);
    const pr = prevLogR === null ? null : transpose(prevLogR);
    const v = parametriseAff(transpose(M), mode, "col", pse, pr);
    v[6] = -v[6]; v[7] = -v[7]; v[8] = -v[8];
    return v;
  }
  const { logS, R } = parametriseGLCol(linearPart(M));
  const t = [M[0][3], M[1][3], M[2][3]];
  const vs = veeSym(logS);
  if (mode === "sse") {
    const SE = pad(R, t, 1.0, "col");
    const lSE = logSEcCol(SE, prevLogSE === null ? zeros(4, 4) : prevLogSE);
    return [...vs, ...veeSO(linearPart(lSE)), lSE[0][3], lSE[1][3], lSE[2][3]];
  }
  const lR = logSOc(R, prevLogR);
  return [...vs, ...veeSO(lR), ...t];
}

export function unparametriseAff(vec12, mode = "sse", convention = "col") {
  checkConv(convention);
  if (mode !== "sse" && mode !== "srl") {
    throw new Error(`unparametriseAff supports 'sse' and 'srl', got '${mode}'`);
  }
  if (!Array.isArray(vec12) || vec12.length !== 12) {
    throw new Error(`unparametriseAff expects a 12-element vector, got length ${vec12?.length}`);
  }
  if (convention === "row") {
    const vc = vec12.slice();
    vc[6] = -vc[6]; vc[7] = -vc[7]; vc[8] = -vc[8];
    return transpose(unparametriseAff(vc, mode, "col"));
  }
  const S = expSym(hatSym(vec12.slice(0, 6)));
  const X = hatSO(vec12.slice(6, 9));
  const vt = vec12.slice(9, 12);
  if (mode === "sse") {
    const SE = expSECol(pad(X, vt, 0.0, "col"));
    const S4 = pad(S, [0, 0, 0], 1.0, "col");
    return matMul(SE, S4);
  }
  return pad(matMul(expSO(X), S), vt, 1.0, "col");
}

// ---------------------------------------------------------------------------
// Riemannian Frechet Means & Blending
// ---------------------------------------------------------------------------

export function frechetSO(Rs, weights, maxStep = 30, complementIdentity = true) {
  if (Rs.length !== weights.length) throw new Error("Rs and weights length mismatch");
  if (Rs.length === 0) return eye(3);
  const wSum = weights.reduce((a, b) => a + b, 0);
  let wEff, w0;
  if (complementIdentity) {
    wEff = weights.slice();
    w0 = 1.0 - wSum;
  } else {
    if (Math.abs(wSum) < 1e-12) throw new Error("sum(weights) must be nonzero when complementIdentity is false.");
    wEff = weights.map((x) => x / wSum);
    w0 = 0.0;
  }
  let maxAbs = Math.abs(w0);
  let Z = eye(3);
  let picked = maxAbs > 0;
  for (let j = 0; j < Rs.length; j++) {
    const aw = Math.abs(wEff[j]);
    if (aw > 0 && (aw > maxAbs || !picked)) {
      maxAbs = aw;
      Z = cloneMat(Rs[j]);
      picked = true;
    }
  }
  for (let step = 0; step < maxStep; step++) {
    const ZT = transpose(Z);
    let W = zeros(3, 3);
    for (let j = 0; j < Rs.length; j++) {
      if (wEff[j] !== 0) W = matAdd(W, matScale(logSO(matMul(ZT, Rs[j])), wEff[j]));
    }
    if (w0 !== 0) W = matAdd(W, matScale(logSO(ZT), w0));
    W = skewPart(W);
    const n = frobNorm(W);
    if (n * n < 1e-28) break;
    Z = matMul(Z, expSO(W));
  }
  return Z;
}

export function frechetSym(Ss, weights, maxStep = 30, complementIdentity = true) {
  if (Ss.length !== weights.length) throw new Error("Ss and weights length mismatch");
  if (Ss.length === 0) return eye(3);
  const wSum = weights.reduce((a, b) => a + b, 0);
  let wEff, w0;
  if (complementIdentity) {
    wEff = weights.slice();
    w0 = 1.0 - wSum;
  } else {
    if (Math.abs(wSum) < 1e-12) throw new Error("sum(weights) must be nonzero when complementIdentity is false.");
    wEff = weights.map((x) => x / wSum);
    w0 = 0.0;
  }
  const allNonNeg = w0 >= 0 && wEff.every((x) => x >= 0);
  const symS = Ss.map(symPart);
  let logInit = zeros(3, 3);
  for (let j = 0; j < symS.length; j++) {
    if (wEff[j] !== 0) logInit = matAdd(logInit, matScale(logSym(symS[j]), wEff[j]));
  }
  let Z = expSym(symPart(logInit));

  const evalObj = (cur) => {
    const logZ = logSym(cur);
    const Zh = expSym(matScale(logZ, 0.5));
    const Zih = expSym(matScale(logZ, -0.5));
    let W = zeros(3, 3);
    let obj = 0;
    for (let j = 0; j < symS.length; j++) {
      if (wEff[j] !== 0) {
        const L = logSym(symPart(matMul(matMul(Zih, symS[j]), Zih)));
        W = matAdd(W, matScale(L, wEff[j]));
        const n = frobNorm(L);
        obj += wEff[j] * n * n;
      }
    }
    if (w0 !== 0) {
      W = matSub(W, matScale(logZ, w0));
      const nz = frobNorm(logZ);
      obj += w0 * nz * nz;
    }
    return { W: symPart(W), Zh, obj };
  };

  for (let step = 0; step < maxStep; step++) {
    const { W, Zh, obj } = evalObj(Z);
    const nW = frobNorm(W);
    const g2 = nW * nW;
    if (g2 < 1e-28) break;
    if (allNonNeg) {
      let alpha = 1.0;
      let bestZ = Z;
      let bestObj = obj;
      let accepted = false;
      for (let ls = 0; ls < 12; ls++) {
        const cand = symPart(matMul(matMul(Zh, expSym(matScale(W, alpha))), Zh));
        const { W: Wc, obj: objc } = evalObj(cand);
        const gc = frobNorm(Wc);
        if (objc < bestObj) { bestObj = objc; bestZ = cand; }
        if (objc <= obj - 1e-4 * alpha * g2 || (g2 < 1e-10 && gc * gc < g2)) {
          Z = cand;
          accepted = true;
          break;
        }
        alpha *= 0.5;
      }
      if (!accepted) {
        if (bestObj < obj) Z = bestZ;
        else break;
      }
    } else {
      const cand = symPart(matMul(matMul(Zh, expSym(W)), Zh));
      const { W: Wc } = evalObj(cand);
      const nc = frobNorm(Wc);
      Z = nc * nc <= g2 ? cand : symPart(matMul(matMul(Zh, expSym(matScale(W, 0.5))), Zh));
    }
  }
  return Z;
}

function canonicalQuatXYZW(q) {
  for (let k = 3; k >= 0; k--) {
    if (Math.abs(q[k]) > 1e-15) {
      return q[k] < 0 ? [-q[0], -q[1], -q[2], -q[3]] : q.slice();
    }
  }
  return q.slice();
}

function rotToQuatXYZW(R) {
  const tr = R[0][0] + R[1][1] + R[2][2];
  let q;
  if (tr > 0) {
    const s = Math.sqrt(tr + 1.0) * 2.0;
    q = [(R[2][1] - R[1][2]) / s, (R[0][2] - R[2][0]) / s, (R[1][0] - R[0][1]) / s, 0.25 * s];
  } else if (R[0][0] > R[1][1] && R[0][0] > R[2][2]) {
    const s = Math.sqrt(1.0 + R[0][0] - R[1][1] - R[2][2]) * 2.0;
    q = [0.25 * s, (R[0][1] + R[1][0]) / s, (R[0][2] + R[2][0]) / s, (R[2][1] - R[1][2]) / s];
  } else if (R[1][1] > R[2][2]) {
    const s = Math.sqrt(1.0 + R[1][1] - R[0][0] - R[2][2]) * 2.0;
    q = [(R[0][1] + R[1][0]) / s, 0.25 * s, (R[1][2] + R[2][1]) / s, (R[0][2] - R[2][0]) / s];
  } else {
    const s = Math.sqrt(1.0 + R[2][2] - R[0][0] - R[1][1]) * 2.0;
    q = [(R[0][2] + R[2][0]) / s, (R[1][2] + R[2][1]) / s, 0.25 * s, (R[1][0] - R[0][1]) / s];
  }
  const n = vecNorm(q);
  return q.map((x) => x / n);
}

function quatXYZWToRot(q) {
  const n = vecNorm(q);
  const [x, y, z, w] = q.map((v) => v / n);
  return [
    [1 - 2 * (y * y + z * z), 2 * (x * y - w * z), 2 * (x * z + w * y)],
    [2 * (x * y + w * z), 1 - 2 * (x * x + z * z), 2 * (y * z - w * x)],
    [2 * (x * z - w * y), 2 * (y * z + w * x), 1 - 2 * (x * x + y * y)],
  ];
}

export function blendQuat(quatsXYZW, weights) {
  if (quatsXYZW.length !== weights.length) throw new Error("quats and weights length mismatch");
  const idQ = [0, 0, 0, 1];
  if (quatsXYZW.length === 0) return idQ;
  const qc = quatsXYZW.map(canonicalQuatXYZW);
  const wSum = weights.reduce((a, b) => a + b, 0);
  const w0 = 1.0 - wSum;
  let refIdx = 0;
  let maxAbs = -1;
  for (let i = 0; i < weights.length; i++) {
    if (Math.abs(weights[i]) > maxAbs) {
      maxAbs = Math.abs(weights[i]);
      refIdx = i;
    }
  }
  const qRef = Math.abs(w0) >= maxAbs ? idQ : qc[refIdx];
  const acc = [0, 0, 0, 0];
  for (let i = 0; i < qc.length; i++) {
    const dp = vecDot(qc[i], qRef);
    const sign = dp < -1e-15 ? -1 : 1;
    for (let k = 0; k < 4; k++) acc[k] += weights[i] * sign * qc[i][k];
  }
  const idDp = vecDot(idQ, qRef);
  const idSign = idDp < -1e-15 ? -1 : 1;
  for (let k = 0; k < 4; k++) acc[k] += w0 * idSign * idQ[k];
  const n = vecNorm(acc);
  return n < 1e-12 ? idQ : canonicalQuatXYZW(acc.map((v) => v / n));
}

function blendAffCol(affs, weights, mode, consistentRotation) {
  if (affs.length === 0) return eye(4);
  const wSum = weights.reduce((a, b) => a + b, 0);
  if (mode === "linear") {
    let acc = matScale(eye(4), 1.0 - wSum);
    for (let i = 0; i < affs.length; i++) acc = matAdd(acc, matScale(affs[i], weights[i]));
    return acc;
  }

  const logSs = [];
  const Rs = [];
  const ts = [];
  for (let i = 0; i < affs.length; i++) {
    const { logS, R } = parametriseGLCol(linearPart(affs[i]));
    logSs.push(logS);
    Rs.push(R);
    ts.push([affs[i][0][3], affs[i][1][3], affs[i][2][3]]);
  }

  if (mode === "sse") {
    let prev = zeros(4, 4);
    let logSb = zeros(3, 3);
    let logSEb = zeros(4, 4);
    for (let i = 0; i < affs.length; i++) {
      const SE = pad(Rs[i], ts[i], 1.0, "col");
      const lSE = logSEcCol(SE, consistentRotation ? prev : zeros(4, 4));
      if (consistentRotation) prev = lSE;
      logSb = matAdd(logSb, matScale(logSs[i], weights[i]));
      logSEb = matAdd(logSEb, matScale(lSE, weights[i]));
    }
    const S4 = pad(expSym(logSb), [0, 0, 0], 1.0, "col");
    return matMul(expSECol(logSEb), S4);
  }

  if (mode === "srl") {
    let prev = zeros(3, 3);
    let logSb = zeros(3, 3);
    let logRb = zeros(3, 3);
    const tb = [0, 0, 0];
    for (let i = 0; i < affs.length; i++) {
      const lR = logSOc(Rs[i], consistentRotation ? prev : null);
      if (consistentRotation) prev = lR;
      logSb = matAdd(logSb, matScale(logSs[i], weights[i]));
      logRb = matAdd(logRb, matScale(lR, weights[i]));
      tb[0] += weights[i] * ts[i][0];
      tb[1] += weights[i] * ts[i][1];
      tb[2] += weights[i] * ts[i][2];
    }
    return pad(matMul(expSO(logRb), expSym(logSb)), tb, 1.0, "col");
  }

  if (mode === "frechet_srl") {
    let logSb = zeros(3, 3);
    const tb = [0, 0, 0];
    for (let i = 0; i < affs.length; i++) {
      logSb = matAdd(logSb, matScale(logSs[i], weights[i]));
      tb[0] += weights[i] * ts[i][0];
      tb[1] += weights[i] * ts[i][1];
      tb[2] += weights[i] * ts[i][2];
    }
    const Rb = frechetSO(Rs, weights, 30, true);
    return pad(matMul(Rb, expSym(logSb)), tb, 1.0, "col");
  }

  if (mode === "quat_linear") {
    let Sb = matScale(eye(3), 1.0 - wSum);
    const qs = [];
    const tb = [0, 0, 0];
    for (let i = 0; i < affs.length; i++) {
      Sb = matAdd(Sb, matScale(expSym(logSs[i]), weights[i]));
      qs.push(rotToQuatXYZW(Rs[i]));
      tb[0] += weights[i] * ts[i][0];
      tb[1] += weights[i] * ts[i][1];
      tb[2] += weights[i] * ts[i][2];
    }
    const Rb = quatXYZWToRot(blendQuat(qs, weights));
    return pad(matMul(Rb, Sb), tb, 1.0, "col");
  }

  throw new Error(`Unknown blend mode: '${mode}'`);
}

export function blendAff(affs, weights, mode = "sse", convention = "col", consistentRotation = true) {
  checkConv(convention);
  if (affs.length !== weights.length) throw new Error("affs and weights length mismatch");
  if (convention === "col") return blendAffCol(affs, weights, mode, consistentRotation);
  return transpose(blendAffCol(affs.map(transpose), weights, mode, consistentRotation));
}

export function lerpAff(M0, M1, t, mode = "sse", convention = "col", consistentRotation = true) {
  return blendAff([M0, M1], [1.0 - t, t], mode, convention, consistentRotation);
}
