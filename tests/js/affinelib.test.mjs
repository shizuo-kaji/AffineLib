import test from "node:test";
import assert from "node:assert/strict";
import fs from "node:fs";
import path from "node:path";
import { fileURLToPath } from "node:url";

import * as al from "../../js/affinelib.js";

const __dirname = path.dirname(fileURLToPath(import.meta.url));
const repoRoot = path.resolve(__dirname, "..", "..");
const golden = JSON.parse(fs.readFileSync(path.join(repoRoot, "tests", "golden_vectors.json"), "utf8"));

function assertMatClose(A, B, tol, label) {
  const err = al.frobNorm(al.matSub(A, B));
  assert.ok(Number.isFinite(err) && err <= tol, `${label}: ||A-B||_F=${err} > ${tol}`);
}

function assertVecClose(a, b, tol, label) {
  let s = 0;
  for (let i = 0; i < a.length; i++) s += (a[i] - b[i]) ** 2;
  const err = Math.sqrt(s);
  assert.ok(Number.isFinite(err) && err <= tol, `${label}: ||a-b||=${err} > ${tol}`);
}

test("docs/js/affinelib.js is byte-identical to js/affinelib.js", () => {
  const a = fs.readFileSync(path.join(repoRoot, "js", "affinelib.js"));
  const b = fs.readFileSync(path.join(repoRoot, "docs", "js", "affinelib.js"));
  assert.ok(a.equals(b), "docs/js/affinelib.js drifted from js/affinelib.js");
});

test("golden SO(3) and logSOc cases", () => {
  for (const tc of golden.so3_cases) {
    assertMatClose(al.expSO(al.hatSO(tc.omega)), tc.R, 1e-11, `expSO ${tc.name}`);
    const est = al.logSO(tc.R);
    assertMatClose(al.expSO(est), tc.R, 1e-11, `expSO(logSO) ${tc.name}`);
    if (al.vecNorm(tc.omega) < Math.PI - 1e-3) {
      assertMatClose(est, tc.logR_principal, 1e-11, `logSO ${tc.name}`);
    }
  }
  for (const tc of golden.soc_cases) {
    assertMatClose(al.logSOc(tc.R, tc.P), tc.logR, 1e-11, `logSOc ${tc.name}`);
  }
});

test("golden SE(3) col and row cases", () => {
  for (const tc of golden.se3_cases) {
    assertMatClose(al.expSE(tc.xi_col, "col"), tc.SE_col, 1e-11, `col expSE ${tc.name}`);
    assertMatClose(al.logSEc(tc.SE_col, tc.P_col, "col"), tc.xi_col, 1e-10, `col logSEc ${tc.name}`);
    assertMatClose(al.expSE(al.transpose(tc.xi_col), "row"), al.transpose(tc.SE_col), 1e-11, `row expSE ${tc.name}`);
    const logRow = al.logSEc(al.transpose(tc.SE_col), al.transpose(tc.P_col), "row");
    assertMatClose(al.expSE(logRow, "row"), al.transpose(tc.SE_col), 1e-11, `row expSE(logSEc) ${tc.name}`);
    assertMatClose(logRow, al.transpose(tc.xi_col), 1e-10, `row logSEc ${tc.name}`);
  }
});

test("golden Sym(3) / Sym+(3) cases", () => {
  for (const tc of golden.sym_cases) {
    assertMatClose(al.expSym(tc.logS), tc.S, 1e-10, `expSym ${tc.name}`);
    assertMatClose(al.logSym(tc.S), tc.logS, 1e-10, `logSym ${tc.name}`);
  }
});

test("golden Aff+(3), Frechet means, blending, and quaternion cases", () => {
  for (const tc of golden.aff_cases) {
    for (const mode of ["sse", "srl"]) {
      const v = al.parametriseAff(tc.M_col, mode, "col");
      assertVecClose(v, tc[`vec12_${mode}_col`], 1e-10, `parametriseAff ${mode} ${tc.name}`);
      assertMatClose(al.unparametriseAff(v, mode, "col"), tc.M_col, 1e-10, `unparametriseAff ${mode} ${tc.name}`);
    }
  }
  for (const tc of golden.frechet_so_cases) {
    assertMatClose(al.frechetSO(tc.matrices, tc.weights, 30, true), tc.mean, 1e-10, `frechetSO ${tc.name}`);
  }
  for (const tc of golden.frechet_sym_cases) {
    assertMatClose(al.frechetSym(tc.matrices, tc.weights, 30, true), tc.mean, 1e-10, `frechetSym ${tc.name}`);
  }
  for (const tc of golden.blend_cases) {
    const MsRow = tc.M_col.map(al.transpose);
    assertMatClose(
      al.blendAff(tc.M_col, tc.weights, tc.mode, "col", tc.consistent_rotation),
      tc.result_col,
      1e-10,
      `col blend ${tc.name}`
    );
    assertMatClose(
      al.blendAff(MsRow, tc.weights, tc.mode, "row", tc.consistent_rotation),
      tc.result_row,
      1e-10,
      `row blend ${tc.name}`
    );
  }
  for (const tc of golden.quat_cases) {
    let got = al.blendQuat(tc.quats_xyzw, tc.weights);
    if (al.vecDot(got, tc.result_xyzw) < 0) got = got.map((x) => -x);
    assertVecClose(got, tc.result_xyzw, 1e-11, `blendQuat ${tc.name}`);
  }
});

test("Three.js flat column-major interop and polar methods", () => {
  const M = golden.aff_cases[0].M_col;
  const flat = al.toFlatColumnMajor(M);
  assert.equal(flat.length, 16);
  assertMatClose(al.fromFlatColumnMajor(flat), M, 0, "flat roundtrip");

  const A = al.linearPart(M);
  const p1 = al.polar(A, "param", "col");
  const p2 = al.polar(A, "higham", "col");
  assertMatClose(p1.S, p2.S, 1e-12, "polar S param==higham");
  assertMatClose(p1.R, p2.R, 1e-12, "polar R param==higham");
});

test("edge-case and numerical invariant regressions", () => {
  // 2*pi*k perpendicular translation preservation
  const Tx = al.pad(al.eye(3), [1, 0, 0]);
  const P2pi = al.pad(al.hatSO([0, 0, 2 * Math.PI]), [0, 0, 0], 0);
  assertMatClose(al.expSE(al.logSEc(Tx, P2pi)), Tx, 1e-12, "logSEc 2pi perp trans");
  const H = [[-1, 0, 0, 0], [0, -1, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]];
  assertMatClose(al.lerpAff(H, Tx, 1.0, "sse"), Tx, 1e-12, "lerpAff(H, Tx, 1)");

  // Half-turn duality
  for (const mode of ["sse", "srl", "frechet_srl", "quat_linear", "linear"]) {
    const bc = al.blendAff([al.eye(4), H], [0.5, 0.5], mode, "col");
    const br = al.blendAff([al.eye(4), al.transpose(H)], [0.5, 0.5], mode, "row");
    assertMatClose(bc, al.transpose(br), 1e-12, `half-turn duality ${mode}`);
  }

  // Extreme eigenvalues, wide expSym, and small-scale polar stability
  const S_ext = [[1e-18, 0, 0], [0, 1, 0], [0, 0, 1]];
  assertMatClose(al.logSym(S_ext), [[Math.log(1e-18), 0, 0], [0, 0, 0], [0, 0, 0]], 1e-12, "logSym 1e-18");
  const E_wide = al.expSym([[-400, 0, 0], [0, -400, 0], [0, 0, 400]]);
  assert.ok(E_wide[0][0] > 0 && Number.isFinite(E_wide[2][2]), "expSym wide");
  const S_tiny_rot = al.matScale([[1, 0.5, 0], [0.5, 1, 0], [0, 0, 1]], 1e-8);
  assertMatClose(al.polar(S_tiny_rot, "param", "col").R, al.eye(3), 1e-12, "Jacobi tiny scale");
  assertMatClose(al.polar(al.matScale(al.eye(3), 1e-11), "higham", "col").R, al.eye(3), 1e-12, "inv3 tiny scale");
  const S_coal = [[1 - 4.9e-5, 0, 0], [0, 1, 0], [0, 0, 1 + 4.9e-5]];
  assertMatClose(al.logSym(S_coal), [[Math.log(1 - 4.9e-5), 0, 0], [0, 0, 0], [0, 0, Math.log(1 + 4.9e-5)]], 1e-14, "beta_tay");

  // Frechet mean convergence and quaternion sign invariance
  const Rz60 = al.expSO(al.hatSO([0, 0, Math.PI / 3]));
  const S24 = [[24, 0, 0], [0, 1 / 24, 0], [0, 0, 1]];
  const Z24 = al.frechetSym([S24, al.matMul(al.matMul(Rz60, S24), al.transpose(Rz60)), al.matMul(al.matMul(al.transpose(Rz60), S24), Rz60)], [1 / 3, 1 / 3, 1 / 3], 40, true);
  assertMatClose(Z24, al.eye(3), 1e-11, "frechetSym 2-cycle");
  const qI = [0, 0, 0, 1], qX = [1, 0, 0, 0];
  assertVecClose(al.blendQuat([qI, qX, qX], [0.4, 0.3, 0.3]), al.blendQuat([qI, qX, [-1, 0, 0, 0]], [0.4, 0.3, 0.3]), 1e-13, "quat sign inv");

  // Vec12 length and mode validation
  assert.throws(() => al.unparametriseAff(Array(11).fill(0), "srl"));
  assert.throws(() => al.parametriseAff(al.eye(4), "frechet_srl"));
});
