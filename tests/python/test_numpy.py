from __future__ import annotations

import json
import math
from pathlib import Path

import numpy as np
import pytest

import affinelib as al

GOLDEN_PATH = Path(__file__).resolve().parents[1] / "golden_vectors.json"


@pytest.fixture(scope="module")
def golden() -> dict:
    return json.loads(GOLDEN_PATH.read_text(encoding="utf-8"))


def test_golden_so3(golden: dict) -> None:
    for tc in golden["so3_cases"]:
        w = np.asarray(tc["omega"], dtype=np.float64)
        R = np.asarray(tc["R"], dtype=np.float64)
        logR = np.asarray(tc["logR_principal"], dtype=np.float64)
        np.testing.assert_allclose(al.exp_so(al.hat_so(w)), R, atol=1e-11, rtol=0)
        est = al.log_so(R)
        np.testing.assert_allclose(al.exp_so(est), R, atol=1e-11, rtol=0)
        if np.linalg.norm(w) < math.pi - 1e-3:
            np.testing.assert_allclose(est, logR, atol=1e-11, rtol=0)


def test_golden_soc(golden: dict) -> None:
    for tc in golden["soc_cases"]:
        R = np.asarray(tc["R"])
        P = np.asarray(tc["P"])
        expected = np.asarray(tc["logR"])
        got = al.log_soc(R, P)
        np.testing.assert_allclose(got, expected, atol=1e-11, rtol=0)
        np.testing.assert_allclose(al.exp_so(got), R, atol=1e-11, rtol=0)


def test_golden_se3(golden: dict) -> None:
    for tc in golden["se3_cases"]:
        xi = np.asarray(tc["xi_col"])
        SE = np.asarray(tc["SE_col"])
        P = np.asarray(tc["P_col"])
        np.testing.assert_allclose(al.exp_se(xi, convention="col"), SE, atol=1e-11, rtol=0)
        np.testing.assert_allclose(al.log_sec(SE, P, convention="col"), xi, atol=1e-10, rtol=0)
        np.testing.assert_allclose(al.exp_se(xi.T, convention="row"), SE.T, atol=1e-11, rtol=0)
        log_row = al.log_sec(SE.T, P.T, convention="row")
        np.testing.assert_allclose(al.exp_se(log_row, convention="row"), SE.T, atol=1e-11, rtol=0)
        np.testing.assert_allclose(log_row, xi.T, atol=1e-10, rtol=0)


def test_golden_sym(golden: dict) -> None:
    for tc in golden["sym_cases"]:
        L = np.asarray(tc["logS"])
        S = np.asarray(tc["S"])
        np.testing.assert_allclose(al.exp_sym(L), S, atol=1e-10, rtol=0)
        np.testing.assert_allclose(al.log_sym(S), L, atol=1e-10, rtol=0)


def test_golden_aff(golden: dict) -> None:
    for tc in golden["aff_cases"]:
        M = np.asarray(tc["M_col"])
        for mode in ("sse", "srl"):
            expected_v = np.asarray(tc[f"vec12_{mode}_col"])
            v = al.parametrise_aff(M, mode=mode, convention="col")
            np.testing.assert_allclose(v, expected_v, atol=1e-10, rtol=0)
            np.testing.assert_allclose(al.unparametrise_aff(v, mode=mode, convention="col"), M, atol=1e-10, rtol=0)


def test_golden_frechet_and_blend(golden: dict) -> None:
    for tc in golden["frechet_so_cases"]:
        got = al.frechet_so(tc["matrices"], tc["weights"], max_step=30)
        np.testing.assert_allclose(got, tc["mean"], atol=1e-10, rtol=0)
    for tc in golden["frechet_sym_cases"]:
        got = al.frechet_sym(tc["matrices"], tc["weights"], max_step=30)
        np.testing.assert_allclose(got, tc["mean"], atol=1e-10, rtol=0)
    for tc in golden["blend_cases"]:
        Ms_col = np.asarray(tc["M_col"])
        Ms_row = np.swapaxes(Ms_col, -1, -2)
        res_col = al.blend_aff(Ms_col, tc["weights"], mode=tc["mode"], convention="col", consistent_rotation=tc["consistent_rotation"])
        res_row = al.blend_aff(Ms_row, tc["weights"], mode=tc["mode"], convention="row", consistent_rotation=tc["consistent_rotation"])
        np.testing.assert_allclose(res_col, tc["result_col"], atol=1e-10, rtol=0)
        np.testing.assert_allclose(res_row, tc["result_row"], atol=1e-10, rtol=0)
    for tc in golden["quat_cases"]:
        got = al.blend_quat(tc["quats_xyzw"], tc["weights"])
        exp = np.asarray(tc["result_xyzw"])
        if np.dot(got, exp) < 0:
            got = -got
        np.testing.assert_allclose(got, exp, atol=1e-11, rtol=0)


def test_batched_operations() -> None:
    rng = np.random.default_rng(123)
    N = 17
    ws = rng.normal(scale=0.8, size=(N, 3))
    Xs = al.hat_so(ws)
    Rs = al.exp_so(Xs)
    assert Rs.shape == (N, 3, 3)
    np.testing.assert_allclose(al.exp_so(al.log_so(Rs)), Rs, atol=1e-12)

    # Batched including near-pi and exact identity
    ws_edge = np.array([
        [0.0, 0.0, 0.0],
        [math.pi, 0.0, 0.0],
        [math.pi - 1e-6, 0.0, 0.0],
        [0.3, -0.7, 1.1],
    ])
    Rs_edge = al.exp_so(al.hat_so(ws_edge))
    np.testing.assert_allclose(al.exp_so(al.log_so(Rs_edge)), Rs_edge, atol=1e-12)

    # Batched Sym(3) + Aff+(3)
    G = rng.normal(size=(N, 3, 3))
    Ls = 0.2 * (G + np.swapaxes(G, -1, -2))
    Ss = al.exp_sym(Ls)
    np.testing.assert_allclose(al.log_sym(Ss), Ls, atol=1e-12)

    ts = rng.normal(size=(N, 3))
    Ms = al.pad(Rs @ Ss, ts, convention="col")
    vecs = al.parametrise_aff(Ms, mode="sse", convention="col")
    assert vecs.shape == (N, 12)
    np.testing.assert_allclose(al.unparametrise_aff(vecs, mode="sse", convention="col"), Ms, atol=1e-11)

    pts = rng.normal(size=(N, 3))
    p_col = al.transform_points(Ms, pts, convention="col")
    p_row = al.transform_points(np.swapaxes(Ms, -1, -2), pts, convention="row")
    np.testing.assert_allclose(p_col, p_row, atol=1e-13)


def test_polar_methods_agree() -> None:
    rng = np.random.default_rng(99)
    A = rng.normal(size=(3, 3))
    if np.linalg.det(A) < 0:
        A[:, 0] *= -1
    S_p, R_p = al.polar(A, method="param", convention="col")
    S_h, R_h = al.polar(A, method="higham", convention="col")
    S_s, R_s = al.polar(A, method="svd", convention="col")
    np.testing.assert_allclose(R_p @ S_p, A, atol=1e-12)
    np.testing.assert_allclose(S_p, S_h, atol=1e-12)
    np.testing.assert_allclose(S_p, S_s, atol=1e-12)
    np.testing.assert_allclose(R_p, R_h, atol=1e-12)
    np.testing.assert_allclose(R_p, R_s, atol=1e-12)


def test_lerp_and_errors() -> None:
    M0 = np.eye(4)
    R = al.exp_so(al.hat_so([0.0, 0.0, 0.9]))
    S = np.diag([1.5, 0.7, 1.1])
    M1 = al.pad(R @ S, [1.0, -2.0, 0.5])
    np.testing.assert_allclose(al.lerp_aff(M0, M1, 0.0), M0, atol=1e-13)
    np.testing.assert_allclose(al.lerp_aff(M0, M1, 1.0), M1, atol=1e-13)
    with pytest.raises(ValueError):
        al.log_sym(-np.eye(3))
    with pytest.raises(ValueError):
        al.parametrise_gl(-np.eye(3))
    with pytest.raises(ValueError):
        al.pad(np.eye(3), [0, 0, 0], convention="invalid")  # type: ignore[arg-type]


def test_peer_review_regressions() -> None:
    # F2: 2*pi*k perpendicular translation preservation & endpoint reproduction
    T_x = al.pad(np.eye(3), [1.0, 0.0, 0.0])
    P_2pi = al.pad(al.hat_so([0.0, 0.0, 2.0 * math.pi]), [0.0, 0.0, 0.0], br=0.0)
    np.testing.assert_allclose(al.exp_se(al.log_sec(T_x, P_2pi)), T_x, atol=1e-12)
    H = np.diag([-1.0, -1.0, 1.0, 1.0])
    np.testing.assert_allclose(al.lerp_aff(H, T_x, 1.0, mode="sse"), T_x, atol=1e-12)
    Rz170 = al.pad(al.exp_so(al.hat_so([0.0, 0.0, math.radians(170.0)])), [0.0, 0.0, 0.0])
    RzM170 = al.pad(al.exp_so(al.hat_so([0.0, 0.0, math.radians(-170.0)])), [0.0, 0.0, 0.0])
    np.testing.assert_allclose(al.blend_aff([Rz170, RzM170, T_x], [0.0, 0.0, 1.0], mode="sse"), T_x, atol=1e-12)

    # F3: exact half-turn row/col duality across ALL modes
    for mode in ("sse", "srl", "frechet_srl", "quat_linear", "linear"):
        B_col = al.blend_aff([np.eye(4), H], [0.5, 0.5], mode=mode, convention="col")
        B_row = al.blend_aff([np.eye(4), H.T], [0.5, 0.5], mode=mode, convention="row")
        np.testing.assert_allclose(B_col, B_row.T, atol=1e-12)

    # F4: tie-break parity (+90 -> -90)
    RzP90 = al.pad(al.exp_so(al.hat_so([0.0, 0.0, 0.5 * math.pi])), [0.0, 0.0, 0.0])
    RzM90 = al.pad(al.exp_so(al.hat_so([0.0, 0.0, -0.5 * math.pi])), [0.0, 0.0, 0.0])
    np.testing.assert_allclose(al.lerp_aff(RzP90, RzM90, 0.5, mode="srl")[:3, :3], np.eye(3), atol=1e-12)

    # F7, F8, F22, F24: extreme eigenvalues, wide expSym, beta_tay signs, float32 scaling
    np.testing.assert_allclose(al.log_sym(np.diag([1e-18, 1.0, 1.0])), np.diag([math.log(1e-18), 0.0, 0.0]), atol=1e-12)
    S_p, _ = al.polar(np.diag([1e-8, 1.0, 1.0]), method="param")
    np.testing.assert_allclose(S_p[0, 0], 1e-8, atol=1e-16)
    E_neg40 = al.exp_sym(np.diag([-40.0, 0.0, 0.0]))
    assert E_neg40[0, 0] > 0.0
    np.testing.assert_allclose(E_neg40[0, 0], math.exp(-40.0), rtol=1e-12)
    E_wide = al.exp_sym(np.diag([-400.0, -400.0, 400.0]))
    assert np.all(np.isfinite(E_wide)) and E_wide[0, 0] > 0.0
    E_f32 = al.exp_sym(np.diag([-10.0, 0.0, 10.0]).astype(np.float32))
    assert E_f32[0, 0] > 0.0
    S_coal = np.diag([1.0 - 4.9e-5, 1.0, 1.0 + 4.9e-5])
    np.testing.assert_allclose(al.log_sym(S_coal), np.diag(np.log(np.diag(S_coal))), atol=1e-14)
    _, R_tiny = al.polar(np.eye(3) * 1e-80, method="higham")
    np.testing.assert_allclose(R_tiny, np.eye(3), atol=1e-12)
    logS_f32, R_f32 = al.parametrise_gl((np.eye(3) * 1e-16).astype(np.float32))
    assert np.all(np.isfinite(logS_f32))
    np.testing.assert_allclose(R_f32, np.eye(3), atol=1e-5)

    # F9, F10: float32 exp_se & log_so near pi
    xi_f32 = al.pad(al.hat_so(np.array([0.0, 0.0, 2e-4], dtype=np.float32)), np.array([1.0, 0.0, 0.0], dtype=np.float32), br=0.0)
    SE_f32 = al.exp_se(xi_f32)
    np.testing.assert_allclose(SE_f32[1, 3], 1e-4, rtol=1e-2)
    n_ax = np.array([1.0, 2.0, 3.0]) / math.sqrt(14.0)
    R_pi_f32 = al.exp_so(al.hat_so((math.pi - 2e-5) * n_ax)).astype(np.float32)
    assert np.linalg.norm(al.exp_so(al.log_so(R_pi_f32)) - R_pi_f32) < 1e-5

    # F11, F12, F13: frechetSym 2-cycle, weight norm, zero-weight SO(3), orthogonal quat invariance
    Rz60 = al.exp_so(al.hat_so([0.0, 0.0, math.pi / 3.0]))
    S24 = np.diag([24.0, 1.0 / 24.0, 1.0])
    Z24 = al.frechet_sym([S24, Rz60 @ S24 @ Rz60.T, Rz60.T @ S24 @ Rz60], [1 / 3, 1 / 3, 1 / 3], max_step=40)
    np.testing.assert_allclose(Z24, np.eye(3), atol=1e-11)
    np.testing.assert_allclose(al.frechet_sym([np.eye(3), 4.0 * np.eye(3)], [1.0, 1.0], complement_identity=False), 2.0 * np.eye(3), atol=1e-12)
    np.testing.assert_allclose(
        al.frechet_so([np.eye(3), Rz170[:3, :3], RzM170[:3, :3]], [0.0, 0.5, 0.5]),
        np.diag([-1.0, -1.0, 1.0]),
        atol=1e-11,
    )
    qI = np.array([0.0, 0.0, 0.0, 1.0])
    qX = np.array([1.0, 0.0, 0.0, 0.0])
    np.testing.assert_allclose(al.blend_quat([qI, qX, qX], [0.4, 0.3, 0.3]), al.blend_quat([qI, qX, -qX], [0.4, 0.3, 0.3]), atol=1e-13)

    # F21: batched lerp_aff & mismatched blend_aff validation
    M0s = np.stack([np.eye(4)] * 3, axis=0)
    M1s = np.stack([T_x, Rz170, RzM170], axis=0)
    assert al.lerp_aff(M0s, M1s, 0.5, mode="sse").shape == (3, 4, 4)
    assert al.lerp_aff(M0s, M1s, 0.5, mode="frechet_srl").shape == (3, 4, 4)
    assert al.lerp_aff(M0s, M1s, 0.5, mode="quat_linear").shape == (3, 4, 4)
    with pytest.raises(ValueError):
        al.blend_aff([np.eye(4), np.eye(4)], [1.0], mode="linear")
