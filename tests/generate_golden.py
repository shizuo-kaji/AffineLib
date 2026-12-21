#!/usr/bin/env python3
"""Generate deterministic cross-language golden reference vectors for AffineLib.

Uses SciPy matrix expm/logm as the independent ground truth and produces
`tests/golden_vectors.json`, consumed by C++, Python, Julia, and JS test suites.
"""
from __future__ import annotations

import json
import math
from pathlib import Path
from typing import Any

import numpy as np
from scipy import linalg as la

SEED = 20160903


def hat_so(w: np.ndarray) -> np.ndarray:
    return np.array(
        [
            [0.0, -w[2], w[1]],
            [w[2], 0.0, -w[0]],
            [-w[1], w[0], 0.0],
        ],
        dtype=np.float64,
    )


def vee_so(X: np.ndarray) -> np.ndarray:
    return np.array([-X[1, 2], X[0, 2], -X[0, 1]], dtype=np.float64)


def vee_sym(S: np.ndarray) -> np.ndarray:
    s2 = math.sqrt(2.0)
    Ss = 0.5 * (S + S.T)
    return np.array([Ss[0, 0], Ss[1, 1], Ss[2, 2], s2 * Ss[0, 1], s2 * Ss[0, 2], s2 * Ss[1, 2]], dtype=np.float64)


def sym_part(M: np.ndarray) -> np.ndarray:
    return 0.5 * (M + M.T)


def skew_part(M: np.ndarray) -> np.ndarray:
    return 0.5 * (M - M.T)


def pad_col(A: np.ndarray, t: np.ndarray, br: float = 1.0) -> np.ndarray:
    M = np.zeros((4, 4), dtype=np.float64)
    M[:3, :3] = A
    M[:3, 3] = t
    M[3, 3] = br
    return M


def log_so_ref(R: np.ndarray) -> np.ndarray:
    s = 0.5 * np.array([R[2, 1] - R[1, 2], R[0, 2] - R[2, 0], R[1, 0] - R[0, 1]])
    sin_th = float(np.linalg.norm(s))
    cos_th = float(0.5 * (np.trace(R) - 1.0))
    theta = math.atan2(sin_th, cos_th)
    if theta < 1e-3:
        th2 = theta * theta
        scale = 0.5 * (1.0 + th2 / 6.0 + 7.0 * (th2 * th2) / 360.0)
        return scale * (R - R.T)
    if math.pi - theta < 1e-2:
        M = sym_part(R) - cos_th * np.eye(3)
        norms = np.linalg.norm(M, axis=0)
        k = int(np.argmax(norms))
        n = M[:, k] / norms[k]
        if sin_th > 1e-12:
            if float(np.dot(n, s)) < 0.0:
                n = -n
        else:
            for comp in range(3):
                if abs(float(n[comp])) > 1e-6:
                    if float(n[comp]) < 0.0:
                        n = -n
                    break
        return hat_so(theta * n)
    return (theta / sin_th) * skew_part(R)


def round_ties_zero(x: float) -> float:
    ax = abs(x)
    if ax <= 0.5 + 1e-12:
        return 0.0
    k = math.ceil(ax - 0.5 - 1e-12)
    return -float(k) if x < 0.0 else float(k)


def canonical_quat_xyzw(q: np.ndarray) -> np.ndarray:
    for k in (3, 2, 1, 0):
        if abs(float(q[k])) > 1e-15:
            return -q if float(q[k]) < 0.0 else q.copy()
    return q.copy()


def log_soc_ref(R: np.ndarray, P: np.ndarray) -> np.ndarray:
    X0 = log_so_ref(R)
    wP = vee_so(P)
    rP = float(np.linalg.norm(wP))
    if rP == 0.0:
        return X0
    w0 = vee_so(X0)
    th0 = float(np.linalg.norm(w0))
    if th0 < 1e-11:
        k = round_ties_zero(rP / (2.0 * math.pi))
        if k == 0.0:
            return X0
        return hat_so((2.0 * math.pi * k / rP) * wP)
    n0 = w0 / th0
    k = round_ties_zero((float(np.dot(n0, wP)) - th0) / (2.0 * math.pi))
    return hat_so((th0 + 2.0 * math.pi * k) * n0)


def log_sec_col_ref(SE: np.ndarray, P: np.ndarray) -> np.ndarray:
    R = SE[:3, :3]
    t = SE[:3, 3]
    X = log_soc_ref(R, P[:3, :3])
    w = vee_so(X)
    th = float(np.linalg.norm(w))
    half = 0.5 * th
    if th < 1e-4:
        eta = 1.0 / 12.0 + th**2 / 720.0 + th**4 / 30240.0
        Vinv = np.eye(3) - 0.5 * X + eta * (X @ X)
        v = Vinv @ t
    elif abs(math.sin(half)) < 1e-7:
        u = w / th
        vP = P[:3, 3]
        v = float(np.dot(u, t)) * u + (vP - float(np.dot(u, vP)) * u)
    else:
        eta = (1.0 - half * (math.cos(half) / math.sin(half))) / (th * th)
        Vinv = np.eye(3) - 0.5 * X + eta * (X @ X)
        v = Vinv @ t
    return pad_col(X, v, 0.0)


def exp_se_col_ref(xi: np.ndarray) -> np.ndarray:
    return np.asarray(la.expm(xi), dtype=np.float64)


def exp_sym_ref(M: np.ndarray) -> np.ndarray:
    return sym_part(np.asarray(la.expm(sym_part(M)), dtype=np.float64))


def log_sym_ref(M: np.ndarray) -> np.ndarray:
    return sym_part(np.real(np.asarray(la.logm(sym_part(M)), dtype=np.complex128)))


def parametrise_gl_col(A: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    logS = 0.5 * log_sym_ref(A.T @ A)
    R = A @ exp_sym_ref(-logS)
    return logS, R


def parametrise_aff_col(M: np.ndarray, mode: str) -> np.ndarray:
    logS, R = parametrise_gl_col(M[:3, :3])
    t = M[:3, 3]
    if mode == "sse":
        lSE = log_sec_col_ref(pad_col(R, t, 1.0), np.zeros((4, 4)))
        return np.concatenate([vee_sym(logS), vee_so(lSE[:3, :3]), lSE[:3, 3]])
    if mode == "srl":
        lR = log_so_ref(R)
        return np.concatenate([vee_sym(logS), vee_so(lR), t])
    raise ValueError(mode)


def frechet_so_ref(Rs: list[np.ndarray], w: list[float], max_step: int = 40) -> np.ndarray:
    w0 = 1.0 - sum(w)
    Z = np.eye(3) if abs(w0) > 0.5 else Rs[0].copy()
    for _ in range(max_step):
        W = np.zeros((3, 3))
        for Rj, wj in zip(Rs, w):
            W += wj * log_so_ref(Z.T @ Rj)
        if w0 != 0.0:
            W += w0 * log_so_ref(Z.T)
        W = skew_part(W)
        if np.sum(W * W) < 1e-28:
            break
        Z = Z @ np.asarray(la.expm(W), dtype=np.float64)
    return Z


def frechet_sym_ref(Ss: list[np.ndarray], w: list[float], max_step: int = 80) -> np.ndarray:
    w0 = 1.0 - sum(w)
    log_init = sum(wj * log_sym_ref(Sj) for Sj, wj in zip(Ss, w))
    Z = exp_sym_ref(sym_part(log_init))
    for _ in range(max_step):
        logZ = log_sym_ref(Z)
        Z_half = exp_sym_ref(0.5 * logZ)
        Z_ih = exp_sym_ref(-0.5 * logZ)
        logs = [log_sym_ref(sym_part(Z_ih @ sym_part(Sj) @ Z_ih)) for Sj in Ss]
        obj = sum(wj * float(np.sum(L * L)) for wj, L in zip(w, logs))
        W = sum(wj * L for wj, L in zip(w, logs))
        if w0 != 0.0:
            W = W - w0 * logZ
            obj += w0 * float(np.sum(logZ * logZ))
        W = sym_part(W)
        g2 = float(np.sum(W * W))
        if g2 < 1e-28:
            break
        alpha = 1.0
        for _ in range(12):
            cand = sym_part(Z_half @ exp_sym_ref(alpha * W) @ Z_half)
            lZc = log_sym_ref(cand)
            Zih_c = exp_sym_ref(-0.5 * lZc)
            logs_c = [log_sym_ref(sym_part(Zih_c @ sym_part(Sj) @ Zih_c)) for Sj in Ss]
            Wc_part = sum(wj * L for wj, L in zip(w, logs_c))
            objc = sum(wj * float(np.sum(L * L)) for wj, L in zip(w, logs_c))
            if w0 != 0.0:
                Wc = Wc_part - w0 * lZc
                objc += w0 * float(np.sum(lZc * lZc))
            else:
                Wc = Wc_part
            gc2 = float(np.sum(sym_part(Wc) ** 2))
            if objc <= obj - 1e-4 * alpha * g2 or (g2 < 1e-10 and gc2 < g2):
                Z = cand
                break
            alpha *= 0.5
    return Z


def rot_to_quat_xyzw(R: np.ndarray) -> np.ndarray:
    # Shepperd's method matching Eigen::Quaterniond(R) -> (x, y, z, w)
    tr = np.trace(R)
    if tr > 0.0:
        s = math.sqrt(tr + 1.0) * 2.0
        w = 0.25 * s
        x = (R[2, 1] - R[1, 2]) / s
        y = (R[0, 2] - R[2, 0]) / s
        z = (R[1, 0] - R[0, 1]) / s
    elif R[0, 0] > R[1, 1] and R[0, 0] > R[2, 2]:
        s = math.sqrt(1.0 + R[0, 0] - R[1, 1] - R[2, 2]) * 2.0
        w = (R[2, 1] - R[1, 2]) / s
        x = 0.25 * s
        y = (R[0, 1] + R[1, 0]) / s
        z = (R[0, 2] + R[2, 0]) / s
    elif R[1, 1] > R[2, 2]:
        s = math.sqrt(1.0 + R[1, 1] - R[0, 0] - R[2, 2]) * 2.0
        w = (R[0, 2] - R[2, 0]) / s
        x = (R[0, 1] + R[1, 0]) / s
        y = 0.25 * s
        z = (R[1, 2] + R[2, 1]) / s
    else:
        s = math.sqrt(1.0 + R[2, 2] - R[0, 0] - R[1, 1]) * 2.0
        w = (R[1, 0] - R[0, 1]) / s
        x = (R[0, 2] + R[2, 0]) / s
        y = (R[1, 2] + R[2, 1]) / s
        z = 0.25 * s
    q = np.array([x, y, z, w], dtype=np.float64)
    return q / np.linalg.norm(q)


def quat_xyzw_to_rot(q: np.ndarray) -> np.ndarray:
    x, y, z, w = q / np.linalg.norm(q)
    return np.array(
        [
            [1 - 2 * (y * y + z * z), 2 * (x * y - w * z), 2 * (x * z + w * y)],
            [2 * (x * y + w * z), 1 - 2 * (x * x + z * z), 2 * (y * z - w * x)],
            [2 * (x * z - w * y), 2 * (y * z + w * x), 1 - 2 * (x * x + y * y)],
        ],
        dtype=np.float64,
    )


def blend_quat_ref(qs: list[np.ndarray], w: list[float]) -> np.ndarray:
    id_q = np.array([0.0, 0.0, 0.0, 1.0])
    qc = [canonical_quat_xyzw(q) for q in qs]
    w0 = 1.0 - sum(w)
    abs_ws = [abs(wi) for wi in w]
    q_ref = id_q if abs(w0) >= max(abs_ws) else qc[int(np.argmax(abs_ws))]
    acc = np.zeros(4)
    for qi, wi in zip(qc, w):
        dp = float(np.dot(qi, q_ref))
        acc += wi * (-qi if dp < -1e-15 else qi)
    id_dp = float(np.dot(id_q, q_ref))
    acc += w0 * (-id_q if id_dp < -1e-15 else id_q)
    return canonical_quat_xyzw(acc / np.linalg.norm(acc))


def blend_aff_col_ref(Ms: list[np.ndarray], w: list[float], mode: str, consistent: bool) -> np.ndarray:
    if mode == "linear":
        acc = sum(wi * Mi for Mi, wi in zip(Ms, w))
        return acc + (1.0 - sum(w)) * np.eye(4)
    logSs, Rs, ts = [], [], []
    for M in Ms:
        lS, R = parametrise_gl_col(M[:3, :3])
        logSs.append(lS)
        Rs.append(R)
        ts.append(M[:3, 3])
    if mode == "sse":
        prev = np.zeros((4, 4))
        lS_b = np.zeros((3, 3))
        lSE_b = np.zeros((4, 4))
        for lS, R, t, wi in zip(logSs, Rs, ts, w):
            lSE = log_sec_col_ref(pad_col(R, t, 1.0), prev if consistent else np.zeros((4, 4)))
            if consistent:
                prev = lSE
            lS_b += wi * lS
            lSE_b += wi * lSE
        return exp_se_col_ref(lSE_b) @ pad_col(exp_sym_ref(lS_b), np.zeros(3), 1.0)
    if mode == "srl":
        prev = np.zeros((3, 3))
        lS_b = np.zeros((3, 3))
        lR_b = np.zeros((3, 3))
        t_b = np.zeros(3)
        for lS, R, t, wi in zip(logSs, Rs, ts, w):
            lR = log_soc_ref(R, prev if consistent else np.zeros((3, 3)))
            if consistent:
                prev = lR
            lS_b += wi * lS
            lR_b += wi * lR
            t_b += wi * t
        return pad_col(np.asarray(la.expm(lR_b), dtype=np.float64) @ exp_sym_ref(lS_b), t_b, 1.0)
    if mode == "frechet_srl":
        lS_b = sum(wi * lS for lS, wi in zip(logSs, w))
        t_b = sum(wi * t for t, wi in zip(ts, w))
        R_b = frechet_so_ref(Rs, w)
        return pad_col(R_b @ exp_sym_ref(lS_b), t_b, 1.0)
    if mode == "quat_linear":
        Ss = [exp_sym_ref(lS) for lS in logSs]
        S_b = sum(wi * S for S, wi in zip(Ss, w)) + (1.0 - sum(w)) * np.eye(3)
        qs = [rot_to_quat_xyzw(R) for R in Rs]
        R_b = quat_xyzw_to_rot(blend_quat_ref(qs, w))
        t_b = sum(wi * t for t, wi in zip(ts, w))
        return pad_col(R_b @ S_b, t_b, 1.0)
    raise ValueError(mode)


def to_list(x: np.ndarray) -> Any:
    return np.asarray(x, dtype=np.float64).tolist()


def main() -> None:
    rng = np.random.default_rng(SEED)

    def rand_unit() -> np.ndarray:
        v = rng.normal(size=3)
        return v / np.linalg.norm(v)

    def rand_orth() -> np.ndarray:
        Q, _ = np.linalg.qr(rng.normal(size=(3, 3)))
        if np.linalg.det(Q) < 0:
            Q[:, 0] *= -1
        return Q

    # 1. SO(3) cases
    so3_specs = [
        ("identity", np.zeros(3)),
        ("tiny_1e-8", 1e-8 * rand_unit()),
        ("small_1e-5", 1e-5 * rand_unit()),
        ("general_1", np.array([0.42, -0.73, 0.55])),
        ("general_2", np.array([-1.2, 0.8, -0.9])),
        ("near_pi", (math.pi - 1e-7) * np.array([0.6, -0.8, 0.0])),
        ("exact_pi_x", np.array([math.pi, 0.0, 0.0])),
        ("exact_pi_diag", math.pi * np.array([1.0, 1.0, 0.0]) / math.sqrt(2.0)),
    ]
    so3_cases = []
    for name, w in so3_specs:
        X = hat_so(w)
        R = np.asarray(la.expm(X), dtype=np.float64)
        so3_cases.append({"name": name, "omega": to_list(w), "R": to_list(R), "logR_principal": to_list(X)})

    # 2. Continuous logSOc cases
    u_ax = np.array([0.6, -0.8, 0.0])
    soc_cases = []
    for name, th_p, th_true in [
        ("unwrap_past_pi", 0.9 * math.pi, 1.1 * math.pi),
        ("exact_2pi", 2.0 * math.pi, 2.0 * math.pi),
        ("multi_turn_2p7pi", 2.5 * math.pi, 2.7 * math.pi),
        ("negative_branch", -1.2 * math.pi, -1.4 * math.pi),
    ]:
        P = hat_so(th_p * u_ax)
        X_true = hat_so(th_true * u_ax)
        R = np.asarray(la.expm(X_true), dtype=np.float64)
        soc_cases.append({"name": name, "R": to_list(R), "P": to_list(P), "logR": to_list(X_true)})

    # 3. SE(3) cases
    se3_specs = [
        ("pure_translation", np.zeros(3), np.array([1.5, -2.3, 0.8]), np.zeros(3), np.zeros(3)),
        ("tiny_rot", 1e-7 * np.array([1.0, -2.0, 0.5]), np.array([0.7, 1.2, -0.4]), np.zeros(3), np.zeros(3)),
        ("general", np.array([0.5, -0.8, 0.3]), np.array([2.0, -1.5, 0.9]), np.zeros(3), np.zeros(3)),
        ("near_pi", (math.pi - 1e-6) * np.array([0.0, 0.6, -0.8]), np.array([-1.2, 0.4, 2.1]), np.zeros(3), np.zeros(3)),
        ("exact_pi", math.pi * np.array([1.0, 0.0, 0.0]), np.array([0.5, -1.1, 1.7]), np.zeros(3), np.zeros(3)),
        ("multi_turn_2p7pi", 2.7 * math.pi * u_ax, np.array([1.2, 0.7, -1.9]), 2.5 * math.pi * u_ax, np.array([1.1, 0.6, -1.8])),
        ("exact_2pi", 2.0 * math.pi * u_ax, np.array([1.2, 0.7, -1.9]), 2.0 * math.pi * u_ax, np.array([1.2, 0.7, -1.9])),
    ]
    se3_cases = []
    for name, w, v, wp, vp in se3_specs:
        xi_col = pad_col(hat_so(w), v, 0.0)
        P_col = pad_col(hat_so(wp), vp, 0.0)
        SE_col = exp_se_col_ref(xi_col)
        se3_cases.append({"name": name, "xi_col": to_list(xi_col), "SE_col": to_list(SE_col), "P_col": to_list(P_col)})

    # 4. Sym(3) / Sym+(3) cases
    Q1 = rand_orth()
    Q2 = rand_orth()
    sym_specs = [
        ("identity", Q1, np.array([0.0, 0.0, 0.0])),
        ("distinct_general", Q1, np.array([-0.7, 0.2, 1.1])),
        ("anisotropic_wide", Q2, np.array([-2.3, 0.05, 1.9])),
        ("two_equal_low", Q1, np.array([0.3, 0.3, 1.4])),
        ("two_equal_high", Q2, np.array([-0.8, 0.6, 0.6])),
        ("all_equal", Q1, np.array([0.65, 0.65, 0.65])),
        ("tiny_split_1e-6", Q2, np.array([-1e-6, 0.0, 1e-6])),
        ("tiny_split_1e-12", Q1, np.array([0.5 - 1e-12, 0.5, 0.5 + 1e-12])),
    ]
    sym_cases = []
    for name, Q, eigs in sym_specs:
        L = sym_part(Q @ np.diag(eigs) @ Q.T)
        S = exp_sym_ref(L)
        sym_cases.append({"name": name, "logS": to_list(L), "S": to_list(S)})

    # 5. Aff+(3) parametrization cases
    aff_cases = []
    for idx in range(3):
        R = np.asarray(la.expm(hat_so(rng.uniform(-1.5, 1.5, size=3))), dtype=np.float64)
        Q = rand_orth()
        S = exp_sym_ref(sym_part(Q @ np.diag(rng.uniform(-0.8, 0.9, size=3)) @ Q.T))
        t = rng.uniform(-2.5, 2.5, size=3)
        M_col = pad_col(R @ S, t, 1.0)
        aff_cases.append(
            {
                "name": f"general_{idx}",
                "M_col": to_list(M_col),
                "vec12_sse_col": to_list(parametrise_aff_col(M_col, "sse")),
                "vec12_srl_col": to_list(parametrise_aff_col(M_col, "srl")),
            }
        )

    # 6. Frechet means
    R_a = np.asarray(la.expm(hat_so(np.array([0.4, -0.3, 0.5]))), dtype=np.float64)
    R_b = np.asarray(la.expm(hat_so(np.array([-0.6, 0.2, 0.8]))), dtype=np.float64)
    R_c = np.asarray(la.expm(hat_so(np.array([0.2, 0.9, -0.4]))), dtype=np.float64)
    S_a = sym_part(R_a @ np.diag([3.0, 0.7, 1.2]) @ R_a.T)
    S_b = sym_part(R_b @ np.diag([0.5, 2.5, 1.1]) @ R_b.T)
    S_c = sym_part(R_c @ np.diag([1.4, 0.8, 2.2]) @ R_c.T)

    frechet_so_cases = [
        {"name": "norm3", "matrices": [to_list(R_a), to_list(R_b), to_list(R_c)], "weights": [0.25, 0.45, 0.30], "mean": to_list(frechet_so_ref([R_a, R_b, R_c], [0.25, 0.45, 0.30]))},
        {"name": "partial2", "matrices": [to_list(R_a), to_list(R_b)], "weights": [0.3, 0.4], "mean": to_list(frechet_so_ref([R_a, R_b], [0.3, 0.4]))},
    ]
    frechet_sym_cases = [
        {"name": "noncomm_norm3", "matrices": [to_list(S_a), to_list(S_b), to_list(S_c)], "weights": [0.25, 0.45, 0.30], "mean": to_list(frechet_sym_ref([S_a, S_b, S_c], [0.25, 0.45, 0.30]))},
        {"name": "noncomm_partial2", "matrices": [to_list(S_a), to_list(S_b)], "weights": [0.3, 0.4], "mean": to_list(frechet_sym_ref([S_a, S_b], [0.3, 0.4]))},
    ]

    # 7. 3-pose N-way blending cases (normalized and partial weights)
    poses_col = [
        pad_col(R_a @ S_a, np.array([1.2, -0.5, 0.8]), 1.0),
        pad_col(R_b @ S_b, np.array([-0.8, 1.7, -0.3]), 1.0),
        pad_col(R_c @ S_c, np.array([0.4, 0.6, 1.9]), 1.0),
    ]
    blend_cases = []
    for wname, w in [("norm", [0.2, 0.5, 0.3]), ("partial", [0.2, 0.35, 0.2])]:
        for mode in ["sse", "srl", "frechet_srl", "quat_linear", "linear"]:
            res_col = blend_aff_col_ref(poses_col, w, mode, True)
            blend_cases.append(
                {
                    "name": f"{mode}_{wname}",
                    "mode": mode,
                    "weights": w,
                    "consistent_rotation": True,
                    "M_col": [to_list(M) for M in poses_col],
                    "result_col": to_list(res_col),
                    "result_row": to_list(res_col.T),
                }
            )

    # 8. Quaternion blending cases
    qa = rot_to_quat_xyzw(R_a)
    qb = rot_to_quat_xyzw(R_b)
    qc = rot_to_quat_xyzw(R_c)
    quat_cases = [
        {"name": "antipodal_pair", "quats_xyzw": [to_list(qa), to_list(-qa)], "weights": [0.5, 0.5], "result_xyzw": to_list(blend_quat_ref([qa, -qa], [0.5, 0.5]))},
        {"name": "triple_mixed_sign", "quats_xyzw": [to_list(qa), to_list(-qb), to_list(qc)], "weights": [0.2, 0.5, 0.3], "result_xyzw": to_list(blend_quat_ref([qa, -qb, qc], [0.2, 0.5, 0.3]))},
        {"name": "partial_weight", "quats_xyzw": [to_list(qa), to_list(qb)], "weights": [0.3, 0.25], "result_xyzw": to_list(blend_quat_ref([qa, qb], [0.3, 0.25]))},
    ]

    payload = {
        "meta": {"seed": SEED, "description": "AffineLib cross-language golden reference vectors (SciPy ground truth)"},
        "so3_cases": so3_cases,
        "soc_cases": soc_cases,
        "se3_cases": se3_cases,
        "sym_cases": sym_cases,
        "aff_cases": aff_cases,
        "frechet_so_cases": frechet_so_cases,
        "frechet_sym_cases": frechet_sym_cases,
        "blend_cases": blend_cases,
        "quat_cases": quat_cases,
    }
    out_path = Path(__file__).resolve().parent / "golden_vectors.json"
    out_path.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    print(f"Wrote {out_path} ({out_path.stat().st_size} bytes)")


if __name__ == "__main__":
    main()
