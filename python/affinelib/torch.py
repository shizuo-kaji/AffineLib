"""Differentiable PyTorch backend for AffineLib (autograd-safe).

All core operations preserve tensor dtype (float32 / float64) and device (cpu / cuda),
use double-`torch.where` safe branches so backward passes remain finite even at
repeated eigenvalues, theta = 0, theta = pi, and pure translations, and delegate
row-vector convention by exact transpose to the canonical column-vector path.
"""
from __future__ import annotations

import math
from typing import Literal

import torch
from torch import Tensor

Convention = Literal["col", "row"]
BlendMode = Literal["sse", "srl", "linear"]

_SQRT2 = math.sqrt(2.0)
_TWO_PI = 2.0 * math.pi


def _check_conv(convention: str) -> Convention:
    if convention not in ("col", "row"):
        raise ValueError(f"convention must be 'col' or 'row', got {convention!r}")
    return convention  # type: ignore[return-value]


def _sym(M: Tensor) -> Tensor:
    return 0.5 * (M + M.transpose(-1, -2))


def _eye(M: Tensor, n: int) -> Tensor:
    return torch.eye(n, dtype=M.dtype, device=M.device).expand(*M.shape[:-2], n, n)


def _small_angle(dtype: torch.dtype) -> float:
    return 1e-2 if dtype == torch.float32 else 1e-3


def _round_ties_zero(x: Tensor) -> Tensor:
    """Deterministic round half-integers toward zero (detached integer branch index)."""
    ax = x.abs()
    tie_tol = 1e-12
    k = torch.where(ax <= 0.5 + tie_tol, torch.zeros_like(ax), torch.clamp(torch.ceil(ax - 0.5 - tie_tol), min=0.0))
    return torch.where(x < 0.0, -k, k).detach()


def pad(m: Tensor, t: Tensor, br: float = 1.0, convention: Convention = "col") -> Tensor:
    conv = _check_conv(convention)
    batch = torch.broadcast_shapes(m.shape[:-2], t.shape[:-1])
    out = m.new_zeros(*batch, 4, 4)
    out[..., :3, :3] = m
    if conv == "col":
        out[..., :3, 3] = t
    else:
        out[..., 3, :3] = t
    out[..., 3, 3] = br
    return out


def trans_part(M: Tensor, convention: Convention = "col") -> Tensor:
    conv = _check_conv(convention)
    return M[..., :3, 3] if conv == "col" else M[..., 3, :3]


def hat_so(w: Tensor) -> Tensor:
    z = torch.zeros_like(w[..., 0])
    wx, wy, wz = w[..., 0], w[..., 1], w[..., 2]
    r0 = torch.stack([z, -wz, wy], dim=-1)
    r1 = torch.stack([wz, z, -wx], dim=-1)
    r2 = torch.stack([-wy, wx, z], dim=-1)
    return torch.stack([r0, r1, r2], dim=-2)


def vee_so(X: Tensor) -> Tensor:
    return torch.stack([-X[..., 1, 2], X[..., 0, 2], -X[..., 0, 1]], dim=-1)


def vee_sym(S: Tensor) -> Tensor:
    Ss = _sym(S)
    return torch.stack(
        [
            Ss[..., 0, 0],
            Ss[..., 1, 1],
            Ss[..., 2, 2],
            _SQRT2 * Ss[..., 0, 1],
            _SQRT2 * Ss[..., 0, 2],
            _SQRT2 * Ss[..., 1, 2],
        ],
        dim=-1,
    )


def hat_sym(v: Tensor) -> Tensor:
    if v.shape[-1] != 6:
        raise ValueError(f"hat_sym expects last dimension 6, got {v.shape[-1]}")
    is2 = 1.0 / _SQRT2
    s00, s11, s22 = v[..., 0], v[..., 1], v[..., 2]
    s01, s02, s12 = is2 * v[..., 3], is2 * v[..., 4], is2 * v[..., 5]
    r0 = torch.stack([s00, s01, s02], dim=-1)
    r1 = torch.stack([s01, s11, s12], dim=-1)
    r2 = torch.stack([s02, s12, s22], dim=-1)
    return torch.stack([r0, r1, r2], dim=-2)


def exp_so(X: Tensor) -> Tensor:
    th2 = X[..., 0, 1] ** 2 + X[..., 0, 2] ** 2 + X[..., 1, 2] ** 2
    st = _small_angle(X.dtype)
    small = th2 < (st * st)
    safe_th2 = torch.where(small, torch.ones_like(th2), th2)
    safe_th = torch.sqrt(safe_th2)
    th4 = th2 * th2
    r = torch.sin(0.5 * safe_th) / safe_th
    c1 = torch.where(small, 1.0 - th2 / 6.0 + th4 / 120.0, torch.sin(safe_th) / safe_th)
    c2 = torch.where(small, 0.5 - th2 / 24.0 + th4 / 720.0, 2.0 * r * r)
    return _eye(X, 3) + c1[..., None, None] * X + c2[..., None, None] * (X @ X)


def log_so(R: Tensor) -> Tensor:
    """Differentiable principal logarithm log: SO(3) -> so(3)."""
    s = 0.5 * torch.stack(
        [
            R[..., 2, 1] - R[..., 1, 2],
            R[..., 0, 2] - R[..., 2, 0],
            R[..., 1, 0] - R[..., 0, 1],
        ],
        dim=-1,
    )
    s_sq = (s * s).sum(dim=-1)
    tiny = torch.finfo(R.dtype).tiny
    zero_s = s_sq <= tiny
    safe_s_sq = torch.where(zero_s, torch.ones_like(s_sq), s_sq)
    safe_s_norm = torch.sqrt(safe_s_sq)
    s_norm = torch.where(zero_s, torch.zeros_like(s_sq), safe_s_norm)

    tr = R[..., 0, 0] + R[..., 1, 1] + R[..., 2, 2]
    cos_th = 0.5 * (tr - 1.0)
    safe_y = torch.where(zero_s, torch.ones_like(s_sq), safe_s_norm)
    theta_gen = torch.atan2(safe_y, cos_th)
    theta = torch.where(zero_s, torch.where(cos_th >= 0.0, torch.zeros_like(s_sq), torch.full_like(s_sq, math.pi)), theta_gen)

    st = _small_angle(R.dtype)
    small = theta < st
    near_pi = (math.pi - theta) < 1e-2
    safe_sin = torch.where(small | near_pi, torch.ones_like(s_norm), safe_s_norm)
    th2 = torch.where(zero_s & (cos_th >= 0.0), s_sq, theta * theta)
    scale_small = 0.5 * (1.0 + th2 / 6.0 + 7.0 * (th2 * th2) / 360.0)
    scale_gen = 0.5 * (theta / safe_sin)
    scale = torch.where(small, scale_small, scale_gen)
    X_main = scale[..., None, None] * (R - R.transpose(-1, -2))

    # Near-pi symmetric axis extraction (retains true nonzero theta & derivative!)
    M = _sym(R) - cos_th[..., None, None] * _eye(R, 3)
    col_sq = (M * M).sum(dim=-2)
    best_idx = col_sq.argmax(dim=-1, keepdim=True)
    mask = torch.zeros_like(col_sq).scatter_(-1, best_idx, 1.0)
    col = (M * mask[..., None, :]).sum(dim=-1)
    col_norm_sq = (col * col).sum(dim=-1)
    safe_cn_sq = torch.where(col_norm_sq > 1e-30, col_norm_sq, torch.ones_like(col_norm_sq))
    n = col / torch.sqrt(safe_cn_sq)[..., None]

    tie_tol = 1e-6 if R.dtype == torch.float32 else 1e-12
    # Canonical sign tie-break when s_norm <= tie_tol
    n_abs = n.abs()
    c0_big = n_abs[..., 0] > 1e-6
    c1_big = (~c0_big) & (n_abs[..., 1] > 1e-6)
    first_val = torch.where(c0_big, n[..., 0], torch.where(c1_big, n[..., 1], n[..., 2]))
    canon_sign = torch.where(first_val < 0.0, -torch.ones_like(first_val), torch.ones_like(first_val))
    dot_sign = torch.where((n * s).sum(dim=-1) < 0.0, -torch.ones_like(first_val), torch.ones_like(first_val))
    sign = torch.where(s_norm > tie_tol, dot_sign, canon_sign)[..., None]
    X_pi = hat_so(theta[..., None] * (n * sign))

    return torch.where(near_pi[..., None, None], X_pi, X_main)


def log_soc(R: Tensor, P: Tensor | None = None) -> Tensor:
    """Differentiable continuous branch of log(R) in so(3) closest to P."""
    X0 = log_so(R)
    if P is None:
        return X0
    P_b = P.expand_as(X0)
    w0 = vee_so(X0)
    wP = vee_so(P_b)
    th0_sq = (w0 * w0).sum(dim=-1)
    zero_mask = th0_sq < 1e-22
    safe_th0_sq = torch.where(zero_mask, torch.ones_like(th0_sq), th0_sq)
    th0 = torch.where(zero_mask, torch.zeros_like(th0_sq), torch.sqrt(safe_th0_sq))
    safe_th0 = torch.sqrt(safe_th0_sq)
    n0 = w0 / safe_th0[..., None]

    rP_sq = (wP * wP).sum(dim=-1)
    p_zero = rP_sq == 0.0
    safe_rP = torch.sqrt(torch.where(p_zero, torch.ones_like(rP_sq), rP_sq))

    proj = (n0 * wP).sum(dim=-1)
    k = _round_ties_zero((proj - th0) / _TWO_PI)
    w_gen = (th0 + _TWO_PI * k)[..., None] * n0

    k0 = _round_ties_zero(safe_rP / _TWO_PI)
    w_zero = torch.where((k0 != 0.0)[..., None], (_TWO_PI * k0 / safe_rP)[..., None] * wP, w0)
    w = torch.where(p_zero[..., None], w0, torch.where(zero_mask[..., None], w_zero, w_gen))
    return hat_so(w)


def _left_jacobian(X: Tensor) -> Tensor:
    th2 = X[..., 0, 1] ** 2 + X[..., 0, 2] ** 2 + X[..., 1, 2] ** 2
    st = _small_angle(X.dtype)
    small = th2 < (st * st)
    safe_th2 = torch.where(small, torch.ones_like(th2), th2)
    safe_th = torch.sqrt(safe_th2)
    th4 = th2 * th2
    r = torch.sin(0.5 * safe_th) / safe_th
    c2 = torch.where(small, 0.5 - th2 / 24.0 + th4 / 720.0, 2.0 * r * r)
    c3 = torch.where(
        small,
        1.0 / 6.0 - th2 / 120.0 + th4 / 5040.0,
        (safe_th - torch.sin(safe_th)) / (safe_th * safe_th2),
    )
    return _eye(X, 3) + c2[..., None, None] * X + c3[..., None, None] * (X @ X)


def _solve_vinv_col(X: Tensor, t: Tensor) -> Tensor:
    w = vee_so(X)
    th2 = (w * w).sum(dim=-1)
    st = _small_angle(X.dtype)
    small = th2 < (st * st)
    safe_th2 = torch.where(small, torch.ones_like(th2), th2)
    safe_th = torch.sqrt(safe_th2)
    half = 0.5 * safe_th
    s_half = torch.sin(half)
    safe_sh = torch.where(small | (s_half.abs() < 1e-12), torch.ones_like(s_half), s_half)
    eta_small = 1.0 / 12.0 + th2 / 720.0 + (th2 * th2) / 30240.0
    eta_gen = (1.0 - half * (torch.cos(half) / safe_sh)) / safe_th2
    eta = torch.where(small, eta_small, eta_gen)
    Vinv = _eye(X, 3) - 0.5 * X + eta[..., None, None] * (X @ X)
    return torch.einsum("...ij,...j->...i", Vinv, t)


def _exp_se_col(xi: Tensor) -> Tensor:
    X = xi[..., :3, :3]
    v = xi[..., :3, 3]
    R = exp_so(X)
    V = _left_jacobian(X)
    t = torch.einsum("...ij,...j->...i", V, v)
    return pad(R, t, br=1.0, convention="col")


def _log_sec_col(SE: Tensor, P: Tensor) -> Tensor:
    tol = 1e-4 if SE.dtype == torch.float32 else 1e-7
    st = _small_angle(SE.dtype)
    R = SE[..., :3, :3]
    t = SE[..., :3, 3]
    vp = P[..., :3, 3]
    Xc = log_soc(R, P[..., :3, :3])
    X0 = log_so(R)

    wc = vee_so(Xc)
    th_sq = (wc * wc).sum(dim=-1)
    is_small = th_sq < (st * st)
    safe_th = torch.sqrt(torch.where(is_small, torch.ones_like(th_sq), th_sq))
    s_half = torch.sin(0.5 * safe_th)
    is_sing = (~is_small) & (s_half.abs() < 1e-6)
    is_near = (~is_small) & (~is_sing) & (s_half.abs() < 1e-2)

    t_norm = torch.sqrt(torch.where((t * t).sum(dim=-1) > 0.0, (t * t).sum(dim=-1), torch.ones_like(th_sq)))
    scale_t = 1.0 + torch.where((t * t).sum(dim=-1) > 0.0, t_norm, torch.zeros_like(th_sq))

    v_cand = _solve_vinv_col(Xc, t)
    v_prin = _solve_vinv_col(X0, t)

    u = wc / safe_th[..., None]
    ut = (u * t).sum(dim=-1, keepdim=True)
    t_perp = t - ut * u
    tp_sq = (t_perp * t_perp).sum(dim=-1)
    compat = torch.sqrt(torch.where(tp_sq > 0.0, tp_sq, torch.ones_like(tp_sq))) * torch.where(tp_sq > 0.0, torch.ones_like(tp_sq), torch.zeros_like(tp_sq)) <= tol * scale_t
    uvp = (u * vp).sum(dim=-1, keepdim=True)
    v_sing = ut * u + (vp - uvp * u)

    xi_cand = pad(Xc, v_cand, br=0.0, convention="col")
    recon_sq = ((_exp_se_col(xi_cand) - SE) ** 2).sum(dim=(-2, -1))
    recon_err = torch.sqrt(torch.where(recon_sq > 0.0, recon_sq, torch.ones_like(recon_sq))) * torch.where(recon_sq > 0.0, torch.ones_like(recon_sq), torch.zeros_like(recon_sq))
    near_bad = is_near & (recon_err > tol * scale_t)

    use_sing_compat = is_sing & compat
    use_fallback = (is_sing & (~compat)) | near_bad

    X_out = torch.where(use_fallback[..., None, None], X0, Xc)
    v_out = torch.where(use_sing_compat[..., None], v_sing, torch.where(use_fallback[..., None], v_prin, v_cand))
    return pad(X_out, v_out, br=0.0, convention="col")


def exp_se(xi: Tensor, convention: Convention = "col") -> Tensor:
    conv = _check_conv(convention)
    if conv == "col":
        return _exp_se_col(xi)
    return _exp_se_col(xi.transpose(-1, -2)).transpose(-1, -2)


def log_sec(SE: Tensor, P: Tensor | None = None, convention: Convention = "col") -> Tensor:
    conv = _check_conv(convention)
    P_t = torch.zeros_like(SE) if P is None else P.expand_as(SE)
    if conv == "col":
        return _log_sec_col(SE, P_t)
    return _log_sec_col(SE.transpose(-1, -2), P_t.transpose(-1, -2)).transpose(-1, -2)


def log_se(SE: Tensor, convention: Convention = "col") -> Tensor:
    return log_sec(SE, P=None, convention=convention)


def _expm1_over_x(z: Tensor) -> Tensor:
    small = z.abs() < 1e-3
    safe_z = torch.where(small, torch.ones_like(z), z)
    tay = 1.0 + z * (0.5 + z * (1.0 / 6.0 + z * (1.0 / 24.0 + z / 120.0)))
    return torch.where(small, tay, torch.expm1(safe_z) / safe_z)


def exp_sym(M: Tensor) -> Tensor:
    """Differentiable spectral exp: Sym(3) -> Sym+(3) (safe at repeated & wide eigenvalues)."""
    Ms = _sym(M)
    e = torch.linalg.eigvalsh(Ms)
    e0, e1, e2 = e[..., 0], e[..., 1], e[..., 2]
    spread_thresh = 1.0 if M.dtype == torch.float32 else 2.0
    wide = (e2 - e0) > spread_thresh

    I = _eye(Ms, 3)
    A = Ms - e1[..., None, None] * I
    # Clamp unselected branch inputs so expm1(800) never produces inf*0=NaN in backward
    x = torch.where(wide, torch.zeros_like(e0), e0 - e1)
    y = torch.where(wide, torch.zeros_like(e2), e2 - e1)
    hx = _expm1_over_x(x)
    hy = _expm1_over_x(y)
    diff = y - x
    close = diff < 1e-3
    safe_diff = torch.where(close, torch.ones_like(diff), diff)
    c_ex = (hy - hx) / safe_diff
    b_ex = (y * hx - x * hy) / safe_diff
    xy = x * y
    xpy = x + y
    x2 = x * x
    y2 = y * y
    c_tay = 0.5 + xpy / 6.0 + (x2 + xy + y2) / 24.0 + xpy * (x2 + y2) / 120.0
    b_tay = 1.0 - xy / 6.0 - xy * xpy / 24.0 - xy * (x2 + xy + y2) / 120.0
    c = torch.where(close, c_tay, c_ex)
    b = torch.where(close, b_tay, b_ex)
    e1_safe = torch.where(wide, torch.zeros_like(e1), e1)
    ans = _sym(torch.exp(e1_safe)[..., None, None] * (I + b[..., None, None] * A + c[..., None, None] * (A @ A)))
    if bool(wide.any().item()):
        spec = _sym(torch.linalg.matrix_exp(Ms))
        ans = torch.where(wide[..., None, None], spec, ans)
    return ans


def log_sym(M: Tensor) -> Tensor:
    """Differentiable spectral log: Sym+(3) -> Sym(3) (safe at repeated & extreme eigenvalues)."""
    Ms = _sym(M)
    orig_dtype = Ms.dtype
    e = torch.linalg.eigvalsh(Ms)
    if bool((~torch.isfinite(e)).any().item()) or bool((e <= 0.0).any().item()):
        raise ValueError("log_sym requires symmetric positive definite 3x3 matrix/matrices.")
    e0, e1, e2 = e[..., 0], e[..., 1], e[..., 2]
    wide_f32 = (orig_dtype == torch.float32) & (e2 > 10.0 * e0)
    if bool(wide_f32.any().item()):
        return log_sym(Ms.to(torch.float64)).to(orig_dtype)

    log_e = torch.log(e)
    I = _eye(Ms, 3)
    B = Ms / e1[..., None, None] - I
    u = (e0 - e1) / e1
    v = (e2 - e1) / e1

    def _g(z: Tensor, dlog: Tensor) -> Tensor:
        small = z.abs() < 1e-3
        safe_z = torch.where(small, torch.ones_like(z), z)
        tay = 1.0 + z * (-0.5 + z * (1.0 / 3.0 + z * (-0.25 + z * 0.2)))
        return torch.where(small, tay, dlog / safe_z)

    gu = _g(u, log_e[..., 0] - log_e[..., 1])
    gv = _g(v, log_e[..., 2] - log_e[..., 1])
    diff = v - u
    close = diff < 1e-3
    safe_diff = torch.where(close, torch.ones_like(diff), diff)
    gamma_ex = (gv - gu) / safe_diff
    beta_ex = (v * gu - u * gv) / safe_diff
    uv = u * v
    upv = u + v
    u2 = u * u
    v2 = v * v
    gamma_tay = -0.5 + upv / 3.0 - (u2 + uv + v2) * 0.25 + upv * (u2 + v2) * 0.2
    # Correct alternating signs: beta = 1 - uv/3 + uv*(u+v)/4 - uv*(u^2+uv+v^2)/5
    beta_tay = 1.0 - uv / 3.0 + uv * upv * 0.25 - uv * (u2 + uv + v2) * 0.2
    gamma = torch.where(close, gamma_tay, gamma_ex)
    beta = torch.where(close, beta_tay, beta_ex)
    return _sym(log_e[..., 1, None, None] * I + beta[..., None, None] * B + gamma[..., None, None] * (B @ B))


def _scaled_higham_polar_col(A_s: Tensor, max_iter: int = 16) -> tuple[Tensor, Tensor]:
    """Differentiable eigenvector-free scaled Higham polar decomposition A_s = R @ S_s."""
    Curr = A_s
    for _ in range(max_iter):
        Ad = torch.linalg.inv(Curr).transpose(-1, -2)
        nad1 = Ad.abs().sum(dim=-2).max(dim=-1).values
        nadi = Ad.abs().sum(dim=-1).max(dim=-1).values
        na1 = Curr.abs().sum(dim=-2).max(dim=-1).values
        nai = Curr.abs().sum(dim=-1).max(dim=-1).values
        gamma = torch.sqrt(torch.sqrt((nad1 / na1) * (nadi / nai)))[..., None, None]
        Curr = 0.5 * gamma * Curr + (0.5 / gamma) * Ad
    R = Curr
    S_s = _sym(R.transpose(-1, -2) @ A_s)
    return S_s, R


def _parametrise_gl_col(A: Tensor) -> tuple[Tensor, Tensor]:
    orig_dtype = A.dtype
    rms = torch.linalg.norm(A, dim=(-2, -1)) / math.sqrt(3.0)
    if bool((~torch.isfinite(rms)).any().item()) or bool((rms <= 0.0).any().item()):
        raise ValueError("parametrise_gl requires finite positive-determinant matrices.")
    A_s = A / rms[..., None, None]
    if bool((torch.linalg.det(A_s) <= 0.0).any().item()):
        raise ValueError("parametrise_gl requires positive determinant matrices.")
    gram = _sym(A_s.transpose(-1, -2) @ A_s)
    gram_thresh = 1e-2 if orig_dtype == torch.float32 else 1e-6
    ev = torch.linalg.eigvalsh(gram)
    if bool((ev[..., 0] <= gram_thresh).any().item()):
        # Promote to float64 for Higham + log_sym stability without eigenvector degeneracy
        A_d = A_s.to(torch.float64)
        rms_d = rms.to(torch.float64)
        S_d, R_d = _scaled_higham_polar_col(A_d, max_iter=16)
        logS_d = log_sym(S_d) + torch.log(rms_d)[..., None, None] * _eye(S_d, 3)
        return logS_d.to(orig_dtype), R_d.to(orig_dtype)
    logS_s = 0.5 * log_sym(gram)
    R = A_s @ exp_sym(-logS_s)
    logS = logS_s + torch.log(rms)[..., None, None] * _eye(logS_s, 3)
    return logS, R


def parametrise_gl(A: Tensor, convention: Convention = "col") -> tuple[Tensor, Tensor]:
    conv = _check_conv(convention)
    if conv == "col":
        return _parametrise_gl_col(A)
    logS, R_col = _parametrise_gl_col(A.transpose(-1, -2))
    return logS, R_col.transpose(-1, -2)


def polar(A: Tensor, convention: Convention = "col") -> tuple[Tensor, Tensor]:
    logS, R = parametrise_gl(A, convention=convention)
    return exp_sym(logS), R


def parametrise_aff(
    M: Tensor,
    mode: Literal["sse", "srl"] = "sse",
    convention: Convention = "col",
    prev_log_se: Tensor | None = None,
    prev_log_r: Tensor | None = None,
) -> Tensor:
    conv = _check_conv(convention)
    if mode not in ("sse", "srl"):
        raise ValueError(f"mode must be 'sse' or 'srl', got {mode!r}")
    if conv == "row":
        pse = None if prev_log_se is None else prev_log_se.transpose(-1, -2)
        pr = None if prev_log_r is None else prev_log_r.transpose(-1, -2)
        v = parametrise_aff(M.transpose(-1, -2), mode=mode, convention="col", prev_log_se=pse, prev_log_r=pr)
        return torch.cat([v[..., :6], -v[..., 6:9], v[..., 9:12]], dim=-1)
    logS, R = _parametrise_gl_col(M[..., :3, :3])
    t = M[..., :3, 3]
    v_s = vee_sym(logS)
    if mode == "sse":
        SE = pad(R, t, br=1.0, convention="col")
        P_se = torch.zeros_like(SE) if prev_log_se is None else prev_log_se.expand_as(SE)
        lSE = _log_sec_col(SE, P_se)
        return torch.cat([v_s, vee_so(lSE[..., :3, :3]), lSE[..., :3, 3]], dim=-1)
    lR = log_soc(R, P=prev_log_r)
    return torch.cat([v_s, vee_so(lR), t], dim=-1)


def unparametrise_aff(vec12: Tensor, mode: Literal["sse", "srl"] = "sse", convention: Convention = "col") -> Tensor:
    conv = _check_conv(convention)
    if mode not in ("sse", "srl"):
        raise ValueError(f"mode must be 'sse' or 'srl', got {mode!r}")
    if vec12.shape[-1] != 12:
        raise ValueError(f"unparametrise_aff expects last dimension 12, got {vec12.shape[-1]}")
    if conv == "row":
        vc = torch.cat([vec12[..., :6], -vec12[..., 6:9], vec12[..., 9:12]], dim=-1)
        return unparametrise_aff(vc, mode=mode, convention="col").transpose(-1, -2)
    logS = hat_sym(vec12[..., :6])
    S = exp_sym(logS)
    X = hat_so(vec12[..., 6:9])
    vt = vec12[..., 9:12]
    if mode == "sse":
        SE = _exp_se_col(pad(X, vt, br=0.0, convention="col"))
        S4 = pad(S, torch.zeros_like(vt), br=1.0, convention="col")
        return SE @ S4
    R = exp_so(X)
    return pad(R @ S, vt, br=1.0, convention="col")


def _blend_aff_col(Ms: Tensor, weights: Tensor, mode: BlendMode, consistent_rotation: bool) -> Tensor:
    if Ms.shape[0] == 0:
        return torch.eye(4, dtype=Ms.dtype, device=Ms.device)
    if mode == "linear":
        acc = torch.einsum("n,nij->ij", weights, Ms)
        return acc + (1.0 - weights.sum()) * _eye(acc, 4)

    n = Ms.shape[0]
    if not consistent_rotation:
        vecs = parametrise_aff(Ms, mode=mode, convention="col")
        vec_b = torch.einsum("n,nk->k", weights, vecs)
        return unparametrise_aff(vec_b, mode=mode, convention="col")

    logSs, Rs = _parametrise_gl_col(Ms[..., :3, :3])
    ts = Ms[..., :3, 3]
    logS_b = torch.einsum("n,nij->ij", weights, logSs)
    if mode == "sse":
        prev = Ms.new_zeros((4, 4))
        logSE_b = Ms.new_zeros((4, 4))
        for i in range(n):
            SE_i = pad(Rs[i], ts[i], br=1.0, convention="col")
            lSE_i = _log_sec_col(SE_i, prev)
            prev = lSE_i
            logSE_b = logSE_b + weights[i] * lSE_i
        S4 = pad(exp_sym(logS_b), Ms.new_zeros((3,)), br=1.0, convention="col")
        return _exp_se_col(logSE_b) @ S4
    if mode == "srl":
        prev_r = Ms.new_zeros((3, 3))
        logR_b = Ms.new_zeros((3, 3))
        t_b = torch.einsum("n,ni->i", weights, ts)
        for i in range(n):
            lR_i = log_soc(Rs[i], prev_r)
            prev_r = lR_i
            logR_b = logR_b + weights[i] * lR_i
        return pad(exp_so(logR_b) @ exp_sym(logS_b), t_b, br=1.0, convention="col")
    raise ValueError(f"Unsupported torch blend mode: {mode!r}")


def blend_aff(
    Ms: Tensor,
    weights: Tensor,
    mode: BlendMode = "sse",
    convention: Convention = "col",
    consistent_rotation: bool = True,
) -> Tensor:
    """Blend N affine matrices `(N, 4, 4)` with weights `(N,)` (differentiable)."""
    conv = _check_conv(convention)
    if Ms.ndim != 3 or Ms.shape[1:] != (4, 4):
        raise ValueError(f"blend_aff expects shape (N, 4, 4), got {tuple(Ms.shape)}")
    if weights.ndim != 1 or weights.shape[0] != Ms.shape[0]:
        raise ValueError("Number of matrices and weights must match.")
    if conv == "col":
        return _blend_aff_col(Ms, weights, mode, consistent_rotation)
    return _blend_aff_col(Ms.transpose(-1, -2), weights, mode, consistent_rotation).transpose(-1, -2)


def lerp_aff(
    M0: Tensor,
    M1: Tensor,
    t: float | Tensor,
    mode: BlendMode = "sse",
    convention: Convention = "col",
    consistent_rotation: bool = True,
) -> Tensor:
    """2-pose interpolation between M0 and M1 (supports batched endpoints `(..., 4, 4)`)."""
    t_tensor = torch.as_tensor(t, dtype=M0.dtype, device=M0.device)
    weights = torch.stack([1.0 - t_tensor, t_tensor])
    if M0.ndim == 2 and M1.ndim == 2:
        return blend_aff(torch.stack([M0, M1], dim=0), weights, mode=mode, convention=convention, consistent_rotation=consistent_rotation)
    b0, b1 = torch.broadcast_tensors(M0, M1)
    flat0 = b0.reshape(-1, 4, 4)
    flat1 = b1.reshape(-1, 4, 4)
    out = torch.stack(
        [
            blend_aff(torch.stack([flat0[i], flat1[i]], dim=0), weights, mode=mode, convention=convention, consistent_rotation=consistent_rotation)
            for i in range(flat0.shape[0])
        ],
        dim=0,
    )
    return out.reshape(b0.shape)
