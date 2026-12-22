"""Differentiable, zero-sync PyTorch GPU backend for AffineLib.

All core operations preserve tensor dtype (float32 / float64) and device
(cpu / cuda / mps), avoid cuSOLVER (`eigvalsh`, `matrix_exp`, `inv`) via
closed-form 3x3 spectral and cofactor-Higham kernels, avoid host-device
stream synchronizations (`.item()`) on GPU by default, support TorchScript
fusion and `torch.compile`, and delegate row-vector convention by exact
transpose to the canonical column-vector path.
"""
from __future__ import annotations

import math
from typing import Literal

import torch
from torch import Tensor

Convention = Literal["col", "row"]
BlendMode = Literal["sse", "srl", "frechet_srl", "quat_linear", "linear"]

__all__ = [
    "pad",
    "linear_part",
    "trans_part",
    "transform_points",
    "hat_so",
    "vee_so",
    "hat_sym",
    "vee_sym",
    "exp_so",
    "log_so",
    "log_soc",
    "exp_se",
    "log_se",
    "log_sec",
    "exp_sym",
    "log_sym",
    "polar",
    "parametrise_gl",
    "parametrise_aff",
    "unparametrise_aff",
    "parametrise_handles",
    "frechet_so",
    "frechet_sym",
    "blend_quat",
    "blend_mat",
    "blend_mat_lin",
    "blend_aff",
    "lerp_aff",
    "deform_points",
]

_SQRT2 = math.sqrt(2.0)
_INV_SQRT2 = 1.0 / math.sqrt(2.0)
_TWO_PI = 2.0 * math.pi


def _is_compiling() -> bool:
    return hasattr(torch, "compiler") and torch.compiler.is_compiling()


def _maybe_jit_script(fn):
    script = getattr(torch.jit, "script", None)
    return script(fn) if callable(script) else fn


def _should_check_valid(x: Tensor, check_valid: bool | None) -> bool:
    """Return True if eager host-side domain checks (`.item()`) should run.

    Defaults to True on CPU and False on accelerator devices (CUDA/MPS/XPU)
    so GPU execution never incurs host-device stream synchronizations unless
    explicitly requested with `check_valid=True`.
    """
    is_scripting = getattr(torch.jit, "is_scripting", None)
    if (callable(is_scripting) and is_scripting()) or _is_compiling():
        return False
    if x.device.type == "cuda" and torch.cuda.is_current_stream_capturing():
        return False
    if check_valid is not None:
        return bool(check_valid)
    return x.device.type == "cpu"


def _check_conv(convention: str) -> Convention:
    if convention not in ("col", "row"):
        raise ValueError(f"convention must be 'col' or 'row', got {convention!r}")
    return convention  # type: ignore[return-value]


def _sym(M: Tensor) -> Tensor:
    return 0.5 * (M + M.transpose(-1, -2))


def _skew(M: Tensor) -> Tensor:
    return 0.5 * (M - M.transpose(-1, -2))


def _eye(M: Tensor, n: int) -> Tensor:
    return torch.eye(n, dtype=M.dtype, device=M.device).expand(*M.shape[:-2], n, n)


def _small_angle(dtype: torch.dtype) -> float:
    return 1e-3 if dtype == torch.float64 else 1e-2


def _check_fp_dtype(x: Tensor) -> torch.dtype:
    """Return compute dtype (upcasting float16/bfloat16 to float32)."""
    if x.dtype in (torch.float32, torch.float64):
        return x.dtype
    if x.dtype in (torch.float16, torch.bfloat16):
        return torch.float32
    raise TypeError(f"Expected floating-point tensor (float32, float64, float16, or bfloat16), got {x.dtype}")


def _round_ties_zero(x: Tensor) -> Tensor:
    """Deterministic round half-integers toward zero (detached integer branch index)."""
    ax = x.abs()
    tie_tol = 1e-12
    k = torch.where(
        ax <= 0.5 + tie_tol,
        torch.zeros_like(ax),
        torch.clamp(torch.ceil(ax - 0.5 - tie_tol), min=0.0),
    )
    return torch.where(x < 0.0, -k, k).detach()


def _det3(M: Tensor) -> Tensor:
    c0, c1, c2 = M[..., :, 0], M[..., :, 1], M[..., :, 2]
    return (c0 * torch.linalg.cross(c1, c2, dim=-1)).sum(dim=-1)


def _det3_sym(M: Tensor) -> Tensor:
    m00, m01, m02 = M[..., 0, 0], M[..., 0, 1], M[..., 0, 2]
    m11, m12, m22 = M[..., 1, 1], M[..., 1, 2], M[..., 2, 2]
    return (
        m00 * (m11 * m22 - m12 * m12)
        - m01 * (m01 * m22 - m12 * m02)
        + m02 * (m01 * m12 - m11 * m02)
    )


def _pack_sym3(s00: Tensor, s11: Tensor, s22: Tensor, s01: Tensor, s02: Tensor, s12: Tensor) -> Tensor:
    r0 = torch.stack([s00, s01, s02], dim=-1)
    r1 = torch.stack([s01, s11, s12], dim=-1)
    r2 = torch.stack([s02, s12, s22], dim=-1)
    return torch.stack([r0, r1, r2], dim=-2)


# ---------------------------------------------------------------------------
# Basic Affine Matrix Helpers
# ---------------------------------------------------------------------------

def pad(m: Tensor, t: Tensor, br: float = 1.0, convention: Convention = "col") -> Tensor:
    conv = _check_conv(convention)
    batch = torch.broadcast_shapes(m.shape[:-2], t.shape[:-1])
    m_b = m.expand(*batch, 3, 3)
    t_b = t.expand(*batch, 3)
    z3 = m.new_zeros(*batch, 3)
    br_t = m.new_full((*batch, 1), br)
    if conv == "col":
        top = torch.cat([m_b, t_b[..., None]], dim=-1)
        bottom = torch.cat([z3, br_t], dim=-1)[..., None, :]
    else:
        top = torch.cat([m_b, z3[..., None]], dim=-1)
        bottom = torch.cat([t_b, br_t], dim=-1)[..., None, :]
    return torch.cat([top, bottom], dim=-2)


def linear_part(M: Tensor) -> Tensor:
    """Extract 3x3 linear block from 4x4 affine matrix."""
    return M[..., :3, :3]


def trans_part(M: Tensor, convention: Convention = "col") -> Tensor:
    """Extract 3D translation vector from 4x4 affine matrix."""
    conv = _check_conv(convention)
    return M[..., :3, 3] if conv == "col" else M[..., 3, :3]


def transform_points(M: Tensor, points: Tensor, convention: Convention = "col") -> Tensor:
    """Apply 4x4 affine matrix M to 3D point(s) with shape (..., 3)."""
    conv = _check_conv(convention)
    A = M[..., :3, :3]
    t = M[..., :3, 3] if conv == "col" else M[..., 3, :3]
    if conv == "col":
        return torch.einsum("...ij,...j->...i", A, points) + t
    return torch.einsum("...i,...ij->...j", points, A) + t


# ---------------------------------------------------------------------------
# Lie Algebra Packing / Unpacking
# ---------------------------------------------------------------------------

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
    s00, s11, s22 = v[..., 0], v[..., 1], v[..., 2]
    s01, s02, s12 = _INV_SQRT2 * v[..., 3], _INV_SQRT2 * v[..., 4], _INV_SQRT2 * v[..., 5]
    return _pack_sym3(s00, s11, s22, s01, s02, s12)


# ---------------------------------------------------------------------------
# SO(3) / so(3) and SE(3) / se(3)
# ---------------------------------------------------------------------------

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
    theta = torch.where(
        zero_s,
        torch.where(cos_th >= 0.0, torch.zeros_like(s_sq), torch.full_like(s_sq, math.pi)),
        theta_gen,
    )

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

    t_sq = (t * t).sum(dim=-1)
    t_pos = t_sq > 0.0
    t_norm = torch.sqrt(torch.where(t_pos, t_sq, torch.ones_like(th_sq)))
    scale_t = 1.0 + torch.where(t_pos, t_norm, torch.zeros_like(th_sq))

    v_cand = _solve_vinv_col(Xc, t)
    v_prin = _solve_vinv_col(X0, t)

    u = wc / safe_th[..., None]
    ut = (u * t).sum(dim=-1, keepdim=True)
    t_perp = t - ut * u
    tp_sq = (t_perp * t_perp).sum(dim=-1)
    tp_pos = tp_sq > 0.0
    tp_norm = torch.sqrt(torch.where(tp_pos, tp_sq, torch.ones_like(tp_sq))) * torch.where(
        tp_pos, torch.ones_like(tp_sq), torch.zeros_like(tp_sq)
    )
    compat = tp_norm <= tol * scale_t
    uvp = (u * vp).sum(dim=-1, keepdim=True)
    v_sing = ut * u + (vp - uvp * u)

    xi_cand = pad(Xc, v_cand, br=0.0, convention="col")
    recon_sq = ((_exp_se_col(xi_cand) - SE) ** 2).sum(dim=(-2, -1))
    r_pos = recon_sq > 0.0
    recon_err = torch.sqrt(torch.where(r_pos, recon_sq, torch.ones_like(recon_sq))) * torch.where(
        r_pos, torch.ones_like(recon_sq), torch.zeros_like(recon_sq)
    )
    near_bad = is_near & (recon_err > tol * scale_t)

    use_sing_compat = is_sing & compat
    use_fallback = (is_sing & (~compat)) | near_bad

    X_out = torch.where(use_fallback[..., None, None], X0, Xc)
    v_out = torch.where(
        use_sing_compat[..., None],
        v_sing,
        torch.where(use_fallback[..., None], v_prin, v_cand),
    )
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


# ---------------------------------------------------------------------------
# Closed-Form, Zero-Sync 3x3 Symmetric Matrix Exp / Log (TorchScript Fused)
# ---------------------------------------------------------------------------

def _eig3_iso_pair_impl(
    m00: Tensor,
    m11: Tensor,
    m22: Tensor,
    m01: Tensor,
    m02: Tensor,
    m12: Tensor,
    is_f32: bool,
) -> tuple[Tensor, Tensor, Tensor, Tensor, Tensor]:
    """Smooth closed-form 3x3 symmetric spectrum parameterized as (q, p2, e_bar, delta2, e_iso).

    Eigenvalues are {e_bar - sqrt(delta2), e_bar + sqrt(delta2), e_iso}, with
    (e_iso - e_bar)^2 - delta2 >= 6 * p2 everywhere, avoiding double-root
    branch singularities in `acos` backward.
    """
    q = (m00 + m11 + m22) / 3.0
    b00, b11, b22 = m00 - q, m11 - q, m22 - q
    p2 = (b00 * b00 + b11 * b11 + b22 * b22 + 2.0 * (m01 * m01 + m02 * m02 + m12 * m12)) / 6.0

    tiny = 1.1754944e-38 if is_f32 else 2.2250738585072014e-308
    iso = p2 <= tiny
    safe_p2 = torch.where(iso, torch.ones_like(p2), p2)
    safe_p = torch.sqrt(safe_p2)
    p = torch.where(iso, torch.zeros_like(safe_p), safe_p)
    inv_p = 1.0 / safe_p

    c00, c11, c22 = b00 * inv_p, b11 * inv_p, b22 * inv_p
    c01, c02, c12 = m01 * inv_p, m02 * inv_p, m12 * inv_p
    detC = (
        c00 * (c11 * c22 - c12 * c12)
        - c01 * (c01 * c22 - c12 * c02)
        + c02 * (c01 * c12 - c11 * c02)
    )
    r = 0.5 * detC
    s = torch.where(r >= 0.0, torch.ones_like(r), -torch.ones_like(r))
    ar = r * s
    dr = 1.0 - ar
    nd = dr < (1e-2 if is_f32 else 1e-3)
    safe_ar = torch.where(nd, torch.zeros_like(ar), torch.clamp(ar, -0.9995, 0.9995))
    cos_gen = torch.cos(torch.acos(safe_ar) / 3.0)
    u_tay = dr * (1.0 / 9.0 + dr * (4.0 / 243.0 + dr * (28.0 / 6561.0 + dr * (80.0 / 59049.0))))
    c_phi = torch.where(nd, 1.0 - u_tay, cos_gen)
    s2_phi = torch.clamp(torch.where(nd, u_tay * (2.0 - u_tay), 1.0 - cos_gen * cos_gen), min=0.0)

    e_iso = q + 2.0 * s * p * c_phi
    e_bar = q - s * p * c_phi
    delta2 = 3.0 * p2 * s2_phi
    return q, p2, e_bar, delta2, e_iso


def _sym_exp_6_impl(
    a00: Tensor,
    a11: Tensor,
    a22: Tensor,
    a01: Tensor,
    a02: Tensor,
    a12: Tensor,
    is_f32: bool,
) -> tuple[Tensor, Tensor, Tensor, Tensor, Tensor, Tensor]:
    """Register-level scaling-and-squaring Cayley-Hamilton exp: Sym(3) -> Sym+(3)."""
    q0 = (a00 + a11 + a22) / 3.0
    d0, d1, d2 = a00 - q0, a11 - q0, a22 - q0
    bnorm2 = d0 * d0 + d1 * d1 + d2 * d2 + 2.0 * (a01 * a01 + a02 * a02 + a12 * a12)
    max_k = 6.0 if is_f32 else 9.0
    k = torch.clamp(torch.ceil(0.5 * torch.log2(torch.clamp(bnorm2, min=1.0))), min=0.0, max=max_k).detach()
    sc = torch.pow(2.0, -k)

    m00, m11, m22 = a00 * sc, a11 * sc, a22 * sc
    m01, m02, m12 = a01 * sc, a02 * sc, a12 * sc

    q, p2, e_bar, delta2, e_iso = _eig3_iso_pair_impl(m00, m11, m22, m01, m02, m12, is_f32)
    near_iso = p2 < (1e-4 if is_f32 else 1e-6)
    max_exp = 80.0 if is_f32 else 700.0

    # Near-isotropic branch: traceless 3x3 Cayley-Hamilton degree-4 Taylor
    b00, b11, b22 = m00 - q, m11 - q, m22 - q
    q2_00 = b00 * b00 + m01 * m01 + m02 * m02
    q2_11 = m01 * m01 + b11 * b11 + m12 * m12
    q2_22 = m02 * m02 + m12 * m12 + b22 * b22
    q2_01 = b00 * m01 + m01 * b11 + m02 * m12
    q2_02 = b00 * m02 + m01 * m12 + m02 * b22
    q2_12 = m01 * m02 + b11 * m12 + m12 * b22
    detBq = (
        b00 * (b11 * b22 - m12 * m12)
        - m01 * (m01 * b22 - m12 * m02)
        + m02 * (m01 * m12 - b11 * m02)
    )
    eq = torch.exp(torch.clamp(q, min=-max_exp, max=max_exp))
    c_i0 = 1.0 + detBq / 6.0
    c_i1 = 1.0 + 0.5 * p2 + detBq / 24.0
    c_i2 = 0.5 + 0.125 * p2
    iso00 = eq * (c_i0 + c_i1 * b00 + c_i2 * q2_00)
    iso11 = eq * (c_i0 + c_i1 * b11 + c_i2 * q2_11)
    iso22 = eq * (c_i0 + c_i1 * b22 + c_i2 * q2_22)
    iso01 = eq * (c_i1 * m01 + c_i2 * q2_01)
    iso02 = eq * (c_i1 * m02 + c_i2 * q2_02)
    iso12 = eq * (c_i1 * m12 + c_i2 * q2_12)

    # General + double-root branch
    z = e_iso - e_bar
    d2_s = torch.where(near_iso, torch.zeros_like(delta2), torch.clamp(delta2, min=0.0, max=25.0))
    z_s = torch.where(near_iso, torch.ones_like(z), torch.clamp(z, min=-20.0, max=20.0))
    ebar_s = torch.where(near_iso, torch.zeros_like(e_bar), torch.clamp(e_bar, min=-max_exp, max=max_exp))

    small_d = d2_s < 1e-5
    safe_d = torch.sqrt(torch.where(small_d, torch.ones_like(d2_s), d2_s))
    E_val = torch.where(
        small_d,
        1.0 + d2_s * (0.5 + d2_s * (1.0 / 24.0 + d2_s / 720.0)),
        torch.cosh(safe_d),
    )
    O_val = torch.where(
        small_d,
        1.0 + d2_s * (1.0 / 6.0 + d2_s * (1.0 / 120.0 + d2_s / 5040.0)),
        torch.sinh(safe_d) / safe_d,
    )

    denom = z_s * z_s - d2_s
    safe_denom = torch.where(near_iso, torch.ones_like(denom), denom)
    gamma = (torch.exp(z_s) - E_val - z_s * O_val) / safe_denom
    beta = O_val
    alpha = E_val - gamma * d2_s
    eeb = torch.exp(ebar_s)

    u00, u11, u22 = m00 - e_bar, m11 - e_bar, m22 - e_bar
    u2_00 = u00 * u00 + m01 * m01 + m02 * m02
    u2_11 = m01 * m01 + u11 * u11 + m12 * m12
    u2_22 = m02 * m02 + m12 * m12 + u22 * u22
    u2_01 = u00 * m01 + m01 * u11 + m02 * m12
    u2_02 = u00 * m02 + m01 * m12 + m02 * u22
    u2_12 = m01 * m02 + u11 * m12 + m12 * u22

    s00 = torch.where(near_iso, iso00, eeb * (alpha + beta * u00 + gamma * u2_00))
    s11 = torch.where(near_iso, iso11, eeb * (alpha + beta * u11 + gamma * u2_11))
    s22 = torch.where(near_iso, iso22, eeb * (alpha + beta * u22 + gamma * u2_22))
    s01 = torch.where(near_iso, iso01, eeb * (beta * m01 + gamma * u2_01))
    s02 = torch.where(near_iso, iso02, eeb * (beta * m02 + gamma * u2_02))
    s12 = torch.where(near_iso, iso12, eeb * (beta * m12 + gamma * u2_12))

    # Fixed unrolled per-element squaring steps (no host sync)
    n_steps = 6 if is_f32 else 9
    for step in range(n_steps):
        act = k > float(step)
        n00 = s00 * s00 + s01 * s01 + s02 * s02
        n11 = s01 * s01 + s11 * s11 + s12 * s12
        n22 = s02 * s02 + s12 * s12 + s22 * s22
        n01 = s00 * s01 + s01 * s11 + s02 * s12
        n02 = s00 * s02 + s01 * s12 + s02 * s22
        n12 = s01 * s02 + s11 * s12 + s12 * s22
        s00 = torch.where(act, n00, s00)
        s11 = torch.where(act, n11, s11)
        s22 = torch.where(act, n22, s22)
        s01 = torch.where(act, n01, s01)
        s02 = torch.where(act, n02, s02)
        s12 = torch.where(act, n12, s12)
    return s00, s11, s22, s01, s02, s12


def _sym_log_6_impl(
    a00: Tensor,
    a11: Tensor,
    a22: Tensor,
    a01: Tensor,
    a02: Tensor,
    a12: Tensor,
    is_f32: bool,
) -> tuple[Tensor, Tensor, Tensor, Tensor, Tensor, Tensor]:
    """Register-level Cayley-Hamilton log: Sym+(3) -> Sym(3), native dtype, zero host sync."""
    finite = (
        torch.isfinite(a00)
        & torch.isfinite(a11)
        & torch.isfinite(a22)
        & torch.isfinite(a01)
        & torch.isfinite(a02)
        & torch.isfinite(a12)
    )
    # Trace-normalize BEFORE Sylvester leading-minor SPD check so valid tiny/huge scales
    # (e.g. 1e-16*I in f32, 1e-110*I or 1e110*I in f64) never underflow or overflow d3.
    tr3 = (a00 + a11 + a22) / 3.0
    tr_ok = finite & torch.isfinite(tr3) & (tr3 > 0.0)
    safe_tr3 = torch.where(tr_ok, tr3, torch.ones_like(tr3))
    inv_tr3 = 1.0 / safe_tr3
    m00, m11, m22 = a00 * inv_tr3, a11 * inv_tr3, a22 * inv_tr3
    m01, m02, m12 = a01 * inv_tr3, a02 * inv_tr3, a12 * inv_tr3

    d1 = m00
    d2_m = m00 * m11 - m01 * m01
    det_mt = (
        m00 * (m11 * m22 - m12 * m12)
        - m01 * (m01 * m22 - m12 * m02)
        + m02 * (m01 * m12 - m11 * m02)
    )
    valid = tr_ok & (d1 > 0.0) & (d2_m > 0.0) & torch.isfinite(det_mt) & (det_mt > 0.0)

    _, p2, e_bar, delta2, e_iso = _eig3_iso_pair_impl(m00, m11, m22, m01, m02, m12, is_f32)
    iso_tol = 1e-4 if is_f32 else 1e-6
    near_iso = p2 < iso_tol

    # Near-isotropic branch: degree-4 Taylor for log(I + B) with traceless B = Mt - I
    b00, b11, b22 = m00 - 1.0, m11 - 1.0, m22 - 1.0
    b2_00 = b00 * b00 + m01 * m01 + m02 * m02
    b2_11 = m01 * m01 + b11 * b11 + m12 * m12
    b2_22 = m02 * m02 + m12 * m12 + b22 * b22
    b2_01 = b00 * m01 + m01 * b11 + m02 * m12
    b2_02 = b00 * m02 + m01 * m12 + m02 * b22
    b2_12 = m01 * m02 + b11 * m12 + m12 * b22
    detB = (
        b00 * (b11 * b22 - m12 * m12)
        - m01 * (m01 * b22 - m12 * m02)
        + m02 * (m01 * m12 - b11 * m02)
    )
    # B^3 = 3*p2*B + detB*I, B^4 = 3*p2*B^2 + detB*B
    cl0 = detB / 3.0
    cl1 = 1.0 + p2 - 0.25 * detB
    cl2 = -0.5 - 0.75 * p2
    iso00 = cl0 + cl1 * b00 + cl2 * b2_00
    iso11 = cl0 + cl1 * b11 + cl2 * b2_11
    iso22 = cl0 + cl1 * b22 + cl2 * b2_22
    iso01 = cl1 * m01 + cl2 * b2_01
    iso02 = cl1 * m02 + cl2 * b2_02
    iso12 = cl1 * m12 + cl2 * b2_12

    # Tiny-eigenvalue rescue using invariants of trace-normalized Mt
    c2_mt = (m00 * m11 - m01 * m01) + (m11 * m22 - m12 * m12) + (m00 * m22 - m02 * m02)
    has_tiny = (~near_iso) & (det_mt <= 2e-2)

    # Case A: single tiny isolated root (r < 0, e_iso < e_bar)
    pair_prod = e_bar * e_bar - delta2
    single_tiny = has_tiny & (c2_mt > 1e-2) & (e_iso < e_bar)
    safe_pp = torch.where(single_tiny & (pair_prod > 1e-12), pair_prod, torch.ones_like(pair_prod))
    e_iso_resc = torch.where(single_tiny, det_mt / safe_pp, e_iso)

    # Case B: two tiny roots in the pair (e_iso is the large root, c2_mt <= 1e-2)
    # Exact identity: c2 = lam1*lam2 + e_iso*(lam1 + lam2), where lam1*lam2 = det_mt / e_iso.
    two_tiny = has_tiny & (c2_mt <= 1e-2) & (e_iso > 1.0)
    safe_eiso_2t = torch.where(two_tiny, e_iso, torch.ones_like(e_iso))
    prod_2t = det_mt / safe_eiso_2t
    eb_2t = 0.5 * (c2_mt - prod_2t) / safe_eiso_2t
    d2_2t = torch.clamp(eb_2t * eb_2t - prod_2t, min=0.0)
    use_lin_2t = two_tiny & (d2_2t <= (1e-10 if is_f32 else 1e-24))

    eb = torch.where(two_tiny, eb_2t, e_bar)
    d2 = torch.where(two_tiny, d2_2t, delta2)
    ei = e_iso_resc

    fmin = 1.1754944e-38 if is_f32 else 2.2250738585072014e-308
    safe_eb = torch.where(near_iso | (eb <= fmin), torch.ones_like(eb), eb)
    safe_ei = torch.where(near_iso | (ei <= fmin), torch.ones_like(ei), ei)

    # Cancellation-free 1 - w^2 = (lam_pair1 * lam_pair2) / eb^2 when a tiny root sits in the pair
    # (covers BOTH two_tiny and single-tiny with r >= 0 where e_iso > e_bar!).
    use_omw2 = has_tiny & (e_iso > e_bar) & (~near_iso) & (~use_lin_2t)
    safe_ei_p = torch.where(use_omw2 & (e_iso > fmin), e_iso, torch.ones_like(e_iso))
    omw2_tiny = (det_mt / safe_ei_p) / (safe_eb * safe_eb)
    safe_omw2 = torch.where(use_omw2 & (omw2_tiny > fmin), omw2_tiny, torch.ones_like(omw2_tiny))
    w2_tiny = torch.clamp(1.0 - safe_omw2, min=0.0)

    eps_w = 1e-6 if is_f32 else 1e-15
    w2_std = torch.clamp(torch.where(near_iso, torch.zeros_like(d2), d2 / (safe_eb * safe_eb)), min=0.0, max=1.0 - eps_w)
    E_shift = torch.where(use_omw2, 0.5 * torch.log(safe_omw2), 0.5 * torch.log1p(-w2_std))

    small_w2_tol = 1e-3 if is_f32 else 1e-5
    small_w2_std = w2_std < small_w2_tol
    small_w2_tiny = w2_tiny < small_w2_tol
    safe_w_std = torch.sqrt(torch.where(small_w2_std, torch.full_like(w2_std, 0.25), w2_std))
    safe_w_tiny = torch.sqrt(torch.where(small_w2_tiny, torch.full_like(w2_tiny, 0.25), w2_tiny))
    atanh_over_w_std = torch.where(
        small_w2_std,
        1.0 + w2_std * (1.0 / 3.0 + w2_std * (0.2 + w2_std / 7.0)),
        0.5 * (torch.log1p(safe_w_std) - torch.log1p(-safe_w_std)) / safe_w_std,
    )
    atanh_over_w_tiny = torch.where(
        small_w2_tiny,
        1.0 + w2_tiny * (1.0 / 3.0 + w2_tiny * (0.2 + w2_tiny / 7.0)),
        (torch.log1p(safe_w_tiny) - 0.5 * torch.log(safe_omw2)) / safe_w_tiny,
    )
    O_val = torch.where(use_omw2, atanh_over_w_tiny, atanh_over_w_std) / safe_eb

    z = safe_ei - safe_eb
    denom = z * z - torch.where(near_iso, torch.zeros_like(d2), d2)
    safe_denom = torch.where(near_iso | (denom.abs() <= fmin), torch.ones_like(denom), denom)
    log_ei = torch.log(safe_ei)
    log_eb = torch.log(safe_eb)
    fz_shift = log_ei - log_eb
    gamma = (fz_shift - E_shift - z * O_val) / safe_denom
    beta = O_val
    alpha = log_eb + E_shift - gamma * d2

    u00, u11, u22 = m00 - eb, m11 - eb, m22 - eb
    u2_00 = u00 * u00 + m01 * m01 + m02 * m02
    u2_11 = m01 * m01 + u11 * u11 + m12 * m12
    u2_22 = m02 * m02 + m12 * m12 + u22 * u22
    u2_01 = u00 * m01 + m01 * u11 + m02 * m12
    u2_02 = u00 * m02 + m01 * m12 + m02 * u22
    u2_12 = m01 * m02 + u11 * m12 + m12 * u22

    g00 = alpha + beta * u00 + gamma * u2_00
    g11 = alpha + beta * u11 + gamma * u2_11
    g22 = alpha + beta * u22 + gamma * u2_22
    g01 = beta * m01 + gamma * u2_01
    g02 = beta * m02 + gamma * u2_02
    g12 = beta * m12 + gamma * u2_12

    # Cancellation-free linear Lagrange interpolant for two nearly-equal tiny roots
    safe_z = torch.where(use_lin_2t & (z.abs() > fmin), z, torch.ones_like(z))
    slope = fz_shift / safe_z
    l00 = log_ei + slope * (m00 - safe_ei)
    l11 = log_ei + slope * (m11 - safe_ei)
    l22 = log_ei + slope * (m22 - safe_ei)
    l01 = slope * m01
    l02 = slope * m02
    l12 = slope * m12

    o00 = torch.where(near_iso, iso00, torch.where(use_lin_2t, l00, g00))
    o11 = torch.where(near_iso, iso11, torch.where(use_lin_2t, l11, g11))
    o22 = torch.where(near_iso, iso22, torch.where(use_lin_2t, l22, g22))
    o01 = torch.where(near_iso, iso01, torch.where(use_lin_2t, l01, g01))
    o02 = torch.where(near_iso, iso02, torch.where(use_lin_2t, l02, g02))
    o12 = torch.where(near_iso, iso12, torch.where(use_lin_2t, l12, g12))

    ltr = torch.log(safe_tr3)
    o00 = o00 + ltr
    o11 = o11 + ltr
    o22 = o22 + ltr

    nan = torch.full_like(o00, float("nan"))
    o00 = torch.where(valid, o00, nan)
    o11 = torch.where(valid, o11, nan)
    o22 = torch.where(valid, o22, nan)
    o01 = torch.where(valid, o01, nan)
    o02 = torch.where(valid, o02, nan)
    o12 = torch.where(valid, o12, nan)
    return o00, o11, o22, o01, o02, o12


_sym_exp_6_jit = _maybe_jit_script(_sym_exp_6_impl)
_sym_log_6_jit = _maybe_jit_script(_sym_log_6_impl)


def _sym_exp_6(
    a00: Tensor, a11: Tensor, a22: Tensor, a01: Tensor, a02: Tensor, a12: Tensor, is_f32: bool
) -> tuple[Tensor, Tensor, Tensor, Tensor, Tensor, Tensor]:
    if _is_compiling():
        return _sym_exp_6_impl(a00, a11, a22, a01, a02, a12, is_f32)
    return _sym_exp_6_jit(a00, a11, a22, a01, a02, a12, is_f32)


def _sym_log_6(
    a00: Tensor, a11: Tensor, a22: Tensor, a01: Tensor, a02: Tensor, a12: Tensor, is_f32: bool
) -> tuple[Tensor, Tensor, Tensor, Tensor, Tensor, Tensor]:
    if _is_compiling():
        return _sym_log_6_impl(a00, a11, a22, a01, a02, a12, is_f32)
    return _sym_log_6_jit(a00, a11, a22, a01, a02, a12, is_f32)


def exp_sym(M: Tensor) -> Tensor:
    """Differentiable zero-sync spectral exp: Sym(3) -> Sym+(3)."""
    orig_dtype = M.dtype
    comp_dtype = _check_fp_dtype(M)
    Ms = _sym(M.to(comp_dtype) if comp_dtype != orig_dtype else M)
    is_f32 = comp_dtype == torch.float32
    s00, s11, s22, s01, s02, s12 = _sym_exp_6(
        Ms[..., 0, 0], Ms[..., 1, 1], Ms[..., 2, 2],
        Ms[..., 0, 1], Ms[..., 0, 2], Ms[..., 1, 2],
        is_f32,
    )
    out = _pack_sym3(s00, s11, s22, s01, s02, s12)
    return out.to(orig_dtype) if comp_dtype != orig_dtype else out


def log_sym(M: Tensor, *, check_valid: bool | None = None) -> Tensor:
    """Differentiable zero-sync spectral log: Sym+(3) -> Sym(3).

    Raises `ValueError` for non-SPD inputs when `check_valid` is True (or None on CPU).
    On accelerator devices with default `check_valid=None`, avoids host syncs and masks
    invalid entries to NaN.
    """
    orig_dtype = M.dtype
    comp_dtype = _check_fp_dtype(M)
    Ms = _sym(M.to(comp_dtype) if comp_dtype != orig_dtype else M)
    if _should_check_valid(Ms, check_valid):
        finite = torch.isfinite(Ms).all(dim=(-2, -1))
        tr3 = (Ms[..., 0, 0] + Ms[..., 1, 1] + Ms[..., 2, 2]) / 3.0
        tr_ok = finite & torch.isfinite(tr3) & (tr3 > 0.0)
        safe_tr3 = torch.where(tr_ok, tr3, torch.ones_like(tr3))
        Mt = Ms / safe_tr3[..., None, None]
        d1 = Mt[..., 0, 0]
        d2 = d1 * Mt[..., 1, 1] - Mt[..., 0, 1] * Mt[..., 0, 1]
        d3 = _det3_sym(Mt)
        valid = tr_ok & (d1 > 0.0) & (d2 > 0.0) & torch.isfinite(d3) & (d3 > 0.0)
        if bool((~valid).any().item()):
            raise ValueError("log_sym requires symmetric positive definite 3x3 matrix/matrices.")
    is_f32 = comp_dtype == torch.float32
    o00, o11, o22, o01, o02, o12 = _sym_log_6(
        Ms[..., 0, 0], Ms[..., 1, 1], Ms[..., 2, 2],
        Ms[..., 0, 1], Ms[..., 0, 2], Ms[..., 1, 2],
        is_f32,
    )
    out = _pack_sym3(o00, o11, o22, o01, o02, o12)
    return out.to(orig_dtype) if comp_dtype != orig_dtype else out


# ---------------------------------------------------------------------------
# Cofactor-Based Scaled Higham Polar Decomposition & GL+(3) Parametrization
# ---------------------------------------------------------------------------

def _scaled_higham_polar_col(A_s: Tensor, max_iter: int) -> tuple[Tensor, Tensor]:
    """Differentiable, cuSOLVER-free 3x3 cofactor scaled Higham polar decomposition A_s = R @ S_s.

    The scaling preconditioner `gamma` is detached so autograd differentiates only the
    smooth rational fixed-point map without `abs`/`max` subgradient artifacts at I_3.
    """
    tiny = torch.finfo(A_s.dtype).tiny
    Curr = A_s
    for _ in range(max_iter):
        c0, c1, c2 = Curr[..., :, 0], Curr[..., :, 1], Curr[..., :, 2]
        cof0 = torch.linalg.cross(c1, c2, dim=-1)
        cof1 = torch.linalg.cross(c2, c0, dim=-1)
        cof2 = torch.linalg.cross(c0, c1, dim=-1)
        det = (c0 * cof0).sum(dim=-1)
        safe_det = torch.where(det.abs() > tiny, det, torch.ones_like(det))
        Ad = torch.stack([cof0, cof1, cof2], dim=-1) / safe_det[..., None, None]

        # Detached step-size preconditioner (avoids non-smooth abs/max grads at I_3)
        C_det = Curr.detach()
        A_det = Ad.detach()
        nad1 = A_det.abs().sum(dim=-2).max(dim=-1).values
        nadi = A_det.abs().sum(dim=-1).max(dim=-1).values
        na1 = C_det.abs().sum(dim=-2).max(dim=-1).values
        nai = C_det.abs().sum(dim=-1).max(dim=-1).values
        denom = torch.clamp(na1 * nai, min=tiny)
        ratio = torch.clamp((nad1 * nadi) / denom, min=1e-30, max=1e30)
        gamma = torch.sqrt(torch.sqrt(ratio))[..., None, None]
        Curr = 0.5 * gamma * Curr + (0.5 / gamma) * Ad
    R = Curr
    S_s = _sym(R.transpose(-1, -2) @ A_s)
    return S_s, R


def _parametrise_gl_col(A: Tensor, check_valid: bool | None = None) -> tuple[Tensor, Tensor]:
    orig_dtype = A.dtype
    comp_dtype = _check_fp_dtype(A)
    Ac = A.to(comp_dtype) if comp_dtype != orig_dtype else A
    rms = torch.linalg.norm(Ac, dim=(-2, -1)) / math.sqrt(3.0)
    safe_rms = torch.where(rms > 0.0, rms, torch.ones_like(rms))
    A_s = Ac / safe_rms[..., None, None]
    det_as = _det3(A_s)
    valid = (
        torch.isfinite(Ac).all(dim=(-2, -1))
        & (rms > 0.0)
        & torch.isfinite(det_as)
        & (det_as > 0.0)
    )
    if _should_check_valid(Ac, check_valid) and bool((~valid).any().item()):
        raise ValueError("parametrise_gl requires finite positive-determinant matrices.")

    eye3 = _eye(Ac, 3)
    A_s_safe = torch.where(valid[..., None, None], A_s, eye3)
    iters = 7 if comp_dtype == torch.float32 else 10
    S_s, R = _scaled_higham_polar_col(A_s_safe, max_iter=iters)
    logS = log_sym(S_s, check_valid=False) + torch.log(safe_rms)[..., None, None] * eye3

    nan_mat = torch.full_like(logS, float("nan"))
    logS = torch.where(valid[..., None, None], logS, nan_mat)
    R = torch.where(valid[..., None, None], R, nan_mat)
    if comp_dtype != orig_dtype:
        return logS.to(orig_dtype), R.to(orig_dtype)
    return logS, R


def parametrise_gl(
    A: Tensor,
    convention: Convention = "col",
    *,
    check_valid: bool | None = None,
) -> tuple[Tensor, Tensor]:
    """Decompose GL+(3) matrix A into (logS, R) with A = R exp(logS) ('col') or exp(logS) R ('row')."""
    conv = _check_conv(convention)
    if conv == "col":
        return _parametrise_gl_col(A, check_valid=check_valid)
    logS, R_col = _parametrise_gl_col(A.transpose(-1, -2), check_valid=check_valid)
    return logS, R_col.transpose(-1, -2)


def polar(
    A: Tensor,
    convention: Convention = "col",
    *,
    check_valid: bool | None = None,
) -> tuple[Tensor, Tensor]:
    """Polar decomposition of GL+(3) matrix A into (S, R)."""
    logS, R = parametrise_gl(A, convention=convention, check_valid=check_valid)
    return exp_sym(logS), R


# ---------------------------------------------------------------------------
# 12D Affine Parametrization
# ---------------------------------------------------------------------------

def parametrise_aff(
    M: Tensor,
    mode: Literal["sse", "srl"] = "sse",
    convention: Convention = "col",
    prev_log_se: Tensor | None = None,
    prev_log_r: Tensor | None = None,
    *,
    check_valid: bool | None = None,
) -> Tensor:
    conv = _check_conv(convention)
    if mode not in ("sse", "srl"):
        raise ValueError(f"mode must be 'sse' or 'srl', got {mode!r}")
    if conv == "row":
        pse = None if prev_log_se is None else prev_log_se.transpose(-1, -2)
        pr = None if prev_log_r is None else prev_log_r.transpose(-1, -2)
        v = parametrise_aff(
            M.transpose(-1, -2),
            mode=mode,
            convention="col",
            prev_log_se=pse,
            prev_log_r=pr,
            check_valid=check_valid,
        )
        return torch.cat([v[..., :6], -v[..., 6:9], v[..., 9:12]], dim=-1)
    logS, R = _parametrise_gl_col(M[..., :3, :3], check_valid=check_valid)
    t = M[..., :3, 3]
    v_s = vee_sym(logS)
    if mode == "sse":
        SE = pad(R, t, br=1.0, convention="col")
        P_se = torch.zeros_like(SE) if prev_log_se is None else prev_log_se.expand_as(SE)
        lSE = _log_sec_col(SE, P_se)
        return torch.cat([v_s, vee_so(lSE[..., :3, :3]), lSE[..., :3, 3]], dim=-1)
    lR = log_soc(R, P=prev_log_r)
    return torch.cat([v_s, vee_so(lR), t], dim=-1)


def unparametrise_aff(
    vec12: Tensor,
    mode: Literal["sse", "srl"] = "sse",
    convention: Convention = "col",
) -> Tensor:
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


def parametrise_handles(
    Ms: Tensor,
    mode: Literal["sse", "srl"] = "sse",
    convention: Convention = "col",
    consistent_rotation: bool = True,
    *,
    check_valid: bool | None = None,
) -> Tensor:
    """Parametrise K affine handle matrices `(..., K, 4, 4)` into `(..., K, 12)`.

    When `consistent_rotation=True`, performs GL+(3) polar decomposition once in parallel
    across all K handles and sequentially unwraps rotation logarithms along axis `-3`.
    """
    conv = _check_conv(convention)
    if mode not in ("sse", "srl"):
        raise ValueError(f"mode must be 'sse' or 'srl', got {mode!r}")
    if Ms.ndim < 3 or Ms.shape[-2:] != (4, 4):
        raise ValueError(f"parametrise_handles expects shape (..., K, 4, 4), got {tuple(Ms.shape)}")
    K = Ms.shape[-3]
    if K == 0:
        return Ms.new_empty(*Ms.shape[:-2], 12)
    if conv == "row":
        vc = parametrise_handles(
            Ms.transpose(-1, -2),
            mode=mode,
            convention="col",
            consistent_rotation=consistent_rotation,
            check_valid=check_valid,
        )
        return torch.cat([vc[..., :6], -vc[..., 6:9], vc[..., 9:12]], dim=-1)
    if not consistent_rotation or K <= 1:
        return parametrise_aff(Ms, mode=mode, convention="col", check_valid=check_valid)

    logSs, Rs = _parametrise_gl_col(Ms[..., :3, :3], check_valid=check_valid)
    ts = Ms[..., :3, 3]
    v_s = vee_sym(logSs)
    batch = Ms.shape[:-3]
    if mode == "sse":
        prev = Ms.new_zeros(*batch, 4, 4)
        lSEs = []
        for i in range(K):
            SE_i = pad(Rs[..., i, :, :], ts[..., i, :], br=1.0, convention="col")
            lSE_i = _log_sec_col(SE_i, prev)
            prev = lSE_i
            lSEs.append(lSE_i)
        lSE_all = torch.stack(lSEs, dim=-3)
        return torch.cat([v_s, vee_so(lSE_all[..., :3, :3]), lSE_all[..., :3, 3]], dim=-1)

    prev_r = Ms.new_zeros(*batch, 3, 3)
    lRs = []
    for i in range(K):
        lR_i = log_soc(Rs[..., i, :, :], prev_r)
        prev_r = lR_i
        lRs.append(lR_i)
    lR_all = torch.stack(lRs, dim=-3)
    return torch.cat([v_s, vee_so(lR_all), ts], dim=-1)


# ---------------------------------------------------------------------------
# Vectorized Quaternions & Linear Blending
# ---------------------------------------------------------------------------

def _canonical_quat_xyzw(q: Tensor) -> Tensor:
    """Vectorized deterministic canonical sign for unit quaternion(s) (x, y, z, w)."""
    qa = q.abs()
    b3 = qa[..., 3] > 1e-15
    b2 = (~b3) & (qa[..., 2] > 1e-15)
    b1 = (~b3) & (~b2) & (qa[..., 1] > 1e-15)
    val = torch.where(
        b3, q[..., 3], torch.where(b2, q[..., 2], torch.where(b1, q[..., 1], q[..., 0]))
    )
    sign = torch.where(val < 0.0, -torch.ones_like(val), torch.ones_like(val)).detach()
    return q * sign[..., None]


def _rot_to_quat_xyzw(R: Tensor) -> Tensor:
    """Vectorized, differentiable Shepperd conversion SO(3) -> unit quaternion (x, y, z, w)."""
    r00, r11, r22 = R[..., 0, 0], R[..., 1, 1], R[..., 2, 2]
    t0 = 1.0 + r00 + r11 + r22
    t1 = 1.0 + r00 - r11 - r22
    t2 = 1.0 - r00 + r11 - r22
    t3 = 1.0 - r00 - r11 + r22
    ts = torch.stack([t0, t1, t2, t3], dim=-1)
    best = ts.argmax(dim=-1, keepdim=True)
    mask = torch.zeros_like(ts).scatter_(-1, best, 1.0)

    s0 = 2.0 * torch.sqrt(torch.where(mask[..., 0] > 0.5, torch.clamp(t0, min=1e-12), torch.ones_like(t0)))
    s1 = 2.0 * torch.sqrt(torch.where(mask[..., 1] > 0.5, torch.clamp(t1, min=1e-12), torch.ones_like(t1)))
    s2 = 2.0 * torch.sqrt(torch.where(mask[..., 2] > 0.5, torch.clamp(t2, min=1e-12), torch.ones_like(t2)))
    s3 = 2.0 * torch.sqrt(torch.where(mask[..., 3] > 0.5, torch.clamp(t3, min=1e-12), torch.ones_like(t3)))

    q0 = torch.stack(
        [(R[..., 2, 1] - R[..., 1, 2]) / s0, (R[..., 0, 2] - R[..., 2, 0]) / s0, (R[..., 1, 0] - R[..., 0, 1]) / s0, 0.25 * s0],
        dim=-1,
    )
    q1 = torch.stack(
        [0.25 * s1, (R[..., 0, 1] + R[..., 1, 0]) / s1, (R[..., 0, 2] + R[..., 2, 0]) / s1, (R[..., 2, 1] - R[..., 1, 2]) / s1],
        dim=-1,
    )
    q2 = torch.stack(
        [(R[..., 0, 1] + R[..., 1, 0]) / s2, 0.25 * s2, (R[..., 1, 2] + R[..., 2, 1]) / s2, (R[..., 0, 2] - R[..., 2, 0]) / s2],
        dim=-1,
    )
    q3 = torch.stack(
        [(R[..., 0, 2] + R[..., 2, 0]) / s3, (R[..., 1, 2] + R[..., 2, 1]) / s3, 0.25 * s3, (R[..., 1, 0] - R[..., 0, 1]) / s3],
        dim=-1,
    )
    q = (
        mask[..., 0:1] * q0
        + mask[..., 1:2] * q1
        + mask[..., 2:3] * q2
        + mask[..., 3:4] * q3
    )
    n = torch.linalg.norm(q, dim=-1, keepdim=True)
    return q / torch.clamp(n, min=1e-12)


def _quat_xyzw_to_rot(q: Tensor) -> Tensor:
    n = torch.linalg.norm(q, dim=-1, keepdim=True)
    qn = q / torch.clamp(n, min=1e-12)
    x, y, z, w = qn[..., 0], qn[..., 1], qn[..., 2], qn[..., 3]
    r0 = torch.stack([1.0 - 2.0 * (y * y + z * z), 2.0 * (x * y - w * z), 2.0 * (x * z + w * y)], dim=-1)
    r1 = torch.stack([2.0 * (x * y + w * z), 1.0 - 2.0 * (x * x + z * z), 2.0 * (y * z - w * x)], dim=-1)
    r2 = torch.stack([2.0 * (x * z - w * y), 2.0 * (y * z + w * x), 1.0 - 2.0 * (x * x + y * y)], dim=-1)
    return torch.stack([r0, r1, r2], dim=-2)


def blend_quat(quats_xyzw: Tensor, weights: Tensor) -> Tensor:
    """Sign-invariant batched hemisphere-aligned blending of quaternions (x, y, z, w).

    Supports `quats_xyzw` of shape `(K, 4)` or `(..., K, 4)` and `weights` of shape
    `(K,)` or `(..., K)`, returning `(..., 4)`.
    """
    if quats_xyzw.ndim < 2 or quats_xyzw.shape[-1] != 4:
        raise ValueError(f"blend_quat expects shape (..., K, 4), got {tuple(quats_xyzw.shape)}")
    if weights.ndim < 1 or weights.shape[-1] != quats_xyzw.shape[-2]:
        raise ValueError("Number of quaternions and weights must match.")
    batch = torch.broadcast_shapes(quats_xyzw.shape[:-2], weights.shape[:-1])
    K = quats_xyzw.shape[-2]
    z3 = quats_xyzw.new_zeros(*batch, 3)
    o1 = quats_xyzw.new_ones(*batch, 1)
    id_q = torch.cat([z3, o1], dim=-1)
    if K == 0:
        return id_q

    qc = _canonical_quat_xyzw(quats_xyzw).expand(*batch, K, 4)
    w_b = weights.expand(*batch, K)
    w0 = 1.0 - w_b.sum(dim=-1)
    abs_w = w_b.abs()
    ref_idx = abs_w.argmax(dim=-1, keepdim=True)
    ref_mask = torch.zeros_like(abs_w).scatter_(-1, ref_idx, 1.0)
    q_dom = (qc * ref_mask[..., None]).sum(dim=-2)
    max_abs_w = abs_w.max(dim=-1).values
    use_id = w0.abs() >= max_abs_w
    q_ref = torch.where(use_id[..., None], id_q, q_dom).detach()

    dps = (qc * q_ref[..., None, :]).sum(dim=-1)
    signs = torch.where(dps < -1e-15, -torch.ones_like(dps), torch.ones_like(dps)).detach()
    acc = torch.einsum("...k,...kd->...d", w_b * signs, qc)

    id_dp = (id_q * q_ref).sum(dim=-1)
    id_sign = torch.where(id_dp < -1e-15, -torch.ones_like(id_dp), torch.ones_like(id_dp)).detach()
    acc = acc + (w0 * id_sign)[..., None] * id_q

    n_sq = (acc * acc).sum(dim=-1)
    tiny = n_sq < 1e-24
    safe_n = torch.sqrt(torch.where(tiny, torch.ones_like(n_sq), n_sq))
    normed = _canonical_quat_xyzw(acc / safe_n[..., None])
    return torch.where(tiny[..., None], id_q, normed)


def blend_mat(matrices: Tensor, weights: Tensor) -> Tensor:
    """Batched linear matrix blending without identity complement."""
    if matrices.ndim < 3:
        raise ValueError(f"blend_mat expects shape (..., K, D, D), got {tuple(matrices.shape)}")
    if weights.ndim < 1 or weights.shape[-1] != matrices.shape[-3]:
        raise ValueError("Number of matrices and weights must match.")
    return torch.einsum("...k,...kij->...ij", weights, matrices)


def blend_mat_lin(matrices: Tensor, weights: Tensor) -> Tensor:
    """Batched linear matrix blending; complements with Identity if sum(weights) != 1."""
    if matrices.ndim < 3:
        raise ValueError(f"blend_mat_lin expects shape (..., K, D, D), got {tuple(matrices.shape)}")
    if weights.ndim < 1 or weights.shape[-1] != matrices.shape[-3]:
        raise ValueError("Number of matrices and weights must match.")
    acc = torch.einsum("...k,...kij->...ij", weights, matrices)
    w0 = 1.0 - weights.sum(dim=-1)
    return acc + w0[..., None, None] * _eye(acc, matrices.shape[-1])


# ---------------------------------------------------------------------------
# Batched, Zero-Sync Riemannian Frechet (Karcher) Means
# ---------------------------------------------------------------------------

def frechet_so(
    Rs: Tensor,
    weights: Tensor,
    max_step: int = 16,
    complement_identity: bool = True,
    *,
    check_valid: bool | None = None,
) -> Tensor:
    """Batched weighted Riemannian Frechet mean on SO(3) (zero host sync).

    Supports `Rs` of shape `(K, 3, 3)` or `(..., K, 3, 3)` and `weights` of shape
    `(K,)` or `(..., K)`, returning `(..., 3, 3)`.
    """
    if Rs.ndim < 3 or Rs.shape[-2:] != (3, 3):
        raise ValueError(f"frechet_so expects shape (..., K, 3, 3), got {tuple(Rs.shape)}")
    if weights.ndim < 1 or weights.shape[-1] != Rs.shape[-3]:
        raise ValueError("Number of matrices and weights must match.")
    batch = torch.broadcast_shapes(Rs.shape[:-3], weights.shape[:-1])
    K = Rs.shape[-3]
    I3 = torch.eye(3, dtype=Rs.dtype, device=Rs.device).expand(*batch, 3, 3)
    if K == 0:
        return I3

    w_b = weights.expand(*batch, K)
    w_sum = w_b.sum(dim=-1)
    ws_valid = torch.ones_like(w_sum, dtype=torch.bool)
    if complement_identity:
        w_eff = w_b
        w0 = 1.0 - w_sum
    else:
        ws_valid = w_sum.abs() >= 1e-12
        if _should_check_valid(w_b, check_valid) and bool((~ws_valid).any().item()):
            raise ValueError("sum(weights) must be nonzero when complement_identity is False.")
        safe_ws = torch.where(ws_valid, w_sum, torch.ones_like(w_sum))
        w_eff = w_b / safe_ws[..., None]
        w0 = torch.zeros_like(w_sum)

    Rs_b = Rs.expand(*batch, K, 3, 3)
    abs_w = w_eff.abs()
    dom_idx = abs_w.argmax(dim=-1, keepdim=True)
    dom_mask = torch.zeros_like(abs_w).scatter_(-1, dom_idx, 1.0)
    R_dom = (Rs_b * dom_mask[..., None, None]).sum(dim=-3)
    max_abs_w = abs_w.max(dim=-1).values
    use_dom = (max_abs_w > 0.0) & (max_abs_w > w0.abs())
    Z = torch.where(use_dom[..., None, None], R_dom, I3)

    for _ in range(max_step):
        ZT = Z.transpose(-1, -2)
        logs = log_so(ZT[..., None, :, :] @ Rs_b)
        W = torch.einsum("...k,...kij->...ij", w_eff, logs)
        if complement_identity:
            W = W + w0[..., None, None] * log_so(ZT)
        W = _skew(W)
        Z = Z @ exp_so(W)
    if not complement_identity:
        Z = torch.where(ws_valid[..., None, None], Z, torch.full_like(Z, float("nan")))
    return Z


def frechet_sym(
    Ss: Tensor,
    weights: Tensor,
    max_step: int = 12,
    complement_identity: bool = True,
    *,
    check_valid: bool | None = None,
) -> Tensor:
    """Batched affine-invariant Riemannian Frechet mean on Sym+(3) (zero host sync).

    Computes `log_sym(Ss)` once before broadcasting over `weights` batch dims,
    uses Log-Euclidean initialization, and performs vectorized damped updates
    with step candidates {1.0, 0.5, 0.25}.
    """
    if Ss.ndim < 3 or Ss.shape[-2:] != (3, 3):
        raise ValueError(f"frechet_sym expects shape (..., K, 3, 3), got {tuple(Ss.shape)}")
    if weights.ndim < 1 or weights.shape[-1] != Ss.shape[-3]:
        raise ValueError("Number of matrices and weights must match.")
    batch = torch.broadcast_shapes(Ss.shape[:-3], weights.shape[:-1])
    K = Ss.shape[-3]
    I3 = torch.eye(3, dtype=Ss.dtype, device=Ss.device).expand(*batch, 3, 3)
    if K == 0:
        return I3

    w_b = weights.expand(*batch, K)
    w_sum = w_b.sum(dim=-1)
    ws_valid = torch.ones_like(w_sum, dtype=torch.bool)
    if complement_identity:
        w_eff = w_b
        w0 = 1.0 - w_sum
    else:
        ws_valid = w_sum.abs() >= 1e-12
        if _should_check_valid(w_b, check_valid) and bool((~ws_valid).any().item()):
            raise ValueError("sum(weights) must be nonzero when complement_identity is False.")
        safe_ws = torch.where(ws_valid, w_sum, torch.ones_like(w_sum))
        w_eff = w_b / safe_ws[..., None]
        w0 = torch.zeros_like(w_sum)

    S_sym = _sym(Ss)
    # Compute log_sym(Ss) BEFORE expanding across weights batch dims!
    log_Ss = log_sym(S_sym, check_valid=check_valid)
    Z = exp_sym(torch.einsum("...k,...kij->...ij", w_eff, log_Ss))
    S_b = S_sym.expand(*batch, K, 3, 3)
    all_nonneg = (w0 >= 0.0) & (w_eff >= 0.0).all(dim=-1)

    def _eval(cur: Tensor) -> tuple[Tensor, Tensor, Tensor, Tensor]:
        logZ = log_sym(cur, check_valid=False)
        Zh = exp_sym(0.5 * logZ)
        Zih = exp_sym(-0.5 * logZ)
        inner = _sym(Zih[..., None, :, :] @ S_b @ Zih[..., None, :, :])
        logs = log_sym(inner, check_valid=False)
        W = torch.einsum("...k,...kij->...ij", w_eff, logs)
        obj = (w_eff * (logs * logs).sum(dim=(-2, -1))).sum(dim=-1)
        if complement_identity:
            W = W - w0[..., None, None] * logZ
            obj = obj + w0 * (logZ * logZ).sum(dim=(-2, -1))
        W = _sym(W)
        g2 = (W * W).sum(dim=(-2, -1))
        return W, Zh, obj, g2

    for _ in range(max_step):
        W, Zh, obj, g2 = _eval(Z)
        c1 = _sym(Zh @ exp_sym(W) @ Zh)
        _, _, obj1, g2_1 = _eval(c1)
        acc1_nn = (obj1 <= obj - 1e-4 * g2) | ((g2 < 1e-10) & (g2_1 < g2))
        acc1 = torch.where(all_nonneg, acc1_nn, g2_1 <= g2)

        c2 = _sym(Zh @ exp_sym(0.5 * W) @ Zh)
        _, _, obj2, g2_2 = _eval(c2)
        acc2_nn = (obj2 <= obj - 5e-5 * g2) | ((g2 < 1e-10) & (g2_2 < g2))
        acc2 = torch.where(all_nonneg, acc2_nn, g2_2 <= g2)

        c3 = _sym(Zh @ exp_sym(0.25 * W) @ Zh)
        _, _, obj3, g2_3 = _eval(c3)
        acc3_nn = (obj3 < obj) | (g2_3 < g2)
        acc3 = torch.where(all_nonneg, acc3_nn, torch.ones_like(acc2))

        Z_next = torch.where(
            acc1[..., None, None],
            c1,
            torch.where(acc2[..., None, None], c2, torch.where(acc3[..., None, None], c3, Z)),
        )
        Z = Z_next
    if not complement_identity:
        Z = torch.where(ws_valid[..., None, None], Z, torch.full_like(Z, float("nan")))
    return Z


# ---------------------------------------------------------------------------
# Batched Affine Blending & Interpolation (All 5 Modes)
# ---------------------------------------------------------------------------

def _blend_aff_col(
    Ms: Tensor,
    weights: Tensor,
    mode: BlendMode,
    consistent_rotation: bool,
    check_valid: bool | None,
) -> Tensor:
    batch = torch.broadcast_shapes(Ms.shape[:-3], weights.shape[:-1])
    K = Ms.shape[-3]
    if K == 0:
        return torch.eye(4, dtype=Ms.dtype, device=Ms.device).expand(*batch, 4, 4)
    if mode == "linear":
        return blend_mat_lin(Ms, weights)

    if mode in ("sse", "srl"):
        # Compute handle decomposition once on Ms (e.g. (K, 4, 4)) before broadcasting over weights!
        xi = parametrise_handles(
            Ms,
            mode=mode,
            convention="col",
            consistent_rotation=consistent_rotation,
            check_valid=check_valid,
        )
        vec_b = torch.einsum("...k,...kd->...d", weights, xi)
        return unparametrise_aff(vec_b, mode=mode, convention="col")

    logSs, Rs = _parametrise_gl_col(Ms[..., :3, :3], check_valid=check_valid)
    ts = Ms[..., :3, 3]
    t_b = torch.einsum("...k,...ki->...i", weights, ts)

    if mode == "frechet_srl":
        logS_b = torch.einsum("...k,...kij->...ij", weights, logSs)
        R_b = frechet_so(Rs, weights, max_step=30, complement_identity=True)
        return pad(R_b @ exp_sym(logS_b), t_b, br=1.0, convention="col")

    if mode == "quat_linear":
        Ss = exp_sym(logSs)
        S_b = blend_mat_lin(Ss, weights)
        qs = _rot_to_quat_xyzw(Rs)
        R_b = _quat_xyzw_to_rot(blend_quat(qs, weights))
        return pad(R_b @ S_b, t_b, br=1.0, convention="col")

    raise ValueError(f"Unknown blend mode: {mode!r}")


def blend_aff(
    Ms: Tensor,
    weights: Tensor,
    mode: BlendMode = "sse",
    convention: Convention = "col",
    consistent_rotation: bool = True,
    *,
    check_valid: bool | None = None,
) -> Tensor:
    """Blend K affine matrices `(K, 4, 4)` or `(..., K, 4, 4)` with weights `(K,)` or `(..., K)`."""
    conv = _check_conv(convention)
    if Ms.ndim < 3 or Ms.shape[-2:] != (4, 4):
        raise ValueError(f"blend_aff expects shape (..., K, 4, 4), got {tuple(Ms.shape)}")
    if weights.ndim < 1 or weights.shape[-1] != Ms.shape[-3]:
        raise ValueError("Number of matrices and weights must match.")
    if conv == "col":
        return _blend_aff_col(Ms, weights, mode, consistent_rotation, check_valid)
    return _blend_aff_col(Ms.transpose(-1, -2), weights, mode, consistent_rotation, check_valid).transpose(-1, -2)


def lerp_aff(
    M0: Tensor,
    M1: Tensor,
    t: float | Tensor,
    mode: BlendMode = "sse",
    convention: Convention = "col",
    consistent_rotation: bool = True,
    *,
    check_valid: bool | None = None,
) -> Tensor:
    """Vectorized 2-pose interpolation between M0 and M1 (supports batched endpoints & tensor t)."""
    t_tensor = torch.as_tensor(t, dtype=M0.dtype, device=M0.device)
    batch = torch.broadcast_shapes(M0.shape[:-2], M1.shape[:-2], t_tensor.shape)
    b0 = M0.expand(*batch, 4, 4)
    b1 = M1.expand(*batch, 4, 4)
    tb = t_tensor.expand(batch)
    pair = torch.stack([b0, b1], dim=-3)
    weights = torch.stack([1.0 - tb, tb], dim=-1)
    return blend_aff(
        pair,
        weights,
        mode=mode,
        convention=convention,
        consistent_rotation=consistent_rotation,
        check_valid=check_valid,
    )


# ---------------------------------------------------------------------------
# Fused Register-Level Vertex / Gaussian Deformation Kernel
# ---------------------------------------------------------------------------

def _deform_apply_col_impl(
    vb: Tensor,
    points: Tensor,
    is_sse: bool,
    is_f32: bool,
    want_linear: bool,
) -> tuple[Tensor, Tensor]:
    """Apply blended 12D Lie coordinates directly to 3D points without forming 4x4 matrices."""
    is2 = 0.7071067811865475
    s00, s11, s22, s01, s02, s12 = _sym_exp_6_impl(
        vb[..., 0],
        vb[..., 1],
        vb[..., 2],
        is2 * vb[..., 3],
        is2 * vb[..., 4],
        is2 * vb[..., 5],
        is_f32,
    )

    px, py, pz = points[..., 0], points[..., 1], points[..., 2]
    spx = s00 * px + s01 * py + s02 * pz
    spy = s01 * px + s11 * py + s12 * pz
    spz = s02 * px + s12 * py + s22 * pz

    wx, wy, wz = vb[..., 6], vb[..., 7], vb[..., 8]
    vx, vy, vz = vb[..., 9], vb[..., 10], vb[..., 11]
    th2 = wx * wx + wy * wy + wz * wz
    st = 1e-2 if is_f32 else 1e-3
    sm = th2 < (st * st)
    sth2 = torch.where(sm, torch.ones_like(th2), th2)
    sth = torch.sqrt(sth2)
    th4 = th2 * th2
    r_so = torch.sin(0.5 * sth) / sth
    c1 = torch.where(sm, 1.0 - th2 / 6.0 + th4 / 120.0, torch.sin(sth) / sth)
    c2 = torch.where(sm, 0.5 - th2 / 24.0 + th4 / 720.0, 2.0 * r_so * r_so)

    # R @ (S @ p) via Rodrigues cross products
    cx1 = wy * spz - wz * spy
    cy1 = wz * spx - wx * spz
    cz1 = wx * spy - wy * spx
    cx2 = wy * cz1 - wz * cy1
    cy2 = wz * cx1 - wx * cz1
    cz2 = wx * cy1 - wy * cx1
    rx = spx + c1 * cx1 + c2 * cx2
    ry = spy + c1 * cy1 + c2 * cy2
    rz = spz + c1 * cz1 + c2 * cz2

    if is_sse:
        c3 = torch.where(
            sm,
            1.0 / 6.0 - th2 / 120.0 + th4 / 5040.0,
            (sth - torch.sin(sth)) / (sth * sth2),
        )
        vcx1 = wy * vz - wz * vy
        vcy1 = wz * vx - wx * vz
        vcz1 = wx * vy - wy * vx
        vcx2 = wy * vcz1 - wz * vcy1
        vcy2 = wz * vcx1 - wx * vcz1
        vcz2 = wx * vcy1 - wy * vcx1
        tx = vx + c2 * vcx1 + c3 * vcx2
        ty = vy + c2 * vcy1 + c3 * vcy2
        tz = vz + c2 * vcz1 + c3 * vcz2
        p_out = torch.stack([rx + tx, ry + ty, rz + tz], dim=-1)
    else:
        p_out = torch.stack([rx + vx, ry + vy, rz + vz], dim=-1)

    if not want_linear:
        return p_out, points.new_empty(0)

    # Compute R @ S explicitly as (..., 3, 3) linear block (for normals / 3DGS covariances)
    wxx, wyy, wzz = wx * wx, wy * wy, wz * wz
    wxy, wxz, wyz = wx * wy, wx * wz, wy * wz
    r00 = 1.0 - c2 * (wyy + wzz)
    r01 = -c1 * wz + c2 * wxy
    r02 = c1 * wy + c2 * wxz
    r10 = c1 * wz + c2 * wxy
    r11 = 1.0 - c2 * (wxx + wzz)
    r12 = -c1 * wx + c2 * wyz
    r20 = -c1 * wy + c2 * wxz
    r21 = c1 * wx + c2 * wyz
    r22 = 1.0 - c2 * (wxx + wyy)

    a00 = r00 * s00 + r01 * s01 + r02 * s02
    a01 = r00 * s01 + r01 * s11 + r02 * s12
    a02 = r00 * s02 + r01 * s12 + r02 * s22
    a10 = r10 * s00 + r11 * s01 + r12 * s02
    a11 = r10 * s01 + r11 * s11 + r12 * s12
    a12 = r10 * s02 + r11 * s12 + r12 * s22
    a20 = r20 * s00 + r21 * s01 + r22 * s02
    a21 = r20 * s01 + r21 * s11 + r22 * s12
    a22 = r20 * s02 + r21 * s12 + r22 * s22
    ar0 = torch.stack([a00, a01, a02], dim=-1)
    ar1 = torch.stack([a10, a11, a12], dim=-1)
    ar2 = torch.stack([a20, a21, a22], dim=-1)
    return p_out, torch.stack([ar0, ar1, ar2], dim=-2)


_deform_apply_col_jit = _maybe_jit_script(_deform_apply_col_impl)


def deform_points(
    points: Tensor,
    weights: Tensor,
    Ms: Tensor | None = None,
    *,
    xi: Tensor | None = None,
    mode: Literal["sse", "srl"] = "sse",
    convention: Convention = "col",
    consistent_rotation: bool = True,
    return_linear: bool = False,
    check_valid: bool | None = None,
) -> Tensor | tuple[Tensor, Tensor]:
    """Fused Lie-theoretic skinning / deformation without allocating `(V, 4, 4)` matrices.

    Provide exactly one of:
      - `Ms`: handle affine matrices of shape `(K, 4, 4)` or `(..., K, 4, 4)`
      - `xi`: pre-parametrised handle Lie vectors of shape `(K, 12)` or `(..., K, 12)`

    `weights` may be dense `(V, K)` / `(..., V, K)` or sparse COO/CSR `(V, K)`.
    When `return_linear=True`, also returns per-vertex 3x3 linear blocks `A`
    (useful for normals and 3D Gaussian Splatting covariances `A @ Sigma @ A^T`).
    """
    conv = _check_conv(convention)
    if mode not in ("sse", "srl"):
        raise ValueError(f"mode must be 'sse' or 'srl', got {mode!r}")
    if (Ms is None) == (xi is None):
        raise ValueError("deform_points requires exactly one of `Ms` or `xi`.")
    if points.ndim < 2 or points.shape[-1] != 3:
        raise ValueError(f"deform_points expects points of shape (..., V, 3), got {tuple(points.shape)}")

    if Ms is not None:
        if Ms.ndim < 3 or Ms.shape[-2:] != (4, 4):
            raise ValueError(f"deform_points expects Ms of shape (..., K, 4, 4), got {tuple(Ms.shape)}")
        Ms_col = Ms if conv == "col" else Ms.transpose(-1, -2)
        xi_col = parametrise_handles(
            Ms_col,
            mode=mode,
            convention="col",
            consistent_rotation=consistent_rotation,
            check_valid=check_valid,
        )
    else:
        assert xi is not None
        if xi.ndim < 2 or xi.shape[-1] != 12:
            raise ValueError(f"deform_points expects xi of shape (..., K, 12), got {tuple(xi.shape)}")
        xi_col = xi if conv == "col" else torch.cat([xi[..., :6], -xi[..., 6:9], xi[..., 9:12]], dim=-1)

    K = xi_col.shape[-2]
    if K == 0:
        p_out = points.clone()
        if not return_linear:
            return p_out
        I3 = torch.eye(3, dtype=points.dtype, device=points.device).expand(*points.shape[:-1], 3, 3)
        return p_out, I3

    if weights.layout in (torch.sparse_coo, torch.sparse_csr):
        if weights.ndim != 2 or xi_col.ndim != 2 or points.ndim != 2:
            raise ValueError("Sparse `weights` requires 2D `points (V, 3)`, `weights (V, K)`, and `xi (K, 12)`.")
        if weights.shape[0] != points.shape[0] or weights.shape[1] != xi_col.shape[0]:
            raise ValueError("Sparse `weights` shape must match `(V, K)`.")
        vb = torch.sparse.mm(weights, xi_col)
    else:
        if weights.ndim < 2 or weights.shape[-2] != points.shape[-2] or weights.shape[-1] != xi_col.shape[-2]:
            raise ValueError("Dense `weights` shape must match `(..., V, K)`.")
        vb = weights @ xi_col

    orig_dtype = vb.dtype
    comp_dtype = _check_fp_dtype(vb)
    vb_c = vb.to(comp_dtype) if comp_dtype != orig_dtype else vb
    pts_c = points.to(comp_dtype) if points.dtype != comp_dtype else points
    is_sse = mode == "sse"
    is_f32 = comp_dtype == torch.float32
    if _is_compiling():
        p_out, A_col = _deform_apply_col_impl(vb_c, pts_c, is_sse, is_f32, return_linear)
    else:
        p_out, A_col = _deform_apply_col_jit(vb_c, pts_c, is_sse, is_f32, return_linear)

    if comp_dtype != orig_dtype:
        p_out = p_out.to(orig_dtype)
    if not return_linear:
        return p_out
    if comp_dtype != orig_dtype:
        A_col = A_col.to(orig_dtype)
    A_out = A_col if conv == "col" else A_col.transpose(-1, -2)
    return p_out, A_out
