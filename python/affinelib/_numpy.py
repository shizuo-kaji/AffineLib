"""Vectorized / batched NumPy implementation of AffineLib.

Elementwise Lie-group & parametrization functions accept arbitrary leading batch
dimensions:
  - 3x3 matrices: shape (..., 3, 3)
  - 4x4 matrices: shape (..., 4, 4)
  - 3-vectors   : shape (..., 3)
  - 6-vectors   : shape (..., 6)
  - 12-vectors  : shape (..., 12)

`blend_aff` blends a single sequence of N affine poses with shape `(N, 4, 4)`
and weights `(N,)`. `lerp_aff` supports batched endpoint pairs `(..., 4, 4)`.

Column-vector left multiplication (`convention="col"`) is the canonical
implementation; `convention="row"` delegates by exact transpose so duality holds
identically even at exact half-turns (theta = pi).
"""
from __future__ import annotations

import math
from typing import Literal, Sequence

import numpy as np
from numpy.typing import ArrayLike, NDArray

Convention = Literal["col", "row"]
BlendMode = Literal["sse", "srl", "frechet_srl", "quat_linear", "linear"]
PolarMethod = Literal["param", "higham", "svd"]

_SQRT2 = math.sqrt(2.0)
_TWO_PI = 2.0 * math.pi


def _check_convention(convention: str) -> Convention:
    if convention not in ("col", "row"):
        raise ValueError(f"convention must be 'col' or 'row', got {convention!r}")
    return convention  # type: ignore[return-value]


def _sym_part(M: NDArray[np.floating]) -> NDArray[np.floating]:
    return 0.5 * (M + np.swapaxes(M, -1, -2))


def _skew_part(M: NDArray[np.floating]) -> NDArray[np.floating]:
    return 0.5 * (M - np.swapaxes(M, -1, -2))


def _eye_like(M: NDArray[np.floating], n: int) -> NDArray[np.floating]:
    I = np.eye(n, dtype=M.dtype)
    return np.broadcast_to(I, (*M.shape[:-2], n, n)).copy()


def _as_float(x: ArrayLike) -> NDArray[np.floating]:
    arr = np.asarray(x)
    if not np.issubdtype(arr.dtype, np.floating):
        arr = arr.astype(np.float64)
    return arr


def _small_angle(dtype: np.dtype) -> float:
    return 1e-2 if dtype == np.float32 else 1e-3


def _round_ties_zero(x: NDArray[np.floating]) -> NDArray[np.floating]:
    """Deterministic round half-integers toward zero (matches C++, Julia, JS)."""
    ax = np.abs(x)
    tie_tol = 1e-12
    k = np.where(ax <= 0.5 + tie_tol, 0.0, np.maximum(0.0, np.ceil(ax - 0.5 - tie_tol)))
    return np.where(x < 0.0, -k, k)


def _scale_check_3x3(A: NDArray[np.floating]) -> tuple[NDArray[np.floating], NDArray[np.floating]]:
    rms = np.linalg.norm(A, axis=(-2, -1)) / math.sqrt(3.0)
    if np.any(~np.isfinite(rms)) or np.any(rms <= 0.0):
        raise ValueError("Matrix must be finite and nonsingular with positive determinant.")
    return A / rms[..., None, None], rms


def _canonical_quat_xyzw(q: NDArray[np.floating]) -> NDArray[np.floating]:
    """Deterministic canonical sign for unit quaternion (x, y, z, w)."""
    out = q.copy()
    flat = out.reshape(-1, 4)
    for i in range(flat.shape[0]):
        for k in (3, 2, 1, 0):
            if abs(float(flat[i, k])) > 1e-15:
                if float(flat[i, k]) < 0.0:
                    flat[i] = -flat[i]
                break
    return out


# ---------------------------------------------------------------------------
# Basic Affine Matrix Helpers
# ---------------------------------------------------------------------------

def pad(
    m: ArrayLike,
    t: ArrayLike,
    br: float = 1.0,
    convention: Convention = "col",
) -> NDArray[np.floating]:
    """Compose 4x4 affine matrix (or batch) from 3x3 linear matrix and 3D translation."""
    conv = _check_convention(convention)
    m_arr = _as_float(m)
    t_arr = _as_float(t)
    dtype = np.result_type(m_arr, t_arr)
    batch = np.broadcast_shapes(m_arr.shape[:-2], t_arr.shape[:-1])
    out = np.zeros((*batch, 4, 4), dtype=dtype)
    out[..., :3, :3] = m_arr
    if conv == "col":
        out[..., :3, 3] = t_arr
    else:
        out[..., 3, :3] = t_arr
    out[..., 3, 3] = br
    return out


def linear_part(M: ArrayLike) -> NDArray[np.floating]:
    """Extract 3x3 linear block from 4x4 affine matrix."""
    return _as_float(M)[..., :3, :3]


def trans_part(M: ArrayLike, convention: Convention = "col") -> NDArray[np.floating]:
    """Extract 3D translation vector from 4x4 affine matrix."""
    conv = _check_convention(convention)
    M_arr = _as_float(M)
    return M_arr[..., :3, 3] if conv == "col" else M_arr[..., 3, :3]


def transform_points(
    M: ArrayLike,
    points: ArrayLike,
    convention: Convention = "col",
) -> NDArray[np.floating]:
    """Apply 4x4 affine matrix M to 3D point(s) with shape (..., 3)."""
    conv = _check_convention(convention)
    M_arr = _as_float(M)
    p = _as_float(points)
    A = M_arr[..., :3, :3]
    t = trans_part(M_arr, conv)
    if conv == "col":
        return np.einsum("...ij,...j->...i", A, p) + t
    return np.einsum("...i,...ij->...j", p, A) + t


# ---------------------------------------------------------------------------
# Lie Algebra Packing / Unpacking
# ---------------------------------------------------------------------------

def hat_so(w: ArrayLike) -> NDArray[np.floating]:
    """Construct skew-symmetric 3x3 matrix [w]_x in so(3) from axis-angle vector w."""
    w_arr = _as_float(w)
    out = np.zeros((*w_arr.shape[:-1], 3, 3), dtype=w_arr.dtype)
    out[..., 0, 1] = -w_arr[..., 2]
    out[..., 0, 2] = w_arr[..., 1]
    out[..., 1, 0] = w_arr[..., 2]
    out[..., 1, 2] = -w_arr[..., 0]
    out[..., 2, 0] = -w_arr[..., 1]
    out[..., 2, 1] = w_arr[..., 0]
    return out


def vee_so(X: ArrayLike) -> NDArray[np.floating]:
    """Extract axis-angle vector w from skew-symmetric 3x3 matrix X in so(3)."""
    X_arr = _as_float(X)
    return np.stack([-X_arr[..., 1, 2], X_arr[..., 0, 2], -X_arr[..., 0, 1]], axis=-1)


def vee_sym(S: ArrayLike) -> NDArray[np.floating]:
    """Pack 3x3 symmetric matrix into Frobenius-isometric 6-vector."""
    Ss = _sym_part(_as_float(S))
    s2 = Ss.dtype.type(_SQRT2)
    return np.stack(
        [
            Ss[..., 0, 0],
            Ss[..., 1, 1],
            Ss[..., 2, 2],
            s2 * Ss[..., 0, 1],
            s2 * Ss[..., 0, 2],
            s2 * Ss[..., 1, 2],
        ],
        axis=-1,
    )


def hat_sym(v: ArrayLike) -> NDArray[np.floating]:
    """Unpack Frobenius-isometric 6-vector into 3x3 symmetric matrix."""
    v_arr = _as_float(v)
    if v_arr.shape[-1] != 6:
        raise ValueError(f"hat_sym expects last dimension 6, got {v_arr.shape[-1]}")
    is2 = v_arr.dtype.type(1.0 / _SQRT2)
    out = np.zeros((*v_arr.shape[:-1], 3, 3), dtype=v_arr.dtype)
    out[..., 0, 0] = v_arr[..., 0]
    out[..., 1, 1] = v_arr[..., 1]
    out[..., 2, 2] = v_arr[..., 2]
    out[..., 0, 1] = out[..., 1, 0] = is2 * v_arr[..., 3]
    out[..., 0, 2] = out[..., 2, 0] = is2 * v_arr[..., 4]
    out[..., 1, 2] = out[..., 2, 1] = is2 * v_arr[..., 5]
    return out


# ---------------------------------------------------------------------------
# SO(3)
# ---------------------------------------------------------------------------

def exp_so(X: ArrayLike) -> NDArray[np.floating]:
    """Exponential map exp: so(3) -> SO(3) via Rodrigues' formula (batched)."""
    X_arr = _as_float(X)
    dtype = X_arr.dtype
    th2 = X_arr[..., 0, 1] ** 2 + X_arr[..., 0, 2] ** 2 + X_arr[..., 1, 2] ** 2
    th = np.sqrt(th2)
    small = th < _small_angle(dtype)
    safe_th = np.where(small, dtype.type(1.0), th)
    th4 = th2 * th2
    r = np.sin(0.5 * safe_th) / safe_th
    c1 = np.where(small, 1.0 - th2 / 6.0 + th4 / 120.0, np.sin(safe_th) / safe_th)
    c2 = np.where(small, 0.5 - th2 / 24.0 + th4 / 720.0, 2.0 * r * r)
    I = _eye_like(X_arr, 3)
    return (I + c1[..., None, None] * X_arr + c2[..., None, None] * (X_arr @ X_arr)).astype(dtype, copy=False)


def log_so(R: ArrayLike) -> NDArray[np.floating]:
    """Principal logarithm log: SO(3) -> so(3) (batched, accurate at 0 and pi in f32/f64)."""
    R_arr = _as_float(R)
    dtype = R_arr.dtype
    s = 0.5 * np.stack(
        [
            R_arr[..., 2, 1] - R_arr[..., 1, 2],
            R_arr[..., 0, 2] - R_arr[..., 2, 0],
            R_arr[..., 1, 0] - R_arr[..., 0, 1],
        ],
        axis=-1,
    )
    sin_th = np.linalg.norm(s, axis=-1)
    tr = R_arr[..., 0, 0] + R_arr[..., 1, 1] + R_arr[..., 2, 2]
    cos_th = 0.5 * (tr - 1.0)
    theta = np.arctan2(sin_th, cos_th)

    small = theta < _small_angle(dtype)
    near_pi = (math.pi - theta) < 1e-2
    safe_sin = np.where(small | near_pi, dtype.type(1.0), sin_th)
    th2 = theta * theta
    scale_small = 0.5 * (1.0 + th2 / 6.0 + 7.0 * (th2 * th2) / 360.0)
    scale_gen = 0.5 * (theta / safe_sin)
    scale = np.where(small, scale_small, scale_gen)
    X = scale[..., None, None] * (R_arr - np.swapaxes(R_arr, -1, -2))

    if np.any(near_pi):
        tie_tol = 1e-6 if dtype == np.float32 else 1e-12
        I = _eye_like(R_arr, 3)
        M = _sym_part(R_arr) - cos_th[..., None, None] * I
        col_norms = np.linalg.norm(M, axis=-2)
        best = np.argmax(col_norms, axis=-1)
        flat_M = M.reshape(-1, 3, 3)
        flat_best = best.reshape(-1)
        flat_cn = col_norms.reshape(-1, 3)
        flat_s = s.reshape(-1, 3)
        flat_th = theta.reshape(-1)
        flat_sin = sin_th.reshape(-1)
        flat_np = near_pi.reshape(-1)
        flat_X = X.reshape(-1, 3, 3).copy()
        for idx in np.flatnonzero(flat_np):
            k = int(flat_best[idx])
            cn = float(flat_cn[idx, k])
            n = flat_M[idx, :, k] / cn if cn > 0.0 else np.array([1.0, 0.0, 0.0], dtype=dtype)
            if float(flat_sin[idx]) > tie_tol:
                if float(np.dot(n, flat_s[idx])) < 0.0:
                    n = -n
            else:
                for comp in range(3):
                    if abs(float(n[comp])) > 1e-6:
                        if float(n[comp]) < 0.0:
                            n = -n
                        break
            flat_X[idx] = hat_so(flat_th[idx] * n)
        X = flat_X.reshape(X.shape)
    return X.astype(dtype, copy=False)


def log_soc(R: ArrayLike, P: ArrayLike | None = None) -> NDArray[np.floating]:
    """Continuous branch of log(R) in so(3) closest to P in angular distance (batched).
    Uses deterministic round-half-toward-zero at half-integer ties."""
    R_arr = _as_float(R)
    X0 = log_so(R_arr)
    if P is None:
        return X0
    P_arr = np.broadcast_to(_as_float(P), X0.shape)
    w0 = vee_so(X0)
    wP = vee_so(P_arr)
    th0 = np.linalg.norm(w0, axis=-1)
    rP = np.linalg.norm(wP, axis=-1)
    p_zero = rP == 0.0
    zero_mask = th0 < 1e-11
    safe_th0 = np.where(zero_mask, 1.0, th0)
    n0 = w0 / safe_th0[..., None]
    proj = np.sum(n0 * wP, axis=-1)
    k = _round_ties_zero((proj - th0) / _TWO_PI)
    w_gen = (th0 + _TWO_PI * k)[..., None] * n0

    safe_rP = np.where(p_zero, 1.0, rP)
    k0 = _round_ties_zero(rP / _TWO_PI)
    w_zero = np.where(
        (k0 != 0.0)[..., None],
        (_TWO_PI * k0 / safe_rP)[..., None] * wP,
        w0,
    )
    w = np.where(p_zero[..., None], w0, np.where(zero_mask[..., None], w_zero, w_gen))
    return hat_so(w).astype(X0.dtype, copy=False)


# ---------------------------------------------------------------------------
# SE(3)
# ---------------------------------------------------------------------------

def _left_jacobian(X: NDArray[np.floating]) -> NDArray[np.floating]:
    dtype = X.dtype
    th2 = X[..., 0, 1] ** 2 + X[..., 0, 2] ** 2 + X[..., 1, 2] ** 2
    th = np.sqrt(th2)
    small = th < _small_angle(dtype)
    safe_th = np.where(small, dtype.type(1.0), th)
    safe_th2 = np.where(small, dtype.type(1.0), th2)
    th4 = th2 * th2
    r = np.sin(0.5 * safe_th) / safe_th
    c2 = np.where(small, 0.5 - th2 / 24.0 + th4 / 720.0, 2.0 * r * r)
    c3 = np.where(
        small,
        1.0 / 6.0 - th2 / 120.0 + th4 / 5040.0,
        (safe_th - np.sin(safe_th)) / (safe_th * safe_th2),
    )
    I = _eye_like(X, 3)
    return (I + c2[..., None, None] * X + c3[..., None, None] * (X @ X)).astype(dtype, copy=False)


def _solve_vinv_col(X: NDArray[np.floating], t: NDArray[np.floating]) -> NDArray[np.floating]:
    dtype = X.dtype
    w = vee_so(X)
    th = np.linalg.norm(w, axis=-1)
    small = th < _small_angle(dtype)
    safe_th = np.where(small, dtype.type(1.0), th)
    half = 0.5 * safe_th
    s_half = np.sin(half)
    safe_sh = np.where(small | (np.abs(s_half) < 1e-12), dtype.type(1.0), s_half)
    th2 = th * th
    eta_small = 1.0 / 12.0 + th2 / 720.0 + (th2 * th2) / 30240.0
    eta_gen = (1.0 - half * (np.cos(half) / safe_sh)) / (safe_th * safe_th)
    eta = np.where(small, eta_small, eta_gen)
    I = _eye_like(X, 3)
    Vinv = I - 0.5 * X + eta[..., None, None] * (X @ X)
    return np.einsum("...ij,...j->...i", Vinv, t).astype(t.dtype, copy=False)


def _exp_se_col(xi: NDArray[np.floating]) -> NDArray[np.floating]:
    X = xi[..., :3, :3]
    v = xi[..., :3, 3]
    R = exp_so(X)
    V = _left_jacobian(X)
    t = np.einsum("...ij,...j->...i", V, v)
    return pad(R, t, br=1.0, convention="col")


def _log_sec_col(SE: NDArray[np.floating], P: NDArray[np.floating]) -> NDArray[np.floating]:
    dtype = SE.dtype
    tol = 1e-4 if dtype == np.float32 else 1e-7
    small_th = _small_angle(dtype)
    R = SE[..., :3, :3]
    t = SE[..., :3, 3]
    vp = P[..., :3, 3]
    Xc = log_soc(R, P[..., :3, :3])
    X0 = log_so(R)

    wc = vee_so(Xc)
    th = np.linalg.norm(wc, axis=-1)
    s_half = np.sin(0.5 * th)
    scale_t = 1.0 + np.linalg.norm(t, axis=-1)

    v_cand = _solve_vinv_col(Xc, t)
    v_prin = _solve_vinv_col(X0, t)

    is_small = th < small_th
    is_sing = (~is_small) & (np.abs(s_half) < 1e-6)
    is_near = (~is_small) & (~is_sing) & (np.abs(s_half) < 1e-2)

    X_out = Xc.copy()
    v_out = v_cand.copy()

    if np.any(is_sing):
        safe_th = np.where(is_sing, th, dtype.type(1.0))
        u = wc / safe_th[..., None]
        ut = np.sum(u * t, axis=-1, keepdims=True)
        t_perp_norm = np.linalg.norm(t - ut * u, axis=-1)
        compat = t_perp_norm <= tol * scale_t
        uvp = np.sum(u * vp, axis=-1, keepdims=True)
        v_sing = ut * u + (vp - uvp * u)
        use_sing_compat = is_sing & compat
        use_sing_fallback = is_sing & (~compat)
        v_out = np.where(use_sing_compat[..., None], v_sing, v_out)
        X_out = np.where(use_sing_fallback[..., None, None], X0, X_out)
        v_out = np.where(use_sing_fallback[..., None], v_prin, v_out)

    if np.any(is_near):
        xi_cand = pad(Xc, v_cand, br=0.0, convention="col")
        recon_err = np.linalg.norm(_exp_se_col(xi_cand) - SE, axis=(-2, -1))
        bad = is_near & (recon_err > tol * scale_t)
        X_out = np.where(bad[..., None, None], X0, X_out)
        v_out = np.where(bad[..., None], v_prin, v_out)

    return pad(X_out, v_out, br=0.0, convention="col")


def exp_se(xi: ArrayLike, convention: Convention = "col") -> NDArray[np.floating]:
    """Exponential map exp: se(3) -> SE(3) (batched)."""
    conv = _check_convention(convention)
    xi_arr = _as_float(xi)
    if conv == "col":
        return _exp_se_col(xi_arr)
    return np.swapaxes(_exp_se_col(np.swapaxes(xi_arr, -1, -2)), -1, -2)


def log_sec(
    SE: ArrayLike,
    P: ArrayLike | None = None,
    convention: Convention = "col",
) -> NDArray[np.floating]:
    """Continuous logarithm log: SE(3) -> se(3) closest to P in angular distance.
    Falls back to the principal branch if a 2*pi*k branch cannot reproduce t."""
    conv = _check_convention(convention)
    SE_arr = _as_float(SE)
    P_arr = np.zeros_like(SE_arr) if P is None else np.broadcast_to(_as_float(P), SE_arr.shape)
    if conv == "col":
        return _log_sec_col(SE_arr, P_arr)
    res_col = _log_sec_col(np.swapaxes(SE_arr, -1, -2), np.swapaxes(P_arr, -1, -2))
    return np.swapaxes(res_col, -1, -2)


def log_se(SE: ArrayLike, convention: Convention = "col") -> NDArray[np.floating]:
    """Principal logarithm log: SE(3) -> se(3) (batched)."""
    return log_sec(SE, P=None, convention=convention)


# ---------------------------------------------------------------------------
# Sym(3) / Sym+(3)
# ---------------------------------------------------------------------------

def _expm1_over_x(z: NDArray[np.floating]) -> NDArray[np.floating]:
    small = np.abs(z) < 1e-3
    safe_z = np.where(small, z.dtype.type(1.0), z)
    tay = 1.0 + z * (0.5 + z * (1.0 / 6.0 + z * (1.0 / 24.0 + z / 120.0)))
    return np.where(small, tay, np.expm1(safe_z) / safe_z)


def exp_sym(M: ArrayLike, e: ArrayLike | None = None) -> NDArray[np.floating]:
    """Fast spectral exponential exp: Sym(3) -> Sym+(3) (batched, overflow/positivity-safe)."""
    Ms = _sym_part(_as_float(M))
    dtype = Ms.dtype
    spread_thresh = 1.0 if dtype == np.float32 else 2.0
    if e is None:
        eigs = np.linalg.eigvalsh(Ms)
    else:
        eigs = np.sort(np.broadcast_to(_as_float(e), (*Ms.shape[:-2], 3)), axis=-1)
    e0, e1, e2 = eigs[..., 0], eigs[..., 1], eigs[..., 2]
    wide = (e2 - e0) > spread_thresh

    I = _eye_like(Ms, 3)
    A = Ms - e1[..., None, None] * I
    x = np.where(wide, dtype.type(0.0), e0 - e1)
    y = np.where(wide, dtype.type(0.0), e2 - e1)
    hx = _expm1_over_x(x)
    hy = _expm1_over_x(y)
    diff = y - x
    close = diff < 1e-3
    safe_diff = np.where(close, dtype.type(1.0), diff)
    c_ex = (hx - hy) / (-safe_diff)
    b_ex = (y * hx - x * hy) / safe_diff
    xy = x * y
    xpy = x + y
    x2 = x * x
    y2 = y * y
    c_tay = 0.5 + xpy / 6.0 + (x2 + xy + y2) / 24.0 + xpy * (x2 + y2) / 120.0
    b_tay = 1.0 - xy / 6.0 - xy * xpy / 24.0 - xy * (x2 + xy + y2) / 120.0
    c = np.where(close, c_tay, c_ex)
    b = np.where(close, b_tay, b_ex)
    e1_safe = np.where(wide, dtype.type(0.0), e1)
    ans = _sym_part(np.exp(e1_safe)[..., None, None] * (I + b[..., None, None] * A + c[..., None, None] * (A @ A)))

    if np.any(wide):
        ev, U = np.linalg.eigh(Ms)
        spec = _sym_part((U * np.exp(ev)[..., None, :]) @ np.swapaxes(U, -1, -2))
        ans = np.where(wide[..., None, None], spec, ans)
    return ans.astype(dtype, copy=False)


def log_sym(
    M: ArrayLike,
    return_eigenvalues: bool = False,
) -> NDArray[np.floating] | tuple[NDArray[np.floating], NDArray[np.floating]]:
    """Fast spectral logarithm log: Sym+(3) -> Sym(3) (batched, extreme-ratio-safe)."""
    Ms = _sym_part(_as_float(M))
    dtype = Ms.dtype
    eigs = np.linalg.eigvalsh(Ms)
    if np.any(~np.isfinite(eigs)) or np.any(eigs <= 0.0):
        raise ValueError("log_sym requires symmetric positive definite 3x3 matrix/matrices.")
    e0, e1, e2 = eigs[..., 0], eigs[..., 1], eigs[..., 2]
    wide = e2 > 2.0 * e0
    log_e = np.log(eigs)

    I = _eye_like(Ms, 3)
    B = Ms / e1[..., None, None] - I
    u = np.where(wide, dtype.type(0.0), (e0 - e1) / e1)
    v = np.where(wide, dtype.type(0.0), (e2 - e1) / e1)
    du = np.where(wide, dtype.type(0.0), log_e[..., 0] - log_e[..., 1])
    dv = np.where(wide, dtype.type(0.0), log_e[..., 2] - log_e[..., 1])

    def _g(z: NDArray[np.floating], dlog: NDArray[np.floating]) -> NDArray[np.floating]:
        small = np.abs(z) < 1e-3
        safe_z = np.where(small, dtype.type(1.0), z)
        tay = 1.0 + z * (-0.5 + z * (1.0 / 3.0 + z * (-0.25 + z * 0.2)))
        return np.where(small, tay, dlog / safe_z)

    gu = _g(u, du)
    gv = _g(v, dv)
    diff = v - u
    close = diff < 1e-3
    safe_diff = np.where(close, dtype.type(1.0), diff)
    gamma_ex = (gu - gv) / (-safe_diff)
    beta_ex = (v * gu - u * gv) / safe_diff
    uv = u * v
    upv = u + v
    u2 = u * u
    v2 = v * v
    gamma_tay = -0.5 + upv / 3.0 - (u2 + uv + v2) * 0.25 + upv * (u2 + v2) * 0.2
    # Correct alternating signs: beta = 1 - uv/3 + uv*(u+v)/4 - uv*(u^2+uv+v^2)/5
    beta_tay = 1.0 - uv / 3.0 + uv * upv * 0.25 - uv * (u2 + uv + v2) * 0.2
    gamma = np.where(close, gamma_tay, gamma_ex)
    beta = np.where(close, beta_tay, beta_ex)
    ans = _sym_part(log_e[..., 1, None, None] * I + beta[..., None, None] * B + gamma[..., None, None] * (B @ B))

    if np.any(wide):
        ev, U = np.linalg.eigh(Ms)
        if np.any(ev <= 0.0):
            raise ValueError("log_sym requires symmetric positive definite 3x3 matrix/matrices.")
        spec_log = np.log(ev)
        spec = _sym_part((U * spec_log[..., None, :]) @ np.swapaxes(U, -1, -2))
        ans = np.where(wide[..., None, None], spec, ans)
        log_e = np.where(wide[..., None], spec_log, log_e)

    ans = ans.astype(dtype, copy=False)
    if return_eigenvalues:
        return ans, log_e.astype(dtype, copy=False)
    return ans


# ---------------------------------------------------------------------------
# Polar Decomposition & GL+(3) / Aff+(3) Parametrization
# ---------------------------------------------------------------------------

def _svd_right_polar(A_scaled: NDArray[np.floating], scale: NDArray[np.floating]) -> tuple[NDArray[np.floating], NDArray[np.floating], NDArray[np.floating]]:
    U, s, Vt = np.linalg.svd(A_scaled)
    R = U @ Vt
    neg = np.linalg.det(R) < 0.0
    if np.any(neg):
        U = U.copy()
        s = s.copy()
        U[neg, :, -1] *= -1.0
        s[neg, -1] *= -1.0
        R = U @ Vt
    if np.any(s <= 0.0):
        raise ValueError("Matrix must have positive determinant.")
    V = np.swapaxes(Vt, -1, -2)
    S = _sym_part((V * (scale[..., None] * s)[..., None, :]) @ Vt)
    logS = _sym_part((V * np.log(scale[..., None] * s)[..., None, :]) @ Vt)
    return S, logS, R


def _parametrise_gl_col(A_arr: NDArray[np.floating]) -> tuple[NDArray[np.floating], NDArray[np.floating]]:
    dtype = A_arr.dtype
    A_s, scale = _scale_check_3x3(A_arr)
    if np.any(np.linalg.det(A_s) <= 0.0):
        raise ValueError("parametrise_gl requires positive determinant matrices.")
    gram = _sym_part(np.swapaxes(A_s, -1, -2) @ A_s)
    gram_thresh = 1e-2 if dtype == np.float32 else 1e-6
    ev = np.linalg.eigvalsh(gram)
    ill = ev[..., 0] <= gram_thresh

    if np.all(ill):
        _, logS, R = _svd_right_polar(A_s, scale)
        return logS.astype(dtype, copy=False), R.astype(dtype, copy=False)

    I = _eye_like(A_s, 3)
    safe_gram = np.where(ill[..., None, None], I, gram)
    log_gram = log_sym(safe_gram)
    logS_s = 0.5 * log_gram
    R = A_s @ exp_sym(-logS_s)
    logS = logS_s + np.log(scale)[..., None, None] * I
    ortho_err = np.linalg.norm(np.swapaxes(R, -1, -2) @ R - I, axis=(-2, -1))
    need_svd = ill | (ortho_err > 1e-4)
    if np.any(need_svd):
        _, logS_svd, R_svd = _svd_right_polar(A_s, scale)
        logS = np.where(need_svd[..., None, None], logS_svd, logS)
        R = np.where(need_svd[..., None, None], R_svd, R)
    return logS.astype(dtype, copy=False), R.astype(dtype, copy=False)


def parametrise_gl(
    A: ArrayLike,
    convention: Convention = "col",
) -> tuple[NDArray[np.floating], NDArray[np.floating]]:
    """Decompose A in GL+(3) into (logS, R) with A = R exp(logS) (col) or exp(logS) R (row)."""
    conv = _check_convention(convention)
    A_arr = _as_float(A)
    if conv == "col":
        return _parametrise_gl_col(A_arr)
    logS, R_col = _parametrise_gl_col(np.swapaxes(A_arr, -1, -2))
    return logS, np.swapaxes(R_col, -1, -2)


def _polar_col(A_arr: NDArray[np.floating], method: PolarMethod, max_iter: int) -> tuple[NDArray[np.floating], NDArray[np.floating]]:
    dtype = A_arr.dtype
    A_s, scale = _scale_check_3x3(A_arr)
    if np.any(np.linalg.det(A_s) <= 0.0):
        raise ValueError("polar requires positive determinant matrices.")
    if method == "svd":
        S, _, R = _svd_right_polar(A_s, scale)
        return S.astype(dtype, copy=False), R.astype(dtype, copy=False)
    if method == "param":
        gram = _sym_part(np.swapaxes(A_s, -1, -2) @ A_s)
        gram_thresh = 1e-2 if dtype == np.float32 else 1e-6
        ev = np.linalg.eigvalsh(gram)
        ill = ev[..., 0] <= gram_thresh
        if np.all(ill):
            S, _, R = _svd_right_polar(A_s, scale)
            return S.astype(dtype, copy=False), R.astype(dtype, copy=False)
        I = _eye_like(A_s, 3)
        safe_gram = np.where(ill[..., None, None], I, gram)
        logS_s = 0.5 * log_sym(safe_gram)
        S = _sym_part(scale[..., None, None] * exp_sym(logS_s))
        R = A_s @ exp_sym(-logS_s)
        ortho_err = np.linalg.norm(np.swapaxes(R, -1, -2) @ R - I, axis=(-2, -1))
        need_svd = ill | (ortho_err > 1e-4)
        if np.any(need_svd):
            S_svd, _, R_svd = _svd_right_polar(A_s, scale)
            S = np.where(need_svd[..., None, None], S_svd, S)
            R = np.where(need_svd[..., None, None], R_svd, R)
        return S.astype(dtype, copy=False), R.astype(dtype, copy=False)
    if method == "higham":
        Curr = A_s.copy()
        tol = 1e-14 if dtype == np.float64 else 1e-6
        for _ in range(max_iter):
            Ad = np.swapaxes(np.linalg.inv(Curr), -1, -2)
            nad1 = np.max(np.sum(np.abs(Ad), axis=-2), axis=-1)
            nadi = np.max(np.sum(np.abs(Ad), axis=-1), axis=-1)
            na1 = np.max(np.sum(np.abs(Curr), axis=-2), axis=-1)
            nai = np.max(np.sum(np.abs(Curr), axis=-1), axis=-1)
            gamma = np.sqrt(np.sqrt((nad1 / na1) * (nadi / nai)))[..., None, None]
            Prev = Curr
            Curr = 0.5 * gamma * Curr + (0.5 / gamma) * Ad
            if np.max(np.abs(Curr - Prev)) <= tol * np.max(np.abs(Prev)):
                break
        R = Curr
        S = _sym_part(np.swapaxes(R, -1, -2) @ A_arr)
        return S.astype(dtype, copy=False), R.astype(dtype, copy=False)
    raise ValueError(f"Unknown polar method: {method!r}")


def polar(
    A: ArrayLike,
    method: PolarMethod = "param",
    convention: Convention = "col",
    max_iter: int = 50,
) -> tuple[NDArray[np.floating], NDArray[np.floating]]:
    """Polar decomposition returning (S, R) with A = R @ S (col) or A = S @ R (row)."""
    conv = _check_convention(convention)
    A_arr = _as_float(A)
    if conv == "col":
        return _polar_col(A_arr, method, max_iter)
    S, R_col = _polar_col(np.swapaxes(A_arr, -1, -2), method, max_iter)
    return S, np.swapaxes(R_col, -1, -2)


def parametrise_aff(
    M: ArrayLike,
    mode: Literal["sse", "srl"] = "sse",
    convention: Convention = "col",
    prev_log_se: ArrayLike | None = None,
    prev_log_r: ArrayLike | None = None,
) -> NDArray[np.floating]:
    """12D Euclidean parametrization Phi: Aff+(3) -> R^12 (batched).
    Note: for the same physical transform (M_row = M_col^T), omega_row = -omega_col."""
    conv = _check_convention(convention)
    if mode not in ("sse", "srl"):
        raise ValueError(f"parametrise_aff supports mode='sse' or 'srl', got {mode!r}")
    M_arr = _as_float(M)
    if conv == "row":
        M_col = np.swapaxes(M_arr, -1, -2)
        pse = None if prev_log_se is None else np.swapaxes(_as_float(prev_log_se), -1, -2)
        pr = None if prev_log_r is None else np.swapaxes(_as_float(prev_log_r), -1, -2)
        v = parametrise_aff(M_col, mode=mode, convention="col", prev_log_se=pse, prev_log_r=pr)
        v = v.copy()
        v[..., 6:9] = -v[..., 6:9]
        return v
    logS, R = _parametrise_gl_col(M_arr[..., :3, :3])
    t = M_arr[..., :3, 3]
    v_s = vee_sym(logS)
    if mode == "sse":
        SE = pad(R, t, br=1.0, convention="col")
        P_se = np.zeros_like(SE) if prev_log_se is None else np.broadcast_to(_as_float(prev_log_se), SE.shape)
        lSE = _log_sec_col(SE, P_se)
        return np.concatenate([v_s, vee_so(lSE[..., :3, :3]), lSE[..., :3, 3]], axis=-1)
    lR = log_soc(R, P=prev_log_r)
    return np.concatenate([v_s, vee_so(lR), t], axis=-1)


def unparametrise_aff(
    vec12: ArrayLike,
    mode: Literal["sse", "srl"] = "sse",
    convention: Convention = "col",
) -> NDArray[np.floating]:
    """Inverse 12D parametrization Phi^{-1}: R^12 -> Aff+(3) (batched)."""
    conv = _check_convention(convention)
    if mode not in ("sse", "srl"):
        raise ValueError(f"unparametrise_aff supports mode='sse' or 'srl', got {mode!r}")
    v = _as_float(vec12)
    if v.shape[-1] != 12:
        raise ValueError(f"unparametrise_aff expects last dimension 12, got {v.shape[-1]}")
    if conv == "row":
        vc = v.copy()
        vc[..., 6:9] = -vc[..., 6:9]
        return np.swapaxes(unparametrise_aff(vc, mode=mode, convention="col"), -1, -2)
    logS = hat_sym(v[..., :6])
    S = exp_sym(logS)
    X = hat_so(v[..., 6:9])
    vt = v[..., 9:12]
    if mode == "sse":
        SE = _exp_se_col(pad(X, vt, br=0.0, convention="col"))
        S4 = pad(S, np.zeros_like(vt), br=1.0, convention="col")
        return SE @ S4
    R = exp_so(X)
    return pad(R @ S, vt, br=1.0, convention="col")


# ---------------------------------------------------------------------------
# Riemannian Frechet Means & Blending
# ---------------------------------------------------------------------------

def frechet_so(
    Rs: Sequence[ArrayLike] | ArrayLike,
    weights: ArrayLike,
    max_step: int = 30,
    complement_identity: bool = True,
) -> NDArray[np.floating]:
    """Weighted Riemannian Frechet (Karcher) mean on SO(3)."""
    R_arr = _as_float(Rs)
    w = _as_float(weights)
    if R_arr.ndim != 3 or R_arr.shape[1:] != (3, 3):
        raise ValueError(f"frechet_so expects shape (N, 3, 3), got {R_arr.shape}")
    if w.ndim != 1 or w.shape[0] != R_arr.shape[0]:
        raise ValueError("Number of matrices and weights must match.")
    if R_arr.shape[0] == 0:
        return np.eye(3, dtype=R_arr.dtype)

    w_sum = float(np.sum(w))
    if complement_identity:
        w_eff = w.copy()
        w0 = 1.0 - w_sum
    else:
        if abs(w_sum) < 1e-12:
            raise ValueError("sum(weights) must be nonzero when complement_identity is False.")
        w_eff = w / w_sum
        w0 = 0.0

    # Initialize from dominant nonzero weight (never a zero-weight matrix)
    max_abs = abs(w0)
    Z = np.eye(3, dtype=R_arr.dtype)
    picked = max_abs > 0.0
    for j in range(R_arr.shape[0]):
        aw = abs(float(w_eff[j]))
        if aw > 0.0 and (aw > max_abs or not picked):
            max_abs = aw
            Z = R_arr[j].copy()
            picked = True

    tol2 = (1e-14 if R_arr.dtype == np.float64 else 1e-6) ** 2
    for _ in range(max_step):
        ZT = Z.T
        W = np.tensordot(w_eff, log_so(ZT @ R_arr), axes=(0, 0))
        if w0 != 0.0:
            W = W + w0 * log_so(ZT)
        W = _skew_part(W)
        if float(np.sum(W * W)) < tol2:
            break
        Z = Z @ exp_so(W)
    return Z


def frechet_sym(
    Ss: Sequence[ArrayLike] | ArrayLike,
    weights: ArrayLike,
    max_step: int = 30,
    complement_identity: bool = True,
) -> NDArray[np.floating]:
    """Weighted affine-invariant Riemannian Frechet (Karcher) mean on Sym+(3).
    Uses Log-Euclidean initialization and Armijo backtracking for global convergence."""
    S_arr = _sym_part(_as_float(Ss))
    w = _as_float(weights)
    if S_arr.ndim != 3 or S_arr.shape[1:] != (3, 3):
        raise ValueError(f"frechet_sym expects shape (N, 3, 3), got {S_arr.shape}")
    if w.ndim != 1 or w.shape[0] != S_arr.shape[0]:
        raise ValueError("Number of matrices and weights must match.")
    if S_arr.shape[0] == 0:
        return np.eye(3, dtype=S_arr.dtype)

    w_sum = float(np.sum(w))
    if complement_identity:
        w_eff = w.copy()
        w0 = 1.0 - w_sum
    else:
        if abs(w_sum) < 1e-12:
            raise ValueError("sum(weights) must be nonzero when complement_identity is False.")
        w_eff = w / w_sum
        w0 = 0.0

    all_nonneg = (w0 >= 0.0) and bool(np.all(w_eff >= 0.0))
    log_Ss = log_sym(S_arr)
    Z = exp_sym(np.tensordot(w_eff, log_Ss, axes=(0, 0)))

    def _eval(cur: NDArray[np.floating]) -> tuple[NDArray[np.floating], NDArray[np.floating], float]:
        logZ = log_sym(cur)
        Zh = exp_sym(0.5 * logZ)
        Zih = exp_sym(-0.5 * logZ)
        inner = _sym_part(Zih @ S_arr @ Zih)
        logs = log_sym(inner)
        W = np.tensordot(w_eff, logs, axes=(0, 0))
        obj = float(np.sum(w_eff * np.sum(logs * logs, axis=(-2, -1))))
        if w0 != 0.0:
            W = W - w0 * logZ
            obj += w0 * float(np.sum(logZ * logZ))
        return _sym_part(W), Zh, obj

    tol2 = (1e-14 if S_arr.dtype == np.float64 else 1e-6) ** 2
    for _ in range(max_step):
        W, Zh, obj = _eval(Z)
        g2 = float(np.sum(W * W))
        if g2 < tol2:
            break
        if all_nonneg:
            alpha = 1.0
            best_Z = Z
            best_obj = obj
            accepted = False
            for _ in range(12):
                cand = _sym_part(Zh @ exp_sym(alpha * W) @ Zh)
                Wc, _, objc = _eval(cand)
                if objc < best_obj:
                    best_obj = objc
                    best_Z = cand
                if objc <= obj - 1e-4 * alpha * g2 or (g2 < 1e-10 and float(np.sum(Wc * Wc)) < g2):
                    Z = cand
                    accepted = True
                    break
                alpha *= 0.5
            if not accepted:
                if best_obj < obj:
                    Z = best_Z
                else:
                    break
        else:
            cand = _sym_part(Zh @ exp_sym(W) @ Zh)
            Wc, _, _ = _eval(cand)
            if float(np.sum(Wc * Wc)) <= g2:
                Z = cand
            else:
                Z = _sym_part(Zh @ exp_sym(0.5 * W) @ Zh)
    return Z


def _rot_to_quat_xyzw(R: NDArray[np.floating]) -> NDArray[np.floating]:
    tr = float(np.trace(R))
    if tr > 0.0:
        s = math.sqrt(tr + 1.0) * 2.0
        q = np.array([(R[2, 1] - R[1, 2]) / s, (R[0, 2] - R[2, 0]) / s, (R[1, 0] - R[0, 1]) / s, 0.25 * s])
    elif R[0, 0] > R[1, 1] and R[0, 0] > R[2, 2]:
        s = math.sqrt(1.0 + R[0, 0] - R[1, 1] - R[2, 2]) * 2.0
        q = np.array([0.25 * s, (R[0, 1] + R[1, 0]) / s, (R[0, 2] + R[2, 0]) / s, (R[2, 1] - R[1, 2]) / s])
    elif R[1, 1] > R[2, 2]:
        s = math.sqrt(1.0 + R[1, 1] - R[0, 0] - R[2, 2]) * 2.0
        q = np.array([(R[0, 1] + R[1, 0]) / s, 0.25 * s, (R[1, 2] + R[2, 1]) / s, (R[0, 2] - R[2, 0]) / s])
    else:
        s = math.sqrt(1.0 + R[2, 2] - R[0, 0] - R[1, 1]) * 2.0
        q = np.array([(R[0, 2] + R[2, 0]) / s, (R[1, 2] + R[2, 1]) / s, 0.25 * s, (R[1, 0] - R[0, 1]) / s])
    return (q / np.linalg.norm(q)).astype(R.dtype)


def _quat_xyzw_to_rot(q: NDArray[np.floating]) -> NDArray[np.floating]:
    x, y, z, w = q / np.linalg.norm(q)
    return np.array(
        [
            [1.0 - 2.0 * (y * y + z * z), 2.0 * (x * y - w * z), 2.0 * (x * z + w * y)],
            [2.0 * (x * y + w * z), 1.0 - 2.0 * (x * x + z * z), 2.0 * (y * z - w * x)],
            [2.0 * (x * z - w * y), 2.0 * (y * z + w * x), 1.0 - 2.0 * (x * x + y * y)],
        ],
        dtype=q.dtype,
    )


def blend_quat(quats_xyzw: ArrayLike, weights: ArrayLike) -> NDArray[np.floating]:
    """Sign-invariant hemisphere-aligned blending of unit quaternions stored as (x, y, z, w)."""
    qs = _as_float(quats_xyzw)
    w = _as_float(weights)
    id_q = np.array([0.0, 0.0, 0.0, 1.0], dtype=qs.dtype)
    if qs.ndim != 2 or qs.shape[1] != 4:
        raise ValueError(f"blend_quat expects shape (N, 4), got {qs.shape}")
    if w.ndim != 1 or w.shape[0] != qs.shape[0]:
        raise ValueError("Number of quaternions and weights must match.")
    if qs.shape[0] == 0:
        return id_q

    qc = _canonical_quat_xyzw(qs)
    w0 = 1.0 - float(np.sum(w))
    abs_w = np.abs(w)
    ref_idx = int(np.argmax(abs_w))
    q_ref = id_q if abs(w0) >= float(abs_w[ref_idx]) else qc[ref_idx]
    dps = np.sum(qc * q_ref, axis=-1)
    signs = np.where(dps < -1e-15, -1.0, 1.0)
    acc = np.sum((w * signs)[:, None] * qc, axis=0)
    id_dp = float(np.dot(id_q, q_ref))
    acc = acc + w0 * (-id_q if id_dp < -1e-15 else id_q)
    n = float(np.linalg.norm(acc))
    return id_q if n < 1e-12 else _canonical_quat_xyzw(acc / n)


def blend_mat(matrices: ArrayLike, weights: ArrayLike) -> NDArray[np.floating]:
    """Linear matrix blending without identity complement."""
    Ms = _as_float(matrices)
    w = _as_float(weights)
    if w.ndim != 1 or w.shape[0] != Ms.shape[0]:
        raise ValueError("Number of matrices and weights must match.")
    return np.tensordot(w, Ms, axes=(0, 0))


def blend_mat_lin(matrices: ArrayLike, weights: ArrayLike) -> NDArray[np.floating]:
    """Linear matrix blending; complements with Identity if sum(weights) != 1."""
    Ms = _as_float(matrices)
    w = _as_float(weights)
    if w.ndim != 1 or w.shape[0] != Ms.shape[0]:
        raise ValueError("Number of matrices and weights must match.")
    acc = np.tensordot(w, Ms, axes=(0, 0))
    return acc + (1.0 - float(np.sum(w))) * np.eye(Ms.shape[-1], dtype=Ms.dtype)


def _blend_aff_col(
    Ms: NDArray[np.floating],
    w: NDArray[np.floating],
    mode: BlendMode,
    consistent_rotation: bool,
) -> NDArray[np.floating]:
    if Ms.shape[0] == 0:
        return np.eye(4, dtype=Ms.dtype)
    if mode == "linear":
        return blend_mat_lin(Ms, w)

    logSs, Rs = _parametrise_gl_col(Ms[..., :3, :3])
    ts = Ms[..., :3, 3]
    n = Ms.shape[0]

    if mode == "sse":
        prev = np.zeros((4, 4), dtype=Ms.dtype)
        logS_b = np.tensordot(w, logSs, axes=(0, 0))
        logSE_b = np.zeros((4, 4), dtype=Ms.dtype)
        for i in range(n):
            SE = pad(Rs[i], ts[i], br=1.0, convention="col")
            lSE = _log_sec_col(SE, prev if consistent_rotation else np.zeros((4, 4), dtype=Ms.dtype))
            if consistent_rotation:
                prev = lSE
            logSE_b = logSE_b + w[i] * lSE
        S4 = pad(exp_sym(logS_b), np.zeros(3, dtype=Ms.dtype), br=1.0, convention="col")
        SE_b = _exp_se_col(logSE_b)
        return SE_b @ S4

    if mode == "srl":
        prev = np.zeros((3, 3), dtype=Ms.dtype)
        logS_b = np.tensordot(w, logSs, axes=(0, 0))
        t_b = np.tensordot(w, ts, axes=(0, 0))
        logR_b = np.zeros((3, 3), dtype=Ms.dtype)
        for i in range(n):
            lR = log_soc(Rs[i], P=(prev if consistent_rotation else None))
            if consistent_rotation:
                prev = lR
            logR_b = logR_b + w[i] * lR
        return pad(exp_so(logR_b) @ exp_sym(logS_b), t_b, br=1.0, convention="col")

    if mode == "frechet_srl":
        logS_b = np.tensordot(w, logSs, axes=(0, 0))
        t_b = np.tensordot(w, ts, axes=(0, 0))
        R_b = frechet_so(Rs, w, max_step=30, complement_identity=True)
        return pad(R_b @ exp_sym(logS_b), t_b, br=1.0, convention="col")

    if mode == "quat_linear":
        Ss = exp_sym(logSs)
        S_b = blend_mat_lin(Ss, w)
        qs = np.stack([_rot_to_quat_xyzw(Rs[i]) for i in range(n)], axis=0)
        R_b = _quat_xyzw_to_rot(blend_quat(qs, w))
        t_b = np.tensordot(w, ts, axes=(0, 0))
        return pad(R_b @ S_b, t_b, br=1.0, convention="col")

    raise ValueError(f"Unknown blend mode: {mode!r}")


def blend_aff(
    affs: Sequence[ArrayLike] | ArrayLike,
    weights: ArrayLike,
    mode: BlendMode = "sse",
    convention: Convention = "col",
    consistent_rotation: bool = True,
) -> NDArray[np.floating]:
    """Weighted N-way blending of N affine matrices `(N, 4, 4)` with weights `(N,)`."""
    conv = _check_convention(convention)
    Ms = _as_float(affs)
    w = _as_float(weights)
    if Ms.ndim != 3 or Ms.shape[1:] != (4, 4):
        raise ValueError(f"blend_aff expects shape (N, 4, 4), got {Ms.shape}")
    if w.ndim != 1 or w.shape[0] != Ms.shape[0]:
        raise ValueError("Number of matrices and weights must match.")
    if conv == "col":
        return _blend_aff_col(Ms, w, mode, consistent_rotation)
    return np.swapaxes(_blend_aff_col(np.swapaxes(Ms, -1, -2), w, mode, consistent_rotation), -1, -2)


def lerp_aff(
    M0: ArrayLike,
    M1: ArrayLike,
    t: float,
    mode: BlendMode = "sse",
    convention: Convention = "col",
    consistent_rotation: bool = True,
) -> NDArray[np.floating]:
    """2-pose interpolation between M0 and M1 (supports batched endpoints `(..., 4, 4)`)."""
    M0_arr = _as_float(M0)
    M1_arr = _as_float(M1)
    if M0_arr.ndim == 2 and M1_arr.ndim == 2:
        pair = np.stack([M0_arr, M1_arr], axis=0)
        return blend_aff(pair, [1.0 - t, t], mode=mode, convention=convention, consistent_rotation=consistent_rotation)
    b0, b1 = np.broadcast_arrays(M0_arr, M1_arr)
    flat0 = b0.reshape(-1, 4, 4)
    flat1 = b1.reshape(-1, 4, 4)
    w = np.array([1.0 - t, t], dtype=b0.dtype)
    out = np.stack(
        [
            blend_aff(np.stack([flat0[i], flat1[i]], axis=0), w, mode=mode, convention=convention, consistent_rotation=consistent_rotation)
            for i in range(flat0.shape[0])
        ],
        axis=0,
    )
    return out.reshape(b0.shape)
