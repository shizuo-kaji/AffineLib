"""
    AffineLib

Generic pure-Julia implementation of Kaji & Ochiai (SIAM J. Imaging Sciences, 2016)
Lie-theoretic parametrization, fast exp/log, polar decomposition, Riemannian Frechet
means, and N-way blending for 3D affine transformations.

Column-vector left multiplication (`convention = :col`) is the canonical path;
`convention = :row` delegates by exact transpose so duality holds identically
even at exact half-turns (theta = pi).

Written over generic `T <: Real` with a scale-safe pure-Julia 3x3 cyclic Jacobi
symmetric eigensolver fallback for non-BLAS number types (e.g. `BigFloat`,
`ForwardDiff.Dual`), requiring only Julia's standard library `LinearAlgebra`.
"""
module AffineLib

using LinearAlgebra

export pad, linear_part, trans_part, transform_points,
       hat_so, vee_so, hat_sym, vee_sym,
       exp_so, log_so, log_soc,
       exp_se, log_se, log_sec,
       exp_sym, log_sym,
       polar, parametrise_gl,
       parametrise_aff, unparametrise_aff,
       frechet_so, frechet_sym,
       blend_quat, blend_aff, lerp_aff

function _check_conv(convention::Symbol)
    (convention === :col || convention === :row) ||
        throw(ArgumentError("convention must be :col or :row, got :$convention"))
    return convention
end

function _check_3x3(M::AbstractMatrix)
    size(M) == (3, 3) || throw(DimensionMismatch("Expected 3x3 matrix, got $(size(M))"))
    return nothing
end

function _small_angle(::Type{T}) where {T<:Real}
    return T <: Float32 ? T(1e-2) : T(1e-3)
end

function _round_ties_zero(x::T) where {T<:Real}
    ax = abs(x)
    tie_tol = T(1e-12)
    ax <= T(0.5) + tie_tol && return zero(T)
    k = ceil(ax - T(0.5) - tie_tol)
    k <= zero(T) && return zero(T)
    return x < zero(T) ? -k : k
end

_sym_part(M::AbstractMatrix) = (M .+ transpose(M)) ./ 2
_skew_part(M::AbstractMatrix) = (M .- transpose(M)) ./ 2

function _sort3(e1::T, e2::T, e3::T) where {T<:Real}
    e1 > e2 && ((e1, e2) = (e2, e1))
    e2 > e3 && ((e2, e3) = (e3, e2))
    e1 > e2 && ((e1, e2) = (e2, e1))
    return (e1, e2, e3)
end

function _copy_sym3(M::AbstractMatrix{T}) where {T<:Real}
    _check_3x3(M)
    r = axes(M, 1)
    c = axes(M, 2)
    ri = collect(r)
    ci = collect(c)
    A = Matrix{T}(undef, 3, 3)
    for i in 1:3, j in 1:3
        A[i, j] = (M[ri[i], ci[j]] + M[ri[j], ci[i]]) / T(2)
    end
    return A
end

"""Scale-safe pure-Julia 3x3 cyclic Jacobi symmetric eigensolver returning (evals, evecs)."""
function _jacobi_eigen_sym3(M::AbstractMatrix{T}; max_sweeps::Int=18) where {T<:Real}
    A = _copy_sym3(M)
    mmax = maximum(abs, A)
    V = Matrix{T}(I, 3, 3)
    mmax == zero(T) && return (zeros(T, 3), V)
    A ./= mmax

    tol = eps(T) * T(10)
    pairs = ((1, 2), (1, 3), (2, 3))
    for _ in 1:max_sweeps
        off = abs(A[1, 2]) + abs(A[1, 3]) + abs(A[2, 3])
        scale = abs(A[1, 1]) + abs(A[2, 2]) + abs(A[3, 3])
        off <= tol * scale && break
        for (p, q) in pairs
            apq = A[p, q]
            abs(apq) <= eps(T) * (abs(A[p, p]) + abs(A[q, q])) && continue
            tau = (A[q, q] - A[p, p]) / (T(2) * apq)
            t = tau >= zero(T) ?
                one(T) / (tau + sqrt(one(T) + tau * tau)) :
                -one(T) / (-tau + sqrt(one(T) + tau * tau))
            c = one(T) / sqrt(one(T) + t * t)
            s = t * c
            app = A[p, p]
            aqq = A[q, q]
            A[p, p] = app - t * apq
            A[q, q] = aqq + t * apq
            A[p, q] = zero(T)
            A[q, p] = zero(T)
            r = 6 - p - q
            arp = A[r, p]
            arq = A[r, q]
            A[r, p] = A[p, r] = c * arp - s * arq
            A[r, q] = A[q, r] = s * arp + c * arq
            for i in 1:3
                vip = V[i, p]
                viq = V[i, q]
                V[i, p] = c * vip - s * viq
                V[i, q] = s * vip + c * viq
            end
        end
    end
    evals_raw = T[A[1, 1] * mmax, A[2, 2] * mmax, A[3, 3] * mmax]
    perm = sortperm(evals_raw)
    return (evals_raw[perm], V[:, perm])
end

function _sym_eigvals3(M::AbstractMatrix{T}) where {T<:Real}
    _check_3x3(M)
    if T <: LinearAlgebra.BlasReal
        ev = eigvals(Symmetric(Matrix{T}(_sym_part(M))))
        return _sort3(ev[1], ev[2], ev[3])
    end
    ev, _ = _jacobi_eigen_sym3(M)
    return (ev[1], ev[2], ev[3])
end

function _sym_eigen3(M::AbstractMatrix{T}) where {T<:Real}
    _check_3x3(M)
    if T <: LinearAlgebra.BlasReal
        F = eigen(Symmetric(Matrix{T}(_sym_part(M))))
        perm = sortperm(F.values)
        return (F.values[perm], F.vectors[:, perm])
    end
    return _jacobi_eigen_sym3(M)
end

function _scale_check_3x3(A::AbstractMatrix)
    _check_3x3(A)
    T = float(eltype(A))
    rms = norm(A) / sqrt(T(3))
    (isfinite(rms) && rms > zero(T)) ||
        throw(DomainError(A, "Matrix must be finite and nonsingular with positive determinant."))
    return (Matrix{T}(A) ./ rms, rms)
end

function _expm1_over_x(z::T) where {T<:Real}
    if abs(z) >= T(1e-3)
        return expm1(z) / z
    end
    return one(T) + z * (T(1)/2 + z * (T(1)/6 + z * (T(1)/24 + z / T(120))))
end

# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------

function pad(m::AbstractMatrix, t::AbstractVector; br::Real=1, convention::Symbol=:col)
    _check_conv(convention)
    _check_3x3(m)
    length(t) == 3 || throw(DimensionMismatch("Expected 3-vector translation, got length $(length(t))"))
    T = float(promote_type(eltype(m), eltype(t), typeof(br)))
    out = zeros(T, 4, 4)
    out[1:3, 1:3] .= m
    if convention === :col
        out[1:3, 4] .= t
    else
        out[4, 1:3] .= t
    end
    out[4, 4] = T(br)
    return out
end

linear_part(M::AbstractMatrix) = M[1:3, 1:3]

function trans_part(M::AbstractMatrix; convention::Symbol=:col)
    _check_conv(convention)
    return convention === :col ? M[1:3, 4] : M[4, 1:3]
end

function transform_points(M::AbstractMatrix, p::AbstractVector; convention::Symbol=:col)
    _check_conv(convention)
    A = M[1:3, 1:3]
    t = trans_part(M; convention=convention)
    return convention === :col ? (A * p .+ t) : (transpose(A) * p .+ t)
end

"""Apply 4x4 affine matrix `M` to row-wise points `P` of shape `(N, 3)` (matches Python)."""
function transform_points(M::AbstractMatrix, P::AbstractMatrix; convention::Symbol=:col)
    _check_conv(convention)
    size(P, 2) == 3 || throw(DimensionMismatch("Expected point matrix of shape (N, 3), got $(size(P))"))
    A = M[1:3, 1:3]
    t = trans_part(M; convention=convention)
    return convention === :col ? (P * transpose(A) .+ transpose(t)) : (P * A .+ transpose(t))
end

# ---------------------------------------------------------------------------
# Lie Algebra Packing
# ---------------------------------------------------------------------------

function hat_so(w::AbstractVector)
    length(w) == 3 || throw(DimensionMismatch("Expected 3-vector"))
    T = float(eltype(w))
    z = zero(T)
    return T[
        z      -w[3]   w[2];
        w[3]    z     -w[1];
       -w[2]    w[1]   z
    ]
end

function vee_so(X::AbstractMatrix)
    _check_3x3(X)
    T = float(eltype(X))
    return T[-X[2, 3], X[1, 3], -X[1, 2]]
end

function vee_sym(S::AbstractMatrix)
    _check_3x3(S)
    Ss = _sym_part(S)
    T = float(eltype(Ss))
    s2 = sqrt(T(2))
    return T[Ss[1, 1], Ss[2, 2], Ss[3, 3], s2 * Ss[1, 2], s2 * Ss[1, 3], s2 * Ss[2, 3]]
end

function hat_sym(v::AbstractVector)
    length(v) == 6 || throw(DimensionMismatch("Expected 6-vector"))
    T = float(eltype(v))
    is2 = one(T) / sqrt(T(2))
    return T[
        v[1]        is2 * v[4]  is2 * v[5];
        is2 * v[4]  v[2]        is2 * v[6];
        is2 * v[5]  is2 * v[6]  v[3]
    ]
end

# ---------------------------------------------------------------------------
# SO(3)
# ---------------------------------------------------------------------------

function exp_so(X::AbstractMatrix)
    _check_3x3(X)
    T = float(eltype(X))
    th2 = X[1, 2]^2 + X[1, 3]^2 + X[2, 3]^2
    th = sqrt(th2)
    if th < _small_angle(T)
        th4 = th2 * th2
        c1 = one(T) - th2 / T(6) + th4 / T(120)
        c2 = T(1)/2 - th2 / T(24) + th4 / T(720)
    else
        c1 = sin(th) / th
        r = sin(th / T(2)) / th
        c2 = T(2) * r * r
    end
    I3 = Matrix{T}(I, 3, 3)
    return I3 .+ c1 .* X .+ c2 .* (X * X)
end

function log_so(R::AbstractMatrix)
    _check_3x3(R)
    T = float(eltype(R))
    s = T[R[3, 2] - R[2, 3], R[1, 3] - R[3, 1], R[2, 1] - R[1, 2]] ./ T(2)
    sin_th = norm(s)
    cos_th = (R[1, 1] + R[2, 2] + R[3, 3] - one(T)) / T(2)
    theta = atan(sin_th, cos_th)
    if theta < _small_angle(T)
        th2 = theta * theta
        scale = (one(T) + th2 / T(6) + T(7) * th2 * th2 / T(360)) / T(2)
        return scale .* (R .- transpose(R))
    elseif T(pi) - theta < T(1e-2)
        I3 = Matrix{T}(I, 3, 3)
        M = _sym_part(R) .- cos_th .* I3
        c_norms = (norm(view(M, :, 1)), norm(view(M, :, 2)), norm(view(M, :, 3)))
        k = argmax(c_norms)
        n = c_norms[k] > zero(T) ? (M[:, k] ./ c_norms[k]) : T[1, 0, 0]
        tie_tol = T <: Float32 ? T(1e-6) : T(1e-12)
        if sin_th > tie_tol
            if dot(n, s) < zero(T)
                n = -n
            end
        else
            for i in 1:3
                if abs(n[i]) > T(1e-6)
                    n[i] < zero(T) && (n = -n)
                    break
                end
            end
        end
        return hat_so(theta .* n)
    else
        return (theta / sin_th) .* _skew_part(R)
    end
end

function log_soc(R::AbstractMatrix, P::Union{Nothing,AbstractMatrix}=nothing)
    X0 = log_so(R)
    P === nothing && return X0
    T = float(promote_type(eltype(X0), eltype(P)))
    wP = vee_so(P)
    rP = norm(wP)
    rP == zero(T) && return X0
    w0 = vee_so(X0)
    th0 = norm(w0)
    two_pi = T(2) * T(pi)
    if th0 < T(1e-11)
        k = _round_ties_zero(rP / two_pi)
        k == zero(T) && return X0
        return hat_so((two_pi * k / rP) .* wP)
    end
    n0 = w0 ./ th0
    k = _round_ties_zero((dot(n0, wP) - th0) / two_pi)
    return hat_so((th0 + two_pi * k) .* n0)
end

# ---------------------------------------------------------------------------
# SE(3) (canonical :col; :row delegates via transpose)
# ---------------------------------------------------------------------------

function _left_jacobian(X::AbstractMatrix)
    T = float(eltype(X))
    th2 = X[1, 2]^2 + X[1, 3]^2 + X[2, 3]^2
    th = sqrt(th2)
    if th < _small_angle(T)
        th4 = th2 * th2
        c2 = T(1)/2 - th2 / T(24) + th4 / T(720)
        c3 = T(1)/6 - th2 / T(120) + th4 / T(5040)
    else
        r = sin(th / T(2)) / th
        c2 = T(2) * r * r
        c3 = (th - sin(th)) / (th * th2)
    end
    I3 = Matrix{T}(I, 3, 3)
    return I3 .+ c2 .* X .+ c3 .* (X * X)
end

function _solve_vinv_col(X::AbstractMatrix, t::AbstractVector)
    T = float(promote_type(eltype(X), eltype(t)))
    w = vee_so(X)
    th = norm(w)
    I3 = Matrix{T}(I, 3, 3)
    if th < _small_angle(T)
        th2 = th * th
        eta = T(1)/12 + th2 / T(720) + th2 * th2 / T(30240)
    else
        half = th / T(2)
        eta = (one(T) - half * (cos(half) / sin(half))) / (th * th)
    end
    Vinv = I3 .- T(1)/2 .* X .+ eta .* (X * X)
    return Vinv * t
end

function _exp_se_col(xi::AbstractMatrix)
    X = xi[1:3, 1:3]
    v = xi[1:3, 4]
    R = exp_so(X)
    V = _left_jacobian(X)
    return pad(R, V * v; br=1, convention=:col)
end

function _log_sec_col(SE::AbstractMatrix, P::AbstractMatrix)
    T = float(promote_type(eltype(SE), eltype(P)))
    tol = T <: Float32 ? T(1e-4) : T(1e-7)
    R = SE[1:3, 1:3]
    t = SE[1:3, 4]
    vp = P[1:3, 4]
    Xc = log_soc(R, P[1:3, 1:3])
    wc = vee_so(Xc)
    th = norm(wc)
    scale_t = one(T) + norm(t)

    if th < _small_angle(T)
        return pad(Xc, _solve_vinv_col(Xc, t); br=0, convention=:col)
    end
    s_half = sin(th / T(2))
    if abs(s_half) < T(1e-6)
        u = wc ./ th
        t_perp = t .- dot(u, t) .* u
        if norm(t_perp) <= tol * scale_t
            vc = dot(u, t) .* u .+ (vp .- dot(u, vp) .* u)
            return pad(Xc, vc; br=0, convention=:col)
        end
        X0 = log_so(R)
        return pad(X0, _solve_vinv_col(X0, t); br=0, convention=:col)
    end
    xi_c = pad(Xc, _solve_vinv_col(Xc, t); br=0, convention=:col)
    if abs(s_half) < T(1e-2) && norm(_exp_se_col(xi_c) .- SE) > tol * scale_t
        X0 = log_so(R)
        return pad(X0, _solve_vinv_col(X0, t); br=0, convention=:col)
    end
    return xi_c
end

function exp_se(xi::AbstractMatrix; convention::Symbol=:col)
    _check_conv(convention)
    convention === :col && return _exp_se_col(xi)
    return Matrix(transpose(_exp_se_col(Matrix(transpose(xi)))))
end

function log_sec(SE::AbstractMatrix, P::Union{Nothing,AbstractMatrix}=nothing; convention::Symbol=:col)
    _check_conv(convention)
    T = float(eltype(SE))
    P_mat = P === nothing ? zeros(T, 4, 4) : P
    convention === :col && return _log_sec_col(SE, P_mat)
    return Matrix(transpose(_log_sec_col(Matrix(transpose(SE)), Matrix(transpose(P_mat)))))
end

log_se(SE::AbstractMatrix; convention::Symbol=:col) = log_sec(SE, nothing; convention=convention)

# ---------------------------------------------------------------------------
# Sym(3) / Sym+(3)
# ---------------------------------------------------------------------------

function exp_sym(M::AbstractMatrix, e::Union{Nothing,AbstractVector}=nothing)
    _check_3x3(M)
    Ms = _sym_part(M)
    T = float(eltype(Ms))
    e0, e1, e2 = e === nothing ? _sym_eigvals3(Ms) : _sort3(T(e[1]), T(e[2]), T(e[3]))
    spread_thresh = T <: Float32 ? T(1.0) : T(2.0)
    if (e2 - e0 > spread_thresh) || !(T <: LinearAlgebra.BlasReal)
        ev, V = _sym_eigen3(Ms)
        return _sym_part(V * Diagonal(exp.(ev)) * transpose(V))
    end
    I3 = Matrix{T}(I, 3, 3)
    A = Ms .- e1 .* I3
    x = e0 - e1
    y = e2 - e1
    hx = _expm1_over_x(x)
    hy = _expm1_over_x(y)
    if y - x >= T(1e-3)
        c = (hx - hy) / (x - y)
        b = (y * hx - x * hy) / (y - x)
    else
        xy = x * y
        xpy = x + y
        x2 = x * x
        y2 = y * y
        c = T(1)/2 + xpy / T(6) + (x2 + xy + y2) / T(24) + xpy * (x2 + y2) / T(120)
        b = one(T) - xy / T(6) - xy * xpy / T(24) - xy * (x2 + xy + y2) / T(120)
    end
    return _sym_part(exp(e1) .* (I3 .+ b .* A .+ c .* (A * A)))
end

function log_sym(M::AbstractMatrix; return_eigenvalues::Bool=false)
    _check_3x3(M)
    Ms = _sym_part(M)
    T = float(eltype(Ms))
    if !(T <: LinearAlgebra.BlasReal)
        ev, V = _sym_eigen3(Ms)
        all(x -> isfinite(x) && x > zero(T), ev) ||
            throw(DomainError(M, "log_sym requires a symmetric positive definite 3x3 matrix."))
        le = log.(ev)
        ans = _sym_part(V * Diagonal(le) * transpose(V))
        return return_eigenvalues ? (ans, le) : ans
    end
    e0, e1, e2 = _sym_eigvals3(Ms)
    (isfinite(e0) && isfinite(e2) && e0 > zero(T) && e1 > zero(T) && e2 > zero(T)) ||
        throw(DomainError(M, "log_sym requires a symmetric positive definite 3x3 matrix."))
    if e2 > T(2) * e0
        ev, V = _sym_eigen3(Ms)
        all(x -> x > zero(T), ev) ||
            throw(DomainError(M, "log_sym requires a symmetric positive definite 3x3 matrix."))
        le = log.(ev)
        ans = _sym_part(V * Diagonal(le) * transpose(V))
        return return_eigenvalues ? (ans, le) : ans
    end
    le = T[log(e0), log(e1), log(e2)]
    I3 = Matrix{T}(I, 3, 3)
    B = Ms ./ e1 .- I3
    u = (e0 - e1) / e1
    v = (e2 - e1) / e1
    g_fn(z, dlog) = abs(z) >= T(1e-3) ? (dlog / z) :
        one(T) + z * (-T(1)/2 + z * (T(1)/3 + z * (-T(1)/4 + z / T(5))))
    gu = g_fn(u, le[1] - le[2])
    gv = g_fn(v, le[3] - le[2])
    if v - u >= T(1e-3)
        gamma = (gu - gv) / (u - v)
        beta = (v * gu - u * gv) / (v - u)
    else
        uv = u * v
        upv = u + v
        u2 = u * u
        v2 = v * v
        gamma = -T(1)/2 + upv / T(3) - (u2 + uv + v2) / T(4) + upv * (u2 + v2) / T(5)
        # Correct alternating signs: beta = 1 - uv/3 + uv*(u+v)/4 - uv*(u^2+uv+v^2)/5
        beta = one(T) - uv / T(3) + uv * upv / T(4) - uv * (u2 + uv + v2) / T(5)
    end
    ans = _sym_part(le[2] .* I3 .+ beta .* B .+ gamma .* (B * B))
    return return_eigenvalues ? (ans, le) : ans
end

# ---------------------------------------------------------------------------
# Polar Decomposition & GL+(3) / Aff+(3)
# ---------------------------------------------------------------------------

function _svd_right_polar(A_s::AbstractMatrix{T}, scale::T) where {T<:Real}
    F = svd(Matrix{T}(A_s))
    U = copy(F.U)
    s = copy(F.S)
    Vt = F.Vt
    if det(U * Vt) < zero(T)
        U[:, 3] .= -U[:, 3]
        s[3] = -s[3]
    end
    all(>(zero(T)), s) || throw(DomainError(A_s, "Matrix must have positive determinant."))
    R = U * Vt
    V = transpose(Vt)
    S = _sym_part(V * Diagonal(scale .* s) * Vt)
    logS = _sym_part(V * Diagonal(log.(scale .* s)) * Vt)
    return (S, logS, R)
end

function _parametrise_gl_col(A::AbstractMatrix)
    A_s, scale = _scale_check_3x3(A)
    T = eltype(A_s)
    det(A_s) > zero(T) || throw(DomainError(A, "parametrise_gl requires positive determinant."))
    gram = _sym_part(transpose(A_s) * A_s)
    gram_thresh = T <: Float32 ? T(1e-2) : T(1e-6)
    e0, _, _ = _sym_eigvals3(gram)
    if !(e0 > gram_thresh) && (T <: LinearAlgebra.BlasReal)
        _, logS, R = _svd_right_polar(A_s, scale)
        return (logS, R)
    end
    logS_s = log_sym(gram) ./ T(2)
    R = A_s * exp_sym(-logS_s)
    if (T <: LinearAlgebra.BlasReal) && norm(transpose(R) * R - I) > T(1e-4)
        _, logS, R = _svd_right_polar(A_s, scale)
        return (logS, R)
    end
    return (logS_s .+ log(scale) .* Matrix{T}(I, 3, 3), R)
end

function parametrise_gl(A::AbstractMatrix; convention::Symbol=:col)
    _check_conv(convention)
    convention === :col && return _parametrise_gl_col(A)
    logS, Rc = _parametrise_gl_col(Matrix(transpose(A)))
    return (logS, Matrix(transpose(Rc)))
end

function _polar_col(A::AbstractMatrix, method::Symbol, max_iter::Int)
    A_s, scale = _scale_check_3x3(A)
    T = eltype(A_s)
    det(A_s) > zero(T) || throw(DomainError(A, "polar requires positive determinant."))
    if method === :svd
        S, _, R = _svd_right_polar(A_s, scale)
        return (S, R)
    elseif method === :param
        gram = _sym_part(transpose(A_s) * A_s)
        gram_thresh = T <: Float32 ? T(1e-2) : T(1e-6)
        e0, _, _ = _sym_eigvals3(gram)
        if !(e0 > gram_thresh) && (T <: LinearAlgebra.BlasReal)
            S, _, R = _svd_right_polar(A_s, scale)
            return (S, R)
        end
        logS_s = log_sym(gram) ./ T(2)
        S = _sym_part(scale .* exp_sym(logS_s))
        R = A_s * exp_sym(-logS_s)
        if (T <: LinearAlgebra.BlasReal) && norm(transpose(R) * R - I) > T(1e-4)
            S, _, R = _svd_right_polar(A_s, scale)
        end
        return (S, R)
    elseif method === :higham
        Curr = Matrix{T}(A_s)
        tol = T <: Float32 ? T(1e-6) : T(1e-14)
        for _ in 1:max_iter
            Ad = Matrix{T}(transpose(inv(Curr)))
            nad1 = opnorm(Ad, 1); nadi = opnorm(Ad, Inf)
            na1 = opnorm(Curr, 1); nai = opnorm(Curr, Inf)
            gamma = sqrt(sqrt((nad1 / na1) * (nadi / nai)))
            Prev = Curr
            Curr = (gamma / T(2)) .* Curr .+ (one(T) / (T(2) * gamma)) .* Ad
            opnorm(Curr .- Prev, 1) <= tol * opnorm(Prev, 1) && break
        end
        R = Curr
        S = _sym_part(transpose(R) * A)
        return (S, R)
    else
        throw(ArgumentError("Unknown polar method: :$method"))
    end
end

function polar(A::AbstractMatrix; method::Symbol=:param, convention::Symbol=:col, max_iter::Int=50)
    _check_conv(convention)
    convention === :col && return _polar_col(A, method, max_iter)
    S, Rc = _polar_col(Matrix(transpose(A)), method, max_iter)
    return (S, Matrix(transpose(Rc)))
end

function parametrise_aff(
    M::AbstractMatrix;
    mode::Symbol=:sse,
    convention::Symbol=:col,
    prev_log_se::Union{Nothing,AbstractMatrix}=nothing,
    prev_log_r::Union{Nothing,AbstractMatrix}=nothing,
)
    _check_conv(convention)
    (mode === :sse || mode === :srl) ||
        throw(ArgumentError("parametrise_aff supports :sse and :srl, got :$mode"))
    if convention === :row
        pse = prev_log_se === nothing ? nothing : Matrix(transpose(prev_log_se))
        pr = prev_log_r === nothing ? nothing : Matrix(transpose(prev_log_r))
        v = parametrise_aff(Matrix(transpose(M)); mode=mode, convention=:col, prev_log_se=pse, prev_log_r=pr)
        v[7:9] .= -v[7:9]
        return v
    end
    logS, R = _parametrise_gl_col(M[1:3, 1:3])
    t = M[1:3, 4]
    v_s = vee_sym(logS)
    if mode === :sse
        SE = pad(R, t; br=1, convention=:col)
        P_se = prev_log_se === nothing ? zeros(eltype(SE), 4, 4) : prev_log_se
        lSE = _log_sec_col(SE, P_se)
        return vcat(v_s, vee_so(lSE[1:3, 1:3]), lSE[1:3, 4])
    end
    lR = log_soc(R, prev_log_r)
    return vcat(v_s, vee_so(lR), t)
end

function unparametrise_aff(vec12::AbstractVector; mode::Symbol=:sse, convention::Symbol=:col)
    _check_conv(convention)
    (mode === :sse || mode === :srl) ||
        throw(ArgumentError("unparametrise_aff supports :sse and :srl, got :$mode"))
    length(vec12) == 12 || throw(DimensionMismatch("Expected 12-vector, got length $(length(vec12))"))
    if convention === :row
        vc = copy(vec12)
        vc[7:9] .= -vc[7:9]
        return Matrix(transpose(unparametrise_aff(vc; mode=mode, convention=:col)))
    end
    T = float(eltype(vec12))
    S = exp_sym(hat_sym(view(vec12, 1:6)))
    X = hat_so(view(vec12, 7:9))
    vt = view(vec12, 10:12)
    if mode === :sse
        SE = _exp_se_col(pad(X, vt; br=0, convention=:col))
        S4 = pad(S, zeros(T, 3); br=1, convention=:col)
        return SE * S4
    end
    return pad(exp_so(X) * S, vt; br=1, convention=:col)
end

# ---------------------------------------------------------------------------
# Frechet Means & Blending
# ---------------------------------------------------------------------------

function frechet_so(
    Rs::AbstractVector{<:AbstractMatrix},
    weights::AbstractVector{<:Real};
    max_step::Int=30,
    complement_identity::Bool=true,
)
    length(Rs) == length(weights) || throw(DimensionMismatch("Matrices and weights must have equal length."))
    isempty(Rs) && return Matrix{Float64}(I, 3, 3)
    T = float(promote_type(eltype(Rs[1]), eltype(weights)))
    w_sum = sum(T, weights)
    if complement_identity
        w_eff = T.(weights)
        w0 = one(T) - w_sum
    else
        abs(w_sum) >= T(1e-12) || throw(ArgumentError("sum(weights) must be nonzero when complement_identity is false."))
        w_eff = T.(weights) ./ w_sum
        w0 = zero(T)
    end
    I3 = Matrix{T}(I, 3, 3)
    max_abs = abs(w0)
    Z = I3
    picked = max_abs > zero(T)
    for (Rj, wj) in zip(Rs, w_eff)
        aw = abs(wj)
        if aw > zero(T) && (aw > max_abs || !picked)
            max_abs = aw
            Z = Matrix{T}(Rj)
            picked = true
        end
    end
    tol2 = (T <: Float32 ? T(1e-6) : T(1e-14))^2
    for _ in 1:max_step
        ZT = transpose(Z)
        W = zeros(T, 3, 3)
        for (Rj, wj) in zip(Rs, w_eff)
            wj != 0 && (W .+= wj .* log_so(ZT * Rj))
        end
        w0 != 0 && (W .+= w0 .* log_so(ZT))
        W = _skew_part(W)
        sum(abs2, W) < tol2 && break
        Z = Z * exp_so(W)
    end
    return Z
end

function frechet_sym(
    Ss::AbstractVector{<:AbstractMatrix},
    weights::AbstractVector{<:Real};
    max_step::Int=30,
    complement_identity::Bool=true,
)
    length(Ss) == length(weights) || throw(DimensionMismatch("Matrices and weights must have equal length."))
    isempty(Ss) && return Matrix{Float64}(I, 3, 3)
    T = float(promote_type(eltype(Ss[1]), eltype(weights)))
    w_sum = sum(T, weights)
    if complement_identity
        w_eff = T.(weights)
        w0 = one(T) - w_sum
    else
        abs(w_sum) >= T(1e-12) || throw(ArgumentError("sum(weights) must be nonzero when complement_identity is false."))
        w_eff = T.(weights) ./ w_sum
        w0 = zero(T)
    end
    all_nonneg = w0 >= zero(T) && all(>=(zero(T)), w_eff)
    sym_s = [_sym_part(Matrix{T}(S)) for S in Ss]
    log_init = zeros(T, 3, 3)
    for (Sj, wj) in zip(sym_s, w_eff)
        wj != 0 && (log_init .+= wj .* log_sym(Sj))
    end
    Z = exp_sym(_sym_part(log_init))

    function _eval(cur)
        logZ = log_sym(cur)
        Zh = exp_sym(logZ ./ T(2))
        Zih = exp_sym(-logZ ./ T(2))
        W = zeros(T, 3, 3)
        obj = zero(T)
        for (Sj, wj) in zip(sym_s, w_eff)
            if wj != 0
                L = log_sym(_sym_part(Zih * Sj * Zih))
                W .+= wj .* L
                obj += wj * sum(abs2, L)
            end
        end
        if w0 != 0
            W .-= w0 .* logZ
            obj += w0 * sum(abs2, logZ)
        end
        return (_sym_part(W), Zh, obj)
    end

    tol2 = (T <: Float32 ? T(1e-6) : T(1e-14))^2
    for _ in 1:max_step
        W, Zh, obj = _eval(Z)
        g2 = sum(abs2, W)
        g2 < tol2 && break
        if all_nonneg
            alpha = one(T)
            best_Z = Z
            best_obj = obj
            accepted = false
            for _ in 1:12
                cand = _sym_part(Zh * exp_sym(alpha .* W) * Zh)
                Wc, _, objc = _eval(cand)
                if objc < best_obj
                    best_obj = objc
                    best_Z = cand
                end
                if objc <= obj - T(1e-4) * alpha * g2 || (g2 < T(1e-10) && sum(abs2, Wc) < g2)
                    Z = cand
                    accepted = true
                    break
                end
                alpha /= T(2)
            end
            if !accepted
                best_obj < obj ? (Z = best_Z) : break
            end
        else
            cand = _sym_part(Zh * exp_sym(W) * Zh)
            Wc, _, _ = _eval(cand)
            Z = sum(abs2, Wc) <= g2 ? cand : _sym_part(Zh * exp_sym((T(0.5)) .* W) * Zh)
        end
    end
    return Z
end

function _canonical_quat_xyzw(q::AbstractVector)
    T = float(eltype(q))
    for k in 4:-1:1
        if abs(q[k]) > T(1e-15)
            return q[k] < zero(T) ? -Vector{T}(q) : Vector{T}(q)
        end
    end
    return Vector{T}(q)
end

function _rot_to_quat_xyzw(R::AbstractMatrix)
    T = float(eltype(R))
    tr = R[1, 1] + R[2, 2] + R[3, 3]
    if tr > zero(T)
        s = sqrt(tr + one(T)) * T(2)
        q = T[(R[3, 2] - R[2, 3]) / s, (R[1, 3] - R[3, 1]) / s, (R[2, 1] - R[1, 2]) / s, s / T(4)]
    elseif R[1, 1] > R[2, 2] && R[1, 1] > R[3, 3]
        s = sqrt(one(T) + R[1, 1] - R[2, 2] - R[3, 3]) * T(2)
        q = T[s / T(4), (R[1, 2] + R[2, 1]) / s, (R[1, 3] + R[3, 1]) / s, (R[3, 2] - R[2, 3]) / s]
    elseif R[2, 2] > R[3, 3]
        s = sqrt(one(T) + R[2, 2] - R[1, 1] - R[3, 3]) * T(2)
        q = T[(R[1, 2] + R[2, 1]) / s, s / T(4), (R[2, 3] + R[3, 2]) / s, (R[1, 3] - R[3, 1]) / s]
    else
        s = sqrt(one(T) + R[3, 3] - R[1, 1] - R[2, 2]) * T(2)
        q = T[(R[1, 3] + R[3, 1]) / s, (R[2, 3] + R[3, 2]) / s, s / T(4), (R[2, 1] - R[1, 2]) / s]
    end
    return q ./ norm(q)
end

function _quat_xyzw_to_rot(q::AbstractVector)
    T = float(eltype(q))
    qn = q ./ norm(q)
    x, y, z, w = qn[1], qn[2], qn[3], qn[4]
    return T[
        1 - 2*(y*y + z*z)   2*(x*y - w*z)       2*(x*z + w*y);
        2*(x*y + w*z)       1 - 2*(x*x + z*z)   2*(y*z - w*x);
        2*(x*z - w*y)       2*(y*z + w*x)       1 - 2*(x*x + y*y)
    ]
end

function blend_quat(quats_xyzw::AbstractVector{<:AbstractVector}, weights::AbstractVector{<:Real})
    length(quats_xyzw) == length(weights) || throw(DimensionMismatch("Quaternions and weights must have equal length."))
    isempty(quats_xyzw) && return [0.0, 0.0, 0.0, 1.0]
    T = float(promote_type(eltype(quats_xyzw[1]), eltype(weights)))
    qc = [_canonical_quat_xyzw(q) for q in quats_xyzw]
    id_q = T[0, 0, 0, 1]
    w0 = one(T) - sum(T, weights)
    abs_w = abs.(weights)
    ref_idx = argmax(abs_w)
    q_ref = abs(w0) >= abs_w[ref_idx] ? id_q : qc[ref_idx]
    acc = zeros(T, 4)
    for (qi, wi) in zip(qc, weights)
        dp = dot(qi, q_ref)
        acc .+= T(wi) .* (dp < -T(1e-15) ? -qi : qi)
    end
    id_dp = dot(id_q, q_ref)
    acc .+= w0 .* (id_dp < -T(1e-15) ? -id_q : id_q)
    n = norm(acc)
    return n < T(1e-12) ? id_q : _canonical_quat_xyzw(acc ./ n)
end

function _blend_aff_col(
    affs::AbstractVector{<:AbstractMatrix},
    weights::AbstractVector{<:Real},
    mode::Symbol,
    consistent_rotation::Bool,
)
    isempty(affs) && return Matrix{Float64}(I, 4, 4)
    T = float(promote_type(eltype(affs[1]), eltype(weights)))
    if mode === :linear
        acc = zeros(T, 4, 4)
        for (Mi, wi) in zip(affs, weights)
            acc .+= T(wi) .* Mi
        end
        return acc .+ (one(T) - sum(T, weights)) .* Matrix{T}(I, 4, 4)
    end

    n = length(affs)
    logSs = Vector{Matrix{T}}(undef, n)
    Rs = Vector{Matrix{T}}(undef, n)
    ts = Vector{Vector{T}}(undef, n)
    for i in 1:n
        lS, R = _parametrise_gl_col(affs[i][1:3, 1:3])
        logSs[i] = lS
        Rs[i] = R
        ts[i] = Vector{T}(affs[i][1:3, 4])
    end

    if mode === :sse
        prev = zeros(T, 4, 4)
        logS_b = zeros(T, 3, 3)
        logSE_b = zeros(T, 4, 4)
        for i in 1:n
            SE = pad(Rs[i], ts[i]; br=1, convention=:col)
            lSE = _log_sec_col(SE, consistent_rotation ? prev : zeros(T, 4, 4))
            consistent_rotation && (prev = lSE)
            logS_b .+= T(weights[i]) .* logSs[i]
            logSE_b .+= T(weights[i]) .* lSE
        end
        S4 = pad(exp_sym(logS_b), zeros(T, 3); br=1, convention=:col)
        return _exp_se_col(logSE_b) * S4
    elseif mode === :srl
        prev = zeros(T, 3, 3)
        logS_b = zeros(T, 3, 3)
        logR_b = zeros(T, 3, 3)
        t_b = zeros(T, 3)
        for i in 1:n
            lR = log_soc(Rs[i], consistent_rotation ? prev : nothing)
            consistent_rotation && (prev = lR)
            logS_b .+= T(weights[i]) .* logSs[i]
            logR_b .+= T(weights[i]) .* lR
            t_b .+= T(weights[i]) .* ts[i]
        end
        return pad(exp_so(logR_b) * exp_sym(logS_b), t_b; br=1, convention=:col)
    elseif mode === :frechet_srl
        logS_b = sum(T(w) .* lS for (w, lS) in zip(weights, logSs))
        t_b = sum(T(w) .* t for (w, t) in zip(weights, ts))
        R_b = frechet_so(Rs, weights; max_step=30, complement_identity=true)
        return pad(R_b * exp_sym(logS_b), t_b; br=1, convention=:col)
    elseif mode === :quat_linear
        S_b = (one(T) - sum(T, weights)) .* Matrix{T}(I, 3, 3)
        for (w, lS) in zip(weights, logSs)
            S_b .+= T(w) .* exp_sym(lS)
        end
        qs = [_rot_to_quat_xyzw(R) for R in Rs]
        R_b = _quat_xyzw_to_rot(blend_quat(qs, weights))
        t_b = sum(T(w) .* t for (w, t) in zip(weights, ts))
        return pad(R_b * S_b, t_b; br=1, convention=:col)
    else
        throw(ArgumentError("Unknown blend mode: :$mode"))
    end
end

function blend_aff(
    affs::AbstractVector{<:AbstractMatrix},
    weights::AbstractVector{<:Real};
    mode::Symbol=:sse,
    convention::Symbol=:col,
    consistent_rotation::Bool=true,
)
    _check_conv(convention)
    length(affs) == length(weights) || throw(DimensionMismatch("Matrices and weights must have equal length."))
    convention === :col && return _blend_aff_col(affs, weights, mode, consistent_rotation)
    cols = [Matrix(transpose(M)) for M in affs]
    return Matrix(transpose(_blend_aff_col(cols, weights, mode, consistent_rotation)))
end

function lerp_aff(
    M0::AbstractMatrix,
    M1::AbstractMatrix,
    t::Real;
    mode::Symbol=:sse,
    convention::Symbol=:col,
    consistent_rotation::Bool=true,
)
    return blend_aff([M0, M1], [1 - t, t]; mode=mode, convention=convention, consistent_rotation=consistent_rotation)
end

end # module AffineLib
