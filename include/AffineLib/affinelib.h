/**
 * @file affinelib.h
 * @brief Header-only C++17 library for 3D affine transformations (Lie-theoretic parametrization).
 *
 * Reference implementation of:
 *   S. Kaji and H. Ochiai, "A Concise Parametrization of Affine Transformation",
 *   SIAM Journal on Imaging Sciences, Vol. 9, Issue 3, pp. 1355-1373, 2016.
 *   doi:10.1137/16M1056936  (arXiv:1507.05290)
 *
 *   S. Kaji, S. Hirose, H. Ochiai, and K. Anjyo,
 *   "A Lie Theoretic Parameterization of Affine Transformation",
 *   Proc. MEIS2013, MI Lecture Notes Vol. 50, pp. 134-140, 2013.
 *
 * @section LICENSE
 *   The MIT License
 *
 * @section CONVENTIONS
 *   - `namespace AffineLib::Col`: canonical COLUMN-vector left multiplication
 *     (p_col' = M_col * p_col, translation in right column M(0..2, 3),
 *     right polar decomposition A_col = R_col * S), matching the paper.
 *   - `namespace AffineLib` (default): ROW-vector right multiplication
 *     (p_row' = p_row * M_row, translation in bottom row M(3, 0..2),
 *     left polar decomposition A_row = S * R_row). Implemented by exact
 *     transpose delegation to `AffineLib::Col` so duality holds identically,
 *     including at exact half-turns (theta = pi).
 *
 * @section HYGIENE
 *   - Does NOT define NDEBUG.
 *   - Does NOT emit `using namespace std;` or `using namespace Eigen;` globally.
 *   - Does NOT define unprefixed global macros unless `AFFINELIB_ENABLE_LEGACY_MACROS`
 *     is defined before including this header (macros are emitted after the namespace).
 *   - All non-template functions are marked `inline` for ODR safety across TUs.
 *
 * @version 0.4.0
 * @author Shizuo KAJI
 */

#pragma once

#include <Eigen/Dense>
#include <Eigen/Geometry>
#include <Eigen/SVD>

#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

namespace AffineLib {

// ============================================================================
// Constants & Type Aliases
// ============================================================================

inline constexpr double PI = 3.141592653589793238462643383279502884;
inline constexpr double TWO_PI = 2.0 * PI;
inline constexpr double SQRT2 = 1.414213562373095048801688724209698079;
inline constexpr double EPSILON = 1e-14;
inline constexpr double TOLERANCE = 1e-4;

template <typename Scalar = double>
inline constexpr Scalar pi() noexcept {
    return static_cast<Scalar>(PI);
}

template <typename Scalar = double>
inline constexpr Scalar epsilon() noexcept {
    return std::is_same_v<Scalar, float> ? static_cast<Scalar>(1e-6f) : static_cast<Scalar>(1e-14);
}

template <typename Scalar = double>
inline constexpr Scalar tolerance() noexcept {
    return std::is_same_v<Scalar, float> ? static_cast<Scalar>(1e-3f) : static_cast<Scalar>(1e-4);
}

template <typename Scalar = double>
inline constexpr Scalar smallAngleThreshold() noexcept {
    return std::is_same_v<Scalar, float> ? static_cast<Scalar>(1e-2f) : static_cast<Scalar>(1e-3);
}

template <typename Scalar>
using Matrix3 = Eigen::Matrix<Scalar, 3, 3>;
template <typename Scalar>
using Matrix4 = Eigen::Matrix<Scalar, 4, 4>;
template <typename Scalar>
using Vector3 = Eigen::Matrix<Scalar, 3, 1>;
template <typename Scalar>
using Vector4 = Eigen::Matrix<Scalar, 4, 1>;
template <typename Scalar>
using RowVector4 = Eigen::Matrix<Scalar, 1, 4>;
template <typename Scalar>
using Vector6 = Eigen::Matrix<Scalar, 6, 1>;
template <typename Scalar>
using Vector12 = Eigen::Matrix<Scalar, 12, 1>;

using Eigen::Matrix3d;
using Eigen::Matrix3f;
using Eigen::Matrix4d;
using Eigen::Matrix4f;
using Eigen::MatrixXf;
using Eigen::RowVector4d;
using Eigen::Vector3d;
using Eigen::Vector3f;
using Eigen::Vector4d;
using Eigen::Vector4f;
using Eigen::VectorXf;

enum class BlendMode {
    SSE,        ///< Shear (expSym) + Screw (expSE) [default, Kaji-Ochiai 2016]
    SRL,        ///< Shear (expSym) + Rotation (expSO) + Linear translation
    FrechetSRL, ///< Shear (expSym) + Riemannian Frechet mean on SO(3) + Linear translation
    QuatLinear, ///< Linear shear + Quaternion (QLERP) + Linear translation
    Linear      ///< Naive linear matrix blending complemented by identity
};

namespace detail {

template <typename Derived>
inline Matrix3<typename Derived::Scalar> symPart(const Eigen::MatrixBase<Derived>& m) {
    using Scalar = typename Derived::Scalar;
    const Matrix3<Scalar> mat = m.derived();
    return static_cast<Scalar>(0.5) * (mat + mat.transpose());
}

template <typename Derived>
inline Matrix3<typename Derived::Scalar> skewPart(const Eigen::MatrixBase<Derived>& m) {
    using Scalar = typename Derived::Scalar;
    const Matrix3<Scalar> mat = m.derived();
    return static_cast<Scalar>(0.5) * (mat - mat.transpose());
}

template <typename Scalar>
inline void sort3(Vector3<Scalar>& e) {
    if (e[0] > e[1]) std::swap(e[0], e[1]);
    if (e[1] > e[2]) std::swap(e[1], e[2]);
    if (e[0] > e[1]) std::swap(e[0], e[1]);
}

/** Deterministic cross-language tie-break: round half-integers toward zero. */
template <typename Scalar>
inline Scalar roundTiesZero(Scalar x) {
    const Scalar ax = std::abs(x);
    const Scalar tie_tol = static_cast<Scalar>(1e-12);
    if (ax <= static_cast<Scalar>(0.5) + tie_tol) {
        return static_cast<Scalar>(0);
    }
    const Scalar k = std::ceil(ax - static_cast<Scalar>(0.5) - tie_tol);
    if (k <= static_cast<Scalar>(0)) {
        return static_cast<Scalar>(0);
    }
    return (x < static_cast<Scalar>(0)) ? -k : k;
}

template <typename Scalar>
inline Scalar expm1OverX(Scalar z) {
    const Scalar abs_z = std::abs(z);
    if (abs_z >= static_cast<Scalar>(1e-3)) {
        return std::expm1(z) / z;
    }
    return static_cast<Scalar>(1) +
           z * (static_cast<Scalar>(0.5) +
                z * (static_cast<Scalar>(1.0 / 6.0) +
                     z * (static_cast<Scalar>(1.0 / 24.0) + z * static_cast<Scalar>(1.0 / 120.0))));
}

template <typename Scalar>
inline Matrix3<Scalar> leftJacobianSO3(const Matrix3<Scalar>& X) {
    const Scalar th2 = X(0, 1) * X(0, 1) + X(0, 2) * X(0, 2) + X(1, 2) * X(1, 2);
    const Scalar th = std::sqrt(th2);
    Scalar c2, c3;
    if (th < smallAngleThreshold<Scalar>()) {
        const Scalar th4 = th2 * th2;
        c2 = static_cast<Scalar>(0.5) - th2 / static_cast<Scalar>(24.0) + th4 / static_cast<Scalar>(720.0);
        c3 = static_cast<Scalar>(1.0 / 6.0) - th2 / static_cast<Scalar>(120.0) + th4 / static_cast<Scalar>(5040.0);
    } else {
        const Scalar sh = std::sin(static_cast<Scalar>(0.5) * th);
        const Scalar r = sh / th;
        c2 = static_cast<Scalar>(2) * r * r; // cancellation-free (1 - cos(th))/th^2
        c3 = (th - std::sin(th)) / (th * th2);
    }
    return Matrix3<Scalar>::Identity() + c2 * X + c3 * (X * X);
}

template <typename Scalar>
inline Vector3<Scalar> solveLeftJacobianInvCol(const Matrix3<Scalar>& X, const Vector3<Scalar>& t) {
    const Vector3<Scalar> w(-X(1, 2), X(0, 2), -X(0, 1));
    const Scalar th = w.norm();
    Scalar eta;
    if (th < smallAngleThreshold<Scalar>()) {
        const Scalar th2 = th * th;
        eta = static_cast<Scalar>(1.0 / 12.0) +
              th2 / static_cast<Scalar>(720.0) +
              (th2 * th2) / static_cast<Scalar>(30240.0);
    } else {
        const Scalar half = static_cast<Scalar>(0.5) * th;
        eta = (static_cast<Scalar>(1) - half * (std::cos(half) / std::sin(half))) / (th * th);
    }
    const Matrix3<Scalar> Vinv = Matrix3<Scalar>::Identity() - static_cast<Scalar>(0.5) * X + eta * (X * X);
    return Vinv * t;
}

template <typename Scalar>
inline Matrix3<Scalar> rotationToMatrixFromQuatXYZW(const Vector4<Scalar>& q) {
    Eigen::Quaternion<Scalar> Q(q[3], q[0], q[1], q[2]);
    return Q.normalized().toRotationMatrix();
}

template <typename Scalar>
inline Vector4<Scalar> quatXYZWFromRotation(const Matrix3<Scalar>& R) {
    Eigen::Quaternion<Scalar> Q(R);
    Q.normalize();
    return Vector4<Scalar>(Q.x(), Q.y(), Q.z(), Q.w());
}

template <typename Scalar>
inline Vector4<Scalar> canonicalQuatXYZW(const Vector4<Scalar>& q) {
    for (int k = 3; k >= 0; --k) {
        if (std::abs(q[k]) > static_cast<Scalar>(1e-15)) {
            return (q[k] < static_cast<Scalar>(0)) ? Vector4<Scalar>(-q) : q;
        }
    }
    return q;
}

template <typename Scalar>
inline Matrix3<Scalar> mat3ScaleCheck(const Matrix3<Scalar>& A, Scalar& scale_out) {
    const Scalar rms = A.norm() / std::sqrt(static_cast<Scalar>(3));
    if (!(rms > static_cast<Scalar>(0)) || !std::isfinite(rms)) {
        throw std::domain_error("Matrix must be finite and nonsingular with positive determinant.");
    }
    scale_out = rms;
    return A / rms;
}

template <typename Scalar>
inline void svdRightPolar(const Matrix3<Scalar>& A_scaled, Scalar scale, Matrix3<Scalar>& S, Matrix3<Scalar>& R) {
    Eigen::JacobiSVD<Matrix3<Scalar>> svd(A_scaled, Eigen::ComputeFullU | Eigen::ComputeFullV);
    Matrix3<Scalar> Umat = svd.matrixU();
    Matrix3<Scalar> Vmat = svd.matrixV();
    Vector3<Scalar> sval = svd.singularValues();
    if ((Umat * Vmat.transpose()).determinant() < static_cast<Scalar>(0)) {
        Umat.col(2) = -Umat.col(2);
        sval[2] = -sval[2];
    }
    if (!(sval[0] > static_cast<Scalar>(0))) {
        throw std::domain_error("Matrix must have positive determinant.");
    }
    R = Umat * Vmat.transpose();
    S = symPart(scale * (Vmat * sval.asDiagonal() * Vmat.transpose()));
}

template <typename Scalar>
inline void svdRightLogSAndR(const Matrix3<Scalar>& A_scaled, Scalar scale, Matrix3<Scalar>& logS, Matrix3<Scalar>& R) {
    Eigen::JacobiSVD<Matrix3<Scalar>> svd(A_scaled, Eigen::ComputeFullU | Eigen::ComputeFullV);
    Matrix3<Scalar> Umat = svd.matrixU();
    Matrix3<Scalar> Vmat = svd.matrixV();
    Vector3<Scalar> sval = svd.singularValues();
    if ((Umat * Vmat.transpose()).determinant() < static_cast<Scalar>(0)) {
        Umat.col(2) = -Umat.col(2);
        sval[2] = -sval[2];
    }
    if (!(sval[0] > static_cast<Scalar>(0))) {
        throw std::domain_error("Matrix must have positive determinant.");
    }
    R = Umat * Vmat.transpose();
    const Vector3<Scalar> log_s = (scale * sval.array()).log().matrix();
    logS = symPart(Vmat * log_s.asDiagonal() * Vmat.transpose());
}

} // namespace detail

// ============================================================================
// Convention-Independent Lie Algebra / Matrix Functions
// ============================================================================

/** Construct skew-symmetric 3x3 matrix [w]_x in so(3) from axis-angle vector w. */
template <typename Scalar>
inline Matrix3<Scalar> hatSO(const Vector3<Scalar>& w) {
    Matrix3<Scalar> A;
    A << static_cast<Scalar>(0), -w[2], w[1],
         w[2], static_cast<Scalar>(0), -w[0],
         -w[1], w[0], static_cast<Scalar>(0);
    return A;
}

inline Matrix3d hatSO(const Vector3d& w) {
    return hatSO<double>(w);
}

/** Extract axis-angle vector w from skew-symmetric 3x3 matrix X in so(3). */
template <typename Scalar>
inline Vector3<Scalar> veeSO(const Matrix3<Scalar>& X) {
    return Vector3<Scalar>(-X(1, 2), X(0, 2), -X(0, 1));
}

inline Vector3d veeSO(const Matrix3d& X) {
    return veeSO<double>(X);
}

/** Pack a 3x3 symmetric matrix into a Frobenius-isometric 6-vector:
 *  (s00, s11, s22, sqrt(2)*s01, sqrt(2)*s02, sqrt(2)*s12). */
template <typename Scalar>
inline Vector6<Scalar> veeSym(const Matrix3<Scalar>& S) {
    const Scalar s2 = static_cast<Scalar>(SQRT2);
    const Matrix3<Scalar> Ss = detail::symPart(S);
    Vector6<Scalar> v;
    v << Ss(0, 0), Ss(1, 1), Ss(2, 2),
         s2 * Ss(0, 1), s2 * Ss(0, 2), s2 * Ss(1, 2);
    return v;
}

inline Vector6<double> veeSym(const Matrix3d& S) {
    return veeSym<double>(S);
}

/** Unpack a Frobenius-isometric 6-vector into a 3x3 symmetric matrix. */
template <typename Scalar>
inline Matrix3<Scalar> hatSym(const Vector6<Scalar>& v) {
    const Scalar is2 = static_cast<Scalar>(1.0 / SQRT2);
    Matrix3<Scalar> S;
    S << v[0],       is2 * v[3], is2 * v[4],
         is2 * v[3], v[1],       is2 * v[5],
         is2 * v[4], is2 * v[5], v[2];
    return S;
}

inline Matrix3d hatSym(const Vector6<double>& v) {
    return hatSym<double>(v);
}

/** Principal logarithm for a rotation matrix R in SO(3).
 *  Uses symmetric axis extraction for pi - theta < 1e-2 (accurate in float32 and float64). */
template <typename Scalar>
inline Matrix3<Scalar> logSO(const Matrix3<Scalar>& m) {
    const Vector3<Scalar> s = static_cast<Scalar>(0.5) * Vector3<Scalar>(
        m(2, 1) - m(1, 2),
        m(0, 2) - m(2, 0),
        m(1, 0) - m(0, 1));
    const Scalar sin_th = s.norm();
    const Scalar cos_th = static_cast<Scalar>(0.5) * (m.trace() - static_cast<Scalar>(1));
    const Scalar theta = std::atan2(sin_th, cos_th);

    if (theta < smallAngleThreshold<Scalar>()) {
        const Scalar th2 = theta * theta;
        const Scalar scale = static_cast<Scalar>(0.5) * (
            static_cast<Scalar>(1) +
            th2 / static_cast<Scalar>(6.0) +
            static_cast<Scalar>(7.0) * (th2 * th2) / static_cast<Scalar>(360.0));
        return scale * (m - m.transpose());
    }
    if (pi<Scalar>() - theta < static_cast<Scalar>(1e-2)) {
        const Matrix3<Scalar> M = detail::symPart(m) - cos_th * Matrix3<Scalar>::Identity();
        int best = 0;
        Scalar best_norm = M.col(0).norm();
        for (int j = 1; j < 3; ++j) {
            const Scalar cn = M.col(j).norm();
            if (cn > best_norm) {
                best_norm = cn;
                best = j;
            }
        }
        Vector3<Scalar> n = (best_norm > static_cast<Scalar>(0))
            ? Vector3<Scalar>(M.col(best) / best_norm)
            : Vector3<Scalar>(1, 0, 0);
        const Scalar tie_tol = std::is_same_v<Scalar, float> ? static_cast<Scalar>(1e-6f) : static_cast<Scalar>(1e-12);
        if (sin_th > tie_tol) {
            if (n.dot(s) < static_cast<Scalar>(0)) {
                n = -n;
            }
        } else {
            for (int i = 0; i < 3; ++i) {
                if (std::abs(n[i]) > static_cast<Scalar>(1e-6)) {
                    if (n[i] < static_cast<Scalar>(0)) n = -n;
                    break;
                }
            }
        }
        return hatSO<Scalar>(theta * n);
    }
    return (theta / sin_th) * detail::skewPart(m);
}

inline Matrix3d logSO(const Matrix3d& m) {
    return logSO<double>(m);
}

/** Continuous branch of log(R) in so(3) closest to P in angular distance.
 *  Uses deterministic round-half-toward-zero at half-integer ties. */
template <typename Scalar>
inline Matrix3<Scalar> logSOc(const Matrix3<Scalar>& m, const Matrix3<Scalar>& P = Matrix3<Scalar>::Zero()) {
    const Matrix3<Scalar> X0 = logSO<Scalar>(m);
    const Vector3<Scalar> wP = veeSO<Scalar>(P);
    const Scalar rP = wP.norm();
    if (rP == static_cast<Scalar>(0)) {
        return X0;
    }
    const Vector3<Scalar> w0 = veeSO<Scalar>(X0);
    const Scalar th0 = w0.norm();
    const Scalar two_pi = static_cast<Scalar>(TWO_PI);

    if (th0 < static_cast<Scalar>(1e-11)) {
        const Scalar k = detail::roundTiesZero<Scalar>(rP / two_pi);
        if (k == static_cast<Scalar>(0)) {
            return X0;
        }
        return hatSO<Scalar>((two_pi * k / rP) * wP);
    }
    const Vector3<Scalar> n0 = w0 / th0;
    const Scalar k = detail::roundTiesZero<Scalar>((n0.dot(wP) - th0) / two_pi);
    return hatSO<Scalar>((th0 + two_pi * k) * n0);
}

inline Matrix3d logSOc(const Matrix3d& m, const Matrix3d& P = Matrix3d::Zero()) {
    return logSOc<double>(m, P);
}

/** Exponential map exp: so(3) -> SO(3) via Rodrigues' formula. */
template <typename Scalar>
inline Matrix3<Scalar> expSO(const Matrix3<Scalar>& m) {
    const Scalar norm2 = m(0, 1) * m(0, 1) + m(0, 2) * m(0, 2) + m(1, 2) * m(1, 2);
    const Scalar norm = std::sqrt(norm2);
    Scalar c1, c2;
    if (norm < smallAngleThreshold<Scalar>()) {
        const Scalar norm4 = norm2 * norm2;
        c1 = static_cast<Scalar>(1) - norm2 / static_cast<Scalar>(6.0) + norm4 / static_cast<Scalar>(120.0);
        c2 = static_cast<Scalar>(0.5) - norm2 / static_cast<Scalar>(24.0) + norm4 / static_cast<Scalar>(720.0);
    } else {
        c1 = std::sin(norm) / norm;
        const Scalar sh = std::sin(static_cast<Scalar>(0.5) * norm);
        const Scalar r = sh / norm;
        c2 = static_cast<Scalar>(2) * r * r;
    }
    return Matrix3<Scalar>::Identity() + c1 * m + c2 * (m * m);
}

inline Matrix3d expSO(const Matrix3d& m) {
    return expSO<double>(m);
}

/** Exponential of a 3x3 matrix by Taylor expansion. */
template <typename Scalar>
inline Matrix3<Scalar> expTaylor(const Matrix3<Scalar>& m, const int deg = 50) {
    Matrix3<Scalar> A = Matrix3<Scalar>::Identity();
    Matrix3<Scalar> mPow = Matrix3<Scalar>::Identity();
    for (int i = 1; i <= deg; ++i) {
        mPow = (m * mPow) / static_cast<Scalar>(i);
        A += mPow;
    }
    return A;
}

/** Logarithm of a 3x3 matrix near I by Taylor expansion. */
template <typename Scalar>
inline Matrix3<Scalar> logTaylor(const Matrix3<Scalar>& m, const int deg = 50) {
    const Matrix3<Scalar> I = Matrix3<Scalar>::Identity();
    Matrix3<Scalar> A = Matrix3<Scalar>::Zero();
    Matrix3<Scalar> mPow = -I;
    for (int i = 1; i <= deg; ++i) {
        mPow = (I - m) * mPow;
        A += mPow / static_cast<Scalar>(i);
    }
    return A;
}

/** Logarithm for a diagonalised SPD matrix m = U diag(s) U^T. */
template <typename Scalar>
inline Matrix3<Scalar> logDiag(const Matrix3<Scalar>& U, const Vector3<Scalar>& s) {
    if (!(s[0] > static_cast<Scalar>(0) && s[1] > static_cast<Scalar>(0) && s[2] > static_cast<Scalar>(0))) {
        throw std::domain_error("logDiag requires strictly positive eigenvalues.");
    }
    const Vector3<Scalar> d = s.array().log();
    return U * d.asDiagonal() * U.transpose();
}

inline Matrix3d logDiag(const Matrix3d& U, const Vector3d& s) {
    return logDiag<double>(U, s);
}

/** Exponential for a diagonalised matrix m = U diag(s) U^{-1}. */
template <typename Scalar>
inline Matrix3<Scalar> expDiag(const Matrix3<Scalar>& U, const Vector3<Scalar>& s) {
    const Vector3<Scalar> d = s.array().exp();
    return U * d.asDiagonal() * U.inverse();
}

inline Matrix3d expDiag(const Matrix3d& U, const Vector3d& s) {
    return expDiag<double>(U, s);
}

/** Exponential for a symmetric 3x3 matrix via eigendecomposition. */
template <typename Scalar>
inline Matrix3<Scalar> expSymDiag(const Matrix3<Scalar>& m) {
    const Matrix3<Scalar> ms = detail::symPart(m);
    Eigen::SelfAdjointEigenSolver<Matrix3<Scalar>> solver(ms);
    const Vector3<Scalar> s = solver.eigenvalues().array().exp();
    const Matrix3<Scalar>& U = solver.eigenvectors();
    return detail::symPart(U * s.asDiagonal() * U.transpose());
}

inline Matrix3d expSymDiag(const Matrix3d& m) {
    return expSymDiag<double>(m);
}

/** Logarithm for a symmetric positive definite 3x3 matrix via eigendecomposition. */
template <typename Scalar>
inline Matrix3<Scalar> logSymDiag(const Matrix3<Scalar>& m) {
    const Matrix3<Scalar> ms = detail::symPart(m);
    Eigen::SelfAdjointEigenSolver<Matrix3<Scalar>> solver(ms);
    const Vector3<Scalar> e = solver.eigenvalues();
    if (!(e[0] > static_cast<Scalar>(0) && e[1] > static_cast<Scalar>(0) && e[2] > static_cast<Scalar>(0))) {
        throw std::domain_error("logSymDiag requires a symmetric positive definite 3x3 matrix.");
    }
    const Vector3<Scalar> s = e.array().log();
    const Matrix3<Scalar>& U = solver.eigenvectors();
    return detail::symPart(U * s.asDiagonal() * U.transpose());
}

inline Matrix3d logSymDiag(const Matrix3d& m) {
    return logSymDiag<double>(m);
}

/** Fast spectral exponential exp: Sym(3) -> Sym+(3).
 *  Uses centered divided differences on compact spectra and falls back to direct
 *  spectral reconstruction on wide spectra to prevent cancellation and overflow. */
template <typename Scalar>
inline Matrix3<Scalar> expSym(const Matrix3<Scalar>& m, Vector3<Scalar> e = Vector3<Scalar>::Zero(), bool eigenvalues_given = false) {
    const Matrix3<Scalar> ms = detail::symPart(m);
    bool have_e = eigenvalues_given || (e != Vector3<Scalar>::Zero());
    if (!have_e) {
        Eigen::SelfAdjointEigenSolver<Matrix3<Scalar>> solver(ms, Eigen::EigenvaluesOnly);
        e = solver.eigenvalues();
    }
    detail::sort3(e);
    const Scalar spread_thresh = std::is_same_v<Scalar, float> ? static_cast<Scalar>(1.0f) : static_cast<Scalar>(2.0);
    if (e[2] - e[0] > spread_thresh) {
        Eigen::SelfAdjointEigenSolver<Matrix3<Scalar>> solver(ms);
        const Vector3<Scalar> exp_e = solver.eigenvalues().array().exp();
        const Matrix3<Scalar>& U = solver.eigenvectors();
        return detail::symPart(U * exp_e.asDiagonal() * U.transpose());
    }
    const Matrix3<Scalar> I = Matrix3<Scalar>::Identity();
    const Matrix3<Scalar> A = ms - e[1] * I;
    const Scalar x = e[0] - e[1];
    const Scalar y = e[2] - e[1];
    const Scalar hx = detail::expm1OverX(x);
    const Scalar hy = detail::expm1OverX(y);
    Scalar b, c;
    if (y - x >= static_cast<Scalar>(1e-3)) {
        c = (hx - hy) / (x - y);
        b = (y * hx - x * hy) / (y - x);
    } else {
        const Scalar xy = x * y;
        const Scalar xpy = x + y;
        const Scalar x2 = x * x;
        const Scalar y2 = y * y;
        c = static_cast<Scalar>(0.5) +
            xpy / static_cast<Scalar>(6.0) +
            (x2 + xy + y2) / static_cast<Scalar>(24.0) +
            xpy * (x2 + y2) / static_cast<Scalar>(120.0);
        b = static_cast<Scalar>(1) -
            xy / static_cast<Scalar>(6.0) -
            xy * xpy / static_cast<Scalar>(24.0) -
            xy * (x2 + xy + y2) / static_cast<Scalar>(120.0);
    }
    return detail::symPart(std::exp(e[1]) * (I + b * A + c * (A * A)));
}

inline Matrix3d expSym(const Matrix3d& m, const Vector3d& e) {
    return expSym<double>(m, e, e != Vector3d::Zero());
}

inline Matrix3d expSym(const Matrix3d& m) {
    return expSym<double>(m, Vector3d::Zero(), false);
}

/** Fast spectral logarithm log: Sym+(3) -> Sym(3).
 *  Uses centered divided differences computed directly from log(e_i) - log(e_1)
 *  on compact spectra and direct spectral reconstruction on wide spectra.
 *  Outputs the sorted eigenvalues of log(m) into `lambda`. */
template <typename Scalar>
inline Matrix3<Scalar> logSym(const Matrix3<Scalar>& m, Vector3<Scalar>& lambda) {
    const Matrix3<Scalar> ms = detail::symPart(m);
    Eigen::SelfAdjointEigenSolver<Matrix3<Scalar>> solver(ms, Eigen::EigenvaluesOnly);
    Vector3<Scalar> e = solver.eigenvalues();
    detail::sort3(e);
    if (!(e[0] > static_cast<Scalar>(0) && e[1] > static_cast<Scalar>(0) && e[2] > static_cast<Scalar>(0)) ||
        !std::isfinite(e[0]) || !std::isfinite(e[2])) {
        throw std::domain_error("logSym requires a symmetric positive definite 3x3 matrix.");
    }
    lambda = e.array().log();
    if (e[2] > static_cast<Scalar>(2.0) * e[0]) {
        Eigen::SelfAdjointEigenSolver<Matrix3<Scalar>> full_solver(ms);
        const Vector3<Scalar> fe = full_solver.eigenvalues();
        if (!(fe[0] > static_cast<Scalar>(0))) {
            throw std::domain_error("logSym requires a symmetric positive definite 3x3 matrix.");
        }
        lambda = fe.array().log();
        const Matrix3<Scalar>& U = full_solver.eigenvectors();
        return detail::symPart(U * lambda.asDiagonal() * U.transpose());
    }
    const Matrix3<Scalar> I = Matrix3<Scalar>::Identity();
    const Matrix3<Scalar> B = ms / e[1] - I;
    const Scalar u = (e[0] - e[1]) / e[1];
    const Scalar v = (e[2] - e[1]) / e[1];
    auto g_from_dlog = [](Scalar z, Scalar dlog) -> Scalar {
        if (std::abs(z) >= static_cast<Scalar>(1e-3)) {
            return dlog / z;
        }
        return static_cast<Scalar>(1) +
               z * (static_cast<Scalar>(-0.5) +
                    z * (static_cast<Scalar>(1.0 / 3.0) +
                         z * (static_cast<Scalar>(-0.25) + z * static_cast<Scalar>(0.2))));
    };
    const Scalar gu = g_from_dlog(u, lambda[0] - lambda[1]);
    const Scalar gv = g_from_dlog(v, lambda[2] - lambda[1]);
    Scalar beta, gamma;
    if (v - u >= static_cast<Scalar>(1e-3)) {
        gamma = (gu - gv) / (u - v);
        beta = (v * gu - u * gv) / (v - u);
    } else {
        const Scalar uv = u * v;
        const Scalar upv = u + v;
        const Scalar u2 = u * u;
        const Scalar v2 = v * v;
        gamma = static_cast<Scalar>(-0.5) +
                upv / static_cast<Scalar>(3.0) -
                (u2 + uv + v2) * static_cast<Scalar>(0.25) +
                upv * (u2 + v2) * static_cast<Scalar>(0.2);
        // Correct alternating signs: beta = 1 - uv/3 + uv*(u+v)/4 - uv*(u^2+uv+v^2)/5
        beta = static_cast<Scalar>(1) -
               uv / static_cast<Scalar>(3.0) +
               uv * upv * static_cast<Scalar>(0.25) -
               uv * (u2 + uv + v2) * static_cast<Scalar>(0.2);
    }
    return detail::symPart(lambda[1] * I + beta * B + gamma * (B * B));
}

inline Matrix3d logSym(const Matrix3d& m, Vector3d& lambda) {
    return logSym<double>(m, lambda);
}

template <typename Scalar>
inline Matrix3<Scalar> logSym(const Matrix3<Scalar>& m) {
    Vector3<Scalar> lambda;
    return logSym<Scalar>(m, lambda);
}

inline Matrix3d logSym(const Matrix3d& m) {
    return logSym<double>(m);
}

/** Weighted Riemannian Frechet (Karcher) mean on SO(3).
 *  When `complement_identity` is true, complements with I_3 at weight 1 - sum(w).
 *  When false, normalizes weights by sum(w). */
template <typename Scalar>
inline Matrix3<Scalar> frechetSO(
    const std::vector<Matrix3<Scalar>>& m,
    const std::vector<Scalar>& w,
    const int max_step = 30,
    const bool complement_identity = true) {
    if (m.size() != w.size()) {
        throw std::invalid_argument("frechetSO: matrices and weights must have the same length.");
    }
    const Matrix3<Scalar> I = Matrix3<Scalar>::Identity();
    if (m.empty()) return I;

    Scalar w_sum = static_cast<Scalar>(0);
    for (Scalar wi : w) w_sum += wi;
    std::vector<Scalar> w_eff = w;
    Scalar w0 = static_cast<Scalar>(0);
    if (complement_identity) {
        w0 = static_cast<Scalar>(1) - w_sum;
    } else {
        if (std::abs(w_sum) < static_cast<Scalar>(1e-12)) {
            throw std::invalid_argument("frechetSO: sum(weights) must be nonzero when complement_identity is false.");
        }
        for (Scalar& wi : w_eff) wi /= w_sum;
    }

    // Initialize from dominant nonzero weight (never a zero-weight element).
    Scalar max_abs = std::abs(w0);
    Matrix3<Scalar> Z = I;
    bool picked = (max_abs > static_cast<Scalar>(0));
    for (std::size_t j = 0; j < m.size(); ++j) {
        const Scalar aw = std::abs(w_eff[j]);
        if (aw > max_abs || !picked) {
            if (aw > static_cast<Scalar>(0)) {
                max_abs = aw;
                Z = m[j];
                picked = true;
            }
        }
    }

    const Scalar tol2 = epsilon<Scalar>() * epsilon<Scalar>();
    for (int step = 0; step < max_step; ++step) {
        const Matrix3<Scalar> ZT = Z.transpose();
        Matrix3<Scalar> W = Matrix3<Scalar>::Zero();
        for (std::size_t j = 0; j < m.size(); ++j) {
            if (w_eff[j] != static_cast<Scalar>(0)) {
                const Matrix3<Scalar> rel = ZT * m[j];
                W += w_eff[j] * logSO<Scalar>(rel);
            }
        }
        if (w0 != static_cast<Scalar>(0)) {
            const Matrix3<Scalar> zt_mat = ZT;
            W += w0 * logSO<Scalar>(zt_mat);
        }
        W = detail::skewPart(W);
        if (W.squaredNorm() < tol2) break;
        Z = Z * expSO<Scalar>(W);
    }
    return Z;
}

/** Weighted affine-invariant Riemannian Frechet (Karcher) mean on Sym+(3).
 *  Uses Log-Euclidean initialization and Armijo backtracking for global convergence. */
template <typename Scalar>
inline Matrix3<Scalar> frechetSym(
    const std::vector<Matrix3<Scalar>>& m,
    const std::vector<Scalar>& w,
    const int max_step = 30,
    const bool complement_identity = true) {
    if (m.size() != w.size()) {
        throw std::invalid_argument("frechetSym: matrices and weights must have the same length.");
    }
    const Matrix3<Scalar> I = Matrix3<Scalar>::Identity();
    if (m.empty()) return I;

    Scalar w_sum = static_cast<Scalar>(0);
    for (Scalar wi : w) w_sum += wi;
    std::vector<Scalar> w_eff = w;
    Scalar w0 = static_cast<Scalar>(0);
    if (complement_identity) {
        w0 = static_cast<Scalar>(1) - w_sum;
    } else {
        if (std::abs(w_sum) < static_cast<Scalar>(1e-12)) {
            throw std::invalid_argument("frechetSym: sum(weights) must be nonzero when complement_identity is false.");
        }
        for (Scalar& wi : w_eff) wi /= w_sum;
    }

    bool all_nonneg = (w0 >= static_cast<Scalar>(0));
    Matrix3<Scalar> log_init = Matrix3<Scalar>::Zero();
    std::vector<Matrix3<Scalar>> sym_m(m.size());
    for (std::size_t j = 0; j < m.size(); ++j) {
        sym_m[j] = detail::symPart(m[j]);
        if (w_eff[j] < static_cast<Scalar>(0)) all_nonneg = false;
        if (w_eff[j] != static_cast<Scalar>(0)) {
            log_init += w_eff[j] * logSym<Scalar>(sym_m[j]);
        }
    }
    Matrix3<Scalar> Z = expSym<Scalar>(detail::symPart(log_init));

    auto eval_grad_and_obj = [&](const Matrix3<Scalar>& cur, Matrix3<Scalar>& W_out, Matrix3<Scalar>& Zh_out, Scalar& obj_out) {
        const Matrix3<Scalar> logZ = logSym<Scalar>(cur);
        Zh_out = expSym<Scalar>(static_cast<Scalar>(0.5) * logZ);
        const Matrix3<Scalar> Zih = expSym<Scalar>(static_cast<Scalar>(-0.5) * logZ);
        W_out = Matrix3<Scalar>::Zero();
        obj_out = static_cast<Scalar>(0);
        for (std::size_t j = 0; j < sym_m.size(); ++j) {
            if (w_eff[j] != static_cast<Scalar>(0)) {
                const Matrix3<Scalar> inner = detail::symPart(Zih * sym_m[j] * Zih);
                const Matrix3<Scalar> L = logSym<Scalar>(inner);
                W_out += w_eff[j] * L;
                obj_out += w_eff[j] * L.squaredNorm();
            }
        }
        if (w0 != static_cast<Scalar>(0)) {
            W_out -= w0 * logZ;
            obj_out += w0 * logZ.squaredNorm();
        }
        W_out = detail::symPart(W_out);
    };

    const Scalar tol2 = epsilon<Scalar>() * epsilon<Scalar>();
    for (int step = 0; step < max_step; ++step) {
        Matrix3<Scalar> W, Zh;
        Scalar obj;
        eval_grad_and_obj(Z, W, Zh, obj);
        const Scalar g2 = W.squaredNorm();
        if (g2 < tol2) break;

        if (all_nonneg) {
            Scalar alpha = static_cast<Scalar>(1);
            bool accepted = false;
            Matrix3<Scalar> best_Z = Z;
            Scalar best_obj = obj;
            for (int ls = 0; ls < 12; ++ls) {
                const Matrix3<Scalar> cand = detail::symPart(Zh * expSym<Scalar>(alpha * W) * Zh);
                Matrix3<Scalar> Wc, Zhc;
                Scalar objc;
                eval_grad_and_obj(cand, Wc, Zhc, objc);
                if (objc < best_obj) {
                    best_obj = objc;
                    best_Z = cand;
                }
                if (objc <= obj - static_cast<Scalar>(1e-4) * alpha * g2 ||
                    (g2 < static_cast<Scalar>(1e-10) && Wc.squaredNorm() < g2)) {
                    Z = cand;
                    accepted = true;
                    break;
                }
                alpha *= static_cast<Scalar>(0.5);
            }
            if (!accepted) {
                if (best_obj < obj) Z = best_Z;
                else break;
            }
        } else {
            const Matrix3<Scalar> cand = detail::symPart(Zh * expSym<Scalar>(W) * Zh);
            Matrix3<Scalar> Wc, Zhc;
            Scalar objc;
            eval_grad_and_obj(cand, Wc, Zhc, objc);
            if (Wc.squaredNorm() <= g2) {
                Z = cand;
            } else {
                Z = detail::symPart(Zh * expSym<Scalar>(static_cast<Scalar>(0.5) * W) * Zh);
            }
        }
    }
    return Z;
}

/** Blend matrices linearly without identity complement. */
template <typename T>
inline T blendMat(const std::vector<T>& A, const std::vector<double>& weight) {
    if (A.size() != weight.size()) {
        throw std::invalid_argument("blendMat: matrices and weights must have the same length.");
    }
    T X = T::Zero();
    for (std::size_t i = 0; i < A.size(); ++i) {
        X += static_cast<typename T::Scalar>(weight[i]) * A[i];
    }
    return X;
}

/** Blend matrices linearly; complements with Identity if sum(weight) != 1. */
template <typename T>
inline T blendMatLin(const std::vector<T>& A, const std::vector<double>& weight) {
    if (A.size() != weight.size()) {
        throw std::invalid_argument("blendMatLin: matrices and weights must have the same length.");
    }
    T X = T::Zero();
    double sum = 0.0;
    for (std::size_t i = 0; i < A.size(); ++i) {
        X += static_cast<typename T::Scalar>(weight[i]) * A[i];
        sum += weight[i];
    }
    X += static_cast<typename T::Scalar>(1.0 - sum) * T::Identity();
    return X;
}

/** Sign-invariant hemisphere-aligned blending of unit quaternions stored as (x, y, z, w).
 *  Canonicalizes inputs before reference alignment so flipping any input sign (even when
 *  orthogonal to the reference) leaves the blended rotation unchanged. */
inline Vector4d blendQuat(const std::vector<Vector4d>& A, const std::vector<double>& weight) {
    if (A.size() != weight.size()) {
        throw std::invalid_argument("blendQuat: quaternions and weights must have the same length.");
    }
    const Vector4d id_q(0.0, 0.0, 0.0, 1.0);
    if (A.empty()) return id_q;

    std::vector<Vector4d> qc(A.size());
    double sum = 0.0;
    double max_abs_w = -1.0;
    std::size_t ref_idx = 0;
    for (std::size_t i = 0; i < A.size(); ++i) {
        qc[i] = detail::canonicalQuatXYZW<double>(A[i]);
        sum += weight[i];
        const double aw = std::abs(weight[i]);
        if (aw > max_abs_w) {
            max_abs_w = aw;
            ref_idx = i;
        }
    }
    const double w0 = 1.0 - sum;
    const Vector4d q_ref = (std::abs(w0) >= max_abs_w) ? id_q : qc[ref_idx];

    Vector4d X = Vector4d::Zero();
    for (std::size_t i = 0; i < qc.size(); ++i) {
        const double dp = qc[i].dot(q_ref);
        const Vector4d qi = (dp < -1e-15) ? Vector4d(-qc[i]) : qc[i];
        X += weight[i] * qi;
    }
    const double id_dp = id_q.dot(q_ref);
    const Vector4d id_aligned = (id_dp < -1e-15) ? Vector4d(-id_q) : id_q;
    X += w0 * id_aligned;

    const double n = X.norm();
    return (n < 1e-12) ? id_q : detail::canonicalQuatXYZW<double>(X / n);
}

/** Scale-safe general N x N polar decomposition m = S * R (legacy signature, float). */
inline void polarN(const MatrixXf& m, MatrixXf& S, MatrixXf& R) {
    const float rms = m.norm() / std::sqrt(static_cast<float>(std::max<Eigen::Index>(1, m.rows())));
    if (!(rms > 0.0f) || !std::isfinite(rms)) {
        throw std::domain_error("polarN requires a finite nonsingular matrix with positive determinant.");
    }
    const MatrixXf ms = m / rms;
    if (!(ms.determinant() > 0.0f)) {
        throw std::domain_error("polarN requires positive determinant.");
    }
    Eigen::JacobiSVD<MatrixXf> svd(ms, Eigen::ComputeFullU | Eigen::ComputeFullV);
    MatrixXf U = svd.matrixU();
    MatrixXf V = svd.matrixV();
    VectorXf s = svd.singularValues();
    if ((U * V.transpose()).determinant() < 0.0f) {
        U.col(U.cols() - 1) = -U.col(U.cols() - 1);
        s[s.size() - 1] = -s[s.size() - 1];
    }
    R = U * V.transpose();
    const MatrixXf M0 = rms * (U * s.asDiagonal() * U.transpose());
    S = 0.5f * (M0 + M0.transpose());
}

// ============================================================================
// CANONICAL COLUMN-VECTOR CONVENTION NAMESPACE (p_col' = M_col * p_col)
//   - Matches Kaji & Ochiai (SIAM J. Imaging Sciences 2016)
//   - Translation in right column M(0..2, 3)
//   - Right polar decomposition A_col = R_col * S
// ============================================================================

namespace Col {

/** Compose 4x4 column-vector affine matrix from 3x3 linear part and 3D translation. */
template <typename Scalar>
inline Matrix4<Scalar> pad(const Matrix3<Scalar>& m, const Vector3<Scalar>& t, const Scalar br = static_cast<Scalar>(1)) {
    Matrix4<Scalar> aff;
    aff << m(0, 0), m(0, 1), m(0, 2), t[0],
           m(1, 0), m(1, 1), m(1, 2), t[1],
           m(2, 0), m(2, 1), m(2, 2), t[2],
           static_cast<Scalar>(0), static_cast<Scalar>(0), static_cast<Scalar>(0), br;
    return aff;
}

inline Matrix4d pad(const Matrix3d& m, const Vector3d& t, const double br = 1.0) {
    return pad<double>(m, t, br);
}

/** Compose homogeneous column 4-vector (v; 1). */
template <typename Scalar>
inline Vector4<Scalar> pad(const Vector3<Scalar>& v) {
    return Vector4<Scalar>(v[0], v[1], v[2], static_cast<Scalar>(1));
}

inline Vector4d pad(const Vector3d& v) {
    return Vector4d(v[0], v[1], v[2], 1.0);
}

/** Extract 3x3 linear block from a 4x4 affine matrix. */
template <typename Scalar>
inline Matrix3<Scalar> linearPart(const Matrix4<Scalar>& m) {
    return m.template block<3, 3>(0, 0);
}

inline Matrix3d linearPart(const Matrix4d& m) {
    return linearPart<double>(m);
}

/** Extract 3D translation vector from right column of a column-vector affine matrix. */
template <typename Scalar>
inline Vector3<Scalar> transPart(const Matrix4<Scalar>& m) {
    return Vector3<Scalar>(m(0, 3), m(1, 3), m(2, 3));
}

inline Vector3d transPart(const Matrix4d& m) {
    return transPart<double>(m);
}

/** Apply a column-vector 4x4 affine matrix to a 3D point: p' = A * p + t. */
template <typename Scalar>
inline Vector3<Scalar> transformPoint(const Matrix4<Scalar>& m, const Vector3<Scalar>& p) {
    return linearPart<Scalar>(m) * p + transPart<Scalar>(m);
}

inline Vector3d transformPoint(const Matrix4d& m, const Vector3d& p) {
    return transformPoint<double>(m, p);
}

using ::AffineLib::BlendMode;
using ::AffineLib::blendMat;
using ::AffineLib::blendMatLin;
using ::AffineLib::blendQuat;
using ::AffineLib::expDiag;
using ::AffineLib::expSO;
using ::AffineLib::expSym;
using ::AffineLib::expSymDiag;
using ::AffineLib::expTaylor;
using ::AffineLib::frechetSO;
using ::AffineLib::frechetSym;
using ::AffineLib::hatSO;
using ::AffineLib::hatSym;
using ::AffineLib::logDiag;
using ::AffineLib::logSO;
using ::AffineLib::logSOc;
using ::AffineLib::logSym;
using ::AffineLib::logSymDiag;
using ::AffineLib::logTaylor;
using ::AffineLib::veeSO;
using ::AffineLib::veeSym;

/** Exponential map exp: se(3) -> SE(3) in column-vector convention. */
template <typename Scalar>
inline Matrix4<Scalar> expSE(const Matrix4<Scalar>& mm) {
    const Matrix3<Scalar> X = mm.template block<3, 3>(0, 0);
    const Vector3<Scalar> v(mm(0, 3), mm(1, 3), mm(2, 3));
    const Matrix3<Scalar> R = expSO<Scalar>(X);
    const Matrix3<Scalar> V = detail::leftJacobianSO3<Scalar>(X);
    return pad<Scalar>(R, V * v, static_cast<Scalar>(1));
}

inline Matrix4d expSE(const Matrix4d& mm) {
    return expSE<double>(mm);
}

/** Continuous logarithm log: SE(3) -> se(3) in column-vector convention.
 *  Selects rotation branch by angular proximity to P. If the selected 2*pi*k branch
 *  cannot reproduce the translation component t (incompatible perpendicular translation),
 *  falls back cleanly to the principal branch so expSE(logSEc(SE, P)) == SE. */
template <typename Scalar>
inline Matrix4<Scalar> logSEc(const Matrix4<Scalar>& mm, const Matrix4<Scalar>& P = Matrix4<Scalar>::Zero()) {
    const Matrix3<Scalar> R = mm.template block<3, 3>(0, 0);
    const Vector3<Scalar> t = transPart<Scalar>(mm);
    const Matrix3<Scalar> Xc = logSOc<Scalar>(R, P.template block<3, 3>(0, 0));
    const Vector3<Scalar> wc = veeSO<Scalar>(Xc);
    const Scalar th = wc.norm();
    const Scalar tol = std::is_same_v<Scalar, float> ? static_cast<Scalar>(1e-4f) : static_cast<Scalar>(1e-7);
    const Scalar scale_t = static_cast<Scalar>(1) + t.norm();

    if (th < smallAngleThreshold<Scalar>()) {
        return pad<Scalar>(Xc, detail::solveLeftJacobianInvCol<Scalar>(Xc, t), static_cast<Scalar>(0));
    }
    const Scalar s_half = std::sin(static_cast<Scalar>(0.5) * th);
    if (std::abs(s_half) < static_cast<Scalar>(1e-6)) {
        const Vector3<Scalar> u = wc / th;
        const Vector3<Scalar> t_perp = t - u.dot(t) * u;
        if (t_perp.norm() <= tol * scale_t) {
            const Vector3<Scalar> vp = transPart<Scalar>(P);
            const Vector3<Scalar> vc = u.dot(t) * u + (vp - u.dot(vp) * u);
            return pad<Scalar>(Xc, vc, static_cast<Scalar>(0));
        }
        const Matrix3<Scalar> X0 = logSO<Scalar>(R);
        return pad<Scalar>(X0, detail::solveLeftJacobianInvCol<Scalar>(X0, t), static_cast<Scalar>(0));
    }
    const Vector3<Scalar> vc = detail::solveLeftJacobianInvCol<Scalar>(Xc, t);
    const Matrix4<Scalar> xi_c = pad<Scalar>(Xc, vc, static_cast<Scalar>(0));
    if (std::abs(s_half) < static_cast<Scalar>(1e-2)) {
        if ((expSE<Scalar>(xi_c) - mm).norm() > tol * scale_t) {
            const Matrix3<Scalar> X0 = logSO<Scalar>(R);
            return pad<Scalar>(X0, detail::solveLeftJacobianInvCol<Scalar>(X0, t), static_cast<Scalar>(0));
        }
    }
    return xi_c;
}

inline Matrix4d logSEc(const Matrix4d& mm, const Matrix4d& P = Matrix4d::Zero()) {
    return logSEc<double>(mm, P);
}

/** Principal logarithm log: SE(3) -> se(3) in column-vector convention. */
template <typename Scalar>
inline Matrix4<Scalar> logSE(const Matrix4<Scalar>& mm) {
    return logSEc<Scalar>(mm, Matrix4<Scalar>::Zero());
}

inline Matrix4d logSE(const Matrix4d& mm) {
    return logSE<double>(mm);
}

/** Parametrisation map for GL+(3) in column-vector convention: A = R * exp(logS).
 *  Scale-safe with automatic SVD fallback for ill-conditioned matrices. */
template <typename Scalar>
inline void parametriseGL(const Matrix3<Scalar>& m, Matrix3<Scalar>& logS, Matrix3<Scalar>& R) {
    Scalar scale;
    const Matrix3<Scalar> ms = detail::mat3ScaleCheck<Scalar>(m, scale);
    if (!(ms.determinant() > static_cast<Scalar>(0))) {
        throw std::domain_error("parametriseGL requires positive determinant.");
    }
    const Matrix3<Scalar> gram = detail::symPart(ms.transpose() * ms);
    const Scalar gram_thresh = std::is_same_v<Scalar, float> ? static_cast<Scalar>(1e-2f) : static_cast<Scalar>(1e-6);
    Eigen::SelfAdjointEigenSolver<Matrix3<Scalar>> es(gram, Eigen::EigenvaluesOnly);
    Vector3<Scalar> ev = es.eigenvalues();
    detail::sort3(ev);
    if (!(ev[0] > gram_thresh)) {
        detail::svdRightLogSAndR<Scalar>(ms, scale, logS, R);
        return;
    }
    Vector3<Scalar> lam_g;
    const Matrix3<Scalar> log_s_scaled = static_cast<Scalar>(0.5) * logSym<Scalar>(gram, lam_g);
    const Matrix3<Scalar> R_cand = ms * expSym<Scalar>(-log_s_scaled);
    if ((R_cand.transpose() * R_cand - Matrix3<Scalar>::Identity()).norm() > static_cast<Scalar>(1e-4)) {
        detail::svdRightLogSAndR<Scalar>(ms, scale, logS, R);
        return;
    }
    logS = log_s_scaled + std::log(scale) * Matrix3<Scalar>::Identity();
    R = R_cand;
}

/** Right polar decomposition m = R * S via spectral parametrisation map (with SVD fallback). */
template <typename Scalar>
inline void polarByParam(const Matrix3<Scalar>& m, Matrix3<Scalar>& S, Matrix3<Scalar>& R) {
    Scalar scale;
    const Matrix3<Scalar> ms = detail::mat3ScaleCheck<Scalar>(m, scale);
    if (!(ms.determinant() > static_cast<Scalar>(0))) {
        throw std::domain_error("polarByParam requires positive determinant.");
    }
    const Matrix3<Scalar> gram = detail::symPart(ms.transpose() * ms);
    const Scalar gram_thresh = std::is_same_v<Scalar, float> ? static_cast<Scalar>(1e-2f) : static_cast<Scalar>(1e-6);
    Eigen::SelfAdjointEigenSolver<Matrix3<Scalar>> es(gram, Eigen::EigenvaluesOnly);
    Vector3<Scalar> ev = es.eigenvalues();
    detail::sort3(ev);
    if (!(ev[0] > gram_thresh)) {
        detail::svdRightPolar<Scalar>(ms, scale, S, R);
        return;
    }
    Vector3<Scalar> lam_g;
    const Matrix3<Scalar> log_s_scaled = static_cast<Scalar>(0.5) * logSym<Scalar>(gram, lam_g);
    const Matrix3<Scalar> S_cand = expSym<Scalar>(log_s_scaled);
    const Matrix3<Scalar> R_cand = ms * expSym<Scalar>(-log_s_scaled);
    if ((R_cand.transpose() * R_cand - Matrix3<Scalar>::Identity()).norm() > static_cast<Scalar>(1e-4)) {
        detail::svdRightPolar<Scalar>(ms, scale, S, R);
        return;
    }
    S = detail::symPart(scale * S_cand);
    R = R_cand;
}

/** Right polar decomposition m = R * S via SVD (column convention). */
template <typename Scalar>
inline void polarBySVD(const Matrix3<Scalar>& m, Matrix3<Scalar>& S, Matrix3<Scalar>& R) {
    Scalar scale;
    const Matrix3<Scalar> ms = detail::mat3ScaleCheck<Scalar>(m, scale);
    detail::svdRightPolar<Scalar>(ms, scale, S, R);
}

/** Right polar decomposition m = R * S by scaled Higham iteration (scale-safe). */
template <typename Scalar>
inline int polarHigham(const Matrix3<Scalar>& m, Matrix3<Scalar>& S, Matrix3<Scalar>& R, const int max_iter = 50) {
    Scalar scale;
    Matrix3<Scalar> Curr = detail::mat3ScaleCheck<Scalar>(m, scale);
    if (!(Curr.determinant() > static_cast<Scalar>(0))) {
        throw std::domain_error("polarHigham requires positive determinant.");
    }
    Matrix3<Scalar> Prev;
    int iter = 0;
    const Scalar tol = epsilon<Scalar>();
    do {
        const Matrix3<Scalar> Ad = Curr.inverse().transpose();
        const Scalar nad1 = Ad.cwiseAbs().colwise().sum().maxCoeff();
        const Scalar nadi = Ad.cwiseAbs().rowwise().sum().maxCoeff();
        const Scalar na1 = Curr.cwiseAbs().colwise().sum().maxCoeff();
        const Scalar nai = Curr.cwiseAbs().rowwise().sum().maxCoeff();
        const Scalar gamma = std::sqrt(std::sqrt((nad1 / na1) * (nadi / nai)));
        Prev = Curr;
        Curr = (static_cast<Scalar>(0.5) * gamma) * Curr + (static_cast<Scalar>(0.5) / gamma) * Ad;
        ++iter;
    } while (iter < max_iter && (Prev - Curr).template lpNorm<1>() > tol * Prev.template lpNorm<1>());
    R = Curr;
    S = detail::symPart(Curr.transpose() * m);
    return iter;
}

/** 12D Euclidean parametrization Phi: Aff+(3) -> R^12 (column-vector convention). */
template <typename Scalar>
inline Vector12<Scalar> parametriseAff(
    const Matrix4<Scalar>& aff,
    const BlendMode mode = BlendMode::SSE,
    const Matrix4<Scalar>& prev_log_se = Matrix4<Scalar>::Zero(),
    const Matrix3<Scalar>& prev_log_r = Matrix3<Scalar>::Zero()) {
    Matrix3<Scalar> logS, R;
    parametriseGL<Scalar>(linearPart<Scalar>(aff), logS, R);
    Vector12<Scalar> vec;
    vec.template head<6>() = veeSym<Scalar>(logS);
    if (mode == BlendMode::SSE) {
        const Matrix4<Scalar> SE = pad<Scalar>(R, transPart<Scalar>(aff), static_cast<Scalar>(1));
        const Matrix4<Scalar> lSE = logSEc<Scalar>(SE, prev_log_se);
        vec.template segment<3>(6) = veeSO<Scalar>(linearPart<Scalar>(lSE));
        vec.template tail<3>() = transPart<Scalar>(lSE);
    } else if (mode == BlendMode::SRL) {
        const Matrix3<Scalar> lR = logSOc<Scalar>(R, prev_log_r);
        vec.template segment<3>(6) = veeSO<Scalar>(lR);
        vec.template tail<3>() = transPart<Scalar>(aff);
    } else {
        throw std::invalid_argument("parametriseAff supports BlendMode::SSE and BlendMode::SRL.");
    }
    return vec;
}

/** Inverse 12D parametrization Phi^{-1}: R^12 -> Aff+(3) (column-vector convention). */
template <typename Scalar>
inline Matrix4<Scalar> unparametriseAff(
    const Vector12<Scalar>& vec,
    const BlendMode mode = BlendMode::SSE) {
    const Matrix3<Scalar> logS = hatSym<Scalar>(vec.template head<6>());
    const Matrix3<Scalar> S = expSym<Scalar>(logS);
    const Matrix3<Scalar> X = hatSO<Scalar>(vec.template segment<3>(6));
    const Vector3<Scalar> v = vec.template tail<3>();
    if (mode == BlendMode::SSE) {
        const Matrix4<Scalar> lSE = pad<Scalar>(X, v, static_cast<Scalar>(0));
        return expSE<Scalar>(lSE) * pad<Scalar>(S, Vector3<Scalar>::Zero(), static_cast<Scalar>(1));
    } else if (mode == BlendMode::SRL) {
        const Matrix3<Scalar> R = expSO<Scalar>(X);
        return pad<Scalar>(R * S, v, static_cast<Scalar>(1));
    }
    throw std::invalid_argument("unparametriseAff supports BlendMode::SSE and BlendMode::SRL.");
}

/** Weighted N-way blending of 3D affine transformations (column-vector convention). */
inline Matrix4d blendAff(
    const std::vector<Matrix4d>& affs,
    const std::vector<double>& weights,
    const BlendMode mode = BlendMode::SSE,
    const bool consistent_rotation = true) {
    if (affs.size() != weights.size()) {
        throw std::invalid_argument("blendAff: affs and weights must have the same length.");
    }
    if (affs.empty()) return Matrix4d::Identity();
    if (mode == BlendMode::Linear) {
        return blendMatLin(affs, weights);
    }

    const std::size_t n = affs.size();
    std::vector<Matrix3d> logS_list(n), R_list(n);
    std::vector<Vector3d> t_list(n);
    for (std::size_t i = 0; i < n; ++i) {
        parametriseGL<double>(linearPart<double>(affs[i]), logS_list[i], R_list[i]);
        t_list[i] = transPart<double>(affs[i]);
    }

    if (mode == BlendMode::SSE) {
        Matrix4d prev_lse = Matrix4d::Zero();
        Matrix3d logS_b = Matrix3d::Zero();
        Matrix4d logSE_b = Matrix4d::Zero();
        for (std::size_t i = 0; i < n; ++i) {
            const Matrix4d SE = pad<double>(R_list[i], t_list[i], 1.0);
            const Matrix4d lSE = logSEc<double>(SE, consistent_rotation ? prev_lse : Matrix4d::Zero());
            if (consistent_rotation) prev_lse = lSE;
            logS_b += weights[i] * logS_list[i];
            logSE_b += weights[i] * lSE;
        }
        return expSE<double>(logSE_b) * pad<double>(expSym<double>(logS_b), Vector3d::Zero(), 1.0);
    }

    if (mode == BlendMode::SRL) {
        Matrix3d prev_lr = Matrix3d::Zero();
        Matrix3d logS_b = Matrix3d::Zero();
        Matrix3d logR_b = Matrix3d::Zero();
        Vector3d t_b = Vector3d::Zero();
        for (std::size_t i = 0; i < n; ++i) {
            const Matrix3d lR = logSOc<double>(R_list[i], consistent_rotation ? prev_lr : Matrix3d::Zero());
            if (consistent_rotation) prev_lr = lR;
            logS_b += weights[i] * logS_list[i];
            logR_b += weights[i] * lR;
            t_b += weights[i] * t_list[i];
        }
        return pad<double>(expSO<double>(logR_b) * expSym<double>(logS_b), t_b, 1.0);
    }

    if (mode == BlendMode::FrechetSRL) {
        Matrix3d logS_b = Matrix3d::Zero();
        Vector3d t_b = Vector3d::Zero();
        for (std::size_t i = 0; i < n; ++i) {
            logS_b += weights[i] * logS_list[i];
            t_b += weights[i] * t_list[i];
        }
        const Matrix3d R_b = frechetSO<double>(R_list, weights, 30, true);
        return pad<double>(R_b * expSym<double>(logS_b), t_b, 1.0);
    }

    if (mode == BlendMode::QuatLinear) {
        std::vector<Matrix3d> S_list(n);
        std::vector<Vector4d> Q_list(n);
        Vector3d t_b = Vector3d::Zero();
        for (std::size_t i = 0; i < n; ++i) {
            S_list[i] = expSym<double>(logS_list[i]);
            Q_list[i] = detail::quatXYZWFromRotation<double>(R_list[i]);
            t_b += weights[i] * t_list[i];
        }
        const Matrix3d S_b = blendMatLin(S_list, weights);
        const Matrix3d R_b = detail::rotationToMatrixFromQuatXYZW<double>(blendQuat(Q_list, weights));
        return pad<double>(R_b * S_b, t_b, 1.0);
    }

    throw std::invalid_argument("Unsupported BlendMode.");
}

/** 2-pose interpolation between M0 and M1 at parameter t (column-vector convention). */
inline Matrix4d lerpAff(
    const Matrix4d& M0,
    const Matrix4d& M1,
    const double t,
    const BlendMode mode = BlendMode::SSE,
    const bool consistent_rotation = true) {
    return ::AffineLib::Col::blendAff({M0, M1}, {1.0 - t, t}, mode, consistent_rotation);
}

} // namespace Col

// ============================================================================
// DEFAULT NAMESPACE: ROW-VECTOR CONVENTION (p_row' = p_row * M_row)
//   - Translation in bottom row M(3, 0..2)
//   - Left polar decomposition A = S * R
//   - Implemented via exact transpose delegation to `AffineLib::Col`
//     so M_col = M_row^T and blend_col(w) = blend_row(w)^T hold identically
//     even at exact half-turns (theta = pi).
// ============================================================================

/** Compose 4x4 row-vector affine matrix from 3x3 linear part and 3D translation. */
template <typename Scalar>
inline Matrix4<Scalar> pad(const Matrix3<Scalar>& m, const Vector3<Scalar>& l, const Scalar br = static_cast<Scalar>(1)) {
    Matrix4<Scalar> aff;
    aff << m(0, 0), m(0, 1), m(0, 2), static_cast<Scalar>(0),
           m(1, 0), m(1, 1), m(1, 2), static_cast<Scalar>(0),
           m(2, 0), m(2, 1), m(2, 2), static_cast<Scalar>(0),
           l[0],    l[1],    l[2],    br;
    return aff;
}

inline Matrix4d pad(const Matrix3d& m, const Vector3d& l, const double br = 1.0) {
    return pad<double>(m, l, br);
}

/** Compose homogeneous row 4-vector (v, 1). */
template <typename Scalar>
inline RowVector4<Scalar> pad(const Vector3<Scalar>& v) {
    return RowVector4<Scalar>(v[0], v[1], v[2], static_cast<Scalar>(1));
}

inline RowVector4d pad(const Vector3d& v) {
    return RowVector4d(v[0], v[1], v[2], 1.0);
}

/** Extract 3x3 linear block from a 4x4 affine matrix. */
template <typename Scalar>
inline Matrix3<Scalar> linearPart(const Matrix4<Scalar>& m) {
    return m.template block<3, 3>(0, 0);
}

inline Matrix3d linearPart(const Matrix4d& m) {
    return linearPart<double>(m);
}

/** Extract 3D translation vector from bottom row of a row-vector affine matrix. */
template <typename Scalar>
inline Vector3<Scalar> transPart(const Matrix4<Scalar>& m) {
    return Vector3<Scalar>(m(3, 0), m(3, 1), m(3, 2));
}

inline Vector3d transPart(const Matrix4d& m) {
    return transPart<double>(m);
}

/** Apply a row-vector 4x4 affine matrix to a 3D point: p' = p * A + l. */
template <typename Scalar>
inline Vector3<Scalar> transformPoint(const Matrix4<Scalar>& m, const Vector3<Scalar>& p) {
    return (p.transpose() * linearPart<Scalar>(m)).transpose() + transPart<Scalar>(m);
}

inline Vector3d transformPoint(const Matrix4d& m, const Vector3d& p) {
    return transformPoint<double>(m, p);
}

/** Exponential map exp: se(3) -> SE(3) in row-vector convention (transpose of Col). */
template <typename Scalar>
inline Matrix4<Scalar> expSE(const Matrix4<Scalar>& mm) {
    const Matrix4<Scalar> mc = mm.transpose();
    return Col::expSE<Scalar>(mc).transpose();
}

inline Matrix4d expSE(const Matrix4d& mm) {
    return expSE<double>(mm);
}

/** Continuous logarithm log: SE(3) -> se(3) in row-vector convention (transpose of Col). */
template <typename Scalar>
inline Matrix4<Scalar> logSEc(const Matrix4<Scalar>& mm, const Matrix4<Scalar>& P = Matrix4<Scalar>::Zero()) {
    const Matrix4<Scalar> mc = mm.transpose();
    const Matrix4<Scalar> pc = P.transpose();
    return Col::logSEc<Scalar>(mc, pc).transpose();
}

inline Matrix4d logSEc(const Matrix4d& mm, const Matrix4d& P = Matrix4d::Zero()) {
    return logSEc<double>(mm, P);
}

/** Principal logarithm log: SE(3) -> se(3) in row-vector convention. */
template <typename Scalar>
inline Matrix4<Scalar> logSE(const Matrix4<Scalar>& mm) {
    return logSEc<Scalar>(mm, Matrix4<Scalar>::Zero());
}

inline Matrix4d logSE(const Matrix4d& mm) {
    return logSE<double>(mm);
}

/** Left polar decomposition m = U diag(s) U^T R by eigendecomposition (row convention). */
template <typename Scalar>
inline void polarDiag(const Matrix3<Scalar>& m, Matrix3<Scalar>& U, Vector3<Scalar>& s, Matrix3<Scalar>& R) {
    Scalar scale;
    const Matrix3<Scalar> ms = detail::mat3ScaleCheck<Scalar>(m, scale);
    if (!(ms.determinant() > static_cast<Scalar>(0))) {
        throw std::domain_error("polarDiag requires a nonsingular matrix with positive determinant.");
    }
    const Matrix3<Scalar> A = detail::symPart(ms * ms.transpose());
    Eigen::SelfAdjointEigenSolver<Matrix3<Scalar>> solver(A);
    const Vector3<Scalar> e = solver.eigenvalues();
    if (!(e[0] > static_cast<Scalar>(0))) {
        throw std::domain_error("polarDiag requires a nonsingular matrix with positive determinant.");
    }
    const Vector3<Scalar> ss = e.array().sqrt();
    U = solver.eigenvectors();
    const Vector3<Scalar> si = ss.array().inverse();
    R = U * si.asDiagonal() * U.transpose() * ms;
    s = scale * ss;
}

/** Left polar decomposition m = U diag(s) U^T R by SVD (row convention, scale-safe). */
template <typename Scalar>
inline void polarBySVD(const Matrix3<Scalar>& m, Matrix3<Scalar>& U, Vector3<Scalar>& s, Matrix3<Scalar>& R) {
    Scalar scale;
    const Matrix3<Scalar> ms = detail::mat3ScaleCheck<Scalar>(m, scale);
    Eigen::JacobiSVD<Matrix3<Scalar>> svd(ms, Eigen::ComputeFullU | Eigen::ComputeFullV);
    Matrix3<Scalar> Umat = svd.matrixU();
    Matrix3<Scalar> Vmat = svd.matrixV();
    Vector3<Scalar> sval = svd.singularValues();
    if ((Umat * Vmat.transpose()).determinant() < static_cast<Scalar>(0)) {
        Umat.col(2) = -Umat.col(2);
        sval[2] = -sval[2];
    }
    U = Umat;
    s = scale * sval;
    R = Umat * Vmat.transpose();
}

/** Left polar decomposition m = S * R via transpose of Col::polarByParam. */
template <typename Scalar>
inline void polarByParam(const Matrix3<Scalar>& m, Matrix3<Scalar>& S, Matrix3<Scalar>& R) {
    const Matrix3<Scalar> mt = m.transpose();
    Matrix3<Scalar> Rc;
    Col::polarByParam<Scalar>(mt, S, Rc);
    R = Rc.transpose();
}

/** Left polar decomposition m = S * R via transpose of Col::polarHigham. */
template <typename Scalar>
inline int polarHigham(const Matrix3<Scalar>& m, Matrix3<Scalar>& S, Matrix3<Scalar>& R, const int max_iter = 50) {
    const Matrix3<Scalar> mt = m.transpose();
    Matrix3<Scalar> Rc;
    const int iter = Col::polarHigham<Scalar>(mt, S, Rc, max_iter);
    R = Rc.transpose();
    return iter;
}

/** Parametrisation map for GL+(3) in row-vector convention: A = exp(logS) * R. */
template <typename Scalar>
inline void parametriseGL(const Matrix3<Scalar>& m, Matrix3<Scalar>& logS, Matrix3<Scalar>& R) {
    const Matrix3<Scalar> mt = m.transpose();
    Matrix3<Scalar> Rc;
    Col::parametriseGL<Scalar>(mt, logS, Rc);
    R = Rc.transpose();
}

/** 12D Euclidean parametrization Phi: Aff+(3) -> R^12 (row-vector convention).
 *  Layout: [veeSym(logS) (6), veeSO(omega_row) (3), v_trans (3)] where omega_row = -omega_col. */
template <typename Scalar>
inline Vector12<Scalar> parametriseAff(
    const Matrix4<Scalar>& aff,
    const BlendMode mode = BlendMode::SSE,
    const Matrix4<Scalar>& prev_log_se = Matrix4<Scalar>::Zero(),
    const Matrix3<Scalar>& prev_log_r = Matrix3<Scalar>::Zero()) {
    const Matrix4<Scalar> ac = aff.transpose();
    const Matrix4<Scalar> pse = prev_log_se.transpose();
    const Matrix3<Scalar> pr = prev_log_r.transpose();
    Vector12<Scalar> v = Col::parametriseAff<Scalar>(ac, mode, pse, pr);
    v.template segment<3>(6) = -v.template segment<3>(6);
    return v;
}

/** Inverse 12D parametrization Phi^{-1}: R^12 -> Aff+(3) (row-vector convention). */
template <typename Scalar>
inline Matrix4<Scalar> unparametriseAff(
    const Vector12<Scalar>& vec,
    const BlendMode mode = BlendMode::SSE) {
    Vector12<Scalar> vc = vec;
    vc.template segment<3>(6) = -vc.template segment<3>(6);
    return Col::unparametriseAff<Scalar>(vc, mode).transpose();
}

/** Weighted N-way blending of 3D affine transformations (row-vector convention). */
inline Matrix4d blendAff(
    const std::vector<Matrix4d>& affs,
    const std::vector<double>& weights,
    const BlendMode mode = BlendMode::SSE,
    const bool consistent_rotation = true) {
    if (affs.size() != weights.size()) {
        throw std::invalid_argument("blendAff: affs and weights must have the same length.");
    }
    std::vector<Matrix4d> cols(affs.size());
    for (std::size_t i = 0; i < affs.size(); ++i) cols[i] = affs[i].transpose();
    return Col::blendAff(cols, weights, mode, consistent_rotation).transpose();
}

/** 2-pose interpolation between M0 and M1 at parameter t (row-vector convention). */
inline Matrix4d lerpAff(
    const Matrix4d& M0,
    const Matrix4d& M1,
    const double t,
    const BlendMode mode = BlendMode::SSE,
    const bool consistent_rotation = true) {
    return ::AffineLib::blendAff({M0, M1}, {1.0 - t, t}, mode, consistent_rotation);
}

} // namespace AffineLib

#ifdef AFFINELIB_ENABLE_LEGACY_MACROS
#ifndef EPSILON
#define EPSILON 1e-14
#endif
#ifndef TOLERANCE
#define TOLERANCE 1e-4
#endif
#ifndef Id3
#define Id3 (::Eigen::Matrix3d::Identity())
#endif
#ifndef PRINT_MAT
#define PRINT_MAT(X) (std::cout << #X << ":\n" << (X) << std::endl << std::endl)
#endif
#endif
