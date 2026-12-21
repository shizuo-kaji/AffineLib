// Comprehensive C++17 unit test suite for AffineLib v0.4.0.
// Tests:
//   1. Legacy row-vector API compatibility (all 26 original functions)
//   2. Dedicated regression tests for all fixed numerical/math bugs
//   3. Exact transpose duality between AffineLib (row) and AffineLib::Col (col)
//   4. Cross-language golden_vectors.json verification (when path arg supplied)
//   5. Multi-TU ODR safety (links with test_odr_second_tu.cpp)

#include "affinelib.h"

#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <random>
#include <sstream>
#include <string>
#include <vector>

double affinelib_second_tu_smoke();

namespace {

int g_failures = 0;
int g_checks = 0;

void check_true(bool cond, const std::string& name, const std::string& detail = "") {
    ++g_checks;
    if (!cond) {
        ++g_failures;
        std::cerr << "[FAIL] " << name;
        if (!detail.empty()) std::cerr << ": " << detail;
        std::cerr << "\n";
    }
}

void check_near(double a, double b, double tol, const std::string& name) {
    ++g_checks;
    const double err = std::abs(a - b);
    if (!(err <= tol) || !std::isfinite(err)) {
        ++g_failures;
        std::cerr << "[FAIL] " << name << ": got=" << a << " expected=" << b
                  << " err=" << err << " tol=" << tol << "\n";
    }
}

template <typename DerivedA, typename DerivedB>
void check_mat_near(
    const Eigen::MatrixBase<DerivedA>& A,
    const Eigen::MatrixBase<DerivedB>& B,
    double tol,
    const std::string& name) {
    ++g_checks;
    const double err = (A - B).norm();
    if (!(err <= tol) || !std::isfinite(err)) {
        ++g_failures;
        std::cerr << "[FAIL] " << name << ": ||A-B||_F=" << err << " tol=" << tol << "\n";
    }
}

// ---------------------------------------------------------------------------
// Minimal JSON parser (zero dependencies) for reading golden_vectors.json
// ---------------------------------------------------------------------------
struct JsonVal {
    enum Type { Null, Bool, Num, Str, Arr, Obj } type = Null;
    bool b = false;
    double n = 0.0;
    std::string s;
    std::vector<JsonVal> a;
    std::vector<std::pair<std::string, JsonVal>> o;

    const JsonVal& at(const std::string& key) const {
        for (const auto& kv : o) {
            if (kv.first == key) return kv.second;
        }
        throw std::runtime_error("Missing JSON key: " + key);
    }
};

struct JsonParser {
    const std::string& src;
    std::size_t pos = 0;

    void ws() {
        while (pos < src.size() && std::isspace(static_cast<unsigned char>(src[pos]))) ++pos;
    }
    char peek() { ws(); return pos < src.size() ? src[pos] : '\0'; }
    char get() { ws(); return src[pos++]; }

    std::string parseString() {
        get(); // '"'
        std::string out;
        while (pos < src.size() && src[pos] != '"') {
            if (src[pos] == '\\') {
                ++pos;
                char c = src[pos++];
                if (c == 'n') out.push_back('\n');
                else if (c == 't') out.push_back('\t');
                else out.push_back(c);
            } else {
                out.push_back(src[pos++]);
            }
        }
        ++pos; // '"'
        return out;
    }

    JsonVal parse() {
        char c = peek();
        JsonVal v;
        if (c == '{') {
            v.type = JsonVal::Obj;
            get();
            if (peek() == '}') { get(); return v; }
            while (true) {
                std::string k = parseString();
                get(); // ':'
                v.o.emplace_back(std::move(k), parse());
                char d = get();
                if (d == '}') break;
            }
        } else if (c == '[') {
            v.type = JsonVal::Arr;
            get();
            if (peek() == ']') { get(); return v; }
            while (true) {
                v.a.push_back(parse());
                char d = get();
                if (d == ']') break;
            }
        } else if (c == '"') {
            v.type = JsonVal::Str;
            v.s = parseString();
        } else if (c == 't' || c == 'f') {
            v.type = JsonVal::Bool;
            if (src.compare(pos, 4, "true") == 0) { v.b = true; pos += 4; }
            else { v.b = false; pos += 5; }
        } else if (c == 'n') {
            v.type = JsonVal::Null;
            pos += 4;
        } else {
            v.type = JsonVal::Num;
            char* end = nullptr;
            v.n = std::strtod(src.c_str() + pos, &end);
            pos = static_cast<std::size_t>(end - src.c_str());
        }
        return v;
    }
};

Eigen::Matrix3d toMat3(const JsonVal& j) {
    Eigen::Matrix3d M;
    for (int r = 0; r < 3; ++r)
        for (int c = 0; c < 3; ++c)
            M(r, c) = j.a[r].a[c].n;
    return M;
}

Eigen::Matrix4d toMat4(const JsonVal& j) {
    Eigen::Matrix4d M;
    for (int r = 0; r < 4; ++r)
        for (int c = 0; c < 4; ++c)
            M(r, c) = j.a[r].a[c].n;
    return M;
}

Eigen::Vector3d toVec3(const JsonVal& j) {
    return Eigen::Vector3d(j.a[0].n, j.a[1].n, j.a[2].n);
}

Eigen::Vector4d toVec4(const JsonVal& j) {
    return Eigen::Vector4d(j.a[0].n, j.a[1].n, j.a[2].n, j.a[3].n);
}

Eigen::Matrix<double, 12, 1> toVec12(const JsonVal& j) {
    Eigen::Matrix<double, 12, 1> v;
    for (int i = 0; i < 12; ++i) v[i] = j.a[i].n;
    return v;
}

std::vector<double> toDoubleVec(const JsonVal& j) {
    std::vector<double> out;
    out.reserve(j.a.size());
    for (const auto& x : j.a) out.push_back(x.n);
    return out;
}

AffineLib::BlendMode parseMode(const std::string& s) {
    if (s == "sse") return AffineLib::BlendMode::SSE;
    if (s == "srl") return AffineLib::BlendMode::SRL;
    if (s == "frechet_srl") return AffineLib::BlendMode::FrechetSRL;
    if (s == "quat_linear") return AffineLib::BlendMode::QuatLinear;
    if (s == "linear") return AffineLib::BlendMode::Linear;
    throw std::runtime_error("Unknown blend mode: " + s);
}

void runGoldenTests(const std::string& path) {
    std::ifstream ifs(path);
    check_true(ifs.good(), "golden_vectors.json open", path);
    if (!ifs.good()) return;
    std::ostringstream oss;
    oss << ifs.rdbuf();
    const std::string content = oss.str();
    JsonParser parser{content};
    const JsonVal root = parser.parse();

    for (const auto& tc : root.at("so3_cases").a) {
        const std::string name = tc.at("name").s;
        const Eigen::Vector3d w = toVec3(tc.at("omega"));
        const Eigen::Matrix3d R = toMat3(tc.at("R"));
        const Eigen::Matrix3d logR = toMat3(tc.at("logR_principal"));
        check_mat_near(AffineLib::expSO(AffineLib::hatSO(w)), R, 1e-11, "golden expSO " + name);
        const Eigen::Matrix3d est_log = AffineLib::logSO(R);
        check_mat_near(AffineLib::expSO(est_log), R, 1e-11, "golden expSO(logSO) " + name);
        if (w.norm() < AffineLib::PI - 1e-3) {
            check_mat_near(est_log, logR, 1e-11, "golden logSO " + name);
        }
    }

    for (const auto& tc : root.at("soc_cases").a) {
        const std::string name = tc.at("name").s;
        const Eigen::Matrix3d R = toMat3(tc.at("R"));
        const Eigen::Matrix3d P = toMat3(tc.at("P"));
        const Eigen::Matrix3d expected = toMat3(tc.at("logR"));
        const Eigen::Matrix3d got = AffineLib::logSOc(R, P);
        check_mat_near(got, expected, 1e-11, "golden logSOc " + name);
        check_mat_near(AffineLib::expSO(got), R, 1e-11, "golden expSO(logSOc) " + name);
    }

    for (const auto& tc : root.at("se3_cases").a) {
        const std::string name = tc.at("name").s;
        const Eigen::Matrix4d xi_col = toMat4(tc.at("xi_col"));
        const Eigen::Matrix4d SE_col = toMat4(tc.at("SE_col"));
        const Eigen::Matrix4d P_col = toMat4(tc.at("P_col"));
        check_mat_near(AffineLib::Col::expSE(xi_col), SE_col, 1e-11, "golden col expSE " + name);
        const Eigen::Matrix4d log_col = AffineLib::Col::logSEc(SE_col, P_col);
        check_mat_near(log_col, xi_col, 1e-10, "golden col logSEc " + name);

        const Eigen::Matrix4d SE_row = SE_col.transpose();
        const Eigen::Matrix4d P_row = P_col.transpose();
        const Eigen::Matrix4d xi_row = xi_col.transpose();
        check_mat_near(AffineLib::expSE(xi_row), SE_row, 1e-11, "golden row expSE " + name);
        const Eigen::Matrix4d log_row = AffineLib::logSEc(SE_row, P_row);
        check_mat_near(AffineLib::expSE(log_row), SE_row, 1e-11, "golden row expSE(logSEc) " + name);
        check_mat_near(log_row, xi_row, 1e-10, "golden row logSEc " + name);
    }

    for (const auto& tc : root.at("sym_cases").a) {
        const std::string name = tc.at("name").s;
        const Eigen::Matrix3d L = toMat3(tc.at("logS"));
        const Eigen::Matrix3d S = toMat3(tc.at("S"));
        check_mat_near(AffineLib::expSym(L), S, 1e-10, "golden expSym " + name);
        Eigen::Vector3d lam;
        const Eigen::Matrix3d gotL = AffineLib::logSym(S, lam);
        check_mat_near(gotL, L, 1e-10, "golden logSym " + name);
    }

    for (const auto& tc : root.at("aff_cases").a) {
        const std::string name = tc.at("name").s;
        const Eigen::Matrix4d M_col = toMat4(tc.at("M_col"));
        const Eigen::Matrix<double, 12, 1> v_sse = toVec12(tc.at("vec12_sse_col"));
        const Eigen::Matrix<double, 12, 1> v_srl = toVec12(tc.at("vec12_srl_col"));
        const auto got_sse = AffineLib::Col::parametriseAff(M_col, AffineLib::BlendMode::SSE);
        const auto got_srl = AffineLib::Col::parametriseAff(M_col, AffineLib::BlendMode::SRL);
        check_mat_near(got_sse, v_sse, 1e-10, "golden col parametriseAff sse " + name);
        check_mat_near(got_srl, v_srl, 1e-10, "golden col parametriseAff srl " + name);
        check_mat_near(AffineLib::Col::unparametriseAff(got_sse, AffineLib::BlendMode::SSE), M_col, 1e-10, "golden col unparametrise sse " + name);
        check_mat_near(AffineLib::Col::unparametriseAff(got_srl, AffineLib::BlendMode::SRL), M_col, 1e-10, "golden col unparametrise srl " + name);
    }

    for (const auto& tc : root.at("frechet_sym_cases").a) {
        const std::string name = tc.at("name").s;
        std::vector<Eigen::Matrix3d> Ss;
        for (const auto& x : tc.at("matrices").a) Ss.push_back(toMat3(x));
        const auto w = toDoubleVec(tc.at("weights"));
        const Eigen::Matrix3d expected = toMat3(tc.at("mean"));
        const Eigen::Matrix3d got = AffineLib::frechetSym(Ss, w, 30, true);
        check_mat_near(got, expected, 1e-10, "golden frechetSym " + name);
    }

    for (const auto& tc : root.at("frechet_so_cases").a) {
        const std::string name = tc.at("name").s;
        std::vector<Eigen::Matrix3d> Rs;
        for (const auto& x : tc.at("matrices").a) Rs.push_back(toMat3(x));
        const auto w = toDoubleVec(tc.at("weights"));
        const Eigen::Matrix3d expected = toMat3(tc.at("mean"));
        const Eigen::Matrix3d got = AffineLib::frechetSO(Rs, w, 30, true);
        check_mat_near(got, expected, 1e-10, "golden frechetSO " + name);
    }

    for (const auto& tc : root.at("blend_cases").a) {
        const std::string name = tc.at("name").s;
        const auto mode = parseMode(tc.at("mode").s);
        const auto w = toDoubleVec(tc.at("weights"));
        const bool consistent = tc.at("consistent_rotation").b;
        std::vector<Eigen::Matrix4d> Ms_col, Ms_row;
        for (const auto& x : tc.at("M_col").a) {
            Eigen::Matrix4d M = toMat4(x);
            Ms_col.push_back(M);
            Ms_row.push_back(M.transpose());
        }
        const Eigen::Matrix4d expected_col = toMat4(tc.at("result_col"));
        const Eigen::Matrix4d expected_row = toMat4(tc.at("result_row"));
        check_mat_near(AffineLib::Col::blendAff(Ms_col, w, mode, consistent), expected_col, 1e-10, "golden col blend " + name);
        check_mat_near(AffineLib::blendAff(Ms_row, w, mode, consistent), expected_row, 1e-10, "golden row blend " + name);
    }

    for (const auto& tc : root.at("quat_cases").a) {
        const std::string name = tc.at("name").s;
        std::vector<Eigen::Vector4d> qs;
        for (const auto& x : tc.at("quats_xyzw").a) qs.push_back(toVec4(x));
        const auto w = toDoubleVec(tc.at("weights"));
        const Eigen::Vector4d expected = toVec4(tc.at("result_xyzw"));
        Eigen::Vector4d got = AffineLib::blendQuat(qs, w);
        if (got.dot(expected) < 0.0) got = -got;
        check_mat_near(got, expected, 1e-11, "golden blendQuat " + name);
    }
}

void runUnitAndRegressionTests() {
    using namespace AffineLib;

    // 1. ODR second TU smoke: diag(1,2,3) * (1,1,1) + (1,2,3) = (2,4,6), sum = 12
    check_near(affinelib_second_tu_smoke(), 12.0, 1e-12, "ODR second TU smoke");

    // 2. Pure translation bug regression (legacy logSEc returned 0!)
    {
        const Vector3d t(1.5, -2.3, 0.8);
        const Matrix4d T_row = pad(Matrix3d::Identity(), t, 1.0);
        const Matrix4d lT_row = logSEc(T_row);
        check_mat_near(transPart(lT_row), t, 1e-14, "row logSEc pure translation");
        check_mat_near(expSE(lT_row), T_row, 1e-14, "row expSE(logSEc) pure translation");

        const Matrix4d T_col = Col::pad(Matrix3d::Identity(), t, 1.0);
        const Matrix4d lT_col = Col::logSEc(T_col);
        check_mat_near(Col::transPart(lT_col), t, 1e-14, "col logSEc pure translation");
        check_mat_near(Col::expSE(lT_col), T_col, 1e-14, "col expSE(logSEc) pure translation");
    }

    // 3. logSOc(I, 2*pi*[u]_x) regression (legacy returned 4*pi^2 * [u]_x!)
    {
        const Vector3d u(1.0, 0.0, 0.0);
        const Matrix3d P = hatSO<double>(TWO_PI * u);
        const Matrix3d got = logSOc(Matrix3d::Identity(), P);
        check_near(veeSO(got).norm(), TWO_PI, 1e-12, "logSOc(I, 2*pi*u) norm");
        check_mat_near(got, P, 1e-12, "logSOc(I, 2*pi*u) exact");
    }

    // 4. Continuous SE(3) tracking 0 -> 4.5*pi hitting exact 0, pi, 2*pi, 3*pi, 4*pi
    {
        const Vector3d u = Vector3d(0.6, -0.8, 0.0).normalized();
        const Vector3d v_true(1.2, 0.7, -1.9);
        Matrix4d P = Matrix4d::Zero();
        for (int i = 0; i <= 45; ++i) {
            const double th = (static_cast<double>(i) / 10.0) * PI;
            const Matrix4d xi = Col::pad(hatSO<double>(th * u), v_true, 0.0);
            const Matrix4d SE = Col::expSE(xi);
            const Matrix4d est = Col::logSEc(SE, P);
            P = est;
            check_mat_near(Col::expSE(est), SE, 1e-12, "SE3 exact-step recon i=" + std::to_string(i));
            if (i > 0) {
                check_mat_near(est, xi, 1e-11, "SE3 exact-step track i=" + std::to_string(i));
            }
        }
    }

    // 5. Coalescing eigenvalues & integer-division regression in logSym / expSym
    {
        std::mt19937 rng(42);
        std::normal_distribution<double> nd(0.0, 1.0);
        Matrix3d G;
        for (int r = 0; r < 3; ++r)
            for (int c = 0; c < 3; ++c)
                G(r, c) = nd(rng);
        const Matrix3d Q = G.householderQr().householderQ();

        for (double d : {0.0, 1e-15, 1e-12, 1e-8, 1e-5, 1e-4, 1e-2}) {
            const Vector3d eigs(2.0 * (1.0 - d), 2.0, 2.0 * (1.0 + d));
            const Matrix3d S = 0.5 * (Q * eigs.asDiagonal() * Q.transpose() + (Q * eigs.asDiagonal() * Q.transpose()).transpose());
            const Matrix3d L_exact = 0.5 * (Q * eigs.array().log().matrix().asDiagonal() * Q.transpose() + (Q * eigs.array().log().matrix().asDiagonal() * Q.transpose()).transpose());
            Vector3d lam;
            const Matrix3d L_got = logSym(S, lam);
            check_mat_near(L_got, L_exact, 1e-12, "logSym coalescing d=" + std::to_string(d));
            check_mat_near(expSym(L_got, lam), S, 1e-12, "expSym(logSym) coalescing d=" + std::to_string(d));
            // Also test reversed eigenvalues passed to expSym!
            const Vector3d lam_rev(lam[2], lam[1], lam[0]);
            check_mat_near(expSym(L_got, lam_rev), S, 1e-12, "expSym reversed eigs d=" + std::to_string(d));
        }

        // Two equal eigenvalues + one distinct
        const Vector3d eigs2(1.0, 1.0, 5.0);
        const Matrix3d S2 = Q * eigs2.asDiagonal() * Q.transpose();
        const Matrix3d L2 = Q * eigs2.array().log().matrix().asDiagonal() * Q.transpose();
        check_mat_near(logSym(S2), L2, 1e-12, "logSym two-equal");
        check_mat_near(expSym(L2), S2, 1e-12, "expSym two-equal");

        // Float precision smoke
        const Matrix3f Qf = Q.cast<float>();
        const Matrix3f Lf = 0.5f * (Qf * Vector3f(-0.3f, 0.0f, 0.7f).asDiagonal() * Qf.transpose() +
                                    (Qf * Vector3f(-0.3f, 0.0f, 0.7f).asDiagonal() * Qf.transpose()).transpose());
        const Matrix3f Sf = expSym<float>(Lf);
        Vector3f lamf;
        check_mat_near(logSym<float>(Sf, lamf).cast<double>(), Lf.cast<double>(), 1e-5, "logSym/expSym float");
    }

    // 6. frechetSym on non-commuting SPD matrices (fixes expSO(W) bug!)
    {
        const Matrix3d R1 = expSO<double>(hatSO<double>(Vector3d(0.4, -0.3, 0.5)));
        const Matrix3d R2 = expSO<double>(hatSO<double>(Vector3d(-0.6, 0.2, 0.8)));
        const Matrix3d S1 = R1 * Vector3d(3.0, 0.7, 1.2).asDiagonal() * R1.transpose();
        const Matrix3d S2 = R2 * Vector3d(0.5, 2.5, 1.1).asDiagonal() * R2.transpose();
        const std::vector<Matrix3d> Ss{S1, S2};
        const std::vector<double> w{0.35, 0.65};
        const Matrix3d Z = frechetSym(Ss, w, 30, true);
        check_mat_near(Z, Z.transpose(), 1e-13, "frechetSym symmetric");
        Vector3d lamZ;
        const Matrix3d logZ = logSym(Z, lamZ);
        const Matrix3d Zih = expSym<double>(-0.5 * logZ, -0.5 * lamZ, true);
        const Matrix3d grad = w[0] * logSym(0.5 * (Zih * S1 * Zih + (Zih * S1 * Zih).transpose())) +
                              w[1] * logSym(0.5 * (Zih * S2 * Zih + (Zih * S2 * Zih).transpose()));
        check_mat_near(grad, Matrix3d::Zero(), 1e-12, "frechetSym Karcher optimality");

        // Partial weight single-matrix geodesic
        const Matrix3d Z_part = frechetSym<double>({S1}, {0.3}, 30, true);
        const Matrix3d expected_part = expSym<double>(0.3 * logSym(S1));
        check_mat_near(Z_part, expected_part, 1e-12, "frechetSym partial weight");

        // frechetSO partial weight single-matrix geodesic
        const Matrix3d R_part = frechetSO<double>({R1}, {0.3}, 30, true);
        check_mat_near(R_part, expSO<double>(0.3 * logSO(R1)), 1e-12, "frechetSO partial weight");
    }

    // 7. blendQuat antipodal hemisphere alignment
    {
        const Vector4d q = Vector4d(0.2, -0.5, 0.3, 0.8).normalized();
        const Vector4d q_blended = blendQuat({q, -q}, {0.5, 0.5});
        check_near(q_blended.norm(), 1.0, 1e-14, "blendQuat antipodal unit norm");
        check_near(std::abs(q_blended.dot(q)), 1.0, 1e-14, "blendQuat antipodal direction");
    }

    // 8. All legacy functions compile & agree
    {
        const Matrix3d R = expSO<double>(hatSO<double>(Vector3d(0.3, -0.2, 0.5)));
        const Matrix3d A = R * Vector3d(1.5, 0.8, 1.2).asDiagonal();
        Matrix3d U, R_diag, R_svd, S_par, R_par, S_hi, R_hi, logS_gl, R_gl;
        Vector3d s_diag, s_svd;
        polarDiag(A, U, s_diag, R_diag);
        polarBySVD(A, U, s_svd, R_svd);
        polarByParam(A, S_par, R_par);
        const int it = polarHigham(A, S_hi, R_hi);
        parametriseGL(A, logS_gl, R_gl);
        check_true(it > 0 && it < 50, "polarHigham iterations");
        check_mat_near(S_par * R_par, A, 1e-12, "polarByParam recon");
        check_mat_near(S_hi * R_hi, A, 1e-12, "polarHigham recon");
        check_mat_near(R_svd, R_par, 1e-12, "polarBySVD == polarByParam");
        check_mat_near(expSym(logS_gl) * R_gl, A, 1e-12, "parametriseGL recon");

        // expSymDiag / logSymDiag / expDiag / logDiag / expTaylor / logTaylor / polarN
        check_mat_near(expSymDiag(logS_gl), S_par, 1e-12, "expSymDiag");
        check_mat_near(logSymDiag(S_par), logS_gl, 1e-12, "logSymDiag");
        check_mat_near(expDiag(U, s_diag.array().log().matrix()), U * s_diag.asDiagonal() * U.inverse(), 1e-12, "expDiag");
        check_mat_near(logDiag(U, s_diag), U * s_diag.array().log().matrix().asDiagonal() * U.transpose(), 1e-12, "logDiag");
        const Matrix3d small = 0.05 * hatSO<double>(Vector3d(1, 2, -1));
        check_mat_near(expTaylor(small), expSO(small), 1e-12, "expTaylor");
        check_mat_near(logTaylor(expSO(small)), small, 1e-12, "logTaylor");

        MatrixXf Af = A.cast<float>(), Sf, Rf;
        polarN(Af, Sf, Rf);
        check_mat_near((Sf * Rf).cast<double>(), A, 1e-5, "polarN");

        // blendMat / blendMatLin
        check_mat_near(blendMat<Matrix3d>({Matrix3d::Identity()}, {0.5}), 0.5 * Matrix3d::Identity(), 1e-14, "blendMat");
        check_mat_near(blendMatLin<Matrix3d>({2.0 * Matrix3d::Identity()}, {0.5}), 1.5 * Matrix3d::Identity(), 1e-14, "blendMatLin");
    }

    // 9. Exact Row <-> Col transpose duality
    {
        const Matrix3d R1 = expSO<double>(hatSO<double>(Vector3d(0.4, -0.7, 0.9)));
        const Matrix3d S1 = R1 * Vector3d(1.7, 0.6, 1.3).asDiagonal() * R1.transpose();
        const Vector3d t1(2.1, -1.3, 0.4);
        const Matrix4d M1_col = Col::pad(R1 * S1, t1);
        const Matrix4d M1_row = M1_col.transpose();

        const Matrix3d R2 = expSO<double>(hatSO<double>(Vector3d(-1.1, 0.5, 1.4)));
        const Matrix3d S2 = R2 * Vector3d(0.8, 1.9, 0.7).asDiagonal() * R2.transpose();
        const Vector3d t2(-0.5, 2.2, 1.1);
        const Matrix4d M2_col = Col::pad(R2 * S2, t2);
        const Matrix4d M2_row = M2_col.transpose();

        const auto v1_col = Col::parametriseAff(M1_col, BlendMode::SSE);
        const auto v1_row = parametriseAff(M1_row, BlendMode::SSE);
        check_mat_near(v1_col.head<6>(), v1_row.head<6>(), 1e-12, "duality vec12 logS");
        check_mat_near(v1_col.segment<3>(6), -v1_row.segment<3>(6), 1e-12, "duality vec12 omega");
        check_mat_near(v1_col.tail<3>(), v1_row.tail<3>(), 1e-12, "duality vec12 trans");

        for (BlendMode mode : {BlendMode::SSE, BlendMode::SRL, BlendMode::FrechetSRL, BlendMode::QuatLinear, BlendMode::Linear}) {
            const Matrix4d B_col = Col::blendAff({M1_col, M2_col}, {0.37, 0.48}, mode, true);
            const Matrix4d B_row = blendAff({M1_row, M2_row}, {0.37, 0.48}, mode, true);
            check_mat_near(B_col, B_row.transpose(), 1e-11, "duality blendAff mode=" + std::to_string(static_cast<int>(mode)));
        }
        check_mat_near(Col::lerpAff(M1_col, M2_col, 0.0), M1_col, 1e-12, "lerpAff t=0");
        check_mat_near(Col::lerpAff(M1_col, M2_col, 1.0), M2_col, 1e-12, "lerpAff t=1");
    }

    // 10. Adversarial peer-review regression suite (Codex F1-F24, Claude F1-F10)
    {
        // F1: runtime length validation (must throw, not assert/UB, even in Release)
        bool threw = false;
        try { (void)blendAff({Matrix4d::Identity()}, {}); } catch (const std::invalid_argument&) { threw = true; }
        check_true(threw, "F1 blendAff length mismatch throws");
        threw = false;
        try { (void)blendQuat({Vector4d(0, 0, 0, 1)}, {}); } catch (const std::invalid_argument&) { threw = true; }
        check_true(threw, "F1 blendQuat length mismatch throws");
        threw = false;
        try { (void)frechetSO<double>({Matrix3d::Identity()}, {}); } catch (const std::invalid_argument&) { threw = true; }
        check_true(threw, "F1 frechetSO length mismatch throws");
        threw = false;
        try { (void)frechetSym<double>({Matrix3d::Identity()}, {}); } catch (const std::invalid_argument&) { threw = true; }
        check_true(threw, "F1 frechetSym length mismatch throws");

        // F6: det <= 0 runtime domain_error in Release
        Matrix3d logS_tmp, R_tmp;
        threw = false;
        try { Col::parametriseGL(Vector3d(-1.0, 1.0, 1.0).asDiagonal().toDenseMatrix(), logS_tmp, R_tmp); }
        catch (const std::domain_error&) { threw = true; }
        check_true(threw, "F6 parametriseGL det<0 throws");
        threw = false;
        try { (void)logSym(Matrix3d(-Matrix3d::Identity())); }
        catch (const std::domain_error&) { threw = true; }
        check_true(threw, "F6 logSym non-SPD throws");

        // F2: 2*pi*k perpendicular translation preservation & endpoint reproduction
        const Matrix4d T_x = Col::pad(Matrix3d::Identity(), Vector3d(1.0, 0.0, 0.0), 1.0);
        const Matrix4d P_2piz = Col::pad(hatSO<double>(Vector3d(0.0, 0.0, TWO_PI)), Vector3d::Zero(), 0.0);
        check_mat_near(Col::expSE(Col::logSEc(T_x, P_2piz)), T_x, 1e-12, "F2 logSEc 2pi perp trans");
        const Matrix4d H = Vector4d(-1.0, -1.0, 1.0, 1.0).asDiagonal().toDenseMatrix();
        check_mat_near(Col::lerpAff(H, T_x, 1.0, BlendMode::SSE), T_x, 1e-12, "F2 lerpAff(H, Tx, 1.0)");
        const Matrix4d Rz170 = Col::pad(expSO<double>(hatSO<double>(Vector3d(0, 0, 170.0 * PI / 180.0))), Vector3d::Zero(), 1.0);
        const Matrix4d RzM170 = Col::pad(expSO<double>(hatSO<double>(Vector3d(0, 0, -170.0 * PI / 180.0))), Vector3d::Zero(), 1.0);
        check_mat_near(Col::blendAff({Rz170, RzM170, T_x}, {0.0, 0.0, 1.0}, BlendMode::SSE), T_x, 1e-12, "F2 blend endpoint Tx");

        // F3: exact half-turn Row/Col transpose duality across ALL modes
        for (BlendMode mode : {BlendMode::SSE, BlendMode::SRL, BlendMode::FrechetSRL, BlendMode::QuatLinear, BlendMode::Linear}) {
            const Matrix4d B_col = Col::blendAff({Matrix4d::Identity(), H}, {0.5, 0.5}, mode, true);
            const Matrix4d B_row = blendAff({Matrix4d::Identity(), H.transpose().eval()}, {0.5, 0.5}, mode, true);
            check_mat_near(B_col, B_row.transpose(), 1e-12, "F3 half-turn duality mode=" + std::to_string(static_cast<int>(mode)));
        }

        // F4: half-integer tie-break (+90 to -90 around z)
        const Matrix3d RzP90 = expSO<double>(hatSO<double>(Vector3d(0, 0, 0.5 * PI)));
        const Matrix3d RzM90 = expSO<double>(hatSO<double>(Vector3d(0, 0, -0.5 * PI)));
        const Matrix3d mid_srl = Col::linearPart(Col::lerpAff(Col::pad(RzP90, Vector3d::Zero()), Col::pad(RzM90, Vector3d::Zero()), 0.5, BlendMode::SRL));
        check_mat_near(mid_srl, Matrix3d::Identity(), 1e-12, "F4 tie-break +90 to -90 -> I");

        // F7, F8, F22, F24: extreme eigenvalues, wide expSym, beta_tay signs, uniform scale
        const Matrix3d S_ext = Vector3d(1e-18, 1.0, 1.0).asDiagonal();
        const Matrix3d L_ext = logSym(S_ext);
        check_true(L_ext.allFinite(), "F7 logSym(diag(1e-18,1,1)) finite");
        check_mat_near(L_ext, Vector3d(std::log(1e-18), 0.0, 0.0).asDiagonal().toDenseMatrix(), 1e-12, "F7 logSym(diag(1e-18,1,1))");

        Matrix3d Sp, Rp;
        Col::polarByParam(Vector3d(1e-8, 1.0, 1.0).asDiagonal().toDenseMatrix(), Sp, Rp);
        check_near(Sp(0, 0), 1e-8, 1e-16, "F7 polar(diag(1e-8,1,1)) positive");

        const Matrix3d E_neg40 = expSym(Vector3d(-40.0, 0.0, 0.0).asDiagonal().toDenseMatrix());
        check_true(E_neg40(0, 0) > 0.0, "F8 expSym(-40,0,0) positive");
        check_near(E_neg40(0, 0), std::exp(-40.0), 1e-30, "F8 expSym(-40,0,0) value");

        const Matrix3d E_wide = expSym(Vector3d(-400.0, -400.0, 400.0).asDiagonal().toDenseMatrix());
        check_true(E_wide.allFinite() && E_wide(0, 0) > 0.0, "F8 expSym(-400,-400,400) finite");

        const Matrix3d S_coal = Vector3d(1.0 - 4.9e-5, 1.0, 1.0 + 4.9e-5).asDiagonal();
        const Matrix3d L_coal_exp = Vector3d(std::log(1.0 - 4.9e-5), 0.0, std::log(1.0 + 4.9e-5)).asDiagonal();
        check_mat_near(logSym(S_coal), L_coal_exp, 1e-14, "F22 logSym beta_tay signs");

        Matrix3d S_tiny, R_tiny;
        Col::polarHigham(Matrix3d(1e-80 * Matrix3d::Identity()), S_tiny, R_tiny);
        check_mat_near(R_tiny, Matrix3d::Identity(), 1e-12, "F24 polarHigham 1e-80*I");
        MatrixXf Snf, Rnf;
        polarN(MatrixXf(1e-7f * MatrixXf::Identity(3, 3)), Snf, Rnf);
        check_mat_near(Rnf.cast<double>(), Matrix3d::Identity(), 1e-5, "F24 polarN 1e-7f*I");

        // F11 & F12: frechetSym 2-cycle counterexample & weight normalization & zero-weight SO(3)
        const Matrix3d Rz60 = expSO<double>(hatSO<double>(Vector3d(0, 0, PI / 3.0)));
        const Matrix3d S24 = Vector3d(24.0, 1.0 / 24.0, 1.0).asDiagonal();
        const Matrix3d Z24 = frechetSym<double>({S24, Rz60 * S24 * Rz60.transpose(), Rz60.transpose() * S24 * Rz60},
                                                {1.0 / 3.0, 1.0 / 3.0, 1.0 / 3.0}, 40, true);
        check_mat_near(Z24, Matrix3d::Identity(), 1e-11, "F11 frechetSym diag(24,1/24,1) -> I");

        const Matrix3d Z2 = frechetSym<double>({Matrix3d::Identity(), 4.0 * Matrix3d::Identity()}, {1.0, 1.0}, 30, false);
        check_mat_near(Z2, 2.0 * Matrix3d::Identity(), 1e-12, "F12 frechetSym unnormalized weights");

        const Matrix3d Rz170m = expSO<double>(hatSO<double>(Vector3d(0, 0, 170.0 * PI / 180.0)));
        const Matrix3d RzM170m = expSO<double>(hatSO<double>(Vector3d(0, 0, -170.0 * PI / 180.0)));
        const Matrix3d Zso = frechetSO<double>({Matrix3d::Identity(), Rz170m, RzM170m}, {0.0, 0.5, 0.5}, 30, true);
        check_mat_near(Zso, Vector3d(-1.0, -1.0, 1.0).asDiagonal().toDenseMatrix(), 1e-11, "F12 frechetSO zero-weight I");

        // F13: orthogonal quaternion sign invariance
        const Vector4d qI(0, 0, 0, 1), qX(1, 0, 0, 0);
        const Vector4d qb1 = blendQuat({qI, qX, qX}, {0.4, 0.3, 0.3});
        const Vector4d qb2 = blendQuat({qI, qX, -qX}, {0.4, 0.3, 0.3});
        check_mat_near(qb1, qb2, 1e-13, "F13 blendQuat orthogonal sign invariance");

        // F19: unevaluated Eigen expression forwarding for double legacy signatures
        Vector3d lam_expr;
        const Matrix3d A_expr = expSO<double>(hatSO<double>(Vector3d(0.2, -0.3, 0.4))) * Vector3d(1.2, 0.9, 1.4).asDiagonal();
        check_true(logSym(A_expr * A_expr.transpose(), lam_expr).allFinite(), "F19 logSym(expr, lam)");
        const Matrix4d M_expr = Col::pad(A_expr, Vector3d(1, 2, 3));
        check_true(transPart(M_expr * M_expr).allFinite(), "F19 transPart(expr)");
    }
}

} // namespace

int main(int argc, char** argv) {
    runUnitAndRegressionTests();
    if (argc >= 2) {
        runGoldenTests(argv[1]);
    }
    std::cout << "AffineLib C++ tests: " << g_checks << " checks, " << g_failures << " failures.\n";
    return g_failures == 0 ? 0 : 1;
}
