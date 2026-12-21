// Instructive C++ example and micro-benchmark for AffineLib v0.4.0.
// Demonstrates:
//   - Column-vector API (paper convention: AffineLib::Col)
//   - Row-vector API (legacy Maya convention: AffineLib)
//   - Comparing SSE (expSym + expSE), SRL, FrechetSRL, QuatLinear, and Linear blending
//   - Throughput of parametriseGL + logSO

#include "AffineLib/affinelib.h"

#include <chrono>
#include <iomanip>
#include <iostream>
#include <random>
#include <vector>

int main() {
    using namespace AffineLib;

    // 1. Large rotation (175 deg around z) + anisotropic stretch + translation
    const double angle = 175.0 * PI / 180.0;
    const Matrix3d R1 = expSO<double>(hatSO<double>(Vector3d(0.0, 0.0, angle)));
    const Matrix3d S1 = Vector3d(1.8, 0.6, 1.0).asDiagonal();
    const Vector3d t1(2.0, 1.0, -0.5);

    const Matrix4d M0 = Matrix4d::Identity();
    const Matrix4d M1 = Col::pad(R1 * S1, t1);

    std::cout << "=== AffineLib v0.4.0 Blending Comparison (t = 0.5, 175 deg + shear) ===\n";
    std::cout << "det(M0) = " << M0.determinant() << ", det(M1) = " << M1.determinant() << "\n\n";

    const std::vector<std::pair<const char*, BlendMode>> modes = {
        {"SSE (expSym+expSE)", BlendMode::SSE},
        {"SRL (expSym+expSO+t)", BlendMode::SRL},
        {"FrechetSRL", BlendMode::FrechetSRL},
        {"QuatLinear (SQL)", BlendMode::QuatLinear},
        {"Linear (naive)", BlendMode::Linear},
    };

    std::cout << std::fixed << std::setprecision(4);
    for (const auto& [name, mode] : modes) {
        const Matrix4d M = Col::lerpAff(M0, M1, 0.5, mode);
        std::cout << "  " << std::setw(22) << std::left << name
                  << " det=" << std::setw(8) << Col::linearPart(M).determinant()
                  << " t=(" << Col::transPart(M).transpose() << ")\n";
    }

    // 2. Micro-benchmark (10,000 random GL+(3) matrices)
    const int count = 10000;
    std::mt19937 rng(20160903);
    std::normal_distribution<double> nd(0.0, 1.0);
    std::vector<Matrix3d> GL(count), logS(count), R(count), logR(count);
    for (int i = 0; i < count; ++i) {
        Matrix3d A;
        do {
            for (int r = 0; r < 3; ++r)
                for (int c = 0; c < 3; ++c)
                    A(r, c) = nd(rng);
        } while (A.determinant() < 0.1);
        GL[i] = A;
    }

    const auto t0 = std::chrono::steady_clock::now();
    for (int i = 0; i < count; ++i) {
        Col::parametriseGL(GL[i], logS[i], R[i]);
        logR[i] = logSO(R[i]);
    }
    const auto t1_clk = std::chrono::steady_clock::now();
    const double ms = std::chrono::duration<double, std::milli>(t1_clk - t0).count();

    double max_err = 0.0;
    double max_rel_err = 0.0;
    for (int i = 0; i < count; ++i) {
        const Matrix3d recon = expSO(logR[i]) * expSym(logS[i]);
        const double err = (recon - GL[i]).norm();
        max_err = std::max(max_err, err);
        max_rel_err = std::max(max_rel_err, err / GL[i].norm());
    }
    std::cout << "\n=== Parametrisation Benchmark (" << count << " GL+(3) matrices) ===\n";
    std::cout << "  Elapsed: " << ms << " ms (" << (ms * 1000.0 / count) << " us/matrix)\n";
    std::cout << "  Max reconstruction error ||exp(logR)*exp(logS) - A||_F: "
              << std::scientific << max_err << " (max rel: " << max_rel_err << ")\n";
    return (max_rel_err < 1e-10) ? 0 : 1;
}
