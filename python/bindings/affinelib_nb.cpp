// nanobind C++17 Python extension module for AffineLib (`affinelib._cpp`).
#include "AffineLib/affinelib.h"

#include <nanobind/eigen/dense.h>
#include <nanobind/nanobind.h>
#include <nanobind/ndarray.h>
#include <nanobind/stl/pair.h>
#include <nanobind/stl/string.h>
#include <nanobind/stl/vector.h>

#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

namespace nb = nanobind;
using namespace nb::literals;

namespace {

bool is_col(const std::string& conv) {
    if (conv == "col") return true;
    if (conv == "row") return false;
    throw std::invalid_argument("convention must be 'col' or 'row'");
}

AffineLib::BlendMode parse_mode(const std::string& mode) {
    if (mode == "sse") return AffineLib::BlendMode::SSE;
    if (mode == "srl") return AffineLib::BlendMode::SRL;
    if (mode == "frechet_srl") return AffineLib::BlendMode::FrechetSRL;
    if (mode == "quat_linear") return AffineLib::BlendMode::QuatLinear;
    if (mode == "linear") return AffineLib::BlendMode::Linear;
    throw std::invalid_argument("Unknown blend mode: " + mode);
}

AffineLib::BlendMode parse_param_mode(const std::string& mode) {
    if (mode == "sse") return AffineLib::BlendMode::SSE;
    if (mode == "srl") return AffineLib::BlendMode::SRL;
    throw std::invalid_argument("parametrise_aff / unparametrise_aff support 'sse' and 'srl'");
}

using Array3 = nb::ndarray<nb::numpy, double, nb::shape<-1, 4, 4>, nb::c_contig>;
using VectorN = nb::ndarray<nb::numpy, double, nb::shape<-1, 12>, nb::c_contig>;

} // namespace

NB_MODULE(_cpp, m) {
    m.doc() = "C++17/Eigen3 nanobind bindings for AffineLib";
#ifdef AFFINELIB_VERSION
    m.attr("__version__") = AFFINELIB_VERSION;
#else
    m.attr("__version__") = "0.4.0";
#endif

    m.def("hat_so", [](const Eigen::Vector3d& w) { return AffineLib::hatSO<double>(w); }, "w"_a);
    m.def("vee_so", [](const Eigen::Matrix3d& X) { return AffineLib::veeSO<double>(X); }, "X"_a);
    m.def("hat_sym", [](const Eigen::Matrix<double, 6, 1>& v) { return AffineLib::hatSym<double>(v); }, "v"_a);
    m.def("vee_sym", [](const Eigen::Matrix3d& S) { return AffineLib::veeSym<double>(S); }, "S"_a);

    m.def("exp_so", [](const Eigen::Matrix3d& X) { return AffineLib::expSO<double>(X); }, "X"_a);
    m.def("log_so", [](const Eigen::Matrix3d& R) { return AffineLib::logSO<double>(R); }, "R"_a);
    m.def("log_soc", [](const Eigen::Matrix3d& R, const Eigen::Matrix3d& P) { return AffineLib::logSOc<double>(R, P); },
          "R"_a, "P"_a = Eigen::Matrix3d::Zero());

    m.def("exp_sym", [](const Eigen::Matrix3d& M) { return AffineLib::expSym<double>(M); }, "M"_a);
    m.def("log_sym", [](const Eigen::Matrix3d& M) { return AffineLib::logSym<double>(M); }, "M"_a);

    m.def("exp_se", [](const Eigen::Matrix4d& xi, const std::string& convention) {
        return is_col(convention) ? AffineLib::Col::expSE<double>(xi) : AffineLib::expSE<double>(xi);
    }, "xi"_a, "convention"_a = "col");

    m.def("log_se", [](const Eigen::Matrix4d& SE, const std::string& convention) {
        return is_col(convention) ? AffineLib::Col::logSE<double>(SE) : AffineLib::logSE<double>(SE);
    }, "SE"_a, "convention"_a = "col");

    m.def("log_sec", [](const Eigen::Matrix4d& SE, const Eigen::Matrix4d& P, const std::string& convention) {
        return is_col(convention) ? AffineLib::Col::logSEc<double>(SE, P) : AffineLib::logSEc<double>(SE, P);
    }, "SE"_a, "P"_a = Eigen::Matrix4d::Zero(), "convention"_a = "col");

    m.def("polar", [](const Eigen::Matrix3d& A, const std::string& method, const std::string& convention) {
        Eigen::Matrix3d S, R;
        const bool col = is_col(convention);
        if (method == "param") {
            if (col) AffineLib::Col::polarByParam<double>(A, S, R);
            else AffineLib::polarByParam<double>(A, S, R);
        } else if (method == "higham") {
            if (col) AffineLib::Col::polarHigham<double>(A, S, R);
            else AffineLib::polarHigham<double>(A, S, R);
        } else if (method == "svd") {
            if (col) {
                AffineLib::Col::polarBySVD<double>(A, S, R);
            } else {
                Eigen::Matrix3d U;
                Eigen::Vector3d s;
                AffineLib::polarBySVD<double>(A, U, s, R);
                const Eigen::Matrix3d M0 = U * s.asDiagonal() * U.transpose();
                S = 0.5 * (M0 + M0.transpose());
            }
        } else {
            throw std::invalid_argument("Unknown polar method: " + method);
        }
        return std::make_pair(S, R);
    }, "A"_a, "method"_a = "param", "convention"_a = "col");

    m.def("parametrise_gl", [](const Eigen::Matrix3d& A, const std::string& convention) {
        Eigen::Matrix3d logS, R;
        if (is_col(convention)) AffineLib::Col::parametriseGL<double>(A, logS, R);
        else AffineLib::parametriseGL<double>(A, logS, R);
        return std::make_pair(logS, R);
    }, "A"_a, "convention"_a = "col");

    m.def("parametrise_aff", [](
        const Eigen::Matrix4d& M,
        const std::string& mode,
        const std::string& convention,
        const Eigen::Matrix4d& prev_log_se,
        const Eigen::Matrix3d& prev_log_r) {
        const auto bm = parse_param_mode(mode);
        return is_col(convention)
            ? AffineLib::Col::parametriseAff<double>(M, bm, prev_log_se, prev_log_r)
            : AffineLib::parametriseAff<double>(M, bm, prev_log_se, prev_log_r);
    }, "M"_a, "mode"_a = "sse", "convention"_a = "col",
       "prev_log_se"_a = Eigen::Matrix4d::Zero(), "prev_log_r"_a = Eigen::Matrix3d::Zero());

    m.def("unparametrise_aff", [](
        const Eigen::Matrix<double, 12, 1>& vec,
        const std::string& mode,
        const std::string& convention) {
        const auto bm = parse_param_mode(mode);
        return is_col(convention)
            ? AffineLib::Col::unparametriseAff<double>(vec, bm)
            : AffineLib::unparametriseAff<double>(vec, bm);
    }, "vec"_a, "mode"_a = "sse", "convention"_a = "col");

    m.def("frechet_so", [](
        const std::vector<Eigen::Matrix3d>& Rs,
        const std::vector<double>& weights,
        const int max_step,
        const bool complement_identity) {
        return AffineLib::frechetSO<double>(Rs, weights, max_step, complement_identity);
    }, "Rs"_a, "weights"_a, "max_step"_a = 30, "complement_identity"_a = true);

    m.def("frechet_sym", [](
        const std::vector<Eigen::Matrix3d>& Ss,
        const std::vector<double>& weights,
        const int max_step,
        const bool complement_identity) {
        return AffineLib::frechetSym<double>(Ss, weights, max_step, complement_identity);
    }, "Ss"_a, "weights"_a, "max_step"_a = 30, "complement_identity"_a = true);

    m.def("blend_quat", &AffineLib::blendQuat, "quats_xyzw"_a, "weights"_a);

    m.def("blend_aff", [](
        const std::vector<Eigen::Matrix4d>& affs,
        const std::vector<double>& weights,
        const std::string& mode,
        const std::string& convention,
        const bool consistent_rotation) {
        const auto bm = parse_mode(mode);
        return is_col(convention)
            ? AffineLib::Col::blendAff(affs, weights, bm, consistent_rotation)
            : AffineLib::blendAff(affs, weights, bm, consistent_rotation);
    }, "affs"_a, "weights"_a, "mode"_a = "sse", "convention"_a = "col", "consistent_rotation"_a = true);

    m.def("lerp_aff", [](
        const Eigen::Matrix4d& M0,
        const Eigen::Matrix4d& M1,
        const double t,
        const std::string& mode,
        const std::string& convention,
        const bool consistent_rotation) {
        const auto bm = parse_mode(mode);
        return is_col(convention)
            ? AffineLib::Col::lerpAff(M0, M1, t, bm, consistent_rotation)
            : AffineLib::lerpAff(M0, M1, t, bm, consistent_rotation);
    }, "M0"_a, "M1"_a, "t"_a, "mode"_a = "sse", "convention"_a = "col", "consistent_rotation"_a = true);

    // Exception-safe batched C++ loops using std::unique_ptr until capsule handoff
    m.def("parametrise_aff_batch", [](
        Array3 Ms,
        const std::string& mode,
        const std::string& convention) {
        const bool col = is_col(convention);
        const auto bm = parse_param_mode(mode);
        const std::size_t n = Ms.shape(0);
        auto buf = std::make_unique<double[]>(n * 12);
        const double* in = Ms.data();
        for (std::size_t i = 0; i < n; ++i) {
            Eigen::Map<const Eigen::Matrix<double, 4, 4, Eigen::RowMajor>> M_map(in + i * 16);
            Eigen::Matrix4d M = M_map;
            Eigen::Matrix<double, 12, 1> v = col
                ? AffineLib::Col::parametriseAff<double>(M, bm)
                : AffineLib::parametriseAff<double>(M, bm);
            Eigen::Map<Eigen::Matrix<double, 12, 1>>(buf.get() + i * 12) = v;
        }
        double* raw = buf.release();
        nb::capsule owner(raw, [](void* p) noexcept { delete[] static_cast<double*>(p); });
        return nb::ndarray<nb::numpy, double, nb::shape<-1, 12>>(raw, {n, 12}, owner);
    }, "Ms"_a, "mode"_a = "sse", "convention"_a = "col");

    m.def("unparametrise_aff_batch", [](
        VectorN vs,
        const std::string& mode,
        const std::string& convention) {
        const bool col = is_col(convention);
        const auto bm = parse_param_mode(mode);
        const std::size_t n = vs.shape(0);
        auto buf = std::make_unique<double[]>(n * 16);
        const double* in = vs.data();
        for (std::size_t i = 0; i < n; ++i) {
            Eigen::Map<const Eigen::Matrix<double, 12, 1>> v_map(in + i * 12);
            Eigen::Matrix4d M = col
                ? AffineLib::Col::unparametriseAff<double>(v_map, bm)
                : AffineLib::unparametriseAff<double>(v_map, bm);
            Eigen::Map<Eigen::Matrix<double, 4, 4, Eigen::RowMajor>>(buf.get() + i * 16) = M;
        }
        double* raw = buf.release();
        nb::capsule owner(raw, [](void* p) noexcept { delete[] static_cast<double*>(p); });
        return nb::ndarray<nb::numpy, double, nb::shape<-1, 4, 4>>(raw, {n, 4, 4}, owner);
    }, "vs"_a, "mode"_a = "sse", "convention"_a = "col");
}
