// Second translation unit to verify ODR safety AND AFFINELIB_ENABLE_LEGACY_MACROS compilation.
#define AFFINELIB_ENABLE_LEGACY_MACROS
#include "affinelib.h"

double affinelib_second_tu_smoke() {
    // Also exercise legacy macros (Id3, EPSILON, TOLERANCE) and float frechetSO instantiation.
    const double eps_check = EPSILON + TOLERANCE;
    (void)eps_check;
    const Eigen::Matrix3f Rf = AffineLib::frechetSO<float>({Eigen::Matrix3f::Identity()}, {1.0f});
    (void)Rf;

    const Eigen::Matrix3d S = Eigen::Vector3d(1.0, 2.0, 3.0).asDiagonal();
    const Eigen::Matrix3d lS = AffineLib::logSym(S);
    const Eigen::Matrix3d S2 = AffineLib::expSym(lS);
    const Eigen::Matrix4d M = AffineLib::Col::pad(S2 * Id3, Eigen::Vector3d(1.0, 2.0, 3.0));
    return AffineLib::Col::transformPoint(M, Eigen::Vector3d::Ones()).sum();
}
