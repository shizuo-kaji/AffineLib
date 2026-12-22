[English](README.md) | [日本語](README.ja.md)

# AffineLib

Lie-theoretic parametrization, fast closed-form matrix exponentials/logarithms, polar decomposition, Riemannian Fréchet means, and smooth N-way blending for 3D affine transformations $\mathrm{Aff}^+(3)$.

**Interactive Web Demo:** [https://shizuo-kaji.github.io/AffineLib/](https://shizuo-kaji.github.io/AffineLib/)
Compare SSE (`expSym + expSE`), SRL (`expSym + expSO + linear t`), Polar + Quaternion (`SQL`), and naive Linear matrix blending in real time, scrub volume distortion $\det(A(t))$, explore 3-pose barycentric blending, or decompose your own $4\times 4$ matrix directly in the browser (no installation required).

![Kaji–Ochiai parametrization scheme](docs/assets/scheme.svg)

## Supported Languages & Backends

All implementations are cross-verified against the same SciPy-generated golden reference vectors (`tests/golden_vectors.json`):

| Language / Backend | Path | Dependencies | Highlights |
|---|---|---|---|
| **C++17** | `include/AffineLib/affinelib.h` (root `affinelib.h` forwards) | Eigen 3 (header-only) | ODR-safe, `Scalar`-templated (`double`/`float`), both `AffineLib` (row) and `AffineLib::Col` (col), CMake package |
| **Python (NumPy)** | `python/affinelib/` | `numpy` | Batched elementwise ops over `(..., 3, 3)` / `(..., 4, 4)` and batched `lerp_aff`; `blend_aff` takes `(N, 4, 4)` and `(N,)` |
| **Python (PyTorch)** | `python/affinelib/torch.py` | `torch` | `autograd`-safe, zero-host-sync, cuSOLVER-free GPU backend (closed-form 3×3 spectral / cofactor Higham), batched 5-mode `blend_aff` & `frechet_so`/`frechet_sym`, fused `deform_points` (dense/sparse weights, optional 3×3 linear blocks via `return_linear=True`) |
| **Python (C++ `nanobind`)** | `python/bindings/affinelib_nb.cpp` | C++17 + Eigen 3 + `nanobind` | Optional compiled extension (`affinelib._cpp`) with fast batch loops |
| **Julia** | `julia/` (`AffineLib.jl`) | stdlib `LinearAlgebra` only | Generic over `T <: Real` (`Float64`, `Float32`, `BigFloat`, `ForwardDiff.Dual`) via 3×3 Jacobi fallback |
| **JavaScript / TypeScript** | `js/affinelib.js`, `js/affinelib.d.ts` | Zero dependencies (ES2022) | Flat column-major helpers for WebGL / Three.js `Matrix4.elements` interop |

## Matrix Action Conventions

| Backend | Default Convention | Point Action | Translation Slot | Polar Factorization |
|---|---|---|---|---|
| C++ `namespace AffineLib` | **Row-vector** (legacy Maya compat) | $p' = p M$ | bottom row `M(3, 0:3)` | $A = S R$ |
| C++ `namespace AffineLib::Col` | **Column-vector** (paper) | $p' = M p$ | right col `M(0:3, 3)` | $A = R S$ |
| Python (NumPy / PyTorch / `_cpp`) | **Column-vector** (`convention="col"`) | $p' = M p$ | right col `M[..., :3, 3]` | $A = R S$ |
| Julia (`AffineLib.jl`) | **Column-vector** (`convention=:col`) | $p' = M p$ | right col `M[1:3, 4]` | $A = R S$ |
| JavaScript / TypeScript | **Column-vector** (`"col"`) | $p' = M p$ | right col `M[0..2][3]` | $A = R S$ |

Every backend supports switching between `"col"` and `"row"` explicitly, delegating `"row"` by exact transpose to `"col"` so transpose duality holds identically even at exact half-turns ($\theta = \pi$): $M_{\mathrm{col}} = M_{\mathrm{row}}^\top$, $M_{\mathrm{col}}^{\mathrm{blend}}(w) = (M_{\mathrm{row}}^{\mathrm{blend}}(w))^\top$, and in the 12-vector $\Phi(M)$, $\omega_{\mathrm{col}} = -\omega_{\mathrm{row}}$.

For matrices with high condition number ($\kappa(A) \gtrsim 10^3$ in `float64` or $\gtrsim 10$ in `float32`), `parametriseGL` / `polar(..., method="param")` automatically fall back to scale-normalized SVD (C++, Python NumPy, Julia) or Higham Newton iteration (JS, PyTorch) to preserve orthogonality and positivity.

## Quick Start

### C++17 (CMake / Header-only)

```cpp
#include "AffineLib/affinelib.h"

Eigen::Matrix4d M0 = Eigen::Matrix4d::Identity();
Eigen::Matrix4d M1 = AffineLib::Col::pad(
    AffineLib::expSO<double>(AffineLib::hatSO<double>({0.0, 0.0, 2.5})) *
        Eigen::Vector3d(1.6, 0.7, 1.1).asDiagonal(),
    Eigen::Vector3d(1.5, -0.5, 0.3));

Eigen::Matrix4d mid = AffineLib::Col::lerpAff(M0, M1, 0.5, AffineLib::BlendMode::SSE);
auto vec12 = AffineLib::Col::parametriseAff(M1, AffineLib::BlendMode::SSE);
```

```sh
cmake -S . -B build -DAFFINELIB_BUILD_TESTS=ON
cmake --build build --config Release
ctest --test-dir build -C Release --output-on-failure
```

### Python (NumPy / PyTorch / C++ `nanobind`)

```sh
pip install -e .                 # pure NumPy (builds optional _cpp if CMake + nanobind are available)
AFFINELIB_WITH_CPP=1 pip install --no-build-isolation -e .   # require C++ extension
```

```python
import numpy as np
import affinelib as al

M0 = np.eye(4)
M1 = al.pad(al.exp_so(al.hat_so([0.0, 0.0, 2.5])) @ np.diag([1.6, 0.7, 1.1]), [1.5, -0.5, 0.3])
mid = al.lerp_aff(M0, M1, 0.5, mode="sse")     # shape (4, 4)
v12 = al.parametrise_aff(M1, mode="sse")       # shape (12,)

# Differentiable, zero-sync GPU PyTorch backend
import torch
import affinelib.torch as alt
w = torch.tensor([0.3, 0.7], dtype=torch.float64, requires_grad=True)
Ms = torch.tensor(np.stack([M0, M1]))
M_b = alt.blend_aff(Ms, w, mode="sse")
M_b.sum().backward()

# Fused skinning / deformation (dense or sparse COO/CSR weights; zero (V, 4, 4) alloc)
pts = torch.randn(10000, 3, dtype=torch.float64)
W = torch.softmax(torch.randn(10000, 2, dtype=torch.float64), dim=-1)
pts_def, A_def = alt.deform_points(pts, W, Ms, mode="sse", return_linear=True)
```

### Julia (`AffineLib.jl`)

```julia
using Pkg
Pkg.develop(path="julia")
using LinearAlgebra
using AffineLib

M0 = Matrix{Float64}(I, 4, 4)
M1 = pad(exp_so(hat_so([0.0, 0.0, 2.5])) * Diagonal([1.6, 0.7, 1.1]), [1.5, -0.5, 0.3])
mid = lerp_aff(M0, M1, 0.5; mode=:sse)
```

### JavaScript / TypeScript (ES2022 & Three.js)

```js
import { expSO, hatSO, lerpAff, fromFlatColumnMajor, toFlatColumnMajor } from "./js/affinelib.js";

// Three.js interop:
// const M = fromFlatColumnMajor(mesh.matrix.elements);
// mesh.matrix.fromArray(toFlatColumnMajor(lerpAff(M0, M1, 0.5, "sse")));
```

```sh
node --test tests/js/affinelib.test.mjs
```

## Key Numerical & Mathematical Improvements in v0.4.0

- **`logSO` / `logSOc`**: Symmetric axis extraction widened to $\pi - \theta < 10^{-2}$ (accurate in `float32` and `float64`), deterministic round-half-toward-zero tie-break across all languages, and fix for the $(2\pi)^2$ unnormalized-axis bug at $\theta = 0$.
- **`logSEc` / `expSE`**: Cancellation-free half-angle $c_2 = 2(\sin(\theta/2)/\theta)^2$, dtype-aware Taylor cutoffs, and principal-branch fallback when a $2\pi k$ branch cannot represent perpendicular translation $t$ (guaranteeing $\exp(\operatorname{logSEc}(\mathrm{SE}, P)) = \mathrm{SE}$).
- **`expSym` / `logSym`**: Centered divided differences using $\log(e_i) - \log(e_1)$ with corrected alternating signs in $\beta_{\text{tay}}$, plus direct spectral reconstruction on wide spectra to prevent cancellation, negative diagonals, and overflow.
- **`frechetSym` / `frechetSO`**: Log-Euclidean initialization with Armijo backtracking for global convergence on non-commuting $\mathrm{Sym}^+(3)$, dominant-nonzero-weight initialization, weight normalization when `complement_identity=false`, and runtime length validation in C++ Release builds.
- **`blendQuat`**: Canonical sign pre-alignment before reference alignment so quaternion blending is strictly invariant to flipping any input sign (even orthogonal samples).
- **C++ header hygiene**: Same v0.30 function signatures and row-vector convention in `namespace AffineLib` (with canonical `AffineLib::Col`). Removes global `#define NDEBUG`, global `using namespace`, and unprefixed macros (opt-in via `AFFINELIB_ENABLE_LEGACY_MACROS`), adds runtime domain/length exceptions, and marks functions `inline` for ODR safety. Intentional behavior improvements relative to v0.30 include identity-complement Fréchet means and sign-invariant quaternion blending.

## Verified Citation

- **[1]** S. Kaji and H. Ochiai, *A Concise Parametrization of Affine Transformation*, SIAM Journal on Imaging Sciences, Vol. 9, Issue 3, pp. 1355–1373, 2016. [doi:10.1137/16M1056936](https://doi.org/10.1137/16M1056936), [arXiv:1507.05290](https://arxiv.org/abs/1507.05290).
- **[2]** S. Kaji, S. Hirose, H. Ochiai, and K. Anjyo, *A Lie Theoretic Parameterization of Affine Transformation*, Proc. MEIS2013, MI Lecture Notes Vol. 50, pp. 134–140, 2013.

```bibtex
@article{KajiOchiai2016,
  author  = {Kaji, Shizuo and Ochiai, Hiroyuki},
  title   = {A Concise Parametrization of Affine Transformation},
  journal = {SIAM Journal on Imaging Sciences},
  volume  = {9},
  number  = {3},
  pages   = {1355--1373},
  year    = {2016},
  doi     = {10.1137/16M1056936}
}
```

## Acknowledgments

Modernization of the C++17 codebase, multi-language implementations (Python NumPy/PyTorch/`nanobind`, Julia, JavaScript/TypeScript), cross-language golden verification suite, and interactive GitHub Pages demo were carried out with the assistance of Google Gemini / Claude / Codex.

## License

MIT License (see [LICENSE](LICENSE)).
