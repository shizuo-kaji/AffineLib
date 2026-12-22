[English](README.md) | [日本語](README.ja.md)

# AffineLib

3次元アフィン変換群 $\mathrm{Aff}^+(3)$ に対するリー理論的パラメータ化、高速な閉形式の行列指数・対数写像、極分解、リーマン Fréchet 平均、および滑らかな N 姿勢ブレンドを実装したライブラリです。

**対話型 Web デモ:** [https://shizuo-kaji.github.io/AffineLib/](https://shizuo-kaji.github.io/AffineLib/)
インストール不要でブラウザ上から SSE (`expSym + expSE`)・SRL (`expSym + expSO + linear t`)・極分解 + 四元数 (`SQL`)・線形ブレンドのリアルタイム比較、体積比 $\det(A(t))$ グラフの確認、3姿勢バリセントリック補間、および任意の $4\times 4$ 行列分解を試せます。

![Kaji–Ochiai パラメータ化スキーム](docs/assets/scheme.svg)

## 対応言語・バックエンド

すべての実装は SciPy を基準に生成された共通テストベクタ (`tests/golden_vectors.json`) で数値的一致を検証しています。

| 言語 / バックエンド | パス | 依存関係 | 主な特徴 |
|---|---|---|---|
| **C++17** | `include/AffineLib/affinelib.h`（ルート `affinelib.h` から転送） | Eigen 3（ヘッダオンリー） | ODR 安全、`Scalar` テンプレート（`double`/`float`）、行規約 `AffineLib` と列規約 `AffineLib::Col` を両方提供 |
| **Python (NumPy)** | `python/affinelib/` | `numpy` | 任意のバッチ次元 `(..., 3, 3)` / `(..., 4, 4)` にベクトル化対応 |
| **Python (PyTorch)** | `python/affinelib/torch.py` | `torch` | `autograd` 完全対応、GPU 同期レス・cuSOLVER レス（閉形式 3×3 スペクトル／余因子 Higham）、5 モード一括 `blend_aff`・`frechet_so`/`frechet_sym`、融合 `deform_points`（密・疎重み、`return_linear=True` で 3DGS／法線用 3×3 行列出力） |
| **Python (C++ `nanobind`)** | `python/bindings/affinelib_nb.cpp` | C++17 + Eigen 3 + `nanobind` | 任意の高速 C++ バインディング `affinelib._cpp`（バッチループ付き） |
| **Julia** | `julia/` (`AffineLib.jl`) | 標準ライブラリ `LinearAlgebra` のみ | 汎用 `T <: Real` 対応（3×3 Jacobi フォールバックにより `BigFloat` / `ForwardDiff.Dual` 対応） |
| **JavaScript / TypeScript** | `js/affinelib.js`, `js/affinelib.d.ts` | 依存ゼロ（ES2022） | WebGL / Three.js `Matrix4.elements` 用の列優先フラット配列変換ヘルパー付き |

## 行列作用の規約

- **Python / Julia / JavaScript / C++ `AffineLib::Col`**: 論文に準拠した **列ベクトル左掛け**（$p' = Mp$、平行移動は右列）が既定。
- **C++ `AffineLib`（既定名前空間）**: 既存の Maya デフォーマ互換のため **行ベクトル右掛け**（$p' = pM$、平行移動は最下行）を維持。
- すべてのバックエンドで `convention="col"` / `"row"`（Julia は `:col` / `:row`）を切り替え可能であり、`"row"` を `"col"` への厳密な転置委譲で実装しているため、半回転（$\theta = \pi$）を含め $M_{\mathrm{col}}^{\mathrm{blend}}(w) = (M_{\mathrm{row}}^{\mathrm{blend}}(w))^\top$ が厳密に成立します（12次元ベクトルでは $\omega_{\mathrm{col}} = -\omega_{\mathrm{row}}$）。
- 条件数の大きい行列では `parametriseGL` / `polar(..., method="param")` が自動的にスケール正規化 SVD（C++ / NumPy / Julia）または Higham 反復（JS / PyTorch）へフォールバックします。

## v0.4.0 における主な数理・数値改善

- **`logSO` / `logSOc`**: $\pi - \theta < 10^{-2}$ での安定した回転軸抽出（`float32`/`float64`）、全言語共通のゼロ方向丸め（tie-break）、$\theta = 0$ での非正規化軸バグを修正。
- **`logSEc` / `expSE`**: 半角公式 $c_2 = 2(\sin(\theta/2)/\theta)^2$、型に応じた Taylor 閾値、および $2\pi k$ 分岐が垂直平行移動を表現できない場合の主値フォールバックにより $\exp(\operatorname{logSEc}(\mathrm{SE}, P)) = \mathrm{SE}$ を保証。
- **`expSym` / `logSym`**: $\log(e_i)-\log(e_1)$ を用いた中心化差分商と $\beta_{\text{tay}}$ 符号修正、広スペクトルでの直接スペクトル再構成により桁落ち・負対角・オーバーフローを解消。
- **`frechetSym` / `frechetSO`**: Log-Euclidean 初期値と Armijo 直線探索により非可換 $\mathrm{Sym}^+(3)$ でも大域収束し、`complement_identity=false` 時の重み正規化と C++ Release ビルドでの長さ実行時検証を追加。
- **`blendQuat`**: 基準アライメント前に四元数を正規符号化し、直交四元数を含む任意の符号反転に対して不変。
- **C++ ヘッダ衛生**: `namespace AffineLib` は旧 v0.30 と同じ関数シグネチャ・行ベクトル規約を維持しつつ（論文規約は `AffineLib::Col`）、`#define NDEBUG`・グローバル `using namespace`・非修飾マクロ（`AFFINELIB_ENABLE_LEGACY_MACROS` でオプトイン）を排除し、全関数を `inline` 化。実行時ドメイン/長さ例外を追加。

## ビルドとテスト

```sh
# C++17 (CMake / CTest)
cmake -S . -B build -DAFFINELIB_BUILD_TESTS=ON
cmake --build build --config Release
ctest --test-dir build -C Release --output-on-failure

# Python (NumPy / PyTorch / nanobind)
pip install -e .
pytest tests/python -v

# Node.js (ES2022)
node --test tests/js/affinelib.test.mjs
```

## 引用文献

- **[1]** S. Kaji and H. Ochiai, *A Concise Parametrization of Affine Transformation*, SIAM Journal on Imaging Sciences, Vol. 9, Issue 3, pp. 1355–1373, 2016. [doi:10.1137/16M1056936](https://doi.org/10.1137/16M1056936), [arXiv:1507.05290](https://arxiv.org/abs/1507.05290).
- **[2]** S. Kaji, S. Hirose, H. Ochiai, and K. Anjyo, *A Lie Theoretic Parameterization of Affine Transformation*, Proc. MEIS2013, MI Lecture Notes Vol. 50, pp. 134–140, 2013.

## 謝辞

C++17 コードベースのモダン化、多言語実装（Python NumPy/PyTorch/`nanobind`・Julia・JavaScript/TypeScript）、共通検証テストスイート、および GitHub Pages 対話型デモの整備は Google Gemini / Claude / Codex の支援のもとで行われました。

## ライセンス

MIT License（[LICENSE](LICENSE) を参照）。
