from __future__ import annotations

import json
import os
import sys
from pathlib import Path

import numpy as np
import pytest

import affinelib as al

REPO_ROOT = Path(__file__).resolve().parents[2]
GOLDEN_PATH = REPO_ROOT / "tests" / "golden_vectors.json"


def test_js_module_synced_with_docs() -> None:
    js_src = (REPO_ROOT / "js" / "affinelib.js").read_bytes()
    docs_src = (REPO_ROOT / "docs" / "js" / "affinelib.js").read_bytes()
    assert js_src == docs_src, "docs/js/affinelib.js must remain byte-identical to js/affinelib.js"


def test_cpp_binding_parity() -> None:
    sys_path_before = list(sys.path)
    cpp = al.load_cpp()
    assert sys.path == sys_path_before, "load_cpp() must not mutate sys.path"
    if cpp is None:
        if os.environ.get("AFFINELIB_REQUIRE_CPP") == "1":
            pytest.fail("AFFINELIB_REQUIRE_CPP=1 but affinelib._cpp could not be loaded")
        pytest.skip("Optional nanobind C++ extension (_cpp) not built/configured")

    golden = json.loads(GOLDEN_PATH.read_text(encoding="utf-8"))

    for tc in golden["so3_cases"]:
        R = np.asarray(tc["R"], dtype=np.float64)
        w = np.asarray(tc["omega"], dtype=np.float64)
        np.testing.assert_allclose(cpp.exp_so(cpp.hat_so(w)), R, atol=1e-11)
        np.testing.assert_allclose(cpp.exp_so(cpp.log_so(R)), R, atol=1e-11)

    for tc in golden["se3_cases"]:
        xi = np.asarray(tc["xi_col"], dtype=np.float64)
        SE = np.asarray(tc["SE_col"], dtype=np.float64)
        P = np.asarray(tc["P_col"], dtype=np.float64)
        np.testing.assert_allclose(cpp.exp_se(xi, "col"), SE, atol=1e-11)
        np.testing.assert_allclose(cpp.log_sec(SE, P, "col"), xi, atol=1e-10)
        np.testing.assert_allclose(cpp.exp_se(xi.T, "row"), SE.T, atol=1e-11)
        log_row = cpp.log_sec(SE.T, P.T, "row")
        np.testing.assert_allclose(cpp.exp_se(log_row, "row"), SE.T, atol=1e-11)
        np.testing.assert_allclose(log_row, xi.T, atol=1e-10)

    for tc in golden["sym_cases"]:
        L = np.asarray(tc["logS"], dtype=np.float64)
        S = np.asarray(tc["S"], dtype=np.float64)
        np.testing.assert_allclose(cpp.exp_sym(L), S, atol=1e-10)
        np.testing.assert_allclose(cpp.log_sym(S), L, atol=1e-10)

    for tc in golden["blend_cases"]:
        Ms_col = [np.asarray(m, dtype=np.float64) for m in tc["M_col"]]
        Ms_row = [m.T.copy() for m in Ms_col]
        w = [float(x) for x in tc["weights"]]
        np.testing.assert_allclose(
            cpp.blend_aff(Ms_col, w, tc["mode"], "col", tc["consistent_rotation"]),
            tc["result_col"],
            atol=1e-10,
        )
        np.testing.assert_allclose(
            cpp.blend_aff(Ms_row, w, tc["mode"], "row", tc["consistent_rotation"]),
            tc["result_row"],
            atol=1e-10,
        )

    # Batch C++ API parity with NumPy
    Ms_batch = np.stack([np.asarray(tc["M_col"], dtype=np.float64) for tc in golden["aff_cases"]], axis=0)
    vs_cpp = cpp.parametrise_aff_batch(Ms_batch, "sse", "col")
    vs_np = al.parametrise_aff(Ms_batch, mode="sse", convention="col")
    np.testing.assert_allclose(vs_cpp, vs_np, atol=1e-11)
    Ms_rec = cpp.unparametrise_aff_batch(vs_cpp, "sse", "col")
    np.testing.assert_allclose(Ms_rec, Ms_batch, atol=1e-11)

    # F1, F6, F20: Release-mode validation & exception safety in bindings
    with pytest.raises(ValueError):
        cpp.blend_aff([np.eye(4)], [])
    with pytest.raises(ValueError):
        cpp.blend_quat([np.array([0.0, 0.0, 0.0, 1.0])], [])
    with pytest.raises(ValueError):
        cpp.frechet_so([np.eye(3)], [])
    with pytest.raises(ValueError):
        cpp.frechet_sym([np.eye(3)], [])
    with pytest.raises(ValueError):
        cpp.parametrise_gl(-np.eye(3))
    with pytest.raises(ValueError):
        cpp.parametrise_aff_batch(Ms_batch, "linear", "col")
    with pytest.raises(ValueError):
        cpp.unparametrise_aff_batch(vs_cpp, "linear", "col")
