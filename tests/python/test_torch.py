from __future__ import annotations

import json
import math
from pathlib import Path

import numpy as np
import pytest

torch = pytest.importorskip("torch")
import affinelib.torch as alt

GOLDEN_PATH = Path(__file__).resolve().parents[1] / "golden_vectors.json"


@pytest.fixture(scope="module")
def golden() -> dict:
    return json.loads(GOLDEN_PATH.read_text(encoding="utf-8"))


def test_torch_matches_golden(golden: dict) -> None:
    for tc in golden["so3_cases"]:
        R = torch.tensor(tc["R"], dtype=torch.float64)
        w = torch.tensor(tc["omega"], dtype=torch.float64)
        np.testing.assert_allclose(alt.exp_so(alt.hat_so(w)).numpy(), R.numpy(), atol=1e-11)
        np.testing.assert_allclose(alt.exp_so(alt.log_so(R)).numpy(), R.numpy(), atol=1e-11)

    for tc in golden["sym_cases"]:
        L = torch.tensor(tc["logS"], dtype=torch.float64)
        S = torch.tensor(tc["S"], dtype=torch.float64)
        np.testing.assert_allclose(alt.exp_sym(L).numpy(), S.numpy(), atol=1e-10)
        np.testing.assert_allclose(alt.log_sym(S).numpy(), L.numpy(), atol=1e-10)

    for tc in golden["aff_cases"]:
        M = torch.tensor(tc["M_col"], dtype=torch.float64)
        for mode in ("sse", "srl"):
            v = alt.parametrise_aff(M, mode=mode, convention="col")
            np.testing.assert_allclose(v.numpy(), tc[f"vec12_{mode}_col"], atol=1e-10)
            np.testing.assert_allclose(alt.unparametrise_aff(v, mode=mode, convention="col").numpy(), M.numpy(), atol=1e-10)

    for tc in golden["blend_cases"]:
        if tc["mode"] not in ("sse", "srl", "linear"):
            continue
        Ms_col = torch.tensor(tc["M_col"], dtype=torch.float64)
        w = torch.tensor(tc["weights"], dtype=torch.float64)
        np.testing.assert_allclose(
            alt.blend_aff(Ms_col, w, mode=tc["mode"], convention="col", consistent_rotation=tc["consistent_rotation"]).numpy(),
            tc["result_col"],
            atol=1e-10,
        )
        np.testing.assert_allclose(
            alt.blend_aff(Ms_col.transpose(-1, -2), w, mode=tc["mode"], convention="row", consistent_rotation=tc["consistent_rotation"]).numpy(),
            tc["result_row"],
            atol=1e-10,
        )


def test_torch_gradcheck_exp_log_sym_and_so() -> None:
    P = torch.tensor([[0.8, -0.6, 0.0], [0.6, 0.8, 0.0], [0.0, 0.0, 1.0]], dtype=torch.float64)

    # exp_sym: distinct, two equal, all equal, zero
    for diag in ([0.2, -0.5, 1.1], [0.5, 0.5, 1.2], [0.7, 0.7, 0.7], [0.0, 0.0, 0.0]):
        M0 = (P @ torch.diag(torch.tensor(diag, dtype=torch.float64)) @ P.T).requires_grad_(True)
        assert torch.autograd.gradcheck(lambda X: alt.exp_sym(0.5 * (X + X.T)), (M0,), eps=1e-6, atol=1e-4)

    # log_sym: distinct, two equal, identity
    for diag in ([0.4, 1.1, 2.7], [1.2, 1.2, 2.5], [1.0, 1.0, 1.0]):
        S0 = (P @ torch.diag(torch.tensor(diag, dtype=torch.float64)) @ P.T).requires_grad_(True)
        assert torch.autograd.gradcheck(lambda X: alt.log_sym(0.5 * (X + X.T)), (S0,), eps=1e-6, atol=1e-4)

    # exp_so / log_so at zero and general rotation
    for w_vals in ([0.0, 0.0, 0.0], [0.4, -0.7, 0.5]):
        w = torch.tensor(w_vals, dtype=torch.float64, requires_grad=True)
        assert torch.autograd.gradcheck(lambda x: alt.exp_so(alt.hat_so(x)), (w,), eps=1e-6, atol=1e-4)
        assert torch.autograd.gradcheck(lambda x: alt.log_so(alt.exp_so(alt.hat_so(x))), (w,), eps=1e-6, atol=1e-4)

    # exp_se / log_se pure translation & general screw
    for vec in ([0.0, 0.0, 0.0, 1.2, -0.5, 0.8], [0.3, -0.4, 0.5, 1.0, 0.2, -0.7]):
        v6 = torch.tensor(vec, dtype=torch.float64, requires_grad=True)
        def se_roundtrip(z: torch.Tensor) -> torch.Tensor:
            xi = alt.pad(alt.hat_so(z[:3]), z[3:], br=0.0, convention="col")
            return alt.log_se(alt.exp_se(xi, convention="col"), convention="col")
        assert torch.autograd.gradcheck(se_roundtrip, (v6,), eps=1e-6, atol=1e-4)


def test_torch_gradcheck_blend_and_float32() -> None:
    M0 = torch.eye(4, dtype=torch.float64)
    R1 = alt.exp_so(alt.hat_so(torch.tensor([0.3, -0.5, 0.8], dtype=torch.float64)))
    S1 = torch.diag(torch.tensor([1.4, 0.7, 1.1], dtype=torch.float64))
    M1 = alt.pad(R1 @ S1, torch.tensor([1.0, -0.5, 0.6], dtype=torch.float64))
    Ms = torch.stack([M0, M1], dim=0)
    w = torch.tensor([0.4, 0.6], dtype=torch.float64, requires_grad=True)
    assert torch.autograd.gradcheck(lambda ww: alt.blend_aff(Ms, ww, mode="sse"), (w,), eps=1e-6, atol=1e-4)
    assert torch.autograd.gradcheck(lambda ww: alt.blend_aff(Ms, ww, mode="srl"), (w,), eps=1e-6, atol=1e-4)

    # Check backward at exact theta = pi gives finite gradients (no NaN)
    # Use a nonsymmetric linear functional (entry [1, 0]) so loss is not identically 0!
    R_pi = alt.exp_so(alt.hat_so(torch.tensor([math.pi, 0.0, 0.0], dtype=torch.float64))).detach().requires_grad_(True)
    alt.log_so(R_pi)[2, 1].backward()
    assert torch.isfinite(R_pi.grad).all()

    # F10: near-pi angle retains true derivative d/dx log_so(exp_so([0,0,x]))[1,0] == 1.0
    x_np = torch.tensor(math.pi - 1e-9, dtype=torch.float64, requires_grad=True)
    val = alt.log_so(alt.exp_so(alt.hat_so(torch.stack([torch.zeros_like(x_np), torch.zeros_like(x_np), x_np]))))[1, 0]
    val.backward()
    assert abs(float(x_np.grad.item()) - 1.0) < 1e-3

    # F5: consistent_rotation=True unwraps +170 deg and -170 deg to midpoint 180 deg
    Rz170 = alt.pad(alt.exp_so(alt.hat_so(torch.tensor([0.0, 0.0, math.radians(170.0)], dtype=torch.float64))), torch.zeros(3, dtype=torch.float64))
    RzM170 = alt.pad(alt.exp_so(alt.hat_so(torch.tensor([0.0, 0.0, math.radians(-170.0)], dtype=torch.float64))), torch.zeros(3, dtype=torch.float64))
    mid_cons = alt.blend_aff(torch.stack([Rz170, RzM170]), torch.tensor([0.5, 0.5], dtype=torch.float64), mode="sse", consistent_rotation=True)
    np.testing.assert_allclose(mid_cons[:3, :3].detach().numpy(), np.diag([-1.0, -1.0, 1.0]), atol=1e-11)

    # F6: det <= 0 and non-SPD raise ValueError
    with pytest.raises(ValueError):
        alt.parametrise_gl(torch.diag(torch.tensor([-1.0, 1.0, 1.0], dtype=torch.float64)))
    with pytest.raises(ValueError):
        alt.log_sym(torch.diag(torch.tensor([-1.0, 1.0, 1.0], dtype=torch.float64)))

    # F7 & F8: extreme eigenvalues forward & finite backward, wide exp_sym
    S_ext = torch.diag(torch.tensor([1e-18, 1.0, 1.0], dtype=torch.float64)).requires_grad_(True)
    L_ext = alt.log_sym(S_ext)
    assert torch.isfinite(L_ext).all()
    L_ext.sum().backward()
    assert torch.isfinite(S_ext.grad).all()
    E_wide = alt.exp_sym(torch.diag(torch.tensor([-400.0, -400.0, 400.0], dtype=torch.float64)))
    assert torch.isfinite(E_wide).all() and E_wide[0, 0] > 0.0
    E_f32 = alt.exp_sym(torch.diag(torch.tensor([-10.0, 0.0, 10.0], dtype=torch.float32)))
    assert E_f32[0, 0] > 0.0

    # F9: float32 exp_se at omega = 2e-4
    xi_f32 = alt.pad(alt.hat_so(torch.tensor([0.0, 0.0, 2e-4], dtype=torch.float32)), torch.tensor([1.0, 0.0, 0.0], dtype=torch.float32), br=0.0)
    assert abs(float(alt.exp_se(xi_f32)[1, 3].item()) - 1e-4) < 1e-5

    # F21: batched lerp_aff & mismatched weight check
    assert alt.lerp_aff(torch.stack([M0, M1]), torch.stack([M1, M0]), 0.5).shape == (2, 4, 4)
    with pytest.raises(ValueError):
        alt.blend_aff(torch.stack([M0, M1]), torch.tensor([1.0], dtype=torch.float64), mode="linear")

    # float32 dtype preservation
    M_f32 = M1.to(torch.float32)
    v_f32 = alt.parametrise_aff(M_f32, mode="sse")
    assert v_f32.dtype == torch.float32
    M_rec = alt.unparametrise_aff(v_f32, mode="sse")
    assert M_rec.dtype == torch.float32
    assert torch.allclose(M_rec, M_f32, atol=1e-5)
