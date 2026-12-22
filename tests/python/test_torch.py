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


def test_torch_matches_golden_all_sections(golden: dict) -> None:
    for tc in golden["so3_cases"]:
        R = torch.tensor(tc["R"], dtype=torch.float64)
        w = torch.tensor(tc["omega"], dtype=torch.float64)
        np.testing.assert_allclose(alt.exp_so(alt.hat_so(w)).numpy(), R.numpy(), atol=1e-11)
        np.testing.assert_allclose(alt.exp_so(alt.log_so(R)).numpy(), R.numpy(), atol=1e-11)

    for tc in golden["soc_cases"]:
        R = torch.tensor(tc["R"], dtype=torch.float64)
        P = torch.tensor(tc["P"], dtype=torch.float64)
        got = alt.log_soc(R, P)
        np.testing.assert_allclose(got.numpy(), tc["logR"], atol=1e-10)

    for tc in golden["se3_cases"]:
        xi_col = torch.tensor(tc["xi_col"], dtype=torch.float64)
        SE_col = torch.tensor(tc["SE_col"], dtype=torch.float64)
        P_col = torch.tensor(tc["P_col"], dtype=torch.float64)
        np.testing.assert_allclose(alt.exp_se(xi_col, convention="col").numpy(), SE_col.numpy(), atol=1e-10)
        np.testing.assert_allclose(
            alt.exp_se(alt.log_sec(SE_col, P_col, convention="col"), convention="col").numpy(),
            SE_col.numpy(),
            atol=1e-9,
        )
        np.testing.assert_allclose(
            alt.exp_se(alt.log_sec(SE_col.T, P_col.T, convention="row"), convention="row").numpy(),
            SE_col.T.numpy(),
            atol=1e-9,
        )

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
            np.testing.assert_allclose(
                alt.unparametrise_aff(v, mode=mode, convention="col").numpy(), M.numpy(), atol=1e-10
            )
            # Exact row transpose duality
            v_row = alt.parametrise_aff(M.T, mode=mode, convention="row")
            expected_row = v.clone()
            expected_row[6:9] = -expected_row[6:9]
            np.testing.assert_allclose(v_row.numpy(), expected_row.numpy(), atol=1e-12)

    for tc in golden["frechet_so_cases"]:
        Rs = torch.tensor(tc["matrices"], dtype=torch.float64)
        w = torch.tensor(tc["weights"], dtype=torch.float64)
        got = alt.frechet_so(Rs, w, max_step=30)
        np.testing.assert_allclose(got.numpy(), tc["mean"], atol=1e-10)

    for tc in golden["frechet_sym_cases"]:
        Ss = torch.tensor(tc["matrices"], dtype=torch.float64)
        w = torch.tensor(tc["weights"], dtype=torch.float64)
        got = alt.frechet_sym(Ss, w, max_step=30)
        np.testing.assert_allclose(got.numpy(), tc["mean"], atol=1e-10)

    for tc in golden["quat_cases"]:
        qs = torch.tensor(tc["quats_xyzw"], dtype=torch.float64)
        w = torch.tensor(tc["weights"], dtype=torch.float64)
        got = alt.blend_quat(qs, w)
        np.testing.assert_allclose(got.numpy(), tc["result_xyzw"], atol=1e-10)

    # All 5 blend modes in both col and row conventions
    for tc in golden["blend_cases"]:
        Ms_col = torch.tensor(tc["M_col"], dtype=torch.float64)
        w = torch.tensor(tc["weights"], dtype=torch.float64)
        np.testing.assert_allclose(
            alt.blend_aff(
                Ms_col, w, mode=tc["mode"], convention="col", consistent_rotation=tc["consistent_rotation"]
            ).numpy(),
            tc["result_col"],
            atol=1e-10,
        )
        np.testing.assert_allclose(
            alt.blend_aff(
                Ms_col.transpose(-1, -2),
                w,
                mode=tc["mode"],
                convention="row",
                consistent_rotation=tc["consistent_rotation"],
            ).numpy(),
            tc["result_row"],
            atol=1e-10,
        )


def test_torch_gradcheck_sym_so_se_and_polar() -> None:
    P = torch.tensor([[0.8, -0.6, 0.0], [0.6, 0.8, 0.0], [0.0, 0.0, 1.0]], dtype=torch.float64)

    # exp_sym: distinct, double low (r=+1), double high (r=-1), equally spaced (r=0), triple, zero
    for diag in (
        [0.2, -0.5, 1.1],
        [0.5, 0.5, 1.2],
        [0.2, 1.2, 1.2],
        [-0.5, 0.25, 1.0],
        [0.7, 0.7, 0.7],
        [0.0, 0.0, 0.0],
    ):
        M0 = (P @ torch.diag(torch.tensor(diag, dtype=torch.float64)) @ P.T).requires_grad_(True)
        assert torch.autograd.gradcheck(lambda X: alt.exp_sym(0.5 * (X + X.T)), (M0,), eps=1e-6, atol=1e-5)

    # log_sym: distinct, double low, double high, equally spaced (r=0), identity
    for diag in (
        [0.4, 1.1, 2.7],
        [1.2, 1.2, 2.5],
        [0.4, 2.5, 2.5],
        [0.5, 1.25, 2.0],
        [1.0, 1.0, 1.0],
    ):
        S0 = (P @ torch.diag(torch.tensor(diag, dtype=torch.float64)) @ P.T).requires_grad_(True)
        assert torch.autograd.gradcheck(lambda X: alt.log_sym(0.5 * (X + X.T)), (S0,), eps=1e-6, atol=1e-5)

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

    # parametrise_gl & polar gradcheck at I_3, pure rotation, and general GL+(3)
    R_gen = alt.exp_so(alt.hat_so(torch.tensor([0.3, -0.4, 0.5], dtype=torch.float64)))
    S_gen = P @ torch.diag(torch.tensor([1.4, 0.7, 1.1], dtype=torch.float64)) @ P.T
    for A0 in (torch.eye(3, dtype=torch.float64), R_gen, R_gen @ S_gen):
        A_req = A0.clone().detach().requires_grad_(True)
        assert torch.autograd.gradcheck(lambda A: alt.parametrise_gl(A), (A_req,), eps=1e-6, atol=1e-5)
        assert torch.autograd.gradcheck(lambda A: alt.polar(A), (A_req,), eps=1e-6, atol=1e-5)

    # Ill-conditioned GL+(3) (kappa = 1e7) polar & log_sym accuracy
    P2 = torch.tensor([[1.0, 0.0, 0.0], [0.0, 0.6, -0.8], [0.0, 0.8, 0.6]], dtype=torch.float64)
    S_ill = P2 @ torch.diag(torch.tensor([1e-7, 1.0, 1.0], dtype=torch.float64)) @ P2.T
    R_ill = P @ P2
    A_ill = R_ill @ S_ill
    logS_ill, R_got = alt.parametrise_gl(A_ill)
    np.testing.assert_allclose(R_got.numpy(), R_ill.numpy(), atol=1e-12)
    np.testing.assert_allclose(alt.exp_sym(logS_ill).numpy(), S_ill.numpy(), atol=1e-12)


def test_torch_gradcheck_blend_frechet_lerp_and_deform() -> None:
    M0 = torch.eye(4, dtype=torch.float64)
    R1 = alt.exp_so(alt.hat_so(torch.tensor([0.3, -0.5, 0.8], dtype=torch.float64)))
    S1 = torch.diag(torch.tensor([1.4, 0.7, 1.1], dtype=torch.float64))
    M1 = alt.pad(R1 @ S1, torch.tensor([1.0, -0.5, 0.6], dtype=torch.float64))
    R2 = alt.exp_so(alt.hat_so(torch.tensor([-0.4, 0.6, -0.2], dtype=torch.float64)))
    S2 = torch.diag(torch.tensor([0.8, 1.3, 0.9], dtype=torch.float64))
    M2 = alt.pad(R2 @ S2, torch.tensor([-0.7, 0.9, -0.3], dtype=torch.float64))
    Ms = torch.stack([M0, M1, M2], dim=0)

    # Single & batched blend_aff across all 5 modes
    w_batch = torch.tensor([[0.4, 0.4, 0.2], [0.2, 0.3, 0.5]], dtype=torch.float64, requires_grad=True)
    for mode in ("sse", "srl", "frechet_srl", "quat_linear", "linear"):
        assert torch.autograd.gradcheck(
            lambda ww, m=mode: alt.blend_aff(Ms, ww, mode=m),
            (w_batch,),
            eps=1e-6,
            atol=1e-4,
        )

    # frechet_so, frechet_sym, blend_quat gradcheck
    Rs = Ms[:, :3, :3].clone()
    # Extract true rotations for frechet_so
    _, Rs_pure = alt.parametrise_gl(Rs)
    Ss_pure = torch.stack([torch.eye(3, dtype=torch.float64), S1, S2], dim=0)
    qs = alt._rot_to_quat_xyzw(Rs_pure)
    w_f = torch.tensor([0.3, 0.5, 0.2], dtype=torch.float64, requires_grad=True)
    assert torch.autograd.gradcheck(lambda ww: alt.frechet_so(Rs_pure, ww), (w_f,), eps=1e-6, atol=1e-4)
    assert torch.autograd.gradcheck(lambda ww: alt.frechet_sym(Ss_pure, ww), (w_f,), eps=1e-6, atol=1e-4)
    assert torch.autograd.gradcheck(lambda ww: alt.blend_quat(qs, ww), (w_f,), eps=1e-6, atol=1e-4)

    # Batched lerp_aff with tensor t requires_grad=True
    t_b = torch.tensor([0.25, 0.7], dtype=torch.float64, requires_grad=True)
    assert torch.autograd.gradcheck(
        lambda tt: alt.lerp_aff(torch.stack([M0, M1]), torch.stack([M1, M2]), tt, mode="sse"),
        (t_b,),
        eps=1e-6,
        atol=1e-4,
    )

    # deform_points gradcheck w.r.t. points, weights, Ms, and xi (both return_linear False & True)
    pts = torch.tensor([[1.0, -0.5, 0.3], [0.2, 1.3, -0.8]], dtype=torch.float64, requires_grad=True)
    W = torch.tensor([[0.2, 0.5, 0.3], [0.4, 0.1, 0.3]], dtype=torch.float64, requires_grad=True)
    Ms_g = Ms.clone().detach().requires_grad_(True)
    xi_g = alt.parametrise_handles(Ms, mode="sse").detach().requires_grad_(True)

    assert torch.autograd.gradcheck(
        lambda p, w, m: alt.deform_points(p, w, m, mode="sse"),
        (pts, W, Ms_g),
        eps=1e-6,
        atol=1e-4,
    )
    assert torch.autograd.gradcheck(
        lambda p, w, x: alt.deform_points(p, w, xi=x, mode="srl", return_linear=True),
        (pts, W, xi_g),
        eps=1e-6,
        atol=1e-4,
    )


def test_torch_edge_cases_and_validation() -> None:
    M0 = torch.eye(4, dtype=torch.float64)
    R1 = alt.exp_so(alt.hat_so(torch.tensor([0.3, -0.5, 0.8], dtype=torch.float64)))
    S1 = torch.diag(torch.tensor([1.4, 0.7, 1.1], dtype=torch.float64))
    M1 = alt.pad(R1 @ S1, torch.tensor([1.0, -0.5, 0.6], dtype=torch.float64))

    # Backward at exact theta = pi gives finite gradients (no NaN)
    R_pi = alt.exp_so(alt.hat_so(torch.tensor([math.pi, 0.0, 0.0], dtype=torch.float64))).detach().requires_grad_(True)
    alt.log_so(R_pi)[2, 1].backward()
    assert torch.isfinite(R_pi.grad).all()

    # Near-pi angle retains true derivative d/dx log_so(exp_so([0,0,x]))[1,0] == 1.0
    x_np = torch.tensor(math.pi - 1e-9, dtype=torch.float64, requires_grad=True)
    val = alt.log_so(alt.exp_so(alt.hat_so(torch.stack([torch.zeros_like(x_np), torch.zeros_like(x_np), x_np]))))[1, 0]
    val.backward()
    assert abs(float(x_np.grad.item()) - 1.0) < 1e-3

    # consistent_rotation=True unwraps +170 deg and -170 deg to midpoint 180 deg
    Rz170 = alt.pad(alt.exp_so(alt.hat_so(torch.tensor([0.0, 0.0, math.radians(170.0)], dtype=torch.float64))), torch.zeros(3, dtype=torch.float64))
    RzM170 = alt.pad(alt.exp_so(alt.hat_so(torch.tensor([0.0, 0.0, math.radians(-170.0)], dtype=torch.float64))), torch.zeros(3, dtype=torch.float64))
    mid_cons = alt.blend_aff(torch.stack([Rz170, RzM170]), torch.tensor([0.5, 0.5], dtype=torch.float64), mode="sse", consistent_rotation=True)
    np.testing.assert_allclose(mid_cons[:3, :3].detach().numpy(), np.diag([-1.0, -1.0, 1.0]), atol=1e-11)

    # det <= 0 and non-SPD raise ValueError on CPU default and check_valid=True
    bad_gl = torch.diag(torch.tensor([-1.0, 1.0, 1.0], dtype=torch.float64))
    with pytest.raises(ValueError):
        alt.parametrise_gl(bad_gl)
    with pytest.raises(ValueError):
        alt.log_sym(bad_gl)

    # check_valid=False masks invalid entries to NaN (never returns O^-(3) reflection!)
    logS_bad, R_bad = alt.parametrise_gl(bad_gl, check_valid=False)
    assert torch.isnan(logS_bad).all() and torch.isnan(R_bad).all()
    assert torch.isnan(alt.log_sym(bad_gl, check_valid=False)).all()

    # Extreme eigenvalues forward accuracy & finite backward (single tiny r<0, single tiny r>=0, two tiny)
    for ext in (
        [1e-18, 1.0, 1.0],
        [1e-18, 1.0, 2.0],
        [1e-18, 0.5, 2.5],
        [1e-18, 1e-18, 1.0],
        [1e-3, 1e-3, 3.0],
        [1e-3, 2e-3, 3.0],
        [1.6e-3, 1.6e-3, 3.0],
    ):
        S_ext = torch.diag(torch.tensor(ext, dtype=torch.float64)).requires_grad_(True)
        L_ext = alt.log_sym(S_ext)
        assert torch.isfinite(L_ext).all()
        np.testing.assert_allclose(
            torch.diag(L_ext).detach().numpy(),
            np.log(np.array(ext, dtype=np.float64)),
            atol=1e-10,
        )
        L_ext.sum().backward()
        assert torch.isfinite(S_ext.grad).all()

    # F2 float32 single-tiny with r >= 0
    for ext32, tol32 in (([1e-7, 1.0, 2.0], 1e-4), ([1e-4, 1.0, 2.0], 1e-4)):
        S32 = torch.diag(torch.tensor(ext32, dtype=torch.float32))
        L32 = alt.log_sym(S32)
        np.testing.assert_allclose(
            torch.diag(L32).numpy(),
            np.log(np.array(ext32, dtype=np.float32)),
            atol=tol32,
        )

    # F4: Trace-normalized Sylvester SPD check handles tiny and huge valid scales
    P_rot = torch.tensor([[0.8, -0.6, 0.0], [0.6, 0.8, 0.0], [0.0, 0.0, 1.0]], dtype=torch.float64)
    for dtype, scale in (
        (torch.float32, 1e-16),
        (torch.float32, 1e15),
        (torch.float64, 1e-110),
        (torch.float64, 1e110),
    ):
        Pr = P_rot.to(dtype)
        d_base = torch.tensor([0.5, 1.0, 2.0], dtype=dtype)
        S_sc = scale * (Pr @ torch.diag(d_base) @ Pr.T)
        L_sc = alt.log_sym(S_sc)
        L_ref = Pr @ torch.diag(torch.log(d_base) + math.log(scale)) @ Pr.T
        assert torch.isfinite(L_sc).all()
        assert torch.allclose(L_sc, L_ref, rtol=1e-4 if dtype == torch.float32 else 1e-12, atol=1e-4 if dtype == torch.float32 else 1e-12)

    # F5: float16 / bfloat16 upcast cleanly without Inf/NaN
    for htype in (torch.float16, torch.bfloat16):
        S_h = torch.diag(torch.tensor([0.5, 1.0, 2.0], dtype=htype))
        assert torch.isfinite(alt.log_sym(S_h)).all() and alt.log_sym(S_h).dtype == htype
        assert torch.isfinite(alt.exp_sym(alt.log_sym(S_h))).all() and alt.exp_sym(alt.log_sym(S_h)).dtype == htype

    # F6: complement_identity=False with zero weight sum masks to NaN when check_valid=False
    Rs_z = torch.eye(3, dtype=torch.float64).expand(2, 3, 3).clone()
    w_z = torch.tensor([0.5, -0.5], dtype=torch.float64)
    assert torch.isnan(alt.frechet_so(Rs_z, w_z, complement_identity=False, check_valid=False)).all()
    assert torch.isnan(alt.frechet_sym(Rs_z, w_z, complement_identity=False, check_valid=False)).all()
    with pytest.raises(ValueError):
        alt.frechet_so(Rs_z, w_z, complement_identity=False, check_valid=True)

    # F3: README deform_points example runs cleanly as documented
    pts_rm = torch.randn(32, 3, dtype=torch.float64)
    W_rm = torch.softmax(torch.randn(32, 2, dtype=torch.float64), dim=-1)
    p_rm, A_rm = alt.deform_points(pts_rm, W_rm, torch.stack([M0, M1]), mode="sse", return_linear=True)
    assert p_rm.shape == (32, 3) and A_rm.shape == (32, 3, 3)

    # Wide exp_sym in float64 and float32
    E_wide = alt.exp_sym(torch.diag(torch.tensor([-400.0, -400.0, 400.0], dtype=torch.float64)))
    assert torch.isfinite(E_wide).all() and E_wide[0, 0] > 0.0
    np.testing.assert_allclose(
        torch.diag(E_wide).numpy(),
        np.exp(np.array([-400.0, -400.0, 400.0], dtype=np.float64)),
        rtol=1e-12,
    )
    E_f32 = alt.exp_sym(torch.diag(torch.tensor([-10.0, 0.0, 10.0], dtype=torch.float32)))
    assert E_f32[0, 0] > 0.0
    np.testing.assert_allclose(
        torch.diag(E_f32).numpy(),
        np.exp(np.array([-10.0, 0.0, 10.0], dtype=np.float32)),
        rtol=1e-5,
    )

    # float32 exp_se at omega = 2e-4
    xi_f32 = alt.pad(alt.hat_so(torch.tensor([0.0, 0.0, 2e-4], dtype=torch.float32)), torch.tensor([1.0, 0.0, 0.0], dtype=torch.float32), br=0.0)
    assert abs(float(alt.exp_se(xi_f32)[1, 3].item()) - 1e-4) < 1e-5

    # Batched lerp_aff & mismatched weight check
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

    # linear_part & transform_points parity
    p_test = torch.tensor([0.5, -1.2, 0.7], dtype=torch.float64)
    np.testing.assert_allclose(alt.linear_part(M1).numpy(), M1[:3, :3].numpy(), atol=1e-15)
    np.testing.assert_allclose(
        alt.transform_points(M1, p_test, convention="col").numpy(),
        (M1[:3, :3] @ p_test + M1[:3, 3]).numpy(),
        atol=1e-14,
    )
    np.testing.assert_allclose(
        alt.transform_points(M1.T, p_test, convention="row").numpy(),
        (p_test @ M1.T[:3, :3] + M1.T[3, :3]).numpy(),
        atol=1e-14,
    )


def test_torch_deform_points_parity_and_sparse() -> None:
    rng = np.random.default_rng(7)
    K, V = 5, 12
    Ms_list = [torch.eye(4, dtype=torch.float64)]
    for _ in range(K - 1):
        R = alt.exp_so(alt.hat_so(torch.tensor(rng.uniform(-1.5, 1.5, 3), dtype=torch.float64)))
        L = torch.tensor(rng.uniform(-0.4, 0.4, (3, 3)), dtype=torch.float64)
        S = alt.exp_sym(0.5 * (L + L.T))
        t = torch.tensor(rng.uniform(-2.0, 2.0, 3), dtype=torch.float64)
        Ms_list.append(alt.pad(R @ S, t, convention="col"))
    Ms_col = torch.stack(Ms_list, dim=0)
    Ms_row = Ms_col.transpose(-1, -2)
    pts = torch.tensor(rng.standard_normal((V, 3)), dtype=torch.float64)
    # Include sum(weights) != 1 to verify identity complement parity
    W = torch.tensor(rng.uniform(0.0, 0.35, (V, K)), dtype=torch.float64)

    for mode in ("sse", "srl"):
        for conv in ("col", "row"):
            Ms = Ms_col if conv == "col" else Ms_row
            for cons in (True, False):
                p_got, A_got = alt.deform_points(
                    pts, W, Ms, mode=mode, convention=conv, consistent_rotation=cons, return_linear=True
                )
                M_ref = torch.stack(
                    [alt.blend_aff(Ms, W[v], mode=mode, convention=conv, consistent_rotation=cons) for v in range(V)],
                    dim=0,
                )
                p_ref = alt.transform_points(M_ref, pts, convention=conv)
                np.testing.assert_allclose(p_got.numpy(), p_ref.numpy(), atol=1e-11)
                np.testing.assert_allclose(A_got.numpy(), M_ref[:, :3, :3].numpy(), atol=1e-11)

        # Pre-parametrised xi parity (col and row)
        xi_col = alt.parametrise_handles(Ms_col, mode=mode, convention="col")
        p_xi = alt.deform_points(pts, W, xi=xi_col, mode=mode, convention="col")
        p_ms = alt.deform_points(pts, W, Ms_col, mode=mode, convention="col")
        np.testing.assert_allclose(p_xi.numpy(), p_ms.numpy(), atol=1e-13)

        xi_row = alt.parametrise_handles(Ms_row, mode=mode, convention="row")
        p_xi_r = alt.deform_points(pts, W, xi=xi_row, mode=mode, convention="row")
        np.testing.assert_allclose(p_xi_r.numpy(), p_ms.numpy(), atol=1e-13)

    # Sparse COO and CSR parity
    W_sp = W.clone()
    W_sp[W_sp < 0.15] = 0.0
    p_dense = alt.deform_points(pts, W_sp, Ms_col, mode="sse")
    p_coo = alt.deform_points(pts, W_sp.to_sparse_coo(), Ms_col, mode="sse")
    p_csr = alt.deform_points(pts, W_sp.to_sparse_csr(), Ms_col, mode="sse")
    np.testing.assert_allclose(p_coo.numpy(), p_dense.numpy(), atol=1e-12)
    np.testing.assert_allclose(p_csr.numpy(), p_dense.numpy(), atol=1e-12)

    # Wide float32 scale parity in fused deform_points kernel
    M_wide = torch.stack(
        [
            torch.eye(4, dtype=torch.float32),
            alt.pad(
                alt.exp_sym(torch.diag(torch.tensor([-8.0, 0.0, 8.0], dtype=torch.float32))),
                torch.tensor([1.0, -2.0, 0.5], dtype=torch.float32),
            ),
        ],
        dim=0,
    )
    W_w = torch.tensor([[0.0, 1.0], [0.5, 0.5]], dtype=torch.float32)
    p_w = torch.tensor([[0.3, -0.4, 0.2], [1.0, 0.5, -0.2]], dtype=torch.float32)
    p_wf, A_wf = alt.deform_points(p_w, W_w, M_wide, mode="sse", return_linear=True)
    M_wref = torch.stack([alt.blend_aff(M_wide, W_w[i], mode="sse") for i in range(2)], dim=0)
    assert torch.allclose(p_wf, alt.transform_points(M_wref, p_w), rtol=1e-4, atol=1e-4)
    assert torch.allclose(A_wf, M_wref[:, :3, :3], rtol=1e-4, atol=1e-4)

    # Invalid argument checks
    with pytest.raises(ValueError):
        alt.deform_points(pts, W, Ms_col, xi=alt.parametrise_handles(Ms_col))
    with pytest.raises(ValueError):
        alt.deform_points(pts, W)


@pytest.mark.skipif(not torch.cuda.is_available(), reason="CUDA required")
def test_torch_cuda_parity_and_zero_sync() -> None:
    device = torch.device("cuda")
    rng = np.random.default_rng(123)
    K, V = 8, 64

    def make_handles(dtype: torch.dtype) -> torch.Tensor:
        out = [torch.eye(4, dtype=dtype)]
        for _ in range(K - 1):
            R = alt.exp_so(alt.hat_so(torch.tensor(rng.uniform(-1.0, 1.0, 3), dtype=dtype)))
            L = torch.tensor(rng.uniform(-0.3, 0.3, (3, 3)), dtype=dtype)
            S = alt.exp_sym(0.5 * (L + L.T))
            t = torch.tensor(rng.uniform(-1.5, 1.5, 3), dtype=dtype)
            out.append(alt.pad(R @ S, t))
        return torch.stack(out, dim=0)

    for dtype, tol in ((torch.float64, 1e-10), (torch.float32, 1e-4)):
        Ms_cpu = make_handles(dtype)
        W_cpu = torch.tensor(rng.dirichlet(np.ones(K), size=V), dtype=dtype)
        pts_cpu = torch.tensor(rng.standard_normal((V, 3)), dtype=dtype)
        p_cpu, A_cpu = alt.deform_points(pts_cpu, W_cpu, Ms_cpu, mode="sse", return_linear=True)
        p_gpu, A_gpu = alt.deform_points(
            pts_cpu.to(device), W_cpu.to(device), Ms_cpu.to(device), mode="sse", return_linear=True
        )
        np.testing.assert_allclose(p_gpu.cpu().numpy(), p_cpu.numpy(), rtol=tol, atol=tol)
        np.testing.assert_allclose(A_gpu.cpu().numpy(), A_cpu.numpy(), rtol=tol, atol=tol)

    # Zero host-device synchronization verification (forward + backward)
    Ms_g = make_handles(torch.float32).to(device).requires_grad_(True)
    W_g = torch.tensor(rng.dirichlet(np.ones(K), size=V), dtype=torch.float32, device=device).requires_grad_(True)
    W_csr = W_g.detach().to_sparse_csr()
    pts_g = torch.tensor(rng.standard_normal((V, 3)), dtype=torch.float32, device=device).requires_grad_(True)
    S_g = torch.eye(3, dtype=torch.float32, device=device).expand(V, 3, 3).contiguous()
    S_g = (S_g + 0.1 * alt._sym(torch.randn(V, 3, 3, device=device))).detach().requires_grad_(True)
    L_g = alt._sym(torch.randn(V, 3, 3, device=device) * 0.2).detach().requires_grad_(True)
    Rs_g = alt.parametrise_gl(Ms_g.detach()[:, :3, :3])[1].detach().requires_grad_(True)
    Ss_g = alt.exp_sym(alt.parametrise_gl(Ms_g.detach()[:, :3, :3])[0]).detach().requires_grad_(True)
    qs_g = alt._rot_to_quat_xyzw(Rs_g.detach()).detach().requires_grad_(True)
    t_lerp = torch.linspace(0.0, 1.0, V, device=device).requires_grad_(True)

    # Warm up TorchScript & CUDA kernels outside strict sync mode
    _ = alt.exp_sym(L_g)
    _ = alt.log_sym(S_g)
    _ = alt.parametrise_gl(Ms_g[:, :3, :3])
    _ = alt.deform_points(pts_g, W_g, Ms_g, mode="sse", return_linear=True)
    torch.cuda.synchronize()

    torch.cuda.set_sync_debug_mode("error")
    try:
        # Core ops + backward
        loss = (
            alt.exp_sym(L_g).sum()
            + alt.log_sym(S_g).sum()
            + sum(x.sum() for x in alt.parametrise_gl(Ms_g[:, :3, :3]))
            + alt.parametrise_aff(Ms_g).sum()
            + alt.unparametrise_aff(alt.parametrise_handles(Ms_g)).sum()
            + alt.frechet_so(Rs_g, W_g).sum()
            + alt.frechet_sym(Ss_g, W_g).sum()
            + alt.blend_quat(qs_g, W_g).sum()
            + alt.lerp_aff(Ms_g[0], Ms_g[1], t_lerp, mode="sse").sum()
        )
        for mode in ("sse", "srl", "frechet_srl", "quat_linear", "linear"):
            loss = loss + alt.blend_aff(Ms_g, W_g, mode=mode).sum()
        p_d, A_d = alt.deform_points(pts_g, W_g, Ms_g, mode="sse", return_linear=True)
        loss = loss + p_d.sum() + A_d.sum()
        loss = loss + alt.deform_points(pts_g.detach(), W_csr, Ms_g.detach(), mode="srl").sum()
        loss.backward()
    finally:
        torch.cuda.set_sync_debug_mode(0)

    # Verify explicit check_valid=True raises on CUDA when requested
    bad_cuda = torch.diag(torch.tensor([-1.0, 1.0, 1.0], dtype=torch.float32, device=device))
    with pytest.raises(ValueError):
        alt.parametrise_gl(bad_cuda, check_valid=True)
    with pytest.raises(ValueError):
        alt.log_sym(bad_cuda, check_valid=True)
