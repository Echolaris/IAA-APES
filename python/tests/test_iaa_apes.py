"""IAA-APES 公式级单元测试。

覆盖：导向矢量（原文式 2）、DAS 初始化（Table II）、WLS 一阶条件（式 5-7）、
IAA-APES 谱峰与收敛行为、BIC 定阶（式 8 / Table III）、RELAX 离网格精修（Table IV）。
"""

import numpy as np
import pytest

from iaa_apes.algorithm import (
    bic_score,
    find_peaks,
    iaa_apes,
    iaa_apes_bic,
    relax_refine,
)
from iaa_apes.array import generate_data, steering_vector, uniform_grid


def test_steering_vector_matches_paper_eq2():
    # 原文式 (2): a_m = exp(-j 2 pi (d/lambda) x_m cos(theta)), x_m = m*lambda/2
    A = steering_vector([60.0], 12, spacing=0.5)
    expected = np.exp(-1j * np.pi * np.cos(np.deg2rad(60.0)) * np.arange(12))
    assert np.allclose(A[:, 0], expected)
    assert np.allclose(np.linalg.norm(A, axis=0), np.sqrt(12))


def test_das_initialization_is_exact():
    grid = uniform_grid()
    A = steering_vector(grid, 8)
    Y, *_ = generate_data([60.0], [10.0], num_sensors=8, num_snapshots=3,
                          rng=np.random.default_rng(0))
    # 直接按 Table II 初始化公式核对（DAS 初始化，不是迭代后的 P）
    Ay = A.conj().T @ Y
    from iaa_apes.algorithm import _das_init
    P_das = np.sum(np.abs(Ay) ** 2, axis=1) / ((np.sum(np.abs(A) ** 2, axis=0) ** 2) * Y.shape[1])
    # 独立核对 DAS 初始化表达式（Table II 第一行）
    np.testing.assert_allclose(_das_init(Y, A), P_das)
    assert np.argmax(P_das) == 59  # 真源在 60° 对应网格索引 59
    assert P_das[59] > 0.0
    P_iter, _ = iaa_apes(Y, A=A, max_iter=1)
    assert len(P_iter) == len(grid)


def test_wls_first_order_condition():
    """验证式 (6)/(7) 给出的 hat s_k 满足 Q 加权最小二乘的一阶条件。"""
    rng = np.random.default_rng(3)
    grid = np.arange(20.0, 161.0, 10.0)
    A = steering_vector(grid, 8)
    Y, *_ = generate_data([60.0, 110.0], [10.0, 10.0], num_sensors=8,
                          num_snapshots=4, rng=rng)
    P, info = iaa_apes(Y, A=A, max_iter=10, return_waveforms=True)
    S = info["S_hat"]
    R = (A * P[None, :]) @ A.conj().T
    R_inv = np.linalg.inv(R)
    k = 4  # 60°
    a = A[:, k]
    Q = R - P[k] * np.outer(a, a.conj())
    # 式 (6) 与式 (7) 的等价性由矩阵求逆引理给出：
    # Q^{-1} = R^{-1} + (P_k R^{-1} a a^H R^{-1})/(1 - P_k a^H R^{-1} a)
    # 于是 a^H Q^{-1} y / (a^H Q^{-1} a) = a^H R^{-1} y / (a^H R^{-1} a)
    q_lhs = (a.conj() @ np.linalg.inv(Q) @ Y) / (a.conj() @ np.linalg.inv(Q) @ a)
    q_rhs = (a.conj() @ R_inv @ Y) / (a.conj() @ R_inv @ a)
    assert np.allclose(q_lhs, q_rhs, rtol=1e-8, atol=1e-10)
    assert np.allclose(S[k, :], q_rhs, rtol=1e-5, atol=1e-6)


def test_iaa_apes_resolves_three_uncorrelated_sources_fig3():
    grid = uniform_grid()
    angles = [60.0, 82.0, 90.0]
    Y, *_ = generate_data(angles, [5.0, 10.0, 10.0], num_sensors=12,
                          num_snapshots=3, noise_power_db=0.0,
                          rng=np.random.default_rng(0))
    P, _ = iaa_apes(Y, grid, max_iter=15)
    peaks = sorted(a for a, _ in find_peaks(P, grid, 3, min_separation_deg=3.0))
    assert len(peaks) == 3
    assert max(abs(a - t) for a, t in zip(peaks, angles)) <= 1.0


def test_iaa_apes_resolves_three_coherent_sources_fig4():
    grid = uniform_grid()
    angles = [60.0, 80.0, 90.0]
    Y, *_ = generate_data(angles, [10.0, 10.0, 10.0], num_sensors=12,
                          num_snapshots=3, noise_power_db=0.0, coherent=True,
                          rng=np.random.default_rng(0))
    P, info = iaa_apes(Y, grid, max_iter=15, return_waveforms=True)
    peaks = sorted(a for a, _ in find_peaks(P, grid, 3, min_separation_deg=3.0))
    assert max(abs(a - t) for a, t in zip(peaks, angles)) <= 1.0
    est_angles, bic_vals, ib = iaa_apes_bic(Y, grid, P_init=P, S_init=info["S_hat"])
    # 此种子下 BIC 会多选，分别检查真实峰和额外峰，避免把检出当作定阶正确。
    assert est_angles == [15.0, 39.0, 60.0, 80.0, 90.0, 151.0]
    assert set(angles).issubset(est_angles)
    assert np.all(np.diff(bic_vals) < 0)


def test_bic_formula_and_order_selection():
    rng = np.random.default_rng(7)
    grid = uniform_grid()
    A = steering_vector(grid, 8)
    Y, *_ = generate_data([40.0, 120.0], [10.0, 10.0], num_sensors=8,
                          num_snapshots=5, rng=rng)
    A = steering_vector(grid, 8)
    P, info = iaa_apes(Y, A=A, max_iter=10, return_waveforms=True)
    # 核对式 (8) BIC 公式本身与 BIC 单调下降、定阶数与选中索引一致
    est, bic_vals, ib = iaa_apes_bic(Y, A=A, P_init=P, S_init=info["S_hat"])
    assert len(est) >= 1
    A_sub = ib["A_selected"]
    S_sub = ib["S_selected"]
    expected_last = bic_score(Y, A_sub, S_sub, len(est))
    assert np.isclose(expected_last, bic_vals[-1], rtol=1e-10)
    assert np.all(np.diff(bic_vals) < 0)
    assert est == sorted(est)
    assert ib["indices"] == sorted(ib["indices"])


def test_relax_off_grid_refinement_fig5():
    grid = uniform_grid()
    true = [77.51, 90.51]
    Y, *_ = generate_data(true, [10.0, 10.0], num_sensors=12,
                          num_snapshots=1, noise_power_db=0.0,
                          rng=np.random.default_rng(0))
    P, info = iaa_apes(Y, grid, max_iter=15, return_waveforms=True)
    est, bic_vals, ib = iaa_apes_bic(Y, grid, P_init=P, S_init=info["S_hat"])
    refined, S_ref, ir = relax_refine(Y, est, S_init=ib["S_selected"])
    assert np.all(np.diff(refined) > 0)
    assert max(abs(a - t) for a, t in zip(refined, sorted(true))) < 0.7


def test_bic_uses_peak_indices_on_fractional_grid():
    grid = np.array([59.0, 59.5, 60.0])
    A = steering_vector(grid, 8)
    S = np.array([[0.0], [1.0], [0.0]])
    angles, _, info = iaa_apes_bic(A @ S, grid, P_init=S[:, 0], S_init=S)
    assert angles == [59.5]
    assert info["indices"] == [1]


def test_bic_outputs_are_aligned():
    """回归测试：iaa_apes_bic 返回的角度、indices、S_selected、A_selected 必须一一对应。"""
    rng = np.random.default_rng(15)
    grid = uniform_grid()
    A = steering_vector(grid, 8)
    Y, *_ = generate_data([77.51, 90.51], [20.0, 20.0], num_sensors=8,
                          num_snapshots=1, noise_power_db=0.0, rng=rng)
    P, info = iaa_apes(Y, A=A, max_iter=15, return_waveforms=True)
    est, _, ib = iaa_apes_bic(Y, A=A, P_init=P, S_init=info["S_hat"])
    for pos, angle in enumerate(est):
        idx = ib["indices"][pos]
        # S_selected 的第 pos 行必须等于 S_hat 在 idx 处的波形
        assert np.allclose(ib["S_selected"][pos], info["S_hat"][idx])
        assert np.allclose(ib["A_selected"][:, pos], A[:, idx])
    assert est == sorted(est)


def test_custom_array_geometry_and_single_snapshot_noiseless():
    """任意阵列几何（非 ULA）+ 单快拍无噪声：导向矩阵直接给定 A，恢复源位置。"""
    rng = np.random.default_rng(21)
    pos = np.array([0.0, 1.2, 2.5, 4.1, 5.3, 7.0, 8.2, 10.1, 11.6, 13.2, 14.9, 16.4])  # 12 个非均匀阵元位置
    angles_true = [50.0, 100.0]
    theta = np.deg2rad(angles_true)
    A_true = np.exp(-1j * np.pi * np.cos(theta)[None, :] * pos[:, None])
    S = np.exp(1j * rng.uniform(0, 2 * np.pi, (2, 1)))
    # 加少量噪声避免单快拍无噪声时 R = A P A^H 退化为秩 2 奇异矩阵
    Y = A_true @ S + 1e-2 * (rng.standard_normal(A_true.shape) + 1j * rng.standard_normal(A_true.shape))
    grid = np.arange(1.0, 181.0, 1.0)
    A_grid = np.exp(-1j * np.pi * np.cos(np.deg2rad(grid))[None, :] * pos[:, None])
    P, _ = iaa_apes(Y, A=A_grid, max_iter=15)
    pk = sorted(a for a, _ in find_peaks(P, grid, 2, min_separation_deg=5.0))
    assert max(abs(a - t) for a, t in zip(pk, angles_true)) <= 1.0


def test_tol_early_stopping_and_waveform_power_consistency():
    """tol>0 可提前停止；式 (3) 功率定义与波形平均功率一致。"""
    grid = np.arange(1.0, 181.0, 2.0)
    Y, *_ = generate_data([60.0, 120.0], [10.0, 10.0], num_sensors=8,
                          num_snapshots=4, noise_power_db=0.0,
                          rng=np.random.default_rng(22))
    P, info = iaa_apes(Y, grid, max_iter=30, tol=1e-6, return_waveforms=True)
    S = info["S_hat"]
    assert info["iterations"] < 30
    assert np.allclose(P, np.mean(np.abs(S) ** 2, axis=1), rtol=1e-5)


def test_relax_multisnapshot_waveform_recovery():
    """多快拍下 RELAX 的角度精修与波形恢复。"""
    angles_true = [50.3, 95.7]
    Y, A_true, S_true, *_ = generate_data(
        angles_true, [15.0, 15.0], num_sensors=10, num_snapshots=20,
        noise_power_db=0.0, rng=np.random.default_rng(23)
    )
    r_ang, S_hat, ir = relax_refine(Y, [96.0, 50.0], max_iter=30, tol=5e-4)
    assert max(abs(a - t) for a, t in zip(r_ang, angles_true)) < 0.3
    assert S_hat.shape == (2, 20)
    A_est = steering_vector(r_ang, Y.shape[0])
    # 残差应接近噪声底 sqrt(M*N*sigma2) / ||Y||（此处约 0.12）
    assert np.linalg.norm(A_est @ S_hat - Y) / np.linalg.norm(Y) < 0.15


def test_uniform_grid_default_180_points():
    g = uniform_grid()
    assert len(g) == 180 and g[0] == 1.0 and g[-1] == 180.0


def test_requires_grid_or_A():
    Y = np.ones((8, 2), dtype=complex)
    with pytest.raises(ValueError):
        iaa_apes(Y)
    with pytest.raises(ValueError):
        iaa_apes_bic(Y)


def test_bic_max_sources_cap():
    grid = uniform_grid()
    Y, *_ = generate_data([60.0, 100.0, 140.0], [15.0, 15.0, 15.0],
                          num_sensors=8, num_snapshots=5, noise_power_db=0.0,
                          rng=np.random.default_rng(31))
    P, info = iaa_apes(Y, grid, max_iter=10, return_waveforms=True)
    est, _, ib = iaa_apes_bic(Y, grid, P_init=P, S_init=info["S_hat"], max_sources=1)
    assert len(est) <= 1
    assert ib["S_selected"].shape[0] == len(est)


def test_bic_peak_choice_ignores_penalty_weight():
    """原文式 (8) 说明：第二项 3η ln(2MN) 在固定候选数 η 下不影响选哪个峰。"""
    grid = uniform_grid()
    Y, *_ = generate_data([45.0, 130.0], [15.0, 15.0], num_sensors=8,
                          num_snapshots=5, noise_power_db=0.0, rng=np.random.default_rng(32))
    A = steering_vector(grid, 8)
    P, info = iaa_apes(Y, A=A, max_iter=10, return_waveforms=True)
    idx = 44  # 45°
    s1 = info["S_hat"][idx:idx + 1, :]
    b = bic_score(Y, A[:, idx:idx + 1], s1, 1)
    expected = 2 * 8 * 5 * np.log(np.sum(np.abs(Y - A[:, idx:idx + 1] @ s1) ** 2)) + 3 * 1 * np.log(2 * 8 * 5)
    assert np.isclose(b, expected, rtol=1e-12)
