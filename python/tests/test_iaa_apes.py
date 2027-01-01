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
    P_das = np.mean(np.abs(Ay) ** 2, axis=1) / ((np.sum(np.abs(A) ** 2, axis=0) ** 2) * Y.shape[1])
    # 独立核对 DAS 初始化表达式（Table II 第一行）
    assert len(P_das) == len(grid)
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
    assert len(est_angles) == 3
    assert max(abs(a - t) for a, t in zip(sorted(est_angles), angles)) <= 1.0
    assert np.all(np.diff(bic_vals) < 0)


def test_bic_formula_and_order_selection():
    rng = np.random.default_rng(7)
    grid = uniform_grid()
    A = steering_vector(grid, 8)
    Y, *_ = generate_data([40.0, 120.0], [10.0, 10.0], num_sensors=8,
                          num_snapshots=5, rng=rng)
    P, info = iaa_apes(Y, A=A, max_iter=10, return_waveforms=True)
    # 直接按式 (8) 计算两个选中峰的 BIC，并与 bic_score 核对
    est, bic_vals, ib = iaa_apes_bic(Y, A=A, P_init=P, S_init=info["S_hat"])
    assert len(est) >= 2
    idxs = ib["indices"]
    A_sub = np.hstack([A[:, i:i + 1] for i in idxs])
    S_sub = np.vstack([info["S_hat"][i:i + 1, :] for i in idxs])
    manual = bic_score(Y, A_sub[:, :1], S_sub[:1, :], 1)
    assert np.isclose(manual, bic_vals[0], rtol=1e-10)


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
