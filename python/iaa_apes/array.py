"""阵列几何与 IAA-APES 仿真数据生成。

与 L1-SVD 复现项目保持一致的相位约定：角度相对阵列轴，
a_m(theta) = exp(-j 2 pi (d/lambda) m cos(theta))，即原文式 (2)。
"""

import numpy as np


def steering_vector(angles_deg, num_sensors, spacing=0.5, phase_law="cos"):
    """均匀线阵导向矢量，形状 (num_sensors, len(angles_deg))。

    原文式 (2) 为 exp(-j 2 pi (d/lambda) x_m cos(theta))；取 x_m = m*lambda/2
    得 exp(-j pi m cos(theta))，对应 phase_law='cos'。
    """
    theta = np.deg2rad(np.atleast_1d(np.asarray(angles_deg, dtype=float)))
    coord = np.cos(theta) if phase_law == "cos" else np.sin(theta)
    m = np.arange(num_sensors, dtype=float)[:, None]
    return np.exp(-1j * 2.0 * np.pi * spacing * coord[None, :] * m)


def uniform_grid(start_deg=1.0, stop_deg=180.0, step_deg=1.0):
    """原文第 IV-A 节默认扫描网格：1°–180°，步长 1°。"""
    return np.arange(start_deg, stop_deg + step_deg / 2.0, step_deg)


def generate_data(
    angles_deg,
    powers_db,
    num_sensors=12,
    num_snapshots=3,
    noise_power_db=0.0,
    coherent=False,
    rng=None,
    spacing=0.5,
):
    """生成原文第 IV-A 节的窄带远场仿真数据 y(n) = A s(n) + e(n)。

    每个源波形归一化为 (1/N) sum_n |s_k(n)|^2 = P_k = 10^(powers_db[k]/10)，
    噪声 e(n) ~ CN(0, sigma^2)，sigma^2 = 10^(noise_power_db/10)。
    SNR_k = 10 log10(P_k / sigma^2) = powers_db[k] - noise_power_db。
    相干源（coherent=True）的所有波形相同（按各自幅度缩放）。
    """
    if rng is None:
        rng = np.random.default_rng(0)
    angles_deg = np.atleast_1d(np.asarray(angles_deg, dtype=float))
    powers_db = np.atleast_1d(np.asarray(powers_db, dtype=float))
    if len(angles_deg) != len(powers_db):
        raise ValueError("angles_deg 与 powers_db 长度必须一致")
    K0, N = len(angles_deg), num_snapshots
    A_true = steering_vector(angles_deg, num_sensors, spacing=spacing)
    P = 10.0 ** (powers_db / 10.0)
    sigma2 = 10.0 ** (noise_power_db / 10.0)

    W = (
        rng.standard_normal((K0, N)) + 1j * rng.standard_normal((K0, N))
    ) / np.sqrt(2.0)
    W /= np.sqrt(np.mean(np.abs(W) ** 2, axis=1, keepdims=True))
    if coherent:
        W = np.tile(W[0:1, :], (K0, 1))
    S = np.sqrt(P[:, None]) * W
    E = (
        rng.standard_normal((num_sensors, N)) + 1j * rng.standard_normal((num_sensors, N))
    ) / np.sqrt(2.0) * np.sqrt(sigma2)
    Y = A_true @ S + E
    return Y, A_true, S, E, sigma2
