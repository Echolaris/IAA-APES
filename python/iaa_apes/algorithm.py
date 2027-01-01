"""IAA-APES、IAA-APES&BIC 与 IAA-APES&RELAX 的公式级实现。

参照 Yardibi, Li, Stoica, Xue, Baggeroer, IEEE TAES 46(1):425-443, 2010，
DOI 10.1109/TAES.2010.5417172。公式约定见 docs/algorithm_notes.md。
"""

import numpy as np
from scipy.optimize import minimize_scalar

from .array import steering_vector


def _das_init(Y, A, a_norms_sq=None):
    """Table II 初始化：hat P_k = |a_k^H y(n)|² / (a_k^H a_k)^2 的平均。"""
    if a_norms_sq is None:
        a_norms_sq = np.sum(np.abs(A) ** 2, axis=0)
    Ay = A.conj().T @ Y  # (K, N)
    return np.mean(np.abs(Ay) ** 2, axis=1) / (a_norms_sq ** 2)


def iaa_apes(Y, grid=None, A=None, max_iter=15, tol=0.0, return_waveforms=False):
    """Table II：IAA-APES 迭代加权最小二乘算法。

    输入 Y : (M, N) 复数据；grid : 角度网格（度）或 A : (M, K) 自定义导向矩阵。
    迭代：R = A P A^H；hat s_k(n) = a_k^H R^{-1} y(n) / (a_k^H R^{-1} a_k)；
          hat P_k = (1/N) sum_n |hat s_k(n)|²。
    原文经验：约 15 次迭代后性能不再显著提升；默认 max_iter=15，tol=0 表示跑满。
    返回 (P_hat, info)；return_waveforms=True 时 info 含 'S_hat' (K, N)。
    """
    if A is None:
        if grid is None:
            raise ValueError("grid 或 A 必须给出其一")
        A = steering_vector(grid, Y.shape[0])
    if A.shape[0] != Y.shape[0]:
        raise ValueError("A 的行数必须与 Y 的阵元数一致")
    M, N = Y.shape
    K = A.shape[1]
    a_norms_sq = np.sum(np.abs(A) ** 2, axis=0)
    P = _das_init(Y, A, a_norms_sq)
    I = np.eye(M)
    S_hat = None
    iters = 0
    for it in range(max_iter):
        R = (A * P[None, :]) @ A.conj().T + 1e-12 * I
        R_inv = np.linalg.inv(R)
        R_inv_A = R_inv @ A
        denom = np.real(np.sum(A.conj() * R_inv_A, axis=0))
        S_hat = (A.conj().T @ (R_inv @ Y)) / denom[:, None]
        P_new = np.mean(np.abs(S_hat) ** 2, axis=1)
        iters = it + 1
        if tol > 0.0 and np.linalg.norm(P_new - P) <= tol * (1.0 + np.linalg.norm(P)):
            P = P_new
            break
        P = P_new
    info = {"iterations": iters, "A": A}
    if return_waveforms:
        info["S_hat"] = S_hat
    return P, info


def _peak_indices(spectrum, grid, num_peaks, min_separation_deg):
    """保留谱峰下标，避免把物理角度当成字典列号。"""
    n = len(spectrum)
    candidates = [
        i for i in range(1, n - 1)
        if spectrum[i] >= spectrum[i - 1] and spectrum[i] > spectrum[i + 1]
    ]
    if not candidates:
        candidates = list(range(n))
    candidates.sort(key=lambda i: -spectrum[i])
    chosen = []
    for i in candidates:
        if all(abs(grid[i] - grid[j]) >= min_separation_deg for j in chosen):
            chosen.append(i)
        if len(chosen) >= num_peaks:
            break
    return chosen


def find_peaks(spectrum, grid, num_peaks=3, min_separation_deg=3.0):
    """返回按幅值降序排列的 (角度, 幅值)。"""
    chosen = _peak_indices(spectrum, grid, num_peaks, min_separation_deg)
    return [(float(grid[i]), float(spectrum[i])) for i in chosen]


def bic_score(Y, A_subset, S_subset, eta):
    """式 (8)：BIC_i(eta) = 2 M N ln( sum_n ||y(n) - sum_{j in I U i} a_j hat s_j(n)||² ) + 3 eta ln(2 M N)。"""
    M, N = Y.shape
    residual = Y - A_subset @ S_subset
    rss = float(np.sum(np.abs(residual) ** 2))
    return 2.0 * M * N * np.log(max(rss, 1e-30)) + 3.0 * eta * np.log(2.0 * M * N)


def iaa_apes_bic(
    Y,
    grid=None,
    A=None,
    max_iter=15,
    candidate_peaks=10,
    min_separation_deg=3.0,
    max_sources=None,
    P_init=None,
    A_init=None,
    S_init=None,
):
    """Table III：IAA-APES&BIC 稀疏化。

    从 IAA-APES 谱的峰集合 P 中逐步挑选使式 (8) BIC 最小的峰，
    直到 BIC 不再下降。返回 (angles, BIC值和, info)。
    可传入 P_init/A_init/S_init 复用已跑过的 IAA-APES 结果。
    """
    if A is None:
        if grid is None:
            raise ValueError("grid 或 A 必须给出其一")
        A = steering_vector(grid, Y.shape[0])
    grid = np.asarray(grid, dtype=float) if grid is not None else np.arange(A.shape[1], dtype=float)
    if P_init is None or S_init is None:
        P_init, info0 = iaa_apes(Y, A=A, max_iter=max_iter, return_waveforms=True)
        S_init = info0["S_hat"]
    P_set = _peak_indices(
        P_init, grid, num_peaks=candidate_peaks, min_separation_deg=min_separation_deg
    )
    if max_sources is not None:
        P_set = P_set[:max_sources]
    if not P_set:
        return [], [], {"P_hat": P_init, "S_hat": S_init, "A": A}
    M, N = Y.shape
    I = []
    bic_old = np.inf
    bic_history = []
    S_selected = np.zeros((0, N), dtype=complex)
    A_selected = np.zeros((M, 0), dtype=complex)
    while P_set:
        best_i, best_bic, best_S = None, np.inf, None
        for idx in P_set:
            a_new = A[:, idx:idx + 1]
            s_new = S_init[idx:idx + 1, :]
            A_try = np.hstack([A_selected, a_new])
            S_try = np.vstack([S_selected, s_new])
            eta = len(I) + 1
            b = bic_score(Y, A_try, S_try, eta)
            if b < best_bic:
                best_bic, best_i, best_S = b, idx, s_new
        if best_bic >= bic_old:
            break
        I.append(best_i)
        P_set.remove(best_i)
        A_selected = np.hstack([A_selected, A[:, best_i:best_i + 1]])
        S_selected = np.vstack([S_selected, best_S])
        bic_old = best_bic
        bic_history.append(best_bic)
    order = sorted(range(len(I)), key=lambda pos: grid[I[pos]])
    I_sorted = [I[pos] for pos in order]
    S_selected_sorted = S_selected[order, :] if len(order) else S_selected
    A_selected_sorted = A_selected[:, order] if len(order) else A_selected
    return (
        [float(grid[i]) for i in I_sorted],
        bic_history,
        {"P_hat": P_init, "S_hat": S_init, "A": A, "indices": I_sorted,
         "S_selected": S_selected_sorted, "A_selected": A_selected_sorted},
    )


def relax_refine(
    Y,
    angles_init,
    S_init=None,
    search_grid=None,
    max_iter=20,
    tol=5e-4,
    spacing=0.5,
):
    """Table IV：IAA-APES&RELAX 循环最小化，用于离网格精修。

    当 search_grid 为 None 时，对每个角度使用连续标量搜索（Nelder-Mead 风格，
    使用 scipy.optimize.minimize_scalar bounded）在 ±2° 内精修；否则在给定
    细网格上做离散最大化。返回 (angles_refined, S_hat, info)。
    """
    M, N = Y.shape
    angles = np.atleast_1d(np.asarray(angles_init, dtype=float)).copy()
    K0 = len(angles)
    if S_init is None:
        A0 = steering_vector(angles, M, spacing=spacing)
        S = np.linalg.lstsq(A0, Y, rcond=None)[0]
    else:
        S = np.asarray(S_init, dtype=complex).copy()
    prev_angles = np.full_like(angles, np.inf)
    iters = 0
    for it in range(max_iter):
        for k in range(K0):
            y_k = Y.copy()
            other = [i for i in range(K0) if i != k]
            if other:
                y_k -= steering_vector(angles[other], M, spacing=spacing) @ S[other, :]
            a0 = steering_vector([angles[k]], M, spacing=spacing)[:, 0]

            def cost(theta):
                a = steering_vector([theta], M, spacing=spacing)[:, 0]
                return -float(np.sum(np.abs(a.conj() @ y_k) ** 2))

            if search_grid is not None:
                # 在 search_grid 中靠近 angles[k] 的点搜索
                lo, hi = angles[k] - 2.0, angles[k] + 2.0
                cand = search_grid[(search_grid >= lo) & (search_grid <= hi)]
                if len(cand) == 0:
                    cand = np.array([angles[k]])
                vals = np.array([-cost(float(t)) for t in cand])
                theta_hat = float(cand[np.argmax(vals)])
            else:
                res = minimize_scalar(cost, bounds=(max(0.0, angles[k] - 2.0),
                                                    min(180.0, angles[k] + 2.0)),
                                      method="bounded", options={"xatol": 1e-6})
                theta_hat = float(res.x)
            angles[k] = theta_hat
            a_hat = steering_vector([theta_hat], M, spacing=spacing)[:, 0]
            S[k, :] = (a_hat.conj() @ y_k) / M
        iters = it + 1
        if np.linalg.norm(angles - prev_angles) < tol:
            break
        prev_angles = angles.copy()
    order = np.argsort(angles)
    return angles[order], S[order], {"iterations": iters}
