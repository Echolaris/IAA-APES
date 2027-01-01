"""与 L1-SVD 项目的严格同数据对照。

直接在同一个 Y 上运行 IAA-APES（及 BIC/RELAX）与 L1-SVD（ADMM 与内点参考），
消除数据生成口径差异。需在本机存在 L1_SVD 仓库（默认 ../L1_SVD/python，
可用环境变量 L1SVD_PYTHON 指定）。

运行：
    PYTHONPATH=python python python/experiments/compare_with_l1svd.py
"""

import csv
import json
import os
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parents[1]
ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(HERE))

l1svd_python = os.environ.get("L1SVD_PYTHON", str(ROOT.parent / "L1_SVD" / "python"))
if l1svd_python not in sys.path:
    sys.path.insert(0, l1svd_python)

from iaa_apes.algorithm import find_peaks, iaa_apes, iaa_apes_bic, relax_refine  # noqa: E402
from iaa_apes.array import uniform_grid as iaa_grid  # noqa: E402

from l1svd.algorithm import estimate_doa, l1_svd  # noqa: E402
from l1svd.array import generate_data as l1_generate_data  # noqa: E402

SCENARIOS = [
    ("L1SVD_Fig4_SNR10", [62.0, 67.0], 10.0, 0.0),
    ("L1SVD_Fig4_SNR0", [62.0, 67.0], 0.0, 0.0),
    ("L1SVD_Fig5_corr099", [63.0, 73.0], 20.0, 0.99),
    ("Far_sep_30deg_SNR10", [45.0, 75.0], 10.0, 0.0),
]


def match_errors(est, truth):
    est = sorted(est)
    if len(est) == 0:
        return [20.0, 20.0]
    cost = np.abs(np.asarray(est)[:, None] - np.asarray(truth)[None, :])
    from scipy.optimize import linear_sum_assignment
    r, c = linear_sum_assignment(cost)
    errs = [cost[i, j] for i, j in zip(r, c)]
    for _ in range(len(truth) - len(r)):
        errs.append(20.0)
    return errs[:2]


def main():
    M, T = 8, 200
    grid = np.arange(1.0, 181.0, 1.0)
    rows = []
    for name, angles, snr_db, corr in SCENARIOS:
        Y, A_true, S, N_noise, sigma2 = l1_generate_data(
            angles, M, T, snr_db=snr_db, correlation=corr,
            rng=np.random.default_rng(2026),
        )
        # 1) IAA-APES 谱与 BIC/RELAX（IAA 用相对阵列轴 cos 约定，与 L1_SVD 相同）
        P, info = iaa_apes(Y, grid, max_iter=15, return_waveforms=True)
        pk = [a for a, _ in find_peaks(P, grid, 2, min_separation_deg=3.0)]
        e_iaa = match_errors(pk, angles)
        # BIC 在 N=200 下不封顶会多选虚假峰；此处按已知 2 源上限比较定阶质量
        est_bic, _, ib = iaa_apes_bic(Y, grid, P_init=P, S_init=info["S_hat"], max_sources=2)
        e_bic = match_errors(est_bic, angles)
        e_relax = None
        if len(pk) == 2:
            # 对 IAA-APES 谱的前两大峰直接做 RELAX 精修（不受 BIC 选峰影响）
            r_ang, _, _ = relax_refine(Y, sorted(pk))
            e_relax = max(match_errors(r_ang, angles))
        # 2) L1-SVD（ADMM 粗网格与细化）
        l_ang, _ = estimate_doa(Y, num_components=2, refine=False, grid=grid)
        e_l1_coarse = match_errors(l_ang, angles)
        l_ref, _ = estimate_doa(Y, num_components=2, refine=True, grid=grid)
        e_l1_ref = match_errors(l_ref, angles)
        rows.append({
            "scenario": name, "true_angles": f"{angles[0]};{angles[1]}",
            "snr_db": snr_db, "correlation": corr, "M": M, "T": T,
            "sigma2": round(float(sigma2), 5),
            "iaa_peaks_deg": ";".join(f"{a:.1f}" for a in sorted(pk)),
            "iaa_max_err_deg": round(max(e_iaa), 3),
            "iaa_bic_angles": ";".join(f"{a:.1f}" for a in sorted(est_bic)),
            "iaa_bic_max_err_deg": round(max(e_bic), 3),
            "iaa_spectrum_relax_max_err_deg": round(e_relax, 3) if e_relax is not None else "",
            "l1svd_coarse_angles": ";".join(f"{a:.2f}" for a in l_ang),
            "l1svd_coarse_max_err_deg": round(max(e_l1_coarse), 3),
            "l1svd_refined_angles": ";".join(f"{a:.2f}" for a in l_ref),
            "l1svd_refined_max_err_deg": round(max(e_l1_ref), 3),
        })
        print(name, rows[-1])
    out = ROOT / "results" / "l1svd_same_data.csv"
    out.parent.mkdir(parents=True, exist_ok=True)
    with out.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    print("[saved]", out)


if __name__ == "__main__":
    main()
