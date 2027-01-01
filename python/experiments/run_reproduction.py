"""复现 Yardibi 等 (2010) 第 IV-A 节数值算例，输出 CSV 证据到 results/。

运行（仓库根目录）：
    OPENBLAS_NUM_THREADS=1 python python/experiments/run_reproduction.py

场景：
  Fig3: 3 个非相关源 60°(5dB), 82°(10dB), 90°(10dB), M=12, N=3, 噪声 0dB, 10 次 Monte Carlo
  Fig4: 3 个相干源 60°, 80°, 90°, 各 10dB, M=12, N=3, 噪声 0dB, 10 次 Monte Carlo
  Fig5: 2 个非相关离网格源 77.51°, 90.51°, M=12, N=1, 100 次 Monte Carlo, RELAX 精修, 与 CRB 对照
  L1SVD_compare: 与 Echolaris/L1_SVD 共用协议（M=8, T=200, 62/67, 63/73 rho=0.99）的 IAA-APES 谱
"""

import csv
import json
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from iaa_apes.algorithm import find_peaks, iaa_apes, iaa_apes_bic, relax_refine  # noqa: E402
from iaa_apes.array import generate_data, steering_vector, uniform_grid  # noqa: E402

RESULTS = Path(__file__).resolve().parents[2] / "results"


def write_csv(name, fieldnames, rows):
    path = RESULTS / name
    with path.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fieldnames)
        w.writeheader()
        for r in rows:
            w.writerow(r)
    print(f"[saved] {path} ({len(rows)} rows)")


def match_estimates(est, truth):
    est = np.asarray(est, dtype=float)
    truth = np.asarray(truth, dtype=float)
    if len(est) == 0:
        return list(np.full(len(truth), 20.0))
    cost = np.abs(est[:, None] - truth[None, :])
    from scipy.optimize import linear_sum_assignment
    r, c = linear_sum_assignment(cost)
    errs = list(cost[r, c])
    for _ in range(len(truth) - len(r)):
        errs.append(20.0)
    return errs


def crb_ula(angles_deg, powers_db, sigma2, num_sensors=12, spacing=0.5):
    """窄带 ULA 确定性 CRB（弧度转度²），按原文式 (2) 的 cos(theta) 导向矢量。"""
    theta = np.atleast_1d(np.asarray(angles_deg, dtype=float))
    P = np.diag(10.0 ** (np.asarray(powers_db, dtype=float) / 10.0))
    A = steering_vector(theta, num_sensors, spacing=spacing)
    m = np.arange(num_sensors, dtype=float)[:, None]
    D = A * (1j * 2.0 * np.pi * spacing * m * np.sin(np.deg2rad(theta))[None, :])
    AhA_inv = np.linalg.pinv(A.conj().T @ A)
    Pi = np.eye(num_sensors) - A @ AhA_inv @ A.conj().T
    # 单快拍 (N=1) 信号协方差即 P
    F = np.real((D.conj().T @ Pi @ D) * P.T)
    return sigma2 * np.linalg.inv(F) * (180.0 / np.pi) ** 2


def exp_fig3_fig4(args):
    """原文 Fig. 3 / Fig. 4：少快拍空间谱与 BIC 定阶，固定种子作可复现示例。"""
    grid = uniform_grid()
    rows = []
    curve_rows = []
    scenarios = [
        ("Fig3_uncorr_N3", [60.0, 82.0, 90.0], [5.0, 10.0, 10.0], False),
        ("Fig4_coherent_N3", [60.0, 80.0, 90.0], [10.0, 10.0, 10.0], True),
    ]
    for name, angles, powers, coherent in scenarios:
        for trial in range(args.trials):
            Y, *_ = generate_data(
                angles, powers, num_sensors=12, num_snapshots=3, noise_power_db=0.0,
                coherent=coherent, rng=np.random.default_rng(args.seed + trial),
            )
            P, info = iaa_apes(Y, grid, max_iter=15, return_waveforms=True)
            pk = sorted(a for a, _ in find_peaks(P, grid, 3, min_separation_deg=3.0))
            errs = match_estimates(pk, angles)
            est_bic, bic_vals, ib = iaa_apes_bic(Y, grid, P_init=P, S_init=info["S_hat"])
            errs_bic = match_estimates(est_bic, angles)
            rows.append({
                "scenario": name, "trial": trial,
                "true_angles": ";".join(f"{a:.2f}" for a in angles),
                "peaks_deg": ";".join(f"{a:.1f}" for a in pk),
                "bic_angles": ";".join(f"{a:.1f}" for a in sorted(est_bic)),
                "max_abs_err_deg": round(float(max(errs)), 3),
                "bic_max_abs_err_deg": round(float(max(errs_bic)), 3),
                "bic_selected_n": len(est_bic),
                "final_bic": round(float(bic_vals[-1]), 3) if bic_vals else np.nan,
            })
            if trial == 0:
                P_db = 10.0 * np.log10(np.maximum(P / P.max(), 1e-12))
                for th, val in zip(grid, P_db):
                    curve_rows.append({"scenario": name, "angle_deg": th,
                                       "power_db": round(float(val), 4)})
        print(f"  {name}: peak max err={np.mean([r['max_abs_err_deg'] for r in rows if r['scenario']==name]):.3f}°, "
              f"BIC max err={np.mean([r['bic_max_abs_err_deg'] for r in rows if r['scenario']==name]):.3f}°")
    write_csv("fig3_fig4_peaks.csv", list(rows[0].keys()), rows)
    write_csv("fig3_fig4_curves.csv", list(curve_rows[0].keys()), curve_rows)


def exp_fig5(args):
    """原文 Fig. 5：单快拍离网格源的 MSE / bias vs SNR（100 次 Monte Carlo）。"""
    grid = uniform_grid()
    true = [77.51, 90.51]
    snr_list = [-5, 0, 5, 10, 15, 20]
    M, N = 12, 1
    noise_db = 0.0
    rows = []
    for target_snr in snr_list:
        # 两源同功率：SNR = P_dB - noise_db
        powers = [target_snr + noise_db] * 2
        sigma2 = 10.0 ** (noise_db / 10.0)
        sq_err, bias = [], []
        for trial in range(args.trials):
            Y, *_ = generate_data(
                true, powers, num_sensors=M, num_snapshots=N,
                noise_power_db=noise_db, rng=np.random.default_rng(args.seed + 500 * (target_snr + 10) + trial),
            )
            P, info = iaa_apes(Y, grid, max_iter=15, return_waveforms=True)
            est, _, ib = iaa_apes_bic(Y, grid, P_init=P, S_init=info["S_hat"])
            if len(est) < 2:
                # 用 IAA-APES 谱峰补足
                extra = [a for a, _ in find_peaks(P, grid, 2, min_separation_deg=3.0)]
                est = sorted(set(list(est) + extra[:2]))[:2]
            refined, _, _ = relax_refine(Y, est[:2], S_init=ib["S_selected"] if len(ib.get("S_selected", [])) == len(est) else None)
            errs = np.array(match_estimates(refined, true)[:2])
            sq_err.append(np.sum(errs ** 2))
            bias.append(np.sum(errs))
        C = crb_ula(true, powers, sigma2, num_sensors=M)
        crb_mse = float(np.trace(C))  # sum of individual MSE lower bound
        rows.append({
            "snr_db": target_snr, "n_trials": args.trials, "num_snapshots": N,
            "total_mse_deg2": round(float(np.mean(sq_err)), 5),
            "total_mse_db": round(10.0 * np.log10(max(float(np.mean(sq_err)), 1e-12)), 3),
            "total_bias_deg": round(float(np.mean(bias)), 4),
            "crb_total_mse_db": round(10.0 * np.log10(max(crb_mse, 1e-12)), 3),
        })
        print(f"  snr={target_snr}: IAA&BIC&RELAX MSE={rows[-1]['total_mse_db']}dB, CRB={rows[-1]['crb_total_mse_db']}dB")
    write_csv("fig5_mse_vs_snr.csv", list(rows[0].keys()), rows)


def exp_l1svd_compare(args):
    """与 L1-SVD 项目共用协议下的 IAA-APES 谱与峰位。"""
    grid = uniform_grid()
    rows, curves = [], []
    scenarios = [
        ("L1SVD_Fig4_uncorr_10dB", [62.0, 67.0], [10.0, 10.0], 10.0, False),
        ("L1SVD_Fig4_uncorr_0dB", [62.0, 67.0], [0.0, 0.0], 0.0, False),
        ("L1SVD_Fig5_corr099_20dB", [63.0, 73.0], [20.0, 20.0], 20.0, True),
    ]
    for name, angles, powers, snr_db, coherent in scenarios:
        # 等效：源功率取 snr_db（绝对 dB），噪声功率 0 dB；相干源两源波形相同
        Y, *_ = generate_data(
            angles, powers, num_sensors=8, num_snapshots=200, noise_power_db=0.0,
            coherent=coherent, rng=np.random.default_rng(args.seed),
        )
        P, info = iaa_apes(Y, grid, max_iter=15, return_waveforms=True)
        pk = sorted(a for a, _ in find_peaks(P, grid, 2, min_separation_deg=3.0))
        err = max(match_estimates(pk, angles))
        est_bic, bic_vals, _ = iaa_apes_bic(Y, grid, P_init=P, S_init=info["S_hat"])
        rows.append({
            "scenario": name, "true_angles": f"{angles[0]};{angles[1]}",
            "snr_db": snr_db, "coherent": coherent,
            "peaks_deg": ";".join(f"{a:.1f}" for a in pk),
            "bic_angles": ";".join(f"{a:.1f}" for a in sorted(est_bic)),
            "max_abs_err_deg": round(float(err), 3),
        })
        P_db = 10.0 * np.log10(np.maximum(P / P.max(), 1e-12))
        for th, val in zip(grid, P_db):
            curves.append({"scenario": name, "angle_deg": th, "power_db": round(float(val), 4)})
        print(f"  {name}: peaks={pk}, max err={err:.1f}°")
    write_csv("l1svd_compare_peaks.csv", list(rows[0].keys()), rows)
    write_csv("l1svd_compare_curves.csv", list(curves[0].keys()), curves)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--seed", type=int, default=2026)
    parser.add_argument("--trials", type=int, default=20, help="Fig.3/4 与 Fig.5 Monte Carlo 次数（原文 Fig.5 为 100）")
    parser.add_argument("--only", type=str, default="all", help="逗号分隔：fig3_fig4,fig5,l1svd_compare")
    args = parser.parse_args()
    RESULTS.mkdir(parents=True, exist_ok=True)
    which = args.only.split(",") if args.only != "all" else ["fig3_fig4", "fig5", "l1svd_compare"]
    t0 = time.time()
    if "fig3_fig4" in which:
        exp_fig3_fig4(args)
    if "fig5" in which:
        exp_fig5(args)
    if "l1svd_compare" in which:
        exp_l1svd_compare(args)
    meta = {
        "python": sys.version.split()[0], "numpy": np.__version__,
        "seed": args.seed, "trials": args.trials, "elapsed_s": round(time.time() - t0, 2),
        "subsets": which,
    }
    (RESULTS / "run_metadata.json").write_text(json.dumps(meta, indent=2))
    print(f"全部完成，耗时 {meta['elapsed_s']} s")


if __name__ == "__main__":
    import argparse
    main()
