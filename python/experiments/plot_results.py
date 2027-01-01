"""从 results/*.csv 重绘 IAA-APES 论文风格图（无头 Agg 后端）。

运行：python python/experiments/plot_results.py
"""

import csv
from collections import defaultdict
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

RESULTS = Path(__file__).resolve().parents[2] / "results"
FIGDIR = RESULTS / "figures"


def read_csv(name):
    with (RESULTS / name).open() as f:
        return list(csv.DictReader(f))


def main():
    FIGDIR.mkdir(parents=True, exist_ok=True)
    # Fig. 3 / Fig. 4 空间谱
    rows = read_csv("fig3_fig4_curves.csv")
    fig, axes = plt.subplots(1, 2, figsize=(11, 4))
    for ax, scen in zip(axes, ["Fig3_uncorr_N3", "Fig4_coherent_N3"]):
        pts = sorted((float(r["angle_deg"]), float(r["power_db"]))
                     for r in rows if r["scenario"] == scen)
        ax.plot([p[0] for p in pts], [p[1] for p in pts], color="black", linewidth=1.3)
        true = [60, 82, 90] if "Fig3" in scen else [60, 80, 90]
        for a in true:
            ax.axvline(a, color="tab:red", linestyle="--", alpha=0.7)
        ax.set_title(scen, fontsize=9)
        ax.set_xlim(0, 180)
        ax.set_ylim(-40, 2)
        ax.set_xlabel("DOA (degrees)")
        ax.grid(alpha=0.25)
    axes[0].set_ylabel("Normalized power (dB)")
    fig.suptitle("IAA-APES spatial spectrum (M=12, N=3, noise 0 dB)", fontsize=11)
    fig.tight_layout()
    fig.savefig(FIGDIR / "fig3_fig4_spectra.png", dpi=150)
    plt.close(fig)

    # Fig. 5 MSE vs SNR
    rows = read_csv("fig5_mse_vs_snr.csv")
    rows.sort(key=lambda r: float(r["snr_db"]))
    fig, ax = plt.subplots(figsize=(6.5, 4.2))
    x = [float(r["snr_db"]) for r in rows]
    ax.plot(x, [float(r["total_mse_db"]) for r in rows], "s-", color="black", label="IAA + RELAX (two-peak fallback)")
    ax.plot(x, [float(r["crb_total_mse_db"]) for r in rows], "--", color="tab:green", label="CRB")
    ax.set_xlabel("SNR (dB)")
    ax.set_ylabel("Total angle MSE (dB, re 1 deg²)")
    ax.set_title("IAA-APES&RELAX off-grid MSE vs SNR (M=12, N=1, 77.51°/90.51°)")
    ax.legend(fontsize=8)
    ax.grid(alpha=0.3)
    fig.tight_layout()
    fig.savefig(FIGDIR / "fig5_mse_vs_snr.png", dpi=150)
    plt.close(fig)

    # L1-SVD 严格同数据对照（最大误差条形图）
    if not (RESULTS / "l1svd_same_data.csv").exists():
        return
    rows = read_csv("l1svd_same_data.csv")
    labels = [r["scenario"] for r in rows]
    x = np.arange(len(labels))
    fig, ax = plt.subplots(figsize=(8, 4))
    w = 0.25
    ax.bar(x - w, [float(r["iaa_max_err_deg"]) for r in rows], w, label="IAA-APES spectrum", color="black")
    ax.bar(x, [float(r["iaa_spectrum_relax_max_err_deg"] or np.nan) for r in rows], w, label="IAA-APES&RELAX", color="tab:blue")
    ax.bar(x + w, [float(r["l1svd_refined_max_err_deg"]) for r in rows], w, label="L1-SVD (refined)", color="tab:red")
    ax.set_xticks(x)
    ax.set_xticklabels(labels, fontsize=7, rotation=15)
    ax.set_ylabel("Max DOA error (deg)")
    ax.set_title("Same-data comparison: IAA-APES vs L1-SVD (M=8, T=200)")
    ax.legend(fontsize=7)
    ax.grid(alpha=0.25, axis="y")
    fig.tight_layout()
    fig.savefig(FIGDIR / "l1svd_compare.png", dpi=150)
    plt.close(fig)
    print("[saved] figures in", FIGDIR)


if __name__ == "__main__":
    main()
