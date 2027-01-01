"""IAA-APES 快速上手：原文 Fig. 3 场景（3 个非相关源、N=3 少快拍）。

运行（仓库根目录）：
    OPENBLAS_NUM_THREADS=1 python python/examples/quickstart.py
"""

import numpy as np

from iaa_apes import find_peaks, generate_data, iaa_apes, iaa_apes_bic, uniform_grid


def main():
    grid = uniform_grid()
    true_angles = [60.0, 82.0, 90.0]
    Y, *_ = generate_data(
        true_angles, [5.0, 10.0, 10.0],
        num_sensors=12, num_snapshots=3, noise_power_db=0.0,
        rng=np.random.default_rng(0),
    )
    P, info = iaa_apes(Y, grid, max_iter=15, return_waveforms=True)
    peaks = [a for a, _ in find_peaks(P, grid, num_peaks=3, min_separation_deg=3.0)]
    bic_angles, _, _ = iaa_apes_bic(Y, grid, P_init=P, S_init=info["S_hat"])

    print("true DOAs (deg):        ", true_angles)
    print("IAA-APES spectrum peaks:", [round(a, 1) for a in sorted(peaks)])
    print("IAA-APES&BIC DOAs:      ", bic_angles)


if __name__ == "__main__":
    main()
