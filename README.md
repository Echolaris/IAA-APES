# IAA-APES 稀疏 DOA 复现

复现 Yardibi、Li、Stoica、Xue 和 Baggeroer 的论文 *Source Localization and Sensing: A Nonparametric Iterative Adaptive Approach Based on Weighted Least Squares*（IEEE Transactions on Aerospace and Electronic Systems, vol. 46, no. 1, pp. 425–443, 2010，DOI [10.1109/TAES.2010.5417172](https://doi.org/10.1109/TAES.2010.5417172)）。IAA-APES 是**非参数、无超参数**的加权最小二乘迭代方法，用少至 1–3 个快拍即可分辨非相关与相干源，并用 BIC 做定阶、RELAX 做离网格精修。实现只依赖 NumPy 和 SciPy。

English version: [README.en.md](README.en.md) | 姊妹复现：[L1-SVD](https://github.com/Echolaris/L1_SVD) | [两方法对比速查](https://github.com/Echolaris/L1_SVD/blob/master/docs/benchmark.md)

## 快速开始

```bash
pip install numpy scipy
pip install -e .
```

```python
import numpy as np
from iaa_apes import generate_data, uniform_grid, iaa_apes, iaa_apes_bic, find_peaks

# 原文 Fig. 3 场景：12 阵元、3 快拍、3 个非相关源
Y, *_ = generate_data([60.0, 82.0, 90.0], [5.0, 10.0, 10.0],
                      num_sensors=12, num_snapshots=3, noise_power_db=0.0,
                      rng=np.random.default_rng(0))
grid = uniform_grid()
P, info = iaa_apes(Y, grid, max_iter=15, return_waveforms=True)
peaks = [a for a, _ in find_peaks(P, grid, num_peaks=3, min_separation_deg=3.0)]
angles, _, _ = iaa_apes_bic(Y, grid, P_init=P, S_init=info["S_hat"])
print([round(a, 1) for a in sorted(peaks)])   # [60.0, 82.0, 90.0]
print(angles)                                  # BIC 定阶与角度
```

完整示例见 [`python/examples/quickstart.py`](python/examples/quickstart.py)。离网格精修用 `relax_refine(Y, angles, S_init=...)`。

## 公式与代码对应

| 论文内容 | 函数 / 模块 |
|---|---|
| 数据模型与导向矢量（式 1–2） | `iaa_apes.array.generate_data`、`steering_vector` |
| 功率与干扰协方差（式 3–4） | `iaa_apes.algorithm.iaa_apes` |
| WLS 波形估计（式 5–7）与 Table II 迭代 | `iaa_apes.algorithm.iaa_apes` |
| BIC 定阶（式 8、Table III） | `iaa_apes.algorithm.iaa_apes_bic`、`bic_score` |
| RELAX 离网格精修（Table IV） | `iaa_apes.algorithm.relax_refine` |

## 使用注意

- 角度相对阵列轴，导向矢量为 $a_m(\theta)=e^{-j\pi m\cos\theta}$（原文式 2，半波长间距），与 `Echolaris/L1_SVD` 一致。若数据用相对法线的 $\sin\theta$，可传 `phase_law="sin"`。
- `iaa_apes` 默认 `max_iter=15`（原文经验值），`tol=0` 表示跑满；加 $10^{-12}\mathbf I$ 对角加载防止 $\mathbf R$ 奇异。
- `iaa_apes_bic` 的候选峰集与最小间隔是本项目实现选择；BIC 第一项决定选哪个峰，第二项 $3\eta\ln(2MN)$ 决定保留几个峰（原文式 8）。
- `relax_refine` 默认在峰附近 ±2° 内做连续标量搜索；也可传 `search_grid` 在细网格上搜索。RELAX 依赖 BIC 给出的源数。
- `generate_data` 的功率、噪声与 SNR 定义按原文第 IV-A 节：$P_k=10^{p_k/10}$、$\sigma^2=10^{\sigma^2_{\mathrm{dB}}/10}$、$\mathrm{SNR}_k=p_k-\sigma^2_{\mathrm{dB}}$。

## 测试与实验

```bash
OPENBLAS_NUM_THREADS=1 python -m pytest          # 15 项单元测试
bash reproduce.sh                                # 测试 + 实验 + 绘图
OPENBLAS_NUM_THREADS=1 python python/examples/quickstart.py
```

`results/` 下是 CSV 证据：原文 Fig. 3/4 少快拍谱与 BIC 定阶、Fig. 5 单快拍离网格 MSE 与 CRB，以及与 `Echolaris/L1_SVD` 的严格同数据对照（`python/experiments/compare_with_l1svd.py`，在同一个 Y 上运行两套实现）。同数据对照的结论值得一看：5° 近间距下两者在 200 快拍时都未精确分开；10° 相干源（ρ=0.99）下 IAA-APES+RELAX 精修误差 0.034°，优于 L1-SVD 网格细化的 0.44°。公式核对（式号、仿真参数、负结果）见 [`docs/algorithm_notes.md`](docs/algorithm_notes.md)，立项依据与公开代码缺口调研见 [`docs/code_gap_survey.md`](docs/code_gap_survey.md)，环境与命令见 [`REPRODUCE.md`](REPRODUCE.md)。

## 目录

```text
python/
  iaa_apes/       算法库（array.py、algorithm.py）
  examples/       quickstart.py
  tests/          单元测试
  experiments/    复现实验、绘图与 compare_with_l1svd.py 同数据对照
docs/
  algorithm_notes.md   原文公式核对、仿真参数与结果
  code_gap_survey.md   标杆算法公开代码缺口调研
  sparse_imaging_methods.md  稀疏 DOA / 稀疏成像求解方法调研
  paper_checklist.md   原文待核清单（已核对）
results/          实验 CSV
REPRODUCE.md      环境与复现命令
reproduce.sh      一键复现
pyproject.toml    包配置
```

## 引用

T. Yardibi, J. Li, P. Stoica, M. Xue, and A. B. Baggeroer, "Source localization and sensing: A nonparametric iterative adaptive approach based on weighted least squares," *IEEE Transactions on Aerospace and Electronic Systems*, vol. 46, no. 1, pp. 425–443, 2010. DOI: 10.1109/TAES.2010.5417172
