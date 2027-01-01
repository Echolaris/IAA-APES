# 复现命令与环境

状态：原文公式已核对，算法、单元测试与数值实验脚本已就绪，可完整运行。

## 环境

Python 3.10+，必需依赖 `numpy`、`scipy`；绘图需 `matplotlib`，测试需 `pytest`。本项目不依赖 CVXPY。

```bash
uv venv --python 3.10
uv pip install numpy scipy matplotlib pytest
uv pip install -e .
```

本机多进程同时跑实验时建议 `OPENBLAS_NUM_THREADS=1`，避免 OpenBLAS 自旋争抢。

## 1. 单元测试

```bash
OPENBLAS_NUM_THREADS=1 python -m pytest
```

共 15 项（`python/tests/test_iaa_apes.py`）：导向矢量（原文式 2）、DAS 初始化（Table II）、WLS 一阶条件与矩阵求逆引理等价性（式 5–7）、原文 Fig. 3 非相关源 / Fig. 4 相干源的谱与 BIC 定阶、式 (8) BIC 公式核对、Fig. 5 离网格 RELAX 精修。

## 2. 数值实验

```bash
bash reproduce.sh
```

或分步：

```bash
OPENBLAS_NUM_THREADS=1 python python/examples/quickstart.py
OPENBLAS_NUM_THREADS=1 python -u python/experiments/run_reproduction.py --trials 10
OPENBLAS_NUM_THREADS=1 python python/experiments/plot_results.py
```

`reproduce.sh` 按原文次数运行（Fig. 3/4 为 10 次、Fig. 5 为 100 次）；`--trials` 指定 `run_reproduction.py` 的单次试验次数；`--only fig3_fig4,fig5` 可只跑子集；与 L1-SVD 同数据对照另运行 `python/experiments/compare_with_l1svd.py`（需本机存在 `../L1_SVD/python`，或用 `L1SVD_PYTHON` 指定路径）。实验结果耗时约 0.3 秒（10 次试验）。

输出 `results/`（CSV 与 `run_metadata.json` 保留，图忽略）：

| 文件 | 内容 | 对应论文 |
|---|---|---|
| `fig3_fig4_peaks.csv` | 3 个非相关源（60/82/90°，N=3）、3 个相干源（60/80/90°，N=3）的谱峰、BIC 定阶与角度误差 | Fig. 3、Fig. 4 |
| `fig3_fig4_curves.csv` | 上述两场景的归一化空间谱（单次实现） | Fig. 3、Fig. 4 |
| `fig5_mse_vs_snr.csv` | 单快拍离网格源（77.51°/90.51°）IAA-APES&BIC&RELAX 的总 MSE 与 CRB | Fig. 5 |
| `l1svd_same_data.csv` | 由 `python/experiments/compare_with_l1svd.py` 生成：在同一个 Y 上运行 IAA-APES/BIC/RELAX 与 L1-SVD 的对照 | 跨项目同数据对照 |
| `run_metadata.json` | 随机种子、numpy 版本、参数与耗时 | 可复现性 |

## 3. 结果摘要与边界

- **Fig. 3/4（原文复现）**：10 次试验下谱峰最大误差约 0.6–0.7°，BIC 定阶为 3 个源、误差约 1.5–1.6°；相干源场景与原文结论一致，IAA-APES 能分辨 60°/80°/90° 三个相干源。
- **Fig. 5（离网格，100 次 Monte Carlo）**：N=1 时 SNR ≥10 dB 总 MSE 紧跟 CRB 斜率（10 dB：−3.75 dB 对比 CRB −6.18 dB；20 dB：−14.51 dB 对比 −16.18 dB）；SNR ≤0 dB 出现阈值失效（0 dB：20.25 dB 对比 CRB 3.82 dB），与原文低 SNR 失效趋势一致。
- **L1-SVD 严格同数据对照**（`compare_with_l1svd.py`，在同一个 Y 上运行两套实现）：
  - 5° 近间距 62°/67°（$N=200$）：两者都未能精确分开两源——IAA-APES 合并成 64° 单峰，L1-SVD（ADMM 细化）为 50°/68°（10 dB）或 62.8°/71.9°（0 dB）。
  - 10° 相干源 63°/73°（ρ=0.99）：两者粗网格谱都精确给 63°/73°；**IAA-APES+RELAX 精修误差 0.033°，优于 L1-SVD 网格细化的 0.44°**。
  - 30° 远间距 45°/75°：两者精度相当（约 0.04°）。
- **额外观察**：BIC 在 $N=200$ 时不加源数上限会多选虚假峰（选出 4–5 个），因为式 (8) 的惩罚项相对残差下降偏小；在 $N=1/3$ 少快拍（原文场景）则正常工作。
