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

共 16 项（`python/tests/test_iaa_apes.py`）：导向矢量（原文式 2）、DAS 初始化（Table II）、WLS 一阶条件与矩阵求逆引理等价性（式 5–7）、原文 Fig. 3 非相关源 / Fig. 4 相干源的谱与 BIC 定阶、式 (8) BIC 公式核对、Fig. 5 离网格 RELAX 精修。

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

`reproduce.sh` 按原文次数运行（Fig. 3/4 为 10 次、Fig. 5 为 100 次）；`--trials` 指定 `run_reproduction.py` 的单次试验次数；`--fig5-trials` 单独指定 Fig. 5 的次数，`--only fig5` 只跑该图；与 L1-SVD 同数据对照另运行 `python/experiments/compare_with_l1svd.py`（需本机存在 `../L1_SVD/python`，或用 `L1SVD_PYTHON` 指定路径）。实验结果耗时约 0.3 秒（10 次试验）。

输出 `results/`（CSV 与 `run_metadata.json` 保留，图忽略）：

| 文件 | 内容 | 对应论文 |
|---|---|---|
| `fig3_fig4_peaks.csv` | 3 个非相关源（60/82/90°，N=3）、3 个相干源（60/80/90°，N=3）的谱峰、BIC 定阶与角度误差 | Fig. 3、Fig. 4 |
| `fig3_fig4_curves.csv` | 上述两场景的归一化空间谱（单次实现） | Fig. 3、Fig. 4 |
| `fig5_mse_vs_snr.csv` | 单快拍双源 RELAX 总 MSE、总偏差、回退次数与参考 CRB | Fig. 5 |
| `l1svd_same_data.csv` | 由 `python/experiments/compare_with_l1svd.py` 生成：在同一个 Y 上运行 IAA-APES/BIC/RELAX 与 L1-SVD 的对照 | 跨项目同数据对照 |
| `run_metadata.json` | 随机种子、numpy 版本、参数与耗时 | 可复现性 |

## 3. 结果摘要与边界

- Fig. 3/4 每组 10 次，BIC 各有 4 次选对三个源，其余试验多选。
- Fig. 5 每档 100 次。BIC 未选出两个源时改用谱前两峰。0 dB 回退 49 次，20 dB 回退 3 次。
- **L1-SVD 严格同数据对照**（`compare_with_l1svd.py`，在同一个 Y 上运行两套实现）：
  - 5° 近间距 62°/67°（$N=200$）：两者都未能精确分开两源——IAA-APES 合并成 64° 单峰，L1-SVD（ADMM 细化）为 50°/68°（10 dB）或 62.8°/71.9°（0 dB）。
  - 63°/73° 强相关源的单次最大误差分别为 0.034°（IAA 谱峰 + RELAX）和 0.444°（L1-SVD 细化）。
  - 30° 远间距 45°/75°：两者精度相当（约 0.04°）。
- 缺少 L1_SVD 时仅使用已有对照 CSV 绘图。
