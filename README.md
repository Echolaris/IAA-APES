# IAA-APES 稀疏 DOA 复现

计划复现 Yardibi、Li、Stoica、Xue 和 Baggeroer 的论文 *Source Localization and Sensing: A Nonparametric Iterative Adaptive Approach Based on Weighted Least Squares*（IEEE Transactions on Aerospace and Electronic Systems, vol. 46, no. 1, pp. 425–443, 2010，DOI [10.1109/TAES.2010.5417172](https://doi.org/10.1109/TAES.2010.5417172)）。

IAA-APES 是一种非参数、无超参数的加权最小二乘迭代方法，用于阵列信号的 DOA 与波形估计。论文报告它对少快拍（甚至单快拍）、非相关/部分相关/相干源以及任意阵列几何都有效，并给出基于 BIC 的稀疏化扩展和 RELAX 精修。OpenAlex 被引 768（2027-01-01 查询）。

本仓库目前是**立项与资料阶段**，算法代码尚未实现。

## 为什么选它

在 [稀疏 DOA 标杆算法代码缺口扫描](docs/code_gap_survey.md) 中，IAA-APES 是首选目标：

- 作者侧未发现官方代码发布；
- 主流 DOA 库（`doa-tools`、`doatools.py`、`doa_py`）均未实现 IAA；
- 第三方实现明显不完整：`lewsilver/radar_doa` 的 `IAA.m` 是单快拍硬编码 MATLAB 演示脚本（`T=1`、`maxIter=16`、带 `clc/clear/figure`）；`nvhuynh16/Iterative-Adaptive-Approach-for-range-Doppler-imaging` 面向雷达距离-多普勒成像，非 DOA 库式实现。

目标是提供公式对齐、可测试、纯 NumPy/SciPy 的参考实现，与 [L1-SVD 复现](https://github.com/Echolaris/L1_SVD) 在同一组数据和场景下做对照。

## 计划范围

1. 核对原文 IAA-APES 加权最小二乘推导、协方差/干扰建模、迭代更新、收敛判据、BIC 稀疏化与 RELAX 精修；
2. 实现纯 NumPy/SciPy 的 IAA-APES 空间谱、DOA 估计与波形恢复（APES 部分）；
3. 单元测试：与目标函数/加权最小二乘一阶条件、单快拍与多快拍一致性、无噪声退化、BIC 定阶交叉核对；
4. 与 L1-SVD 项目共享实验协议，输出相同场景下的谱、RMSE–SNR 与运行时间 CSV 证据。

实验协议、原文待核清单与二次查新清单见 [`docs/code_gap_survey.md`](docs/code_gap_survey.md) 与 [`docs/paper_checklist.md`](docs/paper_checklist.md)。

## 目录

```text
docs/
  code_gap_survey.md   标杆算法公开代码缺口调研（IAA-APES 的立项依据）
  paper_checklist.md   原文逐项核对清单与实现约定草案
```
