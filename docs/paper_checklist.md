# IAA-APES 原文核对清单与实现约定草案

日期：2027-01-01。状态：**原文已获取并核对（`papers/yardibi2010.pdf`），公式与仿真参数结果见 `docs/algorithm_notes.md`。** 本文件保留立项阶段的核对框架，全部待核项已完成。

主文献：T. Yardibi, J. Li, P. Stoica, M. Xue, A. B. Baggeroer, "Source Localization and Sensing: A Nonparametric Iterative Adaptive Approach Based on Weighted Least Squares," *IEEE Transactions on Aerospace and Electronic Systems*, vol. 46, no. 1, pp. 425–443, 2010. DOI: 10.1109/TAES.2010.5417172.

作者摘要已核对（OpenAlex，2027-01-01）：论文提出非参数、无超参数的加权最小二乘迭代自适应方法 IAA-APES，可用于少快拍（甚至单快拍）、非相关/部分相关/相干源和任意阵列几何；用 BIC 做模型阶数选择实现稀疏结果，并可用 RELAX 精修；也用于 SISO 雷达/声呐距离-多普勒成像和 MISO 信道估计。摘要只作线索，公式与仿真参数必须等全文核对。

## 原文待核清单

1. **数据模型与谱定义**：阵列模型 $\mathbf y(t)=\mathbf A\mathbf s(t)+\mathbf n(t)$ 的符号、导向矢量相位约定（相对阵列轴还是法线，ULA 半波长间距公式）、IAA 功率谱 $\hat P(\theta)$ 和 APES 波形估计的确切表达式。
2. **IAA 加权最小二乘迭代**：式号与推导；协方差矩阵 $\mathbf Q=\mathbf R-\sum_k \hat P_k\mathbf a_k\mathbf a_k^H$ 的构造，$\mathbf R$ 是样本协方差还是具体加权修正；单快拍时 $\mathbf R=\mathbf y\mathbf y^H$ 的秩亏处理；初始步（DBF/匹配滤波）与功率更新规则；收敛判据与最大迭代数。
3. **APES 波形/幅度估计**：$\hat{\mathbf s}_k$ 的加权最小二乘公式，与 IAA 功率更新如何耦合；是否每次迭代更新波形。
4. **BIC 稀疏化**：BIC 目标函数、搜索策略、模型阶数选择步骤；原文是否逐源挑选还是联合搜索；阈值与自由度定义。
5. **RELAX 精修**：与 IAA-APES+BIC 的接口，循环停止准则；是否有独立参数更新。
6. **仿真参数**：阵元数、阵列几何、快拍数、SNR 定义、源角度、相关系数、Monte Carlo 次数、网格步长、对比方法与基线参数。
7. **数值细节**：矩阵求逆/正则化（如对角加载）、避免 $\mathbf Q$ 奇异的处理、复高斯噪声方差口径。

## 实现约定草案（待原文核准后定稿）

- 语言与依赖：Python 3.10+，NumPy、SciPy；不依赖 CVXPY。
- 与 L1-SVD 复现共用的实验协议（用于同数据对照，非原文参数）：$M=8$ 均匀线阵、半波长间距、$T=200$、1° 角度网格、相对阵列轴的 $\cos\theta$ 导向矢量；场景 $62^\circ/67^\circ$（10/0 dB）、$63^\circ/73^\circ$（相关系数 0.99，20 dB）、$42.83^\circ/73.33^\circ$（RMSE–SNR）、单快拍场景、偏差–间距；固定随机种子。
- 输出与验证：空间谱、DOA 估计（含 BIC 定阶）、波形估计；单元测试覆盖加权最小二乘一阶条件、单/多快拍一致性、无噪声退化、BIC 定阶、与解析特例对照；CSV 证据与 RMSE–SNR 对比。

## 二次查新清单（开题前完成）

1. （已完成初筛）作者侧未发现官方代码；发布前可再查 Jian Li / Petre Stoica 个人页做最后确认；
2. 逐行核查 `lewsilver/radar_doa/IAA.m` 与 `nvhuynh16/Iterative-Adaptive-Approach-for-range-Doppler-imaging`，记录其实现与目标口径差异，作为“公开实现现状”证据；
3. （已完成初筛）未发现高质量库式 Python IAA-APES DOA 实现；代码搜索当时受 GitHub 403 限流，发布前可补一轮检索。
