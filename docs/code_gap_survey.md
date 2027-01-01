# 稀疏 DOA 标杆算法：公开代码缺口扫描报告

日期：2027-01-01。目的：为“公式级复现 / 参考实现”项目挑选标杆算法；结论见第 3 节（选定 IAA-APES）。原文来源与公开代码核查均为当日快照。

## 1. 方法与范围

沿用 `Echolaris/L1_SVD` 项目 `docs/survey.md` 的三渠道口径：

1. 作者/论文页面与机构仓储（直接访问作者主页、机构页面、arXiv、GitHub 用户页）；
2. GitHub 认证检索（仓库名/描述搜索 `gh search repos` 与 REST `/search/repositories`，代码搜索 `gh search code`；期间触发 403/429 限流，部分结果不完整，已用直接访问仓库 API 补足）；
3. 主流 DOA 库源码核查（`morriswmz/doa-tools`、`morriswmz/doatools.py`、`zhiim/doa_py`，通过 GitHub contents/raw 接口核查文件列表与关键源码）。

候选来自 `Echolaris/L1_SVD` 项目 `docs/sparse_imaging_methods.md` 的各方法族：IAA、SPICE/LIKES/SLIM、多快拍 SBL/离网格 SBL、M-FOCUSS/混合 ℓ2,0、NOMP、ANM/gridless SPICE、SRACV。影响力线索取 OpenAlex 被引数（同一日期查询，仅作量级参考）。

**证据边界**：代码搜索受 GitHub 限流影响；部分作者主页不可达（404/403/SSL 超时）；未逐行审阅所有第三方实现。以下定级是初筛，正式开题前应对主选的 2–3 个方法再做一次完整核查（含论文原文参数核对与直接运行）。

## 2. 逐方法结果

| 方法（代表论文，被引） | 作者官方代码 | 第三方/库实现（已核实） | 缺口判断 | 初筛等级 |
|---|---|---|---|---|
| **IAA-APES**（Yardibi, Li, Stoica 等 2010，768） | 未找到（作者 Jian Li / Petre Stoica 侧未发现对应官方发布） | `lewsilver/radar_doa`（103★，MATLAB）含 `IAA.m`，但内容为硬编码单快拍脚本（`T=1`, `maxIter=16`, `clc; clear; close all`、画 figure、单数据流），非库式；`nvhuynh16/Iterative-Adaptive-Approach-for-range-Doppler-imaging`（5★，Python，range-Doppler 雷达 IAA，带 tests/figures）面向距离-多普勒而非 DOA；主流 DOA 库 `doa-tools`/`doatools.py`/`doa_py` 均无 IAA | **DOA 场景缺可复用、公式/参数对齐、带单元的库式 Python 实现** | **A（首选）** |
| **SPICE / Weighted SPICE**（Stoica, Babu, Li 2011，689；Weighted SPICE arXiv 1406.7698） | **有作者侧官方 MATLAB**：`dzachariah/weighted-spice`（6★，`func_spice_unified.m` 及 Monte Carlo/作图脚本，无 LICENSE） | `doa_py`/`doatools.py` 不含 SPICE；未发现成熟 Python 库式 SPICE | 官方 MATLAB 已存在 → 不适合“无人实现”主张；可做**Python 公式级复现 + 与作者 MATLAB 同数据核对**，定位须收窄 | **B** |
| **Multisnapshot SBL**（Gerstoft 等 2016，383） | 未发现公开官方代码 | `jsdaiustc` 系列（rootSBL 64★、SBL_nested 38★、Real_SBL_linear 51★、MIMO_SBL 37★）是**不同论文**的 MATLAB 代码；`Jimbo-Jo/GROGSBL`（23★，MATLAB）是网格细化/离网格 SBL 变体；未发现 Gerstoft 2016 的可靠 Python 复现 | 标准多快拍 SBL 的公式对齐 Python 实现有缺口；作者代码需再确认是否在机构/个人页 | **A-/B+** |
| **Off-grid SBL**（Yang, Xie, Zhang 2013，1072） | 未找到明确官方发布（Yang/Zhang 方面需再核机构页） | `jsdaiustc/rootSBL`（64★，MATLAB，对应 Dai 等 2017 Root SBL，非 Yang 2013）；`jsdaiustc/SBL_nested`（38★，MATLAB，Chen 等 2018）；`Jimbo-Jo/GROGSBL`（23★，MATLAB，网格细化+离网格 SBL 变体） | 原始 Yang 2013 公式的库式 Python 复现有缺口，但离网格 SBL 变体 MATLAB 代码较多，定位需收窄为“原文精确复现 + 变体对照” | **B+** |
| **M-FOCUSS / 混合 ℓ2,0**（Cotter 等 2005，1499；Hyder & Mahata 2010，352） | 未找到 | `amitsunde/BCS-FOCUSS-MATLAB-ToolBox`（7★，Block CS FOCUSS，非 DOA M-FOCUSS）；`lewsilver/radar_doa` 有 `FOCUSS.m`（单向量演示脚本）；`doa_py`/`doatools.py` 无 | MMV 群稀疏 M-FOCUSS、混合 ℓ2,0 DOA 缺公式对齐、带测试的实现；但非凸、初值/参数敏感，复现边界要写清 | **B+** |
| **NOMP**（Mamandipoor, Ramasamy, Madhow 2016，335） | 未在作者 GitHub（`bmamandipoor` 仅 2 个无关仓库）、个人页或合作者页面找到 NOMP 代码；需再核论文页补充材料 | GitHub “NOMP” 搜索几乎全为 Zcash 矿池软件；仅见 `Neha2802/KNOMP_paper_companion_code`（0★，Keplerian NOMP）；无 DOA/线谱 NOMP 的成熟库实现 | **原始 NOMP 可能确实无可靠公开代码**，是潜在高价值目标；但需二次核查作者主页/论文附件确认 | **A-/B+（待确认）** |
| **ANM / gridless SPICE**（Tang 等 2013，1351；Yang & Xie 2015，387） | 未发现 Tang/Yang 官方包 | `thomaslundgaard/fast-ast`（31★，MIT，Hansen & Jensen FastAST，内点求解 AST，MATLAB+MEX，附 `solve_with_admm.m`/`solve_with_cvx.m`）；`JAMES-YI/00_Separation-free-Super-resolution`（20★，MATLAB）；`williammrt/Atomic-Norm-Minimization-for-Super-Resolution`（2★） | ANM 的快速求解器已有较好实现（FastAST），不宜以“无人做”切入；可做 Python 公式核对或 gridless SPICE 的等价关系验证，但 SDP 规模与 ULA 结构限制明显 | **C+** |
| **SRACV**（Yin & Chen 2011，334） | 未找到 Yin/Chen 官方代码 | `morriswmz/doatools.py` 已实现 `SparseCovarianceMatching`（源码 docstring 明确基于 Yin & Chen 2011，非负最小二乘公式），`doa-tools` 有 `sparse_bpdn_1d.m`（协方差向量 BPDN） | 主流库已有良好实现，缺口小 | **C（排除）** |

## 3. 推荐主选与组合

**首选：IAA-APES（Yardibi 等 2010）**。理由：

1. 被引 768，是少快拍/相干源场景的经典无超参数基线，和已完成的 L1-SVD 直接形成“自动超参数”对照；
2. 作者侧无官方代码，第三方 MATLAB 仅为单快拍硬编码演示脚本，Python 实现是雷达距离-多普勒专用，DOA 库均无 IAA；
3. 纯 NumPy 可实现（加权最小二乘 + 迭代，复用 L1-SVD 项目的 `steering_vector`、样本协方差和同一组固定场景），可测试、可出 RMSE/谱 CSV，边际成本低；
4. 可顺带实现同族的 IAA-APES 波形恢复，但建议把“DOA 谱与角度估计”作为主线，避免范围发散。

**次选：NOMP（Mamandipoor 等 2016）或 Gerstoft 多快拍 SBL（2016）**：

- NOMP 若经二次确认确无作者代码，价值很高（连续域贪心、牛顿精修、GLRT/CFAR 定阶），纯 NumPy 可做，能补“离网格”对照；但作者主页/论文附件需再确认。
- Gerstoft 2016 多快拍 SBL 是自动超参数的贝叶斯主线，被引 383，Python 缺口明显；可与 L1-SVD 在相同数据上直接比对（稀疏度、相关源、低 SNR、计算时间），计算量高于 IAA 但仍在可控范围。

**不推荐作为独立新项目**：SRACV（已有 `doatools.py` 实现）、SPICE/Weighted SPICE（已有作者 MATLAB 官方代码，除非明确定位为 Python 复现并做同数据核对）、ANM/FastAST（已有 31★ MIT 快速实现，适合当参考而非主项目）。

## 4. 若做 IAA 的初步实施边界（本项目已选定）

- 原文核对项：IAA-APES 的加权最小二乘推导、样本协方差/噪声子空间处理、单快拍与多快拍、相关/相干源、停止准则、 波形估计（APES）与谱定义。
- 与 L1-SVD 共享的实验协议：$M=8$、$T=200$、半波长 ULA、1° 网格、cos 相位律；场景 62°/67°（10/0 dB）、63°/73°（ρ=0.99，20 dB）、42.83°/73.33°（RMSE–SNR 与 CRB）、假设 K 与偏差–间距；固定随机种子。
- 交付形态参考本项目：`l1svd` 式纯 NumPy 库 + 单元测试（与 CVX/解析特例交叉核对）+ `results/*.csv` + 双语 README + 一键复现脚本。
- 关键风险：IAA 的迭代复杂度与收敛判据；原文未提供官方代码时的参数口径需以公式核对为准，不能照抄第三方脚本常数。

## 5. 二次核查清单（开题前）

1. IAA：查 Jian Li / Petre Stoica 的个人/机构页面与 IEEE 补充材料，确认确无作者官方 MATLAB；
2. NOMP：查 Mamandipoor/Ramasamy/Madhow 的论文页、arXiv 附件与 UCSB 机构页，确认 NOMP 代码状态；
3. Gerstoft 2016 SBL：查 Gerstoft / Mecklenbräuker 页面及报道的软件发布；
4. 逐行核查 `lewsilver/radar_doa/IAA.m` 与 `nvhuynh16/...` 是否含可引用的实现差异，作为“公开实现现状”证据。
