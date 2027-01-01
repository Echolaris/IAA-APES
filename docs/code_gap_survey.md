# 稀疏 DOA 标杆算法：公开代码缺口扫描报告

日期：2027-01-01。目的：为“公式级复现 / 参考实现”项目挑选标杆算法；结论见第 3 节（选定 IAA-APES）。原文来源与公开代码核查均为当日快照。

**二次核查补记（2027-01-01）**：完成第 5 节作者主页与代码补查，推翻初筛中“Gerstoft 2016 SBL 无官方代码”和“NOMP 可能无可靠公开代码”的判断；IAA-APES 仍未发现作者官方代码。以下第 2、3、5 节已按补查结果修订。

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
| **IAA-APES**（Yardibi, Li, Stoica 等 2010，768） | **未找到（2027-01-01 已复查作者页）**：Stoica `user.it.uu.se/~ps/` 的 `index.html` 自 2025-02 起截断为 91 字节（主机在线，如 `SAS-new.pdf` 返回 200，但 `SPICE.zip`/`IAA.zip` 等常见名均 404）；Jian Li 实验室 `dsp.ufl.edu` 连接超时不可达；主流 DOA 库 `doa-tools`/`doatools.py`/`doa_py` 均无 IAA | `lewsilver/radar_doa`（103★，MATLAB）含硬编码单快拍 `IAA.m`；`nvhuynh16/...`（5★，Python，range-Doppler IAA）；**补查新增** `ilyes-jaouedi/lagspec`（2026-11 创建，MIT，0★）的 `lagspec.iaa`：模型协方差多快拍 IAA 功率迭代，支持 NumPy/CuPy/PyTorch，附单元测试与 benchmark，但不含波形恢复、BIC、RELAX，且限定 lattice 阵列 | 纯谱迭代已有新第三方 Python 实现；含波形输出、BIC/RELAX、峰值角度估计与公式级核对的完整 Python 实现仍只有本项目。同数据核对：`lagspec.iaa` 公式与本项目 `iaa_apes` 15 次迭代归一化谱最大差 1.4e-13 | **A（开题首选，已完成）** |
| **SPICE / Weighted SPICE**（Stoica, Babu, Li 2011，689；Weighted SPICE arXiv 1406.7698） | **有作者侧官方 MATLAB**：`dzachariah/weighted-spice`（6★，`func_spice_unified.m` 及 Monte Carlo/作图脚本，无 LICENSE） | `doa_py`/`doatools.py` 不含 SPICE；未发现成熟 Python 库式 SPICE | 官方 MATLAB 已存在 → 不适合“无人实现”主张；可做**Python 公式级复现 + 与作者 MATLAB 同数据核对**，定位须收窄 | **B** |
| **Multisnapshot SBL**（Gerstoft 等 2016，383） | **有作者官方代码（2027-01-01 核实，推翻初筛）**：`gerstoft/SBL`（Gerstoft 本人账号，32★）含 MATLAB `SBL_MF_matlab/SBL_v4.m` 与 Python `SBL_MF_Python/sbl.py`、`SBLpyroom/SBL4.py`，README 明确引用 Gerstoft 2016 多快拍 SBL 论文；合作者 `ysparkwin/SBL`（MATLAB v4.5 维护版）及 `Sequential_SBL`、`RobustSBL` 均在 GitHub 公开 | 除官方 MATLAB/Python 外，`jsdaiustc` 系列是其他 SBL 变体论文的 MATLAB 代码 | **官方代码已覆盖该选题**，不再适合以“补空白”为目标立项 | **C（排除）** |
| **Off-grid SBL**（Yang, Xie, Zhang 2013，1072） | 未找到明确官方发布（Yang/Zhang 方面需再核机构页） | `jsdaiustc/rootSBL`（64★，MATLAB，对应 Dai 等 2017 Root SBL，非 Yang 2013）；`jsdaiustc/SBL_nested`（38★，MATLAB，Chen 等 2018）；`Jimbo-Jo/GROGSBL`（23★，MATLAB，网格细化+离网格 SBL 变体） | 原始 Yang 2013 公式的库式 Python 复现有缺口，但离网格 SBL 变体 MATLAB 代码较多，定位需收窄为“原文精确复现 + 变体对照” | **B+** |
| **M-FOCUSS / 混合 ℓ2,0**（Cotter 等 2005，1499；Hyder & Mahata 2010，352） | 未找到 | `amitsunde/BCS-FOCUSS-MATLAB-ToolBox`（7★，Block CS FOCUSS，非 DOA M-FOCUSS）；`lewsilver/radar_doa` 有 `FOCUSS.m`（单向量演示脚本）；`doa_py`/`doatools.py` 无 | MMV 群稀疏 M-FOCUSS、混合 ℓ2,0 DOA 缺公式对齐、带测试的实现；但非凸、初值/参数敏感，复现边界要写清 | **B+** |
| **NOMP**（Mamandipoor, Ramasamy, Madhow 2016，335） | **作者 MATLAB 代码曾以 Apache 2.0 分发（2027-01-01 核实）**：`slkiser/lineSpectraVibration/nomp/nomp.py` 及 `LICENSE.txt` 保留 `Copyright 2015 Dinesh Ramasamy` + Apache 2.0 许可头，并注明转写自 MATLAB 源码；但原始下载页未能定位（Madhow 主页 `web.ece.ucsb.edu/~madhow/` 连不存在路径也一律返回 403，`DineshRamasamy` GitHub 仅有无关 test 仓库） | **Python 已有多个实现**：`slkiser/lineSpectraVibration/nomp/nomp.py`（上述 MATLAB 的移植，1D 线谱）；`tam17aki/music-esprit-python`（8★，MIT，`analyzers/iterative/nomp.py` 的 `NompAnalyzer`）；`nick-janssen/ContinuousDictionaryPursuit`（3★，`src/models/baselines/nomp.py` 基准模型）；`sdrangan/waveflow`（`examples/cov_nomp/bench/golden.py` 中 `Nomp` 类实现 GLRT 门限 + 牛顿精修的 2D DOA NOMP，附测试，嵌于 HLS 仿真项目） | **并非“无可靠公开代码”的空白**：作者 MATLAB 曾公开分发，Python 已有多种场景实现；若做只能定位为特定口径（如 DOA 独立库式整理）的整理与教学，优先级下调 | **C+（不再优先）** |
| **ANM / gridless SPICE**（Tang 等 2013，1351；Yang & Xie 2015，387） | 未发现 Tang/Yang 官方包 | `thomaslundgaard/fast-ast`（31★，MIT，Hansen & Jensen FastAST，内点求解 AST，MATLAB+MEX，附 `solve_with_admm.m`/`solve_with_cvx.m`）；`JAMES-YI/00_Separation-free-Super-resolution`（20★，MATLAB）；`williammrt/Atomic-Norm-Minimization-for-Super-Resolution`（2★） | ANM 的快速求解器已有较好实现（FastAST），不宜以“无人做”切入；可做 Python 公式核对或 gridless SPICE 的等价关系验证，但 SDP 规模与 ULA 结构限制明显 | **C+** |
| **SRACV**（Yin & Chen 2011，334） | 未找到 Yin/Chen 官方代码 | `morriswmz/doatools.py` 已实现 `SparseCovarianceMatching`（源码 docstring 明确基于 Yin & Chen 2011，非负最小二乘公式），`doa-tools` 有 `sparse_bpdn_1d.m`（协方差向量 BPDN） | 主流库已有良好实现，缺口小 | **C（排除）** |

## 3. 推荐主选与组合

**首选：IAA-APES（Yardibi 等 2010）**。理由：

1. 被引 768，是少快拍/相干源场景的经典无超参数基线，和已完成的 L1-SVD 直接形成“自动超参数”对照；
2. 作者侧无官方代码，第三方 MATLAB 仅为单快拍硬编码演示脚本，Python 实现是雷达距离-多普勒专用，DOA 库均无 IAA；
3. 纯 NumPy 可实现（加权最小二乘 + 迭代，复用 L1-SVD 项目的 `steering_vector`、样本协方差和同一组固定场景），可测试、可出 RMSE/谱 CSV，边际成本低；
4. 可顺带实现同族的 IAA-APES 波形恢复，但建议把“DOA 谱与角度估计”作为主线，避免范围发散。

**原次选复核结论（2027-01-01 修订）**：原次选 **NOMP** 与 **Gerstoft 多快拍 SBL** 经二次核查均已有作者侧代码（Gerstoft 官方 GitHub 直接有 MATLAB+Python；NOMP 有 Ramasamy Apache 2.0 MATLAB 及多个 Python 移植）和第三方实现，不再推荐作为“补空白”型新项目。若后续按兴趣继续做参考实现，更适合以“公式精确对齐 + 与作者官方代码同数据交叉核对 + 教学文档”为定位（如 SPICE Python 对照 `dzachariah/weighted-spice`，或 Off-grid SBL 对照 Gerstoft 官方 SBL），而不主张填补实现空白。

**不推荐作为独立新项目**：SRACV（已有 `doatools.py` 实现）、SPICE/Weighted SPICE（已有作者 MATLAB 官方代码，除非明确定位为 Python 复现并做同数据核对）、ANM/FastAST（已有 31★ MIT 快速实现，适合当参考而非主项目）。

## 4. 若做 IAA 的初步实施边界（本项目已选定）

- 原文核对项：IAA-APES 的加权最小二乘推导、样本协方差/噪声子空间处理、单快拍与多快拍、相关/相干源、停止准则、 波形估计（APES）与谱定义。
- 与 L1-SVD 共享的实验协议：$M=8$、$T=200$、半波长 ULA、1° 网格、cos 相位律；场景 62°/67°（10/0 dB）、63°/73°（ρ=0.99，20 dB）、42.83°/73.33°（RMSE–SNR 与 CRB）、假设 K 与偏差–间距；固定随机种子。
- 交付形态参考本项目：`l1svd` 式纯 NumPy 库 + 单元测试（与 CVX/解析特例交叉核对）+ `results/*.csv` + 双语 README + 一键复现脚本。
- 关键风险：IAA 的迭代复杂度与收敛判据；原文未提供官方代码时的参数口径需以公式核对为准，不能照抄第三方脚本常数。

## 5. 二次核查清单（2027-01-01 执行情况）

1. **IAA（已查）**：Stoica `user.it.uu.se/~ps/` 的 `index.html` 截断为 91 字节（2025-02-07 修改时间），尝试 `software.html`、`SPICE.zip/rar`、`LIKES.zip`、`SLIM.zip`、`IAA.zip` 等均 404（`SAS-new.pdf` 为 200）；`sites.google.com/site/petrestoica/` 为 Google 登录页；Jian Li `dsp.ufl.edu` 多次 HTTP/HTTPS 超时不可达（UF ECE 站内检索未定位到其实验室软件页）；IEEE 2010 论文未见附件代码。结论：仍未发现作者官方 IAA-APES 代码，但 Stoica/Jian Li 侧因站点故障/不可达存在证据边界。
2. **NOMP（已查，推翻初筛判断）**：见第 2 节 NOMP 行；确认 Ramasamy MATLAB 曾以 Apache 2.0 分发且有多个 Python 实现，Madhow UCSB 主页目录当前对外部请求一律返回 403。
3. **Gerstoft 2016 SBL（已查，推翻初筛判断）**：见第 2 节 Multisnapshot SBL 行；`gerstoft/SBL` 与 `ysparkwin/SBL` 均为公开作者侧代码。
4. **逐行核查（部分完成）**：`lewsilver/radar_doa/IAA.m` 已确认为硬编码演示脚本；`nvhuynh16/...` 已确认面向 range-Doppler；新补核 `ilyes-jaouedi/lagspec` 的 `iaa` 源码，并与本项目 `iaa_apes` 做了同数据 15 次迭代数值对照（归一化谱最大差 1.4e-13）。
