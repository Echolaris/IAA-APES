# 稀疏成像 / 稀疏 DOA 求解方法调研

日期：2027-01-01。对象：阵列稀疏源定位（稀疏 DOA / 空间谱估计），即与当前 L1-SVD 项目同一类问题；末尾附带其他稀疏成像领域（MRI、CT、光声、雷达/SAR）常用的同类求解方法。目的：梳理除 Malioutov 等（2005）L1-SVD 之外的主要求解思路、代表文献、适用条件与工程实现成本，供后续扩展或选型参考。

检索与核对方式见文末“调研记录”。参考文献的标题、作者、年份、卷期和 DOI 均用 OpenAlex 元数据核对；关键方法的摘要已逐条核对，未逐篇精读全部全文，文中对算法性质的描述以原文摘要和标准公式为准。

## 1. 共同问题与分类维度

窄带远场阵列模型为 $\mathbf Y=\mathbf A(\boldsymbol\theta)\mathbf S+\mathbf N$，其中 $\mathbf A$ 是角度网格（或连续角度）上的导向矩阵，$\mathbf S$ 在源方向上稀疏（按行群稀疏或按列稀疏）。不同求解方法的差别主要在四个地方：

1. **先验/正则项**：$\ell_1$、群 $\ell_{2,1}$、$\ell_p$（$p<1$）、重加权 $\ell_1/\ell_2$、log-sum、SCAD/MCP、分层高斯先验（SBL）、原子范数、协方差拟合准则、总变分等；
2. **变量域**：固定角度网格、离网格（off-grid，一阶泰勒展开或网格偏移）、无网格连续域（gridless，原子范数/Toeplitz 分解）；
3. **数据项**：多快拍时域数据（可先做 SVD 降维，如 L1-SVD）、样本协方差 $\mathbf R=\mathbf Y\mathbf Y^H/T$、单快拍；
4. **求解算法**：内点法（LP/QP/SOCP/SDP）、一阶近端（ISTA/FISTA/ADMM/分裂 Bregman/SpaRSA）、贪心/硬阈值、IRLS、EM/MM、消息传递、深度展开。

## 2. 同一凸松弛下的不同求解算法

L1-SVD 的式 (13)/(15) 是群稀疏凸问题；换求解器不改模型，只改优化算法。

- **内点法（LP/QP/SOCP/SDP）**：Basis Pursuit 用线性规划求解 $\ell_1$（Chen, Donoho & Saunders 1998），Lasso 用 QP（Tibshirani 1996），群 lasso 的块坐标/内点实现（Yuan & Lin 2006）；SOCP/SDP 内点求解器以 SeDuMi（Sturm 1999）为代表，L1-SVD 原文即用 SeDuMi 求解式 (14)/(18)。优点是精度高、约束形式直观，适合中小规模；缺点是每步要解线性方程组、大规模时内存和时间开销高。CVXPY（Diamond & Boyd 2016）可作为 Python 建模层调用 Clarabel/SCS/OSQP 等。
- **一阶近端/分裂法**：ISTA（Daubechies, Defrise & De Mol 2004）、FISTA（Beck & Teboulle 2009）、前向-后向分裂（Combettes & Wajs 2005）、ADMM（Boyd et al. 2011）、分裂 Bregman（Goldstein & Osher 2009）、SpaRSA（Wright, Nowak & Figueiredo 2009）、梯度投影 GPSR（Figueiredo, Nowak & Wright 2007）。每次迭代只需矩阵-向量乘和群软阈值，适合大网格/多快拍；需要选步长（或线搜索）、罚参数和 ADMM 的 $\rho$，收敛精度通常不如内点法，但速度/内存更友好。本项目的 FISTA/ADMM 属于这一类。
- **MM / 坐标下降**：majorization-minimization 是 ISTA、SBL、重加权、IRLS 等的统一框架（Sun, Babu & Palomar 2017）；对非凸罚项或结构化罚项常用坐标下降或块坐标下降。
- **消息传递**：近似消息传递 AMP（Donoho, Maleki & Montanari 2009）在高维 i.i.d. 测量下收敛快、有状态演化分析；对相干字典、有限快拍或强相关源通常需要阻尼/向量 AMP 等修正，在 DOA 中不如在压缩感知中常用。
- **贪心/硬阈值**：匹配追踪 MP（Mallat & Zhang 1993）、正交匹配追踪 OMP（Tropp & Gilbert 2007）、CoSaMP（Needell & Tropp 2009）、子空间追踪 SP（Dai & Milenkovic 2009）、迭代硬阈值 IHT（Blumensath & Davies 2009）。实现简单、无需调 $\lambda$；但依赖字典低相干或 RIP，DOA 的导向字典在密集网格上高度相干，纯贪心容易选错支撑。NOMP 把 OMP 推广到连续频率并用牛顿法精修（Mamandipoor, Ramasamy & Madhow 2016），是连续域贪心的代表。
- **多测量向量（MMV）群稀疏**：M-FOCUSS（Cotter et al. 2005）、SOMP 等同时稀疏近似（Tropp, Gilbert & Strauss 2006）、群 lasso（Yuan & Lin 2006）；L1-SVD 是“先 SVD 降维、再做 MMV 群稀疏”的组合。混合 $\ell_{2,0}$ 近似（Hyder & Mahata 2010）则用非凸范数处理多快拍联合稀疏。

## 3. 非凸稀疏与重加权

- **FOCUSS / IRLS**：FOCUSS 用加权最小范数迭代逼近 $\ell_p$（$p<1$）稀疏解（Gorodnitsky & Rao 1997），M-FOCUSS 推广到多测量（Cotter et al. 2005）。无需网格无关性假设，计算是迭代加权最小二乘；目标非凸，收敛依赖初值，可能落入局部极小。
- **重加权 $\ell_1/\ell_2$**：迭代用上一轮解的幅度构造权值，逼近 log-sum/$\ell_0$ 型罚项（Candès, Wakin & Boyd 2008；Wipf & Nagarajan 2010）。通常比单次 $\ell_1$ 更稀疏、幅度偏差更小，但需要外层循环和权值更新规则。
- **非凸罚函数**：SCAD（Fan & Li 2001）、MCP（Zhang 2010）、capped-$\ell_1$、log-sum；一般用 MM/DC 规划或局部二次近似求解，有理论上的 oracle 性质（在合适条件下），但非凸、对初值和参数敏感。
- **混合 $\ell_{2,0}$**：Hyder & Mahata（2010）针对多快拍 DOA 提出 $\ell_{2,0}$ 范数的近似算法，比 $\ell_{2,1}$ 更强调行稀疏。

## 4. 贝叶斯 / 稀疏贝叶斯学习（SBL）

- **RVM / SBL**：对系数加分层高斯先验（每个系数有自己的方差超参数），通过证据最大化/EM 更新超参数；方差趋于 0 的系数被剪枝（Tipping 2001；Wipf & Rao 2004）。优点是超参数由数据自动确定、通常比 $\ell_1$ 更稀疏、可给出不确定性；缺点是目标非凸、迭代较慢、对初值/噪声方差有一定敏感性。
- **多快拍 SBL for DOA**：Gerstoft 等（2016）对复高斯似然和源功率超参数推导证据最大化，和 LASSO、常规波束形成等对比。
- **离网格 SBL**：Yang, Xie & Zhang（2013）把网格偏移量作为待估参数，联合稀疏贝叶斯迭代，减小网格失配。
- **多字典 SBL**：Nannuru 等（2019）把 SBL 推广到多个字典（多频/多快拍等），用于宽带或多模态场景。
- **与重加权 $\ell_2$ 的关系**：SBL 的更新可写成迭代重加权 $\ell_2$ 最小化（Wipf & Nagarajan 2010），是 MM 框架的一个实例。

## 5. 协方差拟合与迭代自适应（DOA 专用，超参数少）

这类方法直接拟合样本协方差 $\mathbf R$，不显式要求某个 $\lambda$，在阵列 DOA 中很常用。

- **协方差向量稀疏表示 SRACV**：Yin & Chen（2011）把 $\mathbf R$ 的列（协方差向量）在过完备基上稀疏表示，可处理相干源、低 SNR，且适用于任意阵列。
- **SPICE**：Stoica, Babu & Li（2011）通过协方差矩阵拟合得到稀疏谱，无用户可调超参数、具有全局收敛性，单快拍/多快拍均可用。
- **LIKES**：Stoica & Babu（2012）与 SPICE 同属无超参数的稀疏参数估计，基于似然/协方差拟合。
- **IAA / IAA-APES**：Yardibi 等（2010）的加权最小二乘迭代方法，无超参数，少快拍、相关/相干源、任意阵列几何都可用，是 DOA 中常用的非参数迭代方法。
- **SLIM**：Tan 等（2011）用 $\ell_q$（$0<q\le 1$）正则的迭代最小化做稀疏学习，面向 MIMO 雷达成像。
- **ML 类参数方法**：交替投影最大似然（Ziskind & Wax 1988）、RELAX（Li & Stoica 1996）等给出高精度参数估计，但需要初值/模型阶数，多源时需要组合搜索，通常作为性能参考或上限。

## 6. 网格无关 / 连续域方法

- **原子范数最小化（ANM）**：把稀疏谱的原子范数作为凸正则，可写成半定规划（SDP），在连续频率/角度上无网格失配；Tang 等（2013）给出压缩采样下的理论恢复保证，Bhaskar, Tang & Recht（2013）给出 ANM 去噪及其 $\ell_1$ 近似（可用一阶方法放大规模）。超分辨理论（Candès & Fernandez-Granda 2014）给出源分离条件下的恢复保证。
- **无网格 SPICE / AST**：Yang & Xie（2015）把 SPICE、原子范数软阈值推广到连续域，并证明无网格 SPICE 与 ANM 在噪声假设下的等价关系；重加权 ANM（Yang & Xie 2016）进一步提升分辨和稀疏度；Vandermonde 分解（Yang, Xie & Stoica 2016）把多维 Toeplitz 矩阵分解用于多维超分辨。
- **连续域贪心/离网格**：NOMP（Mamandipoor 等 2016）用牛顿精修连续频率；离网格 SBL（Yang 等 2013）把网格误差纳入贝叶斯模型。
- 共同特点：消除网格失配、可达到较高精度；代价是 SDP/Toeplitz 结构计算量大、需要 ULA 等特定几何结构或分离条件，实现门槛高于网格类方法。

## 7. 深度学习 / 学习型求解

- **展开网络**：把 ISTA/FISTA/ADMM 的迭代展开成网络，如 LISTA（Gregor & LeCun 2010）、ADMM-Net（Yang 等 2017，压缩感知 MRI）、ISTA-Net（Zhang & Ghanem 2018）；推理快，但需要训练数据和调参。
- **DOA 专用学习**：DeepMUSIC（Elbir 2020）用多个 CNN 学习各角度子区的 MUSIC 谱；SubspaceNet（Shmuel 等 2024）学习辅助子空间方法的代理协方差/子空间。效果依赖训练集覆盖的阵列、SNR、源数、相关结构。
- **成像逆问题**：Plug-and-Play 先验（Venkatakrishnan 等 2013）、RED（Romano 等 2017）、深度逆问题综述（Ongie 等 2020）；将去噪网络嵌入迭代求解器，常用于 MRI/CT/去模糊等。

## 8. 其他稀疏成像领域的常用求解法（简要）

- **压缩感知 MRI**：小波/TV 稀疏 + 非线性重建（FISTA/ADMM/PnP）（Lustig 等 2007）。
- **CT**：约束总变分（TV）最小化（Sidky & Pan 2008）。
- **光声成像**：压缩感知重建（Provost & Lesage 2009）。
- **雷达/SAR 稀疏成像**：稀疏正则化 + 凸/非凸优化、MM/ADMM 等（Potter 等 2010）。
- 这些领域与 DOA 共用近端/ADMM/MM/深度展开等求解器，区别主要在字典（空域/频域/图像域）、结构先验（TV、低秩+稀疏）和噪声模型。

## 9. 重点方法对比

| 方法族 | 先验/目标 | 变量域 | 求解方式 | 超参数 | 优点 | 局限 | 代表文献 |
|---|---|---|---|---|---|---|---|
| L1-SVD（当前论文） | 群 $\ell_{2,1}$ + SVD 降维 | 固定网格 | SOCP/内点；也可 FISTA/ADMM | $\lambda$ 或 $\beta$（差异原则+$\chi^2$） | 凸、无需初值、对相关源较稳 | 网格失配、低 SNR 时 $\beta$ 规则失效、最优解可能不唯一 | Malioutov 等 2005 |
| FOCUSS / M-FOCUSS | $\ell_p$（$p<1$）/加权 $\ell_2$ | 固定网格 | IRLS 迭代 | $p$、初值 | 比 $\ell_1$ 更稀疏 | 非凸、局部极小、依赖初值 | Gorodnitsky & Rao 1997；Cotter 等 2005 |
| SBL / off-grid SBL | 分层高斯先验（证据最大化） | 网格/离网格 | EM/MM/迭代证据更新 | 噪声方差、网格偏移 | 自动稀疏、可给不确定性 | 非凸、较慢、初值敏感 | Wipf & Rao 2004；Gerstoft 等 2016；Yang 等 2013 |
| SPICE / LIKES | 协方差拟合 | 网格 | 固定点/迭代 | 无（或噪声方差） | 无超参数、全局收敛、单/多快拍 | 需样本协方差、网格依赖、计算量较大 | Stoica 等 2011；Stoica & Babu 2012 |
| IAA / SLIM | 加权最小二乘 / $\ell_q$ | 网格 | 迭代 | IAA 无；SLIM 有 $q$ | 少快拍、相关源、任意阵列 | 迭代矩阵运算量大 | Yardibi 等 2010；Tan 等 2011 |
| ANM / gridless | 原子范数 / Toeplitz | 连续域 | SDP / 无网格 SPICE | 无（或噪声界） | 无网格失配、理论保证 | SDP 复杂、分离条件、结构限制 | Tang 等 2013；Yang & Xie 2015 |
| NOMP / 贪心 | $\ell_0$ 近似 | 连续域/网格 | OMP + 牛顿精修 | 终止阈值（CFAR） | 快、实现简单 | 相干字典下不保证、可能漏源 | Mamandipoor 等 2016 |
| 深度学习/展开 | 学到的先验 | 取决于结构 | 网络前向/展开迭代 | 训练超参数 | 推理快、端到端 | 需训练数据、泛化/可解释性弱 | Gregor & LeCun 2010；Elbir 2020；Shmuel 等 2024 |

## 9.1 近年研究动态：固定网格凸群稀疏还在做吗

- **基础方法的引用仍稳定**：L1-SVD 原论文（Malioutov 等 2005）在 OpenAlex 中 2018–2026 每年被引约 144–212 次（2026 年 197 次，总被引 2830，查询日期 2027-01-01），说明它仍被广泛作为基础方法和对比基线引用。
- **专门以固定网格群稀疏为主题的新论文数量不大但持续存在**：OpenAlex 2022–2026 标题/摘要检索中，标题含 "group sparse" 且摘要含 "direction of arrival" 的论文 8 篇；"block sparse" + DOA 14 篇；标题含 "L1-SVD" 的论文（2020–2026）8 篇。检索计数受数据库覆盖和关键词限制，只能作量级参考。
- **近期代表性工作**（OpenAlex 标题检索，2021–2026）：
  - 2026 IEEE TAES: *A Group-Sparsity-Based Hyperparameter-Free Framework for Wideband DOA Estimation*；*One-Bit Direction-of-Arrival Estimation via Robust Group-Sparsity-Based Framework*；*Wideband DOA Estimation via Joint Sparse Representation of Array Covariance Vectors*。
  - 2025 IEEE TIM: *DOA Estimation by Jointly Exploiting L1-SVD and Enhanced Spatial Smoothing in Coherent Environment*；IEEE TAES: *Gridless Wideband DOA Estimation Using Group-Sparse Weighted Atomic Norm Minimization*。
  - 2024: *Multi-Source Direction-of-Arrival Estimation Using Steered Response Power and Group-Sparse Optimization* (IEEE/ACM TASLP)；*A nonconvex sparse recovery method for DOA estimation based on the trimmed lasso* (Digital Signal Processing)；*DOA Estimation by jointly exploiting L1-SVD and spatial smoothing in coherent environment* (I2MTC)。
  - 2023: *Weighted l1-SVD* (ICEICT)；*Adaptive Grid Refinement Method for DOA Estimation via Sparse Bayesian Learning* (IEEE JOE)；*Maximum Likelihood-Based Gridless DOA Estimation Using Structured Covariance Matrix Recovery and SBL With Grid Refinement* (IEEE TSP)。
  - 2021: *Direction of arrival estimation based on modified fast off-grid L1-SVD* (Electronics Letters)。
- **判断**：固定网格 + 凸群稀疏已不是最热的新方法方向（近年高被引和主流新工作更多集中在 gridless/off-grid、SBL、深度学习、稀疏/嵌套阵和 ISAC 等），但仍作为基础模型、基准和组件活跃在复杂场景适配（宽带、近场、互耦、单比特、相干源、稀疏阵、通感一体）、超参数自适应、离网格/网格细化、高效求解和学习辅助等方向；单独原样使用 L1-SVD 已难以构成新贡献，新工作通常要结合新的场景结构、理论分析或与其他机制结合。

## 9.2 非凸稀疏 / 重加权的研究现状

**总体判断**：这一类的基础理论在 2000–2015 年已成形（FOCUSS/M-FOCUSS、重加权 ℓ1/ℓ2、SCAD/MCP、混合 ℓ2,0、非凸 ℓp 的 MM/IRLS 求解）；近年不再作为独立的主流新方法大量出现，而是**嵌入其他机制**，用于提升稀疏度、抑制幅度偏差和分辨近距源。

- **经典文献的持续影响**：FOCUSS（Gorodnitsky & Rao 1997）、M-FOCUSS（Cotter 等 2005）、重加权 ℓ1/ℓ2（Candès 等 2008；Wipf & Nagarajan 2010）、SCAD/MCP（Fan & Li 2001；Zhang 2010）、混合 ℓ2,0（Hyder & Mahata 2010）至今仍是稀疏 DOA 论文的方法学来源。
- **2022–2026 年的代表工作**（来自 2026-12-31 OpenAlex 记录、2027-01-01 arXiv 检索；OpenAlex 在 2027-01-01 补充查询时触发 429 限流，因此此节为不完全统计）：
  - *A nonconvex sparse recovery method for DOA estimation based on the trimmed lasso*（Digital Signal Processing, 2024）：把 trimmed lasso 非凸罚用于 DOA，提升稀疏性与低快拍表现；
  - *Low-Rank and Row-Sparse Decomposition for Joint DOA Estimation and Distorted Sensor Detection*（IEEE TAES, 2023；arXiv 2022）：低秩 + 行稀疏分解，联合估计 DOA 与失真阵元，使用重加权/非凸思想；
  - *NUV-DOA: NUV Prior-Based Bayesian Sparse Reconstruction with Spatial Filtering*（ICASSP 2024；arXiv 2023）：非凸 NUV（nonconvex unit-variation? 依原文定义）先验 + 贝叶斯稀疏重建；
  - *Reweighted Off-Grid Sparse Spectrum Fitting for DOA Estimation in Sensor Array with Unknown Mutual Coupling*（Sensors, 2023）：重加权 + 离网格 + 未知互耦；
  - *A Sparse DOA Estimation Method IRLS-NET for Single-Snapshot Signals*（Circuits, Systems, and Signal Processing, 2025）：把 IRLS 展开为网络，面向单快拍；
  - *High-Resolution DOA Estimation Based on Group Sparse Bayesian Learning*（OCEANS 2026）等群稀疏与贝叶斯/非凸先验混合的工作；
  - 在 9.1 节列出的加权/重加权 L1-SVD（如 2023 *Weighted l1-SVD*、2025 *improved weighted L1-SVD*）也属于这一类向 L1-SVD 的回流。
- **常见技术路线**：① IRLS/MM 外层迭代 + 加权 ℓ2/ℓ1 子问题（可复用现有 FISTA/ADMM）；② 非凸罚（ℓp、log-sum、capped-ℓ1、SCAD/MCP、trimmed lasso）用 DC/凸-凹过程或局部线性化求解；③ 与离网格/牛顿精修、网格细化结合以减小网格失配；④ 与 SBL、低秩、张量、深度展开结合。
- **优点与局限**：比 ℓ1 更接近 ℓ0、幅度偏差更小、分辨近距源潜力更好；但目标非凸、需初值/Continuation（逐步降低 p 或调整权重）、参数敏感、理论保证弱于凸方法，且在高相干字典下容易陷入局部极小。
- **对本项目的意义**：非凸/重加权是最容易在现有代码上试验的扩展（外层按当前解幅度更新权重，内层继续用 ADMM/FISTA），可作为“改进版 L1-SVD”实验；但应明确标注为扩展/改进，不写成原文复现。

## 9.3 稀疏贝叶斯学习（SBL）的研究现状

**总体判断**：SBL 是三类中最活跃的一支。它持续的吸引力在于“超参数自动学习 + 比 ℓ1 更稀疏 + 可处理离网格/相干/非均匀噪声/未知互耦”；近年的工作重心已从标准 on-grid 多快拍 SBL 转向**离网格、结构化先验、硬件失配/校准、单比特/低快拍和学习加速**。

- **经典与代表文献影响**：Wipf & Rao（2004）在基础选择中为 SBL 给出了理论依据；Yang, Xie & Zhang（2013）的离网格 SBL 被引 1072、Gerstoft 等（2016）的多快拍 SBL 被引 383、Nannuru 等（2019）的多字典 SBL 被引 103（OpenAlex，2027-01-01），说明 SBL 在 DOA 领域有持续而稳固的影响力。
- **2022–2026 近期方向（arXiv 摘要核对，2027-01-01）**：
  - **离网格与网格细化**：*Underdetermined DOA Estimation of Off-Grid Sources Based on the Generalized Double Pareto Prior*（arXiv 2405.09554, 2024）用广义双帕累托先验 + 一阶泰勒离网格模型 + 网格点参数更新；*Maximum Likelihood-based Gridless DOA Estimation Using Structured Covariance Matrix Recovery and SBL with Grid Refinement*（IEEE TSP 2023；arXiv 2210.03266）把 SBL 解释为恢复结构化协方差的网格方法，与 gridless/ML 结合。
  - **块稀疏/变分/MM 求解**：*Total Variation Sparse Bayesian Learning for Block Sparsity via Majorization-Minimization*（arXiv 2602.04623, 2026）用指数重参数化与 MM 处理未知块边界；*High-Resolution DOA Estimation Based on Group Sparse Bayesian Learning*（OCEANS 2026）把群稀疏纳入 SBL。
  - **阵列硬件失配与自校准**：*Sparse Bayesian Sensing for Antenna Arrays with Per-Element Gain, Phase, and Position Errors*（arXiv 2611.07823, 2026）联合学习 DOA、通道复增益与阵元位置偏差，用快速变分 SBL 与字典细化。
  - **特殊硬件/采样场景**：*Spatially Filtered Sparse Bayesian Learning for Direction-of-Arrival Estimation with Leaky-Wave Antennas*（arXiv 2510.10796, 2025）按漏波天线波束扫描分区求解 on-grid/off-grid SBL；*Enhancing Off-Grid One-Bit DOA Estimation with Learning-Based Sparse Bayesian Approach for Non-Uniform Sparse Array*（arXiv 2412.10976, 2024）处理单比特量化 + 单快拍 + 离网格，并用学习加速。
  - **鲁棒/非高斯噪声与非圆信号**：*Robust and Sparse M-Estimation of DOA*（arXiv 2301.06213）、*Joint DOA and Non-circular Phase Estimation ... Block Sparse Bayesian Learning*（arXiv 2601.09148）等。
- **常见技术路线**：① 分层高斯先验 + 证据最大化（EM/MM/变分贝叶斯）自动学习各网格点源功率与噪声方差；② 离网格一阶泰勒/网格点联合优化；③ 用 Student-t、广义双帕累托、NUV 等重尾/非凸先验提升鲁棒性与稀疏度；④ 与空间平滑、结构化协方差、低秩/块稀疏、自校准、低分辨率 ADC 和神经网络展开结合。
- **优点与局限**：自动超参数、对相关源和少快拍通常优于 ℓ1、可给后验不确定性；但计算量高（每次迭代涉及 $N_\theta\times N_\theta$ 矩阵与逆）、目标非凸依赖初值、对先验/噪声模型假设敏感。近年很多论文的重点正是降低复杂度（变分、分区、学习展开）和扩展先验/场景。
- **与上一类的关系**：SBL 的超参数更新常等价于迭代重加权 ℓ2（Wipf & Nagarajan 2010），与非凸/重加权是同一 MM 框架下的近亲；与 L1-SVD 相比，SBL 不需要人工选 $\lambda$/$\beta$，但代价是更高的计算与非凸性。
- **对本项目的意义**：多快拍 SBL（Gerstoft 2016 的 EM/证据最大化实现）是低成本、纯 NumPy 可做的扩展（复用现有导向矩阵和协方差），可与 L1-SVD 在同一组 CSV/场景上做方法对照；off-grid SBL 与自校准 SBL 属于进一步扩展。

## 9.4 协方差拟合 / 迭代自适应（SPICE、LIKES、IAA、SLIM）的研究现状

**总体判断**：这一类在 DOA 中是**成熟且被广泛使用的基线**，核心贡献在 2010–2012 年已经定型（IAA、SLIM、SPICE、LIKES、SRACV）；近年的研究不是推翻这些框架，而是把它们用于**新硬件/新场景**（稀疏阵、单比特、低快拍、二维 DOA、ISAC/汽车雷达）或与**黎曼几何、深度学习、离网格/无网格、Toeplitz 协方差恢复**结合。

- **经典文献仍有稳定影响**（OpenAlex，2027-01-01）：IAA（Yardibi 等 2010）被引 768、SPICE（Stoica 等 2011）689、SRACV（Yin & Chen 2011）334、SLIM（Tan 等 2011）297、LIKES（Stoica & Babu 2012）229。作者还给出了统一视角：Weighted SPICE 把 LIKES、SLIM、IAA 解释为自适应重加权的 SPICE 变体，并建立与 $\ell_1$-LAD / square-root LASSO 的联系（arXiv:1406.7698）。
- **2022–2026 近期方向与代表工作**（arXiv 摘要核对，2027-01-01；OpenAlex 搜索端点当时限流，故为不完全统计）：
  - **协方差拟合的几何推广**：*Riemannian Covariance Fitting for Direction-of-Arrival Estimation*（arXiv 2404.03401, 2024）指出传统欧氏协方差拟合忽略 Hermitian 正定矩阵的黎曼几何，用仿射不变/对数欧氏度量改进拟合与波束形成。
  - **硬件约束下的协方差恢复**：*Compressive Toeplitz Covariance Estimation From Few-Bit Quantized Measurements With Applications to DOA Estimation*（arXiv 2512.22527, 2025）针对稀疏观测与粗量化，估计 Toeplitz 协方差并给出有限比特非渐近误差界。
  - **低快拍与实时化**：*Interpretable and Efficient Beamforming-Based Deep Learning for Single Snapshot DOA Estimation*（arXiv 2309.07411, 2023）指出 IAA/CS 单快拍方法计算量高、收敛慢，不利于实时，改用可解释深度学习近似。
  - **多径/二维 DOA 应用**：*Target Induced Angle Grid Regularized Estimation for Ghost Identification in Automotive Radar*（arXiv 2602.11441, 2026）在 DOA/DOD 二维网格上扩展 MP-IAA 用于汽车雷达多径鬼影识别。
  - 2026-12-31 检索中还见 *One-Bit DOA Estimation of Incoherently Distributed Sources via Sparse Covariance Fitting in Massive MIMO Receive Array*（IEEE TAES, 2025）、*Wideband DOA Estimation via Joint Sparse Representation of Array Covariance Vectors*（IEEE TAES, 2026）等场景扩展。
- **常见技术路线**：① 协方差矩阵拟合 $\min\|\mathbf R-\sum_k p_k\mathbf a(\theta_k)\mathbf a^H(\theta_k)\|$（SPICE/LIKES/IAA 各自准则不同）；② 加权最小二乘/迭代自适应（IAA-APES）；③ $\ell_q$ 正则的迭代最小化（SLIM）；④ 协方差向量稀疏表示（SRACV）；⑤ 黎曼度量、Toeplitz 结构化、稀疏阵/单比特/分布式源适配与深度学习展开。
- **优点与局限**：无超参数或超参数少、统计基础清晰、SPICE 有全局收敛性、IAA 对少快拍与相干源稳健、能用于任意阵列；但需要足够快拍估计样本协方差（单快拍下有空间平滑/结构化假设）、迭代涉及矩阵求逆或大规模网格优化，计算量较大，且多数仍在固定网格上。
- **与前几类的关系**：SPICE/LIKES/SLIM/IAA 可视为在协方差域做重加权稀疏估计，与第 9.2 节重加权和非凸方法同源；它们不依赖 $\lambda$/$\beta$ 的手动或 $\chi^2$ 选取，因此在工程上常作为 L1-SVD 与 SBL 的强基线。
- **对本项目的意义**：这是最适合与现有 L1-SVD 做同数据对照的一类（样本协方差接口现成，SPICE/IAA 纯 NumPy 可实现），可作为“自动超参数、无需 SVD 降维”路线的代表加入对照库；与 8.8 节的公开实现口径审计也天然衔接。

## 9.5 无网格 / 连续域方法的研究现状

**总体判断**：这一类是近年在 DOA 理论和方法上最活跃的分支之一，目标是**从根本上消除网格失配**。基础理论（ANM/超分辨/Vandermonde 分解）在 2013–2016 年确立；2022–2026 年主要向**新无线场景（RIS/IRS、STAR-RIS、ISAC、近场、XL-MIMO、UCA/二维 DOA）、单快拍与低复杂度、正则参数鲁棒性、以及与学习/变分/牛顿方法融合**发展。

- **经典文献仍有稳定影响**（OpenAlex，2027-01-01）：Tang 等（2013）"Compressed Sensing Off the Grid" 被引 1351；Bhaskar 等（2013）原子范数去噪 687；Yang & Xie（2015）gridless SPICE / 无网格稀疏方法 387；NOMP（Mamandipoor 等 2016）335；Yang 等（2016）多级 Toeplitz Vandermonde 分解 335。
- **2022–2026 近期代表工作**（arXiv 摘要核对，2027-01-01）：
  - **正则/噪声鲁棒性**：*SR-ANM: A Square-Root Atomic Norm Minimization Estimator for Noise-Robust DOA*（arXiv 2610.31509, 2026）仿 square-root LASSO，把残差从 $\ell_2^2$ 改为 $\ell_2$，使原子范数的超参数对噪声尺度更鲁棒；*Non-uniform Array and Frequency Spacing for Regularization-free Gridless DOA*（arXiv 2401.06313, 2024）导出无正则化偏差的等价 SDP，用 Vandermonde 分解恢复 DOA，并推广到非均匀阵/频率间隔。
  - **单快拍与低复杂度**：*Low-Complexity Gridless Single-Snapshot DoA Estimation via Truncated Hankel Newton-MUSIC*（arXiv 2607.08108, 2026）用截断 Hankel + 牛顿精修避开单快拍子空间秩亏和完整 Hankel 平滑的高复杂度；*Single-Snapshot Gridless 2D-DoA Estimation for UCAs*（arXiv 2510.17818, 2025）联合估计流形变换矩阵与二维角度。
  - **RIS/IRS 与 ISAC 新场景**：*ANM-based DoA Estimation for IRS-assisted Sensing*（arXiv 2409.09982, 2024）、*RIS-Enabled Gridless DoA for NLoS*（arXiv 2304.07802, 2023）、*DNN-DANM*（arXiv 2309.13856, 2023，实际 RIS 二维 DOA）、*Gridless Full-Space DOA for STAR-RIS*（arXiv 2602.02893, 2026）、*NOMP for Sparse OFDM ISAC*（arXiv 2411.03191, 2024）。
  - **近场与高维/非均匀阵列**：*Chebyshev Moment Lifting for Near-Field Communications and Sensing*（arXiv 2612.29674, 2026，近场无网格恢复距离与角度）；*Gridless Parameter Estimation in Partly Calibrated Rectangular Arrays*（arXiv 2406.16041, 2024）；*NoncovANM*（arXiv 2309.13902, 2023）。
  - **牛顿化贪心的统计化**：*Enhanced MNOMP*（arXiv 2607.17308, 2026）分析精确 GLRT 统计分布改进 CFAR 终止与检测性能；NOMP 扩展到多快拍 MNOMP。
- **常见技术路线**：① 原子范数最小化（SDP 或一阶近似）+ Toeplitz/Vandermonde 分解；② 无网格 SPICE / AST；③ Hankel 矩阵补全/低秩恢复 + 牛顿或子空间精修；④ NOMP/MNOMP（OMP + 连续参数牛顿精修 + GLRT/CFAR 定阶）；⑤ 与深度学习、变分贝叶斯、RIS/ISAC/近场模型结合。
- **优点与局限**：无网格失配、理论分辨率高、可不预设网格数；但 SDP/Toeplitz 方法计算量大（$O(N^3)$ 或更高）、常依赖 ULA/ Vandermonde 结构或源分离条件，二维/UCA/近场/非均匀阵的推广需要额外结构假设，实现门槛明显高于网格方法。
- **与前几类的关系**：ANM 可以看成 $\ell_1$ 在连续原子字典上的推广，gridless SPICE 是 SPICE 的连续极限（Yang & Xie 2015 证明二者等价关系）；NOMP 是 OMP 的连续化；因此这一支与前面的凸松弛、协方差拟合、贪心都有直接承接。
- **对本项目的意义**：若扩展“方法对照库”，低成本入口是 NOMP（牛顿精修可直接接在粗网格峰上，纯 NumPy）和不完整数据的 ANM 小算例（CVXPY 建模验证）；但 SDP 规模限制和 ULA 结构依赖要提前说明，不适合替代 L1-SVD 作为默认上手方法。

## 10. 对当前项目的建议

- 如果目标只是“帮助别人快速上手 L1-SVD”，现有实现和文档已足够，不必引入其他求解器。
- 如果要扩展为“稀疏 DOA 方法对照库”，按实现成本排序：
  1. **低成本、纯 NumPy 可做**：IAA、SPICE/LIKES、多快拍 SBL（EM/MM）、OMP/NOMP、重加权 $\ell_1$（在现有 ADMM/FISTA 外层加权）；可直接复用 `l1svd.baselines` 的协方差和导向矩阵接口，与现有 L1-SVD 在同数据上对比。
  2. **中等成本**：off-grid SBL、无网格 SPICE（需要 Toeplitz/Vandermonde 结构）、ANM（小规模可用 CVXPY 的 SDP/Clarabel 验证）。
  3. **高成本**：深度学习/展开网络（需要训练数据、训练流程和独立测试集，容易偏离“简单复现”的定位）。
- 当前库的 `steering_vector` 只实现了 ULA（cos/sin 相位律）；协方差类方法可直接用任意导向矩阵；ANM/gridless 方法依赖 ULA 的 Vandermonde 结构，若扩展到任意阵列需另做处理。

## 11. 参考文献

（元数据经 OpenAlex 核对，2027-01-01；按主题分组，不按引用次数排序。）

**凸松弛与通用求解器**
1. R. Tibshirani, "Regression shrinkage and selection via the lasso," *JRSS B*, 58(1):267–288, 1996. DOI: 10.1111/j.2517-6161.1996.tb02080.x
2. S. S. Chen, D. L. Donoho, M. A. Saunders, "Atomic decomposition by basis pursuit," *SIAM J. Sci. Comput.*, 20(1):33–61, 1998. DOI: 10.1137/S1064827596304010
3. M. Yuan, Y. Lin, "Model selection and estimation in regression with grouped variables," *JRSS B*, 68(1):49–67, 2006. DOI: 10.1111/j.1467-9868.2005.00532.x
4. J. F. Sturm, "Using SeDuMi 1.02, a MATLAB toolbox for optimization over symmetric cones," *Optim. Methods Softw.*, 11(1–4):625–653, 1999. DOI: 10.1080/10556789908805766
5. S. Diamond, S. Boyd, "CVXPY: A Python-embedded modeling language for convex optimization," *JMLR*, 17(83):1–5, 2016. DOI: 10.48550/arXiv.1603.00943
6. I. Daubechies, M. Defrise, C. De Mol, "An iterative thresholding algorithm for linear inverse problems with a sparsity constraint," *Comm. Pure Appl. Math.*, 57(11):1413–1457, 2004. DOI: 10.1002/cpa.20042
7. A. Beck, M. Teboulle, "A fast iterative shrinkage-thresholding algorithm for linear inverse problems," *SIAM J. Imaging Sci.*, 2(1):183–202, 2009. DOI: 10.1137/080716542
8. P. L. Combettes, V. R. Wajs, "Signal recovery by proximal forward-backward splitting," *Multiscale Model. Simul.*, 4(4):1168–1200, 2005. DOI: 10.1137/050626090
9. S. Boyd, N. Parikh, E. Chu, B. Peleato, J. Eckstein, "Distributed optimization and statistical learning via the alternating direction method of multipliers," *Found. Trends Mach. Learn.*, 3(1):1–122, 2011. DOI: 10.1561/2200000016
10. T. Goldstein, S. Osher, "The split Bregman method for L1-regularized problems," *SIAM J. Imaging Sci.*, 2(2):323–343, 2009. DOI: 10.1137/080725891
11. S. J. Wright, R. D. Nowak, M. A. T. Figueiredo, "Sparse reconstruction by separable approximation," *IEEE TSP*, 57(7):2479–2493, 2009. DOI: 10.1109/TSP.2009.2016892
12. M. A. T. Figueiredo, R. D. Nowak, S. J. Wright, "Gradient projection for sparse reconstruction: Application to compressed sensing and other inverse problems," *IEEE JSTSP*, 1(4):586–597, 2007. DOI: 10.1109/JSTSP.2007.910281
**压缩感知与贪心/消息传递**
13. D. L. Donoho, "Compressed sensing," *IEEE Trans. Inf. Theory*, 52(4):1289–1306, 2006. DOI: 10.1109/TIT.2006.871582
14. E. J. Candès, J. Romberg, T. Tao, "Robust uncertainty principles: exact signal reconstruction from highly incomplete frequency information," *IEEE Trans. Inf. Theory*, 52(2):489–509, 2006. DOI: 10.1109/TIT.2005.862083
15. S. G. Mallat, Z. Zhang, "Matching pursuits with time-frequency dictionaries," *IEEE TSP*, 41(12):3397–3415, 1993. DOI: 10.1109/78.258082
16. J. A. Tropp, A. C. Gilbert, "Signal recovery from random measurements via orthogonal matching pursuit," *IEEE Trans. Inf. Theory*, 53(12):4655–4666, 2007. DOI: 10.1109/TIT.2007.909108
17. D. Needell, J. A. Tropp, "CoSaMP: Iterative signal recovery from incomplete and inaccurate samples," *Appl. Comput. Harmon. Anal.*, 26(3):301–321, 2009. DOI: 10.1016/j.acha.2008.07.002
18. W. Dai, O. Milenković, "Subspace pursuit for compressive sensing signal reconstruction," *IEEE Trans. Inf. Theory*, 55(5):2230–2249, 2009. DOI: 10.1109/TIT.2009.2016006
19. T. Blumensath, M. E. Davies, "Iterative hard thresholding for compressed sensing," *Appl. Comput. Harmon. Anal.*, 27(3):265–274, 2009. DOI: 10.1016/j.acha.2009.04.002
20. D. L. Donoho, A. Maleki, A. Montanari, "Message-passing algorithms for compressed sensing," *PNAS*, 106(45):18914–18919, 2009. DOI: 10.1073/pnas.0909892106
21. S. Sun, P. Babu, D. P. Palomar, "Majorization-minimization algorithms in signal processing, communications, and machine learning," *IEEE TSP*, 65(3):794–816, 2017. DOI: 10.1109/TSP.2016.2601299

**非凸稀疏与重加权**
22. I. F. Gorodnitsky, B. D. Rao, "Sparse signal reconstruction from limited data using FOCUSS: A re-weighted minimum norm algorithm," *IEEE TSP*, 45(3):600–616, 1997. DOI: 10.1109/78.558475
23. S. F. Cotter, B. D. Rao, K. Engan, K. Kreutz-Delgado, "Sparse solutions to linear inverse problems with multiple measurement vectors," *IEEE TSP*, 53(7):2477–2488, 2005. DOI: 10.1109/TSP.2005.849172
24. E. J. Candès, M. B. Wakin, S. P. Boyd, "Enhancing sparsity by reweighted ℓ1 minimization," *J. Fourier Anal. Appl.*, 14(5–6):877–905, 2008. DOI: 10.1007/s00041-008-9035-z
25. D. P. Wipf, S. S. Nagarajan, "Iterative reweighted ℓ1 and ℓ2 methods for finding sparse solutions," *IEEE JSTSP*, 4(2):317–329, 2010. DOI: 10.1109/JSTSP.2010.2042413
26. J. Fan, R. Li, "Variable selection via nonconcave penalized likelihood and its oracle properties," *JASA*, 96(456):1348–1360, 2001. DOI: 10.1198/016214501753382273
27. C.-H. Zhang, "Nearly unbiased variable selection under minimax concave penalty," *Ann. Stat.*, 38(2):894–942, 2010. DOI: 10.1214/09-AOS729
28. M. M. Hyder, K. Mahata, "Direction-of-arrival estimation using a mixed ℓ2,0 norm approximation," *IEEE TSP*, 58(9):4646–4655, 2010. DOI: 10.1109/TSP.2010.2050477

**贝叶斯 / SBL**
29. M. E. Tipping, "Sparse Bayesian learning and the relevance vector machine," *JMLR*, 1:211–224, 2001. https://www.jmlr.org/papers/v1/tipping01a.html
30. D. P. Wipf, B. D. Rao, "Sparse Bayesian learning for basis selection," *IEEE TSP*, 52(8):2153–2164, 2004. DOI: 10.1109/TSP.2004.831016
31. P. Gerstoft, C. F. Mecklenbräuker, A. Xenaki, S. Nannuru, "Multisnapshot sparse Bayesian learning for DOA," *IEEE SPL*, 23(10):1469–1473, 2016. DOI: 10.1109/LSP.2016.2598550
32. Z. Yang, L. Xie, C. Zhang, "Off-grid direction of arrival estimation using sparse Bayesian inference," *IEEE TSP*, 61(1):38–43, 2013. DOI: 10.1109/TSP.2012.2222378
33. S. Nannuru, K. L. Gemba, P. Gerstoft, W. S. Hodgkiss, C. F. Mecklenbräuker, "Sparse Bayesian learning with multiple dictionaries," *Signal Processing*, 159:159–170, 2019. DOI: 10.1016/j.sigpro.2019.02.003

**协方差拟合 / 迭代自适应（DOA）**
34. J. Yin, T. Chen, "Direction-of-arrival estimation using a sparse representation of array covariance vectors," *IEEE TSP*, 59(9):4489–4493, 2011. DOI: 10.1109/TSP.2011.2158425
35. P. Stoica, P. Babu, J. Li, "SPICE: A sparse covariance-based estimation method for array processing," *IEEE TSP*, 59(2):629–638, 2011. DOI: 10.1109/TSP.2010.2090525
36. P. Stoica, P. Babu, "SPICE and LIKES: Two hyperparameter-free methods for sparse-parameter estimation," *Signal Processing*, 92(7):1580–1590, 2012. DOI: 10.1016/j.sigpro.2011.11.010
37. T. Yardibi, J. Li, P. Stoica, M. Xue, A. B. Baggeroer, "Source localization and sensing: A nonparametric iterative adaptive approach based on weighted least squares," *IEEE TAES*, 46(1):425–443, 2010. DOI: 10.1109/TAES.2010.5417172
38. X. Tan, W. Roberts, J. Li, P. Stoica, "Sparse learning via iterative minimization with application to MIMO radar imaging," *IEEE TSP*, 59(3):1088–1101, 2011. DOI: 10.1109/TSP.2010.2096218
39. I. Ziskind, M. Wax, "Maximum likelihood localization of multiple sources by alternating projection," *IEEE Trans. ASSP*, 36(10):1553–1560, 1988. DOI: 10.1109/29.7543
40. J. Li, P. Stoica, "Efficient mixed-spectrum estimation with applications to target feature extraction," *IEEE TSP*, 44(2):281–295, 1996. DOI: 10.1109/78.485924

**网格无关 / 连续域**
41. G. Tang, B. N. Bhaskar, P. Shah, B. Recht, "Compressed sensing off the grid," *IEEE Trans. Inf. Theory*, 59(11):7465–7490, 2013. DOI: 10.1109/TIT.2013.2277451
42. B. N. Bhaskar, G. Tang, B. Recht, "Atomic norm denoising with applications to line spectral estimation," *IEEE TSP*, 61(23):5987–5999, 2013. DOI: 10.1109/TSP.2013.2273443
43. E. J. Candès, C. Fernandez-Granda, "Towards a mathematical theory of super-resolution," *Comm. Pure Appl. Math.*, 67(6):906–956, 2014. DOI: 10.1002/cpa.21455
44. Z. Yang, L. Xie, "On gridless sparse methods for line spectral estimation from complete and incomplete data," *IEEE TSP*, 63(12):3139–3153, 2015. DOI: 10.1109/TSP.2015.2420541
45. Z. Yang, L. Xie, "Enhancing sparsity and resolution via reweighted atomic norm minimization," *IEEE TSP*, 64(4):995–1006, 2016. DOI: 10.1109/TSP.2015.2493987
46. Z. Yang, L. Xie, P. Stoica, "Vandermonde decomposition of multilevel Toeplitz matrices with application to multidimensional super-resolution," *IEEE Trans. Inf. Theory*, 62(6):3685–3701, 2016. DOI: 10.1109/TIT.2016.2553041
47. B. Mamandipoor, D. Ramasamy, U. Madhow, "Newtonized orthogonal matching pursuit: Frequency estimation over the continuum," *IEEE TSP*, 64(19):5066–5081, 2016. DOI: 10.1109/TSP.2016.2580523
48. Z. Yang, J. Li, P. Stoica, L. Xie, "Sparse methods for direction-of-arrival estimation," in *Academic Press Library in Signal Processing*, vol. 7, pp. 509–581, 2018. DOI: 10.1016/B978-0-12-811887-0.00011-0

**深度学习 / 学习型求解**
49. K. Gregor, Y. LeCun, "Learning fast approximations of sparse coding," *ICML*, 2010.
50. Y. Yang, J. Sun, H. Li, Z. Xu, "ADMM-Net: A deep learning approach for compressive sensing MRI," arXiv:1705.06869, 2017. DOI: 10.48550/arXiv.1705.06869
51. J. Zhang, B. Ghanem, "ISTA-Net: Interpretable optimization-inspired deep network for image compressive sensing," *CVPR*, 2018, pp. 1828–1837. DOI: 10.1109/CVPR.2018.00196
52. A. M. Elbir, "DeepMUSIC: Multiple signal classification via deep learning," *IEEE Sensors Letters*, 4(4):1–4, 2020. DOI: 10.1109/LSENS.2020.2980384
53. D. H. Shmuel, J. P. Merkofer, G. Revach, R. J. G. van Sloun, N. Shlezinger, "SubspaceNet: Deep learning-aided subspace methods for DoA estimation," *IEEE TVT*, 74(3):4962–4976, 2024. DOI: 10.1109/TVT.2024.3496119
54. S. V. Venkatakrishnan, C. A. Bouman, B. Wohlberg, "Plug-and-play priors for model based reconstruction," *IEEE GlobalSIP*, 2013, pp. 945–948. DOI: 10.1109/GlobalSIP.2013.6737048
55. Y. Romano, M. Elad, P. Milanfar, "The little engine that could: Regularization by denoising (RED)," *SIAM J. Imaging Sci.*, 10(4):1804–1844, 2017. DOI: 10.1137/16M1102884
56. G. Ongie, A. Jalal, C. A. Metzler, R. G. Baraniuk, A. G. Dimakis, R. Willett, "Deep learning techniques for inverse problems in imaging," *IEEE JSAIT*, 1(1):39–56, 2020. DOI: 10.1109/JSAIT.2020.2991563

**其他稀疏成像应用**
57. M. Lustig, D. Donoho, J. M. Pauly, "Sparse MRI: The application of compressed sensing for rapid MR imaging," *Magn. Reson. Med.*, 58(6):1182–1195, 2007. DOI: 10.1002/mrm.21391
58. E. Y. Sidky, X. Pan, "Image reconstruction in circular cone-beam computed tomography by constrained, total-variation minimization," *Phys. Med. Biol.*, 53(17):4777–4807, 2008. DOI: 10.1088/0031-9155/53/17/021
59. J. Provost, F. Lesage, "The application of compressed sensing for photo-acoustic tomography," *IEEE TMI*, 28(4):585–594, 2009. DOI: 10.1109/TMI.2008.2007825
60. L. C. Potter, E. Ertin, J. T. Parker, M. Çetin, "Sparsity and compressed sensing in radar imaging," *Proc. IEEE*, 98(6):1006–1020, 2010. DOI: 10.1109/JPROC.2009.2037526

## 12. 调研记录

- **日期**：2027-01-01。
- **渠道**：OpenAlex API（`api.openalex.org`，按标题/关键词检索并读取摘要、作者、卷期、DOI）；`Echolaris/L1_SVD` 项目的 `paper.md`、`docs/survey.md`；Crossref 与 Semantic Scholar API 尝试访问时遇到 429/504 限流，未作为主要依据。
- **检索式**（代表）：`title.search` 精确标题检索约 50 条（如 "sparse Bayesian learning direction of arrival"、"atomic norm direction of arrival"、"SPICE covariance fitting"、"iterative adaptive approach"、"FOCUSS source localization"、"off-grid direction of arrival"、"Newtonized orthogonal matching pursuit"、"reweighted l1"、"DeepMUSIC"、"SubspaceNet"、"sparse MRI"、"radar imaging compressed sensing" 等）；另用 `search` 补查 "mixed l2,0 norm"、"gridless sparse methods"、"SBL multiple dictionaries"、"SCAD/MCP" 等。
- **规模**：初筛约 60 篇，核对摘要约 15 篇（SPICE、LIKES、IAA、SLIM、多快拍 SBL、离网格 SBL、ANM、gridless SPICE、重加权 ANM、NOMP、DeepMUSIC、SubspaceNet、FOCUSS、M-FOCUSS、Yin-Chen 等），重点比较 6 类方法（凸松弛、非凸重加权、SBL、协方差拟合/迭代自适应、无网格/连续域、深度学习）。
- **范围与限制**：以阵列 DOA/稀疏源定位为主；其他成像领域仅列代表性方法；未逐篇精读全部全文，经典算法性质以原文摘要与通用公式描述为准；未系统覆盖 2025–2027 年最新论文和中文文献。
- **停止理由**：主要求解族（凸松弛/内点/一阶/贪心、非凸/重加权、SBL、协方差拟合/迭代自适应、无网格、深度学习）均有奠基与近期代表，连续多轮检索未出现需要新增的独立类别，达到调研停止条件。
- **允许表述**：可作为“稀疏成像/稀疏 DOA 求解方法调研”使用；不称“穷尽”或“最新综述”；具体方法性质以原文为准。
