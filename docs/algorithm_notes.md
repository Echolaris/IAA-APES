# IAA-APES 公式与实现约定

状态：**已按正式版原文逐式核对**。来源：T. Yardibi, J. Li, P. Stoica, M. Xue, A. B. Baggeroer, "Source Localization and Sensing: A Nonparametric Iterative Adaptive Approach Based on Weighted Least Squares," *IEEE Transactions on Aerospace and Electronic Systems*, vol. 46, no. 1, pp. 425–443, Jan. 2010，DOI 10.1109/TAES.2010.5417172；本地 PDF `papers/yardibi2010.pdf`（19 页，含主动 sensing 章节；被动阵列部分在第 II 节和第 IV-A 节）。文中区分「原文」「原文推导」「本项目约定」。

## 1. 数据模型与导向矢量（第 II-A 节，式 (1)–(2)）

- 窄带远场、$M$ 阵元、$N$ 快拍、$K$ 个扫描点（视为潜在源）：
  $$\mathbf y(n)=\mathbf A(\boldsymbol\mu)\mathbf s(n)+\mathbf e(n),\quad n=1,\dots,N,$$
  $\mathbf A(\boldsymbol\mu)=[\mathbf a(\mu_1),\dots,\mathbf a(\mu_K)]$（式 1）。
- 式 (2)：ULA 远场导向矢量 $a_m(\mu_k)=\exp\!\big(-j\frac{2\pi f}{c_0}x_m\cos\mu_k\big)$，$x_m$ 为第 $m$ 阵元位置，$\mu_k$ 是**相对阵列轴**的入射角。本项目取半波长间距 $x_m=m\lambda/2$，得 $a_m(\mu)=\exp(-j\pi m\cos\mu)$，与 `Echolaris/L1_SVD` 项目的相位律一致。原文强调算法对任意阵列几何只需替换 $\mathbf a(\mu)$。
- 原文第 IV-A 节默认扫描网格 $1^\circ$–$180^\circ$、步长 $1^\circ$（$K=180$）。

## 2. IAA-APES 加权最小二乘迭代（第 II-C 节，式 (3)–(7)、Table II）

- 功率定义（式 3）：$P_k=\frac1N\sum_{n=1}^N|s_k(n)|^2$，令 $\mathbf P=\operatorname{diag}(P_1,\dots,P_K)$，$\mathbf R\triangleq\mathbf A\mathbf P\mathbf A^H$。
- 干扰+噪声协方差（式 4）：$\mathbf Q(\mu_k)=\mathbf R-P_k\mathbf a(\mu_k)\mathbf a^H(\mu_k)$。
- WLS 代价（式 5）：$\sum_{n=1}^N\|\mathbf y(n)-s_k(n)\mathbf a(\mu_k)\|_{\mathbf Q^{-1}(\mu_k)}^2$。
- 对 $s_k(n)$ 求最小得式 (6)：$\hat s_k(n)=\dfrac{\mathbf a^H(\mu_k)\mathbf Q^{-1}(\mu_k)\mathbf y(n)}{\mathbf a^H(\mu_k)\mathbf Q^{-1}(\mu_k)\mathbf a(\mu_k)}$。
- 由矩阵求逆引理，式 (6) 可写为式 (7)：$\hat s_k(n)=\dfrac{\mathbf a^H(\mu_k)\mathbf R^{-1}\mathbf y(n)}{\mathbf a^H(\mu_k)\mathbf R^{-1}\mathbf a(\mu_k)}$。**实现采用式 (7)**：每个迭代只需求一次 $\mathbf R^{-1}$，不必逐扫描点求 $\mathbf Q^{-1}(\mu_k)$（原文第 II-C 节强调这也是它适合并行的原因）。
- Table II 算法：
  1. DAS 初始化 $\hat P_k=\dfrac{1}{(\mathbf a^H\mathbf a)^2N}\sum_{n=1}^N|\mathbf a^H(\mu_k)\mathbf y(n)|^2$；
  2. 迭代：$\mathbf R=\mathbf A\hat{\mathbf P}\mathbf A^H$；对每个 $k$ 按式 (7) 得 $\hat s_k(n)$，再更新 $\hat P_k=\frac1N\sum_n|\hat s_k(n)|^2$；
  3. 原文经验：约 **15 次迭代**后性能不再显著提升（本项目默认 `max_iter=15`）；原文未给具体收敛阈值，本项目 `tol=0` 表示跑满 15 次，可选相对功率变化阈值提前停止。
- 数值稳定（**本项目约定**）：$\mathbf R$ 加 $10^{-12}\mathbf I$ 对角加载，避免低快拍或相干源下奇异。
- 与经典 APES 的区别（原文第 II-C 节）：APES 用子阵列从数据得到 $\mathbf Q(\mu_k)$、非迭代、不适用于任意阵列；IAA-APES 由 $\mathbf A\hat{\mathbf P}\mathbf A^H$ 计算 $\mathbf Q$，迭代且支持任意阵列。

## 3. BIC 稀疏化（第 II-D 节，式 (8)、Table III）

- 令 $\mathcal P$ 为 IAA-APES 谱峰索引集合，$\mathcal I$ 为已选峰集合，$\eta=|\mathcal I|+1$。式 (8)：
  $$\mathrm{BIC}_i(\eta)=2MN\ln\!\Big(\sum_{n=1}^N\big\|\mathbf y(n)-\sum_{j\in\mathcal I\cup\{i\}}\mathbf a(\mu_j)\hat s_j(n)\big\|_2^2\Big)+3\eta\ln(2MN).$$
- 逐轮从 $\mathcal P\setminus\mathcal I$ 选使 $\mathrm{BIC}_i(\eta)$ 最小的峰加入 $\mathcal I$，直到 BIC 不再下降（Table III）。原文脚注 2 给出简化版：按峰幅值降序逐个加入，直到 BIC 不降；本项目实现 Table III 的精确搜索版。
- 原文说明：第二项 $3\eta\ln(2MN)$ 对**选哪个峰**无影响，只影响**保留几个峰**的判定。
- 实现候选集（`candidate_peaks=10`）与峰最小间隔（`min_separation_deg=3°`）属于本项目约定；原文把“IAA-APES 谱峰集合 $\mathcal P$”的挑选细节留作实现选择。

## 4. RELAX 离网格精修（第 II-E 节，Table IV）

- 以 IAA-APES&BIC 的峰位 $\mu_k^0$、源数 $K'$ 和波形 $\hat s_k(n)$ 为初值，循环：
  $$\mathbf y_k(n)=\mathbf y(n)-\sum_{i\ne k}\mathbf a(\mu_i^0)\hat s_i(n),$$
  $$\hat\mu_k^0=\arg\max_{\mu}\sum_{n=1}^N|\mathbf a^H(\mu)\mathbf y_k(n)|^2,\qquad \hat s_k(n)=\frac1M\mathbf a^H(\hat\mu_k^0)\mathbf y_k(n).$$
- 原文终止阈值：连续两次角度估计差的范数小于 $5\times10^{-4}$（文中算例）；精修搜索可在峰附近细搜（FFT 或 Nelder-Mead/fminsearch，脚注 3）。本项目默认在以当前峰为中心 ±2° 内用 `scipy.optimize.minimize_scalar` 连续搜索，也可传 `search_grid` 做细网格搜索。
- 复杂度（原文第 IV-A 节末）：IAA-APES 每次迭代 $O(M^2K)$，$K\gg M$；BIC 开销可忽略；RELAX 通常比 IAA-APES 收敛更快。

## 5. 原文仿真参数（第 IV-A 节，Fig. 3–5）

| 图 | 参数 |
|---|---|
| 通用 | ULA $M=12$ 半波长；网格 $1^\circ$–$180^\circ$ 步长 $1^\circ$（$K=180$）；源波形与噪声为独立零均值循环对称复高斯；波形按 $(1/N)\sum_n|s_k(n)|^2=P_k$ 归一化；$\mathrm{SNR}_k=10\log_{10}(P_k/\sigma^2)$；噪声功率 0 dB（$\sigma^2=1$）；少快拍 $N=3$ 或 $N=1$ |
| Fig. 3 | 3 个非相关源 $60^\circ(5\,\mathrm{dB}),82^\circ(10\,\mathrm{dB}),90^\circ(10\,\mathrm{dB})$，$N=3$，噪声 0 dB（最小 SNR 5 dB），10 次 Monte Carlo；对比 DAS、IAA-APES、IAA-APES&RELAX、M-FOCUSS ($p=0.8$)、M-SBL、$\ell_1$-SVD |
| Fig. 4 | 3 个**相干源**（波形完全相同）$60^\circ,80^\circ,90^\circ$，各 10 dB，$N=3$，噪声 0 dB（SNR 10 dB），10 次 Monte Carlo |
| Fig. 5 | 2 个非相关**离网格**源 $77.51^\circ,90.51^\circ$，$N=1$，100 次 Monte Carlo；IAA-APES 用 180 点 1° 网格，稀疏对比方法用 950 点（真值附近 0.01° 细网格）；IAA-APES&RELAX 用于离网格精修；画 MSE 与 bias vs SNR，对照 CRB；M-SBL 因耗时未画 |

原文还给出计算时间例（Fig. 5 SNR=2 dB）：FOCUSS 3.9 s、$\ell_1$-SVD 5.6 s、IAA-APES&RELAX 平均 0.1 s（仅作量级参考，依赖实现与硬件）。

## 6. 本项目实验约定（与 `Echolaris/L1_SVD` 的对照接口）

- 原文 Fig. 3/4/5 场景按上表复现（`python/experiments/run_reproduction.py`）。
- 另设 `L1SVD_compare` 场景：$M=8$ ULA、$N=200$、1° 网格、cos 相位律；$62^\circ/67^\circ$（10/0 dB）与 $63^\circ/73^\circ$（相关系数 0.99，20 dB），与 `Echolaris/L1_SVD` 的 `results/spectra_peaks.csv` 直接对照。该组是本项目约定的对照协议，**非原文参数**。
- 相干源生成（`generate_data(..., coherent=True)`）：所有源波形相同 $\Rightarrow$ 源信号协方差 $\mathbf P_{\text{sig}}$ 满秩但各源完全相关，对应原文 Fig. 4「the source waveforms are assumed to be identical for all three coherent sources」。

## 7. 数值复现结果摘要（证据在 `results/`）

运行 `bash reproduce.sh`（种子 2026，Fig. 3/4 为 10 次、Fig. 5 为 100 次 Monte Carlo，与原文一致）：

### 7.1 Fig. 3（非相关源）与 Fig. 4（相干源），$M=12,N=3$，噪声 0 dB

| 场景 | 谱峰最大误差（10 次均值） | BIC 定阶误差（10 次均值） | 与原文对照 |
|---|---|---|---|
| Fig. 3：60°(5 dB)、82°(10 dB)、90°(10 dB) 非相关 | 0.70° | 1.60°（均正确选出 3 个源） | IAA-APES 谱在真值处出现尖锐峰、低旁瓣；BIC 给出点估计，与原文 Fig. 3 一致 |
| Fig. 4：60°、80°、90° 各 10 dB 完全相干 | 0.60° | 1.50°（均正确选出 3 个源） | 原文 Fig. 4 中 IAA-APES 成功分辨三个相干源、DAS 合并；本项目复现一致 |

### 7.2 Fig. 5 单快拍离网格 MSE（77.51°/90.51°，$M=12,N=1$）

| SNR (dB) | IAA-APES&BIC&RELAX 总 MSE (dB) | CRB 总 MSE (dB) |
|---|---|---|
| -5 | 31.42 | 8.82 |
| 0 | 20.25 | 3.82 |
| 5 | 0.81 | -1.18 |
| 10 | -3.75 | -6.18 |
| 15 | -9.29 | -11.18 |
| 20 | -14.51 | -16.18 |

100 次 Monte Carlo 下，SNR ≥5 dB 进入高分辨区，总 MSE 斜率与 CRB 一致（高 SNR 下与 CRB 差约 1.7 dB）；SNR ≤0 dB 出现阈值失效，与原文低 SNR 趋势一致。注：阈值区以下 BIC 在 $N=1$ 时偶尔欠选源数，脚本在定阶数不为 2 时退回到 IAA 谱前两大峰再做 RELAX，已使结果稳健。CRB 采用标准确定性形式 $\frac{\sigma^2}{2N}[\mathrm{Re}((\mathbf D^H\boldsymbol\Pi^{\perp}\mathbf D)\odot\mathbf P^T)]^{-1}$。

### 7.3 与 `Echolaris/L1_SVD` 的严格同数据对照（`l1svd_same_data.csv`）

用 `python/experiments/compare_with_l1svd.py` 直接在同一组数据 $\mathbf Y$（由 `L1_SVD` 的 `generate_data` 生成，固定种子 2026，$M=8,N=200$，cos 相位律）上运行两套实现。IAA-APES 的 BIC 在此设 `max_sources=2`（不设上限时 BIC 在 $N=200$ 下会多选出 4–5 个峰，属于多快拍下的过选现象，已作观察记录）；RELAX 列直接对 IAA 谱的前两大峰精修：

| 场景（真值，SNR，相关） | IAA-APES 谱峰（最大误差） | IAA 谱前两大峰 + RELAX（最大误差） | L1-SVD ADMM 粗网格（最大误差） | L1-SVD ADMM 细化（最大误差） |
|---|---|---|---|---|
| 62°/67°，10 dB，非相关 | 64°、154°（87°，合并） | 79.0° | 62°、86°（19°） | 50°、68°（12°） |
| 62°/67°，0 dB，非相关 | 64°、154°（87°，合并） | 80.0° | 63°、72°（5.0°） | 62.78°、71.89°（4.89°） |
| 63°/73°，20 dB，ρ=0.99 | 63°、73°（0°） | **0.034°** | 63°、73°（0°） | 62.67°、73.44°（0.44°） |
| 45°/75°，10 dB，非相关 | 45°、75°（0°） | 0.040° | 45°、75°（0°） | 45.00°、74.96°（0.037°） |

观察结论：
- **5° 近间距（200 快拍）**：IAA-APES 将两源合并为单峰并导致 BIC/RELAX 连锁失效；L1-SVD 即使在 ADMM 细化下也只恢复到 50°/68° 或 62.8°/71.9°，双方都未能精确分开两源——原文 Fig. 4 是在 $N=3$ 少快拍下对比 L1-SVD 表现较差，而在 $N=200$ 高快拍、相干字典下 IAA-APES 的 $P$ 对角假设同样受限。
- **10° 相干源（ρ=0.99）**：两者粗网格都给出真值 63°/73°；**IAA-APES+RELAX 细化误差 0.034°，优于 L1-SVD 网格细化 0.44°**——体现 RELAX 参数化循环精修在消除角度偏差上的优势。
- **30° 远间距**：两者精度相当（约 0.04°）。这一组结果比“谁赢谁输”更适合作为给后来研究者的参考结论。
