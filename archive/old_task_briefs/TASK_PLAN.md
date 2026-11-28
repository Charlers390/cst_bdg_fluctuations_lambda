# 课题详细任务计划书

## 一、 课题基本信息

- **课题名称**：BDG 作用量的相对涨落是否有连续极限，以及抹平尺度 $\ell_k$ 是否摧毁 Everpresent $\Lambda$
- **工作目录**：`D:/cst_bdg_fluctuations_lambda`
- **核心基准文献**：
  1. H. Moradi, Y. K. Yazdi & M. Zilhão, *Fluctuations and Correlations in Causal Set Theory*, Class. Quantum Grav. **42** (2025) 045017 [`arXiv:2407.03395`]（简称 **MYZ**）
  2. D. M. T. Benincasa & F. Dowker, *The Scalar Curvature of a Causal Set*, Phys. Rev. Lett. **104** (2010) 181301 [`arXiv:1001.2725`]
  3. F. Dowker & L. Glaser, *Causal set d'Alembertians for various dimensions*, Class. Quantum Grav. **30** (2013) 195016 [`arXiv:1305.2588`]
  4. R. D. Sorkin, *Does locality fail at intermediate length-scales*, [`gr-qc/0703099`]
  5. S. Das, A. Nasiri & Y. K. Yazdi, *Aspects of Everpresent $\Lambda$ (Part I & II)*, JCAP **10** (2023) 047 [`arXiv:2304.03819`] & JCAP **10** (2024) 076 [`arXiv:2307.13743`]
  6. 竞争对标参考：C. Echeverría-Arrondo (2026-10), *Boost-range scaling of the fluctuations of the Benincasa–Dowker action and its consequences for Everpresent $\Lambda$* [`Zenodo:10.5281/zenodo.23413234`]

---

## 二、 核心科学问题与立项逻辑

因果集理论（Causal Set Theory, CST）的动力学纲领与唯象宇宙学之间长期存在一条未被严格检验的逻辑断层：

1. **动力学端（BDG 作用量与非局域抹平尺度 $\ell_k$）**：
   离散引力作用量 $S_{\text{BDG}}$ 的集平均 $\langle S \rangle$ 在 $\rho \to \infty$ 时收敛于爱因斯坦-希尔伯特作用量（外加边界项），但路径积分（或单因果集经典极限）要求单次实现的**相对涨落** $\sigma_S / \langle S \rangle \to 0$。局域 BDG 算符（$\ell_k = \ell$）因涨落发散迫使理论引入中间非局域抹平尺度 $\ell_k \gg \ell$（参数 $\epsilon = (\ell/\ell_k)^d$）。
2. **唯象宇宙学端（Everpresent $\Lambda$）**：
   Everpresent $\Lambda$ 模型的核心成就是利用因果集元素总数 $N$ 的泊松涨落导出宇宙学常数涨落 $\delta \Lambda \propto 1/\sqrt{V} \propto N^{-1/2} \sim H^2(t)$，从而在不做精细调节的前提下使 $\Omega_\Lambda \sim O(1)$ 在宇宙演化史上常驻。MYZ (`2407.03395`) 提出猜想：BDG 作用量本身的涨落 $\Delta S$ 是否正是 Everpresent $\Lambda$ 的微观动力学起源？
3. **本课题的三大判决性目标**：
   - **阶段一（解析攻坚）**：基于 `2407.03395` 的 $J^1 \sim J^6$ 关联分解，严格解析定出局域与抹平 BDG 作用量在 $d=2, 4$ 维下的方差 $\sigma_S^2(\rho, \ell_k)$ 与相对涨落 $\sigma_S / \langle S \rangle$ 的 $\rho$ 渐近依赖（不仅算出同对项 $J^1$，还要从积分解析证明共端点项 $J^2, J^3, J^4$ 的快度相消与重叠项 $J^6_{\text{c}}$ 的共线相空间约束，补齐同行近期工作仅靠数值外推的短板）；
   - **阶段二（高效数值验证）**：结合行列和无偏估计器（Row/Column-sum Estimators）、Mecke 精确积分及固有时间截断稀疏洒点算法（Early-stopping Lightcone Grid），在无需超算的条件下完成跨越多个数量级的数值验证；
   - **阶段三（Everpresent $\Lambda$ 存亡判据与 No-Go 定理）**：将抹平尺度 $\ell_k$ 引入 $\Lambda$ 涨落计算，全面检验 $1/\sqrt{N}$ 标度与振幅自然性是否存活，给出 $(\rho, \ell_k)$ 双极限下的完整相图与严格 No-Go 定理。

---

## 三、 分阶段可执行任务分解（Work Breakdown Structure）

### 第一阶段（Step 1）：基于 `2407.03395` 的解析推导与渐近标度定阶

#### 任务 1.1：作用量归一化字典与均值 $\langle S \rangle$ 渐近展开复核
- **工作内容**：
  - 统一无量纲组合作用量 $\tilde{S}^{(d)} = a_N N + \sum_{y \prec x} f_\epsilon(n(y,x))$ 与物理作用量 $S_{\text{phys}}^{(d)} = \kappa_d (\ell/\ell_p)^{d-2} \tilde{S}^{(d)}$ 的转换字典，证明 $\sigma_S / \langle S \rangle$ 与全局耦合系数无关。
  - 推导 $d=2, 4$ 维因果菱形与过去光锥中单区间丰度 $\mathcal{L}_k = \langle N_k \rangle$ 的双曲快度积分，验证洛伦兹 boost 体积因子 $G = \int_{\mathcal{M}} \mathrm{d}V_x \int_{S^{d-2}} \mathrm{d}\Omega\, \ell_{\text{null}}(x,\hat{\boldsymbol{n}})^{d-2}$ 如何给出 $\langle N_k \rangle \propto (\rho V)^{2-2/d} \Gamma(k+2/d)/k!$。
  - 验证 BDG 交错系数恒等式 $\sum_k a_k \Gamma(k+2/d)/k! = 0$ 如何消去 $(\rho V)^{2-2/d}$ 领头阶，使 $\langle \tilde{S} \rangle \propto (\rho V)^{1-2/d}$。
- **交付物**：`docs/step1_analytic_derivation.md` 第 1–2 节；符号验证脚本 `scripts/verify_bdg_identities.py`。

#### 任务 1.2：同对项 $J^1$ 与点-对协方差 $\mathrm{Cov}(N,F)$ 的精确解析渐近
- **工作内容**：
  - 解析推导 $J^1 = \langle \sum_{y \prec x} f_\epsilon(n)^2 \rangle$：证明因 $f_\epsilon(n)^2 \ge 0$ 无交错相消，在 $d=4$ 下 $J^1 \propto (\rho V)^{3/2}$，$d=2$ 下 $J^1 \propto \rho V \ln(\rho V)$。
  - 利用 Mecke 微分恒等式 $\mathrm{Cov}(N, F) = \rho \frac{\mathrm{d}\langle F \rangle}{\mathrm{d}\rho}$（对应 MYZ 中 $\mathcal{M}_{-1,j}$），严格证明 $\mathrm{Cov}(N, F) = O(\rho V)$，在 $d \ge 2$ 时恒为 $J^1$ 的次领头项。
  - 推导强抹平极限 $\epsilon = (\ell/\ell_k)^d \to 0$ 下欧拉-麦克劳林积分渐近，证明 $\sum_{n=0}^\infty f_\epsilon(n)^2 \frac{\Gamma(n+2/d)}{n!} = C_d \epsilon^{2+2/d} + O(\epsilon^{3+2/d})$（4D 下为 $4.112\,\epsilon^{5/2}$，2D 下为 $\epsilon^3$）。
- **交付物**：`docs/step1_analytic_derivation.md` 第 3 节；`src/analytic_kernels.py`。

#### 任务 1.3：交叉关联项 $J^2, J^3, J^4, J^6_{\text{c}}$ 的渐近阶严格证明（核心创新点）
- **工作内容**：
  - **1+1D 闵氏菱形精确解**：利用光锥坐标 $(u,v)$ 对 MYZ 的 $\mathcal{D}_2, \mathcal{D}_3, \mathcal{D}_4, \mathcal{D}_6$ 区域拆分进行解析积分，严格抽出 $\rho V \ln(\rho V)$ 阶的完整解析系数 $b_{\text{total}} = b_{J^1} + b_{J^2} + b_{J^3} + 2b_{J^4} + b_{J^6_c}$，从数学上排除各关联项完全抵消 $J^1$ 的可能性。
  - **3+1D 快度相消与共线约束定理**：在双曲坐标 $(\tau_1, \chi_1, \hat{\boldsymbol{n}}_1; \tau_2, \chi_2, \hat{\boldsymbol{n}}_2)$ 下，证明：
    1. 当 $\hat{\boldsymbol{n}}_1 \neq \hat{\boldsymbol{n}}_2$（非共线）时，$J^2, J^3, J^4$ 的快度领头项因各自包含独立分支上的 $\sum_k a_k \Gamma(k+1/2)/k! = 0$ 而相消；
    2. 仅当立体角夹角 $\theta_{12} \lesssim \tau / L \sim e^{-\chi}$ 时重叠关联 $\zeta\text{-}\zeta$ 与 $\zeta\text{-}\chi$ 破坏相消，此时立体角测度 $\sin\theta_{12}\mathrm{d}\theta_{12} \sim e^{-2\chi}$ 恰好抵消第二个快度因子 $e^{2\chi}$，从而严格证明 $J^2, J^3, J^4, J^6_{\text{c}} = O((\rho V)^{3/2})$。
- **交付物**：`docs/step1_analytic_derivation.md` 第 4–5 节；`tests/test_step1_asymptotics.py`。

---

### 第二阶段（Step 2）：多尺度数值验证（无需超算的高效算法实现）

#### 任务 2.1：确定性高精度积分引擎（覆盖 $\rho V = 10^1 \sim 10^8$）
- **工作内容**：
  - 实现基于 Gauss-Legendre 求积的 Mecke 均值与 $J^1_\epsilon(\rho V)$、$\mathrm{Cov}(N, F_\epsilon)$ 精确计算模块，支持 2D/4D 闵氏因果菱形、截断过去光锥及平坦 FLRW 过去光锥（辐射主导 $\alpha=1$ 与物质主导 $\alpha=2$）。
  - 在单机数秒内输出 $\rho V \in [10^1, 10^8]$ 范围内的精确理论基准曲线及局部有效幂指数 $p_{\text{eff}}(\rho V) = \frac{1}{2}\frac{\mathrm{d}\ln J^1}{\mathrm{d}\ln(\rho V)}$。
- **交付物**：`src/mecke_integrator.py`、`scripts/run_exact_j1_scaling.py`。

#### 任务 2.2：行列和无偏分解器与中规模全矩阵洒点（$\rho V = 25 \sim 1.5 \times 10^4$）
- **工作内容**：
  - 实现位集（64-bit Bitset / Numba）加速的因果偏序矩阵与区间基数计算器。
  - 实现单洒点行列和无偏估计器（Row/Column-sum MYZ Decomposer）：在每次洒点上直接分解 $\hat{J}^1, \hat{J}^2, \hat{J}^3, \hat{J}^4, \hat{J}^6_{\text{c}}$，无需对高维 MYZ 积分做慢速蒙特卡洛。
  - 在 $\epsilon \in \{1.0, 0.5, 0.2, 0.1, 0.05\}$ 下测定关联余项比 $r(\rho V, \epsilon) = (\mathrm{Var}(F)-J^1)/J^1$，并用 Bootstrap 检验残余幂次 $|\delta|$ 的置信上限。
- **交付物**：`src/sprinkling_engine.py`、`src/myz_estimators.py`、`scripts/run_myz_decomposition.py`。

#### 任务 2.3：固有时间截断 + Early-Stopping 稀疏洒点算法（冲刺 $N = 10^5 \sim 10^6$）
- **工作内容**：
  - 针对局域 BDG 作用量仅依赖 $n(y,x) \le 3$（4D）或 $n(y,x) \le 2$（2D）的稀疏特性，构建光锥网格桶（Lightcone Spatial Hashing）与固有时间包围盒截断 $\tau_{yx} \le \tau_{\max}(\rho)$，配合内部点计数 Early-Stopping（满 4 即停）。
  - 突破传统 $O(N^3)$ 算法在 $N > 2\times 10^4$ 时的内存与算力墙，在单工作站上完成 $N = 10^5 \sim 10^6$ 量级的直接洒点验证，直接测定渐近区 $\sigma_S / \langle S \rangle \propto N^{1/4}$ 的发散行为。
- **交付物**：`src/sparse_bdg.py`、`scripts/run_large_n_sprinkling.py`、`figures/fig_large_n_scaling.pdf`。

---

### 第三阶段（Step 3）：引入抹平尺度 $\ell_k$ 对 Everpresent $\Lambda$ 的判决性检验

#### 任务 3.1：$\ell_k$ 引入后 $\delta \Lambda$ 的标度律、振幅相图与双难 No-Go 定理
- **工作内容**：
  - 建立 $(\rho, \ell_k)$ 双参数平面上的相对涨落 $\sigma_S / \langle S \rangle$ 与有效宇宙学常数涨落 $\delta \Lambda$ 的解析相图，严格划定三个区域：
    1. **区域 I（局域/弱抹平区 $\ell_k \sim \ell$）**：$\sigma_S / \langle S \rangle \propto N^{1/4} \to \infty$（动力学无连续极限），且 $\delta \Lambda / \Lambda_{\text{obs}} \sim 10^{62}$（宇宙学灾难）；
    2. **区域 II（宏观连续极限区 $\ell_k \gg \ell N^{1/20}$）**：$\sigma_S / \langle S \rangle \to 0$（单因果集恢复经典广义相对论极限），但 $(\ell/\ell_k)^5$ 因子将 $\delta \Lambda$ 彻底抹平为零（杀死 Everpresent $\Lambda$）；
    3. **区域 III（微调边界线 $\ell_k \approx 2.6 \times 10^{-23}\text{ m} \sim 10^{12}\ell_p$）**：强行匹配今天 $\delta \Lambda \sim \Lambda_{\text{obs}}$ 所需的精细调节线，不仅丧失自然性，且体积依赖仍锁定为 $\delta \Lambda \propto V^{-1/4} \neq V^{-1/2}$。
  - 补充检验“单点项有效自由度重标度效应”：证明若以 $\ell_k^4$ 作为粗粒化因果晶胞，$N_{\text{eff}} = V/\ell_k^4 = \epsilon N$ 同样破坏传统 Everpresent $\Lambda$ 的幅度关系。
- **交付物**：`docs/step3_lambda_nogo_theorem.md`、`src/lambda_phase_diagram.py`、`figures/fig_phase_diagram_lk.pdf`。

#### 任务 3.2：嵌套过去光锥的时间自关联函数与宇宙学演化检验
- **工作内容**：
  - 测量沿同一观测者世界线嵌套过去光锥 $V_1 < V_2 < \dots < V_m$ 上作用量涨落 $\Delta S(t)$ 的时间协方差矩阵 $\mathrm{Corr}(S_i, S_j) = (\mathrm{Var}\,S_i / \mathrm{Var}\,S_j)^{\beta/2}$，对比局域（$\epsilon=1$）与抹平（$\epsilon < 1$）下记忆指数 $\beta$ 的变化。
  - 量化 $\delta \Lambda(t) \propto V(t)^{-1/4} \propto H(t)$ 对应的有效暗能量状态方程 $w_{\text{eff}}(z) \approx -1/2$ 与历史坍缩率，完成对 Everpresent $\Lambda$ 存活性的最终裁决。
- **交付物**：`scripts/run_nested_cones_correlation.py`、`figures/fig_lambda_evolution.pdf`。

---

### 第四阶段（Step 4）：成果汇总与论文撰写

- **工作内容**：
  - 整合阶段一至阶段三的全部解析定理、数值图表与自动化验证脚本（确保 100% 可复现，所有统计判据满足预设 $4\sigma$ 容差）。
  - 撰写完整论文手稿（建议题目：*Continuum Limit of Causal Set Action Fluctuations and a No-Go Theorem for Action-Sourced Everpresent $\Lambda$*）。
- **交付物**：`paper/main.tex` 及全套可复现实验包。

---

## 四、 里程碑与验收标准（Acceptance Criteria）

| 阶段 | 里程碑节点 | 核心量化验收指标 | 预期产出文件 |
| :--- | :--- | :--- | :--- |
| **M1** | 完成 `2407.03395` 全项渐近解析定阶 | 给出 $J^1\sim J^6_{\text{c}}$ 在 2D/4D 下的解析幂次与快度相消证明；2D 对数系数解析值与数值偏差 $< 1\%$ | `docs/step1_analytic_derivation.md`<br>`src/analytic_kernels.py` |
| **M2** | 完成精确求积与中规模行列和分解 | $J^1_\epsilon$ 精确积分达 $\rho V = 10^8$；行列和分解在 $\rho V \le 1.28\times 10^4$ 下验证 $r(\rho V)$ 斜率与 0 兼容（$<3\sigma$） | `src/mecke_integrator.py`<br>`src/myz_estimators.py` |
| **M3** | 完成稀疏截断大 $N$ 洒点突破 | 利用固有时间截断 + Early Stopping 在单机跑通 $N = 10^5 \sim 10^6$（2D/4D），直接测出 $\sigma_S/\langle S\rangle \propto N^{1/d}$ | `src/sparse_bdg.py`<br>`figures/fig_large_n_scaling.pdf` |
| **M4** | 完成 $\ell_k$ 相图与 Everpresent $\Lambda$ 存亡裁决 | 绘制 $(\rho, \ell_k)$ 连续极限与 $\delta\Lambda$ 双难相图，完成 No-Go 定理严格表述与文稿汇总 | `docs/step3_lambda_nogo_theorem.md`<br>`paper/main.tex` |

---

## 五、 风险控制与技术保障

1. **大 $N$ 内存与算力溢出风险**：严禁对 $N > 2\times 10^4$ 分配 $O(N^2)$ 稠密矩阵；大 $N$ 洒点一律走 `src/sparse_bdg.py` 的光锥桶 + 固有时间上限 $\tau_{\max} = (30/\rho c_d)^{1/d}$ 稀疏通道。
2. **强抹平区（$\epsilon \ll 1$）预渐近漂移风险**：当 $\epsilon \rho V \lesssim 100$ 时，二项式核尚未进入连续渐近区，$J^1_\epsilon$ 的局部幂指数会偏高；必须在分析中严格区分有限体积过渡区（$\epsilon \rho V \sim O(10)$）与渐近区（$\epsilon \rho V \gg 100$），使用精确有限密度 Mecke 积分做基准比对而非仅靠渐近公式。
3. **同行竞争差异化保障**：在论文与报告中明确引用并对比 MYZ (`2407.03395`) 与 Echeverría-Arrondo (`2026-10`)，将本工作的核心贡献锚定在**（a）关联项 $J^2\sim J^6_{\text{c}}$ 的严格解析定阶、（b）稀疏截断大 $N$（$10^5\sim 10^6$）直接洒点算法、（c）BDG 连续极限与 Everpresent $\Lambda$ 在 $(\rho, \ell_k)$ 空间的内禀不相容 No-Go 定理**。
