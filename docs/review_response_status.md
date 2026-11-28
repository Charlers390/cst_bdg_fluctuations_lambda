# 审稿建议逐项落实记录与发布门控

**当前判定：NO-GO。** 本轮完成的是可由代码/数据直接验证的纠错、危险主张收敛和状态透明化；已完成有限参数 Poisson 严格正性这一项证明；4D 非嵌套分类、J1余项、误差认证和复现门槛仍未完成，不能伪称全部审稿要求通过。

审查依据：`docs/top_tier_review_recommendations.md`。日期：2026-10-27。

| 审稿义务 | 本轮结果 | 状态/证据 |
|---|---|---|
| 完整4D MYZ方差渐近分类，含非嵌套角度/对跖共享邻域、系数及余项 | 未得到解析证明或反例；原预期 `O(epsilon^(5/2) Nbar^(3/2))` 仍属启发式 | **未通过 / 开放问题** |
| 所有有限参数上的严格正性，或反例与正确分类 | 已新增两事件证明：Poisson ensemble、有限正体积且可比概率正时，对任意有限 λ>0、ε∈(0,1] 严格正，并给出显式但非一致下界；统一渐近正下界仍开放 | **有限参数 Poisson 部分已证明；统一渐近正下界开放** |
| Minkowski 菱形 2D/4D J1 带余项渐近式 | 已推导精确有限和与不完全 Gamma 余项；2D到O(log λ)，4D包含 λlogλ 首修正 | **该几何已证明；cone/FLRW及跨ε一致界未完成** |
| 全部截断及求积误差账本 | 尚未对六类 MYZ 项、协方差、总方差、`1+r` 和相关截断建立统一认证界；有限阶 Mecke 值也非严格认证 | **未通过** |
| FLRW 完整网格收敛与独立算法复核 | 已增加端点变量变换并生成60点阶数诊断；高密度均值类显著漂移，且 `J1` 未全达 `1e-8`。未实现独立算法 | **未通过；诊断值从主结果排除** |
| 脚本/CSV样本数、方法、种子、逐样本归档统一 | 当前新生成器与新CSV、方法、种子公式、逐样本档案及SHA-256 manifest已一致；旧汇总另存。仍只有单批且M不足，尚未达到正式统计验收 | **复现链部分通过；统计验收未通过** |
| 预注册统计判据及足量重复 | 当前重建大尺度M仍为10/12；未达到每格100样本/三独立批次及覆盖率/99%下界验收；未来规则已预注册 | **未通过** |
| 修正 `chi_0` 关系 | 已修正为标准快度下 `d0/tau0 = exp(-chi0)`，故 `3(d0/tau0)^4=3exp(-4chi0)` | **已修正** |
| 修正拟合窗口、“平台”和正性图注 | 拟合CSV注明探索性且非预注册；绘图标签去掉 plateau 主张、改为有限样本/非严格正性证明；仍须视觉复核新图 | **文本/脚本已改，图像检查待做** |
| 建立主张—证据矩阵 | 本表及下表将主张归类，No-Go状态写入摘要JSON与结果文档 | **已建立，需随新证据更新** |

## 主张—证据矩阵

| 主张 | 唯一证据类别 | 当前可说内容 | 不允许的表述 |
|---|---|---|---|
| 2D `J1` 对数修正 | 有限阶数数值证据；证明未交付 | 当前网格的数值与预期相容 | “已证明普适对数修正” |
| 4D `J1` 指数/系数 | 有限阶数数值证据；定量余项未交付 | 数值支持候选标度 | “完整定理已成立” |
| 4D 非嵌套交叉项 | 开放问题 | 预期阶仍未证 | 将启发式阶写为定理/已验证结论 |
| `1+r` 严格正性（Poisson、有限 λ） | 定理证明 | 已证明严格正并给出显式下界；需满足可比概率正 | 将非一致下界误称渐近平台或固定-N定理 |
| `1+r` 一致渐近正下界/平台 | 开放问题 | 两事件下界随 λ 增大退化 | “已证明 λ→∞ 一致正下界” |
| FLRW 均值、协方差、`J1` | 未收敛诊断数值 | 60点扫描表明部分高密度计算不收敛 | 在正文/摘要中当作收敛精确结果 |
| 截断、求积尾项 | 部分数值估算；非完整认证 | 个别 `J1` 尾项估算可作为诊断 | “所有主文估计误差均低于门槛” |
| 大规模 MC 标度/正性 | 有限样本证据 | 已测重复的估计及区间 | “已建立渐近分类/解析严格正性” |

## 验证结果

- `python -m compileall -q src scripts tests`：通过。
- `python -m pytest -q`：**25 passed**（本轮代码修改后运行）。
- `scripts/run_exact_j1_scaling.py`：成功重建625行主CSV；FLRW生成占位且主结果观测值留空。
- `scripts/generate_step2_figures.py`：成功重新生成图表。尚未完成像素级/人工视觉检查，因此图面验收仍待办。
- 以上仅说明回归与生成流程通过，不改变科学门槛 **No-Go**。

## 本轮实际代码与数据变更

- `src/mecke_integrator.py`：FLRW 函数结果带 `UNCONVERGED_DIAGNOSTIC` 与认证布尔标志；端点替换并未改善到验收容差。
- `data/step2_flrw_quadrature_convergence.csv`：60点诊断网格，明确未认证。
- `data/step2_exact_j1_scaling.csv`：FLRW 主结果数值字段清空并标为 `UNCONVERGED_EXCLUDED_FROM_MAIN_RESULTS`；非FLRW注明未经严格尾项认证。
- 大规模MC已用统一单路径重建，存档570条逐次结果及manifest；详情见 `docs/step2_reproducibility_protocol.md`。此批仍属单批、低样本探索性数据。
- `scripts/run_exact_j1_scaling.py`：未来再生成时保留FLRW几何网格行但将未收敛观测值留空；故不会静默恢复旧的未收敛结果。
- `scripts/generate_step2_figures.py`：主图不再画FLRW结果；“Plateau”和“sampled ratios stay positive”文案已撤销/限定。
- `docs/step1_analytic_derivation.md`：修正快度恒等式。
- `docs/step2_results.md` 与 `data/step2_verification_summary.json`：将FLRW移出主结果，标明No-Go与未解决事项。
- `docs/strict_positivity_poisson_theorem.md`：新增有限参数 Poisson 严格正性定理、显式下界、证明与适用范围；补充 pair-weight 回归测试。
- `src/mecke_tail_bounds.py`、`data/step2_mecke_tail_bounds.csv`、`docs/step2_error_budget.md`：对 1D Mecke `t_max=3.1` 外层截断给出完整网格解析尾界，同时分开列明尚未认证的求积/内部核/统计误差。
- `src/analytic_kernels.py::j1_diamond_asymptotic_coefficients` 与 `docs/j1_minkowski_diamond_asymptotics.md`：新增 2D/4D Minkowski 菱形 `J1` 渐近系数、首修正与精确不完全 Gamma 余项推导。
- `docs/step2_mc_preregistration.md`：冻结未来确认性试验规则，明确当前重建批次不追溯纳入预注册。
- `tests/test_step2_estimators.py`：同一组三个中等规模4D撒点逐样本核对 dense、bitset 与 proper-time sparse 的全部 MYZ 类；25项测试通过。

## 必须继续完成的阻塞项

1. 证明或反证完整4D非嵌套MYZ项；将已完成的菱形 `J1` 展开推广到截断光锥/FLRW，并建立跨ε一致余项。有限参数 Poisson 严格正性已证明，但一致渐近正下界仍未解决。
2. 为所有截断和求积项构建误差账本；FLRW需完整网格、双独立算法、外推/误差估计并达到审稿容差。
3. 统一生成脚本和来源manifest，固定环境/哈希/样本数/种子/算法，归档每个realization的 `N,F,S1...S6`，逐项交叉实现并可从干净环境重建。
4. 预注册统计判据并补足独立批次/样本量，重做区间覆盖与比率推断。
5. 生成并视觉检查更正后的图；运行回归测试与干净复现。

在上述阻塞项解除前，发布结论保持 **No-Go**。
