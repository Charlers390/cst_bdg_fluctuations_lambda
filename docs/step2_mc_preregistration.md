# Step 2 大规模 MC 预注册计划（面向未来运行）

**版本/时点：** 2026-10-27。此文件只约束今后的 confirmatory run。正在重建的 `seed_batch_0_rebuilt` 已在本计划创建前启动，且复现历史样本量；它是**探索性批次**，不得追溯标记为预注册数据，也不计入下述三批正式验收。

## 目标与冻结网格

对象为 Poisson sprinklings 的 2D/4D Minkowski causal diamonds，\(\epsilon=1\)，密度点固定为当前主网格：
- 2D：\(\bar N\in\{1000,2500,5000,10000,25000,50000,100000\}\)。
- 4D：\(\bar N\in\{1000,2000,4000,8000,12800\}\)。

每格三批独立 `SeedSequence` 子流，每批至少 100 个 realization；少于 100 的点不进入确认性主结论。每个样本原始档案必须包括实际种子、随机点数 \(N\)、\(F,S_1,\ldots,S_6\)、算法标签和源码/环境哈希。所有比较均对同一批 realization 逐个进行，不允许批次间切换算法。

## 算法与复现

- 2D `epsilon=1`：`sparse_bdg_2d_diamond_top3`，并在预先选定的中规模子网格逐 realization 与 dense/bitset 对照。
- 4D `epsilon=1`：主估计统一采用 `count_intervals_sgemm(max_n=3)`（对 \(\epsilon=1\) 的局部层权重是精确截断，不是误差截断）；中规模子网格逐 realization 与 bitset、proper-time sparse 对照全部 MYZ 分解项。
- 通过 `SeedSequence([master_seed,batch_id,geometry_id,grid_id,realization_id])` 派生独立种子；bootstrap 使用与样本流分开的记录种子。
- 输出 CSV、逐样本 CSV、JSON manifest、源码 SHA-256、Python/NumPy/SciPy/BLAS 版本及单命令运行说明。任何算法、网格或排除规则变化均产生新 protocol 版本，不覆盖旧批次。

## 预先固定的验收终点

1. 每格报告 \(\hat J^1_{MC}/J^1_{Mecke}\)、95% 区间及标准化残差；点估计相对误差目标 <0.5%。三个独立批次均保留，不择优选择。
2. 以 realization 为重抽样单位，使用固定随机种子、至少 10,000 次 BCa bootstrap，估计 \(1+r=\widehat{\operatorname{Var}(F)}/\widehat{J^1}\) 的区间；对全网格各点要求单侧 99% 下界 >0。此统计检查仅是观测参数网格证据，绝不替代连续参数解析正性证明。
3. 覆盖率依据预先固定的 \(J^1_{Mecke}\) 检查：逐格给出 95% 区间是否覆盖及标准化残差，不删除异常格；报告所有格及总体覆盖统计。
4. 只有在斜率分析被列为主要终点时才拟合 `log(1+r)` 对 `log(Nbar)`；拟合窗、权重、异方差处理、多重检验(Holm, familywise 0.05)均固定。称“平台”必须同时满足 95% 区间包含 0 且半宽 <0.05；否则只报告斜率及区间，不用 plateau 标签。
5. 任一网格点不满足精度/覆盖率/99%下界，确认性结论标记为未通过；不得事后追加选择性样本后仍称为原预注册检验。需要追加样本则发布 protocol v2 并保留 v1 结果。

**状态：** 这是一个冻结的未来计划，不是已完成的统计验收。样本量、三批独立实现和校准结果尚未提供。


## 执行器对齐补充（运行前冻结，版本 1.1）

在确认性运行启动前冻结以下实现细节；原 `seed_batch_0_rebuilt` 不符合本方案，仍仅作探索性基线。确认性数据必须由新脚本 `scripts/run_large_n_confirmatory.py` 生成，不得用旧的固定 M 网格、算术种子或 1000 次 percentile bootstrap 替代。

- 每批按本方案冻结的 2D 七点与 4D 五点网格，每格 100 次；三批 `batch_id=1,2,3`，各 realization 以 `SeedSequence([master_seed,batch_id,geometry_id,grid_id,realization_id])` 派生并在 manifest 记录实际整数种子。三批不能择优或合并后隐藏批间差异。
- 执行算法一致性子检查的固定点：每批 2D `Nbar=1000` 的 realization 0–2 对照 dense SGEMM 与 bitset；每批 4D `Nbar=1000` 的 realization 0–2 对照 bitset 与 proper-time sparse；同一样本逐个比较 `F,S,S1,S2,S3,S4,S6`，误差容限 `1e-7`。此校验不计入统计样本，也不得替换主路径。
- `J1` 的 95% 区间固定为以 realization 为单位、10,000 次非参数 percentile bootstrap 区间；标准化残差分母为同一重抽样得到的 `J1` bootstrap 标准差。区间覆盖与残差全部报告，不筛点。
- `1+r` 固定报告 10,000 次 BCa 双侧 95% 区间与单侧 99% 下界；bootstrap seed 由与样本流分离的 `SeedSequence` 派生。分别报告三批各自结果以及三批合并的次要汇总。任何分母非正的 bootstrap 重抽样均须计数并判为该格验收失败，不得静默截断或替换。
- `log(1+r)` 斜率不是本次确认性主要终点；如计算，仅作为探索性附录，不能用于“平台”或确认性渐近结论。
- manifest 需包含本方案 SHA-256、新 runner SHA-256、逐样本/聚合/算法对照文件 SHA-256、环境版本与验收统计。运行前的这段补充随方案一同冻结。
