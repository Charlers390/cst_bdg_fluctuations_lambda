# BDG 作用量相对涨落连续极限与抹平尺度 ℓ_k 对 Everpresent Λ 影响研究

**项目根目录**：`D:/cst_bdg_fluctuations_lambda`  
**核心课题**：「BDG 作用量的相对涨落是否有连续极限，以及抹平尺度 $\ell_k$ 是否摧毁 everpresent $\Lambda$」

---

## 目录结构规范

本项目所有后续文件均统一存放于 `D:/cst_bdg_fluctuations_lambda` 下：

- `docs/`：课题任务计划书、阶段性解析推导手稿、文献调研笔记
  - `docs/TASK_PLAN.md`：《课题详细任务计划书》（主规划文档）
- `src/`：核心理论计算与数值模拟 Python 模块（区间几何、MYZ 积分核、稀疏洒点引擎、行列和无偏估计器）
- `scripts/`：各阶段数值实验与渐近标度验证执行脚本
- `tests/`：`pytest` 自动化单元测试与统计显著性校验套件
- `data/`：洒点直方图、长耗时数值积分中间缓存与 JSON 结果文件
- `figures/`：论文级图表输出（PDF/PNG）
- `references/`：核心参考文献（`2407.03395` 等）与对比数据
- `paper/`：LaTeX 论文手稿与编译产物
