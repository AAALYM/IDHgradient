# IDHgradient · IDH-mutant glioma molecular progression

## 主问题
IDHmut glioma 随病理 Grade 升高，恶性及微环境细胞发生哪些功能程序与转录状态重塑？哪些分支依赖性及拟时序动态基因能够反映这种 Grade 相关状态差异，并在独立蛋白组、同级别患者及生存队列中获得支持？

## 唯一主线
谱系身份/QC → 分谱系 cNMF 与 Grade 偏好 → Grade-blind Monocle3/Palantir → Grade 偏好轨迹区域 → **全基因组轨迹动态及分支基因发现** → Grade关联与cNMF/蛋白整合 → 动态基因signature及HPS/HTS辅助患者描述 → 同级别生存验证 → 代表基因/候选hub。

- [011 研究主线](011_grade_program_trajectory_prognosis/README.md)
- [动态基因方法](011_grade_program_trajectory_prognosis/DYNAMIC_GENES.md)
- [统计方法](011_grade_program_trajectory_prognosis/METHODS.md) · [运行说明](011_grade_program_trajectory_prognosis/RUNBOOK.md) · [Codex任务](011_grade_program_trajectory_prognosis/CODEX.md) · [数据结构](011_grade_program_trajectory_prognosis/SCHEMA.md)

## 可复用的既有结果
| 阶段 | 用途 | 处理 |
|---|---|---|
| 001–002 | 原始 counts、谱系身份及 CNV | 保留，作为输入 |
| 003–004 | 旧 Monocle2 分支及配对蛋白 | 历史参考，不进入正式 HTS |
| 006 | CARE 外部单细胞、外部蛋白验证 | 保留主数据准备与最终验证 |
| [007](007_cnmf_branch_grade/中文报告.md) | 分支 cNMF、程序稳定性 | 保留结果和求解器；旧分支特异发现不作为先验 |
| [008](008_proteome_cnmf/中文报告.md) | 冻结的蛋白程序 Prot1–3 | 保留，作为独立测量证据 |
| [009](009_trajectory_robustness/实验报告.md) | 轨迹稳健性及 Grade-blind 肿瘤参考 | 保留核心代码和结果 |
| [010](010_grade_multilineage/reports/实验报告.md) | 多谱系 cNMF/Grade、蛋白及探索性轨迹 | 复用 Grade-blind cNMF；原轨迹使用 G2 定根，只作历史探索性结果 |

**011 为正式研究主线，旧版真实数据结果已归档；新版动态基因模块已提交，尚待真实运行；运行入口见 [RUNBOOK](011_grade_program_trajectory_prognosis/RUNBOOK.md)。** 原始实验记录及旧报告仍保留为历史证据，部分已删除附件的链接可能不再有效。完整原版本固定在 [历史提交 d2532c2](https://github.com/AAALYM/IDHgradient/tree/d2532c275719eb9479d20962dc25cfb8c9168319)，原分支 grade-multilineage-mainline 与 main 不修改。
