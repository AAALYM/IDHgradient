# IDHgradient · IDH-mutant glioma molecular progression

## 主问题
不同 WHO Grade 的 IDHmut glioma 是否具有不同的恶性细胞及微环境功能程序和转录状态分布？部分 Grade 2 患者是否具有高级别样分子表型，并在同级别中呈现不良预后？哪些代表基因和网络 hub 可以解释该表型？

## 唯一主线
细胞谱系身份/QC → 分谱系 cNMF → 程序 Grade 偏好 → **Grade-blind** Monocle3/Palantir → 程序-轨迹交叉 → 患者级 HPS/HTS → 表型表达 signature → 蛋白独立验证 → 同级别生存验证 → 代表基因/hub。

- [011 计算方案与执行顺序](011_grade_program_trajectory_prognosis/README.md)
- [011 统计方法及判定规则](011_grade_program_trajectory_prognosis/METHODS.md)
- [011 Codex 执行任务](011_grade_program_trajectory_prognosis/CODEX.md)
- [011 输入输出约定](011_grade_program_trajectory_prognosis/SCHEMA.md)
- [保留/删减清单与现有证据](011_grade_program_trajectory_prognosis/INVENTORY.md)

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

**011 为正式研究主线，已提交计算设计和核心脚本，尚未执行真实数据；运行入口见 [RUNBOOK](011_grade_program_trajectory_prognosis/RUNBOOK.md)。** 原始实验记录及旧报告仍保留为历史证据，部分已删除附件的链接可能不再有效。完整原版本固定在 [历史提交 d2532c2](https://github.com/AAALYM/IDHgradient/tree/d2532c275719eb9479d20962dc25cfb8c9168319)，原分支 grade-multilineage-mainline 与 main 不修改。
