# 011 · Program–trajectory integration and Grade-independent prognosis

## 目标
在统一谱系注释基础上识别 Grade 偏好的 cNMF 程序，并检验它们在 Grade-blind Monocle3 和 Palantir 轨迹上的分布。随后发现同级别内部的高级别样患者，提取可在 bulk RNA 和蛋白组测量的分子特征，验证预后并筛选关键代表基因及 hub。不得把 Grade 横断面关系描述为真实纵向进展或因果。

## 执行顺序与停止条件
| 步骤 | 输入 | 核心输出 | 判定 |
|---|---|---|---|
| 01 Cohort/QC | 001/002 原始 counts、临床 manifest | cohort_audit、lineage_patient_fractions、CNV/marker 检查 | 唯一患者/标本映射，区分原发复发、WHO2021 与组织学分级 |
| 02 Programs | 010 counts 与 cNMF 权重、usage | program_catalog、patient_program_features、program_grade | Grade-blind 谱；身份与活动分开，病人等权 |
| 03 Trajectory | 02 谱系 counts（不使用 Grade、usage 定根或拟合） | root audit、两算法轨迹、患者占据矩阵 | 重新运行 010 的 G2-root 轨迹；不强制 Y 形 |
| 04 Integration | 同细胞 ID 的 usage 和轨迹 | program_region_enrichment、GAM、患者内/间分解 | 两算法支持及反例；不以单调拟时序为强制条件 |
| 05 Phenotype | 患者特征矩阵 | HPS/HTS、LOPO、G2 outliers | 训练/评价患者隔离，连续为主，不强分 8 人为四组 |
| 06 Signatures | 患者级 lineage pseudobulk、配对 bulk/蛋白 | signed RNA signature、蛋白复核、映射性能 | 防止评分-基因自证；无法预测 HTS 时不称轨迹 signature |
| 07 Prognosis | TCGA、CGGA 独立 IDHmut 生存队列 | G2-only / all-grade Cox、增量性能、验证 | 冻结权重、独立验证，不在验证集优化阈值 |
| 08 Key genes | 前述证据及大队列共表达 | candidate evidence table、模块/hub、实验优先级 | 代表基因 ≠ hub ≠ 因果驱动 |

## 当前状态
- 01–02 可优先复用 010 已完成的结果（需核对文件版本及肿瘤身份）；三大蛋白程序可复用008。
- 03 正式轨迹必须重新运行。提供 `trajectory_grade_blind.py` 作为现有 010 入口的替代实现；未实跑，不覆盖旧结果。默认仅 Tumor / Myeloid / Oligodendrocytes；混合 T/NK 需先拆分再定根，B 细胞数据不足不强算轨迹。
- 04–08 已提供可执行核心脚本，部分完整独立验证流程仍需补齐。先完成 01–05 再决定 signature 和生存分析。当前不能宣称存在已确认的高级别样 G2 或预后基因。

## 本地执行
在含原始数据、既有环境的仓库根目录运行；可使用 IDHGRADIENT_DATA_ROOT 指向原数据目录，但现有 010 cNMF 与 009 R 依赖须可解析。先用已安装的 007/009 Python 和 R，不创建新环境；读取已有解释器和版本并记录。010/results 中 counts、usage 及蛋白大文件不在 GitHub，不能以压缩汇总表代替。新输出写入 011/results，提交轻量 reports、脚本和方法。运行前核对输入 sha/大小；禁止覆盖旧结果。详见 [CODEX](CODEX.md)、[METHODS](METHODS.md)、[SCHEMA](SCHEMA.md)。

## 核心脚本与命令
见 [RUNBOOK.md](RUNBOOK.md)。首个里程碑为真实患者级程序矩阵、区域分布、区域程序关联及 HPS/HTS 图。共享参考留一权重是探索性结果，完整LOPO需另行实现。
