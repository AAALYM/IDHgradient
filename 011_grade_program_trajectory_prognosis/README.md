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
- 010 的 cNMF counts、usage 和临床映射已复用；没有重新拟合 cNMF。
- Tumor、Myeloid、Oligodendrocytes 的 Grade-blind Monocle3 和 Palantir raw/adjusted 轨迹已运行，12 个拟合成功；Lymphocyte 与 B_cells 不强行拟合。
- 患者级程序、轨迹占据、Grade 关联、区域分解、GAM、HPS/HTS、探索性基因模型和 PXD056311 蛋白方向复核已运行。详细边界与结果见 `reports/phase1_final/report_zh.md`。
- 目前最清楚的 Grade 相关信号是 Tumor P6（细胞周期/增殖相关程序）随 Grade 升高；它只是横断面分级关联。补充整理的 TCGA-LGG 独立队列有 154 例，其中 G2 78 例、G3 76 例；G2 内三个可评分签名均未达显著。全级别模型中 5 基因 Tumor HTS M3 adjusted 与生存有关联（HR 8.60/发现队列 SD，95%CI 2.09–35.47，BH q=0.0087），但区间宽且只有 4/5 基因覆盖，属于候选关联，不能视作已验证分类器，也不直接验证 P6。
- TCGA 独立 WGCNA 已完成，按 WGCNA `pickSoftThreshold` 默认 R²=0.85 选择 power=12；没有基因同时达到 kME≥0.8 和模块 q<0.05，因此本轮未确认 hub。G2 高级别样结果仅为连续分数范围重叠描述，不设置预后阈值。
- HPS/HTS 的训练范围是共享参考上的留一权重（transductive），不是独立留出患者图谱上的预测。蛋白结果属于 Grade 方向复核，不代表对 HPS/HTS 或生存结局的独立验证。
- 每一阶段的实际结果和限制见 `reports/phase1_final/report_zh.md`；TCGA 生存、覆盖与 WGCNA 详细表位于本地忽略目录 `results/phase2_external/TCGA_LGG/`。

## 本地执行
本项目计算固定使用 `C:\IDHgradient` 数据根目录、此仓库检出的 `011_grade_program_trajectory_prognosis`、`C:\IDHgradient\009_trajectory_robustness\.venv` Python 环境，以及 `C:\VisiumHD\r\envs\seurat6` 中已存在的 R 运行时。路径集中定义在 `runtime_paths.py`，版本记录在 `RUNTIME_LOCK.tsv`；通过 `run_011.ps1` 启动时会拒绝不匹配的解释器路径。R 临时文件和附加包库位于既有 VisiumHD R 环境下的 `tmp_011_phase1`，不创建新环境。普通 PowerShell 是本机执行入口；不使用 sandbox。010/results 中 counts、usage 及蛋白大文件不在 GitHub，不能以压缩汇总表代替。新输出写入 011/results，提交轻量 reports、脚本和方法。根据用户要求，本轮不计算 SHA256。详见 [CODEX](CODEX.md)、[METHODS](METHODS.md)、[SCHEMA](SCHEMA.md)。

## 核心脚本与命令
见 [RUNBOOK.md](RUNBOOK.md)。首个里程碑为真实患者级程序矩阵、区域分布、区域程序关联及 HPS/HTS 图。共享参考留一权重是探索性结果，完整LOPO需另行实现。

## Figure 5B / 5F 可视化
详见 [RUNBOOK](RUNBOOK.md)：`run_011.ps1 -Section plots` 使用实际 Monocle3 几何绘制5B，并按真实根至叶路径绘制5F三次样条表达动态。旧拟合无几何时仍可绘制5F。
