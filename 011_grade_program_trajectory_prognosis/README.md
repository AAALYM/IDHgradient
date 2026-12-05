# 011 · Program–trajectory integration and Grade-independent prognosis

## 目标
IDHmut glioma 随病理 Grade 升高，恶性及微环境细胞发生哪些功能程序与转录状态重塑？哪些分支依赖性及拟时序动态基因能够反映这种 Grade 相关状态差异，并在独立蛋白组、同级别患者及生存队列中获得支持？
HPS/HTS 降为患者级辅助表型，不再作为唯一发现入口。基因动态是发现主线，cNMF是功能解释，Grade是临床关联，蛋白是独立测量支持，生存是临床价值验证。

## 新执行顺序
| 步骤 | 核心任务 | 输出 |
|---|---|---|
| 01 | 核对谱系、恶性身份及临床 | cohort audit |
| 02 | 分谱系 cNMF 与 Grade 偏好 | program_grade |
| 03 | Grade-blind 两算法轨迹 | trajectory_grade、区域占据 |
| 04 | 全基因组动态基因与分支差异 | dynamic_gene_tests |
| 05 | 动态基因与Grade区域/表达、cNMF、独立蛋白整合 | dynamic_gene_evidence、shortlist |
| 06 | 候选曲线/导数、独立单细胞验证；患者表型和冻结signature | gene_spline_derivatives、signature |
| 07 | 同级别生存验证及WGCNA | Cox、候选hub |

优先运行新增动态模块，不重建已成功轨迹，不重算cNMF。详细方法见 [DYNAMIC_GENES.md](DYNAMIC_GENES.md)。所有新结果使用独立 dynamic_genes 子目录，不覆盖 phase1_final 或 phase2_external。

## 已完成的旧版结果（保留，不代表新版动态基因发现）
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
见 [RUNBOOK.md](RUNBOOK.md)。新版首个里程碑为全基因组动态检验、Grade区域偏好、分层候选及代表基因曲线；旧版患者矩阵与HPS/HTS继续复用。共享参考留一权重是探索性结果，完整LOPO需另行实现。

## Figure 5B / 5F 可视化
详见 [RUNBOOK](RUNBOOK.md)：`run_011.ps1 -Section plots` 使用实际 Monocle3 几何绘制5B，并按真实根至叶路径绘制5F三次样条表达动态。旧拟合无几何时仍可绘制5F。
