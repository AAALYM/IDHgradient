# IDHgradient 011 阶段结果：哪些因素看起来与高级别相关？

## 一句话结论

当前最清楚的信号是：肿瘤细胞中的 **P6 增殖程序**在更高级别样本中更活跃。P6 包含 TOP2A、UBE2C、CDK1、CCNB1、BIRC5、NUSAP1 等与细胞分裂相关的基因。这说明高级别肿瘤细胞更常呈现“正在复制、分裂”的状态。

但这还不是已经证实的“预后不良因子”：P6 是 17 位单细胞患者中的 Grade 横向比较；独立 TCGA 生存筛查涉及另一个只有 5 个基因的 Tumor HTS 候选签名，并未直接验证 P6。现在可以把 P6 叫作**高级别相关的候选增殖特征**，不能说它会导致病人活得更短。

## 结果

| 分析 | 结果 | 怎么理解 |
|---|---|---|
| 细胞程序与 Grade | Tumor P6 的 Grade 顺序相关系数为 0.693，FDR q=0.0123；G4 与 G2 差异为 +0.048 使用比例，q=0.0160 | P6 随 Grade 上升；是横断面关联，不是时间进展或生存效应 |
| 轨迹 | Tumor、Myeloid、Oligodendrocytes 三类细胞的 raw/adjusted Monocle3 与 Palantir 共 12 个拟合均成功 | 轨迹描述细胞状态排列；“拟时序”不是病人实际经过的时间 |
| 程序沿轨迹变化 | 138 个 GAM 检验中 116 个 q<0.05 | 一些程序与轨迹位置有关；不能单凭此称为预后因子 |
| 同级别内表型 | 17 位患者的 HPS/HTS 留一权重分数已计算；分数图保留连续点，不把 8 位 G2 人为切成高低组 | 这是共享参考上的探索性排序，不是独立患者的预测验证 |
| 基因模型 | 对探索性 HPS/HTS 与基因表达的关联已运行，并做 FDR 校正 | 很多检验和小样本会产生不稳定候选，必须结合其他队列复核 |
| 蛋白组 | PXD056311 用于候选基因 Grade 方向检查 | 这是外部蛋白组的 Grade 方向复核，不是生存或 HPS/HTS 验证；整体支持有限 |
| 独立生存队列 | 已整理 TCGA-LGG 原发、IDH 突变、非共缺失型组织学 G2/G3、OS 完整样本 154 例；G2 78 例、G3 76 例，共 42 个死亡事件 | 使用 TCGA-LGG RSEM 表达和 cBioPortal OS 字段；Grade 来自 GDC 历史组织学字段，不等同 WHO CNS5 Grade |
| G2 内生存 | 三个覆盖合格签名的连续分数在 78 位 G2 患者中均未达到显著；18 个事件不足以支持年龄+分数双变量模型 | 仅报告探索性单变量结果；不能声称 G2 内已验证预后分层 |
| 全级别生存 | Tumor HTS M3 adjusted：年龄和组织学 Grade 调整后 HR=8.60/发现队列 1 SD（95%CI 2.09–35.47，P=0.0029，BH q=0.0087）；Oligodendrocytes 两个签名不显著 | TCGA 独立队列中观察到关联；该 5 基因签名只有 4 个基因覆盖，置信区间宽，仍是探索性关联，不是已验证分类器 |
| 共表达 hub | WGCNA 在 154 位 TCGA 患者、20,067 个非签名基因上完成；power=12；没有基因同时满足 kME≥0.8 且模块 q<0.05 | 最小模块 q=0.0651，未过既定阈值；因此本轮没有确认 hub gene |

### 当前候选级别

1. **优先候选：肿瘤细胞 P6 增殖程序。** 统计上它是当前 Grade 比较中唯一达到 q<0.05 的独立程序信号（两个统计检验指向同一个 P6）。
2. **候选基因：** P6 的代表基因包括 TOP2A、UBE2C、CDK1、CCNB1、BIRC5、NUSAP1、AURKB、CENPF。它们共同指向细胞周期和分裂活动。当前这些是程序代表基因，不是单独筛出的已验证预后基因。
3. **髓系与少突胶质细胞的状态、轨迹候选：** 有探索性基因关联，但没有形成足够强、独立、跨组学一致的证据链，暂不能排在 P6 之前。

## 预后证据怎么理解

- 单细胞发现队列只有 17 位患者，Grade 与原发/复发状态可能混杂。
- HPS/HTS 使用共享参考拟合留一患者权重；留出的只是权重计算，不是完全独立的图或训练流程。
- PXD056311 检查的是蛋白丰度是否与 Grade 方向一致，并没有验证病人的生存时间。
- TCGA 的历史组织学分级没有确认 CDKN2A/B 状态，不可改称 WHO CNS5 分级；TCGA 全级别模型的 Tumor HTS 仅有 5 个发现基因，TCGA 中覆盖 4 个，置信区间很宽。
- G2-only 分析只有 18 个事件；年龄+HTS 模型按预设事件数门槛停止，只能给出未调整的探索性单变量估计，且都不显著。
- 全级别 Tumor HTS 与生存的关联值得继续复核，但它不能证明单个基因致病、也没有形成外部校准的临床预测工具。CGGA 的 `Censor_OS` 编码仍未被当前本地资料明确，因此没有把它并入 TCGA 分析。

## 独立队列、Grade 2 范围重叠与 hub

TCGA-LGG RSEM 表达矩阵取自 cBioPortal DataHub/公开下载文件；该平台说明其 TCGA RNASeq V2 数据对应 TCGA RSEM 基因表达结果。[cBioPortal 下载说明](https://docs.cbioportal.org/downloads/)、[cBioPortal 数据 FAQ](https://docs.cbioportal.org/user-guide/faq/)。队列按原发样本、IDH-mutant non-codel 亚型及有效 OS 记录筛选。样本条码 01 对应 Primary Solid Tumor，OS_STATUS 的 0/1 编码沿用 cBioPortal 官方说明（0=存活，1=死亡）；Grade 使用 GDC 的旧版组织学诊断字段。[GDC 样本类型代码](https://gdc.cancer.gov/resources-tcga-users/tcga-code-tables/sample-type-codes)。清理后 154 人，其中 G2 78 人、G3 76 人，死亡事件 42 个。G2 内 18 个事件使年龄+签名双变量模型未达到项目事件数门槛；三个覆盖合格签名的 score-only Cox 均为阴性，且只作为探索性检查。

跨 Grade 模型中，Tumor HTS M3 adjusted 与 OS 有统计关联（HR 8.60/发现队列标准差，95%CI 2.09–35.47，P=0.0029，q=0.0087）。该签名只有 5 个基因，独立队列测到 4 个；HR 较大且区间宽，因此应视为候选队列关联。它没有达到“G2 内预后因子”的证据标准。

G2 高级别样检查只比较连续 HPS/HTS 是否落在同一轨迹设定下 G3/G4 的实际分数范围内，不人为设定截点。主分析中两项分数都落入 G3/G4 范围的患者数依谱系不同：Tumor 1/7、Myeloid 1/7、Oligodendrocytes 3/5。此范围重叠是共享参考上的描述性标记，不能直接诊断为高级别转化或预后差。

WGCNA 使用独立 TCGA 队列、剔除目标签名成员并对表达和分数做年龄/组织学 Grade 线性残差化。软阈值按 WGCNA `pickSoftThreshold` 默认 R²=0.85 判据选择最小合格 power=12（R²=0.9207）；来源：[WGCNA 官方函数说明](https://search.r-project.org/CRAN/refmans/WGCNA/html/pickSoftThreshold.html)。37 个非 grey 模块中最小模块 q=0.0651，没有模块达到 q<0.05，因此没有确认的相关 hub。没有把排名靠前的基因强行称为 hub。

## 运行环境与路径

所有 011 运行路径都写在 `runtime_paths.py`，包版本记录在 `RUNTIME_LOCK.tsv`：

- 项目数据根目录：`C:\IDHgradient`
- Git 检出：`C:\IDHgradient\.trajectory-git`
- Python：`C:\IDHgradient\009_trajectory_robustness\.venv\Scripts\python.exe`，Python 3.12.14
- R：复用 `C:\VisiumHD\r\envs\seurat6` 中的 R 4.5.3，不新建环境
- R 临时文件和附加包目录：`C:\VisiumHD\r\envs\seurat6\tmp_011_phase1`
- 分析入口：普通 PowerShell 调用 `run_011.ps1`；路径不匹配时入口会停止
- 本轮按要求没有计算 SHA256

## 图像检查

图中每个点代表一位患者，颜色代表 Grade。为避免密集的 G2 患者标签互相遮挡，图中不再把患者 ID 贴在点旁；完整 ID 和分数仍保留在 `phenotype_scores.tsv`。队列构成图按患者数统计；程序图展示既有 Grade 效应估计及置信区间；GAM 图按 138 个已校正检验汇总；蛋白图的计数单位是 RNA–蛋白候选关联行，重复行不代表独立患者或基因。

![发现队列 Grade 和原发复发构成](cohort_composition.png)

![Grade-blind Tumor Monocle3 轨迹伪时序](Tumor_Monocle3_raw_pseudotime.png)

![Tumor 程序 Grade 效应](tumor_program_grade_effects.png)

![Grade-blind 轨迹程序动态 GAM 汇总](gam_program_dynamics_summary.png)

![PXD056311 蛋白支持覆盖检查](protein_validation_support.png)

![肿瘤细胞 HPS 与 Palantir HTS](Tumor_trajectory_raw_Palantir_phenotype.png)

![TCGA Grade 2 连续分数 Cox 估计](TCGA_LGG_G2_survival_forest.png)

![TCGA Grade 调整后连续分数 Cox 估计](TCGA_LGG_all_grade_survival_forest.png)

![TCGA WGCNA 软阈值和平均连通性诊断](TCGA_LGG_WGCNA_diagnostics.png)

## 名词小字典（尽量简单地说）

- **cNMF**：把一群细胞的混合表达拆成几个常见“基因节目”及其在每位患者中的使用量。
- **程序 / metaprogram**：一组一起变化的基因；这里 P6 指肿瘤中的增殖相关基因组。
- **Grade**：病理级别；数值越高通常代表显微镜下肿瘤更凶险，但不能代替生存分析。
- **Grade-blind**：建轨迹时不把 Grade 作为输入，避免算法直接按级别排细胞。
- **Raw / adjusted**：raw 是未做患者校正的表达空间；adjusted 是按既定流程校正患者差异后的空间。
- **Pseudobulk**：把同一患者一类细胞的 RNA 读数汇总成一个患者级表达样本。
- **拟时序 / pseudotime**：把细胞按相似状态排成一条“状态路线”，不是病人真实经过了多少天。
- **Monocle3、Palantir**：两种常用的单细胞状态排序方法；两者结果都成功运行，但成功运行不等于证明真实演化路线。
- **GAM**：允许弯曲变化趋势的统计模型；这里看程序是否随拟时序变化。
- **HPS**：按程序使用情况组合出的高级别样分数。
- **HTS**：按细胞在轨迹区域的分布组合出的高级别样分数。
- **LOPO**：每次把一位患者暂时拿开，用其他患者计算权重，再给这位患者打分。
- **Transductive（共享参考）**：虽然拿开了一位患者的分数权重，但建图/参考仍共享；因此不是完全独立的外部预测。
- **q 值 / FDR**：多次检验后的校正结果；q 越小，越不容易只是多测出来的巧合。
- **生存分析 / Cox / 风险比**：把随访时间和死亡事件一起分析；风险比大于 1 代表模型中的事件风险更高，但只有事件编码正确、队列适合时才解释。
- **删失 / censoring**：研究结束时还不知道患者何时发生事件，只知道他/她至少随访到了某一天。
- **PXD056311**：本次使用的独立蛋白组数据集编号；其用途仅是复核 Grade 方向。
- **CNV**：基因组片段拷贝数增加或减少；本报告的 P6 结果不是 CNV 结果。
- **FDR**：控制一批统计检验里假阳性比例的常用办法。
- **IDH-mutant**：携带 IDH 基因突变的胶质瘤分类。
- **CCS**：细胞周期相关的基因表达分数；旧的本地 005 输入只含 CCS 单项分数。本轮另行整理了 TCGA-LGG 全表达矩阵用于签名评分和 WGCNA。
- **TCGA-LGG**：美国癌症研究机构 TCGA 项目中的低级别胶质瘤队列；本分析使用其中的原发肿瘤 RNA 和临床随访记录。
- **IDH-mutant non-codel**：IDH 基因突变、且没有 1p/19q 共缺失的肿瘤亚型；这里按 cBioPortal 队列标签筛选。
- **cBioPortal**：浏览和下载癌症基因组及临床队列资料的网站；这里提供 TCGA 表达矩阵和 OS 字段。
- **RSEM**：把 RNA 测序读数估算成基因表达量的一种算法；TCGA 下载表记录的是这种表达估计值。
- **Primary Solid Tumor / 样本代码 01**：GDC 标记的原发实体肿瘤样本类型；本次排除了非原发样本。
- **OS / OS_STATUS / OS_MONTHS**：总生存结局、事件状态和随访月数；按 cBioPortal 定义，0=存活、1=死亡。
- **GDC**：美国国家癌症研究所基因组数据共享库；这里提供 TCGA 病例的历史组织学 Grade 字段。
- **WGCNA / 共表达网络**：按患者间基因表达一起升降的关系把基因连成模块；模块相关 hub 只是网络中心候选，不等于驱动基因。
- **grey 模块**：WGCNA 暂时没有分到明确共表达模块的基因集合；模块显著性报告时将它排除。
- **kME**：某基因表达与其所属模块整体分数的相关度；本次用既定 kME≥0.8 条件筛候选 hub。
- **Power / 软阈值**：把基因相关性转换为网络边权的指数；这里依 WGCNA 的 R² 诊断曲线选 power=12。
- **HR / 95%CI / C-index**：风险比、估计范围和排序区分度；区间越宽表示估计越不精确。本报告的 HR 是模型关联，不是个体预测概率。
- **历史组织学 Grade**：TCGA/GDC 旧版病理记录的二级或三级；缺少 CDKN2A/B 状态时不能直接换算成 WHO CNS5 分级。
- **高级别样范围重叠**：G2 分数落进本研究 G3/G4 实际分数范围；它只是分布比较，不是转级诊断。
- **线性残差化**：从表达值和分数里扣除年龄及组织学 Grade 的线性关系，再检查剩余变化是否同向。
- **RNA–蛋白关联行**：某一表达候选与蛋白测量的一条匹配记录；同一基因可重复出现，不能当作多名患者。
- **M3**：Monocle3 轨迹算法的简称；这里对应轨迹位置分数的 HTS 版本。

## 可复核文件

- 运行版本和固定路径：`RUNTIME_LOCK.tsv`
- 患者程序及 Grade：`results/phase1_corrected/analysis_all/features/program_grade.tsv`
- 轨迹运行状态：`results/phase1_corrected/analysis_all/features/trajectory_fit_status.tsv`
- GAM 检验：`results/phase1_corrected/analysis_all/integration/gam_program_results.tsv`
- HPS/HTS 患者分数：`results/phase1_corrected/analysis_all/phenotype/phenotype_scores.tsv`
- 蛋白方向检查：`results/phase1_corrected/analysis_all/protein/PXD056311/proteome_validation.tsv`
- TCGA 样本筛选和表达覆盖：`results/phase2_external/TCGA_LGG/tcga_cohort_audit.tsv`、`signature_coverage.tsv`
- TCGA 连续生存模型：`results/phase2_external/TCGA_LGG/survival/tcga_survival_models.tsv`
- WGCNA 模块与 hub：`results/phase2_external/TCGA_LGG/hub/module_trait.tsv`、`hub_candidates.tsv`
- WGCNA 软阈值图：`TCGA_LGG_WGCNA_diagnostics.png`
- 版本控制内的 TCGA 队列审计、signature 覆盖、生存模型、WGCNA 汇总与候选基因表：`tcga_cohort_audit.tsv`、`signature_coverage.tsv`、`tcga_survival_models.tsv`、`wgcna_module_trait.tsv`、`wgcna_hub_candidates.tsv`、`wgcna_status.tsv`
- 七个冻结的 RNA signature 权重和基因：`frozen_signatures/`
