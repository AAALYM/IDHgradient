# IDHgradient 011 阶段结果：哪些因素看起来与高级别相关？

## 一句话结论

当前最清楚的信号是：肿瘤细胞中的 **P6 增殖程序**在更高级别样本中更活跃。P6 包含 TOP2A、UBE2C、CDK1、CCNB1、BIRC5、NUSAP1 等与细胞分裂相关的基因。这说明高级别肿瘤细胞更常呈现“正在复制、分裂”的状态。

但这还不是已经证实的“预后不良因子”：现有结果是 17 位单细胞患者中的 Grade 横向比较；没有完成独立生存验证。现在可以把 P6 叫作**高级别相关的候选增殖特征**，不能说它会导致病人活得更短。

## 结果

| 分析 | 结果 | 怎么理解 |
|---|---|---|
| 细胞程序与 Grade | Tumor P6 的 Grade 顺序相关系数为 0.693，FDR q=0.0123；G4 与 G2 差异为 +0.048 使用比例，q=0.0160 | P6 随 Grade 上升；是横断面关联，不是时间进展或生存效应 |
| 轨迹 | Tumor、Myeloid、Oligodendrocytes 三类细胞的 raw/adjusted Monocle3 与 Palantir 共 12 个拟合均成功 | 轨迹描述细胞状态排列；“拟时序”不是病人实际经过的时间 |
| 程序沿轨迹变化 | 138 个 GAM 检验中 116 个 q<0.05 | 一些程序与轨迹位置有关；不能单凭此称为预后因子 |
| 同级别内表型 | 17 位患者的 HPS/HTS 留一权重分数已计算；分数图保留连续点，不把 8 位 G2 人为切成高低组 | 这是共享参考上的探索性排序，不是独立患者的预测验证 |
| 基因模型 | 对探索性 HPS/HTS 与基因表达的关联已运行，并做 FDR 校正 | 很多检验和小样本会产生不稳定候选，必须结合其他队列复核 |
| 蛋白组 | PXD056311 用于候选基因 Grade 方向检查 | 这是外部蛋白组的 Grade 方向复核，不是生存或 HPS/HTS 验证；整体支持有限 |
| 生存 | 本阶段未输出 Cox 生存结论 | CGGA 表中 `Censor_OS` 没有可确认的字段编码说明；本地 TCGA 下载仅有 CCS 单基因表达，不能给冻结多基因签名做生存评分 |

### 当前候选级别

1. **优先候选：肿瘤细胞 P6 增殖程序。** 统计上它是当前 Grade 比较中唯一达到 q<0.05 的独立程序信号（两个统计检验指向同一个 P6）。
2. **候选基因：** P6 的代表基因包括 TOP2A、UBE2C、CDK1、CCNB1、BIRC5、NUSAP1、AURKB、CENPF。它们共同指向细胞周期和分裂活动。当前这些是程序代表基因，不是单独筛出的已验证预后基因。
3. **髓系与少突胶质细胞的状态、轨迹候选：** 有探索性基因关联，但没有形成足够强、独立、跨组学一致的证据链，暂不能排在 P6 之前。

## 为什么现在不能称作“预后不良因素”

- 单细胞发现队列只有 17 位患者，Grade 与原发/复发状态可能混杂。
- HPS/HTS 使用共享参考拟合留一患者权重；留出的只是权重计算，不是完全独立的图或训练流程。
- PXD056311 检查的是蛋白丰度是否与 Grade 方向一致，并没有验证病人的生存时间。
- CGGA 临床工作簿的 `Censor_OS` 虽有 0/1 数值，但公开可查的当前材料没有确认这份 CARE 工作簿的 0/1 对应“死亡”还是“删失”。在此之前不把事件方向猜出来用于 Cox。
- 当前本地 TCGA 临床/表达文件只有 CCS 单基因表达。它可用于 CCS 自身的旧分析，不能为本次冻结的多基因签名补齐转录组评分。
- 因此本轮没有 hazard ratio（风险比）、置信区间或独立队列验证结论。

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

图中每个点代表一位患者，颜色代表 Grade。为避免密集的 G2 患者标签互相遮挡，图中不再把患者 ID 贴在点旁；完整 ID 和分数仍保留在 `phenotype_scores.tsv`。

![肿瘤细胞 HPS 与 Palantir HTS](Tumor_trajectory_raw_Palantir_phenotype.png)

## 名词小字典（尽量简单地说）

- **cNMF**：把一群细胞的混合表达拆成几个常见“基因节目”及其在每位患者中的使用量。
- **程序 / metaprogram**：一组一起变化的基因；这里 P6 指肿瘤中的增殖相关基因组。
- **Grade**：病理级别；数值越高通常代表显微镜下肿瘤更凶险，但不能代替生存分析。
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
- **CCS**：细胞周期相关的基因表达分数；本地 TCGA 文件中只有 CCS 单基因/单项分数，不是完整多基因表达矩阵。

## 可复核文件

- 运行版本和固定路径：`RUNTIME_LOCK.tsv`
- 患者程序及 Grade：`results/phase1_corrected/analysis_all/features/program_grade.tsv`
- 轨迹运行状态：`results/phase1_corrected/analysis_all/features/trajectory_fit_status.tsv`
- GAM 检验：`results/phase1_corrected/analysis_all/integration/gam_program_results.tsv`
- HPS/HTS 患者分数：`results/phase1_corrected/analysis_all/phenotype/phenotype_scores.tsv`
- 蛋白方向检查：`results/phase1_corrected/analysis_all/protein/PXD056311/proteome_validation.tsv`
