# 科学问题与执行口径

## 1. Grade 主线
统计单位患者；细胞层用于可视化及探索。WHO2021 使用临床表，保留原始 Grade 标签和 PR_Status。G2/G3/G4 汇总均值、中位数、G4-G2、Spearman 及 Kruskal–Wallis；不以FDR显著作为进入下一阶段唯一条件，原始P和FDR均保留。不要把横断面 Grade 关系写成纵向因果。

## 2. 各谱系独立轨迹
Tumor：保留003-2主干/Leaf70/Leaf102 为参考，同步使用009 Monocle3/Palantir，另重新按 G2 富集群定根作为 Grade gradient 描述。两类定根分别展示，不把 G2 定根后的 Grade 趋势当独立证据。
Myeloid：microglia-like（P2RY12/TMEM119/CX3CR1）、monocyte/macrophage-like（FCN1/CCR2/CD163/MSR1）、IFN（ISG15/IFIT1）、HLA-II（HLA-DRA/CD74）、脂质/吞噬（APOE/LPL/TREM2）等。区分 microglia 与 monocyte-derived 候选来源，必要时分别建轨迹。
Oligodendrocytes：成熟髓鞘（MBP/PLP1/MOG/MAG）、应激、代谢程序，不将其当恶性起源。
Lymphocyte：先区分T/NK，必要时分别建图；效应/细胞毒、活化、耗竭、记忆/初始；B细胞单独，细胞少则仅表达程序与Grade。
不强制 Y 型；可用各分区独立轨迹，当前代码用共同根区域，其他分区保留未排序。每谱系独立lognormalization、batch-aware HVG、PCA、Leiden；Monocle3使用009 R入口、Palantir使用独立扩散空间。Grade只用于探索性root，不用于HVG、PCA或聚类。未校正/校正结果并列，不因不一致阻断主线。每患者输出分区/cluster/路径占比、有限拟时序覆盖率、患者内中位拟时序、末端表达谱。拟时序bin使用共同路径范围，不用每患者单独百分位后再比较绝对位置。

## 3. cNMF
每个谱系整体独立发现 identity 与 activity，不能用Grade或轨迹分支预先筛程序。每患者最多1000细胞（稀少谱系全纳入），按患者选2000 HVG，复用007正式 cNMF 1.7.1；主K=4,6,8,10,12（稀少谱系2,3,4,5,6）；每K50次，按轮廓及误差拐点选K；投射全谱系，输出谱、usage和患者平均usage。根据实际耗时可先30次，再补重复；独立重抽样可后续做。每程序top30/50富集GO/Reactome/Hallmark，注释身份/活动/技术程序，不因nUMI关联自动删除。沿拟时序和分支展示usage，同时比较各Grade全谱系及同状态/分支内部usage。稀有细胞不强行分解。
RNA Grade 基因：全谱系患者pseudobulk sum counts→CPM/logCPM；G4-G2差、Spearman及分级中位数，后续用DESeq2/edgeR；轨迹用共同bins的患者pseudobulk和GAM/趋势线。候选基因不限制 CCS/GRM5/NLGN1/FSTL4。区分组成变化与状态内表达。

## 4. 蛋白组独立发现及整合
35份组织蛋白组先按自身Grade分组，不使用RNA基因名单筛选。对单蛋白log2 abundance、冻结Prot1–3系数、独立Hallmark/Reactome/GO 富集进行Grade趋势、G4-G2、P/FDR计算。保留缺失，不做零填补。核对35份临床映射及重复患者。独立蛋白程序在未与RNA配对的18份标本中发现/投射（008已有），单列验证；再使用17份配对标本进行同患者RNA/蛋白关联、全谱排名相关、同向分子/通路富集。
验证层级：A. RNA程序与独立蛋白程序对应；B. RNA Grade趋势与蛋白Grade趋势同向；C. 17对RNA–protein跨患者关联；D. 006已有外部PXD056311、PXD024427在可测面板复核。整块组织蛋白不直接证明细胞来源；同一蛋白可能来自多个谱系。没有数据的外部队列标记不可评价。

## 5. 交付
主图：五谱系组成/Grade；每谱系轨迹+Grade/状态；cNMF谱与usage热图、Grade散点、拟时序趋势；蛋白程序与Grade、蛋白独立富集；RNA-蛋白关联矩阵及候选表（分谱系、状态、通路、效应、方向、验证等级）。
先Tumor和Myeloid后其余；完成后报告实际结果，不以稳定性阈值阻止计算。

## 6. 动态 GAM 与外部蛋白组补充
- GAM 使用 `mgcv::gam`（Wood, 2017；mgcv 官方函数文档），对已有的患者×共同路径bin cNMF usage/独立分数拟合 `program ~ s(bin) + s(patient, bs="re")`，REML估计；患者随机效应用于处理同一患者的重复bin观测。平滑基函数维度最多10，来自路径分析预先规定的10个共同bin；数据支持更少时按实际bin数降低。沿用本节路径支持条件：患者路径细胞数≥30、bin细胞数≥5、患者至少3个受支持bin。报告平滑有效自由度、F、P、BH校正、解释偏差和预测曲线；这是探索性动态关联，不解释为随时间的因果变化。
- 外部验证的蛋白名单来自独立35份样本核心蛋白组的唯一蛋白组/唯一accession映射，不根据RNA结果筛选。PXD056311按原始肿瘤穿刺与患者映射，先均值汇总技术重复，再汇总同一患者的肿瘤穿刺；按患者进行G4对G2、G2/G3/G4趋势与Kruskal–Wallis检验，沿用原验证脚本的每级至少5名患者条件。PXD024427读取作者提供的原始MaxLFQ，0值作为缺失，排除Reverse、Potential contaminant及Only identified by site，精确匹配唯一accession；仅对IDH突变型星形细胞瘤G3与G4比较。PXD024427可用的G4样本很少，结果只作探索性复核。统计方法延续本地006外部验证脚本，分别在各蛋白面板内做BH校正。
- 主要GAM代码见 `gam_usage.R`，外部处理见 `external_validate.py`；中文报告、压缩汇总表及PNG主图归档在 `reports/`。大矩阵和细胞级中间结果继续保留在本地 `results/`，不提交。
- 实现来源：轨迹分析采用 Monocle 系列方法与 Palantir（Qiu et al., *Nature Methods*, 2017；Setty et al., *Nature Biotechnology*, 2019）；cNMF 使用已验证的007分支 v1.7.1 实现（Kotliar et al., *eLife*, 2019）；通路排名采用 fgseaMultilevel（fgsea 官方 Bioconductor 文档）；GAM采用 `mgcv::gam` 的 REML 平滑和随机效应实现（Wood, *Generalized Additive Models: An Introduction with R*, 2017）。GSEA使用本地GMT库和集合大小15–500；参数依据本节分析设计与已登记实现。Windows上通过BiocParallel的SnowParam并行计算，最多4个worker、随机种子42；worker数只影响计算资源分配，不改变统计设定。官方007 cNMF实现使用CPU scikit-learn求解器，本环境没有可用的CUDA求解路径，因此保留原算法。
- 方法资料：[Monocle 3 citations](https://cole-trapnell-lab.github.io/monocle3/docs/citations/)、[Palantir论文](https://www.nature.com/articles/s41587-019-0068-4)、[cNMF论文](https://elifesciences.org/articles/43803)、[fgsea官方包](https://bioconductor.org/packages/fgsea/)、[BiocParallel官方包](https://bioconductor.org/packages/BiocParallel/)和[mgcv官方文档](https://cran.r-project.org/web/packages/mgcv/index.html)。

## 7. 本分支的具体实现
- 001源标签确认为 Myeloid_cells、B_cells、Lymphocyte、Oligodendrocytes，肿瘤沿用002。核对原始标本与临床映射。Grade G2/G3/G4 以 WHO2021 临床表为准。
- cNMF 同时保存相对usage、未闭合系数、匹配背景基因的独立表达分。无发现面板检出的细胞不做固定谱投射，保留覆盖记录。全谱系与同一轨迹路径内比较均保留患者汇总。
- M3仅根连通分区的独占远端路径；Palantir使用最大fate且≥0.7的高置信路径，未分配的细胞不强制入路。路径比例的分母为该患者该谱系所有细胞。路径内Grade比较默认每患者≥30细胞，10个共同范围bin、每bin≥5细胞、每患者至少3个bin计算RNA表达与bin的Spearman；按患者均值/中位数汇总，报告方向和覆盖，不把bin当独立患者。Monocle2固定参考仅在文件和时间列可用时加入。
- RNA pseudobulk排名和全35份/18份未配对蛋白排名分别构建；蛋白按唯一基因映射做GSEA（不以RNA检测作为过滤）；GO BP、KEGG、Hallmark、Reactome 使用本地已有GMT，缺失显式记录。fgseaMultilevel按库控制FDR；cNMF top50按实际谱基因背景做超几何ORA，按谱系和库校正。
- 整合阶段比较独立Grade效应排序、方向一致率、同库同通路NES方向、RNA与有符号蛋白权重Spearman。基因层相关的P仅描述，不把基因当患者。17份配对标本的程序相关保留患者数和FDR。组织蛋白不能证明特定细胞来源。
- 现阶段不将未通过FDR或轨迹稳健性作为停止条件；先汇总探索性效应和通路。所有本报告结果均来自本分支脚本的实际运行；B_cells轨迹因批次内细胞过少未能拟合，未使用替代算法补算。
