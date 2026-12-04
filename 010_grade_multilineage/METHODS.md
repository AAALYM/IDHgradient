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