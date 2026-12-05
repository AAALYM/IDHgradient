# 统计方法与分析口径（基础流程及新版补充）

**主线变更：** [DYNAMIC_GENES.md](DYNAMIC_GENES.md) 为新版主要发现模块，插入第4节后、第5节前。第5–8节患者评分及生存为下游验证；旧版结果保留。

## 1. 队列与谱系
使用 WHO CNS5 重编码；主分析初诊/原发 IDHmut astrocytoma，1p/19q 共缺失 oligodendroglioma 单列；原发复发分层，复发样本不得当独立初诊。CDKN2A/B 纯合缺失的 astrocytoma 按 Grade 4；缺失基因型记录 unknown，不视为阴性。17 人（8/3/6）探索队列不能支持高维模型；如原发 G4 太少，报告不可估计，外部 CARE 等补充。保留全候选与 CNV 支持子集，排除 doublet/混合谱系，T/NK、microglia/monocyte 在足够覆盖时分层。每名患者一票；同患者重复标本按预设规则合并或分层。

## 2. cNMF / Grade 偏好
沿用 010/007 raw counts、每患者最多1000细胞、患者内 HVG 共识2000、K grid 4/6/8/10/12（稀少 2/3/4/5/6），每K50次、稳定性+误差肘点选K，固定谱全细胞投射。保存 weights/usage、未闭合系数、matched-control score、投射覆盖；不使用 Grade、轨迹或生存挑 K。用 top30/50 富集及已知 marker 标注 identity/activity/mixed/technical；不能把最大 usage 自动当唯一身份。主指标患者平均 usage，独立分数及高活性细胞比例作为敏感性（发现训练集冻结阈值）。每程序患者级 G4−G2、G3−G2、G4−G3、Spearman Grade、BH、患者 bootstrap/LOPO、原发/复发分层。偏好标签要求效应方向、CI/FDR及覆盖；仅 nominal 结果标 exploratory，不因方向反例丢弃。G3/4 vs G2 为后续评分主对比，同时保留 G4 vs G2 敏感性；G3不一定中间态。

## 3. Grade-blind Monocle3 与 Palantir
分谱系原始/患者校正空间并行，HVG/PCA/KNN不纳入 Grade、PR 或 cNMF usage；根由预先固定的生物学参考 marker panel（非 Grade-selected 基因）确定：Tumor OPC/progenitor-like、Myeloid resident-like、Oligo成熟身份参照。根只是坐标锚点不是已证实的起源。Myeloid 可拆 resident/monocyte；T/NK 不混合定根。用患者等权的 cluster panel 分数选根并报告覆盖，根不明确时只报告无方向状态区域或分区，不强行推断。Monocle3保留节点/分区/分支/不可排序细胞，Palantir保留连续 pseudotime、终末概率和 entropy；不强制相同拓扑、末端数或方向，按共享细胞/末端 marker/患者分布匹配区域。不同根、未校正与校正、CNV、深度及去除周期基因敏感性。根及图冻结后才解盲 Grade。旧010 Grade2-root结果不得用作独立验证或正式HTS；不得把原拟时序值直接继承。患者×区域占据矩阵、共享路径共同范围分箱（10 bins）/末端概率；不可排序作为明确类别，分母为所有合格细胞，不用每患者独立秩替代共同位置。报告患者覆盖与失配。

## 4. Program–trajectory integration
按同一细胞ID连接usage与轨迹。对每程序比较高级别偏好区域/其他区域、GAM `usage ~ s(bin) + s(patient,bs="re")`（沿用010，患者路径≥30细胞、bin≥5、至少3 bin；必要时患者 bootstrap），区分患者内动态与患者间差异。用患者级区域占据及同区域程序强度分别比较Grade；分解总体usage = Σ(区域占比×区域内均值)，对共同支持区域估计组成与活性贡献，未共享区域单列。cNMF与轨迹共用RNA，只属内部一致性。非单调、跨分支增殖/应激程序同样可保留。对有无周期基因的轨迹进行比较，排查 HPS/HTS 冗余；检验在调整 HPS 后 HTS 是否仍有增量。输出每谱系双算法一致/不一致/不可估计的结果，不选择最显著算法。

## 5. HPS 与 HTS（患者层）
HPS：对每个训练折内确定的 Grade-preferred program，以 G3/4 vs G2 方向 d_k∈{-1,+1}、训练患者标准化 z(usage) 计算 mean(d_k*z_k)；优先等权并按谱系分别报告。效应量加权作敏感性；零方差/覆盖不足排除并记录。独立 score 重算敏感性。
HTS：每个算法/谱系在训练患者中定义共同区域 r（Monocle3 路径/分区 bin，Palantir 终末概率的软分配及共同 bin）；训练各 Grade 组等患者权重的平均区域比例 p_H(r),p_L(r)，用固定平滑 α=0.01/R（R为区域数）计算 log((p_H+α)/(p_L+α))，按 held-out 患者区域比例加权求和。未排序单独记录覆盖并做敏感性，不能赋零值。两算法HTS各自计算，匹配后比较一致性；不平均不可比的原拟时序。谱系标准化及合成分数仅在训练集拟合。HPS/HTS 为连续分数，四象限只展示（发现集阈值冻结），不强制存在高级别样G2。
患者留一（LOPO）评估：训练患者学 program/根/图/权重/scale → 持出固定谱投射和参考图映射；若 Monocle3/Palantir 不支持可靠持出投射，使用参考表达/PCA邻域映射并报告性能，做留一重拟合+末端匹配敏感性；**仅留一权重、全队列共用图的结果标记 transductive/exploratory，非独立预测**。同一患者及复发标本全部在同折。保存训练ID、K/根/参考版本及分数。Grade2小样本先描述连续分布与 uncertainty，不做四组推断。G2 高级别样定义需与训练G3/4参考分布重叠，而非简单G2中位数切分。

## 6. 表型表达特征和蛋白
各谱系 raw counts 患者 pseudobulk，edgeR QL 或 DESeq2；主要在G2内部回归连续HPS/HTS，辅以全队列 Grade/原发复发校正、同谱系及同状态内分析。定义评分的基因与被检验基因重叠造成自证：用不含待检验基因的分数、held-out 患者/独立 CARE 重复，并将定义性 marker 和新关联基因分开。候选 signature 冻结符号、权重、基因背景和训练尺度；通过真实配对 bulk（若有）或 held-out pseudobulk/外部单细胞 pseudobulk 评价与HPS/HTS的相关、MAE及状态组成混杂；bulk不能直接重建 pseudotime；HTS代理映射失败即不报告轨迹特异临床结论。恶性与免疫 signatures 需对 purity/细胞组成敏感性。全35蛋白为独立测量非独立患者，17配对用于同患者表型相关，18未配对与外部 PXD056311 复核 Grade 方向、PXD024427 样本不足单列；无单细胞表型的外部蛋白不声称直接验证HPS/HTS。Prot1–3权重冻结，RNA剪接程序仅候选、不得预设为唯一结论。唯一基因/蛋白映射、检测覆盖、方向/CI/FDR，缺失不填零，组织蛋白不能定位来源。

## 7. Grade-independent prognosis
TCGA/CGGA 下载并锁定版本、患者去重、IDH/1p19q/WHO2021/原发状态/OS 起点、随访、死亡事件及可用 PFS。仅组织学 Grade 且 CDKN2A/B 未知时单列敏感性，不能混称WHO2021。先在指定发现队列固定标准化与阈值，独立验证队列不重选基因/阈值，不混合标准化；跨平台使用固定 rank-based signed score 或训练参数并检验覆盖。主要分析 G2-only OS 连续每1SD，PFS次要；全级别以factor(Grade)调整或 strata(Grade) 作补充。主模型 M0=年龄+可用临床变量（事件数限制自由度）；M1=M0+HPS signature；M2=M0+HTS signature；M3=M0+二者；M4 加微环境程序及增殖基准，评估独立增量。协变量包括 sex、治疗、切除程度、CDKN2A/B（可用时），区分基线和随访后治疗，避免 immortal-time bias；缺失处理预先记录。少量事件不拟合大模型，降维/惩罚模型仅探索；报告 HR、95%CI、P/BH、事件数、PH (cox.zph)、非线性、校准、bootstrap C-index/时间依赖AUC与嵌套模型LRT，外部验证冻结。KM只展示预定阈值，不用 maxstat 从验证集寻优。无生存证据则如实报告阴性。

## 8. Representative / hub
输出每基因 cNMF权重排名、轨迹动态、G2表型相关、独立蛋白、Cox及外部一致性。定义性marker可作为代表基因，不冒充新发现。WGCNA在足够大独立 bulk 发现队列建立、校正批次/分型/纯度、模块 eigengene 与 HPS/HTS 关联，计算 signed kME/模块内连接度、模块保留验证，区分相关 hub 与功能驱动；不对17名患者做高维 WGCNA。优先考虑非增殖混杂且跨组学/独立预后支持的候选，但不机械求所有交集。实验验证另行设计。
