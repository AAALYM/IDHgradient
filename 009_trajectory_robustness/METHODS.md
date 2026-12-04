# 研究设计与预设口径

## 核心假说
IDHmut 胶质瘤中存在跨患者共享的连续转录状态与分支，现有 Leaf70（OPC/OC-like）和 Leaf102（AC-like/IFN）是待验证假说，不是训练标签。不能从横断面表达证明谱系、真实时间或恶性进展方向。OPC样身份不等于最早状态。

## 数据与实验矩阵
- 主分析：25,944 候选肿瘤细胞、17 患者；检查患者唯一性、原始整数 counts、UMI、nGene、CNV 标签和 Grade；保留原细胞 ID。统计推断单位患者；患者对不是独立重复。
- 全队列未校正、校正（Monocle3 align_cds / Palantir Harmony），细胞上限 500/1000/2000，10 个独立种子；仅按患者随机抽样，不按已有分支或 Grade 抽样。先检查数据覆盖，再选择预算。各次重新 HVG、PCA、建图。冻结 HVG 仅敏感性。
- 独立患者：重新归一化、HVG、PCA、聚类和图；不使用 pooled 坐标或原树标签。至少 100 个细胞为初步运行门槛，少量细胞/缺少状态判为不可评价而非失败。报告门槛敏感性。
- 深度：先按患者、CNV状态计算 nUMI 分位数，确定共同支持范围；固定目标深度抽样使用多元超几何；同一细胞集不 thinning 作配对对照。低于目标细胞不参与两者，报告保留率。不得以 thinning 结果替代主数据。另评估按 nUMI 匹配和非恶性参照（本脚本不自动实施）。
- 根：预先冻结 PDGFRA/PTPRZ1/BCAN/SOX6 与成熟少突 MBP/PLP1/MOG/MAG 的 log-normalized 均值差作探索性前体样代理；在独立 Leiden 群按患者等权平均选根群，再选接近群中心的高分细胞。仅为假设，必须换候选根做方向敏感性；不使用 Grade。根相关及验证标记从 HVG/对齐特征排除。原始 Grade2 根仅作事后对照。
- Monocle3：原始完整计数，排序基因面板，独立 PCA/UMAP，partition=TRUE、close_loop=FALSE；仅给实际根所在 partition 定向；保存 Inf 和未覆盖数，禁止强行连接。比较 PC、partition、根、CNV及深度敏感性。
- Palantir：独立扩散空间，自动 terminal_states=None，记录与根重合的终末、entropy、fate probability；不把手工终末当发现证据。不连通邻居图先记录并跳过，不能强行解释。保留同一根作主对比。
- CAPITAL：在每个患者的独立 Leiden 聚类上，用非零 PAGA 边、最大生成树和根构造有向树，输入官方 trajectory_tree/tree_alignment（独立聚类路线；不是原版默认 Euclidean MST，另应运行默认法作敏感性）。无连接的群不补边。另可将 Monocle3 主图的最近节点分配作为群、根节点定向后传入 CAPITAL；若有空节点、多个分量、环或过多节点，记录不可评价，不能自动改拓扑。主比较患者间 pairwise（17选2=136）；同源路径要求真实端点匹配、非 gap、表达身份及方向一致。CAPITAL 总会寻找最优对齐，匹配本身不构成显著性。保存 gap、节点匹配、根到叶路径；用独立保留标记的终末差异及趋势进行验证。DPT + DTW 是 CAPITAL 自身的路径内对齐，不等于 Palantir / M3 时间，也不以其相似度直接作 P 值。
- 双层验证：先看不带方向的结构与终末身份；再看根条件下路径趋势。CAPITAL 匹配不能证明共享前体；只有同患者内部出现两个不同终末和连接区域才支持完整分叉。
- LOSO：17次排除患者重新学习参考图，比较在共同细胞上的分支匹配、根及拟时序。留出患者独立轨迹与其不含该患者的参考树 CAPITAL 对齐（当前脚本提供重建，自动留出对齐/映射尚待实现）。禁止用含该患者的参考对齐冒充留出验证。
- CARE：22患者45标本，作者恶性标签；同样的独立流程，优先每标本建图，患者级汇总及重复标本一致性；外部 H5AD 转换及 clinical mapping 需本地确认后实施，不得混入发现队列。

## 统计及报告
同一患者同源路径内比较 M3/Palantir 拟时序 Spearman，未匹配分支不计算全局相关替代；当前自动 summary 的全细胞相关仅诊断。用患者级分支支持率、LOSO保留率、Jaccard、终末谱 cosine、nUMI相关、患者等权区间；CAPITAL pairwise 矩阵不能将136对视为136个独立样本，使用患者级留一/重抽样。CAPITAL 配对路径必须检查 gap、端点是否真的为叶、双支是否一一对应、标记身份、节点细胞数及 DPT/DTW 曲线；对照随机根和打乱节点表达（保留树结构），报告校准；不宣称自动 match 即验证成功。
预设探索性判据：重复重建/LOSO ≥80%保留同源分支，患者内路径rho中位≥0.6，Jaccard≥0.6，终末cosine≥0.8，方向一致≥80%；不是文献标准或显著性阈值。Grade 解盲后按 WHO2021 患者级（G2=8/G3=3/G4=6），复发分层，G3描述，BH；无方向与有方向结论分开。若不稳定则回退到状态程序而非强行维持 Y 形。
 
## 正式原创文献及接口
- Sugihara et al. Alignment of single-cell trajectory trees with CAPITAL. Nat Commun 2022. https://doi.org/10.1038/s41467-022-33681-3
- Cao et al. Nature 2019. https://doi.org/10.1038/s41586-019-0969-x
- Setty et al. Nat Biotechnol 2019. https://doi.org/10.1038/s41587-019-0068-4
- https://capital.readthedocs.io/en/latest/tutorials/capital_tutorial.html
- https://capital.readthedocs.io/en/latest/tutorials/capital_tutorial_adding_annotations_trajectory_tree.html
- https://cole-trapnell-lab.github.io/monocle3/docs/trajectories/
- https://palantir.readthedocs.io/en/latest/core.html
