# 轨迹动态基因发现（新版主线，待真实运行）

## 科学问题与顺序
IDHmut glioma 随病理 Grade 升高，恶性及微环境细胞发生哪些功能程序与转录状态重塑？哪些分支依赖性及拟时序动态基因能够反映这种 Grade 相关状态差异，并在独立蛋白组、同级别患者及生存队列中获得支持？
谱系身份/QC → 分谱系 cNMF 与 Grade 偏好 → Grade-blind Monocle3/Palantir → Grade 偏好轨迹区域 → **全基因组轨迹动态及分支基因发现** → Grade关联与cNMF/蛋白整合 → 动态基因signature及HPS/HTS辅助患者描述 → 同级别生存验证 → 代表基因/候选hub。

## 1. 基因发现不使用先验候选
使用已有011 Grade-blind M3和Palantir raw/adjusted拟合；Tumor、Myeloid、Oligodendrocytes优先；不重拟合成功结果。每谱系原始整数counts、患者≥30细胞；所有患者谱系pseudobulk CPM≥1且覆盖≥3患者的基因进入动态检验，不限HVG/cNMF top genes/蛋白可测基因。临床仅用于后续Grade关联。每患者一个独立重复，保留全样本探索及原发子集；不可估计不填零。

## 2. 全基因组动态及分支检验
Monocle3 使用实际 rooted_paths 独占末端分支、shared/internal 区及全部有限拟时序（后者混合分支，仅描述）；Palantir 用最大fate概率≥0.7的独占末端归属（低置信未分配，不做分数计数）。各路径按实际绝对pseudotime范围等宽划分 early/mid/late 三个共同窗口，所有患者共享边界。每患者窗口≥5细胞、每路径三个窗口合计≥30细胞；每个对比≥4支持患者。每患者×路径×窗口原始counts求和、完整基因库归一化 log2(1+CPM)。三项患者内对比 mid−early、late−mid、late−early，报告患者均值差、t检验、95%CI、同向比例。效应量不是原始logFC。中间峰/谷可通过相反相邻方向识别，不要求单调。宽窗口对窄暂态灵敏度有限。

分支对：只比较不同独占末端分支在**共同绝对拟时序范围**内三窗口，同一患者两路径均完整支持才纳入。branch_level检验每窗口B−A；branch_shape检验B−A随时间的变化（difference-in-differences），将恒定分支表达差异与动态形状差异区分。不是Monocle2 BEAM或tradeSeq的NB-GAM，不声称算法等价。主要检验对每谱系×算法×拟合模式×检验家族的全部基因、路径、对比统一BH。小样本t检验探索性，候选需独立验证；条件于现有拟合，不含重拟合不确定性。真实BEAM旧004结果作为历史参考（面板受限）；Monocle3 graph_test（需CDS）、tradeSeq associationTest/patternTest/earlyDETest/diffEndTest 可作后续辅助复核，不得将细胞级p作为患者级独立验证。本次未实现这两个包的新入口。

## 3. Grade联系与方向
对每患者每窗口占据量使用全部合格谱系细胞作为分母；无该窗口记0。比较 G3/4−G2 的相邻/首末窗口相对占据差、共同时间内分支B−A占据差，用患者级Mann–Whitney、bootstrap CI、BH。另对整体谱系和同路径窗口做患者级Welch表达差异（窗口要求完整支持），区分整体Grade差异和局部状态内差异。当前主对比G34-G2；原有G4-G2程序/蛋白结果作为补充，不能混称同一对比。不同Grade窗口占据差与动态表达差符号乘积只表示可能的重分布方向，不是分解估计量；branch_shape无直接占据配对时保留为动态候选，只有独立Grade证据才标记Grade-linked。局部Grade差异不等于Grade×time交互；原发/复发混杂仍可能存在。

## 4. 候选证据与验证
动态候选：q<0.05、绝对平均log2(1+CPM)差≥0.25、同向患者≥80%（预设探索性门槛）。Grade支持：区域偏好或同区域/整体Grade表达 q<0.05，branch_shape可通过同基因同分支对的显著branch_level支持关联Grade。动态显著但无Grade证据单独保留，不强制全局差异。cNMF top50为功能归属，PXD056311独立Grade蛋白方向为测量支持（不能定位细胞；G4-G2不同于G34-G2；蛋白缺失不作阴性）。T1=动态+Grade+cNMF+蛋白，T2=动态+Grade+蛋白，T3=动态+Grade+cNMF，T4=动态+Grade；动态-only及非单调候选保留。跨算法仅记录相同谱系/基因/检验家族的重复性，不声称分支匹配或方向一致；下一步使用cross_algorithm区域对应和独立CARE确认方向。raw/adjusted分别报告。不能因P最小自动选择最显著算法。

对少量实际候选用gene_spline_derivative.py复核：患者×10共同bins pseudobulk、≥5细胞/bin、≥3bins/患者及≥30细胞/路径、≥3患者/bin、≥4患者及≥6共同bins；固定三次回归样条、患者等权、整患者Bootstrap500；曲线点CI与导数最大标准化偏差带，屏蔽未支持区间。用于定位上升/下降区间；候选选择后曲线属描述/复核，不是全基因组独立推断。Fig5F可同时使用现有plot_trajectory_fig5b.py，注意其Y轴为单细胞平均log1p(CP10k)，不同于pseudobulk尺度。新增模块不是全基因组连续样条检验，后续可用tradeSeq/GAM在可计算的候选上复核。

## 5. 患者与临床
先冻结基因方向、适用谱系、Grade参照与模型版本，在独立CARE/真实配对数据验证；无可靠bulk映射不得称直接轨迹分数。既有HPS/HTS仅辅助，不用其定义基因自证。动态signature可用预先固定的有明确Grade方向的基因，排除方向冲突并验证，不直接用最小P自动生成signature。用signatures.py score投射冻结列表，TCGA/CGGA独立原发IDHmut astrocytoma G2-only OS为主要临床验证；Grade-adjusted全级别补充；先前G2生存不显著和未确认hub必须保留。动态基因不等于驱动；WGCNA只用于大队列候选网络中心，独立基因Cox与模块保留仍需验证。

## 6. 输出与边界
dynamic_gene_tests.tsv.gz（所有可估计全基因组对比）；dynamic_grade_preference.tsv；dynamic_grade_expression.tsv.gz；dynamic_status.tsv；dynamic_occupancy.tsv.gz；dynamic_gene_evidence.tsv.gz；dynamic_gene_shortlist.tsv；gene_spline_derivatives.tsv.gz。先检查支持与失败，若无显著候选原样报告。所有步骤仅用真实数据。代码未在工作站真实数据上执行；不更新旧实验报告为新版结果。
