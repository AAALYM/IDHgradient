# Codex 执行任务（按顺序，禁止生成模拟结果代替真实计算）
1. 只在本分支开发；不合并 main、不改原始输入。确认已有 R/Python 路径、版本、包及本地010/results；环境不足记录并修复现有环境，不重复新建。输出 inputs_manifest.tsv（路径、hash、shape、状态）。
2. 审查 001/002 注释、CNV、患者映射、原发复发、WHO2021分型；复用010 cNMF和蛋白冻结结果，输出患者特征、程序目录及Grade偏好。若本地结果缺失按010的 prepare/cnmf_lineage重算，避免覆盖。
3. 用 trajectory_grade_blind.py 原型执行 Tumor、Myeloid 和 Oligodendrocytes raw/adjusted（每次新目录，记录版本）；T/NK先验证并拆分，不盲目用混合根；根规则不得使用Grade。旧010轨迹仅用于历史参考，不复用正式HTS。核对实际root、覆盖和R/Python失败日志，修正脚本直到有可用真实结果。保存共享区域、跨算法映射与 Grade 解盲结果。
4. 编写 011 程序-轨迹整合脚本：患者级共同bin、GAM、程序在高Grade区域内富集、同区域活性及组成/活性分解；同时报告不一致。对周期基因排除、CNV和raw/adjusted敏感性单列。
5. 编写 HPS/HTS 训练/投射/LOPO脚本，分谱系、分算法、连续优先。无可靠持出轨迹映射则明确 transductive，不能伪装独立预测。先生成8名G2的真实患者散点及不确定性，不能强行分类。报告所有患者及原发子集；原发G4不足即不可估计。
6. 以评分关联做患者级 pseudobulk、定义基因区分、独立数据重复，冻结可迁移 signatures。先核查 paired bulk 是否存在，不存在则仅pseudobulk验证并标记。独立蛋白用 008/010/PXD 外部验证并区分层级。
7. 下载/整理 TCGA CGGA 真实生存数据后，按METHODS执行连续 Cox 与外部验证。没有合格队列、Grade或OS事件不足时，停止相应检验并列出缺失项。WGCNA在足够大独立队列，最后做候选证据表。
8. 主图仅保留：谱系组成、程序Grade偏好、M3/Palantir轨迹按Grade与程序上色、动态曲线、患者HPS/HTS散点、RNA–蛋白方向、独立队列Cox forest/KM、候选证据热图。其余图留本地。提交脚本、版本、主图、患者汇总和中文实验报告；报告区分 completed/failed/not_evaluable/planned。
**首个里程碑：真实 patient_program_features + patient_trajectory_occupancy + phenotype_scores + Grade2分布图。** 后续才启动大队列生存与hub筛选。不得以脚本提交、exit code或旧图代替真实运行。

## 已提交脚本后的执行要求
优先按 [RUNBOOK](RUNBOOK.md) 运行现有代码，而非重写。先 compileall、test_scoring.py、核对本地输入与环境，修复真实运行错误。当前共享参考 LOPO 仅权重拟合；完整训练折内轨迹/cNMF重建与外部投射仍需开发。不得将未完成的生存、蛋白、网络验证标为已完成。核心阶段依赖外部队列整理后执行。

## Figure 5B / 5F 绘图任务
执行 RUNBOOK 新增绘图入口，使用真实拟时序、表达与轨迹。优先从已有拟合/匹配 CDS 复用坐标；5F 不需重新建树。逐路径核查曲线、患者覆盖、置信带、基因缺失、plot_status.json/fig5f_status.tsv；提交核心图和真实状态表，不使用模拟数据替代。
