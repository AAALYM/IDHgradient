# Codex 执行任务（新版：动态基因发现优先）
1. 保留 phase1_final、phase2_external、现有cNMF/Grade-blind轨迹与环境；读取 README、DYNAMIC_GENES、RUNBOOK、SCHEMA。核对真实Tag及数据路径、临床分组；不重复环境、不计算SHA256、不覆盖结果。
2. 先 compileall 与 test_dynamic.py，运行真实数据的 -Section dynamic，all和primary分开，检查每个算法/路径/患者/窗口支持及失败原因。若数据不足标not_evaluable，不强行合并路径。
3. 从动态检验提取持续升降、暂态、分支水平、分支形状基因；报告各家族FDR、效应及患者同向性；Grade偏好区域、同窗口表达、整体表达分别关联。输出基因清单及证据分层，不只报告增殖或预设基因。
4. 对真实shortlist中的代表基因运行gene_spline_derivative.py和Fig5F图；核对患者覆盖、表达曲线、导数、置信区间、跨算法区域匹配。必要时进一步实现真正tradeSeq/graph_test验证，禁止称当前患者对比为BEAM原生函数。
5. 独立CARE、蛋白验证方向；明确蛋白未测与不显著。冻结Grade相关动态signature（不使用生存选基因），在独立数据验证映射后再做G2-only及全级别生存；HPS/HTS辅助，保留既有阴性结果。WGCNA和单基因Cox为下游候选支持。
6. 提交轻量汇总、状态、核心图片和新中文报告；不把旧报告改成新版结果，不上传大矩阵，不合并main。首个里程碑为真实dynamic_gene_tests、dynamic_gene_evidence、dynamic_gene_shortlist及实际候选曲线。若无候选明确报告。
